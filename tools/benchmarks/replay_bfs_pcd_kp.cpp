// Replays the original PCD Kp CSR. Compile once per candidate revision, with
// CFDX_BFS_SA_PROFILE_API only when that revision exposes configure_sa().
#include "cfdx/core/linalg/gmres_solver.h"
#include "cfdx/core/linalg/hypre_amg.h"
#ifdef CFDX_WITH_UMFPACK
#include "cfdx/core/linalg/umfpack_pressure.h"
#endif
#include "cfdx/physics/pcd_fp_capture.h"

#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

using namespace cfdx::core;
using cfdx::physics::read_pcd_fp_capture;

namespace {
using Clock = std::chrono::steady_clock;
double elapsed(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

// Independent original-CSR residual, using long double accumulation rather
// than GMRES's Arnoldi residual. Normalize by the original right hand side.
double true_relative(const SparseMatrix& A, const Vector& b, const Vector& x) {
    long double rr = 0, bb = 0;
    const auto* row = A.row_offsets_data();
    const auto* col = A.columns_data();
    const auto* val = A.values_data();
    for (std::size_t i = 0; i < A.n_rows(); ++i) {
        long double r = b(i);
        for (std::size_t k = row[i]; k < row[i + 1]; ++k)
            r -= static_cast<long double>(val[k]) * x(col[k]);
        rr += r * r;
        bb += static_cast<long double>(b(i)) * b(i);
    }
    return static_cast<double>(std::sqrt(rr / bb));
}

std::unique_ptr<NativeAMGPreconditioner> make_pc(const std::string& mode) {
    if (mode == "boomer")
        return std::make_unique<NativeBoomerAMGPreconditioner>(false, false);
    auto pc = std::make_unique<NativeSmoothedAggregationAMGPreconditioner>(false, false);
    if (mode == "sa") return pc;
#ifdef CFDX_BFS_SA_PROFILE_API
    SAOptions options;
    if (mode == "profile") {
        // #1283 lightweight strength profile.
    } else if (mode == "profile2") {
        pc->configure_aggregation_strength_profile({0.25, 0.65});
        return pc;
    } else if (mode == "cheb" || mode == "mis2" || mode == "mis2-64" || mode == "mis2-2") {
        options.chebyshev_degree = 3;
        options.mis2_finest = mode != "cheb";
        options.mis2_second_level = mode == "mis2-2";
        if (mode == "mis2-64") options.coarse_direct_limit = 64;
    } else {
        throw std::invalid_argument("unknown mode");
    }
    pc->configure_sa(options);
    pc->configure_aggregation_strength_profile({0.25});
    return pc;
#else
    throw std::invalid_argument("mode needs upstream SA profile API");
#endif
}
}

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "usage: replay_bfs_pcd_kp capture.cfp mode repeats\n";
        return 2;
    }
    try {
        const auto capture = read_pcd_fp_capture(argv[1]);
        const auto& A = capture.matrix;
        const auto n = A.n_rows();
        const std::string mode = argv[2];
        const int repeats = std::stoi(argv[3]);
        if (repeats < 1 || repeats > 10) throw std::invalid_argument("repeats must be 1..10");
        bool pass = true;
        std::cout << std::setprecision(14);
        for (int repeat = 0; repeat < repeats; ++repeat) {
            std::unique_ptr<NativeAMGPreconditioner> pc;
#ifdef CFDX_WITH_UMFPACK
            UmfpackPressure direct;
            if (mode != "umfpack") pc = make_pc(mode);
#else
            pc = make_pc(mode);
#endif
            auto started = Clock::now();
            if (pc && !pc->setup(A)) {
                std::cout << mode << ",setup_failed," << pc->last_error() << '\n';
                return 1;
            }
            // UMFPACK factors on its first solve, so its cold solve includes
            // setup. Later actions reuse the factor only for identical CSR.
            const double setup_ms = pc ? elapsed(started) : 0.0;
            const auto levels = pc ? pc->hierarchy_level_sizes() : std::vector<std::size_t>{};
            // The first two right-hand sides are manufactured. The optional
            // third is a recorded PCD action, not the zero placeholders of V38.
            for (const std::string kind : {"constant", "oscillatory", "captured"}) {
                Vector known(n), rhs(n), solution(n);
                if (kind == "captured") {
                    rhs = capture.rhs;
                    solution = capture.initial;
                    if (!(rhs.norm2() > 0)) continue;
                } else {
                    for (std::size_t i = 0; i < n; ++i)
                        known(i) = kind == "constant" ? 1.0 :
                            std::sin(0.001 * static_cast<double>(i)) +
                            0.2 * std::cos(0.37 * static_cast<double>(i));
                    const auto product = A.matvec(known);
                    for (std::size_t i = 0; i < n; ++i) rhs(i) = product[i];
                }
                started = Clock::now();
                SolverResult result;
#ifdef CFDX_WITH_UMFPACK
                if (!pc) result = direct.solve(A, rhs, solution, 1e-10);
                else
#endif
                    result = solve_gmres(A, rhs, solution, 40, 100, 1e-10, pc.get(),
                                         {}, {}, false);
                const double solve_ms = elapsed(started);
                const double residual = true_relative(A, rhs, solution);
                const double error = kind == "captured" ? -1.0 :
                    (solution - known).norm2() / known.norm2();
                // Both status and independent residual are mandatory. The
                // manufactured witness additionally checks the known solution.
                const bool good = result.status == SolverStatus::CONVERGED &&
                    std::isfinite(residual) && residual <= 1e-10 &&
                    (kind == "captured" || (std::isfinite(error) && error <= 1e-7));
                pass &= good;
                std::cout << mode << ',' << repeat << ',' << kind << ',' << n << ','
                          << A.nnz() << ',' << setup_ms << ',' << solve_ms << ','
                          << result.iterations << ',' << residual << ',' << error << ','
                          << to_string(result.status) << ',' << (good ? 1 : 0) << ','
                          << levels.size() << ',' << (levels.size() > 1 ? levels[1] : 0) << ','
                          << (pc ? pc->operator_complexity() : 0.0) << std::endl;
            }
        }
        return pass ? 0 : 1;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 2;
    }
}
