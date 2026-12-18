#include "cfdx/core/linalg/chebyshev_smoother.h"
// Qualification of CFDX-native algorithms inspired by HYPRE/PETSc concepts.
// This test does not link to either upstream library. It checks the physical
// CSR true residual, manufactured solution, and line/AMG setup contracts.
#include "cfdx/core/linalg/algebraic_line_preconditioner.h"
#include "cfdx/core/linalg/hypre_amg.h"
#include "cfdx/core/linalg/linear_solver_context.h"
#include "cfdx/core/linalg/linear_solver_dispatch.h"
#include "common/test_harness.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

using namespace cfdx::core;
using namespace cfdx::testing;

namespace {
SparseMatrix laplacian(std::size_t nx, std::size_t ny,
                       double ratio, bool strong_x) {
    SparseMatrix A(nx * ny, nx * ny);
    const double kx = strong_x ? ratio : 1.0;
    const double ky = strong_x ? 1.0 : ratio;
    for (std::size_t j = 0; j < ny; ++j) {
        for (std::size_t i = 0; i < nx; ++i) {
            const std::size_t k = j * nx + i;
            double d = 1.0;
            if (i) { A.push_back(k, k - 1, -kx); d += kx; }
            if (i + 1 < nx) { A.push_back(k, k + 1, -kx); d += kx; }
            if (j) { A.push_back(k, k - nx, -ky); d += ky; }
            if (j + 1 < ny) { A.push_back(k, k + nx, -ky); d += ky; }
            A.push_back(k, k, d);
        }
    }
    A.finalize();
    return A;
}

// Symmetric graph diffusion predominantly along northeast diagonal edges.
// Each edge contributes k (u_i-u_j)^2 and the +I reaction anchors the
// operator. This is a rotated, non-axis-aligned anisotropy stress case.
SparseMatrix diagonal_laplacian(std::size_t nx, std::size_t ny, double ratio) {
    const std::size_t n = nx * ny;
    SparseMatrix A(n, n);
    std::vector<double> diagonal(n, 1.0);
    const auto edge = [&](std::size_t i, std::size_t j, double weight) {
        A.push_back(i, j, -weight);
        A.push_back(j, i, -weight);
        diagonal[i] += weight;
        diagonal[j] += weight;
    };
    for (std::size_t j = 0; j < ny; ++j)
        for (std::size_t i = 0; i < nx; ++i) {
            const std::size_t k = j * nx + i;
            if (i + 1 < nx) edge(k, k + 1, 1.0);
            if (j + 1 < ny) edge(k, k + nx, 1.0);
            if (i + 1 < nx && j + 1 < ny) edge(k, k + nx + 1, ratio);
        }
    for (std::size_t i = 0; i < n; ++i) A.push_back(i, i, diagonal[i]);
    A.finalize();
    return A;
}

Vector exact_solution(std::size_t nx, std::size_t ny) {
    Vector x(nx * ny, 0.0);
    constexpr double pi = 3.14159265358979323846264;
    for (std::size_t j = 0; j < ny; ++j)
        for (std::size_t i = 0; i < nx; ++i)
            x(j * nx + i) = 0.25 +
                std::sin(pi * (static_cast<double>(i) + 0.5) / static_cast<double>(nx)) *
                std::sin(2.0 * pi * (static_cast<double>(j) + 0.5) / static_cast<double>(ny));
    return x;
}

Vector rhs_of(const SparseMatrix& A, const Vector& x) {
    const auto ax = A.matvec(x);
    Vector rhs(ax.size(), 0.0);
    for (std::size_t i = 0; i < ax.size(); ++i) rhs(i) = ax[i];
    return rhs;
}

double relative_error(const Vector& x, const Vector& reference) {
    double d2 = 0.0, r2 = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        const double e = x(i) - reference(i);
        d2 += e * e;
        r2 += reference(i) * reference(i);
    }
    return std::sqrt(d2 / std::max(r2, 1e-300));
}

void verify(std::size_t nx, std::size_t ny, double ratio, bool x_direction,
            KrylovModel krylov, PreconditionerModel pc) {
    const auto A = laplacian(nx, ny, ratio, x_direction);
    const auto exact = exact_solution(nx, ny);
    const auto rhs = rhs_of(A, exact);
    Vector out(A.n_rows(), 0.0);
    LinearSolverRequest request;
    request.krylov = krylov;
    request.preconditioner = pc;
    request.gmres_restart = 35;
    const auto before = std::chrono::steady_clock::now();
    const auto report = solve_linear_system(A, rhs, out, LinearProblemKind::PressurePoisson,
                                            request, 250, 1e-9);
    const double elapsed = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - before).count();
    const double err = relative_error(out, exact);
    if (report.result.status != SolverStatus::CONVERGED) {
        auto diagnostic_pc = make_scalar_preconditioner(pc);
        if (auto* amg = dynamic_cast<NativeAMGPreconditioner*>(diagnostic_pc.get())) {
            const bool ok = amg->setup(A);
            std::cerr << "AMG setup retry=" << ok << " reason=" << amg->last_error() << '\n';
        }
    }
    std::cout << std::setprecision(12) << "native_port_csv,"
              << nx << ',' << ny << ',' << ratio << ',' << (x_direction ? 'x' : 'y')
              << ',' << to_string(krylov) << ',' << to_string(pc)
              << ',' << static_cast<int>(report.result.status)
              << ',' << report.result.iterations
              << ',' << report.physical_residual_relative
              << ',' << err << ',' << elapsed << '\n';
    EXPECT_TRUE(report.result.status == SolverStatus::CONVERGED);
    EXPECT_TRUE(std::isfinite(report.physical_residual_relative) &&
                report.physical_residual_relative <= 1e-9);
    EXPECT_TRUE(std::isfinite(err) && err <= 1e-3);
}
} // namespace

int main(int argc, char** argv) {
    const bool benchmark = argc > 1 &&
        (std::string(argv[1]) == "--benchmark" ||
         std::string(argv[1]) == "--ablation");
    const std::size_t nx = benchmark && argc > 2 ? std::stoul(argv[2]) : 32;
    const std::size_t ny = benchmark && argc > 3 ? std::stoul(argv[3]) : 24;
    if (nx < 4 || ny < 4 || nx * ny > 65536) return 2;

    if (argc > 1 && std::string(argv[1]) == "--ablation") {
        // Evaluate the independently selectable PETSc-inspired filtering and
        // line-block relaxation before claiming which component saves time.
        for (const double ratio : {1e3, 1e6}) {
            const auto A = laplacian(nx, ny, ratio, true);
            const auto exact = exact_solution(nx, ny);
            const auto rhs = rhs_of(A, exact);
            for (const bool lines : {false, true}) {
                for (const double filter : {0.0, 0.05}) {
                    NativeAMGPreconditioner pc(
                        NativeAMGMethod::SmoothedAggregation, false, false,
                        lines, filter);
                    Vector x(A.n_rows(), 0.0);
                    const auto start = std::chrono::steady_clock::now();
                    const bool prepared = pc.setup(A);
                    const auto setup_end = std::chrono::steady_clock::now();
                    SolverResult result;
                    result.status = SolverStatus::NOT_APPLICABLE;
                    if (prepared)
                        result = solve_fgmres(A, rhs, x, 35, 250, 1e-9, &pc);
                    const auto solve_end = std::chrono::steady_clock::now();
                    const double elapsed = std::chrono::duration<double>(
                        solve_end - start).count();
                    const double setup_seconds = std::chrono::duration<double>(
                        setup_end - start).count();
                    const double solve_seconds = std::chrono::duration<double>(
                        solve_end - setup_end).count();
                    const double residual = physical_relative_residual(A, x, rhs);
                    const double error = relative_error(x, exact);
                    std::cout << std::setprecision(12) << "ablation_csv,"
                              << nx * ny << ',' << ratio << ',' << lines << ','
                              << filter << ',' << prepared << ','
                              << static_cast<int>(result.status) << ','
                              << result.iterations << ',' << residual << ','
                              << error << ',' << elapsed << ','
                              << setup_seconds << ',' << solve_seconds << ','
                              << pc.first_prolongation_nnz() << ','
                              << pc.hierarchy_level_sizes().size() << ','
                              << pc.finest_line_coverage() << ','
                              << pc.line_factor_fallback_levels() << '\n';
                    if (!prepared || result.status != SolverStatus::CONVERGED ||
                        residual > 1e-9 || error > 2e-3) return 1;
                }
            }
        }
        return 0;
    }
    run_case("chebyshev_matches_independent_polynomial", [] {
        FunctionalLinearOperator op(3, [](const Vector& x, Vector& y) {
            for (std::size_t i = 0; i < 3; ++i) y(i) = (1.0 + 2.0*i) * x(i);
        });
        for (std::size_t k = 1; k <= 4; ++k) {
            ChebyshevSmoother smoother({k, 1., 5., 1., 8});
            Vector x(3, 0.25), b(3, 1.);
            smoother.apply(op, b, x);
            for (std::size_t i = 0; i < 3; ++i) {
                const double lambda = 1.0 + 2.0*i;
                const double factor = std::cos(k * std::acos((3.0-lambda)/2.0)) /
                                      std::cosh(k * std::acosh(1.5));
                EXPECT_TRUE(std::abs(1.-lambda*x(i)-(1.-lambda*0.25)*factor) < 1e-13);
            }
        }
    });
    run_case("chebyshev_damping_keeps_representable_extreme_step", [] {
        for (const int exponent : {-1020,-1000,-920,-800,-500,0,500,800,920,1000,1020})
            for (const int damping_exponent : {-400,-128,-80,-16,0,16,80,128,400})
                for (const double sign : {-1.0,1.0}) {
                    const double lambda = std::scalbn(1.0, exponent);
                    const double damping = std::scalbn(1.0, damping_exponent);
                    const FunctionalLinearOperator op(1, [lambda](const Vector& in, Vector& out) {
                        out(0) = lambda * in(0);
                    });
                    Vector rhs(1), x(1);
                    rhs(0) = sign * lambda;
                    x(0) = 0.0;
                    ChebyshevSmoother({1,lambda,lambda,damping,8}).apply(op,rhs,x);
                    EXPECT_TRUE(x(0) == sign * damping);
                }
    });

    run_case("chebyshev_extreme_spectra_and_in_place_rhs", [] {
        for (const double scale : {1.0, std::ldexp(1.0, -1035), std::ldexp(1.0, 1023)}) {
            const double lower = scale > 1.0 ? 1.0 : 0.5;
            const double upper = lower + 0.5;
            const FunctionalLinearOperator op(3, [&](const Vector& x, Vector& y) {
                for (std::size_t i = 0; i < 3; ++i)
                    y(i) = (scale * (lower + 0.25 * i)) * x(i);
            });
            for (std::size_t degree = 1; degree <= 8; ++degree) {
                Vector x(3, 0.0), rhs(3, scale * 0.125);
                ChebyshevSmoother({degree, scale * lower, scale * upper, 1.0, 8})
                    .apply(op, rhs, x);
                const double midpoint = 0.5 * (lower + upper);
                for (std::size_t i = 0; i < 3; ++i) {
                    const double coefficient = lower + 0.25 * i;
                    const double factor = std::cos(degree * std::acos((midpoint - coefficient) / 0.25)) /
                                          std::cosh(degree * std::acosh(midpoint / 0.25));
                    EXPECT_TRUE(std::abs(x(i) - 0.125 * (1.0 - factor) / coefficient) < 2e-12);
                }
            }
        }
        const FunctionalLinearOperator op(2, [](const Vector& x, Vector& y) {
            y(0) = x(0);
            y(1) = 2.0 * x(1);
        });
        ChebyshevSmoother smoother({4, 1.0, 2.0, 1.0, 8});
        Vector aliased(2, 0.25), rhs = aliased, expected = aliased;
        smoother.apply(op, rhs, expected);
        smoother.apply(op, aliased, aliased);
        for (std::size_t i = 0; i < 2; ++i) EXPECT_TRUE(aliased(i) == expected(i));
    });
    run_case("bounded_sa_checks_the_original_aliased_rhs", [] {
        const auto matrix = SparseMatrix::from_sorted_csr(
            2, 2, {0, 1, 2}, {0, 1}, {2.0, 2.0});
        NativeSmoothedAggregationAMGPreconditioner pc(false, false);
        pc.configure_bounded_nonsymmetric_action(1.25);
        EXPECT_TRUE(pc.setup(matrix));
        const Vector rhs(2, 1.0);
        Vector expected(2, 0.0), aliased = rhs;
        EXPECT_TRUE(pc.apply(rhs, expected));
        EXPECT_TRUE(pc.apply(aliased, aliased));
        for (std::size_t i = 0; i < 2; ++i) {
            EXPECT_TRUE(expected(i) == 0.5);
            EXPECT_TRUE(aliased(i) == expected(i));
        }
    });
    run_case("native_sa_projects_finite_rhs_when_raw_sum_overflows", [] {
        const double largest = std::numeric_limits<double>::max();
        for (const std::size_t n : {2, 3, 7, 65, 257}) {
            SparseMatrix matrix(n, n);
            for (std::size_t i = 0; i < n; ++i) {
                if (i > 0) matrix.push_back(i, i - 1, -1.0);
                if (i + 1 < n) matrix.push_back(i, i + 1, -1.0);
                matrix.push_back(i, i, (i > 0) + (i + 1 < n));
            }
            matrix.finalize();
            NativeSmoothedAggregationAMGPreconditioner pc(true, false);
            EXPECT_TRUE(pc.setup(matrix));
            for (const double value : {-largest, -1e308, -2.0, 2.0, 1e308, largest}) {
                const Vector rhs(n, value);
                Vector solution(n);
                EXPECT_TRUE(pc.apply(rhs, solution));
                EXPECT_TRUE(solution.norm_inf() == 0.0);
            }
        }

        const auto matrix = SparseMatrix::from_sorted_csr(
            4, 4, {0, 2, 5, 8, 10}, {0, 1, 0, 1, 2, 1, 2, 3, 2, 3},
            {4.0, -4.0, -4.0, 8.0, -4.0, -4.0, 8.0, -4.0, -4.0, 4.0});
        NativeSmoothedAggregationAMGPreconditioner pc(true, false);
        EXPECT_TRUE(pc.setup(matrix));
        Vector rhs(4), reference(4);
        for (std::size_t i = 0; i < 4; ++i) rhs(i) = i % 2 ? 0.5 : 1.0;
        EXPECT_TRUE(pc.apply(rhs, reference));
        for (const double scale : {1e308, -1e308}) {
            Vector solution(4);
            EXPECT_TRUE(pc.apply(rhs * scale, solution));
            for (std::size_t i = 0; i < 4; ++i)
                EXPECT_TRUE(std::abs(solution(i) / scale - reference(i)) < 1e-14);
        }
    });
    run_case("sa_mis2_chebyshev_ablation", [&] {
        for (double ratio : {1., 16., 1000.}) {
            const auto A = laplacian(nx, ny, ratio, true);
            const auto exact = exact_solution(nx, ny);
            const auto rhs = rhs_of(A, exact);
            for (int mode = 0; mode < 5; ++mode) {
                LinearSolverRequest request;
                request.krylov = KrylovModel::FGMRES;
                request.gmres_restart = 35;
                request.preconditioner = PreconditionerModel::SmoothedAggregationAMG;
                request.aggregation_strength_profile = {0.25};
                request.sa_options.chebyshev_degree = mode == 0 || mode == 2 ? 0 : 3;
                request.sa_options.mis2_finest = mode == 2 || mode == 3;
                request.sa_options.normalized_strength = mode == 4;
                if (mode == 4) request.aggregation_strength_profile = {0.08};
                Vector out(A.n_rows());
                const auto t = std::chrono::steady_clock::now();
                const auto report = solve_linear_system(A, rhs, out,
                    LinearProblemKind::Diffusion, request, 250, 1e-10);
                const auto ms = std::chrono::duration<double, std::milli>(
                    std::chrono::steady_clock::now() - t).count();
                std::cout << "sa_mode=" << mode << " ratio=" << ratio
                          << " iterations=" << report.result.iterations
                          << " ms=" << ms << " residual=" << report.physical_residual_relative << '\n';
                EXPECT_TRUE(report.result.status == SolverStatus::CONVERGED);
                EXPECT_TRUE(physical_relative_residual(A, out, rhs) <= 1e-9);
                EXPECT_TRUE(relative_error(out, exact) <= 1e-7);
            }
        }
    });
    run_case("sa_guarded_refresh_rejects_rotated_strength", [] {
        auto A = laplacian(32, 24, 16., true);
        auto scaled = A;
        for (std::size_t i = 0; i < scaled.nnz(); ++i) scaled.values_data()[i] *= 2.;
        NativeSmoothedAggregationAMGPreconditioner pc(false, false);
        pc.configure_sa({3, true, false, true});
        pc.configure_aggregation_strength_profile({0.25});
        EXPECT_TRUE(pc.setup(A));
        EXPECT_TRUE(pc.update_values(scaled));
        EXPECT_TRUE(!pc.update_values(laplacian(32, 24, 16., false)));
        const auto known = exact_solution(32, 24);
        const auto rhs = rhs_of(scaled, known);
        Vector x(A.n_rows());
        const auto result = solve_fgmres(scaled, rhs, x, 35, 250, 1e-10, &pc, PrecisionPolicy{}, false);
        EXPECT_TRUE(result.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(physical_relative_residual(scaled, x, rhs) <= 1e-9);
        auto asym = scaled;
        for (auto k = asym.row_offsets_data()[0]; k < asym.row_offsets_data()[1]; ++k)
            if (asym.columns_data()[k] != 0) asym.values_data()[k] *= 0.8;
        EXPECT_TRUE(!pc.setup(asym));
        EXPECT_THROW(pc.configure_sa({5}), std::invalid_argument);
    });

    run_case("sa_workspace_reuse_and_cached_coarse_factor", [] {
        const auto A = laplacian(32, 24, 16., true);
        auto scaled = A;
        for (std::size_t k = 0; k < scaled.nnz(); ++k) scaled.values_data()[k] *= 2.;
        const auto exact = exact_solution(32, 24);
        const auto rhs = rhs_of(A, exact);
        const auto scaled_rhs = rhs_of(scaled, exact);
        NativeSmoothedAggregationAMGPreconditioner reused(false, false);
        NativeSmoothedAggregationAMGPreconditioner fresh(false, false);
        SAOptions options{3, true, false, true, 64};
        for (auto* pc : {&reused, &fresh}) {
            pc->configure_sa(options);
            pc->configure_aggregation_strength_profile({0.25});
            EXPECT_TRUE(pc->setup(A));
            EXPECT_TRUE(pc->hierarchy_level_sizes().back() <= 64);
        }
        Vector applied(A.n_rows()), expected(A.n_rows());
        Vector zero(A.n_rows(), 0.0);
        EXPECT_TRUE(reused.apply(rhs, applied));
        EXPECT_TRUE(reused.apply(zero, applied));
        EXPECT_TRUE(applied.norm_inf() == 0.0);
        auto alias = rhs;
        EXPECT_TRUE(reused.apply(alias, alias));
        EXPECT_TRUE(fresh.apply(rhs, expected));
        EXPECT_TRUE(relative_error(alias, expected) <= 1e-13);
        EXPECT_TRUE(reused.update_values(scaled));
        EXPECT_TRUE(fresh.setup(scaled));
        EXPECT_TRUE(reused.apply(scaled_rhs, applied));
        EXPECT_TRUE(fresh.apply(scaled_rhs, expected));
        EXPECT_TRUE(relative_error(applied, expected) <= 1e-12);
        Vector solution(A.n_rows());
        const auto result = solve_fgmres(scaled, scaled_rhs, solution, 35, 250, 1e-10,
                                         &reused, PrecisionPolicy{}, false);
        EXPECT_TRUE(result.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(physical_relative_residual(scaled, solution, scaled_rhs) <= 1e-9);
        EXPECT_TRUE(relative_error(solution, exact) <= 1e-7);
        // A changed coarsening policy invalidates the previously installed hierarchy.
        options.mis2_second_level = true;
        reused.configure_sa(options);
        EXPECT_TRUE(!reused.is_ready());
        EXPECT_TRUE(reused.setup(A));
        solution.fill(0.0);
        const auto report2 = solve_fgmres(A, rhs, solution, 35, 250, 1e-10,
                                          &reused, PrecisionPolicy{}, false);
        EXPECT_TRUE(report2.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(physical_relative_residual(A, solution, rhs) <= 1e-9);
        EXPECT_TRUE(relative_error(solution, exact) <= 1e-7);
        options.mis2_finest = false;
        EXPECT_THROW(reused.configure_sa(options), std::invalid_argument);
        options.mis2_finest = true;
        options.coarse_direct_limit = 129;
        EXPECT_THROW(reused.configure_sa(options), std::invalid_argument);
    });

    run_case("native_sa_aggregation_profile_controls_levels_and_preserves_oracle", [&] {
        const auto A = laplacian(48, 32, 16., true);
        const auto known = exact_solution(48, 32);
        const auto rhs = rhs_of(A, known);
        NativeSmoothedAggregationAMGPreconditioner legacy(false, false);
        NativeSmoothedAggregationAMGPreconditioner tuned(false, false);
        EXPECT_TRUE(legacy.setup(A));
        tuned.configure_aggregation_strength_profile({0.25});
        EXPECT_TRUE(tuned.setup(A));
        EXPECT_TRUE(tuned.hierarchy_level_sizes() == legacy.hierarchy_level_sizes());
        Vector old(A.n_rows(), 0.0), same(A.n_rows(), 0.0), current(A.n_rows(), 0.0);
        EXPECT_TRUE(legacy.apply(rhs, old));
        EXPECT_TRUE(tuned.apply(rhs, same));
        EXPECT_TRUE(relative_error(old, same) == 0.);
        EXPECT_THROW(tuned.configure_aggregation_strength_profile({1.0}), std::invalid_argument);
        EXPECT_THROW(tuned.configure_aggregation_strength_profile(
                         {std::numeric_limits<double>::quiet_NaN()}), std::invalid_argument);
        EXPECT_TRUE(tuned.apply(rhs, same));
        EXPECT_TRUE(relative_error(old, same) == 0.);
        EXPECT_TRUE(!tuned.update_values(A));

        tuned.configure_aggregation_strength_profile({0.0, 0.65});
        EXPECT_TRUE(!tuned.apply(rhs, current));
        EXPECT_TRUE(tuned.setup(A));
        const auto levels = tuned.hierarchy_level_sizes();
        EXPECT_TRUE(levels.size() >= 3);
        EXPECT_TRUE(levels[1] != legacy.hierarchy_level_sizes()[1]);
        NativeSmoothedAggregationAMGPreconditioner one_threshold(false, false);
        one_threshold.configure_aggregation_strength_profile({0.0});
        EXPECT_TRUE(one_threshold.setup(A));
        EXPECT_TRUE(one_threshold.hierarchy_level_sizes()[1] == levels[1]);
        EXPECT_TRUE(one_threshold.hierarchy_level_sizes() != levels);
        EXPECT_TRUE(std::abs(tuned.prolongation_row_sum_min() - 1.) < 1e-12);
        EXPECT_TRUE(std::abs(tuned.prolongation_row_sum_max() - 1.) < 1e-12);
        const auto result = solve_fgmres(A, rhs, current, 35, 250, 1e-9, &tuned);
        EXPECT_TRUE(result.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(physical_relative_residual(A, current, rhs) <= 1e-9);
        EXPECT_TRUE(relative_error(current, known) <= 1e-6);
        NativeBoomerAMGPreconditioner incompatible;
        EXPECT_THROW(incompatible.configure_aggregation_strength_profile({0.1}),
                     std::invalid_argument);

        LinearSolverRequest request;
        request.krylov = KrylovModel::FGMRES;
        request.preconditioner = PreconditionerModel::SmoothedAggregationAMG;
        request.aggregation_strength_profile = {0.0, 0.65};
        Vector out(A.n_rows(), 0.0);
        const auto report = solve_linear_system(A, rhs, out, LinearProblemKind::Diffusion,
                                                request, 250, 1e-9);
        EXPECT_TRUE(report.result.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(report.physical_residual_relative <= 1e-9);
        EXPECT_TRUE(relative_error(out, known) <= 1e-6);
        request.preconditioner = PreconditionerModel::Jacobi;
        EXPECT_THROW(solve_linear_system(A, rhs, out, LinearProblemKind::Diffusion,
                                         request, 250, 1e-9), std::invalid_argument);
    });

    run_case("reusable_native_sa_rebuilds_after_profile_or_coefficients_change", [] {
        const auto A = laplacian(48, 32, 16., true);
        const auto changed = laplacian(48, 32, 16., false);
        const auto known = exact_solution(48, 32);
        NativeSmoothedAggregationAMGPreconditioner pc(false, false);
        pc.configure_aggregation_strength_profile({0.25});
        ReusableGmresContext context(pc);
        const auto solve = [&](const SparseMatrix& op) {
            const auto rhs = rhs_of(op, known);
            Vector out(op.n_rows(), 0.0);
            const auto status = context.solve(op, rhs, out, 35, 250, 1e-10);
            EXPECT_TRUE(status.status == SolverStatus::CONVERGED);
            EXPECT_TRUE(physical_relative_residual(op, out, rhs) <= 1e-9);
            EXPECT_TRUE(relative_error(out, known) <= 1e-7);
        };
        solve(A);
        solve(A);
        EXPECT_TRUE(context.stats().full_setups == 1);
        EXPECT_TRUE(context.stats().unchanged_reuses == 1);
        pc.configure_aggregation_strength_profile({0.0, 0.65});
        solve(A);
        EXPECT_TRUE(context.stats().full_setups == 2);
        EXPECT_TRUE(context.stats().unchanged_reuses == 1);
        solve(changed);
        EXPECT_TRUE(context.stats().full_setups == 3);
        EXPECT_TRUE(context.stats().numeric_updates == 0);
        EXPECT_TRUE(pc.hierarchy_builds() == 3);
        pc.configure_aggregation_strength_profile({0.0, 0.65});
        solve(changed);
        EXPECT_TRUE(context.stats().full_setups == 3);
        EXPECT_TRUE(context.stats().unchanged_reuses == 2);
    });

    run_case("csr_line_graph_is_anisotropic_not_geometric", [&] {
        for (const bool strong_x : {false, true}) {
            const auto A = laplacian(nx, ny, 1e6, strong_x);
            AlgebraicLinePreconditioner lines;
            EXPECT_TRUE(lines.setup(A));
            EXPECT_TRUE(lines.covered_rows() >= A.n_rows() / 2);
            EXPECT_TRUE(lines.longest_line() == (strong_x ? nx : ny));
            Vector rhs(A.n_rows(), 1.0), z(A.n_rows(), 0.0);
            EXPECT_TRUE(lines.apply(rhs, z));
            const auto saved = z;
            EXPECT_TRUE(lines.apply(rhs, z));
            EXPECT_TRUE(relative_error(z, saved) < 1e-14);
            // Thomas forward/backward substitutions must work without a
            // temporary heap vector and when RHS/output alias.
            Vector in_place = rhs;
            EXPECT_TRUE(lines.apply(in_place, in_place));
            EXPECT_TRUE(relative_error(in_place, saved) < 1e-14);
            Vector varying(rhs.size(), 0.0), varied(rhs.size(), 0.0);
            for (std::size_t i = 0; i < varying.size(); ++i)
                varying(i) = 0.125 + static_cast<double>(i % 23);
            EXPECT_TRUE(lines.apply(varying, varied));
            Vector varied_alias = varying;
            EXPECT_TRUE(lines.apply(varied_alias, varied_alias));
            EXPECT_TRUE(relative_error(varied_alias, varied) < 1e-14);
            EXPECT_TRUE(lines.update_values(A));
            EXPECT_TRUE(lines.apply(rhs, z));
        }
    });

    run_case("anisotropy_portable_krylov_and_amg", [&] {
        for (const bool strong_x : {false, true}) {
            for (const double ratio : {1e3, 1e6}) {
                for (const auto pc : {
                       PreconditionerModel::AnisotropicLine,
                       PreconditionerModel::AnisotropicBoomerAMG,
                       PreconditionerModel::AnisotropicSmoothedAggregationAMG}) {
                    verify(nx, ny, ratio, strong_x, KrylovModel::FGMRES, pc);
                }
            }
        }
    });
    run_case("petsc_inspired_interpolation_preserves_constant_mode", [&] {
        const auto A = laplacian(nx, ny, 1e6, false);
        NativeAnisotropicSmoothedAggregationAMGPreconditioner amg;
        EXPECT_TRUE(amg.setup(A));
        EXPECT_TRUE(amg.finest_line_coverage() > A.n_rows() / 2);
        EXPECT_TRUE(amg.finest_longest_line() == ny);
        std::cout << "line_factor_fallback_levels="
                  << amg.line_factor_fallback_levels() << '\n';
        EXPECT_TRUE(amg.prolongation_row_sum_min() > 1.0 - 1e-9);
        EXPECT_TRUE(amg.prolongation_row_sum_max() < 1.0 + 1e-9);
    });
    run_case("rotated_direction_strong_graph_preserves_physical_solution", [&] {
        const auto A = diagonal_laplacian(nx, ny, 1e4);
        const auto exact = exact_solution(nx, ny);
        const auto rhs = rhs_of(A, exact);
        AlgebraicLinePreconditioner line_pc;
        EXPECT_TRUE(line_pc.setup(A));
        EXPECT_TRUE(line_pc.covered_rows() > A.n_rows() / 2);
        EXPECT_TRUE(line_pc.longest_line() >= std::min(nx, ny) / 2);
        for (auto kind : {PreconditionerModel::AnisotropicBoomerAMG,
                          PreconditionerModel::AnisotropicSmoothedAggregationAMG,
                          PreconditionerModel::AnisotropicLine}) {
            Vector x(A.n_rows(), 0.0);
            LinearSolverRequest request;
            request.krylov = KrylovModel::FGMRES;
            request.preconditioner = kind;
            request.gmres_restart = 40;
            const auto report = solve_linear_system(A, rhs, x,
                LinearProblemKind::PressurePoisson, request, 300, 1e-9);
            const double error = relative_error(x, exact);
            std::cout << "rotated_csv," << nx * ny << ',' << to_string(kind)
                      << ',' << report.result.iterations << ','
                      << report.physical_residual_relative << ',' << error << '\n';
            EXPECT_TRUE(report.result.status == SolverStatus::CONVERGED);
            EXPECT_TRUE(std::isfinite(report.physical_residual_relative) &&
                        report.physical_residual_relative <= 1e-9);
            EXPECT_TRUE(std::isfinite(error) && error <= 1e-4);
        }
    });
    run_case("non_anisotropic_line_fallback_and_numeric_reuse", [&] {
        const auto A = laplacian(nx, ny, 1.0, true);
        AlgebraicLinePreconditioner pc;
        EXPECT_TRUE(pc.setup(A));
        EXPECT_TRUE(pc.covered_rows() == 0);
        EXPECT_TRUE(pc.longest_line() == 1);
        const auto B = laplacian(nx, ny, 100.0, true);
        // Coefficients changed the strong-direction graph while keeping the
        // same CSR. This update is rejected without poisoning the old PC.
        EXPECT_TRUE(!pc.update_values(B));
        Vector rhs(B.n_rows(), 1.0), z(B.n_rows(), 0.0);
        EXPECT_TRUE(pc.apply(rhs, z));
        EXPECT_TRUE(z.is_valid());
        EXPECT_TRUE(pc.covered_rows() == 0);
        EXPECT_TRUE(pc.setup(B));
        EXPECT_TRUE(pc.covered_rows() >= B.n_rows() / 2);
    });
    run_case("automatic_krylov_pairing_and_spd_safety", [&] {
        const auto A = laplacian(nx, ny, 1.0, true);
        const auto features = measure_matrix_characteristics(A);
        LinearSolverRequest request;
        request.preconditioner = PreconditionerModel::AnisotropicBoomerAMG;
        const auto plan = select_linear_solver(
            LinearProblemKind::PressurePoisson, features, request);
        EXPECT_TRUE(plan.krylov == KrylovModel::FGMRES);
        request.krylov = KrylovModel::CG;
        EXPECT_THROW(select_linear_solver(
            LinearProblemKind::PressurePoisson, features, request),
            std::invalid_argument);
        request.krylov = KrylovModel::Auto;
        request.preconditioner = PreconditionerModel::AnisotropicSmoothedAggregationAMG;
        EXPECT_TRUE(select_linear_solver(LinearProblemKind::PressurePoisson,
                       features, request).krylov == KrylovModel::FGMRES);
    });
    run_case("numeric_refresh_failure_does_not_mutate_line_factorization", [&] {
        const auto A = laplacian(nx, ny, 1e3, true);
        AlgebraicLinePreconditioner lines;
        EXPECT_TRUE(lines.setup(A));
        Vector rhs(A.n_rows(), 1.0), original(A.n_rows(), 0.0), after(A.n_rows(), 0.0);
        EXPECT_TRUE(lines.apply(rhs, original));
        SparseMatrix unusable(A.n_rows(), A.n_cols());
        const auto* row = A.row_offsets_data();
        const auto* col = A.columns_data();
        const auto* val = A.values_data();
        for (std::size_t i = 0; i < A.n_rows(); ++i)
            for (std::size_t k = row[i]; k < row[i + 1]; ++k)
                unusable.push_back(i, col[k], col[k] == i ? 0.0 : val[k]);
        unusable.finalize();
        EXPECT_TRUE(!lines.update_values(unusable));
        EXPECT_TRUE(lines.apply(rhs, after));
        EXPECT_TRUE(relative_error(after, original) < 1e-14);
    });
    run_case("native_amg_numeric_update_is_still_available", [&] {
        const auto A = laplacian(nx, ny, 1e3, true);
        const auto B = laplacian(nx, ny, 1e4, true);
        NativeAnisotropicBoomerAMGPreconditioner amg;
        EXPECT_TRUE(amg.setup(A));
        EXPECT_TRUE(amg.update_values(B));
        EXPECT_TRUE(amg.hierarchy_builds() == 1);
        EXPECT_TRUE(amg.numeric_updates() == 1);
        EXPECT_TRUE(amg.finest_line_coverage() > A.n_rows() / 2);
        const auto exact = exact_solution(nx, ny);
        const auto rhs = rhs_of(B, exact);
        Vector solved(B.n_rows(), 0.0);
        const auto result = solve_fgmres(B, rhs, solved, 35, 250, 1e-9, &amg);
        EXPECT_TRUE(result.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(physical_relative_residual(B, solved, rhs) <= 1e-9);
        EXPECT_TRUE(relative_error(solved, exact) <= 1e-3);
        std::cout << "amg_numeric_refresh_fallbacks="
                  << amg.numeric_line_fallbacks() << '\n';
    });
    return run_all();
}