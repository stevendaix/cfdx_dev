#include "cfdx/core/linalg/cg_solver.h"
#include "cfdx/core/linalg/gmres_solver.h"
#include "cfdx/core/linalg/hypre_amg.h"
#include "cfdx/core/linalg/linear_solver_context.h"
#include "cfdx/core/linalg/linear_solver_dispatch.h"
#include "cfdx/core/linalg/native_fieldsplit.h"
#include "cfdx/core/linalg/mgr_preconditioner.h"
#include "common/test_harness.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>
#if defined(__x86_64__) && defined(__SSE2__)
#include <xmmintrin.h>
#endif

using namespace cfdx::core;
using namespace cfdx::testing;

namespace {

SparseMatrix make_poisson(std::size_t n) {
    SparseMatrix matrix(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        matrix.push_back(i, i, 2.0);
        if (i > 0) matrix.push_back(i, i - 1, -1.0);
        if (i + 1 < n) matrix.push_back(i, i + 1, -1.0);
    }
    matrix.finalize();
    return matrix;
}

SparseMatrix make_scaled_poisson(std::size_t n, double scale) {
    SparseMatrix matrix(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        matrix.push_back(i, i, 2.0 * scale);
        if (i > 0) matrix.push_back(i, i - 1, -scale);
        if (i + 1 < n) matrix.push_back(i, i + 1, -scale);
    }
    matrix.finalize();
    return matrix;
}

SparseMatrix make_small_pressure_chain(double scale, double shift) {
    SparseMatrix result(3, 3);
    result.push_back(0, 0, (1.0 + shift) * scale);
    result.push_back(0, 1, -scale);
    result.push_back(1, 0, -scale);
    result.push_back(1, 1, (2.0 + shift) * scale);
    result.push_back(1, 2, -scale);
    result.push_back(2, 1, -scale);
    result.push_back(2, 2, (1.0 + shift) * scale);
    result.finalize();
    return result;
}

SparseMatrix make_threshold_pressure_chain(int exponent, int perturbation,
                                          const std::array<std::size_t, 3>& p) {
    const double scale = std::scalbn(1.0, exponent);
    const double first = (1.0 - 0x1p-44 - 0x1p-53) * scale;
    const double center = (1.0 + 0x1p-44) * scale;
    double second = 0x1p-53;
    if (perturbation < 0) second = std::nextafter(second, 0.0);
    if (perturbation > 0) second = std::nextafter(second, 1.0);
    second *= scale;
    SparseMatrix m(3, 3);
    m.push_back(p[0], p[0], first);
    m.push_back(p[1], p[1], second);
    m.push_back(p[2], p[2], center);
    m.push_back(p[0], p[2], -first);
    m.push_back(p[2], p[0], -first);
    m.push_back(p[1], p[2], -second);
    m.push_back(p[2], p[1], -second);
    m.finalize();
    return m;
}

SparseMatrix make_two_field_system() {
    SparseMatrix matrix(4, 4);
    matrix.push_back(0, 0, 4.0); matrix.push_back(0, 1, 1.0);
    matrix.push_back(0, 2, 1.0);
    matrix.push_back(1, 0, 1.0); matrix.push_back(1, 1, 3.0);
    matrix.push_back(1, 3, 1.0);
    matrix.push_back(2, 0, 2.0); matrix.push_back(2, 2, 5.0);
    matrix.push_back(2, 3, 1.0);
    matrix.push_back(3, 1, 1.0); matrix.push_back(3, 2, 1.0);
    matrix.push_back(3, 3, 4.0);
    matrix.finalize();
    return matrix;
}

Vector multiply(const SparseMatrix& matrix, const Vector& x) {
    const auto values = matrix.matvec(x);
    Vector result(values.size());
    for (std::size_t i = 0; i < values.size(); ++i) result(i) = values[i];
    return result;
}

double relative_true_residual(const SparseMatrix& matrix,
                              const Vector& x,
                              const Vector& rhs) {
    const auto ax = matrix.matvec(x);
    double residual2 = 0.0;
    double rhs2 = 0.0;
    for (std::size_t i = 0; i < rhs.size(); ++i) {
        const double residual = rhs(i) - ax[i];
        residual2 += residual * residual;
        rhs2 += rhs(i) * rhs(i);
    }
    return std::sqrt(residual2 / std::max(rhs2, 1e-300));
}

} // namespace

int main() {
    run_case("amg_constant_mode_rejects_nonfinite_and_zero_operators", [] {
        NativeBoomerAMGPreconditioner amg(true);
        auto matrix = make_small_pressure_chain(1.0, 0.0);
        std::fill_n(matrix.values_data(), matrix.nnz(), -0.0);
        for (double value : {0.0, std::numeric_limits<double>::infinity(),
                             std::numeric_limits<double>::quiet_NaN()}) {
            matrix.values_data()[0] = value;
            matrix.values_data()[1] = -value;
            EXPECT_TRUE(!amg.setup(matrix));
            // Either CSR validation or the null-space gate must reject the
            // input, not a later pivot or smoother check.
            EXPECT_TRUE(amg.last_error().find("CSR") != std::string::npos);
        }
    });
#if defined(__x86_64__) && defined(__SSE2__)
    run_case("amg_constant_mode_preserves_stored_inputs_under_daz", [] {
        struct RestoreMxcsr {
            unsigned saved = _mm_getcsr();
            ~RestoreMxcsr() { _mm_setcsr(saved); }
        } restore;
        constexpr unsigned daz = 1u << 6, ftz = 1u << 15;
        const unsigned gradual = restore.saved & ~(daz | ftz);
        _mm_setcsr(gradual);
        const auto neumann = make_small_pressure_chain(0x1p-1074, 0.0);
        // ||A||_inf = 4s, ||A 1||_inf = t > 2^-44 * 4s. DAZ can
        // discard t before scaling. Load both matrices before changing modes.
        const double s = 0x1p-1022, t = 0x1p-1063;
        SparseMatrix anchored(3, 3);
        anchored.push_back(0, 0, s);
        anchored.push_back(0, 1, -s);
        anchored.push_back(0, 2, t);
        anchored.push_back(1, 0, -s);
        anchored.push_back(1, 1, 2 * s);
        anchored.push_back(1, 2, -s);
        anchored.push_back(2, 0, t);
        anchored.push_back(2, 1, -s);
        anchored.push_back(2, 2, s);
        anchored.finalize();
        NativeBoomerAMGPreconditioner amg(true);
        for (unsigned mode : {0u, daz, ftz, daz | ftz}) {
            _mm_setcsr(gradual | mode);
            EXPECT_TRUE(!amg.setup(anchored));
            EXPECT_TRUE(amg.last_error().find("null-space contract") != std::string::npos);
            // The exact Neumann matrix passes the null-space check, but the
            // existing finest-level diagonal guard still rejects this scale.
            EXPECT_TRUE(!amg.setup(neumann));
            EXPECT_TRUE(amg.last_error().find("diagonal") != std::string::npos);
        }
    });
#endif
    run_case("amg_constant_mode_boundary_is_independent_of_row_order", [] {
        // For b=2^-53, the exact defect is 2^-43 and the exact norm is
        // 2, before common scaling. Lowering b by one ULP makes the
        // predicate false; raising b makes it true.
        for (auto method : {NativeAMGMethod::BoomerStyle, NativeAMGMethod::SmoothedAggregation}) {
            for (int exponent : {-43, 0, 50, 900, 1023}) {
                std::array<std::size_t, 3> p{0, 1, 2};
                do {
                    NativeAMGPreconditioner warm(method, true);
                    EXPECT_TRUE(warm.setup(make_threshold_pressure_chain(exponent, 0, p)));
                    for (int change : {-1, 0, 1}) {
                        const auto matrix = make_threshold_pressure_chain(exponent, change, p);
                        const auto count = warm.numeric_updates();
                        NativeAMGPreconditioner cold(method, true);
                        EXPECT_TRUE(cold.setup(matrix) == (change >= 0));
                        EXPECT_TRUE(warm.update_values(matrix) == (change >= 0));
                        EXPECT_TRUE(warm.is_ready());
                        EXPECT_TRUE(warm.numeric_updates() == count + (change >= 0 ? 1 : 0));
                    }
                } while (std::next_permutation(p.begin(), p.end()));
            }
        }
    });

    run_case("amg_constant_mode_retains_subnormal_tail_in_exact_check", [] {
        const double scale = 0x1p1023;
        const double diag = (1.0 - 0x1p-44) * scale;
        const double edge = (0.5 + 0x1p-45) * scale;
        const double other_edge = 0.25 * scale;
        const double tiny = std::numeric_limits<double>::denorm_min();
        for (auto method : {NativeAMGMethod::BoomerStyle, NativeAMGMethod::SmoothedAggregation}) {
            for (double tail : {0.0, tiny, -tiny}) {
                // With zero tail, ||A1||/||A|| is exactly 2^-44.
                // Reusing the scaled FP64 values would lose both nonzero tails.
                SparseMatrix matrix(4, 4);
                matrix.push_back(0, 0, diag);
                matrix.push_back(0, 1, -edge);
                matrix.push_back(0, 2, -edge);
                matrix.push_back(0, 3, -tail);
                matrix.push_back(1, 0, -edge);
                matrix.push_back(1, 1, edge);
                matrix.push_back(2, 0, -edge);
                matrix.push_back(2, 2, edge + other_edge);
                matrix.push_back(2, 3, -other_edge);
                matrix.push_back(3, 0, -tail);
                matrix.push_back(3, 2, -other_edge);
                matrix.push_back(3, 3, other_edge);
                matrix.finalize();
                NativeAMGPreconditioner amg(method, true);
                EXPECT_TRUE(amg.setup(matrix) == (tail <= 0.0));
            }
        }
    });
    for (const int exponent : {-43, 0, 1022}) {
        run_case("amg_constant_mode_uses_relative_row_defect_" + std::to_string(exponent),
                 [exponent] {
            const double scale = std::scalbn(1.0, exponent);
            const auto neumann = make_small_pressure_chain(scale, 0.0);
            const auto anchored = make_small_pressure_chain(scale, 0.25);
            NativeBoomerAMGPreconditioner amg(true);
            EXPECT_TRUE(amg.setup(neumann));
            Vector rhs(3, 0.0), before;
            rhs(0) = scale;
            rhs(2) = -scale;
            if (exponent != 1022) EXPECT_TRUE(amg.apply(rhs, before));

            // A_anchored * 1 has a normalized infinity defect of 1/17 at
            // every scale. The rejected refresh must retain the old hierarchy.
            const auto updates = amg.numeric_updates();
            EXPECT_TRUE(!amg.update_values(anchored));
            EXPECT_TRUE(amg.is_ready());
            EXPECT_TRUE(amg.numeric_updates() == updates);
            if (exponent != 1022) {
                Vector after;
                EXPECT_TRUE(amg.apply(rhs, after));
                EXPECT_TRUE(after(0) == before(0));
                EXPECT_TRUE(after(1) == before(1));
                EXPECT_TRUE(after(2) == before(2));
                const double r0 = after(0) - after(1) - 1.0;
                const double r1 = 2.0 * after(1) - after(0) - after(2);
                const double r2 = after(2) - after(1) + 1.0;
                EXPECT_TRUE(std::hypot(r0, r1, r2) / std::sqrt(2.0) <= 1e-12);
            }
            if (exponent == 0) {
                NativeBoomerAMGPreconditioner nongauged(false);
                Vector correction;
                EXPECT_TRUE(nongauged.setup(anchored));
                EXPECT_TRUE(nongauged.apply(rhs, correction));
                EXPECT_TRUE(relative_true_residual(anchored, correction, rhs) <= 1e-12);
            }
        });
        run_case("amg_fresh_setup_rejects_anchored_constant_mode_" + std::to_string(exponent),
                 [exponent] {
            const auto anchored = make_small_pressure_chain(std::scalbn(1.0, exponent), 0.25);
            NativeBoomerAMGPreconditioner fresh(true);
            EXPECT_TRUE(!fresh.setup(anchored));
            EXPECT_TRUE(!fresh.is_ready());
        });
    }
    run_case("boomer_style_amg_reduces_true_residual", [] {
        const auto matrix = make_poisson(64);
        Vector rhs(64);
        for (std::size_t i = 0; i < rhs.size(); ++i)
            rhs(i) = (i % 3 == 0) ? 1.0 : -0.25;

        NativeBoomerAMGPreconditioner amg;
        Vector correction;
        EXPECT_TRUE(!amg.apply(rhs, correction));
        EXPECT_TRUE(!amg.last_error().empty());
        EXPECT_TRUE(amg.setup(matrix));
        EXPECT_TRUE(amg.is_ready());
        EXPECT_TRUE(amg.coarse_size() > 0);
        EXPECT_TRUE(amg.coarse_size() < matrix.n_rows());
        EXPECT_TRUE(amg.apply(rhs, correction));
        EXPECT_TRUE(correction.is_valid());
        EXPECT_TRUE(relative_true_residual(matrix, correction, rhs) < 1.0);
    });

    run_case("general_gmres_amg_accepts_negative_diagonal_operator", [] {
        // LSC/BFBT pressure approximations can be negative definite. They
        // are solved by GMRES, so the SPD/CG Jacobi certificate is inapplicable;
        // retain the signed-diagonal smoother on this explicit general path.
        SparseMatrix matrix(24, 24);
        for (std::size_t i = 0; i < 24; ++i) {
            matrix.push_back(i, i, -2.0);
            if (i > 0) matrix.push_back(i, i - 1, 1.0);
            if (i + 1 < 24) matrix.push_back(i, i + 1, 1.0);
        }
        matrix.finalize();
        NativeBoomerAMGPreconditioner amg(false, false);
        EXPECT_TRUE(amg.setup(matrix));
        Vector rhs(24, 1.0), correction(24, 0.0);
        EXPECT_TRUE(amg.apply(rhs, correction));
        EXPECT_TRUE(correction.is_valid());
    });

    run_case("cg_accepts_native_boomer_style_amg", [] {
        const auto matrix = make_poisson(96);
        Vector exact(96);
        for (std::size_t i = 0; i < exact.size(); ++i)
            exact(i) = std::sin(0.05 * static_cast<double>(i + 1));
        const Vector rhs = multiply(matrix, exact);

        NativeBoomerAMGPreconditioner amg;
        amg.configure(AMGMemoryPolicy::Balanced);
        Vector solution(96, 0.0);
        const auto result = solve_cg(matrix, rhs, solution, amg, 500, 1e-10);
        EXPECT_TRUE(result.status == SolverStatus::CONVERGED);
        const double amg_true_residual =
            relative_true_residual(matrix, solution, rhs);
        EXPECT_TRUE(amg_true_residual < 1e-8);
        EXPECT_NEAR(result.residual_relative, amg_true_residual, 1e-13);

        Vector native_solution(96, 0.0);
        const auto native = solve_cg(matrix, rhs, native_solution, 500, 1e-10);
        EXPECT_TRUE(native.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(relative_true_residual(matrix, native_solution, rhs) < 1e-8);
        EXPECT_TRUE((solution - native_solution).norm_inf() < 1e-7);
    });

    run_case("cg_accepts_native_smoothed_aggregation_amg", [] {
        const auto matrix = make_poisson(96);
        const auto updated = make_scaled_poisson(96, 1.25);
        Vector exact(96);
        for (std::size_t i = 0; i < exact.size(); ++i)
            exact(i) = std::sin(0.05 * static_cast<double>(i + 1));

        NativeSmoothedAggregationAMGPreconditioner amg;
        EXPECT_TRUE(std::string(amg.name()) ==
                    "NativeSmoothedAggregationAMG");
        EXPECT_TRUE(amg.method() == NativeAMGMethod::SmoothedAggregation);
        ReusableCgContext context(amg);

        Vector solution(96, 0.0);
        const Vector rhs = multiply(matrix, exact);
        const auto first = context.solve(
            matrix, rhs, solution, 300, 1e-10);
        EXPECT_TRUE(first.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(relative_true_residual(matrix, solution, rhs) < 1e-9);
        EXPECT_TRUE(context.stats().full_setups == 1);
        EXPECT_TRUE(amg.hierarchy_builds() == 1);

        solution.fill(0.0);
        const Vector updated_rhs = multiply(updated, exact);
        const auto refreshed = context.solve(
            updated, updated_rhs, solution, 300, 1e-10);
        EXPECT_TRUE(refreshed.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(relative_true_residual(
            updated, solution, updated_rhs) < 1e-9);
        EXPECT_TRUE(context.stats().numeric_updates == 1);
        EXPECT_TRUE(amg.numeric_updates() == 1);
        EXPECT_TRUE(amg.hierarchy_builds() == 1);
    });

    run_case("reusable_gmres_updates_amg_without_rebuilding_hierarchy", [] {
        const auto matrix = make_poisson(96);
        const auto updated = make_scaled_poisson(96, 1.25);
        Vector exact(96);
        for (std::size_t i = 0; i < exact.size(); ++i)
            exact(i) = std::cos(0.03 * static_cast<double>(i + 1));

        NativeBoomerAMGPreconditioner amg;
        ReusableGmresContext context(amg);
        KrylovControls controls;
        controls.adaptive_restart = false;
        controls.restart_min = 24;
        controls.restart_max = 24;

        Vector solution(96, 0.0);
        const Vector rhs = multiply(matrix, exact);
        const auto first = context.solve(
            matrix, rhs, solution, 24, 300, 1e-10, controls);
        EXPECT_TRUE(first.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(relative_true_residual(matrix, solution, rhs) < 1e-9);
        EXPECT_TRUE(context.stats().full_setups == 1);
        EXPECT_TRUE(amg.hierarchy_builds() == 1);
        const auto allocations = context.workspace_reallocations();

        solution.fill(0.0);
        const auto repeated = context.solve(
            matrix, rhs, solution, 24, 300, 1e-10, controls);
        EXPECT_TRUE(repeated.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(relative_true_residual(matrix, solution, rhs) < 1e-9);
        EXPECT_TRUE(context.stats().unchanged_reuses == 1);
        EXPECT_TRUE(context.workspace_reallocations() == allocations);
        EXPECT_TRUE(amg.hierarchy_builds() == 1);

        solution.fill(0.0);
        const Vector updated_rhs = multiply(updated, exact);
        const auto refreshed = context.solve(
            updated, updated_rhs, solution, 24, 300, 1e-10, controls);
        EXPECT_TRUE(refreshed.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(relative_true_residual(updated, solution, updated_rhs) < 1e-9);
        EXPECT_TRUE(context.stats().numeric_updates == 1);
        EXPECT_TRUE(amg.numeric_updates() == 1);
        EXPECT_TRUE(amg.hierarchy_builds() == 1);
    });

    run_case("reusable_cg_counts_already_converged_zero_iteration_solve", [] {
        const auto matrix = make_poisson(8);
        Vector exact(8);
        for (std::size_t i = 0; i < exact.size(); ++i)
            exact(i) = 0.1 * static_cast<double>(i + 1);
        const Vector rhs = multiply(matrix, exact);

        NativeBoomerAMGPreconditioner amg;
        ReusableCgContext context(amg);
        Vector solution = exact;
        const auto result = context.solve(matrix, rhs, solution, 100, 1e-12);

        EXPECT_TRUE(result.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(result.iterations == 0);
        EXPECT_NEAR(result.residual_relative, 0.0, 1e-14);
        EXPECT_TRUE(context.stats().solves == 1);
        EXPECT_TRUE(context.stats().full_setups == 0);
        EXPECT_TRUE(amg.hierarchy_builds() == 0);
    });

    run_case("reusable_cg_updates_amg_without_rebuilding_hierarchy", [] {
        const auto matrix = make_poisson(96);
        const auto updated = make_scaled_poisson(96, 1.25);
        Vector exact(96);
        for (std::size_t i = 0; i < exact.size(); ++i)
            exact(i) = std::sin(0.02 * static_cast<double>(i + 1));

        NativeBoomerAMGPreconditioner amg;
        ReusableCgContext context(amg);

        Vector solution(96, 0.0);
        const Vector rhs = multiply(matrix, exact);
        const auto first = context.solve(matrix, rhs, solution, 300, 1e-10);
        EXPECT_TRUE(first.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(relative_true_residual(matrix, solution, rhs) < 1e-9);
        EXPECT_TRUE(context.stats().full_setups == 1);
        EXPECT_TRUE(amg.hierarchy_builds() == 1);

        solution.fill(0.0);
        const auto repeated = context.solve(matrix, rhs, solution, 300, 1e-10);
        EXPECT_TRUE(repeated.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(relative_true_residual(matrix, solution, rhs) < 1e-9);
        EXPECT_TRUE(context.stats().unchanged_reuses == 1);
        EXPECT_TRUE(amg.hierarchy_builds() == 1);

        solution.fill(0.0);
        const Vector updated_rhs = multiply(updated, exact);
        const auto refreshed = context.solve(
            updated, updated_rhs, solution, 300, 1e-10);
        EXPECT_TRUE(refreshed.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(relative_true_residual(updated, solution, updated_rhs) < 1e-9);
        EXPECT_TRUE(context.stats().numeric_updates == 1);
        EXPECT_TRUE(context.stats().solves == 3);
        EXPECT_TRUE(amg.numeric_updates() == 1);
        EXPECT_TRUE(amg.hierarchy_builds() == 1);

        const auto resized = make_poisson(64);
        Vector resized_exact(64);
        for (std::size_t i = 0; i < resized_exact.size(); ++i)
            resized_exact(i) = std::cos(0.04 * static_cast<double>(i + 1));
        const Vector resized_rhs = multiply(resized, resized_exact);
        Vector resized_solution(64, 0.0);
        const auto rebuilt = context.solve(
            resized, resized_rhs, resized_solution, 300, 1e-10);
        EXPECT_TRUE(rebuilt.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(relative_true_residual(
            resized, resized_solution, resized_rhs) < 1e-9);
        EXPECT_TRUE(context.stats().full_setups == 2);
        EXPECT_TRUE(context.stats().solves == 4);
        EXPECT_TRUE(amg.hierarchy_builds() == 2);
    });

    run_case("solver_models_are_selected_by_problem_and_can_be_overridden", [] {
        const auto pressure = select_linear_solver(
            LinearProblemKind::PressurePoisson, 96);
        EXPECT_TRUE(pressure.krylov == KrylovModel::CG);
        EXPECT_TRUE(pressure.preconditioner == PreconditionerModel::NativeAMG);

        const auto momentum = select_linear_solver(
            LinearProblemKind::Momentum, 96);
        EXPECT_TRUE(momentum.krylov == KrylovModel::BiCGStab);
        EXPECT_TRUE(momentum.preconditioner == PreconditionerModel::ILU0);

        const auto coupled = select_linear_solver(
            LinearProblemKind::CoupledPressureVelocity, 512);
        EXPECT_TRUE(coupled.krylov == KrylovModel::FGMRES);
        EXPECT_TRUE(coupled.preconditioner ==
                    PreconditionerModel::CoupledBlockSchur);

        LinearSolverRequest mgr_request;
        mgr_request.krylov = KrylovModel::FGMRES;
        mgr_request.preconditioner = PreconditionerModel::MGR;
        const auto mgr_plan = select_linear_solver(
            LinearProblemKind::CoupledPressureVelocity, 512, mgr_request);
        EXPECT_TRUE(mgr_plan.krylov == KrylovModel::FGMRES);
        EXPECT_TRUE(mgr_plan.preconditioner == PreconditionerModel::MGR);

        mgr_request.preconditioner = PreconditionerModel::MGR;
        EXPECT_THROW(select_linear_solver(
            LinearProblemKind::Momentum, 96, mgr_request), std::invalid_argument);

        LinearSolverRequest request;
        request.krylov = KrylovModel::FGMRES;
        request.preconditioner = PreconditionerModel::GaussSeidel;
        const auto forced = select_linear_solver(
            LinearProblemKind::Momentum, 96, request);
        EXPECT_TRUE(forced.krylov == KrylovModel::FGMRES);
        EXPECT_TRUE(forced.preconditioner == PreconditionerModel::GaussSeidel);
        EXPECT_TRUE(!forced.automatic_krylov);
        EXPECT_TRUE(!forced.automatic_preconditioner);

        request.krylov = KrylovModel::LGMRES;
        EXPECT_THROW(select_linear_solver(
            LinearProblemKind::Momentum, 96, request), std::invalid_argument);

        request.krylov = KrylovModel::CG;
        request.preconditioner = PreconditionerModel::ILU0;
        EXPECT_THROW(select_linear_solver(
            LinearProblemKind::PressurePoisson, 96, request),
            std::invalid_argument);

        const auto identity = make_scalar_preconditioner(
            PreconditionerModel::None);
        EXPECT_TRUE(identity != nullptr);
        EXPECT_TRUE(std::string(identity->name()) == "Identity");

        LinearSolverRequest smoothed_request;
        smoothed_request.krylov = KrylovModel::CG;
        smoothed_request.preconditioner =
            PreconditionerModel::SmoothedAggregationAMG;
        const auto smoothed = select_linear_solver(
            LinearProblemKind::PressurePoisson, 96, smoothed_request);
        EXPECT_TRUE(smoothed.preconditioner ==
                    PreconditionerModel::SmoothedAggregationAMG);
        const auto smoothed_pc = make_scalar_preconditioner(
            PreconditionerModel::SmoothedAggregationAMG);
        EXPECT_TRUE(std::string(smoothed_pc->name()) ==
                    "NativeSmoothedAggregationAMG");

        EXPECT_THROW(select_linear_solver(
            LinearProblemKind::Momentum, 96, smoothed_request),
            std::invalid_argument);
    });

    run_case("selected_pressure_and_momentum_models_solve_their_systems", [] {
        const auto pressure_matrix = make_poisson(64);
        Vector exact(64);
        for (std::size_t i = 0; i < exact.size(); ++i)
            exact(i) = std::sin(0.04 * static_cast<double>(i + 1));
        const Vector pressure_rhs = multiply(pressure_matrix, exact);
        Vector pressure_solution(64, 0.0);
        const auto pressure = solve_linear_system(
            pressure_matrix, pressure_rhs, pressure_solution,
            LinearProblemKind::PressurePoisson, {}, 400, 1e-10);
        EXPECT_TRUE(pressure.result.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(relative_true_residual(
            pressure_matrix, pressure_solution, pressure_rhs) < 1e-9);

        SparseMatrix momentum_matrix(64, 64);
        for (std::size_t i = 0; i < 64; ++i) {
            momentum_matrix.push_back(i, i, 3.0);
            if (i > 0) momentum_matrix.push_back(i, i - 1, -1.25);
            if (i + 1 < 64) momentum_matrix.push_back(i, i + 1, -0.75);
        }
        momentum_matrix.finalize();
        const Vector momentum_rhs = multiply(momentum_matrix, exact);
        Vector momentum_solution(64, 0.0);
        const auto momentum = solve_linear_system(
            momentum_matrix, momentum_rhs, momentum_solution,
            LinearProblemKind::Momentum, {}, 400, 1e-10);
        EXPECT_TRUE(momentum.result.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(relative_true_residual(
            momentum_matrix, momentum_solution, momentum_rhs) < 1e-9);
    });

    run_case("fieldsplit_schur_variants_are_well_defined", [] {
        const auto matrix = make_two_field_system();
        Vector rhs(4);
        rhs(0) = 1.0; rhs(1) = -2.0; rhs(2) = 3.0; rhs(3) = 0.5;

        const std::vector<FieldSplitStrategy> strategies{
            FieldSplitStrategy::Additive,
            FieldSplitStrategy::DiagonalSchur,
            FieldSplitStrategy::LowerSchur,
            FieldSplitStrategy::UpperSchur,
            FieldSplitStrategy::FullSchur};
        for (const auto strategy : strategies) {
            NativeFieldSplitPreconditioner split({0, 1}, {2, 3}, strategy);
            Vector correction(4, 0.0);
            EXPECT_TRUE(split.setup(matrix));
            EXPECT_TRUE(split.apply(rhs, correction));
            EXPECT_TRUE(correction.is_valid());
            EXPECT_TRUE(std::string(split.name()).find("NativeFieldSplit") == 0);
            if (strategy == FieldSplitStrategy::FullSchur)
                EXPECT_TRUE(relative_true_residual(matrix, correction, rhs) < 1e-12);
        }
    });

    run_case("fieldsplit_diagonal_uses_petsc_schur_sign", [] {
        SparseMatrix matrix(2, 2);
        matrix.push_back(0, 0, 2.0);
        matrix.push_back(1, 1, 4.0);
        matrix.finalize();
        Vector rhs(2);
        rhs(0) = 6.0;
        rhs(1) = 8.0;

        NativeFieldSplitPreconditioner diagonal(
            {0}, {1}, FieldSplitStrategy::DiagonalSchur);
        Vector correction(2, 0.0);
        EXPECT_TRUE(diagonal.setup(matrix));
        EXPECT_TRUE(diagonal.apply(rhs, correction));
        EXPECT_NEAR(correction(0), 3.0, 1e-14);
        EXPECT_NEAR(correction(1), -2.0, 1e-14);

        NativeFieldSplitPreconditioner full(
            {0}, {1}, FieldSplitStrategy::FullSchur);
        EXPECT_TRUE(full.setup(matrix));
        EXPECT_TRUE(full.apply(rhs, correction));
        EXPECT_NEAR(correction(0), 3.0, 1e-14);
        EXPECT_NEAR(correction(1), 2.0, 1e-14);
    });

    run_case("gmres_uses_full_schur_fieldsplit", [] {
        const auto matrix = make_two_field_system();
        Vector exact(4);
        exact(0) = 1.0; exact(1) = -2.0; exact(2) = 0.5; exact(3) = 3.0;
        const Vector rhs = multiply(matrix, exact);

        NativeFieldSplitPreconditioner split(
            {0, 1}, {2, 3}, FieldSplitStrategy::FullSchur);
        Vector solution(4, 0.0);
        const auto result = solve_gmres(
            matrix, rhs, solution, 4, 20, 1e-12, &split);
        EXPECT_TRUE(result.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(relative_true_residual(matrix, solution, rhs) < 1e-11);
        EXPECT_TRUE((solution - exact).norm_inf() < 1e-10);
    });

    run_case("fieldsplit_rejects_overlap_without_stale_success", [] {
        const auto matrix = make_two_field_system();
        NativeFieldSplitPreconditioner split(
            {0, 1}, {2, 3}, FieldSplitStrategy::LowerSchur);
        EXPECT_TRUE(split.setup(matrix));

        SparseMatrix wrong_size(3, 3);
        wrong_size.push_back(0, 0, 1.0);
        wrong_size.push_back(1, 1, 1.0);
        wrong_size.push_back(2, 2, 1.0);
        wrong_size.finalize();
        EXPECT_TRUE(!split.setup(wrong_size));
        EXPECT_TRUE(!split.last_error().empty());
        Vector rhs(4, 1.0), correction(4, 0.0);
        EXPECT_TRUE(!split.apply(rhs, correction));
    });

    run_case("schur_core_clears_state_after_failed_setup", [] {
        const auto matrix = make_two_field_system();
        SchurComplementPreconditioner schur(
            {0, 1}, {2, 3}, SchurFactorization::Full);
        EXPECT_TRUE(schur.setup(matrix));

        SparseMatrix nonsquare(4, 3);
        nonsquare.push_back(0, 0, 1.0);
        nonsquare.finalize();
        EXPECT_TRUE(!schur.setup(nonsquare));
        Vector rhs(4, 1.0), correction(4, 0.0);
        EXPECT_TRUE(!schur.apply(rhs, correction));
    });

    run_case("matrix_characteristics_drive_elliptic_selection", [] {
        MatrixCharacteristics characteristics;
        characteristics.equations = 128;
        characteristics.average_nnz_per_row = 5.0;
        characteristics.numerically_symmetric = true;
        characteristics.diagonally_dominant = true;

        const auto plan = select_linear_solver(
            LinearProblemKind::PressurePoisson, characteristics);
        EXPECT_TRUE(plan.krylov == KrylovModel::CG);
        EXPECT_TRUE(plan.preconditioner == PreconditionerModel::NativeAMG);
        EXPECT_TRUE(plan.reason.find("symmetric diagonally-dominant") != std::string::npos);
    });

    run_case("matrix_characteristics_avoid_cg_without_spd_evidence", [] {
        MatrixCharacteristics characteristics;
        characteristics.equations = 128;
        characteristics.numerically_symmetric = false;
        characteristics.diagonally_dominant = false;

        const auto plan = select_linear_solver(
            LinearProblemKind::Diffusion, characteristics);
        EXPECT_TRUE(plan.krylov == KrylovModel::GMRES);
        EXPECT_TRUE(plan.preconditioner == PreconditionerModel::ILU0);
    });

    run_case("matrix_characteristics_select_flexible_transport_policy_when_scaled", [] {
        MatrixCharacteristics characteristics;
        characteristics.equations = 128;
        characteristics.strongly_scaled = true;
        const auto plan = select_linear_solver(
            LinearProblemKind::Momentum, characteristics);
        EXPECT_TRUE(plan.krylov == KrylovModel::FGMRES);
        EXPECT_TRUE(plan.preconditioner == PreconditionerModel::ILU0);
        EXPECT_TRUE(plan.reason.find("coefficient scaling") != std::string::npos);
    });

    run_case("matrix_characteristics_require_explicit_saddle_point_classification", [] {
        MatrixCharacteristics characteristics;
        characteristics.equations = 128;
        EXPECT_THROW(select_linear_solver(
            LinearProblemKind::CoupledPressureVelocity, characteristics),
            std::invalid_argument);
        characteristics.saddle_point = true;
        const auto plan = select_linear_solver(
            LinearProblemKind::CoupledPressureVelocity, characteristics);
        EXPECT_TRUE(plan.krylov == KrylovModel::FGMRES);
        EXPECT_TRUE(plan.preconditioner == PreconditionerModel::CoupledBlockSchur);
    });

    run_case("matrix_characteristics_reject_nonsquare_automatic_selection", [] {
        MatrixCharacteristics characteristics;
        characteristics.equations = 128;
        characteristics.square = false;
        EXPECT_THROW(select_linear_solver(
            LinearProblemKind::General, characteristics),
            std::invalid_argument);
    });

    return run_all();
}
