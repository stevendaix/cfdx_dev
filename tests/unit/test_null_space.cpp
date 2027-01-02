#include "cfdx/core/linalg/cg_solver.h"
#include "cfdx/core/linalg/linear_solver_dispatch.h"
#include "cfdx/core/linalg/linear_solver_context.h"
#include "cfdx/core/linalg/null_space.h"
#include "cfdx/core/linalg/matrix_diagnostics.h"
#include "common/test_harness.h"

#if defined(__SSE2__) && defined(__x86_64__)
#include <xmmintrin.h>
#endif

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

using namespace cfdx::core;
using namespace cfdx::testing;

namespace {

SparseMatrix make_neumann_laplacian(std::size_t n, double scale = 1.0) {
    SparseMatrix matrix(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        matrix.push_back(
            i, i, scale * ((i == 0 || i + 1 == n) ? 1.0 : 2.0));
        if (i > 0) matrix.push_back(i, i - 1, -scale);
        if (i + 1 < n) matrix.push_back(i, i + 1, -scale);
    }
    matrix.finalize();
    return matrix;
}

Vector multiply(const SparseMatrix& matrix, const Vector& x) {
    const auto values = matrix.matvec(x);
    Vector result(values.size());
    for (std::size_t i = 0; i < values.size(); ++i) result(i) = values[i];
    return result;
}

double true_residual(const SparseMatrix& matrix,
                     const Vector& x,
                     const Vector& rhs) {
    const auto ax = matrix.matvec(x);
    double squared = 0.0;
    for (std::size_t i = 0; i < rhs.size(); ++i) {
        const double value = rhs(i) - ax[i];
        squared += value * value;
    }
    return std::sqrt(squared);
}

} // namespace

int main() {
    run_case("constant_projector_removes_mean", [] {
        const auto null_space = NullSpaceProjector::constant(4);
        Vector values(4);
        values(0) = 1.0;
        values(1) = 2.0;
        values(2) = 7.0;
        values(3) = 10.0;
        null_space.remove(values);
        EXPECT_NEAR(values(0) + values(1) + values(2) + values(3), 0.0, 1e-13);
        EXPECT_TRUE(null_space.component_norm(values) < 1e-13);
    });

    run_case("projector_checks_declared_modes_against_operator", [] {
        const auto singular = make_neumann_laplacian(4);
        const auto constant = NullSpaceProjector::constant(4);
        EXPECT_TRUE(constant.is_null_space(singular));
        EXPECT_TRUE(constant.operator_residual(singular) < 1e-14);

        SparseMatrix identity(4, 4);
        for (std::size_t i = 0; i < 4; ++i) identity.push_back(i, i, 1.0);
        identity.finalize();
        EXPECT_TRUE(!constant.is_null_space(identity));
        Vector rhs(4, 0.0);
        Vector solution(4, 0.0);
        EXPECT_TRUE(solve_cg(identity, rhs, solution, constant).status ==
                    SolverStatus::NOT_APPLICABLE);
    });

    run_case("null_space_operator_certificate_is_scale_invariant", [] {
        const auto constant = NullSpaceProjector::constant(2);
        const double expected = 1.0 / std::sqrt(2.0);
        for (const double scale : {1.0, 1e-200, 1e200,
                                   0.8 * std::numeric_limits<double>::max(),
                                   2048.0 * std::numeric_limits<double>::denorm_min()}) {
            SparseMatrix identity(2, 2);
            identity.push_back(0, 0, scale);
            identity.push_back(1, 1, scale);
            identity.finalize();
            // ||A q|| / ||A||_F = 1/sqrt(2) for A=scale*I2, ||q||=1.
            EXPECT_NEAR(constant.operator_residual(identity), expected, 1e-14);
            EXPECT_TRUE(!constant.is_null_space(identity));
            Vector rhs(2, 0.0), solution(2, 0.0);
            EXPECT_TRUE(solve_cg(identity, rhs, solution, constant).status ==
                        SolverStatus::NOT_APPLICABLE);

            const auto laplacian = make_neumann_laplacian(2, scale);
            EXPECT_TRUE(constant.is_null_space(laplacian));
            EXPECT_NEAR(constant.operator_residual(laplacian), 0.0, 1e-14);
        }
        SparseMatrix zero(2, 2);
        zero.finalize();
        EXPECT_TRUE(constant.is_null_space(zero));
        EXPECT_NEAR(constant.operator_residual(zero), 0.0, 0.0);
    });

    run_case("explicit_basis_normalization_handles_extreme_finite_directions", [] {
        for (const std::size_t n : {std::size_t(2), std::size_t(3), std::size_t(8)}) {
            for (double scale : {std::numeric_limits<double>::denorm_min(),
                                 4.0 * std::numeric_limits<double>::denorm_min(),
                                 1e-310, 1e-200, 1.0, 1e200,
                                 0.8 * std::numeric_limits<double>::max()}) {
                const NullSpaceProjector p({Vector(n, scale)});
                const double expected = 1.0 / std::sqrt(static_cast<double>(n));
                EXPECT_TRUE(p.basis()[0].is_valid());
                for (std::size_t i = 0; i < n; ++i)
                    EXPECT_NEAR(p.basis()[0](i), expected, 1e-14);
                SparseMatrix identity(n,n);
                for (std::size_t i = 0; i < n; ++i) identity.push_back(i,i,1.0);
                identity.finalize();
                EXPECT_NEAR(p.operator_residual(identity), expected, 1e-14);
                EXPECT_TRUE(!p.is_null_space(identity));
            }
        }
        // Independent, mixed-scale supplied modes must not create NaN or
        // silently certify the identity matrix. Truly dependent modes reject.
        Vector a(4,std::numeric_limits<double>::denorm_min());
        Vector b(4,0.8*std::numeric_limits<double>::max());
        b(2)=-b(2); b(3)=-b(3);
        const NullSpaceProjector p({a,b});
        EXPECT_TRUE(p.basis()[0].is_valid() && p.basis()[1].is_valid());
        EXPECT_NEAR(p.basis()[0].dot(p.basis()[1]),0.,1e-14);
        EXPECT_NEAR(p.basis()[0].norm2(),1.,1e-14);
        EXPECT_NEAR(p.basis()[1].norm2(),1.,1e-14);
        EXPECT_THROW(NullSpaceProjector({a,a}),std::invalid_argument);
    });

    run_case("anchored_pressure_chain_null_certificate_is_scale_invariant", [] {
        const auto constant = NullSpaceProjector::constant(3);
        // A/s is the three-cell Laplacian with a unit anchor at either end.
        // ||A q||^2 = s^2/3 and ||A||_F^2 = 13*s^2 for unit constant q.
        const double expected = 1.0 / std::sqrt(39.0);
        for (const double scale : {1.0, 1e-200, 1e200,
                                   0.4 * std::numeric_limits<double>::max(),
                                   2048.0 * std::numeric_limits<double>::denorm_min()}) {
            for (const bool reverse : {false, true}) {
                SparseMatrix matrix(3, 3);
                matrix.push_back(0, 0, reverse ? scale : 2.0 * scale);
                matrix.push_back(0, 1, -scale);
                matrix.push_back(1, 0, -scale);
                matrix.push_back(1, 1, 2.0 * scale);
                matrix.push_back(1, 2, -scale);
                matrix.push_back(2, 1, -scale);
                matrix.push_back(2, 2, reverse ? 2.0 * scale : scale);
                matrix.finalize();
                EXPECT_NEAR(constant.operator_residual(matrix), expected, 1e-14);
                EXPECT_TRUE(!constant.is_null_space(matrix));
                Vector rhs(3, 0.0), solution(3, 0.0);
                EXPECT_TRUE(solve_cg(matrix, rhs, solution, constant).status ==
                            SolverStatus::NOT_APPLICABLE);
            }
        }
    });

#if defined(__SSE2__) && defined(__x86_64__)
    run_case("null_space_operator_certificate_preserves_subnormals_with_daz", [] {
        constexpr unsigned denormals_are_zero = 1u << 6;
        constexpr unsigned flush_to_zero = 1u << 15;
        struct ScopedMxcsr {
            unsigned original = _mm_getcsr();
            ~ScopedMxcsr() { _mm_setcsr(original); }
        } restore;
        _mm_setcsr(restore.original & ~(denormals_are_zero | flush_to_zero));
        const auto mode = NullSpaceProjector::constant(2);
        const double normal = std::numeric_limits<double>::min();
        const double subnormal = normal / 4.0;
        SparseMatrix full_rank(2, 2), mixed(2, 2), genuine_kernel(2, 2);
        for (std::size_t i = 0; i < 2; ++i) {
            full_rank.push_back(i, i, subnormal);
            genuine_kernel.push_back(i, i, subnormal);
            genuine_kernel.push_back(i, 1 - i, -subnormal);
        }
        mixed.push_back(0, 0, normal);
        mixed.push_back(0, 1, -normal);
        mixed.push_back(1, 0, subnormal);
        full_rank.finalize();
        genuine_kernel.finalize();
        mixed.finalize();
        const double expected_full = 1.0 / std::sqrt(2.0);
        const double expected_mixed = 1.0 / std::sqrt(66.0);
        for (const unsigned flags : {0u, denormals_are_zero, flush_to_zero,
                                     denormals_are_zero | flush_to_zero}) {
            _mm_setcsr((restore.original & ~(denormals_are_zero | flush_to_zero)) | flags);
            EXPECT_NEAR(mode.operator_residual(full_rank), expected_full, 1e-14);
            EXPECT_NEAR(mode.operator_residual(mixed), expected_mixed, 1e-14);
            EXPECT_TRUE(!mode.is_null_space(full_rank));
            EXPECT_TRUE(!mode.is_null_space(mixed));
            EXPECT_TRUE(mode.is_null_space(genuine_kernel));
        }
    });
#endif

    run_case("basis_is_orthonormalized_and_validated", [] {
        Vector constant(4, 1.0);
        Vector alternating(4);
        alternating(0) = 1.0;
        alternating(1) = -1.0;
        alternating(2) = 1.0;
        alternating(3) = -1.0;
        const NullSpaceProjector null_space({constant, alternating});
        EXPECT_TRUE(null_space.basis_size() == 2);
        EXPECT_NEAR(null_space.basis()[0].dot(null_space.basis()[1]), 0.0, 1e-14);
        EXPECT_NEAR(null_space.basis()[0].norm2(), 1.0, 1e-14);
        EXPECT_NEAR(null_space.basis()[1].norm2(), 1.0, 1e-14);
        EXPECT_THROW(NullSpaceProjector({constant, constant}), std::invalid_argument);
        Vector wrong_dimension(3);
        EXPECT_THROW(null_space.remove(wrong_dimension), std::invalid_argument);
    });

    run_case("projected_cg_solves_singular_compatible_system", [] {
        const auto matrix = make_neumann_laplacian(5);
        Vector exact(5);
        exact(0) = -2.0;
        exact(1) = -1.0;
        exact(2) = 0.0;
        exact(3) = 1.0;
        exact(4) = 2.0;
        const Vector rhs = multiply(matrix, exact);
        const auto null_space = NullSpaceProjector::constant(5);

        Vector solution(5, 8.0);
        const auto result = solve_cg(
            matrix, rhs, solution, null_space, 100, 1e-12);
        EXPECT_TRUE(result.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(true_residual(matrix, solution, rhs) < 1e-11);
        EXPECT_TRUE(null_space.component_norm(solution) < 1e-12);
        EXPECT_TRUE((solution - exact).norm_inf() < 1e-10);
    });

    run_case("projected_cg_rejects_incompatible_rhs", [] {
        const auto matrix = make_neumann_laplacian(4);
        const auto null_space = NullSpaceProjector::constant(4);
        Vector rhs(4, 0.0);
        rhs(0) = 1.0;
        Vector solution(4, 0.0);
        const auto result = solve_cg(matrix, rhs, solution, null_space);
        EXPECT_TRUE(!null_space.is_compatible(rhs));
        EXPECT_TRUE(result.status == SolverStatus::NOT_APPLICABLE);
        EXPECT_NEAR(solution.norm2(), 0.0, 0.0);
    });


    run_case("projected_cg_initial_certificate_uses_unprojected_residual", [] {
        constexpr std::size_t n = 16;
        const auto null_space = NullSpaceProjector::constant(n);
        Vector exact(n);
        for (std::size_t i = 0; i < n; ++i)
            exact(i) = static_cast<double>(i) - 0.5 * (n - 1);

        for (const int exponent : {-55, -70}) {
            const double scale = std::ldexp(1.0, exponent);
            const auto matrix = make_neumann_laplacian(n, scale);
            const Vector compatible = multiply(matrix, exact);
            for (const bool warm_start : {false, true}) {
                Vector rhs = warm_start ? compatible : Vector(n, 0.0);
                for (std::size_t i = 0; i < n; ++i) rhs(i) += scale;
                // This component is tiny in absolute units, but it is
                // significant relative to the original equation's RHS.
                EXPECT_TRUE(null_space.is_compatible(rhs));
                Vector solution = warm_start ? exact : Vector(n, 0.0);
                const auto result = solve_cg(
                    matrix, rhs, solution, null_space, 32, 1e-12);
                const double residual =
                    true_residual(matrix, solution, rhs) / rhs.norm2();
                EXPECT_TRUE(result.status != SolverStatus::CONVERGED);
                EXPECT_TRUE(residual > 0.1);
                EXPECT_NEAR(result.residual_relative, residual, 1e-12);
            }

            Vector exact_start = exact;
            const auto result = solve_cg(
                matrix, compatible, exact_start, null_space, 32, 1e-12);
            EXPECT_TRUE(result.status == SolverStatus::CONVERGED);
            EXPECT_TRUE(result.iterations == 0);
            EXPECT_NEAR(true_residual(matrix, exact_start, compatible),
                        0.0, 0.0);
        }
    });

    run_case("matrix_diagnostics_and_explicit_scaling", [] {
        SparseMatrix A(3, 3);
        A.push_back(0, 0, 1.0e-8);
        A.push_back(0, 1, -2.0e-8);
        A.push_back(1, 0, -1.0e3);
        A.push_back(1, 1, 2.0e3);
        A.push_back(2, 2, 3.0);
        A.finalize();

        const auto diagnostics = diagnose_matrix(A, 1e-10);
        EXPECT_TRUE(diagnostics.finite);
        EXPECT_TRUE(diagnostics.empty_rows == 0);
        EXPECT_TRUE(diagnostics.empty_columns == 0);
        EXPECT_TRUE(diagnostics.missing_diagonal == 0);
        EXPECT_TRUE(diagnostics.isolated_dofs == 1);
        EXPECT_TRUE(diagnostics.connected_components == 2);
        EXPECT_TRUE(diagnostics.diagonal_dynamic_range > 1e11);

        const auto pathologies = classify_matrix_pathologies(diagnostics);
        EXPECT_TRUE(pathologies.size() >= 1);
        EXPECT_TRUE(std::string(to_string(pathologies.back())) != "none");

        const auto scaled = scale_matrix(A, MatrixScaling::RowColumn);
        EXPECT_TRUE(scaled.applied);
        EXPECT_TRUE(scaled.row_scale[0] > 1.0e7);
        EXPECT_TRUE(scaled.row_scale[1] < 1.0e-3);
        // Column 0 also carries the O(1e3) entry A(1,0), so its maximum sets
        // the scale to exactly 1e-3 rather than the tiny A(0,0) magnitude.
        EXPECT_NEAR(scaled.column_scale[0], 1.0e-3, 1.0e-15);
        EXPECT_TRUE(std::isfinite(scaled.matrix(0, 1)));
    });

    run_case("failure_classification_is_diagnostic_only", [] {
        SparseMatrix A(2, 2);
        A.push_back(0, 0, 1.0);
        A.push_back(0, 1, -1.0);
        A.push_back(1, 0, -1.0);
        A.push_back(1, 1, 1.0);
        A.finalize();

        auto diagnostics = diagnose_matrix(A);
        SolverResult max_iter;
        max_iter.status = SolverStatus::MAX_ITER_REACHED;
        max_iter.residual = 1.0;
        max_iter.residual_relative = 1.0;
        max_iter.min_true_residual = 1.0;
        max_iter.max_true_residual = 1.01;

        EXPECT_TRUE(classify_solver_failure(max_iter, diagnostics, true, 0.95) ==
                    SolverFailureClass::Stagnation);
        EXPECT_TRUE(classify_solver_failure(max_iter, diagnostics, false) ==
                    SolverFailureClass::IncompatibleRhs);

        SolverResult diverged;
        diverged.status = SolverStatus::DIVERGED;
        diverged.residual = 10.0;
        diverged.residual_relative = 10.0;
        EXPECT_TRUE(classify_solver_failure(diverged, diagnostics) ==
                    SolverFailureClass::Divergence);
        EXPECT_TRUE(std::string(to_string(SolverFailureClass::MatrixPathology)) ==
                    "matrix_pathology");
    });

    run_case("dispatcher_exposes_constant_pressure_null_space", [] {
        const auto matrix = make_neumann_laplacian(5);
        Vector exact(5);
        exact(0) = -1.0;
        exact(1) = -0.5;
        exact(2) = 0.0;
        exact(3) = 0.5;
        exact(4) = 1.0;
        const Vector rhs = multiply(matrix, exact);
        Vector solution(5, 3.0);

        LinearSolverRequest request;
        request.krylov = KrylovModel::CG;
        request.preconditioner = PreconditionerModel::Jacobi;
        request.null_space = NullSpaceModel::Constant;
        const auto report = solve_linear_system(
            matrix, rhs, solution, LinearProblemKind::PressurePoisson,
            request, 100, 1e-12);
        EXPECT_TRUE(report.plan.null_space == NullSpaceModel::Constant);
        EXPECT_TRUE(report.plan.preconditioner == PreconditionerModel::Jacobi);
        EXPECT_TRUE(report.result.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(true_residual(matrix, solution, rhs) < 1e-11);
        EXPECT_TRUE(std::string(to_string(report.plan.null_space)) == "constant");

        EXPECT_THROW(select_linear_solver(
            LinearProblemKind::Momentum, matrix.n_rows(), request),
            std::invalid_argument);
    });

    run_case("projected_cg_automatically_uses_native_amg", [] {
        constexpr std::size_t n = 65;
        const auto matrix = make_neumann_laplacian(n);
        Vector exact(n);
        for (std::size_t i = 0; i < n; ++i)
            exact(i) = static_cast<double>(i) -
                       0.5 * static_cast<double>(n - 1);
        const Vector rhs = multiply(matrix, exact);
        Vector solution(n, 4.0);

        LinearSolverRequest request;
        request.null_space = NullSpaceModel::Constant;
        const auto report = solve_linear_system(
            matrix, rhs, solution, LinearProblemKind::PressurePoisson,
            request, 300, 1e-10);
        EXPECT_TRUE(report.plan.krylov == KrylovModel::CG);
        EXPECT_TRUE(report.plan.preconditioner == PreconditionerModel::NativeAMG);
        EXPECT_TRUE(report.result.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(true_residual(matrix, solution, rhs) < 1e-8);
        EXPECT_TRUE(NullSpaceProjector::constant(n).component_norm(solution) < 1e-10);
    });

    run_case("projected_cg_supports_smoothed_aggregation_amg", [] {
        constexpr std::size_t n = 65;
        const auto matrix = make_neumann_laplacian(n);
        Vector exact(n);
        for (std::size_t i = 0; i < n; ++i) {
            const double coordinate = static_cast<double>(i) /
                                      static_cast<double>(n - 1);
            exact(i) = std::cos(2.0 * 3.14159265358979323846 * coordinate);
        }
        NullSpaceProjector::constant(n).remove(exact);
        const Vector rhs = multiply(matrix, exact);
        Vector solution(n, -3.0);

        LinearSolverRequest request;
        request.krylov = KrylovModel::CG;
        request.preconditioner = PreconditionerModel::SmoothedAggregationAMG;
        request.null_space = NullSpaceModel::Constant;
        const auto report = solve_linear_system(
            matrix, rhs, solution, LinearProblemKind::PressurePoisson,
            request, 300, 1e-10);
        EXPECT_TRUE(report.plan.preconditioner ==
                    PreconditionerModel::SmoothedAggregationAMG);
        EXPECT_TRUE(report.result.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(true_residual(matrix, solution, rhs) < 1e-8);
        EXPECT_TRUE(NullSpaceProjector::constant(n).component_norm(solution) < 1e-10);
    });

    run_case("singular_amg_reuses_hierarchy_for_numeric_updates", [] {
        constexpr std::size_t n = 65;
        const auto matrix = make_neumann_laplacian(n);
        const auto scaled_matrix = make_neumann_laplacian(n, 1.25);
        const auto null_space = NullSpaceProjector::constant(n);
        Vector exact(n);
        for (std::size_t i = 0; i < n; ++i)
            exact(i) = static_cast<double>(i) -
                       0.5 * static_cast<double>(n - 1);

        NativeSmoothedAggregationAMGPreconditioner preconditioner(true);
        EXPECT_TRUE(preconditioner.uses_constant_null_space());
        ReusableCgContext context(preconditioner);
        Vector solution(n, 0.0);
        const Vector rhs = multiply(matrix, exact);
        const auto first = context.solve(
            matrix, rhs, solution, 300, 1e-10, {}, {}, &null_space);
        EXPECT_TRUE(first.status == SolverStatus::CONVERGED);

        solution.fill(2.0);
        const Vector scaled_rhs = multiply(scaled_matrix, exact);
        const auto second = context.solve(
            scaled_matrix, scaled_rhs, solution, 300, 1e-10,
            {}, {}, &null_space);
        EXPECT_TRUE(second.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(true_residual(scaled_matrix, solution, scaled_rhs) < 1e-8);
        EXPECT_TRUE(context.stats().full_setups == 1);
        EXPECT_TRUE(context.stats().numeric_updates == 1);
        EXPECT_TRUE(context.stats().solves == 2);
        EXPECT_TRUE(preconditioner.hierarchy_builds() == 1);
        EXPECT_TRUE(preconditioner.numeric_updates() == 1);
    });

    run_case("singular_amg_application_is_symmetric_positive_on_projected_space", [] {
        constexpr std::size_t n = 65;
        const auto matrix = make_neumann_laplacian(n);
        const auto null_space = NullSpaceProjector::constant(n);
        Vector left(n);
        Vector right(n);
        for (std::size_t i = 0; i < n; ++i) {
            left(i) = std::sin(0.17 * static_cast<double>(i));
            right(i) = std::cos(0.11 * static_cast<double>(i));
        }
        null_space.remove(left);
        null_space.remove(right);

        for (const auto method : {NativeAMGMethod::BoomerStyle,
                                  NativeAMGMethod::SmoothedAggregation}) {
            NativeAMGPreconditioner preconditioner(method, true);
            EXPECT_TRUE(preconditioner.setup(matrix));
            Vector applied_left(n);
            Vector applied_right(n);
            EXPECT_TRUE(preconditioner.apply(left, applied_left));
            EXPECT_TRUE(preconditioner.apply(right, applied_right));
            const double lhs = left.dot(applied_right);
            const double rhs = right.dot(applied_left);
            const double scale = std::max({1.0, std::abs(lhs), std::abs(rhs)});
            EXPECT_NEAR(lhs, rhs, 1e-11 * scale);
            EXPECT_TRUE(left.dot(applied_left) > 0.0);
            EXPECT_TRUE(right.dot(applied_right) > 0.0);
            EXPECT_TRUE(null_space.component_norm(applied_left) < 1e-12);
            EXPECT_TRUE(null_space.component_norm(applied_right) < 1e-12);
        }
    });

    run_case("reusable_cg_certifies_original_warm_residual", [] {
        constexpr double bridge = 0x1p-46;
        constexpr double anchor = 0x1p-44;
        constexpr double amplitude = 0x1p+45;
        constexpr double tolerance = 1e-12;
        const auto matrix_with_anchor = [](double shift) {
            SparseMatrix matrix(4,4);
            matrix.push_back(0,0,1.0+shift);
            matrix.push_back(1,1,1.0+bridge+shift);
            matrix.push_back(2,2,1.0+bridge);
            matrix.push_back(3,3,1.0);
            for (std::size_t row=0; row<3; ++row) {
                const double coupling = row==1 ? bridge : 1.0;
                matrix.push_back(row,row+1,-coupling);
                matrix.push_back(row+1,row,-coupling);
            }
            matrix.finalize();
            return matrix;
        };
        const auto projection = NullSpaceProjector::constant(4);
        IdentityPreconditioner preconditioner;
        ReusableCgContext context(preconditioner);
        Vector x(4,-amplitude);
        x(0)=x(1)=amplitude;

        // Exact solution of the truly singular compatible system: no
        // preconditioner initialization or Krylov iteration is necessary.
        Vector compatible(4,0.0);
        compatible(1)=1.0;
        compatible(2)=-1.0;
        const auto positive = context.solve(
            matrix_with_anchor(0.0), compatible, x, 20, tolerance, {}, {}, &projection);
        EXPECT_TRUE(positive.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(positive.iterations == 0);
        EXPECT_TRUE(context.stats().full_setups == 0);

        // The small anchor passes the approximate kernel guard, yet the
        // true residual is exactly (1,1,1,1), which projection would erase.
        const auto almost_singular = matrix_with_anchor(anchor);
        Vector rhs(4,0.0);
        rhs(0)=1.0; rhs(1)=2.0; rhs(2)=-2.0; rhs(3)=-1.0;
        EXPECT_TRUE(projection.is_null_space(almost_singular));
        EXPECT_TRUE(projection.is_compatible(rhs));
        EXPECT_NEAR(true_residual(almost_singular,x,rhs),2.0,0.0);
        const auto negative = context.solve(
            almost_singular, rhs, x, 20, tolerance, {}, {}, &projection);
        EXPECT_TRUE(negative.status != SolverStatus::CONVERGED);
        EXPECT_NEAR(negative.residual_relative,2.0/std::sqrt(10.0),1e-14);

        rhs(0)+=1.0;
        EXPECT_TRUE(!projection.is_compatible(rhs));
        const auto incompatible = context.solve(
            almost_singular, rhs, x, 20, tolerance, {}, {}, &projection);
        EXPECT_TRUE(incompatible.status == SolverStatus::NOT_APPLICABLE);
    });
    return run_all();
}
