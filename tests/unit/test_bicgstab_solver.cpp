// M0.8-T05 — Tests for BiCGStab solver

#include "cfdx/core/linalg/bicgstab_solver.h"
#include "cfdx/core/linalg/sparse_matrix.h"
#include "cfdx/core/linalg/vector.h"
#include "common/test_harness.h"
#include <cmath>

using namespace cfdx::core;
using namespace cfdx::testing;

// Crée une matrice non symétrique (diagonale dominante).
SparseMatrix make_non_symmetric(std::size_t n) {
    SparseMatrix A(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        A.push_back(i, i, 4.0);
        if (i > 0) A.push_back(i, i - 1, -1.0);
        if (i + 1 < n) A.push_back(i, i + 1, -2.0);  // non symétrique
    }
    A.finalize();
    return A;
}

// Intentionally fails on the second application, after a first successful
// preconditioned direction. The returned failure must carry b-A*x, never an
// apparently converged all-zero diagnostic.
class RejectSecondAction final : public Preconditioner {
public:
    int setups = 0;
    bool setup(const SparseMatrix&) override { ++setups; return true; }
    bool apply(const Vector& r, Vector& z) const override {
        ++calls;
        if (calls == 2) return false;
        for (std::size_t i = 0; i < r.size(); ++i) z(i) = r(i);
        return true;
    }
    const char* name() const override { return "RejectSecondAction"; }
    mutable int calls = 0;
};

class RejectSetupAction final : public Preconditioner {
public:
    bool setup(const SparseMatrix&) override { ++setups; return false; }
    bool apply(const Vector&, Vector&) const override { return false; }
    const char* name() const override { return "RejectSetupAction"; }
    int setups = 0;
};

class CountSetupIdentity final : public Preconditioner {
public:
    bool setup(const SparseMatrix&) override { ++setups; return true; }
    bool apply(const Vector& r, Vector& z) const override { z = r; return true; }
    const char* name() const override { return "CountSetupIdentity"; }
    int setups = 0;
};

class SingleSetupIdentity final : public Preconditioner {
public:
    bool setup(const SparseMatrix&) override { return ++setups == 1; }
    bool apply(const Vector& r, Vector& z) const override { z = r; return true; }
    const char* name() const override { return "SingleSetupIdentity"; }
    int setups = 0;
};

int main() {
    run_case("bicgstab_sets_up_active_preconditioner_once", [] {
        const auto matrix = make_non_symmetric(5);
        const Vector exact(5, 1.0);
        const auto product = matrix.matvec(exact);
        Vector rhs(exact.size());
        for (std::size_t i = 0; i < exact.size(); ++i) rhs(i) = product[i];
        Vector plain(5, 0.0), conditioned(5, 0.0);
        CountSetupIdentity pc;
        const auto baseline = solve_bicgstab(matrix, rhs, plain, 200, 1e-12);
        const auto result = solve_bicgstab(matrix, rhs, conditioned, 200, 1e-12, &pc);
        EXPECT_TRUE(baseline.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(result.status == baseline.status && result.iterations == baseline.iterations);
        EXPECT_TRUE(result.residual == baseline.residual);
        for (std::size_t i = 0; i < exact.size(); ++i)
            EXPECT_TRUE(plain(i) == conditioned(i));
        EXPECT_TRUE(pc.setups == 1);

        // A satisfied warm start must not require a second setup either.
        const auto warm = solve_bicgstab(matrix, rhs, conditioned, 200, 1e-12, &pc);
        EXPECT_TRUE(warm.status == SolverStatus::CONVERGED && warm.iterations == 0);
        EXPECT_TRUE(pc.setups == 1);
    });

    run_case("bicgstab_duplicate_setup_must_not_reject_usable_preconditioner", [] {
        SparseMatrix a(1, 1);
        a.push_back(0, 0, 2.0);
        a.finalize();
        const Vector rhs(1, 8.0);
        Vector x(1, 0.0);
        SingleSetupIdentity pc;
        const auto result = solve_bicgstab(a, rhs, x, 20, 1e-12, &pc);
        EXPECT_TRUE(result.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(result.iterations == 1 && pc.setups == 1);
        EXPECT_TRUE(x(0) == 4.0 && result.residual == 0.0);
    });

    run_case("bicgstab_homogeneous_system_uses_initial_residual_scale", []() {
        const auto A = make_non_symmetric(5);
        Vector zero_rhs(5, 0.0), x(5, 0.0);
        for (std::size_t i=0; i<5; ++i) x(i)=static_cast<double>(i+1);
        const auto Ax_initial=A.matvec(x);
        double initial_residual=0.0;
        for (double v : Ax_initial) initial_residual+=v*v;
        initial_residual=std::sqrt(initial_residual);
        const auto result=solve_bicgstab(A,zero_rhs,x,200,1e-10);
        EXPECT_TRUE(result.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(result.iterations > 0);
        const auto Ax_final=A.matvec(x);
        double final_residual=0.0;
        for (double v : Ax_final) final_residual+=v*v;
        final_residual=std::sqrt(final_residual);
        EXPECT_TRUE(final_residual / initial_residual <= 1e-10);
        EXPECT_NEAR(result.residual_relative, final_residual / initial_residual, 1e-12);
    });
    run_case("bicgstab_zero_rhs_zero_initial_state_remains_converged", []() {
        const auto A = make_non_symmetric(5);
        Vector b(5, 0.0), x(5, 0.0);
        const auto result=solve_bicgstab(A,b,x,200,1e-10);
        EXPECT_TRUE(result.status == SolverStatus::CONVERGED);
        EXPECT_NEAR(result.residual_relative, 0.0, 1e-15);
        EXPECT_TRUE(result.iterations == 0);
    });
    run_case("bicgstab_solve_diagonal", []() {
        SparseMatrix A(3, 3);
        A.push_back(0, 0, 2.0);
        A.push_back(1, 1, 3.0);
        A.push_back(2, 2, 4.0);
        A.finalize();

        Vector b(3);
        b(0) = 2.0; b(1) = 6.0; b(2) = 12.0;

        Vector x(3, 0.0);
        auto result = solve_bicgstab(A, b, x);
        EXPECT_TRUE(result.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(result.iterations > 0);
        EXPECT_TRUE(result.residual_relative < 1e-10);
        EXPECT_NEAR(x(0), 1.0, 1e-10);
        EXPECT_NEAR(x(1), 2.0, 1e-10);
        EXPECT_NEAR(x(2), 3.0, 1e-10);
    });

    run_case("bicgstab_solve_non_symmetric", []() {
        const std::size_t n = 5;
        auto A = make_non_symmetric(n);

        Vector b(n);
        for (std::size_t i = 0; i < n; ++i) b(i) = 1.0;

        Vector x(n, 0.0);
        auto result = solve_bicgstab(A, b, x);
        EXPECT_TRUE(result.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(result.residual_relative < 1e-10);
        // Vérification : A x ≈ b.
        auto Ax = A.matvec(x);
        for (std::size_t i = 0; i < n; ++i) {
            EXPECT_NEAR(Ax[i], b(i), 1e-10);
        }
    });

    run_case("bicgstab_already_converged", []() {
        SparseMatrix A(2, 2);
        A.push_back(0, 0, 1.0);
        A.push_back(1, 1, 1.0);
        A.finalize();

        Vector b(2, 0.0);
        Vector x(2, 0.0);
        auto result = solve_bicgstab(A, b, x);
        EXPECT_TRUE(result.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(result.iterations == 0);
    });

    run_case("bicgstab_max_iter_reached", []() {
        SparseMatrix A(2, 2);
        A.push_back(0, 0, 1e10);
        A.push_back(1, 1, 1e-10);
        A.finalize();

        Vector b(2);
        b(0) = 1.0; b(1) = 1.0;
        Vector x(2, 0.0);
        auto result = solve_bicgstab(A, b, x, 1, 1e-20);
        EXPECT_TRUE(result.status == SolverStatus::CONVERGED ||
                    result.status == SolverStatus::MAX_ITER_REACHED);
    });

    run_case("bicgstab_dimension_mismatch", []() {
        SparseMatrix A(2, 2);
        A.push_back(0, 0, 1.0);
        A.push_back(1, 1, 1.0);
        A.finalize();

        Vector b(3);
        Vector x(2, 0.0);
        auto result = solve_bicgstab(A, b, x);
        EXPECT_TRUE(result.status == SolverStatus::NOT_APPLICABLE);
    });

    run_case("bicgstab_exact_nonsymmetric_3x3_reference_solution", []() {
        SparseMatrix A(3, 3);
        A.push_back(0, 0, 4.0); A.push_back(0, 1, 1.0);
        A.push_back(1, 0, -2.0); A.push_back(1, 1, 5.0); A.push_back(1, 2, 1.0);
        A.push_back(2, 0, 1.0); A.push_back(2, 1, -1.0); A.push_back(2, 2, 3.0);
        A.finalize();

        Vector x_exact(3);
        x_exact(0) = 1.0; x_exact(1) = -2.0; x_exact(2) = 0.5;
        const auto b_values = A.matvec(x_exact);
        Vector b(3);
        for (std::size_t i = 0; i < 3; ++i) b(i) = b_values[i];
        Vector x(3, 0.0);

        const auto result = solve_bicgstab(A, b, x, 100, 1e-12);
        EXPECT_TRUE(result.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(result.residual_relative < 1e-11);
        const auto Ax = A.matvec(x);
        double true_residual_sq = 0.0;
        double b_sq = 0.0;
        for (std::size_t i = 0; i < 3; ++i) {
            const double r = Ax[i] - b(i);
            true_residual_sq += r * r;
            b_sq += b(i) * b(i);
            EXPECT_TRUE(std::isfinite(x(i)));
            EXPECT_NEAR(x(i), x_exact(i), 1e-10);
        }
        EXPECT_TRUE(std::sqrt(true_residual_sq / b_sq) < 1e-9);
    });

    run_case("bicgstab_rejects_zero_diagonal_preconditioner", []() {
        SparseMatrix A(2, 2);
        A.push_back(0, 1, 1.0);
        A.push_back(1, 0, 1.0);
        A.finalize();

        Vector b(2, 1.0);
        Vector x(2, 0.0);
        const auto result = solve_bicgstab(A, b, x, 10, 1e-12);
        EXPECT_TRUE(result.status == SolverStatus::NOT_APPLICABLE);
    });

    run_case("bicgstab_breakdown_criteria_are_scale_invariant", []() {
        for (const double scale : {1.0, 1e-16, 1e16}) {
            SparseMatrix A(2, 2);
            A.push_back(0, 0, 4.0 * scale); A.push_back(0, 1, 1.0 * scale);
            A.push_back(1, 0, -2.0 * scale); A.push_back(1, 1, 5.0 * scale);
            A.finalize();
            Vector b(2); b(0) = 6.0 * scale; b(1) = 8.0 * scale;
            Vector x(2, 0.0);
            const auto result = solve_bicgstab(A, b, x, 20, 1e-10);
            EXPECT_TRUE(result.status == SolverStatus::CONVERGED);
            EXPECT_NEAR(x(0), 1.0, 1e-8);
            EXPECT_NEAR(x(1), 2.0, 1e-8);
            EXPECT_TRUE(result.residual_relative < 1e-10);
        }
    });

    run_case("bicgstab_mixed_precision_certifies_independent_fp64_residual", []() {
        SparseMatrix A(1, 1);
        A.push_back(0, 0, 1.0 + 1e-8);
        A.finalize();
        Vector b(1, 1.0);
        Vector x(1, 0.0);
        PrecisionPolicy precision;
        precision.enabled = true;
        precision.operator_precision = SolverPrecision::FP32;
        precision.reduction_precision = SolverPrecision::FP64;
        const auto result = solve_bicgstab(A, b, x, 10, 1e-12, nullptr, precision);
        const auto Ax64 = A.matvec(x);
        const double independent_residual = std::abs(b(0) - Ax64[0]);
        EXPECT_TRUE(result.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(independent_residual <= 1e-12);
        EXPECT_NEAR(result.residual, independent_residual, 1e-14);
    });


    run_case("bicgstab_preconditioner_apply_failure_reports_true_residual", []() {
        SparseMatrix A(3, 3);
        A.push_back(0, 0, 2.0);
        A.push_back(1, 1, 3.0);
        A.push_back(2, 2, 5.0);
        A.finalize();
        Vector b(3, 1.0), x(3, 0.0);
        RejectSecondAction pc;
        const auto result = solve_bicgstab(A, b, x, 100, 1e-12, &pc);
        EXPECT_TRUE(pc.calls == 2);
        EXPECT_TRUE(pc.setups == 1);
        EXPECT_TRUE(result.status == SolverStatus::NOT_APPLICABLE);
        EXPECT_TRUE(result.residual_relative > 0.0);
        const auto ax = A.matvec(x);
        double r2 = 0.0;
        for (std::size_t i = 0; i < 3; ++i) r2 += (b(i) - ax[i]) * (b(i) - ax[i]);
        EXPECT_NEAR(result.residual_relative, std::sqrt(r2 / 3.0), 1e-14);
    });
    run_case("bicgstab_setup_failure_and_already_converged_state", []() {
        const auto A = make_non_symmetric(5);
        Vector b(5, 1.0), x(5, 0.0);
        RejectSetupAction pc;
        const auto result = solve_bicgstab(A, b, x, 50, 1e-12, &pc);
        EXPECT_TRUE(result.status == SolverStatus::NOT_APPLICABLE);
        EXPECT_NEAR(result.residual_relative, 1.0, 1e-14);
        EXPECT_TRUE(pc.setups == 1);
        Vector already(5, 0.0), zero(5, 0.0);
        const auto solved = solve_bicgstab(A, zero, already, 50, 1e-12, &pc);
        EXPECT_TRUE(solved.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(pc.setups == 1);
    });

    return run_all();
}