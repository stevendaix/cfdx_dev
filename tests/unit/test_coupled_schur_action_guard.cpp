#include "cfdx/core/linalg/coupled_amg_schur.h"
#include "cfdx/physics/steady_incompressible_solver.h"
#include "cfdx/core/linalg/sparse_matrix.h"
#include "cfdx/core/linalg/vector.h"
#include "common/test_harness.h"

#include <cmath>
#include <iostream>
#include <limits>

using namespace cfdx::core;
using namespace cfdx::testing;

int main() {
    // Auu is coupled across cells. Its exact inverse is NOT the local M^-1;
    // choosing C~D*M^-1*G makes the approximate Schur nearly singular,
    // although the physical monolithic A is well-defined. A truncated
    // Schur action then produces a spectacular A*M^-1*r amplification.
    SparseMatrix A(8, 8);
    for (std::size_t i = 0; i < 6; ++i)
        A.push_back(i, i, 2.0);
    A.push_back(0, 1, -1.0);
    A.push_back(1, 0, -1.0);
    for (std::size_t i = 0; i < 2; ++i) {
        A.push_back(i, 6 + i, 1.0);
        A.push_back(6 + i, i, 1.0);
        A.push_back(6 + i, 6 + i, 0.500001);
    }
    A.finalize();
    Vector rhs(8, 0.0);
    rhs(6) = 1.0;
    rhs(7) = -0.3;
    run_case("default_guard_does_not_change_existing_action", [&] {
        CoupledBlockSchurOptions options;
        CoupledBlockSchurAMGPreconditioner pre(2, options);
        EXPECT_TRUE(pre.setup(A));
        Vector z(8, 0.0);
        EXPECT_TRUE(pre.apply(rhs, z));
        EXPECT_TRUE(z.is_valid());
    });
    run_case("catastrophic_image_is_refused_without_fallback", [&] {
        CoupledBlockSchurOptions options;
        options.max_action_amplification = 1e3;
        CoupledBlockSchurAMGPreconditioner pre(2, options);
        EXPECT_TRUE(pre.setup(A));
        Vector z(8, 0.0);
        EXPECT_TRUE(!pre.apply(rhs, z));
        for (std::size_t i = 0; i < z.size(); ++i)
            EXPECT_TRUE(z(i) == 0.0);
    });
    run_case("normal_stable_action_passes_optin_guard", [&] {
        SparseMatrix B(8, 8);
        for (std::size_t i = 0; i < 6; ++i) B.push_back(i, i, 2.0);
        for (std::size_t i = 0; i < 2; ++i) {
            B.push_back(i, 6 + i, 1.0);
            B.push_back(6 + i, i, 1.0);
            B.push_back(6 + i, 6 + i, 2.0);
        }
        B.finalize();
        CoupledBlockSchurOptions options;
        options.max_action_amplification = 1e3;
        CoupledBlockSchurAMGPreconditioner pre(2, options);
        EXPECT_TRUE(pre.setup(B));
        Vector z(8, 0.0);
        EXPECT_TRUE(pre.apply(rhs, z));
        EXPECT_TRUE(z.is_valid());
    });
    run_case("invalid_guard_threshold_rejected_at_setup", [&] {
        CoupledBlockSchurOptions options;
        options.max_action_amplification = -1.0;
        CoupledBlockSchurAMGPreconditioner pre(2, options);
        EXPECT_TRUE(!pre.setup(A));
    });
    run_case("three block Jacobi passes preserve the pressure operator and refine velocity", [] {
        SparseMatrix a(8, 8);
        for (std::size_t i = 0; i < 8; ++i) a.push_back(i, i, 2.0);
        a.push_back(0, 1, -1.0);
        a.push_back(1, 0, -1.0);
        // The back-substitution uses the velocity sweeps, even with no D action.
        a.push_back(0, 6, 1.0);
        a.finalize();
        CoupledBlockSchurOptions options;
        CoupledBlockSchurAMGPreconditioner base(2, options);
        options.three_velocity_sweeps_experimental = true;
        CoupledBlockSchurAMGPreconditioner candidate(2, options);
        EXPECT_TRUE(base.setup(a));
        EXPECT_TRUE(candidate.setup(a));
        const auto& s0 = base.schur_matrix();
        const auto& s1 = candidate.schur_matrix();
        EXPECT_TRUE(s0.nnz() == s1.nnz());
        for (std::size_t i = 0; i < s0.nnz(); ++i)
            EXPECT_TRUE(s0.values_data()[i] == s1.values_data()[i]);
        const Vector rhs = [] { Vector r(8, 0.0); r(0) = 2.0; r(6) = 2.0; return r; }();
        Vector x0(8, 0.0), x1(8, 0.0);
        EXPECT_TRUE(base.apply(rhs, x0));
        EXPECT_TRUE(candidate.apply(rhs, x1));
        EXPECT_TRUE(x0(6) == x1(6));
        EXPECT_NEAR(x0(0), 0.5, 1e-12);
        EXPECT_NEAR(x0(1), 0.0, 1e-12);
        EXPECT_NEAR(x1(0), 0.625, 1e-12);
        EXPECT_NEAR(x1(1), 0.25, 1e-12);
    });
    run_case("three velocity sweeps reject untested factorizations", [&] {
        CoupledBlockSchurOptions options;
        options.three_velocity_sweeps_experimental = true;
        options.factorization = CoupledSchurFactorization::Diagonal;
        CoupledBlockSchurAMGPreconditioner candidate(2, options);
        EXPECT_TRUE(!candidate.setup(A));
    });
    run_case("nested_schur_guard_checks_actual_vector_even_if_converged", [&] {
        SolverResult reported{};
        reported.status = SolverStatus::CONVERGED;
        reported.residual = 1e-14;
        reported.residual_relative = 1e-12;
        Vector valid(2, 0.0);
        EXPECT_TRUE(cfdx::physics::nested_schur_pressure_solve_usable(
            reported, valid, 2));
        EXPECT_TRUE(!cfdx::physics::nested_schur_pressure_solve_usable(
            reported, valid, 3));
        valid(1) = std::numeric_limits<double>::quiet_NaN();
        EXPECT_TRUE(!cfdx::physics::nested_schur_pressure_solve_usable(
            reported, valid, 2));
        valid(1) = 0.0;
        reported.residual_relative = std::numeric_limits<double>::infinity();
        EXPECT_TRUE(!cfdx::physics::nested_schur_pressure_solve_usable(
            reported, valid, 2));
        reported.residual_relative = 1e-12;
        reported.status = SolverStatus::MAX_ITER_REACHED;
        EXPECT_TRUE(cfdx::physics::nested_schur_pressure_solve_usable(
            reported, valid, 2));
        reported.status = SolverStatus::DIVERGED;
        EXPECT_TRUE(!cfdx::physics::nested_schur_pressure_solve_usable(
            reported, valid, 2));
    });
    std::cout << "Schur catastrophic action guard PASS\n";
    return run_all();
}
