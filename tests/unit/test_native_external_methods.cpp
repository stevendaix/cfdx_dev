#include "cfdx/core/linalg/amg_preconditioner.h"
#include "cfdx/core/linalg/cg_solver.h"
#include "cfdx/core/linalg/gmres_solver.h"
#include "cfdx/core/linalg/galerkin_csr_product.h"
#include "cfdx/core/linalg/hypre_amg.h"
#include "cfdx/core/linalg/linear_solver_context.h"
#include "cfdx/core/linalg/linear_solver_dispatch.h"
#include "cfdx/core/linalg/native_fieldsplit.h"
#include "cfdx/core/linalg/mgr_preconditioner.h"
#include "common/test_harness.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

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

SparseMatrix budget_diffusion(double vertical) {
    constexpr std::size_t n=8;
    SparseMatrix a(n*n,n*n);
    for (std::size_t y=0;y<n;++y) for (std::size_t x=0;x<n;++x) {
        const auto i=y*n+x;
        if (x) a.push_back(i,i-1,-1.0);
        if (x+1<n) a.push_back(i,i+1,-1.0);
        if (y) a.push_back(i,i-n,-vertical);
        if (y+1<n) a.push_back(i,i+n,-vertical);
        a.push_back(i,i,2.25+2.0*vertical);
    }
    a.finalize();
    return a;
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
    run_case("filtered_sa_orphan_column_restores_distinct_anchors", [] {
        const std::vector<std::size_t> aggregate{0, 0, 1, 1, 2, 2};
        GalerkinCSRProduct::TransferRows P{
            {{1, 1.0}}, {{0, 1.0}}, {{0, 1.0}},
            {{0, 1.0}}, {{1, 1.0}}, {{1, 1.0}}};
        const auto matrix = make_poisson(6);
        GalerkinCSRProduct product;
        SparseMatrix before;
        EXPECT_TRUE(product.symbolic(matrix, P, 3));
        EXPECT_TRUE(product.numeric(matrix, P, before));
        // Column 2 has vanished, so its coarse row is structurally empty.
        EXPECT_TRUE(before.row_offsets_data()[2] == before.row_offsets_data()[3]);
        std::size_t repairs = 0;
        EXPECT_TRUE(restore_orphaned_aggregate_columns(aggregate, 3, P, repairs));
        EXPECT_TRUE(repairs == 3);
        for (std::size_t j = 0; j < 3; ++j) {
            EXPECT_TRUE(P[2 * j].size() == 1);
            EXPECT_TRUE(P[2 * j][0].first == j);
            EXPECT_NEAR(P[2 * j][0].second, 1.0, 0.0);
        }
        EXPECT_TRUE(product.symbolic(matrix, P, 3));
        SparseMatrix coarse;
        EXPECT_TRUE(product.numeric(matrix, P, coarse));
        Vector direction(3, 0.0);
        direction(2) = 1.0;
        const auto image = multiply(coarse, direction);
        EXPECT_TRUE(image(2) > 0.0);
        const auto repaired = P;
        EXPECT_TRUE(restore_orphaned_aggregate_columns(aggregate, 3, P, repairs));
        EXPECT_TRUE(repairs == 0 && P == repaired);
        EXPECT_TRUE(!restore_orphaned_aggregate_columns({0, 0, 1, 1, 1, 1}, 3, P, repairs));
    });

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
        EXPECT_TRUE(amg.refresh_staging_resize_events() == 1);
        const auto graph_copies = amg.refresh_staging_graph_copies();
        EXPECT_TRUE(graph_copies == amg.hierarchy_level_sizes().size());
        const auto updated_again = make_scaled_poisson(96, 1.5);
        solution.fill(0.0);
        const auto rhs_again = multiply(updated_again, exact);
        const auto repeated = context.solve(updated_again, rhs_again, solution, 300, 1e-10);
        EXPECT_TRUE(repeated.status == SolverStatus::CONVERGED);
        EXPECT_TRUE(relative_true_residual(updated_again, solution, rhs_again) < 1e-9);
        EXPECT_TRUE(amg.numeric_updates() == 2);
        EXPECT_TRUE(amg.hierarchy_builds() == 1);
        EXPECT_TRUE(amg.refresh_staging_resize_events() == 1);
        EXPECT_TRUE(amg.refresh_staging_graph_copies() == graph_copies);
    });

    run_case("native_boomer_strength_is_invariant_under_positive_rescaling", [] {
        const auto diffusion = [](double weak, double scale) {
            constexpr std::size_t n = 12;
            SparseMatrix matrix(n * n, n * n);
            for (std::size_t y = 0; y < n; ++y) {
                for (std::size_t x = 0; x < n; ++x) {
                    const auto i = y * n + x;
                    if (x > 0) matrix.push_back(i, i - 1, -scale);
                    if (x + 1 < n) matrix.push_back(i, i + 1, -scale);
                    if (y > 0) matrix.push_back(i, i - n, -scale * weak);
                    if (y + 1 < n) matrix.push_back(i, i + n, -scale * weak);
                    matrix.push_back(i, i, scale * (2.125 + 2.0 * weak));
                }
            }
            matrix.finalize();
            return matrix;
        };
        // Powers of two change only the exponent, not the strength ratios.
        constexpr double weak = 0.25 - 0x1p-22;
        constexpr double scale = 0x1p-36;
        const auto reference = diffusion(weak, 1.0);
        const auto scaled = diffusion(weak, scale);
        NativeBoomerAMGPreconditioner pc(false, false);
        EXPECT_TRUE(pc.setup(reference));
        EXPECT_TRUE(pc.hierarchy_level_sizes().size() > 1);
        Vector rhs(reference.n_rows(), 1.0), before(reference.n_rows(), 0.0);
        EXPECT_TRUE(pc.apply(rhs, before));
        EXPECT_TRUE(pc.update_values(scaled));
        EXPECT_TRUE(pc.hierarchy_builds() == 1 && pc.numeric_updates() == 1);

        Vector scaled_rhs(reference.n_rows(), scale), after(reference.n_rows(), 0.0);
        EXPECT_TRUE(pc.apply(scaled_rhs, after));
        EXPECT_NEAR((before - after).norm_inf(), 0.0, 1e-10);

        // A genuine threshold crossing at the small scale still rejects,
        // and must leave the preceding numeric factors untouched.
        EXPECT_TRUE(!pc.update_values(diffusion(0.25 + 0x1p-22, scale)));
        EXPECT_TRUE(pc.last_error().find("fine strength graph changed") != std::string::npos);
        Vector unchanged(reference.n_rows(), 0.0);
        EXPECT_TRUE(pc.apply(scaled_rhs, unchanged));
        EXPECT_TRUE((unchanged - after).norm_inf() == 0.0);
    });

    run_case("native_boomer_refresh_certifies_actual_zero_start_cg_budget", [] {
        const auto initial=budget_diffusion(0.25-0x1p-22);
        const auto crossing=budget_diffusion(0.25+0x1p-22);
        NativeBoomerAMGPreconditioner pc(false,true);
        EXPECT_TRUE(pc.setup(initial));
        Vector rhs(initial.n_rows(),1.0),before,after;
        EXPECT_TRUE(pc.apply(rhs,before));
        EXPECT_TRUE(!pc.update_values(crossing)); // no zero-start CG contract
        EXPECT_TRUE(!pc.update_values_for_zero_start_cg(crossing,{1,1e-12}));
        EXPECT_TRUE(pc.apply(rhs,after));
        EXPECT_TRUE((before-after).norm_inf()==0.0);
        EXPECT_TRUE(pc.update_values_for_zero_start_cg(crossing,{2000,1e-12}));
        EXPECT_TRUE(pc.hierarchy_builds()==1 && pc.numeric_updates()==1);
        Vector solution(rhs.size(),0.0);
        const auto result=solve_cg_prepared(
            crossing,rhs,solution,pc,2000,1e-12,PrecisionPolicy{},KrylovReductionPolicy{},nullptr);
        EXPECT_TRUE(result.status==SolverStatus::CONVERGED);
        EXPECT_TRUE(relative_true_residual(crossing,solution,rhs)<=1e-12);
    });

    for (const bool warm : {false, true}) {
        run_case(warm ? "native_boomer_cached_budget_cannot_cover_a_warm_start"
                      : "native_boomer_cached_budget_cannot_cover_a_tighter_solve", [warm] {
            const auto initial = budget_diffusion(0.25 - 0x1p-22);
            const auto crossing = budget_diffusion(0.5);
            NativeBoomerAMGPreconditioner reused(false, true), cold(false, true);
            ReusableCgContext context(reused), reference(cold);
            Vector rhs(initial.n_rows(), 1.0), x(rhs.size(), 0.0);
            EXPECT_TRUE(context.prepare(initial));
            EXPECT_TRUE(context.solve(crossing, rhs, x, 2000, 1e-12).status ==
                        SolverStatus::CONVERGED);
            EXPECT_TRUE(reused.hierarchy_builds() == 1 && reused.numeric_updates() == 1);

            // The identical zero-start request still needs no refresh.
            x.fill(0.0);
            EXPECT_TRUE(context.solve(crossing, rhs, x, 2000, 1e-12).status ==
                        SolverStatus::CONVERGED);
            EXPECT_TRUE(context.stats().unchanged_reuses == 1);

            // Same CSR and coefficients, but this request is outside the proof.
            x.fill(warm ? 0.25 : 0.0);
            Vector y = x;
            EXPECT_TRUE(reference.solve(crossing, rhs, y, 5, 1e-13).status ==
                        SolverStatus::CONVERGED);
            EXPECT_TRUE(context.solve(crossing, rhs, x, 5, 1e-13).status ==
                        SolverStatus::CONVERGED);
            EXPECT_TRUE(relative_true_residual(crossing, x, rhs) <= 1e-13);
            EXPECT_TRUE((x - y).norm_inf() == 0.0);
            EXPECT_TRUE(context.stats().unchanged_reuses == 1);
            EXPECT_TRUE(reused.hierarchy_builds() == 2 && reused.numeric_updates() == 1);
        });
    }

    run_case("native_boomer_budget_restriction_follows_the_active_hierarchy", [] {
        const auto initial = budget_diffusion(0.25 - 0x1p-22);
        const auto crossing = budget_diffusion(0.5);
        NativeBoomerAMGPreconditioner pc(false, true);
        ReusableCgContext context(pc);
        Vector rhs(initial.n_rows(), 1.0), x(rhs.size(), 0.0);
        EXPECT_TRUE(context.prepare(initial));
        EXPECT_TRUE(context.solve(crossing, rhs, x, 2000, 1e-12).status ==
                    SolverStatus::CONVERGED);
        // Failed staging must not lift the restriction on the active transfer.
        EXPECT_TRUE(!pc.update_values_for_zero_start_cg(crossing, {1, 1e-12}));
        x.fill(0.0);
        EXPECT_TRUE(context.solve(crossing, rhs, x, 3000, 1e-11).status ==
                    SolverStatus::CONVERGED);
        EXPECT_TRUE(context.stats().unchanged_reuses == 1 && pc.hierarchy_builds() == 1);

        // Only the start changes here: no zero-start bound is applicable.
        x.fill(0.25);
        EXPECT_TRUE(context.solve(crossing, rhs, x, 2000, 1e-12).status ==
                    SolverStatus::CONVERGED);
        EXPECT_TRUE(pc.hierarchy_builds() == 2 && pc.numeric_updates() == 1);
        // A full setup has no budget-dependent restriction.
        x.fill(0.25);
        EXPECT_TRUE(context.solve(crossing, rhs, x, 2000, 1e-12).status ==
                    SolverStatus::CONVERGED);
        EXPECT_TRUE(context.stats().unchanged_reuses == 2 && pc.hierarchy_builds() == 2);
    });

    run_case("native_boomer_rejects_rotated_strength_graph_and_rebuilds", [] {
        const auto diffusion=[](double ax,double ay,double scale) {
            constexpr std::size_t n=12;
            SparseMatrix A(n*n,n*n);
            for (std::size_t y=0;y<n;++y)
                for (std::size_t x=0;x<n;++x) {
                    const auto i=y*n+x;
                    if (x) A.push_back(i,i-1,-scale*ax);
                    if (x+1<n) A.push_back(i,i+1,-scale*ax);
                    if (y) A.push_back(i,i-n,-scale*ay);
                    if (y+1<n) A.push_back(i,i+n,-scale*ay);
                    A.push_back(i,i,scale*(1.+2.*ax+2.*ay));
                }
            A.finalize();
            return A;
        };
        const auto a=diffusion(1000.,1.,1.);
        const auto scaled=diffusion(1000.,1.,1.25);
        const auto rotated=diffusion(1.,1000.,1.25);
        NativeBoomerAMGPreconditioner pc(false,false);
        ReusablePreconditionerContext context(pc);
        EXPECT_TRUE(context.prepare(a));
        EXPECT_TRUE(pc.hierarchy_level_sizes().size()>1);
        EXPECT_TRUE(context.prepare(scaled));
        EXPECT_TRUE(pc.hierarchy_builds()==1 && pc.numeric_updates()==1);
        Vector rhs(a.n_rows(),1.0), before(a.n_rows(),0.0), after(a.n_rows(),0.0);
        EXPECT_TRUE(pc.apply(rhs,before));
        EXPECT_TRUE(!pc.update_values(rotated));
        EXPECT_TRUE(pc.last_error().find("fine strength graph changed")!=std::string::npos);
        EXPECT_TRUE(pc.hierarchy_builds()==1 && pc.numeric_updates()==1);
        EXPECT_TRUE(pc.apply(rhs,after));
        EXPECT_TRUE((before-after).norm_inf()==0.0);
        EXPECT_TRUE(context.prepare(rotated));
        EXPECT_TRUE(pc.hierarchy_builds()==2 && pc.numeric_updates()==1);
        Vector exact(a.n_rows(),1.0), b(a.n_rows(),0.0), x(a.n_rows(),0.0);
        rotated.matvec_into(exact,b);
        const auto result=solve_fgmres(rotated,b,x,30,300,1e-10,&pc,PrecisionPolicy{},false);
        EXPECT_TRUE(result.status==SolverStatus::CONVERGED);
        EXPECT_TRUE(relative_true_residual(rotated,x,b)<=1e-10);
    });

    run_case("native_amg_rebuilds_after_oblique_strength_rotation", [] {
        const auto diffusion = [](bool rotated) {
            constexpr std::size_t n = 12;
            SparseMatrix matrix(n * n, n * n);
            const double diagonal = rotated ? 0.01 : 1000.0;
            const double antidiagonal = rotated ? 1000.0 : 0.01;
            for (std::size_t y = 0; y < n; ++y) {
                for (std::size_t x = 0; x < n; ++x) {
                    const auto i = y * n + x;
                    if (x) matrix.push_back(i, i - 1, -0.5);
                    if (x + 1 < n) matrix.push_back(i, i + 1, -0.5);
                    if (y) matrix.push_back(i, i - n, -0.5);
                    if (y + 1 < n) matrix.push_back(i, i + n, -0.5);
                    if (x && y) matrix.push_back(i, i - n - 1, -diagonal);
                    if (x + 1 < n && y + 1 < n)
                        matrix.push_back(i, i + n + 1, -diagonal);
                    if (x + 1 < n && y)
                        matrix.push_back(i, i - n + 1, -antidiagonal);
                    if (x && y + 1 < n)
                        matrix.push_back(i, i + n - 1, -antidiagonal);
                    matrix.push_back(i, i, 3.0 + 2.0 * (diagonal + antidiagonal));
                }
            }
            matrix.finalize();
            return matrix;
        };
        const auto initial = diffusion(false);
        const auto rotated = diffusion(true);
        EXPECT_TRUE(initial.nnz() == rotated.nnz());
        EXPECT_TRUE(std::equal(initial.row_offsets_data(),
            initial.row_offsets_data() + initial.n_rows() + 1,
            rotated.row_offsets_data()));
        EXPECT_TRUE(std::equal(initial.columns_data(),
            initial.columns_data() + initial.nnz(), rotated.columns_data()));
        EXPECT_TRUE(!std::equal(initial.values_data(),
            initial.values_data() + initial.nnz(), rotated.values_data()));

        NativeBoomerAMGPreconditioner boomer(false, false);
        NativeAnisotropicSmoothedAggregationAMGPreconditioner sa;
        for (auto* pc : {static_cast<NativeAMGPreconditioner*>(&boomer),
                         static_cast<NativeAMGPreconditioner*>(&sa)}) {
            ReusablePreconditionerContext context(*pc);
            EXPECT_TRUE(context.prepare(initial));
            EXPECT_TRUE(pc->hierarchy_level_sizes().size() > 1);
            EXPECT_TRUE(context.prepare(initial));
            EXPECT_TRUE(context.stats().unchanged_reuses == 1);
            Vector probe(initial.n_rows(), 1.0), before, after;
            EXPECT_TRUE(pc->apply(probe, before));
            EXPECT_TRUE(!pc->update_values(rotated));
            EXPECT_TRUE(pc->last_error().find("fine strength graph changed") !=
                        std::string::npos);
            EXPECT_TRUE(pc->apply(probe, after));
            EXPECT_TRUE((before - after).norm_inf() == 0.0);
            EXPECT_TRUE(context.prepare(rotated));
            EXPECT_TRUE(context.stats().full_setups == 2);
            EXPECT_TRUE(pc->hierarchy_builds() == 2);
            Vector exact(rotated.n_rows());
            for (std::size_t i = 0; i < exact.size(); ++i)
                exact(i) = 1.0 + std::sin(0.13 * static_cast<double>(i));
            const auto rhs = multiply(rotated, exact);
            Vector solution(rotated.n_rows(), 0.0);
            const auto result = solve_fgmres(rotated, rhs, solution, 30, 300,
                1e-10, pc, PrecisionPolicy{}, false);
            EXPECT_TRUE(result.status == SolverStatus::CONVERGED);
            EXPECT_TRUE(relative_true_residual(rotated, solution, rhs) <= 1e-10);
        }
    });

    run_case("scalar_dispatch_reuses_native_hierarchy_and_certifies_residual", [] {
        const auto matrix = make_poisson(96);
        const auto updated = make_scaled_poisson(96, 1.25);
        Vector exact(96);
        for (std::size_t i = 0; i < exact.size(); ++i)
            exact(i) = std::cos(0.03 * static_cast<double>(i + 1));
        ScalarPreconditionerSession session;
        LinearSolverRequest request;
        request.krylov = KrylovModel::FGMRES;
        request.preconditioner = PreconditionerModel::NativeAMG;
        request.gmres_restart = 24;
        for (const auto* a : {&matrix, &matrix, &updated}) {
            const Vector rhs = multiply(*a, exact);
            Vector x(96, 0.0);
            const auto report = solve_linear_system(
                *a, rhs, x, LinearProblemKind::PressurePoisson, request, 300, 1e-10, &session);
            EXPECT_TRUE(report.result.status == SolverStatus::CONVERGED);
            EXPECT_TRUE(relative_true_residual(*a, x, rhs) <= 1e-10);
        }
        EXPECT_TRUE(session.stats().full_setups == 1);
        EXPECT_TRUE(session.stats().unchanged_reuses == 1);
        EXPECT_TRUE(session.stats().numeric_updates == 1);
        const auto* amg = dynamic_cast<const NativeAMGPreconditioner*>(session.implementation());
        EXPECT_TRUE(amg != nullptr);
        if (amg) {
            EXPECT_TRUE(amg->hierarchy_builds() == 1);
            EXPECT_TRUE(amg->numeric_updates() == 1);
        }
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

    run_case("projected_amg_neumann_coarse_pivot_is_scale_invariant", [] {
        for (const int exponent : {-55, 0, 200, 500, 900}) {
            const double scale = std::scalbn(1.0, exponent);
            for (const std::size_t n : {8, 16, 64}) {
                SparseMatrix matrix(n, n);
                Vector reference(n), state(n), ax(n);
                const double size = static_cast<double>(n);
                for (std::size_t i = 0; i < n; ++i) {
                    const bool left = i > 0;
                    const bool right = i + 1 < n;
                    matrix.push_back(i, i, (left + right) * scale);
                    if (left) matrix.push_back(i, i - 1, -scale);
                    if (right) matrix.push_back(i, i + 1, -scale);
                    reference(i) = (static_cast<double>(i) - (size - 1.0) * 0.5) / size;
                }
                matrix.finalize();
                const auto rhs = multiply(matrix, reference);
                FunctionalLinearOperator op(n, [&](const Vector& x, Vector& y) {
                    matrix.matvec_into(x, y);
                });
                MatrixFreeVcyclePreconditioner pc(
                    op, 0.7, 1, 1, 0.25, 25, AMGInterpolationPolicy::DirectCF,
                    true, true, AMGSmootherPolicy::DampedJacobi);
                state.fill(0.0);
                const auto solved = solve_cg(
                    matrix, rhs, state, pc, NullSpaceProjector::constant(n), 70, 1e-12);
                EXPECT_TRUE(solved.status == SolverStatus::CONVERGED);
                if (n == 64) EXPECT_TRUE(pc.coarse_size() < n);
                matrix.matvec_into(state, ax);
                double residual = 0.0, rhs_norm = 0.0, mean = 0.0;
                for (std::size_t i = 0; i < n; ++i) {
                    residual = std::max(residual, std::abs((ax(i) - rhs(i)) / scale));
                    rhs_norm = std::max(rhs_norm, std::abs(rhs(i) / scale));
                    mean += state(i) / size;
                }
                EXPECT_TRUE(rhs_norm > 0.0 && residual / rhs_norm <= 1e-12);
                EXPECT_NEAR(mean, 0.0, 1e-14);
            }

            // One global gauge cannot remove the two disconnected null modes.
            SparseMatrix split(4, 4);
            Vector rhs(4), state(4);
            for (std::size_t i = 0; i < 4; ++i) {
                split.push_back(i, i, scale);
                split.push_back(i, i ^ 1, -scale);
                rhs(i) = i % 2 == 0 ? scale : -scale;
            }
            split.finalize();
            FunctionalLinearOperator op(4, [&](const Vector& x, Vector& y) {
                split.matvec_into(x, y);
            });
            MatrixFreeVcyclePreconditioner pc(
                op, 0.7, 1, 1, 0.25, 1, AMGInterpolationPolicy::DirectCF,
                true, true, AMGSmootherPolicy::DampedJacobi);
            EXPECT_TRUE(pc.setup(split));
            EXPECT_TRUE(!pc.apply(rhs, state));
        }
    });

    return run_all();
}
