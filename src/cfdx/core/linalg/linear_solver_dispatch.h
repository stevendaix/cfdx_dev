#pragma once

#include "cfdx/core/linalg/advanced_preconditioners.h"
#include "cfdx/core/linalg/anisotropic_line_amg.h"
#include "cfdx/core/linalg/anisotropy_analysis.h"
#include "cfdx/core/linalg/algebraic_line_preconditioner.h"
#include "cfdx/core/linalg/coupled_amg_schur.h"
#include "cfdx/core/linalg/bicgstab_solver.h"
#include "cfdx/core/linalg/gmres_solver.h"
#include "cfdx/core/linalg/hypre_amg.h"
#include "cfdx/core/linalg/linear_solver_models.h"
#include "cfdx/core/linalg/linear_system_capture.h"
#include "cfdx/core/linalg/vanka_patch_preconditioner.h"
#include "cfdx/core/linalg/matrix_diagnostics.h"
#include "cfdx/core/linalg/null_space.h"
#include "cfdx/core/linalg/linear_solver_context.h"
#include "cfdx/core/linalg/projected_gmres.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>

namespace cfdx::core {

struct LinearSolveReport {
    SolverResult result;
    LinearSolverPlan plan;
    double physical_residual_relative = std::numeric_limits<double>::quiet_NaN();
    LinearScalingModel applied_scaling = LinearScalingModel::None;
    std::string anisotropy_json;  // empty unless explicitly requested
    std::string preconditioner_error; // error from an optional failed native AMG setup
};

inline double physical_residual_norm(
    const SparseMatrix& matrix,
    const Vector& solution,
    const Vector& rhs) {
    const auto ax = matrix.matvec(solution);
    double norm = 0.0;
    for (std::size_t i = 0; i < ax.size(); ++i)
        norm = std::hypot(norm, ax[i] - rhs(i));
    return norm;
}

inline double physical_relative_residual(
    const SparseMatrix& matrix,
    const Vector& solution,
    const Vector& rhs) {
    return physical_residual_norm(matrix, solution, rhs) /
        std::max(rhs.norm2(), 1e-300);
}

// V26: more accurate residual to construct a correction right-hand side.
// It is NOT the final stopping certificate: after a trial correction the
// original FP64 A*x-b residual is checked independently and must strictly
// decrease. Long double does not change the stored FP64 solution or matrix.
inline bool extended_precision_original_residual(
    const SparseMatrix& matrix, const Vector& solution,
    const Vector& rhs, Vector& residual)
{
    if (matrix.n_rows() != matrix.n_cols() ||
        matrix.n_rows() != rhs.size() || solution.size() != rhs.size() ||
        residual.size() != rhs.size()) return false;
    for (std::size_t i = 0; i < rhs.size(); ++i) {
        long double ax = 0.0L;
        for (std::uint32_t k = matrix.row_offsets_data()[i];
             k < matrix.row_offsets_data()[i + 1]; ++k) {
            const auto c = matrix.columns_data()[k];
            const double a = matrix.values_data()[k];
            const double x = solution(c);
            if (!std::isfinite(a) || !std::isfinite(x)) return false;
            ax += static_cast<long double>(a) * static_cast<long double>(x);
        }
        if (!std::isfinite(rhs(i))) return false;
        const long double ri = static_cast<long double>(rhs(i)) - ax;
        if (!std::isfinite(ri) ||
            std::abs(ri) > std::numeric_limits<double>::max()) return false;
        residual(i) = static_cast<double>(ri);
    }
    return true;
}

inline MatrixScaling to_matrix_scaling(LinearScalingModel model) {
    switch (model) {
        case LinearScalingModel::None: return MatrixScaling::None;
        case LinearScalingModel::Row: return MatrixScaling::Row;
        case LinearScalingModel::Column: return MatrixScaling::Column;
        case LinearScalingModel::RowColumn: return MatrixScaling::RowColumn;
        case LinearScalingModel::SymmetricDiagonal: return MatrixScaling::SymmetricDiagonal;
    }
    throw std::invalid_argument("unknown linear scaling model");
}

// Reusable CG on an equilibrated SPD system.  A normal ReusableCgContext
// sees only the matrix supplied by the caller; without this transform, a
// pressure request with scaling!=None silently solves the ORIGINAL matrix.
// Keep one AMG hierarchy across consecutive *scaled* matrices, then certify
// on the unscaled physical operator. A small scaled residual alone is never
// enough to claim convergence.
inline SolverResult solve_reusable_scaled_cg(
    const SparseMatrix& matrix, const Vector& rhs, Vector& solution,
    ReusableCgContext& context, LinearScalingModel scaling,
    std::size_t max_iterations, double tolerance,
    const NullSpaceProjector* null_space = nullptr)
{
    if (scaling == LinearScalingModel::None)
        return context.solve(matrix, rhs, solution, max_iterations,
                             tolerance, {}, {}, null_space);
    // CG relies on an SPD operator. Independent row/column equilibration
    // generally destroys symmetry and makes CG mathematically invalid.
    if (scaling != LinearScalingModel::SymmetricDiagonal)
        throw std::invalid_argument(
            "reusable CG only accepts symmetric-diagonal algebraic scaling");
    if (null_space)
        throw std::invalid_argument(
            "scaled reusable CG cannot combine algebraic scaling and projected null space");
    if (max_iterations == 0 || !(tolerance > 0.0) || !std::isfinite(tolerance))
        throw std::invalid_argument("scaled reusable CG requires valid iteration controls");
    if (matrix.n_rows() != matrix.n_cols() || rhs.size() != matrix.n_rows() ||
        solution.size() != matrix.n_cols())
        throw std::invalid_argument("scaled reusable CG: matrix/vector size mismatch");
    // The relative reference for a homogeneous system is the INITIAL true
    // residual, not max(||b||, 1e-300). Otherwise A*x=0 can be solved to
    // machine precision and still be reported as a huge failure. Match the
    // unscaled CG and general linear-dispatch homogeneous contracts.
    double b_norm = 0.0;
    for (std::size_t i = 0; i < rhs.size(); ++i)
        b_norm = std::hypot(b_norm, rhs(i));
    const double initial_norm = b_norm == 0.0
        ? physical_residual_norm(matrix, solution, rhs) : 0.0;
    const double reference_norm = b_norm > 0.0 ? b_norm : initial_norm;
    const auto physical_certificate = [&](SolverResult& result) {
        const double true_norm = physical_residual_norm(matrix, solution, rhs);
        result.residual = true_norm; // Absolute residual, even when b=0.
        result.residual_relative = reference_norm > 0.0
            ? true_norm / reference_norm
            : (true_norm == 0.0 ? 0.0 : std::numeric_limits<double>::infinity());
    };
    const auto scaled = scale_matrix(matrix, to_matrix_scaling(scaling));
    if (scaled.zero_rows || scaled.zero_columns) {
        SolverResult result;
        result.status = SolverStatus::NOT_APPLICABLE;
        physical_certificate(result);
        return result;
    }
    Vector scaled_rhs(rhs.size(), 0.0);
    Vector scaled_solution(solution.size(), 0.0);
    for (std::size_t i = 0; i < rhs.size(); ++i) {
        scaled_rhs(i) = rhs(i) * scaled.row_scale[i];
        scaled_solution(i) = solution(i) / scaled.column_scale[i];
    }
    auto result = context.solve(scaled.matrix, scaled_rhs, scaled_solution,
                                max_iterations, tolerance);
    for (std::size_t i = 0; i < solution.size(); ++i)
        solution(i) = scaled.column_scale[i] * scaled_solution(i);
    // Independent certificate on the ORIGINAL operator, not the scaled
    // recursive Krylov residual. Keep the absolute diagnostic meaningful for
    // both homogeneous and nonhomogeneous systems.
    physical_certificate(result);
    if (result.status == SolverStatus::CONVERGED &&
        (!std::isfinite(result.residual_relative) ||
         result.residual_relative > tolerance))
        result.status = SolverStatus::MAX_ITER_REACHED;
    return result;
}

inline std::unique_ptr<Preconditioner> make_scalar_preconditioner(
    PreconditionerModel model,
    bool constant_null_space = false,
    bool require_smoother_certificate = true) {
    switch (model) {
        case PreconditionerModel::None:
            // CG's legacy null-preconditioner overload installs Jacobi.
            // An explicit identity object preserves the requested "none"
            // semantics consistently for every Krylov method.
            return std::make_unique<IdentityPreconditioner>();
        case PreconditionerModel::Jacobi:
            return std::make_unique<JacobiPreconditioner>();
        case PreconditionerModel::GaussSeidel:
            return std::make_unique<GaussSeidelPreconditioner>();
        case PreconditionerModel::ILU0:
            return std::make_unique<ILU0Preconditioner>();
        case PreconditionerModel::AnisotropicLine:
            return std::make_unique<AlgebraicLinePreconditioner>();
        case PreconditionerModel::NativeAMG:
            return std::make_unique<NativeBoomerAMGPreconditioner>(
                constant_null_space, require_smoother_certificate);
        case PreconditionerModel::AnisotropicLineAMG:
            return std::make_unique<AnisotropicLineAMGPreconditioner>();
        case PreconditionerModel::AnisotropicBoomerAMG:
            return std::make_unique<NativeAnisotropicBoomerAMGPreconditioner>(
                constant_null_space);
        case PreconditionerModel::AnisotropicSmoothedAggregationAMG:
            return std::make_unique<NativeAnisotropicSmoothedAggregationAMGPreconditioner>(
                constant_null_space);
        case PreconditionerModel::DirectionalSemiCoarseningAMG:
            return std::make_unique<NativeDirectionalSemiCoarseningAMGPreconditioner>(
                constant_null_space);
        case PreconditionerModel::EnergyMinimizingAMG:
            return std::make_unique<NativeEnergyMinimizingAMGPreconditioner>(
                constant_null_space);
        case PreconditionerModel::SmoothedAggregationAMG:
            return std::make_unique<
                NativeSmoothedAggregationAMGPreconditioner>(
                    constant_null_space, require_smoother_certificate);
        case PreconditionerModel::NativeFieldSplit:
        case PreconditionerModel::CoupledBlockSchur:
        case PreconditionerModel::VankaPressurePatch:
        case PreconditionerModel::BraessSarazin:
            throw std::invalid_argument(
                "block preconditioning needs field metadata; use the coupled solver API");
        case PreconditionerModel::Auto:
        case PreconditionerModel::ILUT:
        case PreconditionerModel::FSAI:
        case PreconditionerModel::RAS:
        case PreconditionerModel::LSC:
        case PreconditionerModel::MGR:
        case PreconditionerModel::PCD:
            throw std::invalid_argument(
                "PCD requires the coupled pressure-velocity API with explicit pressure operators");
    }
    throw std::invalid_argument("unknown preconditioner model");
}

// One scalar equation owns one session; no process-global cache.
class ScalarPreconditionerSession final : public Preconditioner {
public:
    void select(PreconditionerModel model, bool constant_null_space,
                bool require_smoother_certificate) {
        if (context_ && model == model_ && constant_null_space == null_space_ &&
            require_smoother_certificate == certificate_) return;
        auto pc = make_scalar_preconditioner(
            model, constant_null_space, require_smoother_certificate);
        auto context = std::make_unique<ReusablePreconditionerContext>(*pc);
        context_.reset();
        pc_ = std::move(pc);
        context_ = std::move(context);
        model_ = model;
        null_space_ = constant_null_space;
        certificate_ = require_smoother_certificate;
        ready_ = false;
    }

    bool setup(const SparseMatrix& matrix) override {
        ready_ = false;
        if (!context_) return false;
        try {
            ready_ = context_->prepare(matrix);
            if (!ready_) context_->invalidate();
            return ready_;
        } catch (...) {
            context_->invalidate();
            throw;
        }
    }

    bool apply(const Vector& r, Vector& z) const override {
        return ready_ && pc_->apply(r, z);
    }
    const char* name() const override {
        return pc_ ? pc_->name() : "UnselectedScalarSession";
    }
    LinearSolverContextStats stats() const noexcept {
        return context_ ? context_->stats() : LinearSolverContextStats{};
    }
    const Preconditioner* implementation() const noexcept { return pc_.get(); }

private:
    std::unique_ptr<Preconditioner> pc_;
    std::unique_ptr<ReusablePreconditionerContext> context_;
    PreconditionerModel model_ = PreconditionerModel::Auto;
    bool null_space_ = false, certificate_ = false, ready_ = false;
};

inline LinearSolveReport solve_linear_system(
    const SparseMatrix& matrix,
    const Vector& rhs,
    Vector& solution,
    LinearProblemKind problem,
    const LinearSolverRequest& request = {},
    std::size_t max_iterations = 1000,
    double tolerance = 1e-12,
    ScalarPreconditionerSession* reuse = nullptr) {
    LinearSolveReport report;
    if (!request.linear_capture_path.empty())
        write_linear_system_capture(
            request.linear_capture_path, matrix, rhs, solution, problem,
            request.null_space, request.scaling, max_iterations, tolerance);
    if (request.anisotropy_geometry && !request.diagnose_anisotropy)
        throw std::invalid_argument("anisotropy geometry provided without diagnostics opt-in");
    if (request.diagnose_anisotropy) {
        const auto measured = analyze_anisotropy(matrix, request.anisotropy_geometry);
        report.anisotropy_json = measured.json(
            request.anisotropy_equation.empty() ? to_string(problem) :
                                                   request.anisotropy_equation);
    }
    // Route against actual CSR coefficients. An explicitly forced CG solve
    // with a non-SPD matrix fails closed without mutating the solution; keep
    // the longstanding NOT_APPLICABLE runtime contract for this case.
    const auto characteristics = measure_matrix_characteristics(
        matrix, problem == LinearProblemKind::CoupledPressureVelocity);
    // For b=0, the meaningful relative reference is the initial true
    // residual ||A*x_initial||. Using ||b||=0 or skipping certification
    // would either report infinity or accept an unverified homogeneous solve.
    const double physical_rhs_norm = rhs.norm2();
    const double homogeneous_initial_norm = physical_rhs_norm == 0.0
        ? physical_residual_norm(matrix, solution, rhs) : 0.0;
    if (request.krylov == KrylovModel::CG &&
        (!characteristics.numerically_symmetric ||
         !characteristics.positive_diagonal)) {
        report.plan = select_linear_solver(problem, matrix.n_rows(), request);
        report.plan.reason = "CG rejected: measured matrix is not symmetric with a positive diagonal";
        report.result.status = SolverStatus::NOT_APPLICABLE;
        report.physical_residual_relative =
            physical_relative_residual(matrix, solution, rhs);
        return report;
    }
    report.plan = select_linear_solver(problem, characteristics, request);

    if (request.residual_refinement_steps > 8)
        throw std::invalid_argument("residual refinement supports at most eight passes");
    if (request.residual_refinement_steps != 0 &&
        ((problem != LinearProblemKind::PressurePoisson &&
          problem != LinearProblemKind::General) ||
         request.scaling != LinearScalingModel::None ||
         request.null_space != NullSpaceModel::None ||
         (report.plan.krylov != KrylovModel::FGMRES &&
          report.plan.krylov != KrylovModel::GMRES)))
        throw std::invalid_argument(
            "original-system refinement requires unscaled GMRES/FGMRES without a projected null space");

    if (report.plan.krylov == KrylovModel::CG &&
        request.scaling != LinearScalingModel::None &&
        request.scaling != LinearScalingModel::SymmetricDiagonal)
        throw std::invalid_argument(
            "CG requires symmetry-preserving scaling (symmetric_diagonal)");

    if (request.scaling != LinearScalingModel::None &&
        request.null_space != NullSpaceModel::None)
        throw std::invalid_argument(
            "explicit algebraic scaling is not currently combined with a projected null-space solve");

    if (problem == LinearProblemKind::CoupledPressureVelocity &&
        request.scaling != LinearScalingModel::None)
        throw std::invalid_argument(
            "explicit scaling is currently exposed for scalar linear systems only");

    const SparseMatrix* solve_matrix = &matrix;
    MatrixScalingResult scaling_result;
    Vector scaled_rhs = rhs;
    Vector scaled_solution = solution;
    std::vector<double> column_scale(matrix.n_cols(), 1.0);
    if (request.scaling != LinearScalingModel::None) {
        scaling_result = scale_matrix(matrix, to_matrix_scaling(request.scaling));
        if (scaling_result.zero_rows != 0 || scaling_result.zero_columns != 0) {
            report.applied_scaling = request.scaling;
            report.result.status = SolverStatus::NOT_APPLICABLE;
            report.physical_residual_relative =
                std::numeric_limits<double>::infinity();
            return report;
        }
        solve_matrix = &scaling_result.matrix;
        scaled_rhs = Vector(rhs.size(), 0.0);
        scaled_solution = Vector(solution.size(), 0.0);
        column_scale = scaling_result.column_scale;
        for (std::size_t i = 0; i < rhs.size(); ++i) {
            scaled_rhs(i) = scaling_result.row_scale[i] * rhs(i);
            scaled_solution(i) = solution(i) / scaling_result.column_scale[i];
        }
        report.applied_scaling = request.scaling;
    }

    // Equilibration changes the residual norm. Converging only to the
    // requested tolerance in scaled coordinates may fail that same tolerance
    // in physical coordinates. Request one decade more inner accuracy and
    // still gate exclusively on the original physical true residual.
    const double inner_tolerance = request.scaling == LinearScalingModel::None
        ? tolerance : 0.1 * tolerance;

    std::unique_ptr<Preconditioner> preconditioner;
    if (problem == LinearProblemKind::CoupledPressureVelocity) {
        if (reuse) throw std::invalid_argument("scalar session cannot serve a coupled system");
        if (matrix.n_rows() % 4 != 0)
            throw std::invalid_argument("coupled pressure-velocity system must have 4N unknowns");
        if (report.plan.preconditioner == PreconditionerModel::CoupledBlockSchur)
            preconditioner = std::make_unique<CoupledBlockSchurAMGPreconditioner>(
                matrix.n_rows() / 4);
        else if (report.plan.preconditioner == PreconditionerModel::VankaPressurePatch)
            preconditioner = std::make_unique<VankaPressurePatchPreconditioner>(
                matrix.n_rows() / 4);
        else if (report.plan.preconditioner == PreconditionerModel::BraessSarazin) {
            CoupledBlockSchurOptions options;
            options.velocity_approximation = CoupledSchurVelocityApproximation::Diagonal;
            options.velocity_inverse_scale = 1.0 / request.braess_sarazin_alpha;
            preconditioner = std::make_unique<CoupledBlockSchurAMGPreconditioner>(
                matrix.n_rows() / 4, options);
        }
        else if (report.plan.preconditioner == PreconditionerModel::PCD)
            throw std::invalid_argument(
                "PCD requires explicit pressure operators; use the coupled physics solver API");
        else
            throw std::invalid_argument("coupled dispatch requires an explicit coupled block preconditioner");
    } else {
        // The SPD/CG certification path keeps the fail-closed smoother
        // certificate; a general nonsymmetric Krylov solve (GMRES, FGMRES,
        // BiCGStab) uses the relaxed preconditioner policy whose outer
        // true-residual checks remain authoritative.
        if (reuse) {
            reuse->select(report.plan.preconditioner,
                report.plan.null_space == NullSpaceModel::Constant,
                report.plan.krylov == KrylovModel::CG);
        } else {
            preconditioner = make_scalar_preconditioner(
                report.plan.preconditioner,
                report.plan.null_space == NullSpaceModel::Constant,
                report.plan.krylov == KrylovModel::CG);
        }
    }
    Preconditioner* pc = reuse ? reuse : preconditioner.get();
    const Vector& solve_rhs =
        request.scaling == LinearScalingModel::None ? rhs : scaled_rhs;
    Vector& solve_solution =
        request.scaling == LinearScalingModel::None ? solution : scaled_solution;
    std::unique_ptr<NullSpaceProjector> null_space;
    if (report.plan.null_space == NullSpaceModel::Constant)
        null_space = std::make_unique<NullSpaceProjector>(
            NullSpaceProjector::constant(matrix.n_rows()));

    switch (report.plan.krylov) {
        case KrylovModel::CG:
            if (null_space) {
                report.result = pc
                    ? solve_cg(*solve_matrix, solve_rhs, solve_solution, *pc, *null_space,
                               max_iterations, inner_tolerance)
                    : solve_cg(*solve_matrix, solve_rhs, solve_solution, *null_space,
                               max_iterations, inner_tolerance);
            } else {
                report.result = pc
                    ? solve_cg(*solve_matrix, solve_rhs, solve_solution, *pc, max_iterations, inner_tolerance)
                    : solve_cg(*solve_matrix, solve_rhs, solve_solution, max_iterations, inner_tolerance);
            }
            break;
        case KrylovModel::BiCGStab:
            report.result = solve_bicgstab(
                *solve_matrix, solve_rhs, solve_solution, max_iterations, inner_tolerance, pc);
            break;
        case KrylovModel::GMRES:
        case KrylovModel::FGMRES:
            if (null_space) {
                // The projected right-preconditioned Arnoldi recurrence also
                // covers changing multilevel corrections (FGMRES semantics).
                report.result = solve_projected_gmres(
                    *solve_matrix, solve_rhs, solve_solution, *null_space,
                    request.gmres_restart, max_iterations, inner_tolerance, *pc);
            } else if (report.plan.krylov == KrylovModel::GMRES) {
                report.result = solve_gmres(
                    *solve_matrix, solve_rhs, solve_solution, request.gmres_restart,
                    max_iterations, inner_tolerance, pc);
            } else {
                report.result = solve_fgmres(
                    *solve_matrix, solve_rhs, solve_solution, request.gmres_restart,
                    max_iterations, inner_tolerance, pc);
            }
            break;
        case KrylovModel::Auto:
        case KrylovModel::LGMRES:
        case KrylovModel::PipeCG:
        case KrylovModel::PipeFGMRES:
            report.result.status = SolverStatus::NOT_APPLICABLE;
            break;
    }
    // Preserve the actionable native AMG setup reason in the report.
    // NOT_APPLICABLE without a cause previously made N128/N256 failures
    // indistinguishable from unsupported model dispatch.
    if (report.result.status == SolverStatus::NOT_APPLICABLE) {
        if (const auto* native = dynamic_cast<const NativeAMGPreconditioner*>(
                reuse ? reuse->implementation() : pc))
            report.preconditioner_error = native->last_error();
    }
    // Do not restart the solve or rebuild the preconditioner when the
    // original system has already passed. This is a guarded, explicitly
    // requested fallback for finite-precision Krylov stagnation only.
    if (request.residual_refinement_steps != 0 &&
        report.result.status == SolverStatus::MAX_ITER_REACHED && pc) {
        double previous = physical_relative_residual(matrix, solution, rhs);
        for (std::size_t pass = 0;
             pass < request.residual_refinement_steps &&
             std::isfinite(previous) && previous > tolerance; ++pass) {
            Vector residual(rhs.size(), 0.0);
            Vector delta(rhs.size(), 0.0);
            if (!extended_precision_original_residual(
                    matrix, solution, rhs, residual)) break;
            // The correction solve has its own *internal* tolerance; the
            // caller's original tolerance remains the final, authoritative
            // condition on A*x=b. Reuse the existing AMG/ILU hierarchy.
            const auto correction = solve_fgmres(
                matrix, residual, delta, request.gmres_restart,
                std::min<std::size_t>(std::max<std::size_t>(max_iterations, 40), 200), 1e-3,
                pc, PrecisionPolicy{}, false);
            report.result.iterations += correction.iterations;
            if (correction.status != SolverStatus::CONVERGED) break;
            Vector trial = solution;
            for (std::size_t i = 0; i < trial.size(); ++i)
                trial(i) += delta(i);
            const double trial_relative = physical_relative_residual(
                matrix, trial, rhs);
            if (!std::isfinite(trial_relative) ||
                !(trial_relative < previous)) break;
            solution = trial;
            previous = trial_relative;
        }
        report.result.residual_relative = previous;
        long double bnorm2 = 0.0L;
        for (std::size_t i = 0; i < rhs.size(); ++i)
            bnorm2 += static_cast<long double>(rhs(i)) * rhs(i);
        report.result.residual =
            previous * static_cast<double>(std::sqrt(bnorm2));
        report.result.status = std::isfinite(previous) && previous <= tolerance
            ? SolverStatus::CONVERGED : SolverStatus::MAX_ITER_REACHED;
    }
    if (request.scaling != LinearScalingModel::None) {
        for (std::size_t i = 0; i < solution.size(); ++i)
            solution(i) = column_scale[i] * scaled_solution(i);
    }
    // Every dispatch path uses the ORIGINAL unscaled physical system for
    // its final convergence certificate, including the homogeneous b=0 case.
    const double final_residual = physical_residual_norm(matrix, solution, rhs);
    const double reference = physical_rhs_norm > 0.0
        ? physical_rhs_norm : homogeneous_initial_norm;
    report.physical_residual_relative = reference > 0.0
        ? final_residual / reference
        : (final_residual == 0.0 ? 0.0 : std::numeric_limits<double>::infinity());
    if (request.scaling != LinearScalingModel::None) {
        // A scaled solver can announce a tiny residual in the scaled norm
        // while the physical pressure equation fails. Expose the ORIGINAL
        // matrix's true residual in the authoritative result as well, so
        // callers and logs never confuse scaled and physical metrics.
        double original_rhs_norm = 0.0;
        for (std::size_t i = 0; i < rhs.size(); ++i)
            original_rhs_norm = std::hypot(original_rhs_norm, rhs(i));
        report.result.residual_relative = report.physical_residual_relative;
        report.result.residual = report.physical_residual_relative * original_rhs_norm;
    }
    if (report.result.status == SolverStatus::CONVERGED &&
        (!std::isfinite(report.physical_residual_relative) ||
         report.physical_residual_relative > tolerance))
        report.result.status = SolverStatus::MAX_ITER_REACHED;
    return report;
}

} // namespace cfdx::core
