// M0.8-T04 — Conjugate Gradient solver
//
// Spécification CFDX v0.7 §35 :
//   Premiers solveurs : CG, BiCGStab, GMRES.
//
// CG (Hestenes-Stiefel) :
//   Résout A x = b pour A symétrique définie positive.
//  avec préconditionneur diagonal (Jacobi) par défaut.

#pragma once

#include "sparse_matrix.h"
#include "vector.h"
#include "mixed_precision.h"
#include "solver_status.h"
#include "krylov_reductions.h"
#include "null_space.h"
#include "preconditioner.h"
#include <cstddef>
#include <stdexcept>
#include <cmath>
#include <limits>
#include <vector>

namespace cfdx {
namespace core {

enum class CGResidualReplacementPolicy : std::uint8_t {
    Adaptive,
    Disabled,
    Periodic
};

// Résout A x = b par la méthode du gradient conjugué (CG).
//
// Args:
//   A          : matrice symétrique définie positive.
//   b          : vecteur second membre.
//   x          : solution (initialisé à l'entrée, modifié en sortie).
//   max_iter   : nombre maximum d'itérations.
//   tolerance  : tolérance sur le résidu relatif.
//
// Retourne un SolverResult.
namespace detail {
inline SolverResult solve_cg_impl(
    const SparseMatrix& A,
    const Vector& b,
    Vector& x,
    std::size_t max_iter,
    double tolerance,
    PrecisionPolicy precision,
    KrylovReductionPolicy reduction,
    Preconditioner* preconditioner,
    const NullSpaceProjector* null_space,
    bool setup_preconditioner,
    CGResidualReplacementPolicy residual_policy = CGResidualReplacementPolicy::Adaptive,
    std::size_t periodic_replacement_interval = 0)
{
    SolverResult result;

    if (A.n_rows() == 0 || A.n_rows() != A.n_cols()) {
        result.status = SolverStatus::NOT_APPLICABLE;
        return result;
    }
    if (b.size() != A.n_rows()) {
        result.status = SolverStatus::NOT_APPLICABLE;
        return result;
    }
    if (x.size() != A.n_cols()) {
        result.status = SolverStatus::NOT_APPLICABLE;
        return result;
    }

    if (null_space &&
        (null_space->dimension() != A.n_rows() ||
         !null_space->is_compatible(b) ||
         !null_space->is_null_space(A))) {
        result.status = SolverStatus::NOT_APPLICABLE;
        return result;
    }

    const std::size_t n = A.n_rows();
    for (std::size_t k = 0; k < A.nnz(); ++k)
        if (!std::isfinite(A.values_data()[k])) {
            result.status = SolverStatus::DIVERGED;
            return result;
        }
    for (std::size_t i = 0; i < b.size(); ++i)
        if (!std::isfinite(b(i)) || !std::isfinite(x(i))) {
            result.status = SolverStatus::DIVERGED;
            return result;
        }
    if (null_space) null_space->remove(x);
    // A valid system can fail before the usual convergence/final-residual
    // reporting path (preconditioner failure, non-positive curvature, or
    // rejected residual replacement). Preserve its current b-A*x diagnostic
    // instead of returning SolverResult's default zero residuals. This helper
    // is used only on failure; it does not change an iterate or a stopping gate.
    double homogeneous_initial_norm = 0.0;
    const auto update_true_residual = [&]() {
        Vector failure_residual(n);
        mixed_precision_true_residual(A, b, x, failure_residual);
        result.residual =
            krylov_norm2(failure_residual, SolverPrecision::FP64, reduction);
        const double rhs_norm =
            krylov_norm2(b, SolverPrecision::FP64, reduction);
        result.residual_relative = rhs_norm > 0.0
            ? result.residual / rhs_norm
            : (homogeneous_initial_norm > 0.0
                ? result.residual / homogeneous_initial_norm
                : (result.residual == 0.0
                    ? 0.0 : std::numeric_limits<double>::infinity()));
    };
    const auto not_applicable = [&](std::size_t iterations) {
        result.status = SolverStatus::NOT_APPLICABLE;
        result.iterations = iterations;
        update_true_residual();
        return result;
    };
    // Preserve the independently recomputed FP64 residual on every numerical
    // breakdown. Keep the existing public status taxonomy: the sample records
    // the Krylov scalars that identify the first invalid operation.
    const auto diverged = [&](std::size_t iterations, double preconditioned_dot,
                              double pAp, double alpha, double recursive_residual) {
        result.status = SolverStatus::DIVERGED;
        result.iterations = iterations;
        update_true_residual();
        result.diagnostics.push_back(
            {iterations, result.residual, recursive_residual,
             preconditioned_dot, pAp, alpha, 0.0});
        return result;
    };
    const double* Av = A.values_data();
    const bool mp32 = precision.enabled && precision.operator_precision == SolverPrecision::FP32;
    // Mixed precision is opportunistic: promote the operator to FP64 if the
    // recursive low-precision residual separates materially from the certified
    // FP64 residual, so the requested tolerance remains an actual-residual gate.
    bool promoted_to_fp64 = false;
    const SolverPrecision redp = precision.enabled ? precision.reduction_precision : SolverPrecision::FP64;
    const auto* Ac = A.columns_data();
    const auto* Ar = A.row_offsets_data();

    // r = b - A x. Check the true residual before setting up or applying
    // a preconditioner: an already-converged system (including b = 0, x = 0)
    // needs no Krylov direction, and must not be rejected because r^T M^-1 r
    // is zero or because an unused preconditioner cannot be initialized.
    std::vector<double> r(n);
    Vector rv(n); mixed_precision_true_residual(A,b,x,rv);
    for (std::size_t i=0;i<n;++i) r[i]=rv(i);
    // Projection belongs to the Krylov recurrence, not the physical
    // residual certificate. Keep rv unprojected for the initial test.
    if (null_space) null_space->remove(r);

    const double b_norm = krylov_norm2(b, SolverPrecision::FP64, reduction);
    const double initial_true_residual =
        krylov_norm2(rv, SolverPrecision::FP64, reduction);
    // A homogeneous system with a nonzero initial iterate cannot use ||b||
    // as a relative stopping scale. Use the initial independently recomputed
    // residual, as for GMRES and BiCGStab. Never weaken the nonzero-RHS gate.
    homogeneous_initial_norm = b_norm == 0.0 ? initial_true_residual : 0.0;
    const double reference_norm = b_norm > 0.0 ? b_norm : initial_true_residual;
    const double tol_abs = tolerance * reference_norm;
    if (!std::isfinite(b_norm) || !std::isfinite(initial_true_residual) ||
        !std::isfinite(tol_abs)) {
        result.status = SolverStatus::DIVERGED;
        result.residual = initial_true_residual;
        result.residual_relative = std::numeric_limits<double>::infinity();
        return result;
    }
    if (initial_true_residual <= tol_abs) {
        result.status = SolverStatus::CONVERGED;
        result.iterations = 0;
        result.residual = initial_true_residual;
        result.residual_relative = reference_norm > 0.0
            ? initial_true_residual / reference_norm : 0.0;
        return result;
    }

    // Preserve the historical Jacobi path when no external preconditioner is
    // supplied. This keeps the native solver behavior and API unchanged.
    std::vector<double> M(n, 0.0);
    if (preconditioner) {
        if (setup_preconditioner && !timed_preconditioner_setup(*preconditioner, A)) {
            return not_applicable(0);
        }
    } else {
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t k = Ar[i]; k < Ar[i + 1]; ++k) {
                if (Ac[k] == static_cast<std::uint32_t>(i)) {
                    M[i] = Av[k];
                    break;
                }
            }
            if (!(M[i] > 0.0) || !std::isfinite(M[i])) {
                return not_applicable(0);
            }
        }
    }

    // z = M^{-1} r
    std::vector<double> z(n);
    Vector z_vector(n);
    Vector r_vector(n);
    const auto apply_preconditioner = [&]() {
        if (preconditioner) {
            for (std::size_t i = 0; i < n; ++i) r_vector(i) = r[i];
            if (!preconditioner->apply(r_vector, z_vector)) return false;
            for (std::size_t i = 0; i < n; ++i) z[i] = z_vector(i);
        } else {
            for (std::size_t i = 0; i < n; ++i) z[i] = r[i] / M[i];
        }
        if (null_space) null_space->remove(z);
        for (const double value : z)
            if (!std::isfinite(value)) return false;
        return true;
    };
    if (!apply_preconditioner()) {
        return not_applicable(0);
    }

    // p = z
    std::vector<double> p = z;

    for (std::size_t i = 0; i < n; ++i) z_vector(i) = z[i];
    for (std::size_t i = 0; i < n; ++i) r_vector(i) = r[i];
    double rsold = krylov_dot(r_vector, z_vector, redp, reduction);

    if (!std::isfinite(rsold))
        return diverged(0, rsold, 0.0, 0.0, initial_true_residual);
    // CG requires an SPD preconditioner as well as an SPD operator. A finite
    // but non-positive initial r^T M^-1 r means that requirement is already
    // violated; do not take a negative step and corrupt the iterate. Preserve
    // the independently recomputed true residual in the failure result.
    if (!(rsold > 0.0)) {
        result.diagnostics.push_back(
            {0, initial_true_residual, initial_true_residual,
             rsold, 0.0, 0.0, 0.0});
        return not_applicable(0);
    }

    if (preconditioner) {
        result.diagnostics.push_back(
            {0, initial_true_residual, initial_true_residual,
             rsold, 0.0, 0.0, 0.0});
    }

    // Residual replacement only pays for itself while b-Ax is still
    // decreasing. Once the iteration reaches the attainable accuracy of the
    // system -- about eps*cond(A) in relative terms, which no solver, direct or
    // iterative, can improve upon in FP64 -- the recursive residual keeps
    // shrinking while b-Ax does not. The gap criterion below is then satisfied
    // at every remaining iteration, and the restart that follows each
    // replacement discards the Krylov direction, degrading CG into
    // preconditioned steepest descent for the rest of the budget. Requiring
    // measurable progress since the previous replacement bounds the number of
    // replacements to O(log(r0/attainable_floor)).
    double residual_at_last_replacement = std::numeric_limits<double>::infinity();

    for (std::size_t iter = 1; iter <= max_iter; ++iter) {
        // Ap = A p
        std::vector<double> Ap(n, 0.0);
        for (std::size_t i = 0; i < n; ++i) {
            double sum = 0.0;
            for (std::size_t k = Ar[i]; k < Ar[i + 1]; ++k) {
                sum += (mp32 && !promoted_to_fp64)
                    ? static_cast<double>(static_cast<float>(Av[k]) * static_cast<float>(p[Ac[k]]))
                    : Av[k] * p[Ac[k]];
            }
            Ap[i] = sum;
        }
        if (null_space) null_space->remove(Ap);

        // alpha = rsold / (p · Ap)
        Vector p_vector(n), Ap_vector(n);
        for (std::size_t i = 0; i < n; ++i) {
            p_vector(i) = p[i];
            Ap_vector(i) = Ap[i];
        }
        const double pAp = krylov_dot(p_vector, Ap_vector, redp, reduction);
        if (!(pAp > 0.0) || !std::isfinite(pAp)) {
            // CG is not applicable when the search curvature is non-positive
            // (or non-finite). Preserve the first failing Krylov scalars even
            // when this occurs between periodic diagnostic sampling points.
            result.status = SolverStatus::NOT_APPLICABLE;
            result.iterations = iter;
            update_true_residual();
            result.diagnostics.push_back(
                {iter, result.residual,
                 std::numeric_limits<double>::quiet_NaN(),
                 rsold, pAp, std::numeric_limits<double>::quiet_NaN(), 0.0});
            return result;
        }
        const double alpha = rsold / pAp;
        if (!std::isfinite(alpha))
            return diverged(iter, rsold, pAp, alpha,
                            std::numeric_limits<double>::quiet_NaN());

        // x = x + alpha p
        // r = r - alpha Ap
        for (std::size_t i = 0; i < n; ++i) {
            x(i) += alpha * p[i];
            r[i] -= alpha * Ap[i];
        }
        if (null_space) {
            null_space->remove(x);
            null_space->remove(r);
        }

        for (std::size_t i = 0; i < n; ++i)
            if (!std::isfinite(x(i)) || !std::isfinite(r[i]))
                return diverged(iter, rsold, pAp, alpha,
                                std::numeric_limits<double>::quiet_NaN());

        // z = M^{-1} r
        if (!apply_preconditioner()) {
            return not_applicable(iter);
        }

        // rsnew = r · z
        for (std::size_t i = 0; i < n; ++i) {
            r_vector(i) = r[i];
            z_vector(i) = z[i];
        }
        const double rsnew = krylov_dot(r_vector, z_vector, redp, reduction);

        if (!std::isfinite(rsnew))
            return diverged(iter, rsnew, pAp, alpha,
                            std::numeric_limits<double>::quiet_NaN());
        // A preconditioned norm is not a true residual norm. Re-evaluate
        // b-A*x in FP64 for the external-preconditioner path before deciding
        // convergence, just as the reported final residual is evaluated.
        // Certify convergence against the original FP64 operator for both
        // internal Jacobi and externally supplied preconditioners. The
        // preconditioned recurrence norm is not a residual norm and changes
        // under a common scaling of A and b.
        mixed_precision_true_residual(A, b, x, rv);
        const double res = krylov_norm2(rv, SolverPrecision::FP64, reduction);
        if (preconditioner &&
            (iter == 1 || iter % 100 == 0 || iter == max_iter)) {
            const double recursive_residual =
                std::sqrt(std::max(0.0, krylov_dot(r_vector, r_vector,
                                                   SolverPrecision::FP64,
                                                   reduction)));
            result.diagnostics.push_back(
                {iter, res, recursive_residual, rsnew, pAp, alpha,
                 rsold != 0.0 ? rsnew / rsold : 0.0});
        }
        if (res <= tol_abs) {
            result.status = SolverStatus::CONVERGED;
            result.iterations = iter;
            result.residual = res;
            result.residual_relative = reference_norm > 0.0 ? res / reference_norm : 0.0;
            return result;
        }
        // A finite non-positive r^T M^-1 r is a preconditioner/recurrence
        // breakdown. Preserve the exact iteration even when it is not one of
        // the periodic diagnostic sampling points.
        if (preconditioner && !(rsnew > 0.0) &&
            (result.diagnostics.empty() ||
             result.diagnostics.back().iteration != iter)) {
            const double recursive_residual =
                std::sqrt(std::max(0.0, krylov_dot(
                    r_vector, r_vector, SolverPrecision::FP64, reduction)));
            result.diagnostics.push_back(
                {iter, res, recursive_residual, rsnew, pAp, alpha,
                 rsold != 0.0 ? rsnew / rsold : 0.0});
        }

        // Internal-Jacobi CG also needs residual replacement when its recursive
        // residual claims convergence but the independently recomputed FP64
        // residual does not. Without this restart, roundoff can leave the
        // recurrence near zero while the certified residual remains above the
        // requested tolerance for the entire iteration budget.
        if (!preconditioner) {
            double recursive_r2 = 0.0;
            for (const double value : r)
                recursive_r2 = std::hypot(recursive_r2, value);
            if (std::isfinite(recursive_r2) &&
                recursive_r2 <= tol_abs && res > tol_abs) {
                ++result.residual_replacements;
                if (result.first_residual_replacement == 0)
                    result.first_residual_replacement = iter;
                result.last_residual_replacement = iter;
                for (std::size_t i = 0; i < n; ++i) r[i] = rv(i);
                if (null_space) null_space->remove(r);
                if (!apply_preconditioner()) {
                    result.status = SolverStatus::NOT_APPLICABLE;
                    result.iterations = iter;
                    return result;
                }
                for (std::size_t i = 0; i < n; ++i) {
                    r_vector(i) = r[i];
                    z_vector(i) = z[i];
                }
                const double replaced_rsnew =
                    krylov_dot(r_vector, z_vector, redp, reduction);
                if (!std::isfinite(replaced_rsnew) || !(replaced_rsnew > 0.0)) {
                    result.status = SolverStatus::MAX_ITER_REACHED;
                    result.iterations = iter;
                    result.residual = res;
                    result.residual_relative = reference_norm > 0.0 ? res / reference_norm : 0.0;
                    return result;
                }
                p = z;
                rsold = replaced_rsnew;
                continue;
            }
        }

        // If FP32 operator rounding makes the recursive residual materially
        // disagree with the independently recomputed FP64 residual, restart
        // from the true residual and promote the operator. This is mixed-
        // precision iterative refinement, not a relaxed convergence test.
        if (!preconditioner && mp32 && !promoted_to_fp64 && res > tol_abs) {
            double recursive_r2 = 0.0;
            for (double value : r) recursive_r2 += value * value;
            const double recursive_res = std::sqrt(recursive_r2);
            const double gap = std::abs(res - recursive_res);
            const double scale = std::max(res, recursive_res);
            if (std::isfinite(recursive_res) && scale > 0.0 &&
                gap > 0.25 * scale) {
                promoted_to_fp64 = true;
                ++result.residual_replacements;
                result.first_residual_replacement = iter;
                result.last_residual_replacement = iter;
                residual_at_last_replacement = res;
                for (std::size_t i = 0; i < n; ++i) r[i] = rv(i);
                if (null_space) null_space->remove(r);
                if (!apply_preconditioner()) {
                    result.status = SolverStatus::NOT_APPLICABLE;
                    result.iterations = iter;
                    return result;
                }
                for (std::size_t i = 0; i < n; ++i) {
                    r_vector(i) = r[i];
                    z_vector(i) = z[i];
                }
                const double replaced_rsnew =
                    krylov_dot(r_vector, z_vector, redp, reduction);
                if (!std::isfinite(replaced_rsnew) || !(replaced_rsnew > 0.0)) {
                    result.status = SolverStatus::NOT_APPLICABLE;
                    result.iterations = iter;
                    return result;
                }
                p = z;
                rsold = replaced_rsnew;
                continue;
            }
        }

        // The recursive CG residual can drift away from b-Ax in finite
        // precision, especially once an effective AMG preconditioner has
        // reduced the true residual by many orders of magnitude. Continuing
        // with the stale recurrence can eventually destroy conjugacy and make
        // p^T A p appear non-positive even though A is SPD. Replacing the
        // recursive residual when the gap becomes material is a standard
        // residual-replacement safeguard; the true residual is already
        // available here, so this adds no extra fine-grid matvec.
        if (preconditioner) {
            double recursive_r2 = 0.0;
            for (std::size_t i = 0; i < n; ++i)
                recursive_r2 += r[i] * r[i];
            const double recursive_res = std::sqrt(recursive_r2);
            const double gap = std::abs(res - recursive_res);
            const double scale = std::max(res, recursive_res);
            result.max_true_recursive_gap =
                std::max(result.max_true_recursive_gap, gap);
            if (recursive_res > 0.0 && std::isfinite(recursive_res)) {
                const double ratio = res / recursive_res;
                if (std::isfinite(ratio)) {
                    result.min_true_recursive_ratio =
                        std::min(result.min_true_recursive_ratio, ratio);
                    result.max_true_recursive_ratio =
                        std::max(result.max_true_recursive_ratio, ratio);
                }
            }
            result.max_true_residual = std::max(result.max_true_residual, res);
            result.min_true_residual = std::min(result.min_true_residual, res);
            constexpr double residual_gap_fraction = 0.25;
            const bool made_progress =
                res < 0.5 * residual_at_last_replacement;
            // A non-positive r^T z means the recursive residual has been
            // annihilated by cancellation. z = M^{-1}r is then numerically
            // zero, so the next search direction is zero and p^T A p vanishes.
            // That is a dead recurrence, not an unusable preconditioner, and it
            // must be recognized here: otherwise it surfaces one iteration
            // later as a spurious NOT_APPLICABLE from the p^T A p guard, which
            // wrongly tells the caller to abandon a perfectly valid
            // preconditioner.
            const bool recurrence_collapsed = !(rsnew > 0.0);
            const bool adaptive_replacement =
                residual_policy == CGResidualReplacementPolicy::Adaptive &&
                std::isfinite(recursive_res) && scale > 0.0 &&
                gap > residual_gap_fraction * scale && made_progress;
            const bool periodic_replacement =
                residual_policy == CGResidualReplacementPolicy::Periodic &&
                periodic_replacement_interval > 0 &&
                (iter % periodic_replacement_interval == 0);
            // Repairing a collapsed recurrence is itself a replacement, so the
            // Disabled policy must not do it, and it is pointless once b-Ax has
            // stopped improving.
            const bool repair_collapse =
                recurrence_collapsed && made_progress &&
                residual_policy != CGResidualReplacementPolicy::Disabled;
            if (recurrence_collapsed && !repair_collapse &&
                !periodic_replacement) {
                // The recurrence is dead and replacing it cannot help, so the
                // iteration has extracted all the accuracy this system allows.
                // Report the accuracy actually achieved, at the iteration where
                // it was reached, instead of spending the remaining budget on a
                // zero search direction.
                result.status = SolverStatus::MAX_ITER_REACHED;
                result.iterations = iter;
                result.residual = res;
                result.residual_relative = reference_norm > 0.0 ? res / reference_norm : 0.0;
                return result;
            }
            if (adaptive_replacement || periodic_replacement ||
                repair_collapse) {
                ++result.residual_replacements;
                residual_at_last_replacement = res;
                if (result.first_residual_replacement == 0)
                    result.first_residual_replacement = iter;
                result.last_residual_replacement = iter;
                for (std::size_t i = 0; i < n; ++i) r[i] = rv(i);
                if (null_space) null_space->remove(r);
                if (!apply_preconditioner()) {
                    return not_applicable(iter);
                }
                for (std::size_t i = 0; i < n; ++i) {
                    r_vector(i) = r[i];
                    z_vector(i) = z[i];
                }
                const double replaced_rsnew =
                    krylov_dot(r_vector, z_vector, redp, reduction);
                if (!std::isfinite(replaced_rsnew) || !(replaced_rsnew > 0.0)) {
                    return not_applicable(iter);
                }
                // The replacement recomputes b-Ax after the normal convergence
                // check. Re-test the true residual here so a converged iterate
                // produced exactly at a replacement is not reported as
                // MAX_ITER_REACHED merely because the replacement was the last
                // operation of the iteration.
                if (res <= tol_abs) {
                    result.status = SolverStatus::CONVERGED;
                    result.iterations = iter;
                    result.residual = res;
                    result.residual_relative = reference_norm > 0.0 ? res / reference_norm : 0.0;
                    return result;
                }
                // Restart the search direction after replacement. This avoids
                // carrying a direction built from a residual that no longer
                // represents b-Ax while retaining the current iterate.
                p = z;
                rsold = replaced_rsnew;
                continue;
            }
        }

        // beta = rsnew / rsold
        const double beta = rsnew / rsold;

        // p = z + beta p
        for (std::size_t i = 0; i < n; ++i) {
            p[i] = z[i] + beta * p[i];
        }
        if (null_space) null_space->remove(p);

        rsold = rsnew;
    }

    result.status = SolverStatus::MAX_ITER_REACHED;
    result.iterations = max_iter;
    mixed_precision_true_residual(A, b, x, rv);
    result.residual = krylov_norm2(rv, SolverPrecision::FP64, reduction);
    result.residual_relative = reference_norm > 0.0 ? result.residual / reference_norm : 0.0;
    return result;
}
} // namespace detail

// Diagnostic/qualification entry point: keeps the production solve_cg API
// unchanged while allowing V&V campaigns to isolate residual-replacement
// behavior without changing the stopping criterion.
inline SolverResult solve_cg_controlled(
    const SparseMatrix& A,
    const Vector& b,
    Vector& x,
    Preconditioner& preconditioner,
    std::size_t max_iter,
    double tolerance,
    CGResidualReplacementPolicy residual_policy,
    std::size_t periodic_replacement_interval = 0)
{
    return detail::solve_cg_impl(
        A, b, x, max_iter, tolerance, {}, {},
        &preconditioner, nullptr, true,
        residual_policy, periodic_replacement_interval);
}

inline SolverResult solve_cg(
    const SparseMatrix& A,
    const Vector& b,
    Vector& x,
    std::size_t max_iter = 1000,
    double tolerance = 1e-12,
    PrecisionPolicy precision = {},
    KrylovReductionPolicy reduction = {})
{
    return detail::solve_cg_impl(
        A, b, x, max_iter, tolerance, precision, reduction,
        nullptr, nullptr, true);
}

inline SolverResult solve_cg(
    const SparseMatrix& A,
    const Vector& b,
    Vector& x,
    Preconditioner& preconditioner,
    std::size_t max_iter = 1000,
    double tolerance = 1e-12,
    PrecisionPolicy precision = {},
    KrylovReductionPolicy reduction = {})
{
    return detail::solve_cg_impl(
        A, b, x, max_iter, tolerance, precision, reduction,
        &preconditioner, nullptr, true);
}

inline SolverResult solve_cg(
    const SparseMatrix& A,
    const Vector& b,
    Vector& x,
    const NullSpaceProjector& null_space,
    std::size_t max_iter = 1000,
    double tolerance = 1e-12,
    PrecisionPolicy precision = {},
    KrylovReductionPolicy reduction = {})
{
    return detail::solve_cg_impl(
        A, b, x, max_iter, tolerance, precision, reduction,
        nullptr, &null_space, true);
}

inline SolverResult solve_cg(
    const SparseMatrix& A,
    const Vector& b,
    Vector& x,
    Preconditioner& preconditioner,
    const NullSpaceProjector& null_space,
    std::size_t max_iter = 1000,
    double tolerance = 1e-12,
    PrecisionPolicy precision = {},
    KrylovReductionPolicy reduction = {})
{
    return detail::solve_cg_impl(
        A, b, x, max_iter, tolerance, precision, reduction,
        &preconditioner, &null_space, true);
}

// Solve with a preconditioner that has already been prepared for A. This is
// the low-level path used by reusable nonlinear/pressure-solver contexts.
inline SolverResult solve_cg_prepared(
    const SparseMatrix& A,
    const Vector& b,
    Vector& x,
    Preconditioner& preconditioner,
    std::size_t max_iter = 1000,
    double tolerance = 1e-12,
    PrecisionPolicy precision = {},
    KrylovReductionPolicy reduction = {},
    const NullSpaceProjector* null_space = nullptr)
{
    return detail::solve_cg_impl(
        A, b, x, max_iter, tolerance, precision, reduction,
        &preconditioner, null_space, false);
}

}  // namespace core
}  // namespace cfdx
