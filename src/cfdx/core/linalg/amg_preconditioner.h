#pragma once
#include "cfdx/core/linalg/amg_setup_footprint.h"
#include "cfdx/core/linalg/amg_reuse_budget_proof.h"
#include "cfdx/core/linalg/galerkin_csr_product.h"
#include "cfdx/core/linalg/algebraic_line_preconditioner.h"
#include "cfdx/core/linalg/linear_operator.h"
#include "cfdx/core/linalg/preconditioner.h"
#include "cfdx/core/linalg/sparse_matrix.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <iomanip>
#include <sstream>
#include <map>
#include <queue>
#include <stdexcept>
#include <string>
#include <set>
#include <utility>
#include <vector>

namespace cfdx::core {

enum class AMGInterpolationPolicy {
    DirectCF,
    SmoothedAggregation,
    DirectionalSemiCoarsening,
    EnergyMinimizingAggregation
};

enum class AMGSmootherPolicy {
    DampedJacobi,
    AlgebraicLines,
    AlgebraicLineGaussSeidel
};

// Multilevel AMG with selectable direct C/F or smoothed-aggregation
// interpolation and Galerkin coarse operators. The finest operator remains
// matrix-free during apply(); SparseMatrix is used during setup to build the
// hierarchy.
class MatrixFreeVcyclePreconditioner final : public Preconditioner {
public:
    MatrixFreeVcyclePreconditioner(const LinearOperatorBase& op,
                                   double omega = 0.7,
                                   std::size_t pre = 4,
                                   std::size_t post = 4,
                                   double strength_threshold = 0.25,
                                   std::size_t max_levels = 25,
                                   AMGInterpolationPolicy interpolation =
                                       AMGInterpolationPolicy::DirectCF,
                                   bool constant_null_space = false,
                                   bool require_smoother_certificate = true,
                                   AMGSmootherPolicy smoother = AMGSmootherPolicy::DampedJacobi,
                                   double prolongator_filter = 0.0,
                                   std::size_t max_cf_interpolation_entries = 0,
                                   double max_coarsening_fraction = 1.0,
                                   bool guard_fine_strength_reuse = false)
        : op_(op), configured_omega_(omega), omega_(omega), pre_(pre), post_(post),
          strength_threshold_(strength_threshold), max_levels_(max_levels),
          interpolation_(interpolation),
          constant_null_space_(constant_null_space),
          require_smoother_certificate_(require_smoother_certificate),
          smoother_policy_(smoother), prolongator_filter_(prolongator_filter),
          max_cf_interpolation_entries_(max_cf_interpolation_entries),
          max_coarsening_fraction_(max_coarsening_fraction),
          guard_fine_strength_reuse_(guard_fine_strength_reuse)
    {
        if (op.rows() != op.cols() || !(omega_ > 0.0 && omega_ < 2.0) ||
            !std::isfinite(strength_threshold_) || strength_threshold_ < 0.0 ||
            strength_threshold_ > 1.0 || max_levels_ == 0 ||
            !std::isfinite(prolongator_filter_) || prolongator_filter_ < 0.0 ||
            prolongator_filter_ >= 1.0 ||
            max_cf_interpolation_entries_ == 1 ||
            !std::isfinite(max_coarsening_fraction_) ||
            max_coarsening_fraction_ < 0.5 || max_coarsening_fraction_ > 1.0) {
            throw std::invalid_argument("invalid AMG operator");
        }
    }

private:
    static bool is_exactly_symmetric_for_galerkin(const SparseMatrix& a) {
        const auto* row=a.row_offsets_data();
        const auto* col=a.columns_data();
        const auto* value=a.values_data();
        for (std::size_t i=0;i<a.n_rows();++i) {
            for (auto k=row[i]; k<row[i+1]; ++k) {
                const auto j=col[k];
                if (j==i) continue;
                const auto* end=col+row[j+1];
                const auto* reverse=std::lower_bound(col+row[j],end,i);
                if (reverse==end || *reverse!=i || value[reverse-col]!=value[k])
                    return false;
            }
        }
        return true;
    }

public:
    bool setup(const SparseMatrix& A) override
    {
        last_setup_error_.clear();
        refresh_staging_.clear();
        refresh_staging_resize_events_ = 0;
        refresh_staging_graph_copies_ = 0;
        cg_budget_proof_.reset();
        active_cg_bound_.reset();
        cg_budget_prepare_attempted_=false;
        setup_strong_mask_.clear();
        setup_strong_count_ = 0;
        last_footprint_ = AMGSetupFootprint{};
        line_factor_fallback_levels_ = 0;
        numeric_line_fallbacks_ = 0;
        if (A.n_rows() != op_.rows() || A.n_cols() != op_.cols() ||
            A.n_rows() == 0 || !matrix_is_valid(A) ||
            (constant_null_space_ && !has_constant_null_space(A))) {
            last_setup_error_ = "invalid finest matrix, dimensions, CSR, or null-space contract";
            levels_.clear();
            first_aggregate_.clear();
            return false;
        }

        levels_.clear();
        first_aggregate_.clear();

        Level fine;
        fine.A = A;
        if (!build_diagonal(fine)) {
            last_setup_error_ = "invalid or zero diagonal on finest level";
            levels_.clear();
            return false;
        }
        if (!build_level_lines(fine)) {
            last_setup_error_ = "invalid finest algebraic-line factorization";
            return false;
        }
        levels_.push_back(std::move(fine));

        // Build a genuine multilevel hierarchy until the coarse problem is
        // small. Keep the first aggregation public for diagnostics/tests.
        // Keep a small but non-trivial dense coarse problem. Recursing to
        // 2 unknowns adds levels without improving the coarse solve materially;
        // a direct solve of <=16 unknowns is negligible and gives a cleaner
        // multilevel correction.
        constexpr std::size_t coarse_direct_limit = 16;
        // A certified Jacobi V-cycle for pinned CG should not lose exact
        // symmetry solely through round-off order in P^T(AP). Preserve it
        // on all coarse levels when the finest input is exactly symmetric;
        // leave approximate-symmetry, null-space and other smoother paths
        // on their existing arithmetic.
        const bool mirror_symmetric_pairs = require_smoother_certificate_ &&
            !constant_null_space_ && smoother_policy_==AMGSmootherPolicy::DampedJacobi &&
            is_exactly_symmetric_for_galerkin(A);
        has_mirrored_galerkin_=mirror_symmetric_pairs;
        while (levels_.back().A.n_rows() > coarse_direct_limit &&
               levels_.size() < max_levels_) {
            std::vector<TransferRow> prolongation;
            std::vector<std::size_t> aggregate;
            std::size_t coarse_n = 0;
            if (interpolation_ == AMGInterpolationPolicy::DirectionalSemiCoarsening) {
                build_directional_semicoarsening_interpolation(
                    levels_.back(), strength_threshold_, prolongation,
                    aggregate, coarse_n,
                    &last_footprint_.fallback_interpolation_rows,
                    prolongator_filter_, &levels_.back().directional_pairs);
            } else if (interpolation_ == AMGInterpolationPolicy::SmoothedAggregation ||
                       interpolation_ == AMGInterpolationPolicy::EnergyMinimizingAggregation) {
                build_smoothed_aggregation_interpolation(
                    levels_.back(), strength_threshold_, prolongation,
                    aggregate, coarse_n,
                    &last_footprint_.fallback_interpolation_rows, prolongator_filter_);
                if (interpolation_ == AMGInterpolationPolicy::EnergyMinimizingAggregation &&
                    !minimize_interpolation_energy(levels_.back(), aggregate,
                                                   coarse_n, prolongation)) {
                    last_setup_error_ = "energy-minimizing interpolation failed at level " +
                                        std::to_string(levels_.size() - 1);
                    levels_.clear();
                    first_aggregate_.clear();
                    return false;
                }
                if (levels_.size() == 1) {
                    std::vector<std::size_t> members(coarse_n, 0);
                    for (const std::size_t id : aggregate) {
                        if (id < coarse_n) ++members[id];
                    }
                    for (const std::size_t member_count : members) {
                        if (member_count == 1)
                            ++last_footprint_.singleton_aggregates;
                    }
                }
            } else {
                if (!build_cf_interpolation(levels_.back(), strength_threshold_,
                                            prolongation, aggregate, coarse_n,
                                            max_cf_interpolation_entries_)) {
                    last_setup_error_ = "Direct-CF interpolation construction failed at level " +
                                        std::to_string(levels_.size() - 1);
                    levels_.clear();
                    first_aggregate_.clear();
                    return false;
                }
            }
            // Stagnating nonsymmetric coarsening is NOT harmless. On the
            // captured pinned-Neumann NACA Fp, 25 increasingly weak levels
            // amplified one V-cycle by 3e14, while 5 effective levels were
            // bounded. Stop before constructing an unproductive coarse level
            // and use the already existing sparse terminal smoother. This
            // opt-in does not change the finest matrix, transfer formula,
            // SPD/CG hierarchy, or the external true-residual criteria.
            if (coarse_n == 0 ||
                coarse_n >= levels_.back().A.n_rows() ||
                (max_coarsening_fraction_ < 1.0 &&
                 static_cast<double>(coarse_n) >=
                     max_coarsening_fraction_ *
                         static_cast<double>(levels_.back().A.n_rows()))) {
                break;
            }

            // Filtered SA (including the directional SA construction) must
            // not publish an orphaned coarse basis function. Record the
            // deterministic injection repair before the Galerkin product.
            if (interpolation_ == AMGInterpolationPolicy::SmoothedAggregation ||
                interpolation_ == AMGInterpolationPolicy::DirectionalSemiCoarsening) {
                std::size_t repaired_rows = 0;
                if (!restore_orphaned_aggregate_columns(
                        aggregate, coarse_n, prolongation, repaired_rows)) {
                    last_setup_error_ = "invalid aggregate transfer at level " +
                                        std::to_string(levels_.size() - 1);
                    levels_.clear();
                    first_aggregate_.clear();
                    return false;
                }
                last_footprint_.orphan_column_anchor_rows += repaired_rows;
            }

            GalerkinCSRProduct product;
            SparseMatrix coarse;
            if (!product.symbolic(levels_.back().A, prolongation, coarse_n,
                                  mirror_symmetric_pairs) ||
                !product.numeric(levels_.back().A, prolongation, coarse,
                                 &last_footprint_.galerkin_dropped_entries) ||
                !matrix_is_valid(coarse)) {
                last_setup_error_ = "invalid Galerkin coarse matrix from level " +
                                    std::to_string(levels_.size() - 1);
                levels_.clear();
                first_aggregate_.clear();
                return false;
            }

            if (levels_.size() == 1) {
                first_aggregate_ = aggregate;
            }

            Level next;
            next.A = std::move(coarse);
            if (!build_diagonal(next)) {
                last_setup_error_ = "invalid or zero diagonal on coarse level " +
                                    std::to_string(levels_.size());
                levels_.clear();
                first_aggregate_.clear();
                return false;
            }
            if (!build_level_lines(next)) {
                last_setup_error_ = "invalid coarse algebraic-line factorization at level " +
                                    std::to_string(levels_.size());
                levels_.clear();
                return false;
            }
            levels_.back().aggregate = std::move(aggregate);
            levels_.back().prolongation = std::move(prolongation);
            levels_.back().coarse_product = std::move(product);
            levels_.push_back(std::move(next));
        }

        if (levels_.empty() || levels_.front().A.n_rows() == 0) {
            last_setup_error_ = "empty hierarchy after coarsening";
            levels_.clear();
            return false;
        }

        // A fresh hierarchy needs the same damping certification as a
        // numerically refreshed hierarchy. Recompute from the constructor
        // value so a previous difficult matrix cannot permanently poison a
        // later full rebuild. The certificate is a CG-safety contract: it
        // stays fail-closed on the SPD/CG path, while the general
        // nonsymmetric preconditioner path (outer GMRES/FGMRES/BiCGStab,
        // e.g. the nested LSC/BFBt pressure solve on H = D Q^-1 G - C)
        // keeps the pre-certificate behaviour -- configured damping, the
        // outer Krylov true-residual checks remaining authoritative. Every
        // structural check above is fail-closed on both paths; only the
        // damping certificate is policy-dependent.
        double safe_omega = 0.0;
        if (compute_stable_smoother_omega(levels_, safe_omega, &last_setup_error_)) {
            omega_ = safe_omega;
        } else if (require_smoother_certificate_) {
            levels_.clear();
            first_aggregate_.clear();
            return false;
        } else {
            omega_ = configured_omega_;
            last_setup_error_.clear();
        }
        // Retain a bit per CSR entry, not another graph allocation per row.
        // Compare future numeric updates against the original setup, not the
        // previous update: successive small coefficient changes cannot drift
        // arbitrarily far from the strength graph that chose interpolation.
        if (guard_fine_strength_reuse_ && levels_.size() > 1) {
            setup_strong_mask_.assign(levels_.front().A.nnz(), false);
            visit_strong_edges(levels_.front(), strength_threshold_,
                [&](std::size_t, std::size_t k, std::size_t) {
                    setup_strong_mask_[k] = true;
                    ++setup_strong_count_;
                });
        }
        return true;
    }

    bool can_reuse_unchanged(const ZeroStartCgRefreshBudget* budget) const noexcept override {
        if (!active_cg_bound_) return true;
        return budget && budget->max_iterations >= active_cg_bound_->steps &&
               budget->max_iterations <= 100000 &&
               budget->rhs_relative_tolerance > 0.0 && budget->rhs_relative_tolerance < 1.0 &&
               active_cg_bound_->residual_upper <= budget->rhs_relative_tolerance;
    }

    bool update_values(const SparseMatrix& A) override {
        return update_with_budget(A,nullptr);
    }

    bool update_values_for_zero_start_cg(
        const SparseMatrix& A,const ZeroStartCgRefreshBudget& budget) override {
        return update_with_budget(A,&budget);
    }

private:
    bool update_with_budget(const SparseMatrix& A,const ZeroStartCgRefreshBudget* budget)
    {
        last_setup_error_.clear();
        if (levels_.empty() || A.n_rows() != op_.rows() ||
            A.n_cols() != op_.cols() || !same_pattern(levels_.front().A, A) ||
            !matrix_is_valid(A) ||
            (constant_null_space_ && !has_constant_null_space(A))) {
            last_setup_error_ = "numeric refresh requires a valid matrix, unchanged CSR and compatible null space";
            return false;
        }

        // Transactionally stage only numeric state.  Copying `levels_` here
        // used to clone every aggregate and every prolongation row on each
        // pressure corrector even though interpolation is unchanged.  This
        // is particularly expensive for NACA N256's anisotropic hierarchy.
        // Keep the original transfer operators in levels_ until the staged
        // Galerkin matrices, diagonals, line factorizations and damping have
        // all passed their checks. Failure leaves the old hierarchy intact.
        // Keep the staging allocations across refreshes. They contain only
        // disposable numeric state, never the active transfer operators.
        // On success exchange buffers; on rejection retain the active levels.
        if (refresh_staging_.size() != levels_.size()) {
            refresh_staging_.resize(levels_.size());
            ++refresh_staging_resize_events_;
        }
        auto& refreshed = refresh_staging_;
        std::size_t refreshed_line_fallbacks = 0;
        for (std::size_t level = 0; level < refreshed.size(); ++level) {
            refreshed[level].use_lines = levels_[level].use_lines;
            // The line topology and its existing factors are used only when
            // a line smoother is active.  Its numeric refresh is itself
            // transactional, so preserve an independent copy until commit.
            if (refreshed[level].use_lines)
                refreshed[level].line_pc = levels_[level].line_pc;
        }
        // A retained staging matrix already has the exact active CSR graph.
        // On repeated refreshes only the fine numeric coefficients are needed.
        if (same_pattern(refreshed.front().A, A)) {
            std::copy(A.values_data(), A.values_data() + A.nnz(),
                      refreshed.front().A.values_data());
        } else {
            refreshed.front().A = A;
            ++refresh_staging_graph_copies_;
        }
        if (!build_diagonal(refreshed.front())) {
            last_setup_error_ = "invalid finest diagonal during numeric refresh";
            return false;
        }
        bool verify_candidate_budget=false;
        if (guard_fine_strength_reuse_ && levels_.size() > 1) {
            std::size_t count = 0;
            bool same = setup_strong_mask_.size() == A.nnz();
            visit_strong_edges(refreshed.front(), strength_threshold_,
                [&](std::size_t, std::size_t k, std::size_t) {
                    ++count;
                    if (k >= setup_strong_mask_.size() || !setup_strong_mask_[k])
                        same = false;
                });
            const bool graph_changed=!same || count!=setup_strong_count_;
            if (graph_changed && budget && has_mirrored_galerkin_ &&
                pre_==post_ && pre_>0 && !cg_budget_prepare_attempted_) {
                cg_budget_prepare_attempted_=true;
                cg_budget_proof_.emplace();
                if (!cg_budget_proof_->prepare(levels_)) cg_budget_proof_.reset();
            }
            verify_candidate_budget=graph_changed && budget && cg_budget_proof_.has_value();
            if (graph_changed && !verify_candidate_budget) {
                // Diagnose only rejected refreshes: compare the proposed
                // mask with the setup mask, and report margins on the last
                // accepted matrix and candidate (not a reconstructed setup A).
                std::vector<bool> candidate_mask(A.nnz(), false);
                visit_strong_edges(refreshed.front(), strength_threshold_,
                    [&](std::size_t, std::size_t k, std::size_t) {
                        candidate_mask[k] = true;
                    });
                std::size_t added = 0, removed = 0;
                std::size_t first_added = A.nnz(), first_removed = A.nnz();
                for (std::size_t k = 0; k < A.nnz(); ++k) {
                    const bool was_strong =
                        k < setup_strong_mask_.size() && setup_strong_mask_[k];
                    if (candidate_mask[k] && !was_strong) {
                        if (added++ == 0) first_added = k;
                    } else if (!candidate_mask[k] && was_strong) {
                        if (removed++ == 0) first_removed = k;
                    }
                }
                std::ostringstream detail;
                detail << std::setprecision(17)
                       << "fine strength graph changed since hierarchy setup"
                       << " setup_edges=" << setup_strong_count_
                       << " candidate_edges=" << count
                       << " added=" << added << " removed=" << removed;
                const auto describe_edge = [&](const char* label, std::size_t k) {
                    if (k == A.nnz()) return;
                    const auto* offsets = A.row_offsets_data();
                    const auto i = static_cast<std::size_t>(
                        std::upper_bound(offsets, offsets + A.n_rows() + 1, k)
                        - offsets - 1);
                    const auto j = A.columns_data()[k];
                    detail << ' ' << label << "_row=" << i
                           << " col=" << j;
                    const auto describe_state = [&](const char* state, const Level& L) {
                        const double di = 1.0 / L.inv_diag[i];
                        const auto* values = L.A.values_data();
                        double row_sum = di, opposite_max = 0.0, absolute_max = 0.0;
                        for (std::size_t q = offsets[i]; q < offsets[i + 1]; ++q) {
                            if (A.columns_data()[q] == i) continue;
                            row_sum += values[q];
                            absolute_max = std::max(absolute_max, std::abs(values[q]));
                            if (di * values[q] < 0.0)
                                opposite_max = std::max(opposite_max, std::abs(values[q]));
                        }
                        const double scale = opposite_max > 0.0 ? opposite_max : absolute_max;
                        detail << ' ' << state << "_value=" << values[k]
                               << " diag=" << di
                               << " scale=" << scale
                               << " strength_margin="
                               << strong_edge_margin(values[k], scale, strength_threshold_)
                               << " row_sum_margin="
                               << (0.9 * std::abs(di) - std::abs(row_sum))
                               << " opposite_sign=" << (di * values[k] < 0.0)
                               << " use_opposite_sign=" << (opposite_max > 0.0);
                    };
                    describe_state("accepted", levels_.front());
                    describe_state("candidate", refreshed.front());
                };
                describe_edge("first_added", first_added);
                describe_edge("first_removed", first_removed);
                last_setup_error_ = detail.str();
                return false; // caller can explicitly rebuild; old state intact
            }
        }
        if (!refresh_level_lines(refreshed.front(), true, refreshed_line_fallbacks)) {
            last_setup_error_ = "finest line topology or factor rejected during numeric refresh";
            return false;
        }

        std::size_t dropped_entries = 0;
        for (std::size_t level = 0; level + 1 < refreshed.size(); ++level) {
            const std::size_t coarse_n = levels_[level + 1].A.n_rows();
            // The product overwrites every coarse value after validating
            // the complete pruned graph. Old numeric coefficients in staging
            // are immaterial. Copy the active graph only on first use or
            // when the staged graph is incompatible.
            if (!same_pattern(refreshed[level + 1].A, levels_[level + 1].A)) {
                refreshed[level + 1].A = levels_[level + 1].A;
                ++refresh_staging_graph_copies_;
            }
            if (!levels_[level].coarse_product.numeric_into_existing(
                    refreshed[level].A, levels_[level].prolongation,
                    refreshed[level + 1].A, &dropped_entries) ||
                !matrix_is_valid(refreshed[level + 1].A) ||
                refreshed[level + 1].A.n_rows() != coarse_n) {
                last_setup_error_ = "invalid Galerkin numeric refresh from level " +
                                    std::to_string(level);
                return false;
            }
            if (!build_diagonal(refreshed[level + 1]) ||
                !refresh_level_lines(refreshed[level + 1], false, refreshed_line_fallbacks)) {
                last_setup_error_ = "invalid diagonal or line factor during numeric refresh at level " +
                                    std::to_string(level + 1);
                return false;
            }
        }

        double refreshed_omega = 0.0;
        if (!compute_stable_smoother_omega(refreshed, refreshed_omega, &last_setup_error_)) {
            if (require_smoother_certificate_) return false;
            refreshed_omega = omega_;
            last_setup_error_.clear();
        }

        std::optional<detail::AMGReuseBudgetProof::Result> candidate_bound;
        if (verify_candidate_budget) {
            // Prove compatibility with the actual existing CG request.
            // No structural rejection is bypassed on unavailable proof.
            candidate_bound=cg_budget_proof_->check(refreshed,levels_,refreshed_omega,
                budget->max_iterations,budget->rhs_relative_tolerance);
            if (!candidate_bound) {
                last_setup_error_="fine strength graph changed; could not verify the retained hierarchy within CG budget";
                return false;
            }
        }

        // Numeric-only commit: aggregate and interpolation storage is never
        // moved or copied.  Move-assignments are noexcept for these standard
        // containers, so no half-updated hierarchy can be observed.
        for (std::size_t level = 0; level < levels_.size(); ++level) {
            std::swap(levels_[level].A, refreshed[level].A);
            levels_[level].inv_diag.swap(refreshed[level].inv_diag);
            levels_[level].use_lines = refreshed[level].use_lines;
            if (levels_[level].use_lines)
                std::swap(levels_[level].line_pc, refreshed[level].line_pc);
        }
        // Publish the bound only with its hierarchy. A failed refresh must
        // not clear the prior restriction; an ordinary refresh removes it.
        active_cg_bound_ = candidate_bound;
        numeric_line_fallbacks_ = refreshed_line_fallbacks;
        omega_ = refreshed_omega;
        last_footprint_.galerkin_dropped_entries += dropped_entries;
        return true;
    }

public:
    std::size_t finest_directional_pairs() const {
        if (interpolation_ != AMGInterpolationPolicy::DirectionalSemiCoarsening ||
            levels_.size() < 2) return 0;
        return levels_.front().directional_pairs;
    }

    double smoother_omega() const noexcept { return omega_; }
    std::size_t line_factor_fallback_levels() const noexcept {
        return line_factor_fallback_levels_;
    }
    std::size_t numeric_line_fallbacks() const noexcept {
        return numeric_line_fallbacks_;
    }
    std::size_t finest_line_coverage() const noexcept {
        return levels_.empty() || !levels_.front().use_lines ? 0 :
               levels_.front().line_pc.covered_rows();
    }
    double finest_line_coupling_share() const noexcept {
        return levels_.empty() ? 0.0 : levels_.front().line_pc.coupling_share();
    }
    std::size_t finest_longest_line() const noexcept {
        return levels_.empty() || !levels_.front().use_lines ? 0 :
               levels_.front().line_pc.longest_line();
    }

    std::size_t refresh_staging_resize_events() const noexcept { return refresh_staging_resize_events_; }
    std::size_t refresh_staging_graph_copies() const noexcept { return refresh_staging_graph_copies_; }
    const std::string& last_setup_error() const noexcept { return last_setup_error_; }

    std::size_t coarse_size() const noexcept
    {
        if (levels_.size() < 2) return levels_.empty() ? 0 : levels_.front().A.n_rows();
        return levels_[1].A.n_rows();
    }

    std::size_t aggregate_of(std::size_t fine_cell) const
    {
        if (fine_cell >= first_aggregate_.size()) {
            throw std::out_of_range("aggregate_of: fine-cell index out of range");
        }
        return first_aggregate_[fine_cell];
    }

    std::vector<std::size_t> hierarchy_level_sizes() const
    {
        std::vector<std::size_t> sizes;
        sizes.reserve(levels_.size());
        for (const auto& level : levels_) sizes.push_back(level.A.n_rows());
        return sizes;
    }

    // Complexity diagnostics for AMG on stretched meshes.  High operator
    // complexity (sum(nnz(A_l))/nnz(A_0)) often exposes overly dense coarse
    // Galerkin stencils even if the fine-grid Krylov count looks good.
    std::vector<std::size_t> hierarchy_level_nnz() const
    {
        std::vector<std::size_t> sizes;
        sizes.reserve(levels_.size());
        for (const auto& level : levels_) sizes.push_back(level.A.nnz());
        return sizes;
    }

    double operator_complexity() const noexcept
    {
        if (levels_.empty() || levels_.front().A.nnz() == 0) return 0.0;
        double total = 0.0;
        for (const auto& level : levels_) total += static_cast<double>(level.A.nnz());
        return total / static_cast<double>(levels_.front().A.nnz());
    }

    double grid_complexity() const noexcept
    {
        if (levels_.empty() || levels_.front().A.n_rows() == 0) return 0.0;
        double total = 0.0;
        for (const auto& level : levels_) total += static_cast<double>(level.A.n_rows());
        return total / static_cast<double>(levels_.front().A.n_rows());
    }

    const AMGSetupFootprint& setup_footprint() const noexcept
    {
        // Reporting-only counters of the AMG setup decisions that can degrade
        // the coarse-grid quality: singleton smoothed-aggregation aggregates,
        // fallback interpolation rows and Galerkin entries dropped as
        // numerically zero. The counters are reset at the start of setup()
        // and are deliberately kept when a setup attempt fails, so the
        // footprint of a failed attempt stays visible for diagnostics.
        // update_values() accumulates Galerkin drops only after a numeric
        // hierarchy refresh succeeds; failed refreshes do not commit counts. No tolerance or acceptance criterion reads them.
        return last_footprint_;
    }

    double first_prolongation_energy() const
    {
        if (levels_.size() < 2 || levels_.front().prolongation.empty())
            throw std::out_of_range("first_prolongation_energy: hierarchy unavailable");
        return interpolation_energy(levels_.front().A, levels_.front().prolongation);
    }

    double prolongation_row_sum_min() const
    {
        if (levels_.size() < 2 || levels_.front().prolongation.empty())
            throw std::out_of_range("prolongation_row_sum_min: hierarchy unavailable");
        double value = std::numeric_limits<double>::infinity();
        for (std::size_t i = 0; i < levels_.front().prolongation.size(); ++i)
            value = std::min(value, prolongation_row_sum(i));
        return value;
    }

    double prolongation_row_sum_max() const
    {
        if (levels_.size() < 2 || levels_.front().prolongation.empty())
            throw std::out_of_range("prolongation_row_sum_max: hierarchy unavailable");
        double value = -std::numeric_limits<double>::infinity();
        for (std::size_t i = 0; i < levels_.front().prolongation.size(); ++i)
            value = std::max(value, prolongation_row_sum(i));
        return value;
    }

    double first_prolongation_linear_mode_relative_error() const
    {
        if (levels_.size() < 2 || levels_.front().prolongation.empty())
            throw std::out_of_range("first_prolongation_linear_mode_relative_error: hierarchy unavailable");
        const auto& P = levels_.front().prolongation;
        const std::size_t n = P.size();
        std::vector<double> coarse_coordinate(
            levels_[1].A.n_rows(), std::numeric_limits<double>::quiet_NaN());
        for (std::size_t i = 0; i < n; ++i) {
            if (P[i].size() == 1 && std::abs(P[i][0].second - 1.0) <= 1e-12) {
                const std::size_t c = P[i][0].first;
                if (c < coarse_coordinate.size()) coarse_coordinate[c] = static_cast<double>(i);
            }
        }
        for (double value : coarse_coordinate)
            if (!std::isfinite(value)) return std::numeric_limits<double>::infinity();

        double error2 = 0.0;
        double norm2 = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            double interpolated = 0.0;
            for (const auto& [c, weight] : P[i])
                interpolated += weight * coarse_coordinate[c];
            const double error = interpolated - static_cast<double>(i);
            error2 += error * error;
            norm2 += static_cast<double>(i) * static_cast<double>(i);
        }
        return std::sqrt(error2 / std::max(norm2, 1.0));
    }

    double first_coarse_symmetry_relative_error() const
    {
        if (levels_.size() < 2)
            throw std::out_of_range("first_coarse_symmetry_relative_error: hierarchy unavailable");
        const auto& A = levels_[1].A;
        const auto* row = A.row_offsets_data();
        const auto* col = A.columns_data();
        const auto* val = A.values_data();
        double defect2 = 0.0;
        double scale2 = 0.0;
        for (std::size_t i = 0; i < A.n_rows(); ++i) {
            for (std::size_t k = row[i]; k < row[i + 1]; ++k) {
                const std::size_t j = col[k];
                double transpose = 0.0;
                for (std::size_t q = row[j]; q < row[j + 1]; ++q)
                    if (col[q] == i) transpose += val[q];
                const double defect = val[k] - transpose;
                defect2 += defect * defect;
                scale2 += val[k] * val[k];
            }
        }
        return std::sqrt(defect2 / std::max(scale2, 1.0));
    }

    double first_prolongation_mode_relative_error(std::size_t mode) const
    {
        if (levels_.size() < 2 || levels_.front().prolongation.empty() || mode == 0)
            throw std::out_of_range("first_prolongation_mode_relative_error: hierarchy unavailable");
        const auto& P = levels_.front().prolongation;
        const std::size_t n = P.size();
        std::vector<double> coarse_mode(levels_[1].A.n_rows(), 0.0);
        for (std::size_t i = 0; i < n; ++i) {
            if (P[i].size() == 1 && std::abs(P[i][0].second - 1.0) <= 1e-12) {
                const std::size_t c = P[i][0].first;
                if (c < coarse_mode.size()) {
                    coarse_mode[c] = std::sin(
                        3.14159265358979323846 * static_cast<double>(mode * (i + 1)) /
                        static_cast<double>(n + 1));
                }
            }
        }
        double error2 = 0.0;
        double norm2 = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            double interpolated = 0.0;
            for (const auto& [coarse, weight] : P[i])
                interpolated += weight * coarse_mode[coarse];
            const double exact = std::sin(
                3.14159265358979323846 * static_cast<double>(mode * (i + 1)) /
                static_cast<double>(n + 1));
            const double error = interpolated - exact;
            error2 += error * error;
            norm2 += exact * exact;
        }
        return std::sqrt(error2 / std::max(norm2, 1.0));
    }

    std::size_t first_prolongation_row_nnz_min() const
    {
        if (levels_.size() < 2 || levels_.front().prolongation.empty())
            throw std::out_of_range("first_prolongation_row_nnz_min: hierarchy unavailable");
        std::size_t value = std::numeric_limits<std::size_t>::max();
        for (const auto& row : levels_.front().prolongation)
            value = std::min(value, row.size());
        return value;
    }

    std::size_t first_prolongation_row_nnz_max() const
    {
        if (levels_.size() < 2 || levels_.front().prolongation.empty())
            throw std::out_of_range("first_prolongation_row_nnz_max: hierarchy unavailable");
        std::size_t value = 0;
        for (const auto& row : levels_.front().prolongation)
            value = std::max(value, row.size());
        return value;
    }

    double first_prolongation_weight_min() const
    {
        if (levels_.size() < 2 || levels_.front().prolongation.empty())
            throw std::out_of_range("first_prolongation_weight_min: hierarchy unavailable");
        double value = std::numeric_limits<double>::infinity();
        for (const auto& row : levels_.front().prolongation)
            for (const auto& [coarse, weight] : row) {
                (void)coarse;
                value = std::min(value, weight);
            }
        return value;
    }

    double first_prolongation_weight_max() const
    {
        if (levels_.size() < 2 || levels_.front().prolongation.empty())
            throw std::out_of_range("first_prolongation_weight_max: hierarchy unavailable");
        double value = -std::numeric_limits<double>::infinity();
        for (const auto& row : levels_.front().prolongation)
            for (const auto& [coarse, weight] : row) {
                (void)coarse;
                value = std::max(value, weight);
            }
        return value;
    }

    std::size_t first_prolongation_negative_count() const
    {
        if (levels_.size() < 2 || levels_.front().prolongation.empty())
            throw std::out_of_range("first_prolongation_negative_count: hierarchy unavailable");
        std::size_t count = 0;
        for (const auto& row : levels_.front().prolongation)
            for (const auto& [coarse, weight] : row) {
                (void)coarse;
                if (weight < 0.0) ++count;
            }
        return count;
    }

    double first_coarse_diagonal_min() const
    {
        if (levels_.size() < 2)
            throw std::out_of_range("first_coarse_diagonal_min: hierarchy unavailable");
        const auto& A = levels_[1].A;
        double value = std::numeric_limits<double>::infinity();
        const auto* row = A.row_offsets_data();
        const auto* col = A.columns_data();
        const auto* val = A.values_data();
        for (std::size_t i = 0; i < A.n_rows(); ++i) {
            double diag = 0.0;
            for (std::size_t k = row[i]; k < row[i + 1]; ++k)
                if (col[k] == i) diag += val[k];
            value = std::min(value, diag);
        }
        return value;
    }

    double first_coarse_diagonal_max() const
    {
        if (levels_.size() < 2)
            throw std::out_of_range("first_coarse_diagonal_max: hierarchy unavailable");
        const auto& A = levels_[1].A;
        double value = -std::numeric_limits<double>::infinity();
        const auto* row = A.row_offsets_data();
        const auto* col = A.columns_data();
        const auto* val = A.values_data();
        for (std::size_t i = 0; i < A.n_rows(); ++i) {
            double diag = 0.0;
            for (std::size_t k = row[i]; k < row[i + 1]; ++k)
                if (col[k] == i) diag += val[k];
            value = std::max(value, diag);
        }
        return value;
    }

    double first_coarse_gershgorin_lower_bound() const
    {
        if (levels_.size() < 2)
            throw std::out_of_range("first_coarse_gershgorin_lower_bound: hierarchy unavailable");
        const auto& A = levels_[1].A;
        double value = std::numeric_limits<double>::infinity();
        const auto* row = A.row_offsets_data();
        const auto* col = A.columns_data();
        const auto* val = A.values_data();
        for (std::size_t i = 0; i < A.n_rows(); ++i) {
            double diag = 0.0;
            double offdiag = 0.0;
            for (std::size_t k = row[i]; k < row[i + 1]; ++k) {
                if (col[k] == i) diag += val[k];
                else offdiag += std::abs(val[k]);
            }
            value = std::min(value, diag - offdiag);
        }
        return value;
    }

    struct ProlongationRowDiagnostic {
        std::size_t fine_index = 0;
        std::vector<std::pair<std::size_t, double>> entries;
    };

    // Diagnostic-only access to the first/last interpolation rows. This exposes
    // the actual stored P weights without changing the hierarchy construction.
    std::vector<ProlongationRowDiagnostic> prolongation_boundary_rows(
        std::size_t level, std::size_t count) const
    {
        std::vector<ProlongationRowDiagnostic> out;
        if (level + 1 >= levels_.size() || count == 0) return out;
        const auto& P = levels_[level].prolongation;
        const std::size_t n = P.size();
        const std::size_t take = std::min(count, n);
        out.reserve(2 * take);
        for (std::size_t i = 0; i < take; ++i)
            out.push_back({i, P[i]});
        const std::size_t begin = n - take;
        for (std::size_t i = begin; i < n; ++i)
            if (i >= take)
                out.push_back({i, P[i]});
        return out;
    }

    struct TransferDiagnostic {
        std::size_t level = 0;
        std::size_t fine_size = 0;
        std::size_t coarse_size = 0;
        std::size_t nnz = 0;
        std::size_t negative_weights = 0;
        double row_sum_min = 0.0;
        double row_sum_max = 0.0;
        double weight_min = 0.0;
        double weight_max = 0.0;
        double column_norm_min = 0.0;
        double column_norm_max = 0.0;
        double constant_mode_error = 0.0;
        double linear_mode_error = 0.0;
        double sine1_mode_error = 0.0;
        double sine2_mode_error = 0.0;
        double galerkin_relative_error = 0.0;
        double coarse_symmetry_relative_error = 0.0;
        double coarse_diagonal_min = 0.0;
        double coarse_diagonal_max = 0.0;
        double coarse_gershgorin_lower_bound = 0.0;
    };

    struct TransferColumnCoverage {
        std::size_t zero_columns = 0;
        std::size_t min_nnz = 0;
        std::size_t max_nnz = 0;
        std::size_t anchored_columns = 0;
    };

    TransferColumnCoverage transfer_column_coverage(std::size_t level) const
    {
        if (level + 1 >= levels_.size())
            throw std::out_of_range("transfer_column_coverage: invalid level");
        const auto& P = levels_[level].prolongation;
        const std::size_t nc = levels_[level + 1].A.n_rows();
        std::vector<std::size_t> nnz(nc, 0), anchors(nc, 0);
        for (const auto& row : P) {
            for (const auto& [c, w] : row) {
                if (c >= nc) continue;
                ++nnz[c];
                if (row.size() == 1 && std::abs(w - 1.0) <= 1e-14) ++anchors[c];
            }
        }
        TransferColumnCoverage out;
        out.min_nnz = nnz.empty() ? 0 : *std::min_element(nnz.begin(), nnz.end());
        out.max_nnz = nnz.empty() ? 0 : *std::max_element(nnz.begin(), nnz.end());
        out.zero_columns = static_cast<std::size_t>(std::count(nnz.begin(), nnz.end(), 0));
        out.anchored_columns = static_cast<std::size_t>(std::count_if(anchors.begin(), anchors.end(),
            [](std::size_t n) { return n > 0; }));
        return out;
    }

    std::vector<TransferDiagnostic> transfer_diagnostics() const
    {
        std::vector<TransferDiagnostic> out;
        if (levels_.size() < 2) return out;
        out.reserve(levels_.size() - 1);

        constexpr double pi = 3.14159265358979323846;
        for (std::size_t l = 0; l + 1 < levels_.size(); ++l) {
            const auto& P = levels_[l].prolongation;
            const std::size_t n = levels_[l].A.n_rows();
            const std::size_t nc = levels_[l + 1].A.n_rows();
            TransferDiagnostic d;
            d.level = l;
            d.fine_size = n;
            d.coarse_size = nc;
            d.row_sum_min = std::numeric_limits<double>::infinity();
            d.row_sum_max = -std::numeric_limits<double>::infinity();
            d.weight_min = std::numeric_limits<double>::infinity();
            d.weight_max = -std::numeric_limits<double>::infinity();

            std::vector<double> cnorm(nc, 0.0);
            std::vector<double> denom(nc, 0.0);
            std::vector<double> x1(nc, 0.0), s1(nc, 0.0), s2(nc, 0.0);
            for (std::size_t i = 0; i < P.size(); ++i) {
                const double xi = static_cast<double>(i);
                const double q = pi * static_cast<double>(i + 1) /
                                 static_cast<double>(n + 1);
                const double mode1 = std::sin(q);                const double mode2 = std::sin(2.0 * q);
                double sum = 0.0;
                for (const auto& [coarse, weight] : P[i]) {
                    if (coarse >= nc || !std::isfinite(weight)) continue;
                    ++d.nnz;
                    sum += weight;
                    d.weight_min = std::min(d.weight_min, weight);
                    d.weight_max = std::max(d.weight_max, weight);
                    if (weight < 0.0) ++d.negative_weights;
                    cnorm[coarse] += weight * weight;
                    denom[coarse] += weight * weight;
                    x1[coarse] += weight * weight * xi;
                    s1[coarse] += weight * weight * mode1;
                    s2[coarse] += weight * weight * mode2;
                }
                d.row_sum_min = std::min(d.row_sum_min, sum);
                d.row_sum_max = std::max(d.row_sum_max, sum);
            }

            for (std::size_t c = 0; c < nc; ++c) {
                if (denom[c] > 0.0) {
                    x1[c] /= denom[c];
                    s1[c] /= denom[c];
                    s2[c] /= denom[c];
                }
            }

            for (double& v : cnorm) v = std::sqrt(v);
            if (!cnorm.empty()) {
                d.column_norm_min = *std::min_element(cnorm.begin(), cnorm.end());
                d.column_norm_max = *std::max_element(cnorm.begin(), cnorm.end());
            }

            auto mode_error = [&](auto coarse_mode, auto fine_mode) {
                double e2 = 0.0;
                double n2 = 0.0;
                for (std::size_t i = 0; i < n; ++i) {
                    double interpolated = 0.0;
                    for (const auto& [coarse, weight] : P[i])
                        if (coarse < nc) interpolated += weight * coarse_mode(coarse);
                    const double exact = fine_mode(i);
                    const double e = interpolated - exact;
                    e2 += e * e;
                    n2 += exact * exact;
                }
                return std::sqrt(e2 / std::max(n2, 1e-300));
            };

            d.constant_mode_error = std::max(
                std::abs(d.row_sum_min - 1.0),
                std::abs(d.row_sum_max - 1.0));
            d.linear_mode_error = mode_error(
                [&](std::size_t c) { return x1[c]; },
                [&](std::size_t i) { return static_cast<double>(i); });
            d.sine1_mode_error = mode_error(
                [&](std::size_t c) { return s1[c]; },
                [&](std::size_t i) {
                    return std::sin(pi * static_cast<double>(i + 1) /
                                     static_cast<double>(n + 1));
                });
            d.sine2_mode_error = mode_error(
                [&](std::size_t c) { return s2[c]; },
                [&](std::size_t i) {
                    return std::sin(2.0 * pi * static_cast<double>(i + 1) /
                                     static_cast<double>(n + 1));
                });

            d.galerkin_relative_error = galerkin_relative_error(l);

            const auto& Ac = levels_[l + 1].A;
            const auto* row = Ac.row_offsets_data();
            const auto* col = Ac.columns_data();
            const auto* val = Ac.values_data();
            double sym_e2 = 0.0;
            double sym_n2 = 0.0;
            d.coarse_diagonal_min = std::numeric_limits<double>::infinity();
            d.coarse_diagonal_max = -std::numeric_limits<double>::infinity();
            d.coarse_gershgorin_lower_bound = std::numeric_limits<double>::infinity();
            for (std::size_t i = 0; i < nc; ++i) {
                double diag = 0.0;
                double offdiag = 0.0;
                for (std::size_t k = row[i]; k < row[i + 1]; ++k) {
                    const std::size_t j = col[k];
                    if (j == i) diag += val[k];
                    else offdiag += std::abs(val[k]);
                    double transpose = 0.0;
                    if (j < nc) {
                        for (std::size_t q = row[j]; q < row[j + 1]; ++q)
                            if (col[q] == i) transpose += val[q];
                    }
                    const double e = val[k] - transpose;
                    sym_e2 += e * e;
                    sym_n2 += val[k] * val[k];
                }
                d.coarse_diagonal_min = std::min(d.coarse_diagonal_min, diag);
                d.coarse_diagonal_max = std::max(d.coarse_diagonal_max, diag);
                d.coarse_gershgorin_lower_bound =
                    std::min(d.coarse_gershgorin_lower_bound, diag - offdiag);
            }
            d.coarse_symmetry_relative_error =
                std::sqrt(sym_e2 / std::max(sym_n2, 1e-300));
            out.push_back(d);
        }
        return out;
    }

    double galerkin_relative_error(std::size_t level) const
    {
        if(level+1>=levels_.size()) throw std::out_of_range("galerkin_relative_error: invalid level");
        const auto& A=levels_[level].A; const auto& P=levels_[level].prolongation;
        const auto& Ac=levels_[level+1].A; const std::size_t nc=Ac.n_rows();
        std::vector<std::map<std::size_t,double>> ref(nc);
        const auto* ar=A.row_offsets_data(); const auto* ac=A.columns_data(); const auto* av=A.values_data();
        for(std::size_t i=0;i<A.n_rows();++i)
            for(std::size_t k=ar[i];k<ar[i+1];++k)
                for(const auto& [ci,wi]:P[i])
                    for(const auto& [cj,wj]:P[ac[k]])
                        ref[ci][cj]+=wi*av[k]*wj;
        const auto* rr=Ac.row_offsets_data(); const auto* cc=Ac.columns_data(); const auto* vv=Ac.values_data();
        double e2=0.0,r2=0.0;
        for(std::size_t i=0;i<nc;++i) {
            std::map<std::size_t,double> stored;
            for(std::size_t k=rr[i];k<rr[i+1];++k) stored[cc[k]]+=vv[k];
            std::set<std::size_t> cols;
            for(const auto& [j,v]:ref[i]) { (void)v; cols.insert(j); }
            for(const auto& [j,v]:stored) { (void)v; cols.insert(j); }
            for(const auto j:cols) {
                const double rv=ref[i].count(j)?ref[i].at(j):0.0;
                const double sv=stored.count(j)?stored.at(j):0.0;
                const double e=sv-rv; e2+=e*e; r2+=rv*rv;
            }
        }
        return std::sqrt(e2/std::max(r2,1e-300));
    }

    double two_grid_residual_ratio(std::size_t level, const Vector& rhs) const
    {
        if (level + 1 >= levels_.size()) {
            throw std::out_of_range(
                "two_grid_residual_ratio: invalid level=" +
                std::to_string(level) +
                " hierarchy_levels=" + std::to_string(levels_.size()));
        }
        if (rhs.size() != levels_[level].A.n_rows()) {
            throw std::out_of_range(
                "two_grid_residual_ratio: rhs size mismatch at level=" +
                std::to_string(level) +
                " fine_size=" + std::to_string(levels_[level].A.n_rows()) +
                " rhs_size=" + std::to_string(rhs.size()));
        }

        Vector x(rhs.size(), 0.0), Ax(rhs.size()), res(rhs.size());
        if (!smooth(level, rhs, x, pre_) || !apply_operator(level, x, Ax))
            return std::numeric_limits<double>::infinity();
        for (std::size_t i = 0; i < rhs.size(); ++i)
            res(i) = rhs(i) - Ax(i);
        const double before = res.norm2();
        if (!(before > 0.0) || !std::isfinite(before)) return 0.0;

        const std::size_t nc = levels_[level + 1].A.n_rows();
        Vector rc(nc, 0.0);
        for (std::size_t i = 0; i < rhs.size(); ++i)
            for (const auto& [c, w] : levels_[level].prolongation[i])
                rc(c) += w * res(i);

        // Exact dense coarse solves are retained only for tiny systems. For
        // intermediate levels use PCG with Jacobi scaling; this keeps the
        // two-grid diagnostic mathematically representative while avoiding
        // O(n_c^3) work at the 2048-unknown first coarse level.
        Vector ec(nc, 0.0);
        const auto& Ac = levels_[level + 1].A;
        const auto* row = Ac.row_offsets_data();
        const auto* col = Ac.columns_data();
        const auto* val = Ac.values_data();
        Vector r = rc, z(nc, 0.0), p(nc, 0.0), Ap(nc, 0.0);
        double rz = 0.0;
        double rhs_norm2 = 0.0;
        for (std::size_t i = 0; i < nc; ++i) {
            rhs_norm2 += rc(i) * rc(i);
            double diag = 0.0;
            for (std::size_t k = row[i]; k < row[i + 1]; ++k)
                if (col[k] == i) diag += val[k];
            if (!std::isfinite(diag) || diag <= 0.0) return std::numeric_limits<double>::infinity();
            z(i) = r(i) / diag;
            p(i) = z(i);
            rz += r(i) * z(i);
        }

        const double rhs_norm = std::sqrt(rhs_norm2);
        if (rhs_norm > 0.0) {
            const std::size_t max_iter = std::max<std::size_t>(100, 4 * nc);
            const double target = 1e-12 * rhs_norm;
            bool converged = false;
            for (std::size_t iter = 0; iter < max_iter; ++iter) {
                const auto values = Ac.matvec(p);
                for (std::size_t i = 0; i < nc; ++i) Ap(i) = values[i];
                double pAp = 0.0;
                for (std::size_t i = 0; i < nc; ++i) pAp += p(i) * Ap(i);
                if (!std::isfinite(pAp) || pAp <= 0.0) return std::numeric_limits<double>::infinity();
                const double alpha = rz / pAp;
                for (std::size_t i = 0; i < nc; ++i) {
                    ec(i) += alpha * p(i);
                    r(i) -= alpha * Ap(i);
                }
                double rr = 0.0;
                for (std::size_t i = 0; i < nc; ++i) rr += r(i) * r(i);
                if (std::sqrt(rr) <= target) {
                    converged = true;
                    break;
                }
                double rz_new = 0.0;
                for (std::size_t i = 0; i < nc; ++i) {
                    double diag = 0.0;
                    for (std::size_t k = row[i]; k < row[i + 1]; ++k)
                        if (col[k] == i) diag += val[k];
                    z(i) = r(i) / diag;
                    rz_new += r(i) * z(i);
                }
                const double beta = rz_new / rz;
                for (std::size_t i = 0; i < nc; ++i) p(i) = z(i) + beta * p(i);
                rz = rz_new;
            }
            if (!converged) return std::numeric_limits<double>::infinity();
        }

        for (std::size_t i = 0; i < x.size(); ++i) {
            double corr = 0.0;
            for (const auto& [c, w] : levels_[level].prolongation[i])
                corr += w * ec(c);
            x(i) += corr;
        }
        if (!smooth(level, rhs, x, post_, true) || !apply_operator(level, x, Ax))
            return std::numeric_limits<double>::infinity();
        for (std::size_t i = 0; i < rhs.size(); ++i)
            res(i) = rhs(i) - Ax(i);
        return res.norm2() / std::max(before, 1e-300);
    }

    double two_grid_sine_mode_residual_ratio(std::size_t level, std::size_t mode) const
    {
        if (level + 1 >= levels_.size() || mode == 0) {
            throw std::out_of_range("two_grid_sine_mode_residual_ratio: invalid level or mode");
        }
        const std::size_t n = levels_[level].A.n_rows();
        Vector exact(n, 0.0);
        constexpr double pi = 3.14159265358979323846;
        for (std::size_t i = 0; i < n; ++i) {
            exact(i) = std::sin(pi * static_cast<double>(mode * (i + 1)) /
                                 static_cast<double>(n + 1));
        }
        Vector rhs(n, 0.0);
        if (!apply_operator(level, exact, rhs)) {
            return std::numeric_limits<double>::infinity();
        }
        return two_grid_residual_ratio(level, rhs);
    }

    double sine_mode_vcycle_energy_ratio(std::size_t level,
                                            std::size_t mode) const
    {
        if (level >= levels_.size() || mode == 0)
            throw std::out_of_range("sine_mode_vcycle_energy_ratio: invalid level or mode");
        const std::size_t n = levels_[level].A.n_rows();
        Vector exact(n, 0.0);
        constexpr double pi = 3.14159265358979323846;
        for (std::size_t i = 0; i < n; ++i)
            exact(i) = std::sin(pi * static_cast<double>(mode * (i + 1)) /
                                 static_cast<double>(n + 1));
        Vector rhs(n, 0.0);
        if (!apply_operator(level, exact, rhs))
            return std::numeric_limits<double>::infinity();
        Vector x(n, 0.0);
        if (!vcycle(level, rhs, x))
            return std::numeric_limits<double>::infinity();

        Vector error(n, 0.0), Aerror(n, 0.0), Aexact(n, 0.0);
        for (std::size_t i = 0; i < n; ++i) error(i) = exact(i) - x(i);
        if (!apply_operator(level, error, Aerror) ||
            !apply_operator(level, exact, Aexact))
            return std::numeric_limits<double>::infinity();

        double eAe = 0.0;
        double exactAe = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            eAe += error(i) * Aerror(i);
            exactAe += exact(i) * Aexact(i);
        }
        if (!std::isfinite(eAe) || !std::isfinite(exactAe) || exactAe <= 0.0)
            return std::numeric_limits<double>::infinity();
        return std::sqrt(std::max(0.0, eAe) / exactAe);
    }

    double two_grid_sine_mode_energy_ratio(std::size_t level, std::size_t mode) const
    {
        if (level + 1 >= levels_.size() || mode == 0)
            throw std::out_of_range("two_grid_sine_mode_energy_ratio: invalid level or mode");
        const std::size_t n = levels_[level].A.n_rows();
        Vector exact(n, 0.0);
        constexpr double pi = 3.14159265358979323846;
        for (std::size_t i = 0; i < n; ++i)
            exact(i) = std::sin(pi * static_cast<double>(mode * (i + 1)) /
                                 static_cast<double>(n + 1));
        Vector rhs(n, 0.0);
        if (!apply_operator(level, exact, rhs))
            return std::numeric_limits<double>::infinity();

        Vector x(n, 0.0), Ax(n), res(n);
        if (!smooth(level, rhs, x, pre_) || !apply_operator(level, x, Ax))
            return std::numeric_limits<double>::infinity();
        for (std::size_t i = 0; i < n; ++i) res(i) = rhs(i) - Ax(i);

        const std::size_t nc = levels_[level + 1].A.n_rows();
        Vector rc(nc, 0.0);
        for (std::size_t i = 0; i < n; ++i)
            for (const auto& [col, weight] : levels_[level].prolongation[i])
                rc(col) += weight * res(i);

        Vector ec(nc, 0.0), r = rc, z(nc, 0.0), p(nc, 0.0), Ap(nc, 0.0);
        const auto& Ac = levels_[level + 1].A;
        const auto* row = Ac.row_offsets_data();
        const auto* col = Ac.columns_data();
        const auto* val = Ac.values_data();
        double rz = 0.0, rhs_norm2 = 0.0;
        for (std::size_t i = 0; i < nc; ++i) {
            rhs_norm2 += rc(i) * rc(i);
            double diag = 0.0;
            for (std::size_t k = row[i]; k < row[i + 1]; ++k)
                if (col[k] == i) diag += val[k];
            if (!std::isfinite(diag) || diag <= 0.0)
                return std::numeric_limits<double>::infinity();
            z(i) = r(i) / diag;
            p(i) = z(i);
            rz += r(i) * z(i);
        }
        const double rhs_norm = std::sqrt(rhs_norm2);
        if (rhs_norm > 0.0) {
            const std::size_t max_iter = std::max<std::size_t>(100, 4 * nc);
            const double target = 1e-12 * rhs_norm;
            bool converged = false;
            for (std::size_t iter = 0; iter < max_iter; ++iter) {
                const auto values = Ac.matvec(p);
                for (std::size_t i = 0; i < nc; ++i) Ap(i) = values[i];
                double pAp = 0.0;
                for (std::size_t i = 0; i < nc; ++i) pAp += p(i) * Ap(i);
                if (!std::isfinite(pAp) || pAp <= 0.0)
                    return std::numeric_limits<double>::infinity();
                const double alpha = rz / pAp;
                for (std::size_t i = 0; i < nc; ++i) {
                    ec(i) += alpha * p(i);
                    r(i) -= alpha * Ap(i);
                }
                double rr = 0.0;
                for (std::size_t i = 0; i < nc; ++i) rr += r(i) * r(i);
                if (std::sqrt(rr) <= target) { converged = true; break; }
                double rz_new = 0.0;
                for (std::size_t i = 0; i < nc; ++i) {
                    double diag = 0.0;
                    for (std::size_t k = row[i]; k < row[i + 1]; ++k)
                        if (col[k] == i) diag += val[k];
                    z(i) = r(i) / diag;
                    rz_new += r(i) * z(i);
                }
                const double beta = rz_new / rz;
                for (std::size_t i = 0; i < nc; ++i) p(i) = z(i) + beta * p(i);
                rz = rz_new;
            }
            if (!converged) return std::numeric_limits<double>::infinity();
        }
        for (std::size_t i = 0; i < n; ++i) {
            double correction = 0.0;
            for (const auto& [coarse, weight] : levels_[level].prolongation[i])
                correction += weight * ec(coarse);
            x(i) += correction;
        }
        if (!smooth(level, rhs, x, post_, true))
            return std::numeric_limits<double>::infinity();

        Vector error(n, 0.0), Aerror(n), Aexact(n);
        for (std::size_t i = 0; i < n; ++i) error(i) = exact(i) - x(i);
        if (!apply_operator(level, error, Aerror) ||
            !apply_operator(level, exact, Aexact))
            return std::numeric_limits<double>::infinity();
        double eAe = 0.0, exactAe = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            eAe += error(i) * Aerror(i);
            exactAe += exact(i) * Aexact(i);
        }
        if (!std::isfinite(eAe) || !std::isfinite(exactAe) || exactAe <= 0.0)
            return std::numeric_limits<double>::infinity();
        return std::sqrt(std::max(0.0, eAe) / exactAe);
    }

    double sine_mode_smoother_residual_ratio(std::size_t level,
                                             std::size_t mode,
                                             std::size_t sweeps) const
    {
        if (level >= levels_.size() || mode == 0) {
            throw std::out_of_range("sine_mode_smoother_residual_ratio: invalid level or mode");
        }
        const std::size_t n = levels_[level].A.n_rows();
        Vector exact(n, 0.0);
        constexpr double pi = 3.14159265358979323846;
        for (std::size_t i = 0; i < n; ++i) {
            exact(i) = std::sin(pi * static_cast<double>(mode * (i + 1)) /
                                 static_cast<double>(n + 1));
        }
        Vector rhs(n, 0.0);
        if (!apply_operator(level, exact, rhs)) {
            return std::numeric_limits<double>::infinity();
        }
        const double before = rhs.norm2();
        if (!(before > 0.0) || !std::isfinite(before)) return 0.0;
        Vector x(n, 0.0);
        if (!smooth(level, rhs, x, sweeps)) {
            return std::numeric_limits<double>::infinity();
        }
        Vector Ax(n, 0.0);
        if (!apply_operator(level, x, Ax)) {
            return std::numeric_limits<double>::infinity();
        }
        Vector residual(n, 0.0);
        for (std::size_t i = 0; i < n; ++i) residual(i) = rhs(i) - Ax(i);
        return residual.norm2() / std::max(before, 1e-300);
    }


    std::size_t first_prolongation_nnz() const
    {
        if (levels_.size() < 2)
            throw std::out_of_range("first_prolongation_nnz: hierarchy unavailable");
        std::size_t nnz = 0;
        for (const auto& row : levels_.front().prolongation) nnz += row.size();
        return nnz;
    }

    double prolongation_row_sum(std::size_t fine_cell) const
    {
        if (levels_.size() < 2 ||
            fine_cell >= levels_.front().prolongation.size()) {
            throw std::out_of_range(
                "prolongation_row_sum: fine-cell index out of range");
        }
        double sum = 0.0;
        for (const auto& [coarse, weight] :
             levels_.front().prolongation[fine_cell]) {
            (void)coarse;
            sum += weight;
        }
        return sum;
    }

    bool apply(const Vector& r, Vector& z) const override
    {
        if (levels_.empty() || r.size() != op_.rows() || !r.is_valid()) {
            return false;
        }
        Vector compatible_r = r;
        if (constant_null_space_) remove_constant(compatible_r);
        if (z.size() != r.size()) z.resize(r.size());
        z.fill(0.0);
        if (!vcycle(0, compatible_r, z)) return false;
        if (constant_null_space_) remove_constant(z);
        return z.is_valid();
    }

    struct VcycleDiagnostic {
        std::size_t level = 0;
        std::size_t size = 0;
        double rhs_norm = 0.0;
        double x_initial_norm = 0.0;
        double residual_before = 0.0;
        double residual_after_pre = 0.0;
        double coarse_rhs_norm = 0.0;
        double coarse_solution_norm = 0.0;
        double correction_norm = 0.0;
        double correction_operator_norm = 0.0;
        double coarse_equation_relative_residual = 0.0;
        double residual_after_correction = 0.0;
        double residual_after_post = 0.0;
        double coarse_residual_before = 0.0;
        double coarse_residual_after = 0.0;
    };

    bool apply_with_diagnostics(const Vector& r, Vector& z,
                                std::vector<VcycleDiagnostic>& diagnostics) const
    {
        diagnostics.clear();
        if (levels_.empty() || r.size() != op_.rows() || !r.is_valid()) return false;
        Vector compatible_r = r;
        if (constant_null_space_) remove_constant(compatible_r);
        if (z.size() != r.size()) z.resize(r.size());
        z.fill(0.0);
        if (!vcycle_diagnostic(0, compatible_r, z, diagnostics)) return false;
        if (constant_null_space_) remove_constant(z);
        return z.is_valid();
    }

    const char* name() const override
    {
        return interpolation_ == AMGInterpolationPolicy::SmoothedAggregation
            ? "smoothed-aggregation-amg"
            : "galerkin-agglomerated-amg";
    }

private:
    using TransferRow = std::vector<std::pair<std::size_t, double>>;

    struct Level {
        SparseMatrix A;
        std::vector<double> inv_diag;
        AlgebraicLinePreconditioner line_pc;
        bool use_lines = false;
        std::size_t directional_pairs = 0;
        std::vector<std::size_t> aggregate;
        std::vector<TransferRow> prolongation;
        GalerkinCSRProduct coarse_product;
    };

    static bool matrix_is_valid(const SparseMatrix& A)
    {
        if (A.n_rows() != A.n_cols() || A.n_rows() == 0 || !A.is_consistent()) {
            return false;
        }
        const auto* row = A.row_offsets_data();
        const auto* col = A.columns_data();
        const auto* val = A.values_data();
        for (std::size_t i = 0; i < A.n_rows(); ++i) {
            if (row[i] > row[i + 1]) return false;
            for (std::size_t k = row[i]; k < row[i + 1]; ++k) {
                if (col[k] >= A.n_cols() || !std::isfinite(val[k])) return false;
                if (k > row[i] && col[k] < col[k - 1]) return false;
            }
        }
        return true;
    }

    static bool same_pattern(const SparseMatrix& a, const SparseMatrix& b)
    {
        if (a.n_rows() != b.n_rows() || a.n_cols() != b.n_cols() ||
            a.nnz() != b.nnz() || !a.is_consistent() || !b.is_consistent()) {
            return false;
        }
        return std::equal(a.row_offsets_data(),
                          a.row_offsets_data() + a.n_rows() + 1,
                          b.row_offsets_data()) &&
               std::equal(a.columns_data(), a.columns_data() + a.nnz(),
                          b.columns_data());
    }

    static bool has_constant_null_space(const SparseMatrix& A)
    {
        const auto* row = A.row_offsets_data();
        const auto* val = A.values_data();
        double matrix_scale = 0.0;
        double residual_scale = 0.0;
        for (std::size_t i = 0; i < A.n_rows(); ++i) {
            double row_sum = 0.0;
            double row_norm = 0.0;
            for (std::size_t k = row[i]; k < row[i + 1]; ++k) {
                row_sum += val[k];
                row_norm += std::abs(val[k]);
            }
            matrix_scale = std::max(matrix_scale, row_norm);
            residual_scale = std::max(residual_scale, std::abs(row_sum));
        }
        const double tolerance = 256.0 * std::numeric_limits<double>::epsilon() *
                                 std::max(1.0, matrix_scale);
        return std::isfinite(residual_scale) && residual_scale <= tolerance;
    }

    static void remove_constant(Vector& values)
    {
        if (values.size() == 0) return;
        double mean = 0.0;
        for (std::size_t i = 0; i < values.size(); ++i)
            mean += values(i);
        mean /= static_cast<double>(values.size());
        for (std::size_t i = 0; i < values.size(); ++i)
            values(i) -= mean;
    }

    // A symmetric Jacobi smoother is stable when omega * lambda_max(D^-1/2 A D^-1/2) < 2.
    // The maximum absolute normalized row sum is a conservative Gershgorin upper bound,
    // evaluated on the refreshed Galerkin levels (not the stale pre-update operators).
    static double normalized_gershgorin_upper_bound(const Level& level)
    {
        const SparseMatrix& A = level.A;
        const std::size_t n = A.n_rows();
        if (level.inv_diag.size() != n || n == 0)
            return std::numeric_limits<double>::infinity();
        std::vector<double> diagonal(n, 0.0);
        for (std::size_t i = 0; i < n; ++i) {
            if (!(level.inv_diag[i] > 0.0) || !std::isfinite(level.inv_diag[i]))
                return std::numeric_limits<double>::infinity();
            diagonal[i] = 1.0 / level.inv_diag[i];
            if (!(diagonal[i] > 0.0) || !std::isfinite(diagonal[i]))
                return std::numeric_limits<double>::infinity();
        }
        const auto* row = A.row_offsets_data();
        const auto* col = A.columns_data();
        const auto* val = A.values_data();
        double upper_bound = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            double row_sum = 0.0;
            for (std::size_t k = row[i]; k < row[i + 1]; ++k) {
                const std::size_t j = col[k];
                // Separate square roots avoid overflow/underflow in
                // diagonal[i] * diagonal[j] when the normalized scale itself
                // is representable.
                const double scale =
                    std::sqrt(diagonal[i]) * std::sqrt(diagonal[j]);
                if (!(scale > 0.0) || !std::isfinite(scale))
                    return std::numeric_limits<double>::infinity();
                row_sum += std::abs(val[k]) / scale;
            }
            if (!std::isfinite(row_sum))
                return std::numeric_limits<double>::infinity();
            upper_bound = std::max(upper_bound, row_sum);
        }
        return upper_bound;
    }

    bool compute_stable_smoother_omega(
        const std::vector<Level>& hierarchy, double& safe_omega,
        std::string* failure_reason = nullptr) const
    {
        const auto fail = [failure_reason](const std::string& reason) {
            if (failure_reason) *failure_reason = reason;
            return false;
        };
        if (hierarchy.empty()) return fail("empty AMG hierarchy");
        double maximum_bound = 0.0;
        for (std::size_t level_index = 0; level_index < hierarchy.size(); ++level_index) {
            const auto& level = hierarchy[level_index];
            if (level.inv_diag.size() != level.A.n_rows())
                return fail("diagonal size mismatch at level " + std::to_string(level_index));
            for (std::size_t row = 0; row < level.inv_diag.size(); ++row) {
                if (!(level.inv_diag[row] > 0.0) || !std::isfinite(level.inv_diag[row]))
                    return fail("Jacobi stability certificate requires positive finite diagonal; level=" +
                                std::to_string(level_index) + " row=" + std::to_string(row) +
                                " inverse_diagonal=" + std::to_string(level.inv_diag[row]));
            }
            const double bound = normalized_gershgorin_upper_bound(level);
            if (!std::isfinite(bound) || !(bound > 0.0))
                return fail("normalized Gershgorin bound is invalid at level " +
                            std::to_string(level_index) + " bound=" + std::to_string(bound));
            maximum_bound = std::max(maximum_bound, bound);
        }
        if (!(maximum_bound > 0.0) || !std::isfinite(maximum_bound))
            return fail("maximum normalized Gershgorin bound is invalid");

        // Re-evaluate against the configured damping on every setup/refresh.
        // This permits recovery when a later matrix is less restrictive,
        // while retaining the conservative 10% margin below the Jacobi
        // stability limit for the current hierarchy.
        safe_omega = std::min(configured_omega_, 1.8 / maximum_bound);
        if (!std::isfinite(safe_omega) || !(safe_omega > 0.0 && safe_omega < 2.0))
            return fail("computed Jacobi damping is outside (0,2): " + std::to_string(safe_omega));
        return true;
    }

    static bool build_diagonal(Level& level)
    {
        const std::size_t n = level.A.n_rows();
        const auto* row = level.A.row_offsets_data();
        const auto* col = level.A.columns_data();
        const auto* val = level.A.values_data();
        level.inv_diag.assign(n, 0.0);

        for (std::size_t i = 0; i < n; ++i) {
            double diagonal = 0.0;
            for (std::size_t k = row[i]; k < row[i + 1]; ++k) {
                if (col[k] == i) diagonal += val[k];
            }
            if (!std::isfinite(diagonal) || std::abs(diagonal) <= 1e-30) {
                return false;
            }
            level.inv_diag[i] = 1.0 / diagonal;
            if (!std::isfinite(level.inv_diag[i])) return false;
        }
        return true;
    }

    bool build_level_lines(Level& level) {
        if (smoother_policy_ != AMGSmootherPolicy::AlgebraicLines &&
            smoother_policy_ != AMGSmootherPolicy::AlgebraicLineGaussSeidel) return true;
        // A Galerkin coarse operator can be SPD yet exhibit locally
        // ill-conditioned or non-M-matrix blocks. In that case the optional
        // line smoother MUST NOT be applied: fall back to certified Jacobi
        // while retaining the full hierarchy and physical-residual gate.
        level.line_pc = AlgebraicLinePreconditioner(
            32.0, 0.1,
            smoother_policy_ == AMGSmootherPolicy::AlgebraicLineGaussSeidel);
        if (!level.line_pc.setup(level.A)) {
            level.use_lines = false;
            ++line_factor_fallback_levels_;
            return true;
        }
        // On a well-conditioned/isotropic grid retain the original Jacobi
        // smoother: only activate the block solver for coherent long paths.
        level.use_lines = level.line_pc.longest_line() >= 4 &&
                          level.line_pc.covered_rows() * 4 >= level.A.n_rows();
        if (smoother_policy_ == AMGSmootherPolicy::AlgebraicLineGaussSeidel)
            level.use_lines = level.use_lines &&
                              level.line_pc.coupling_share() >= 0.85;
        return true;
    }

    bool refresh_level_lines(Level& level, bool finest,
                             std::size_t& fallback_count) const {
        if ((smoother_policy_ != AMGSmootherPolicy::AlgebraicLines &&
             smoother_policy_ != AMGSmootherPolicy::AlgebraicLineGaussSeidel) ||
            !level.use_lines) return true;
        // On the physical (finest) matrix, a changed directional strength
        // graph invalidates numeric-only reuse: require full setup(). On a
        // Galerkin level, whose graph is itself only an approximation, a
        // rejected line factor can safely fall back to Jacobi. This avoids
        // poisoning the active hierarchy while retaining the outer true-
        // residual contract. Record the reversion for diagnostics.
        if (level.line_pc.update_values(level.A)) return true;
        if (finest) return false;
        level.use_lines = false;
        ++fallback_count;
        return true;
    }

    static double strong_edge_margin(double coefficient, double scale, double threshold)
    {
        // Strength is a ratio to the row scale. An absolute epsilon in
        // coefficient units can change the graph when the whole matrix is
        // multiplied by a positive constant, even for an exact binary scale.
        return (std::abs(coefficient) - threshold * scale) +
               std::numeric_limits<double>::epsilon() * scale;
    }

    template<class Visitor>
    static void visit_strong_edges(const Level& level, double strength_threshold,
                                   Visitor&& visit)
    {
        const std::size_t n = level.A.n_rows();
        const auto* row = level.A.row_offsets_data();
        const auto* col = level.A.columns_data();
        const auto* val = level.A.values_data();
        // HYPRE's standard strength graph compares entries having the sign
        // opposite to the diagonal against the largest such entry in the row.
        // Its default max-row-sum guard (0.9) suppresses coarsening for rows
        // that are already strongly diagonally dominant.
        constexpr double max_row_sum = 0.9;
        for (std::size_t i = 0; i < n; ++i) {
            const double di = 1.0 / level.inv_diag[i];
            double row_sum = di;
            double opposite_max = 0.0;
            double absolute_max = 0.0;
            for (std::size_t k = row[i]; k < row[i + 1]; ++k) {
                if (col[k] == i) continue;
                row_sum += val[k];
                absolute_max = std::max(absolute_max, std::abs(val[k]));
                if (di * val[k] < 0.0)
                    opposite_max = std::max(opposite_max, std::abs(val[k]));
            }
            if (std::abs(row_sum) > std::abs(di) * max_row_sum) continue;

            const bool use_opposite_sign = opposite_max > 0.0;
            const double scale = use_opposite_sign ? opposite_max : absolute_max;
            if (!(scale > 0.0) || !std::isfinite(scale)) continue;
            for (std::size_t k = row[i]; k < row[i + 1]; ++k) {
                const std::size_t j = col[k];
                if (j == i || j >= n) continue;
                if (use_opposite_sign && di * val[k] >= 0.0) continue;
                if (strong_edge_margin(val[k], scale, strength_threshold) < 0.0)
                    continue;
                visit(i,k,j);
            }
        }
    }

    static std::vector<std::vector<std::size_t>> build_strength_graph(
        const Level& level, double strength_threshold)
    {
        std::vector<std::vector<std::size_t>> strong(level.A.n_rows());
        visit_strong_edges(level,strength_threshold,
            [&](std::size_t i,std::size_t,std::size_t j) {
                strong[i].push_back(j);
            });
        for (auto& row : strong) {
            std::sort(row.begin(),row.end());
            row.erase(std::unique(row.begin(),row.end()),row.end());
        }
        return strong;
    }

    static bool build_cf_interpolation(const Level& level,
                                       double strength_threshold,
                                       std::vector<TransferRow>& prolongation,
                                       std::vector<std::size_t>& aggregate,
                                       std::size_t& coarse_n,
                                       std::size_t max_interpolation_entries = 0)
    {
        const std::size_t n = level.A.n_rows();
        const auto strong = build_strength_graph(level, strength_threshold);

        // Ruge--Stüben uses both the strong-dependence graph S and its
        // transpose S^T.  The first pass selects high-influence points as C
        // points and marks their strongly connected neighbours F.  Measures
        // are recomputed after every selection rather than using a stale
        // degree: this keeps the implementation deterministic and makes the
        // influence update explicit.
        std::vector<std::vector<std::size_t>> transpose(n);
        for (std::size_t i = 0; i < n; ++i) {
            for (const std::size_t j : strong[i]) {
                if (j < n) transpose[j].push_back(i);
            }
        }

        std::vector<std::vector<std::size_t>> neighborhood(n);
        for (std::size_t i = 0; i < n; ++i) {
            neighborhood[i] = strong[i];
            neighborhood[i].insert(neighborhood[i].end(),
                                    transpose[i].begin(), transpose[i].end());
            std::sort(neighborhood[i].begin(), neighborhood[i].end());
            neighborhood[i].erase(
                std::unique(neighborhood[i].begin(), neighborhood[i].end()),
                neighborhood[i].end());
        }

        enum class Point : unsigned char { Undecided, Fine, Coarse };
        std::vector<Point> point(n, Point::Undecided);
        // Preserve the original dynamic influence rule and lowest-index tie
        // break without rescanning all remaining vertices after each seed.
        // Stale heap entries are ignored when popped. Each update pushes one
        // candidate, bounding the selection cost by O((n+nnz) log(n+nnz)).
        std::vector<std::size_t> influence(n, 0);
        using Candidate = std::pair<std::size_t, std::size_t>;
        std::priority_queue<Candidate> candidates;
        for (std::size_t i = 0; i < n; ++i) {
            influence[i] = transpose[i].size();
            candidates.emplace(influence[i], n - i);
        }

        std::size_t undecided = n;

        while (undecided > 0) {
            std::size_t best = n;
            while (!candidates.empty()) {
                const auto [measure, reverse_index] = candidates.top();
                candidates.pop();
                const std::size_t i = n - reverse_index;
                if (point[i] == Point::Undecided && measure == influence[i]) {
                    best = i;
                    break;
                }
            }
            if (best == n) return false;

            point[best] = Point::Coarse;
            --undecided;

            // Points that strongly depend on the new C point become F.
            // Every newly-created F point then increases the influence
            // measure of its strong influencers. This is the dynamic
            // Ruge--Stuben first-pass update; recomputing only the number of
            // undecided neighbours is not equivalent and over-coarsens paths
            // into a ~1/3 C-set.
            for (const std::size_t j : transpose[best]) {
                if (point[j] == Point::Undecided) {
                    point[j] = Point::Fine;
                    --undecided;
                    for (const std::size_t k : strong[j]) {
                        if (point[k] == Point::Undecided) {
                            ++influence[k];
                            candidates.emplace(influence[k], n - k);
                        }
                    }
                }
            }
        }

        auto has_common_coarse = [&](std::size_t i, std::size_t j) {
            for (const std::size_t ci : strong[i]) {
                if (point[ci] != Point::Coarse) continue;
                for (const std::size_t cj : strong[j]) {
                    if (ci == cj && point[cj] == Point::Coarse) return true;
                }
            }
            return false;
        };

        // RS second pass: every strong F-F connection must be representable
        // through a common C neighbour.  If the first pass leaves a violation,
        // augment the C set only with a point that is not strongly adjacent to
        // an existing C point.  On the 1-D Poisson model this pass is inactive
        // for the normal alternating C/F splitting; it is nevertheless needed
        // for general strength graphs.
        bool changed = true;
        std::size_t guard = 0;
        while (changed && guard++ <= 2 * n + 1) {
            changed = false;
            for (std::size_t i = 0; i < n && !changed; ++i) {
                if (point[i] != Point::Fine) continue;
                for (const std::size_t j : strong[i]) {
                    if (point[j] != Point::Fine) continue;
                    if (has_common_coarse(i, j)) continue;

                    // Second-pass augmentation is allowed to add a C point
                    // adjacent to an existing C point.  The first pass enforces
                    // maximal C/F independence; the second pass exists precisely
                    // to repair F-F connections that have no common C neighbour.
                    // Rejecting both endpoints here can leave an F-F edge with no
                    // admissible classical interpolation stencil.
                    const std::size_t candidate = i;

                    point[candidate] = Point::Coarse;
                    changed = true;
                    for (const std::size_t q : neighborhood[candidate]) {
                        if (point[q] == Point::Undecided) point[q] = Point::Fine;
                    }
                    break;
                }
            }
        }

        // A valid classical interpolation requires every F point to have at
        // least one strong C neighbour in its own dependence set.  If a
        // directed strength graph leaves such a point without one, promote the
        // point itself when that does not violate C independence.
        for (std::size_t i = 0; i < n; ++i) {
            if (point[i] != Point::Fine) continue;
            bool has_strong_C = false;
            for (const std::size_t j : strong[i]) {
                if (point[j] == Point::Coarse) {
                    has_strong_C = true;
                    break;
                }
            }
            if (!has_strong_C) {
                // At this stage there is no valid interpolation stencil for
                // this F point. Promote it rather than manufacturing a
                // singleton/fallback interpolation row.
                point[i] = Point::Coarse;
            }
        }

        std::vector<std::size_t> coarse_index(n, n);
        coarse_n = 0;
        for (std::size_t i = 0; i < n; ++i) {
            if (point[i] == Point::Coarse) coarse_index[i] = coarse_n++;
        }

        const auto* row = level.A.row_offsets_data();
        const auto* col = level.A.columns_data();
        const auto* val = level.A.values_data();

        auto matrix_value = [&](std::size_t i, std::size_t j) {
            double value = 0.0;
            for (std::size_t k = row[i]; k < row[i + 1]; ++k) {
                if (col[k] == j) value += val[k];
            }
            return value;
        };

        prolongation.assign(n, {});
        aggregate.assign(n, 0);

        // Sparse row markers provide the same deterministic, sorted weight
        // accumulation as std::map, without one tree-node allocation per
        // interpolation coefficient on every AMG setup. Stamps avoid a
        // coarse_n-sized clear for every fine row.
        std::vector<std::size_t> weight_stamps(coarse_n, n);
        std::vector<std::size_t> weight_positions(coarse_n, 0);
        std::vector<std::pair<std::size_t, double>> weights;
        auto accumulate_weight = [&](std::size_t row_id, std::size_t coarse,
                                     double contribution) {
            if (weight_stamps[coarse] != row_id) {
                weight_stamps[coarse] = row_id;
                weight_positions[coarse] = weights.size();
                weights.emplace_back(coarse, 0.0);
            }
            weights[weight_positions[coarse]].second += contribution;
        };

        for (std::size_t i = 0; i < n; ++i) {
            if (point[i] == Point::Coarse) {
                prolongation[i].push_back({coarse_index[i], 1.0});
                aggregate[i] = coarse_index[i];
                continue;
            }

            const double diagonal = 1.0 / level.inv_diag[i];
            std::vector<std::size_t> c_neighbors;
            c_neighbors.reserve(strong[i].size());
            for (const std::size_t j : strong[i]) {
                if (point[j] == Point::Coarse)
                    c_neighbors.push_back(j);
            }

            // The second-pass criterion above should make this non-empty.
            // If it is not, the splitting is not valid for classical
            // interpolation; reject the hierarchy rather than inventing a
            // non-Galerkin fallback.
            if (c_neighbors.empty()) {
                prolongation.clear();
                aggregate.clear();
                coarse_n = 0;
                return false;
            }

            // Classical Ruge--Stüben interpolation:
            //
            // w_ij = -(a_ij + sum_{k in F_i^s}
            //                  a_ik a_kj / sum_{m in C_k^s} a_km)
            //             / (a_ii + sum_{k in N_i^w} a_ik).
            //
            // This is the standard signed formula. There is deliberately no
            // arbitrary post-normalization: constant preservation follows from
            // the algebraic formula for Laplacian/M-matrix rows, and a failure
            // to obtain finite weights is a setup failure rather than a hidden
            // fallback.
            double weak_sum = 0.0;
            for (std::size_t k = row[i]; k < row[i + 1]; ++k) {
                const std::size_t j = col[k];
                if (j == i) continue;
                if (!std::binary_search(strong[i].begin(), strong[i].end(), j))
                    weak_sum += val[k];
            }

            const double denominator = diagonal + weak_sum;
            if (!std::isfinite(denominator) || std::abs(denominator) <= 1e-30) {
                prolongation.clear();
                aggregate.clear();
                coarse_n = 0;
                return false;
            }

            weights.clear();
            for (const std::size_t j : c_neighbors)
                accumulate_weight(i, coarse_index[j], matrix_value(i, j));

            for (const std::size_t k : strong[i]) {
                if (point[k] != Point::Fine) continue;

                // Classical RS interpolation uses the complete strong
                // C-neighbour set of the intermediate F-point k. Restricting
                // this contribution to C_i^s ∩ C_k^s is not the RS formula
                // and can destroy the interpolation space on recursively
                // generated Galerkin operators.
                double c_sum = 0.0;
                std::vector<std::size_t> k_c_neighbors;
                for (const std::size_t m : strong[k]) {
                    if (point[m] == Point::Coarse) {
                        c_sum += matrix_value(k, m);
                        k_c_neighbors.push_back(m);
                    }
                }
                if (!std::isfinite(c_sum) || std::abs(c_sum) <= 1e-30) {
                    prolongation.clear();
                    aggregate.clear();
                    coarse_n = 0;
                    return false;
                }

                const double aik = matrix_value(i, k);
                for (const std::size_t j : k_c_neighbors) {
                    const double akj = matrix_value(k, j);
                    accumulate_weight(i, coarse_index[j], aik * akj / c_sum);
                }
            }

            std::sort(weights.begin(), weights.end(),
                      [](const auto& lhs, const auto& rhs) {
                          return lhs.first < rhs.first;
                      });
            double largest = -1.0;
            for (const auto& [coarse, numerator] : weights) {
                const double weight = -numerator / denominator;
                if (!std::isfinite(weight)) {
                    prolongation.clear();
                    aggregate.clear();
                    coarse_n = 0;
                    return false;
                }
                prolongation[i].push_back({coarse, weight});
                if (std::abs(weight) > largest) {
                    largest = std::abs(weight);
                    aggregate[i] = coarse;
                }
            }

            if (prolongation[i].empty()) {
                prolongation.clear();
                aggregate.clear();
                coarse_n = 0;
                return false;
            }

            // The constant vector is the near-nullspace mode for the elliptic
            // operators targeted by classical AMG. Enforce P*1 = 1 explicitly
            // after the signed RS construction. This is a mathematical
            // near-nullspace constraint, not a convergence/tolerance fallback.
            double row_sum = 0.0;
            for (const auto& [coarse, weight] : prolongation[i]) {
                (void)coarse;
                row_sum += weight;
            }
            if (!std::isfinite(row_sum) || std::abs(row_sum) <= 1e-30) {
                prolongation.clear();
                aggregate.clear();
                coarse_n = 0;
                return false;
            }
            for (auto& [coarse, weight] : prolongation[i]) {
                (void)coarse;
                weight /= row_sum;
                if (!std::isfinite(weight)) {
                    prolongation.clear();
                    aggregate.clear();
                    coarse_n = 0;
                    return false;
                }
            }

            // HYPRE-inspired optional interpolation-row cap. Never drop the
            // near-null-space mode: retain the largest absolute weights,
            // then renormalize to keep P*1 = 1 exactly. The cutoff is
            // deterministic (coarse-index tie break); a vanishing retained
            // sum is a setup FAILURE, not permission for unstable weights.
            if (max_interpolation_entries > 0 &&
                prolongation[i].size() > max_interpolation_entries) {
                auto& entries = prolongation[i];
                const auto priority = [](const auto& lhs, const auto& rhs) {
                    if (std::abs(lhs.second) != std::abs(rhs.second))
                        return std::abs(lhs.second) > std::abs(rhs.second);
                    return lhs.first < rhs.first;
                };
                std::partial_sort(entries.begin(),
                                  entries.begin() + static_cast<std::ptrdiff_t>(max_interpolation_entries),
                                  entries.end(), priority);
                entries.resize(max_interpolation_entries);
                double kept_sum = 0.0;
                double kept_norm = 0.0;
                for (const auto& entry : entries) {
                    kept_sum += entry.second;
                    kept_norm += std::abs(entry.second);
                }
                if (!std::isfinite(kept_sum) ||
                    std::abs(kept_sum) <= 1e-12 * kept_norm) {
                    prolongation.clear();
                    aggregate.clear();
                    coarse_n = 0;
                    return false;
                }
                for (auto& entry : entries) entry.second /= kept_sum;
                std::sort(entries.begin(), entries.end(),
                          [](const auto& lhs, const auto& rhs) {
                              return lhs.first < rhs.first;
                          });
                // Diagnostic aggregate must still refer to a retained C
                // neighbour after pruning, not to a removed interpolation.
                auto strongest = std::max_element(entries.begin(), entries.end(),
                    [](const auto& lhs, const auto& rhs) {
                        return std::abs(lhs.second) < std::abs(rhs.second);
                    });
                aggregate[i] = strongest->first;
            }
        }
        return true;
    }

    static void build_smoothed_aggregation_interpolation(
        const Level& level,
        double strength_threshold,
        std::vector<TransferRow>& prolongation,
        std::vector<std::size_t>& aggregate,
        std::size_t& coarse_n,
        std::size_t* fallback_rows = nullptr,
        double filter = 0.0)
    {
        const std::size_t n = level.A.n_rows();
        const auto strong = build_strength_graph(level, strength_threshold);
        std::vector<std::vector<std::size_t>> neighborhood = strong;
        for (std::size_t i = 0; i < n; ++i) {
            for (const std::size_t j : strong[i]) neighborhood[j].push_back(i);
        }
        for (auto& neighbors : neighborhood) {
            std::sort(neighbors.begin(), neighbors.end());
            neighbors.erase(std::unique(neighbors.begin(), neighbors.end()),
                            neighbors.end());
        }

        // Deterministic uncoupled aggregation. The most connected unassigned
        // point seeds an aggregate and absorbs its unassigned strong
        // neighbours. Isolated points become singleton aggregates.
        //
        // Keep the residual unassigned degree in a lazy max-heap. The former
        // implementation scanned every vertex to recompute every degree for
        // every new aggregate (quadratic work on sparse diffusion graphs).
        // This is the SAME seed/tie policy, but each edge is updated only
        // when an endpoint becomes assigned, giving O((n+nnz) log n) setup.
        aggregate.assign(n, n);
        coarse_n = 0;
        std::size_t remaining = n;
        std::vector<std::size_t> unassigned_degree(n, 0);
        // For equal degrees, the lowest vertex index must win.
        using Candidate = std::pair<std::size_t, std::size_t>;
        std::priority_queue<Candidate> candidates;
        for (std::size_t i = 0; i < n; ++i) {
            unassigned_degree[i] = neighborhood[i].size();
            candidates.emplace(unassigned_degree[i], n - i);
        }
        auto assign_to_aggregate = [&](std::size_t vertex, std::size_t id) {
            if (aggregate[vertex] != n) return;
            aggregate[vertex] = id;
            --remaining;
            for (const std::size_t neighbor : neighborhood[vertex]) {
                if (aggregate[neighbor] == n) {
                    // The strength neighbourhood is symmetrized above.
                    --unassigned_degree[neighbor];
                    candidates.emplace(unassigned_degree[neighbor], n - neighbor);
                }
            }
        };
        while (remaining > 0) {
            std::size_t seed = n;
            while (!candidates.empty()) {
                const auto [degree, reverse_index] = candidates.top();
                candidates.pop();
                const std::size_t index = n - reverse_index;
                if (aggregate[index] != n || unassigned_degree[index] != degree)
                    continue;
                seed = index;
                break;
            }
            if (seed == n) throw std::logic_error("AMG aggregation heap lost an unassigned vertex");

            const std::size_t id = coarse_n++;
            // Snapshot the neighbourhood: assigned neighbours must not be
            // included, but updating the heap does not mutate this graph.
            assign_to_aggregate(seed, id);
            for (const std::size_t j : neighborhood[seed]) {
                assign_to_aggregate(j, id);
            }
        }

        smooth_tentative_prolongator(level, aggregate, coarse_n,
                                    prolongation, fallback_rows, filter);
    }

    // A Jacobi-smoothed tentative prolongation preserves the constant mode
    // for both ordinary SA and direction-preserving weak-edge aggregation.
    static void smooth_tentative_prolongator(
        const Level& level, const std::vector<std::size_t>& aggregate,
        std::size_t coarse_n, std::vector<TransferRow>& prolongation,
        std::size_t* fallback_rows, double filter)
    {
        const std::size_t n = level.A.n_rows();
        // Smooth the piecewise-constant tentative prolongator with one damped
        // Jacobi step. Row normalization preserves the constant near-null-space
        // mode while retaining interpolation to neighbouring aggregates.
        constexpr double interpolation_omega = 2.0 / 3.0;
        const auto* row = level.A.row_offsets_data();
        const auto* col = level.A.columns_data();
        const auto* val = level.A.values_data();
        prolongation.assign(n, {});
        std::vector<std::size_t> weight_stamps(coarse_n, n);
        std::vector<std::size_t> weight_positions(coarse_n, 0);
        std::vector<std::pair<std::size_t, double>> weights;
        for (std::size_t i = 0; i < n; ++i) {
            weights.clear();
            const auto accumulate = [&](std::size_t coarse, double contribution) {
                if (weight_stamps[coarse] != i) {
                    weight_stamps[coarse] = i;
                    weight_positions[coarse] = weights.size();
                    weights.emplace_back(coarse, 0.0);
                }
                weights[weight_positions[coarse]].second += contribution;
            };
            accumulate(aggregate[i], 1.0);
            for (std::size_t k = row[i]; k < row[i + 1]; ++k)
                accumulate(aggregate[col[k]],
                           -interpolation_omega * level.inv_diag[i] * val[k]);
            // Match the old std::map iteration order to preserve floating-
            // point row sums and the deterministic prolongation layout.
            std::sort(weights.begin(), weights.end(),
                      [](const auto& lhs, const auto& rhs) {
                          return lhs.first < rhs.first;
                      });

            double sum = 0.0;
            for (const auto& [coarse, weight] : weights) {
                (void)coarse;
                if (std::isfinite(weight) && std::abs(weight) > 1e-14)
                    sum += weight;
            }
            if (!std::isfinite(sum) || std::abs(sum) <= 1e-14) {
                prolongation[i].push_back({aggregate[i], 1.0});
                if (fallback_rows) ++(*fallback_rows);
                continue;
            }
            // PETSc GAMG's prolongator filtering motivates a sparse,
            // near-nullspace-preserving option. Drop only entries small
            // relative to this row's largest normalized magnitude and
            // renormalize the survivors so P * 1 = 1 remains exact.
            double largest = 0.0;
            for (const auto& [coarse, weight] : weights) {
                (void)coarse;
                largest = std::max(largest, std::abs(weight / sum));
            }
            for (const auto& [coarse, weight] : weights) {
                const double normalized = weight / sum;
                if (std::isfinite(normalized) && std::abs(normalized) > 1e-14 &&
                    std::abs(normalized) >= filter * largest)
                    prolongation[i].push_back({coarse, normalized});
            }
            double kept_sum = 0.0;
            for (const auto& entry : prolongation[i]) kept_sum += entry.second;
            if (std::isfinite(kept_sum) && std::abs(kept_sum) > 1e-14) {
                for (auto& entry : prolongation[i]) entry.second /= kept_sum;
            } else {
                prolongation[i].clear();
            }
            if (prolongation[i].empty()) {
                prolongation[i].push_back({aggregate[i], 1.0});
                if (fallback_rows) ++(*fallback_rows);
            }
        }
    }

    // Trace(P^T A P), for an SPD elliptic operator and sorted sparse
    // prolongation rows. Keep the original high-precision accumulation:
    // cancellation can be important for near-null pressure modes.
    static double interpolation_energy(const SparseMatrix& A,
                                       const std::vector<TransferRow>& P)
    {
        long double energy = 0.0L;
        const auto* ro = A.row_offsets_data();
        const auto* ci = A.columns_data();
        const auto* av = A.values_data();
        for (std::size_t i = 0; i < P.size(); ++i)
            for (std::size_t k = ro[i]; k < ro[i+1]; ++k) {
                const auto& left = P[i];
                const auto& right = P[ci[k]];
                std::size_t ia = 0, ib = 0;
                while (ia < left.size() && ib < right.size()) {
                    if (left[ia].first == right[ib].first) {
                        energy += static_cast<long double>(av[k]) *
                            static_cast<long double>(left[ia].second) *
                            static_cast<long double>(right[ib].second);
                        ++ia;
                        ++ib;
                    } else if (left[ia].first < right[ib].first) ++ia;
                    else ++ib;
                }
            }
        return static_cast<double>(energy);
    }

    // Approximate constrained energy minimization (fixed sparse pattern):
    //   min_P tr(P^T A P), subject to P*1=1 and injection at each aggregate.
    // The support reaches graph distance two. A projected Jacobi gradient
    // step is accepted only when the *global* quadratic energy decreases.
    // Fixed injection rows prevent loss of rank of the Galerkin transfers.
    // This is an opt-in sparse approximation, not the Schroder algorithm.
    static bool minimize_interpolation_energy(
        const Level& level, const std::vector<std::size_t>& aggregate,
        std::size_t coarse_n, std::vector<TransferRow>& P)
    {
        const auto& A = level.A;
        const std::size_t n = A.n_rows();
        if (aggregate.size() != n || P.size() != n || coarse_n == 0)
            return false;
        const auto* ro = A.row_offsets_data();
        const auto* ci = A.columns_data();
        const auto* av = A.values_data();
        std::vector<double> diagonal(n, 0.0);
        std::vector<std::size_t> anchors(coarse_n, n);
        for (std::size_t i = 0; i < n; ++i) {
            if (aggregate[i] >= coarse_n) return false;
            anchors[aggregate[i]] = std::min(anchors[aggregate[i]], i);
            for (std::size_t k = ro[i]; k < ro[i+1]; ++k)
                if (ci[k] == i) diagonal[i] += av[k];
            if (!std::isfinite(diagonal[i]) || diagonal[i] <= 0.0)
                return false;
        }
        const auto baseline = P;
        const double baseline_energy = interpolation_energy(A, P);
        if (!std::isfinite(baseline_energy) || baseline_energy <= 0.0) return false;
        // Cap extended interpolation complexity to keep numeric Galerkin
        // preparation bounded. Qualification still certifies the true residual.
        constexpr std::size_t support_cap = 8;
        // Sparse accumulator with one allocation per LEVEL, instead of a
        // red-black tree and an allocation for every candidate aggregate in
        // every fine row. Stamps avoid clearing O(n_coarse) data per row.
        std::vector<double> candidate_scores(coarse_n, 0.0);
        std::vector<std::size_t> candidate_stamps(coarse_n, n);
        std::vector<std::pair<std::size_t, double>> sorted;
        sorted.reserve(64);
        for (std::size_t i = 0; i < n; ++i) {
            if (anchors[aggregate[i]] == i) continue;
            sorted.clear();
            const auto add_candidate = [&](std::size_t column, double score) {
                if (candidate_stamps[column] != i) {
                    candidate_stamps[column] = i;
                    candidate_scores[column] = score;
                    sorted.emplace_back(column, 0.0);
                } else if (column != aggregate[i]) {
                    candidate_scores[column] += score;
                }
            };
            // Keep the local injection aggregate regardless of a possible
            // long-range strength tie. It is mandatory for constant modes.
            add_candidate(aggregate[i], std::numeric_limits<double>::max());
            for (std::size_t k = ro[i]; k < ro[i+1]; ++k) {
                const std::size_t j = ci[k];
                if (j == i) continue;
                const double first = std::abs(av[k]) / diagonal[i];
                if (first < 1e-14) continue;
                add_candidate(aggregate[j], first);
                for (std::size_t q = ro[j]; q < ro[j+1]; ++q) {
                    const std::size_t h = ci[q];
                    if (h == j) continue;
                    const double second = std::abs(av[q]) / diagonal[j];
                    if (second < 1e-14) continue;
                    add_candidate(aggregate[h], first * second);
                }
            }
            for (auto& entry : sorted) {
                const double score = candidate_scores[entry.first];
                if (!std::isfinite(score)) return false;
                entry.second = score;
            }
            std::sort(sorted.begin(), sorted.end(),
                      [](const auto& a, const auto& b) {
                          return a.second != b.second ? a.second > b.second : a.first < b.first;
                      });
            if (sorted.size() > support_cap) sorted.resize(support_cap);
            std::vector<TransferRow::value_type> support;
            support.reserve(sorted.size());
            double row_sum = 0.0;
            for (const auto& [column, score] : sorted) {
                (void)score;
                const auto it = std::lower_bound(P[i].begin(), P[i].end(), column,
                    [](const auto& item, std::size_t c) { return item.first < c; });
                const double weight = it != P[i].end() && it->first == column
                    ? it->second : 0.0;
                support.emplace_back(column, weight);
                row_sum += weight;
            }
            if (!std::isfinite(row_sum) || std::abs(row_sum) <= 1e-12)
                support = {{aggregate[i], 1.0}};
            else for (auto& entry : support) entry.second /= row_sum;
            std::sort(support.begin(), support.end(),
                      [](const auto& a, const auto& b) { return a.first < b.first; });
            P[i] = std::move(support);
        }
        double last_energy = interpolation_energy(A, P);
        if (!std::isfinite(last_energy) || last_energy <= 0.0) return false;
        std::vector<TransferRow> direction = P;
        std::vector<TransferRow> trial = P;
        // Three projected relaxations bound setup on fine stretched meshes.
        for (int step = 0; step < 3; ++step) {
            double cross = 0.0;
            double diagonal_curvature = 0.0;
            for (std::size_t i = 0; i < n; ++i) {
                for (auto& entry : direction[i]) entry.second = 0.0;
                if (anchors[aggregate[i]] == i || P[i].size() < 2) continue;
                // Merge sorted interpolation supports once per fine-matrix
                // neighbour.  The previous code rescanned all CSR neighbours
                // for EACH interpolation coefficient and binary-searched the
                // same row repeatedly (O(nnz * support^2)).  One merge per
                // edge computes the identical A*P gradient in
                // O(nnz * support), crucial for long-range interpolation.
                for (std::size_t k = ro[i]; k < ro[i+1]; ++k) {
                    const auto& neighbour = P[ci[k]];
                    const double aij = av[k];
                    std::size_t self_index = 0;
                    std::size_t other_index = 0;
                    while (self_index < direction[i].size() &&
                           other_index < neighbour.size()) {
                        const auto self_column = direction[i][self_index].first;
                        const auto other_column = neighbour[other_index].first;
                        if (self_column == other_column) {
                            direction[i][self_index].second +=
                                aij * neighbour[other_index].second;
                            ++self_index;
                            ++other_index;
                        } else if (self_column < other_column) {
                            ++self_index;
                        } else {
                            ++other_index;
                        }
                    }
                }
                double mean_gradient = 0.0;
                for (const auto& entry : direction[i])
                    mean_gradient += entry.second;
                mean_gradient /= static_cast<double>(P[i].size());
                for (auto& entry : direction[i]) {
                    const double gradient = entry.second;
                    const double delta = -(gradient - mean_gradient) / diagonal[i];
                    cross += gradient * delta; // <D, A P> for SPD A
                    diagonal_curvature += diagonal[i] * delta * delta;
                    entry.second = delta;
                }
            }
            // Projected-Jacobi quadratic model using only gradients already
            // computed above; an extra full E(D) and <P,AD> pass used to
            // dominate setup time. The true energy check below, not this
            // diagonal curvature model, is the acceptance certificate.
            if (!std::isfinite(cross) || !(cross < 0.0) ||
                !(diagonal_curvature > 0.0) ||
                !std::isfinite(diagonal_curvature)) break;
            double step_size = std::min(0.7, -cross / diagonal_curvature);
            bool accepted = false;
            for (int retry = 0; retry < 5 && step_size > 1e-8;
                 ++retry, step_size *= 0.5) {
                bool valid = true;
                for (std::size_t i = 0; i < n; ++i) {
                    double sum = 0.0;
                    for (std::size_t c = 0; c < P[i].size(); ++c) {
                        trial[i][c].second = P[i][c].second +
                            step_size * direction[i][c].second;
                        if (!std::isfinite(trial[i][c].second) ||
                            std::abs(trial[i][c].second) > 8.0) valid = false;
                        sum += trial[i][c].second;
                    }
                    if (trial[i].empty()) { valid = false; continue; }
                    trial[i][0].second += 1.0 - sum;
                }
                if (!valid) continue;
                const double candidate_energy = interpolation_energy(A, trial);
                if (std::isfinite(candidate_energy) && candidate_energy > 0.0 &&
                    candidate_energy < last_energy * (1.0 - 1e-11)) {
                    P.swap(trial);
                    last_energy = candidate_energy;
                    accepted = true;
                    break;
                }
            }
            if (!accepted) break;
        }
        // Never promote a transfer worse in the same SPD energy measure.
        // The optimization is opportunistic: the regular SA prolongator is
        // a safe fallback for nearly isotropic / badly conditioned cases.
        if (!(last_energy < baseline_energy * (1.0 - 1e-11)))
            P = baseline;
        return true;
    }

    // Semi-coarsening in the WEAK direction: matching vertices belonging to
    // different algebraic strong-coupling lines preserves each strong line
    // on the coarse operator. For no reliable lines/weak matches, revert to
    // ordinary SA instead of forcing a defective hierarchy.
    static void build_directional_semicoarsening_interpolation(
        const Level& level, double strength_threshold,
        std::vector<TransferRow>& prolongation,
        std::vector<std::size_t>& aggregate, std::size_t& coarse_n,
        std::size_t* fallback_rows, double filter,
        std::size_t* pairs_on_level)
    {
        if (pairs_on_level) *pairs_on_level = 0;
        const std::size_t n = level.A.n_rows();
        const auto& line_ids = level.line_pc.row_line_ids();
        if (!level.use_lines || line_ids.size() != n) {
            build_smoothed_aggregation_interpolation(level, strength_threshold,
                prolongation, aggregate, coarse_n, fallback_rows, filter);
            return;
        }
        const auto* ro = level.A.row_offsets_data();
        const auto* ci = level.A.columns_data();
        const auto* av = level.A.values_data();
        struct Edge { std::size_t i, j; double strength; };
        std::vector<Edge> weak_links;
        weak_links.reserve(n);
        for (std::size_t i = 0; i < n; ++i) {
            double strongest = 0.0;
            for (std::size_t p = ro[i]; p < ro[i+1]; ++p)
                if (ci[p] != i && av[p] < 0.0)
                    strongest = std::max(strongest, -av[p]);
            if (!(strongest > 0.0)) continue;
            for (std::size_t p = ro[i]; p < ro[i+1]; ++p) {
                const auto j = ci[p];
                if (j <= i || av[p] >= 0.0 || line_ids[j] == line_ids[i])
                    continue;
                // Only join genuinely weak directions. In particular,
                // do not collapse strong edges that were rejected by the
                // path detector on branching or rotating anisotropy.
                if (-av[p] >= strength_threshold * strongest) continue;
                double opposite = 0.0, reverse_strongest = 0.0;
                for (std::size_t q = ro[j]; q < ro[j+1]; ++q) {
                    if (ci[q] == i) opposite += av[q];
                    if (ci[q] != j && av[q] < 0.0)
                        reverse_strongest = std::max(reverse_strongest, -av[q]);
                }
                if (!(opposite < 0.0) ||
                    -opposite >= strength_threshold * reverse_strongest)
                    continue;
                const double relative = std::abs(opposite - av[p]) /
                    std::max(std::abs(opposite), std::abs(av[p]));
                if (!std::isfinite(relative) || relative > 1e-8) continue;
                weak_links.push_back({i, j, std::min(-opposite, -av[p])});
            }
        }
        std::sort(weak_links.begin(), weak_links.end(),
                  [](const Edge& a, const Edge& b) {
                      if (a.strength != b.strength) return a.strength > b.strength;
                      if (a.i != b.i) return a.i < b.i;
                      return a.j < b.j;
                  });
        aggregate.assign(n, n);
        coarse_n = 0;
        std::size_t paired = 0;
        for (const auto& e : weak_links) {
            if (aggregate[e.i] != n || aggregate[e.j] != n) continue;
            aggregate[e.i] = aggregate[e.j] = coarse_n++;
            ++paired;
        }
        // Low matched coverage is usually a signal that the algebraic
        // direction rotated or that the matrix does not expose clean layers.
        if (paired * 5 < n) {
            build_smoothed_aggregation_interpolation(level, strength_threshold,
                prolongation, aggregate, coarse_n, fallback_rows, filter);
            return;
        }
        for (std::size_t i = 0; i < n; ++i)
            if (aggregate[i] == n) aggregate[i] = coarse_n++;
        if (pairs_on_level) *pairs_on_level = paired;
        // Preserve the strong-line near-null modes exactly. Jacobi smoothing
        // a weak-direction tentative prolongator can spread it across the
        // strongly coupled line, make the Galerkin operator non-M-matrix,
        // and destabilize multiplicative line GS on coarse levels.
        // Piecewise-constant injection has P*1=1 and retains the sign
        // structure of an M-matrix diffusion stencil under P^T A P.
        prolongation.assign(n, {});
        for (std::size_t i = 0; i < n; ++i)
            prolongation[i].push_back({aggregate[i], 1.0});
    }

    bool apply_operator(std::size_t level, const Vector& x, Vector& y) const
    {
        if (level == 0) {
            op_.apply(x, y);
            return y.is_valid();
        }
        const auto& A = levels_[level].A;
        const auto result = A.matvec(x);
        if (y.size() != result.size()) y.resize(result.size());
        for (std::size_t i = 0; i < result.size(); ++i) y(i) = result[i];
        return y.is_valid();
    }

    bool smooth(std::size_t level, const Vector& r, Vector& x,
                std::size_t sweeps, bool backward = false) const
    {
        const auto& current = levels_[level];
        if (current.use_lines &&
            smoother_policy_ == AMGSmootherPolicy::AlgebraicLineGaussSeidel) {
            // Multiplicative line-GS uses already-updated neighbouring lines,
            // rather than solving every line against the same old residual.
            // Reversing the post-sweep prevents a directional ordering bias.
            std::vector<double> workspace(current.line_pc.longest_line());
            for (std::size_t s = 0; s < sweeps; ++s) {
                if (!current.line_pc.sweep(r, x, backward, 1.0, workspace))
                    return false;
                if (constant_null_space_) remove_constant(x);
            }
            return true;
        }
        Vector Ax(r.size());
        const auto& inv_diag = current.inv_diag;
        Vector residual(r.size(), 0.0);
        Vector line_correction(r.size(), 0.0);
        const std::size_t effective_sweeps =
            smoother_policy_ == AMGSmootherPolicy::AlgebraicLineGaussSeidel
                ? std::max<std::size_t>(4, sweeps) : sweeps;
        for (std::size_t s = 0; s < effective_sweeps; ++s) {
            if (!apply_operator(level, x, Ax)) return false;
            if (current.use_lines) {
                for (std::size_t i = 0; i < r.size(); ++i)
                    residual(i) = r(i) - Ax(i);
                if (!current.line_pc.apply(residual, line_correction)) return false;
            }
            for (std::size_t i = 0; i < r.size(); ++i) {
                const double delta = current.use_lines
                    ? line_correction(i) : inv_diag[i] * (r(i) - Ax(i));
                x(i) += omega_ * delta;
                if (!std::isfinite(x(i))) return false;
            }
            if (constant_null_space_) remove_constant(x);
        }
        return true;
    }

    bool vcycle(std::size_t level, const Vector& r, Vector& x) const
    {
        const auto& current = levels_[level];
        if (level + 1 == levels_.size()) {
            return smooth_coarsest(level, r, x);        }

        if (!smooth(level, r, x, pre_)) return false;

        Vector Ax(r.size());
        if (!apply_operator(level, x, Ax)) return false;

        const auto& prolongation = current.prolongation;
        const std::size_t nc = levels_[level + 1].A.n_rows();
        Vector coarse_r(nc, 0.0);
        for (std::size_t i = 0; i < r.size(); ++i) {
            const double residual = r(i) - Ax(i);
            for (const auto& [coarse, weight] : prolongation[i])
                coarse_r(coarse) += weight * residual;
        }
        if (constant_null_space_) remove_constant(coarse_r);

        Vector coarse_x(nc, 0.0);
        if (!vcycle(level + 1, coarse_r, coarse_x)) return false;

        for (std::size_t i = 0; i < r.size(); ++i) {
            for (const auto& [coarse, weight] : prolongation[i])
                x(i) += weight * coarse_x(coarse);
            if (!std::isfinite(x(i))) return false;
        }
        if (constant_null_space_) remove_constant(x);

        return smooth(level, r, x, post_, true);
    }
    bool vcycle_diagnostic(std::size_t level, const Vector& r, Vector& x,
                           std::vector<VcycleDiagnostic>& diagnostics) const
    {
        VcycleDiagnostic d;
        d.level = level;
        d.size = r.size();
        d.rhs_norm = r.norm2();
        d.x_initial_norm = x.norm2();
        Vector Ax(r.size());
        if (!apply_operator(level, x, Ax)) return false;
        Vector residual(r.size());
        for (std::size_t i = 0; i < r.size(); ++i) residual(i) = r(i) - Ax(i);
        d.residual_before = residual.norm2();

        const std::size_t index = diagnostics.size();
        diagnostics.push_back(d);
        if (level + 1 == levels_.size()) {
            const double coarse_before = residual.norm2();
            if (!smooth_coarsest(level, r, x)) return false;
            if (!apply_operator(level, x, Ax)) return false;
            for (std::size_t i = 0; i < r.size(); ++i) residual(i) = r(i) - Ax(i);
            diagnostics[index].coarse_residual_before = coarse_before;
            diagnostics[index].coarse_residual_after = residual.norm2();
            diagnostics[index].residual_after_pre = diagnostics[index].coarse_residual_after;
            diagnostics[index].residual_after_post = diagnostics[index].coarse_residual_after;
            diagnostics[index].coarse_solution_norm = x.norm2();
            return x.is_valid();
        }

        if (!smooth(level, r, x, pre_)) return false;
        if (!apply_operator(level, x, Ax)) return false;
        for (std::size_t i = 0; i < r.size(); ++i) residual(i) = r(i) - Ax(i);
        diagnostics[index].residual_after_pre = residual.norm2();

        const auto& prolongation = levels_[level].prolongation;
        const std::size_t nc = levels_[level + 1].A.n_rows();
        Vector coarse_r(nc, 0.0);
        for (std::size_t i = 0; i < r.size(); ++i)
            for (const auto& [coarse, weight] : prolongation[i])
                coarse_r(coarse) += weight * residual(i);
        if (constant_null_space_) remove_constant(coarse_r);
        diagnostics[index].coarse_rhs_norm = coarse_r.norm2();

        Vector coarse_x(nc, 0.0);
        if (!vcycle_diagnostic(level + 1, coarse_r, coarse_x, diagnostics)) return false;
        diagnostics[index].coarse_solution_norm = coarse_x.norm2();

        Vector coarse_Ax(nc, 0.0);
        if (!apply_operator(level + 1, coarse_x, coarse_Ax)) return false;
        double coarse_eq_r2 = 0.0;
        double coarse_rhs2 = 0.0;
        for (std::size_t i = 0; i < nc; ++i) {
            const double e = coarse_r(i) - coarse_Ax(i);
            coarse_eq_r2 += e * e;
            coarse_rhs2 += coarse_r(i) * coarse_r(i);
        }
        diagnostics[index].coarse_equation_relative_residual =
            std::sqrt(coarse_eq_r2 / std::max(coarse_rhs2, 1e-300));

        Vector correction(x.size(), 0.0);
        for (std::size_t i = 0; i < r.size(); ++i) {
            for (const auto& [coarse, weight] : prolongation[i])
                correction(i) += weight * coarse_x(coarse);
            x(i) += correction(i);
            if (!std::isfinite(x(i))) return false;
        }
        diagnostics[index].correction_norm = correction.norm2();
        Vector A_correction(x.size(), 0.0);
        if (!apply_operator(level, correction, A_correction)) return false;
        diagnostics[index].correction_operator_norm = A_correction.norm2();
        if (constant_null_space_) remove_constant(x);
        if (!apply_operator(level, x, Ax)) return false;
        for (std::size_t i = 0; i < r.size(); ++i) residual(i) = r(i) - Ax(i);
        diagnostics[index].residual_after_correction = residual.norm2();

        if (!smooth(level, r, x, post_, true)) return false;
        if (!apply_operator(level, x, Ax)) return false;
        for (std::size_t i = 0; i < r.size(); ++i) residual(i) = r(i) - Ax(i);
        diagnostics[index].residual_after_post = residual.norm2();
        return x.is_valid();
    }


    static bool dense_solve(const SparseMatrix& A, const Vector& b, Vector& x)
    {
        const std::size_t n=A.n_rows();
        if(n==0 || b.size()!=n) return false;
        std::vector<double> m(n*n,0.0),rhs(b.size(),0.0);
        const auto* row=A.row_offsets_data(); const auto* col=A.columns_data(); const auto* val=A.values_data();
        for(std::size_t i=0;i<n;++i) {
            rhs[i]=b(i);
            for(std::size_t k=row[i];k<row[i+1];++k) m[i*n+col[k]]+=val[k];
        }
        for(std::size_t k=0;k<n;++k) {
            std::size_t p=k; double pa=std::abs(m[k*n+k]);
            for(std::size_t i=k+1;i<n;++i) if(std::abs(m[i*n+k])>pa) {pa=std::abs(m[i*n+k]);p=i;}
            if(!std::isfinite(pa) || pa<=128.0*std::numeric_limits<double>::epsilon()*std::max(1.0,pa)) return false;
            if(p!=k) {
                for(std::size_t j=k;j<n;++j) std::swap(m[k*n+j],m[p*n+j]);
                std::swap(rhs[k],rhs[p]);
            }
            for(std::size_t i=k+1;i<n;++i) {
                const double f=m[i*n+k]/m[k*n+k];
                if(!std::isfinite(f)) return false;
                m[i*n+k]=0.0;
                for(std::size_t j=k+1;j<n;++j) m[i*n+j]-=f*m[k*n+j];
                rhs[i]-=f*rhs[k];
            }
        }
        x.resize(n);
        for(std::size_t ii=n;ii-- > 0;) {
            double sum=rhs[ii];
            for(std::size_t j=ii+1;j<n;++j) sum-=m[ii*n+j]*x(j);
            if(!std::isfinite(m[ii*n+ii]) || std::abs(m[ii*n+ii])<=1e-30) return false;
            x(ii)=sum/m[ii*n+ii];
            if(!std::isfinite(x(ii))) return false;
        }
        return true;
    }

    bool smooth_coarsest(std::size_t level, const Vector& r, Vector& x) const
    {
        // Solve the tiny coarsest problem directly. Using a fixed number of
        // Jacobi sweeps leaves low-frequency error on small Poisson systems
        // and makes the V-cycle quality depend on the arbitrary sweep count.
        // The coarsest level is intentionally small, so a dense pivoted solve
        // is both robust and negligible compared with the fine-grid work.
        const auto& A = levels_[level].A;
        const std::size_t n = A.n_rows();
        if (r.size() != n || n == 0) return false;

        // A strength graph can stop coarsening well before the level is tiny
        // (e.g. shifted elliptic operators with no strong C/F neighbours).
        // Never factor such a level densely: O(n^3) work and O(n^2) storage
        // can dominate the entire solve and, at 8k fine unknowns, take
        // seconds per V-cycle. Use a fixed, linear sparse relaxation as a
        // bounded coarse correction. The outer Krylov solver must still
        // certify the true residual; no tolerance or convergence gate changes.
        constexpr std::size_t dense_direct_limit = 16;
        constexpr std::size_t sparse_coarse_sweeps = 24;
        if (n > dense_direct_limit) {
            if (x.size() != n) x.resize(n);
            x.fill(0.0);
            return smooth(level, r, x, sparse_coarse_sweeps);
        }

        const std::size_t system_n = n + (constant_null_space_ ? 1 : 0);
        std::vector<double> m(system_n * system_n, 0.0);
        std::vector<double> b(system_n, 0.0);
        const auto* row = A.row_offsets_data();
        const auto* col = A.columns_data();
        const auto* val = A.values_data();
        for (std::size_t i = 0; i < n; ++i) {
            b[i] = r(i);
            for (std::size_t k = row[i]; k < row[i + 1]; ++k) {
                m[i * system_n + col[k]] += val[k];
            }
        }

        if (constant_null_space_) {
            double physical_scale = 0.0;
            for (const double value : m) {
                if (!std::isfinite(value)) return false;
                physical_scale = std::max(physical_scale, std::abs(value));
            }
            if (!(physical_scale > 0.0)) return false;
            const int exponent = -std::ilogb(physical_scale);
            const auto scale_exactly = [exponent](double& value) {
                const double scaled = std::scalbn(value, exponent);
                if (!std::isfinite(scaled) ||
                    std::scalbn(scaled, -exponent) != value) return false;
                value = scaled;
                return true;
            };
            for (auto& value : m) if (!scale_exactly(value)) return false;
            for (auto& value : b) if (!scale_exactly(value)) return false;
        }

        // A pure-Neumann coarse operator is singular. The symmetric saddle-
        // point augmentation enforces a zero-mean correction without pinning
        // an arbitrary coarse unknown.
        if (constant_null_space_) {
            for (std::size_t i = 0; i < n; ++i) {
                m[i * system_n + n] = 1.0;
                m[n * system_n + i] = 1.0;
            }
        }

        double matrix_scale = 0.0;
        for (const double value : m)
            matrix_scale = std::max(matrix_scale, std::abs(value));
        const double pivot_tol = 128.0 * std::numeric_limits<double>::epsilon() *
                                 std::max(1.0, matrix_scale);
        for (std::size_t k = 0; k < system_n; ++k) {
            std::size_t pivot = k;
            double pivot_abs = std::abs(m[k * system_n + k]);
            for (std::size_t i = k + 1; i < system_n; ++i) {
                const double candidate = std::abs(m[i * system_n + k]);
                if (candidate > pivot_abs) {
                    pivot_abs = candidate;
                    pivot = i;
                }
            }
            if (!std::isfinite(pivot_abs) || pivot_abs <= pivot_tol) return false;

            if (pivot != k) {
                for (std::size_t j = k; j < system_n; ++j) {
                    std::swap(m[k * system_n + j],
                              m[pivot * system_n + j]);
                }
                std::swap(b[k], b[pivot]);
            }

            const double diagonal = m[k * system_n + k];
            for (std::size_t i = k + 1; i < system_n; ++i) {
                const double factor = m[i * system_n + k] / diagonal;
                if (!std::isfinite(factor)) return false;
                m[i * system_n + k] = 0.0;
                for (std::size_t j = k + 1; j < system_n; ++j) {
                    m[i * system_n + j] -=
                        factor * m[k * system_n + j];
                }
                b[i] -= factor * b[k];
            }
        }

        std::vector<double> solution(system_n, 0.0);
        for (std::size_t ii = system_n; ii-- > 0;) {
            double sum = b[ii];
            for (std::size_t j = ii + 1; j < system_n; ++j) {
                sum -= m[ii * system_n + j] * solution[j];
            }
            const double diagonal = m[ii * system_n + ii];
            if (!std::isfinite(diagonal) || std::abs(diagonal) <= pivot_tol) return false;
            solution[ii] = sum / diagonal;
            if (!std::isfinite(solution[ii])) return false;
        }
        if (x.size() != n) x.resize(n);
        for (std::size_t i = 0; i < n; ++i) x(i) = solution[i];
        if (constant_null_space_) remove_constant(x);
        return x.is_valid();
    }

    const LinearOperatorBase& op_;
    const double configured_omega_;
    double omega_;
    std::size_t pre_, post_;
    double strength_threshold_;
    std::size_t max_levels_;
    AMGInterpolationPolicy interpolation_;
    bool constant_null_space_;
    const bool require_smoother_certificate_;
    const AMGSmootherPolicy smoother_policy_;
    const double prolongator_filter_;
    const std::size_t max_cf_interpolation_entries_;
    const double max_coarsening_fraction_;
    std::optional<detail::AMGReuseBudgetProof> cg_budget_proof_;
    std::optional<detail::AMGReuseBudgetProof::Result> active_cg_bound_;
    bool has_mirrored_galerkin_=false;
    bool cg_budget_prepare_attempted_=false;
    const bool guard_fine_strength_reuse_;
    std::vector<bool> setup_strong_mask_;
    std::size_t setup_strong_count_ = 0;
    std::size_t line_factor_fallback_levels_ = 0;
    std::size_t numeric_line_fallbacks_ = 0;
    std::vector<Level> levels_;
    std::vector<Level> refresh_staging_;
    std::size_t refresh_staging_resize_events_ = 0;
    std::size_t refresh_staging_graph_copies_ = 0;
    std::vector<std::size_t> first_aggregate_;
    AMGSetupFootprint last_footprint_;
    std::string last_setup_error_;
};

using AgglomeratedAMGPreconditioner = MatrixFreeVcyclePreconditioner;
} // namespace cfdx::core
