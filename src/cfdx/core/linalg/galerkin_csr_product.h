#pragma once

#include "cfdx/core/linalg/sparse_matrix.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace cfdx::core {

// Dependency-free, two-phase Galerkin product C = P^T A P.
//
// symbolic(): construct the AP and P^T(AP) graphs exactly once.
// numeric():  reuse those graphs with marker-indexed sparse accumulators,
//             without per-entry allocation, map lookups or COO sorting.
//
// The input A pattern and the ordering of transfer entries are part of the
// symbolic contract. Near-zero coarse entries are pruned as in the legacy
// Galerkin implementation. If pruning changes a subsequent level's graph,
// numeric() must reject that level and the AMG owner must rebuild completely.
// This is deliberately NOT a drop-tolerance/non-Galerkin approximation.
class GalerkinCSRProduct final {
public:
    using TransferRow = std::vector<std::pair<std::size_t, double>>;
    using TransferRows = std::vector<TransferRow>;
    using Index = SparseMatrix::Index;

    // A caller certifying an exactly symmetric fine operator can preserve
    // symmetry through floating-point Galerkin assembly. Legacy asymmetric
    // storage and all callers without opt-in remain unchanged.
    bool symbolic(const SparseMatrix& A, const TransferRows& P,
                  std::size_t coarse_size, bool mirror_symmetric_pairs = false) {
        if (!A.is_consistent() || A.n_rows() == 0 ||
            A.n_rows() != A.n_cols() || P.size() != A.n_rows() ||
            coarse_size == 0 ||
            coarse_size > std::numeric_limits<Index>::max())
            return false;

        GalerkinCSRProduct candidate;
        candidate.n_fine_ = A.n_rows();
        candidate.n_coarse_ = coarse_size;
        candidate.input_offsets_.assign(A.row_offsets_data(),
                                        A.row_offsets_data() + A.n_rows() + 1);
        candidate.input_columns_.assign(A.columns_data(),
                                        A.columns_data() + A.nnz());
        candidate.mirror_symmetric_pairs_ = mirror_symmetric_pairs;
        if (mirror_symmetric_pairs &&
            (!make_transpose_pairs(candidate.input_offsets_,candidate.input_columns_,
                                   candidate.fine_mirror_pairs_) ||
             !candidate.fine_values_exactly_symmetric(A)))
            return false;

        // Build P^T as a contiguous CSR adjacency rather than allocating one
        // std::vector per coarse row.  This reduces allocation pressure and
        // improves locality on the large NACA AMG levels.  Preserve the
        // original stable (fine row, entry) order for numeric equivalence.
        std::vector<Index> transpose_counts(coarse_size, 0);
        for (std::size_t i = 0; i < P.size(); ++i) {
            for (std::size_t j = 0; j < P[i].size(); ++j) {
                const auto [ci, weight] = P[i][j];
                if (ci >= coarse_size || !std::isfinite(weight) ||
                    j > std::numeric_limits<Index>::max() ||
                    transpose_counts[ci] == std::numeric_limits<Index>::max())
                    return false;
                ++transpose_counts[ci];
            }
        }
        candidate.transpose_offsets_.resize(coarse_size + 1, 0);
        for (std::size_t ci = 0; ci < coarse_size; ++ci) {
            const std::uint64_t next =
                static_cast<std::uint64_t>(candidate.transpose_offsets_[ci]) +
                transpose_counts[ci];
            if (next > std::numeric_limits<Index>::max()) return false;
            candidate.transpose_offsets_[ci + 1] = static_cast<Index>(next);
        }
        const std::size_t trans_nnz = candidate.transpose_offsets_.back();
        candidate.transpose_fine_rows_.resize(trans_nnz);
        candidate.transpose_p_positions_.resize(trans_nnz);
        auto cursor = candidate.transpose_offsets_;
        for (std::size_t i = 0; i < P.size(); ++i) {
            for (std::size_t j = 0; j < P[i].size(); ++j) {
                const std::size_t ci = P[i][j].first;
                const std::size_t position = cursor[ci]++;
                candidate.transpose_fine_rows_[position] = static_cast<Index>(i);
                candidate.transpose_p_positions_[position] = static_cast<Index>(j);
            }
        }

        // Symbolic sparse A*P. A row only needs the coarse columns in the
        // prolongation rows of its nonzero fine neighbours.
        candidate.ap_offsets_.reserve(A.n_rows() + 1);
        candidate.ap_offsets_.push_back(0);
        std::vector<Index> scratch;
        // Sparse row marker prevents the O(stencil fan-out) duplicates that
        // otherwise dominate symbolic setup for smoothed aggregation.
        std::vector<std::size_t> seen(coarse_size,
                                      std::numeric_limits<std::size_t>::max());
        const auto* a_row = A.row_offsets_data();
        const auto* a_col = A.columns_data();
        for (std::size_t i = 0; i < A.n_rows(); ++i) {
            scratch.clear();
            for (std::size_t k = a_row[i]; k < a_row[i + 1]; ++k)
                for (const auto& [cj, weight] : P[a_col[k]]) {
                    (void)weight;
                    if (seen[cj] != i) {
                        seen[cj] = i;
                        scratch.push_back(static_cast<Index>(cj));
                    }
                }
            std::sort(scratch.begin(), scratch.end());
            if (scratch.size() > std::numeric_limits<Index>::max() -
                                 candidate.ap_columns_.size()) return false;
            candidate.ap_columns_.insert(candidate.ap_columns_.end(),
                                         scratch.begin(), scratch.end());
            candidate.ap_offsets_.push_back(
                static_cast<Index>(candidate.ap_columns_.size()));
        }

        std::fill(seen.begin(), seen.end(),
                  std::numeric_limits<std::size_t>::max());
        // Symbolic P^T(AP). Each row ci collects the AP columns of the fine
        // points to which interpolation column ci connects.
        candidate.coarse_offsets_.reserve(coarse_size + 1);
        candidate.coarse_offsets_.push_back(0);
        for (std::size_t ci = 0; ci < coarse_size; ++ci) {
            scratch.clear();
            for (std::size_t entry = candidate.transpose_offsets_[ci];
                 entry < candidate.transpose_offsets_[ci + 1]; ++entry) {
                const std::size_t i = candidate.transpose_fine_rows_[entry];
                for (std::size_t p = candidate.ap_offsets_[i];
                     p < candidate.ap_offsets_[i + 1]; ++p) {
                    const auto cj = candidate.ap_columns_[p];
                    if (seen[cj] != ci) {
                        seen[cj] = ci;
                        scratch.push_back(cj);
                    }
                }
            }
            std::sort(scratch.begin(), scratch.end());
            if (scratch.size() > std::numeric_limits<Index>::max() -
                                 candidate.coarse_columns_.size()) return false;
            candidate.coarse_columns_.insert(candidate.coarse_columns_.end(),
                                             scratch.begin(), scratch.end());
            candidate.coarse_offsets_.push_back(
                static_cast<Index>(candidate.coarse_columns_.size()));
        }
        if (mirror_symmetric_pairs &&
            !make_transpose_pairs(candidate.coarse_offsets_,candidate.coarse_columns_,
                                  candidate.coarse_mirror_pairs_))
            return false;
        *this = std::move(candidate);
        return true;
    }

    // Assemble a new CSR coarse matrix during full AMG setup.  Historic
    // pruning of tiny entries is preserved (no non-Galerkin dropping).
    bool numeric(const SparseMatrix& A, const TransferRows& P,
                 SparseMatrix& out, std::size_t* dropped_entries = nullptr) const {
        if (!accumulate(A, P)) return false;
        const auto& c_values = workspace_coarse_values_;
        std::vector<Index> offsets;
        std::vector<Index> columns;
        std::vector<double> values;
        offsets.reserve(n_coarse_ + 1);
        columns.reserve(coarse_columns_.size());
        values.reserve(coarse_columns_.size());
        offsets.push_back(0);
        std::size_t dropped = 0;
        for (std::size_t ci = 0; ci < n_coarse_; ++ci) {
            for (std::size_t p = coarse_offsets_[ci]; p < coarse_offsets_[ci + 1]; ++p) {
                if (std::abs(c_values[p]) > 1e-30) {
                    columns.push_back(coarse_columns_[p]);
                    values.push_back(c_values[p]);
                } else {
                    ++dropped;
                }
            }
            offsets.push_back(static_cast<Index>(columns.size()));
        }
        out = SparseMatrix::from_sorted_csr(
            n_coarse_, n_coarse_, std::move(offsets),
            std::move(columns), std::move(values));
        if (dropped_entries) *dropped_entries += dropped;
        return true;
    }

    // Faster numeric-only AMG refresh. `out` is a staged copy of the old
    // coarse matrix. Require exactly the same pruned CSR graph, even when
    // coefficients cross the 1e-30 pruning threshold. Validate all values
    // and all rows BEFORE writing any coefficient: on failure, `out` remains
    // byte-for-byte unchanged and the owner can safely trigger full setup.
    bool numeric_into_existing(const SparseMatrix& A, const TransferRows& P,
                               SparseMatrix& out,
                               std::size_t* dropped_entries = nullptr) const {
        if (&A == &out || out.n_rows() != n_coarse_ ||
            out.n_cols() != n_coarse_ || !out.is_consistent()) return false;
        if (!accumulate(A, P)) return false;
        const auto& c_values = workspace_coarse_values_;
        const auto* old_offsets = out.row_offsets_data();
        const auto* old_columns = out.columns_data();
        std::size_t dropped = 0;
        for (std::size_t ci = 0; ci < n_coarse_; ++ci) {
            std::size_t cursor = old_offsets[ci];
            for (std::size_t p = coarse_offsets_[ci]; p < coarse_offsets_[ci + 1]; ++p) {
                if (std::abs(c_values[p]) > 1e-30) {
                    if (cursor == old_offsets[ci + 1] ||
                        old_columns[cursor] != coarse_columns_[p]) return false;
                    ++cursor;
                } else {
                    ++dropped;
                }
            }
            if (cursor != old_offsets[ci + 1]) return false;
        }
        std::size_t out_pos = 0;
        auto* out_values = out.values_data();
        for (const double value : c_values)
            if (std::abs(value) > 1e-30) out_values[out_pos++] = value;
        if (dropped_entries) *dropped_entries += dropped;
        return true;
    }

    // Retained capacity is intentionally per symbolic product, not a global
    // thread-local cache: multiple AMG hierarchies may coexist with different
    // structures. The numeric methods are single-writer (as is AMG setup).
    // Expose counts for allocation-regression tests and setup diagnostics.
    std::size_t numeric_workspace_growth_events() const noexcept {
        return workspace_growth_events_;
    }
    std::size_t numeric_workspace_capacity_bytes() const noexcept {
        return workspace_lookup_.capacity() * sizeof(std::size_t) +
               workspace_ap_values_.capacity() * sizeof(double) +
               workspace_coarse_values_.capacity() * sizeof(double);
    }

    std::size_t symbolic_ap_nnz() const noexcept { return ap_columns_.size(); }
    std::size_t symbolic_coarse_nnz() const noexcept { return coarse_columns_.size(); }

private:
    using MirrorPair=std::pair<Index,Index>;
    static bool make_transpose_pairs(const std::vector<Index>& offsets,
                                     const std::vector<Index>& columns,
                                     std::vector<MirrorPair>& pairs) {
        const auto n=offsets.size()-1;
        std::size_t off_diag=0;
        for (std::size_t i=0;i<n;++i) {
            for (auto k=offsets[i];k<offsets[i+1];++k) {
                const auto j=columns[k];
                if (j>=n) return false;
                if (j==i) continue;
                ++off_diag;
                if (j<i) continue;
                const auto* begin=columns.data()+offsets[j];
                const auto* end=columns.data()+offsets[j+1];
                const auto* t=std::lower_bound(begin,end,i);
                if (t==end || *t!=i) return false;
                pairs.emplace_back(k,static_cast<Index>(t-columns.data()));
            }
        }
        // An unmatched lower entry cannot be detected from upper rows alone.
        return off_diag==2*pairs.size();
    }

    bool fine_values_exactly_symmetric(const SparseMatrix& A) const {
        const auto* vals=A.values_data();
        for (const auto& pair:fine_mirror_pairs_)
            if (vals[pair.first]!=vals[pair.second]) return false;
        return true;
    }

    bool accumulate(const SparseMatrix& A, const TransferRows& P) const {
        if (A.n_rows() != n_fine_ || A.n_cols() != n_fine_ ||
            P.size() != n_fine_ || !A.is_consistent() ||
            A.nnz() != input_columns_.size() || n_coarse_ == 0 ||
            !std::equal(input_offsets_.begin(), input_offsets_.end(),
                        A.row_offsets_data()) ||
            !std::equal(input_columns_.begin(), input_columns_.end(),
                        A.columns_data())) return false;

        constexpr std::size_t missing = std::numeric_limits<std::size_t>::max();
        if (mirror_symmetric_pairs_ && !fine_values_exactly_symmetric(A))
            return false;
        // PETSc MatProductSymbolic/Numeric-style workspace reuse. Allocation
        // occurs only on first use or when a *new symbolic plan* changes the
        // sizes; repeated numeric AMG refreshes simply zero the same arrays.
        if (workspace_lookup_.capacity() < n_coarse_) ++workspace_growth_events_;
        if (workspace_ap_values_.capacity() < ap_columns_.size()) ++workspace_growth_events_;
        if (workspace_coarse_values_.capacity() < coarse_columns_.size()) ++workspace_growth_events_;
        // Both accumulation passes clear every marker they set. Reusing the
        // already-clean lookup avoids O(n_coarse) writes on each numeric
        // refresh. Any unsuccessful partial accumulation marks the lookup as
        // dirty and forces a full reset on the next call.
        if (workspace_lookup_.size() != n_coarse_) {
            workspace_lookup_.assign(n_coarse_, missing);
        } else if (!workspace_lookup_clean_) {
            std::fill(workspace_lookup_.begin(), workspace_lookup_.end(), missing);
        }
        workspace_lookup_clean_ = false;
        workspace_ap_values_.assign(ap_columns_.size(), 0.0);
        workspace_coarse_values_.assign(coarse_columns_.size(), 0.0);
        auto& lookup = workspace_lookup_;
        auto& ap_values = workspace_ap_values_;
        auto& c_values = workspace_coarse_values_;
        const auto* a_row = A.row_offsets_data();
        const auto* a_col = A.columns_data();
        const auto* a_val = A.values_data();
        for (std::size_t i = 0; i < n_fine_; ++i) {
            for (std::size_t p = ap_offsets_[i]; p < ap_offsets_[i + 1]; ++p)
                lookup[ap_columns_[p]] = p;
            for (std::size_t k = a_row[i]; k < a_row[i + 1]; ++k) {
                for (const auto& [cj, weight] : P[a_col[k]]) {
                    if (cj >= n_coarse_ || !std::isfinite(weight) ||
                        lookup[cj] == missing) return false;
                    const std::size_t pos = lookup[cj];
                    ap_values[pos] += a_val[k] * weight;
                    if (!std::isfinite(ap_values[pos])) return false;
                }
            }
            for (std::size_t p = ap_offsets_[i]; p < ap_offsets_[i + 1]; ++p)
                lookup[ap_columns_[p]] = missing;
        }

        for (std::size_t ci = 0; ci < n_coarse_; ++ci) {
            for (std::size_t p = coarse_offsets_[ci]; p < coarse_offsets_[ci + 1]; ++p)
                lookup[coarse_columns_[p]] = p;
            for (std::size_t t = transpose_offsets_[ci];
                 t < transpose_offsets_[ci + 1]; ++t) {
                const std::size_t i = transpose_fine_rows_[t];
                const std::size_t entry = transpose_p_positions_[t];
                if (entry >= P[i].size() || P[i][entry].first != ci ||
                    !std::isfinite(P[i][entry].second)) return false;
                const double weight = P[i][entry].second;
                for (std::size_t p = ap_offsets_[i]; p < ap_offsets_[i + 1]; ++p) {
                    const std::size_t pos = lookup[ap_columns_[p]];
                    if (pos == missing) return false;
                    c_values[pos] += weight * ap_values[p];
                    if (!std::isfinite(c_values[pos])) return false;
                }
            }
            for (std::size_t p = coarse_offsets_[ci]; p < coarse_offsets_[ci + 1]; ++p)
                lookup[coarse_columns_[p]] = missing;
        }
        // A P^T A P off-diagonal pair has the same exact mathematical value on both
        // sides, but independent AP accumulation changes operation order.
        // Project only these already validated symmetric pairs onto a
        // single stored value before either side is pruned.
        for (const auto& [ij,ji]:coarse_mirror_pairs_) {
            if (c_values[ij]==c_values[ji]) continue;
            const double mirror=0.5*c_values[ij]+0.5*c_values[ji];
            c_values[ij]=mirror;
            c_values[ji]=mirror;
        }
        workspace_lookup_clean_ = true;
        return true;
    }

    bool mirror_symmetric_pairs_ = false;
    std::vector<MirrorPair> fine_mirror_pairs_,coarse_mirror_pairs_;
    std::size_t n_fine_ = 0;
    std::size_t n_coarse_ = 0;
    std::vector<Index> input_offsets_;
    std::vector<Index> input_columns_;
    std::vector<Index> ap_offsets_;
    std::vector<Index> ap_columns_;
    std::vector<Index> coarse_offsets_;
    std::vector<Index> coarse_columns_;
    // CSR P^T adjacency: for each coarse column, fine rows and transfer
    // positions in stable input order.  No per-column heap allocations.
    std::vector<Index> transpose_offsets_;
    std::vector<Index> transpose_fine_rows_;
    std::vector<Index> transpose_p_positions_;
    // Cache only temporary arithmetic arrays: no matrix values or hierarchy
    // structure are modified on a failed numeric refresh. Not concurrently
    // reentrant; consumers must serialize setup/update of one AMG instance.
    mutable std::vector<std::size_t> workspace_lookup_;
    mutable bool workspace_lookup_clean_ = false;
    mutable std::vector<double> workspace_ap_values_;
    mutable std::vector<double> workspace_coarse_values_;
    mutable std::size_t workspace_growth_events_ = 0;
};

// Filtering a smoothed tentative prolongator may erase every entry of an
// aggregate column. In that case P^T A P necessarily has a zero row/column,
// independently of A. Restore one distinct injection row for EVERY aggregate
// (not just the orphan: replacing a row can orphan a different column).
// The resulting P contains an identity submatrix and still maps 1 to 1
// whenever the original rows do. Never change a transfer with full support.
// This is an explicit interpolation construction rule, not diagonal shifting.
inline bool restore_orphaned_aggregate_columns(
    const std::vector<std::size_t>& aggregate, std::size_t coarse_size,
    GalerkinCSRProduct::TransferRows& P, std::size_t& repaired_rows) {
    repaired_rows = 0;
    if (P.size() != aggregate.size() || coarse_size == 0 ||
        coarse_size > P.size()) return false;
    const auto n = P.size();
    std::vector<std::size_t> anchors(coarse_size, n);
    std::vector<bool> supported(coarse_size, false);
    for (std::size_t i = 0; i < n; ++i) {
        if (aggregate[i] >= coarse_size || P[i].empty()) return false;
        if (anchors[aggregate[i]] == n) anchors[aggregate[i]] = i;
        for (const auto& [j, w] : P[i]) {
            if (j >= coarse_size || !std::isfinite(w)) return false;
            if (w != 0.0) supported[j] = true;
        }
    }
    if (std::find(anchors.begin(), anchors.end(), n) != anchors.end())
        return false;
    if (std::find(supported.begin(), supported.end(), false) == supported.end())
        return true;
    for (std::size_t j = 0; j < coarse_size; ++j) {
        auto& row = P[anchors[j]];
        if (row.size() == 1 && row.front().first == j && row.front().second == 1.0)
            continue;
        row.assign(1, {j, 1.0});
        ++repaired_rows;
    }
    return true;
}

} // namespace cfdx::core
