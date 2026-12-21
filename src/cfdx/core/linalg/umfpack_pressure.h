#pragma once
#include "sparse_matrix.h"
#include "solver_status.h"
#include <umfpack.h>
#include <algorithm>
#include <limits>
#include <stdexcept>

namespace cfdx::core {

// One context per SIMPLE solve. CSR(A) is CSC(A^T), so solve the transpose.
class UmfpackPressure {
    std::vector<int> offsets_, columns_;
    std::vector<double> values_;
    void* symbolic_ = nullptr;
    void* numeric_ = nullptr;
public:
    UmfpackPressure() = default;
    UmfpackPressure(const UmfpackPressure&) = delete;
    UmfpackPressure& operator=(const UmfpackPressure&) = delete;
    ~UmfpackPressure() {
        umfpack_di_free_numeric(&numeric_);
        umfpack_di_free_symbolic(&symbolic_);
    }

    SolverResult solve(const SparseMatrix& a, const Vector& b, Vector& x, double tol) {
        const auto n = a.n_rows();
        const auto nz = a.nnz();
        constexpr auto limit = std::numeric_limits<int>::max();
        if (!n || !nz || n > limit || nz > limit || a.n_cols()!=n ||
            b.size()!=n || x.size()!=n || !a.is_consistent() || !b.is_valid() ||
            !(tol>0) || !std::isfinite(tol))
            throw std::invalid_argument("Invalid UMFPACK pressure system");
        const auto* ap=a.row_offsets_data();
        const auto* ai=a.columns_data();
        const auto* ax=a.values_data();
        if (!symbolic_ || offsets_.size()!=n+1 || columns_.size()!=nz ||
            !std::equal(offsets_.begin(),offsets_.end(),ap) ||
            !std::equal(columns_.begin(),columns_.end(),ai)) {
            umfpack_di_free_numeric(&numeric_);
            umfpack_di_free_symbolic(&symbolic_);
            offsets_.assign(ap,ap+n+1);
            columns_.assign(ai,ai+nz);
            if (umfpack_di_symbolic(n,n,offsets_.data(),columns_.data(),ax,
                                    &symbolic_,nullptr,nullptr)!=UMFPACK_OK)
                throw std::runtime_error("UMFPACK pressure symbolic analysis failed");
        }
        // Only reuse numeric factors for an identical operator (e.g. refinement).
        if (!numeric_ || !std::equal(values_.begin(),values_.end(),ax)) {
            umfpack_di_free_numeric(&numeric_);
            values_.assign(ax,ax+nz);
            if (umfpack_di_numeric(offsets_.data(),columns_.data(),ax,symbolic_,
                                   &numeric_,nullptr,nullptr)!=UMFPACK_OK) {
                umfpack_di_free_numeric(&numeric_);
                throw std::runtime_error("UMFPACK pressure factorization failed");
            }
        }
        Vector candidate(n), residual(n);
        if (umfpack_di_solve(UMFPACK_At,offsets_.data(),columns_.data(),ax,
                             candidate.data(),b.data(),numeric_,nullptr,nullptr)!=UMFPACK_OK ||
            !candidate.is_valid())
            throw std::runtime_error("UMFPACK pressure solve failed");
        a.matvec_into(candidate,residual);
        for (std::size_t i=0;i<n;++i) residual(i)=b(i)-residual(i);
        SolverResult result;
        result.iterations=1;
        result.residual=residual.norm2();
        const auto scale=b.norm2();
        result.residual_relative=scale>0 ? result.residual/scale : result.residual;
        if (!std::isfinite(result.residual_relative) || !std::isfinite(scale))
            throw std::runtime_error("Nonfinite UMFPACK pressure residual");
        result.status=result.residual_relative<=tol ? SolverStatus::CONVERGED
                                                    : SolverStatus::MAX_ITER_REACHED;
        x=std::move(candidate);
        return result;
    }
};
} // namespace cfdx::core
