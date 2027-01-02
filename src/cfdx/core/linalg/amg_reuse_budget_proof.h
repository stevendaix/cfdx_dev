#pragma once
#include "cfdx/core/linalg/amg_transfer_path_plan.h"

namespace cfdx::core::detail {

// Experimental proof for explicit symmetric damped-Jacobi Galerkin data.
// The budget is an exact-arithmetic zero-initial-correction PCG bound,
// not a substitute for the real FP64 original residual. Failed proof
// leaves the published graph rejection in force.
class AMGReuseBudgetProof {
    using W=long double;
    static constexpr W inf=std::numeric_limits<W>::infinity();
    static W up(W v) {return std::nextafter(v,inf);}
    static W down(W v) {return std::nextafter(v,-inf);}
    std::vector<AMGTransferPathPlan> plans_;
    std::vector<W> column_abs_;
public:
    struct Result {std::size_t steps; W kappa_upper; W residual_upper;};

    template<class ActiveLevels>
    bool prepare(const ActiveLevels& active)
    {
        plans_.clear();
        if (active.size()<2 || active.size()>8) return false;
        plans_.resize(active.size()-1);
        for (std::size_t j=0;j<plans_.size();++j)
            if (!plans_[j].prepare(active[j].A,active[j].prolongation,
                                   active[j+1].A.n_rows())) {
                plans_.clear();
                return false;
            }
        return true;
    }

    template<class RefreshedLevels,class ActiveLevels>
    std::optional<Result> check(const RefreshedLevels& next,const ActiveLevels& active,
        double damping,std::size_t real_budget,double real_tol)
    {
        if (plans_.empty() || plans_.size()+1!=next.size() ||
            next.size()!=active.size() || real_budget==0 || real_budget>100000 ||
            !(std::isfinite(real_tol) && real_tol>0 && real_tol<1))
            return std::nullopt;
        W blo=1,bhi=1,cond_a=0;
        for (std::size_t level=plans_.size();level-- >0;) {
            const auto& a=next[level].A;
            const auto& p=active[level].prolongation;
            const auto& c=next[level+1].A;
            // Prepare witnessed rank via exact coarse injection rows; the
            // sparse transfer plan is fixed and its structural contract
            // includes exact symmetry and stable anchored weights.
            const auto path=plans_[level].compare(a,damping);
            if (!path || !(path->operator_eigenvalue_lower>0)) return std::nullopt;
            const W eps=epsilon_forward_upper(a,p,c,path->operator_eigenvalue_lower);
            if (!(eps<1 && eps>=0)) return std::nullopt;
            // The coarse sign and bound follow by Löwner comparison;
            // current ideal Galerkin coarse A^g has lambda_min>=lambda_min(A).
            const W theta_lo=down(blo/up(1+eps));
            const W theta_hi=up(bhi/down(1-eps));
            blo=down(theta_lo*down(1-path->two_grid_error_upper));
            bhi=std::max<W>(1,theta_hi);
            if (level==0)
                cond_a=up(path->operator_eigenvalue_upper/path->operator_eigenvalue_lower);
        }
        if (!(blo>0) || !std::isfinite(bhi) || !(cond_a>=1))
            return std::nullopt;
        const W kappa=up(bhi/blo);
        const W root=up(std::sqrt(kappa));
        const W rate=up(up(root-1)/down(root+1));
        if (!(rate>=0 && rate<1) || !std::isfinite(root)) return std::nullopt;
        W error=up(2*up(std::sqrt(cond_a)));
        for(std::size_t steps=1;steps<=real_budget;++steps) {
            error=up(error*rate);
            if (error<=real_tol) return Result{steps,kappa,error};
        }
        return std::nullopt;
    }

private:
    template<class TransferRows>
    W epsilon_forward_upper(const SparseMatrix& a,const TransferRows& p,
                            const SparseMatrix& c,W lambda_min)
    {
        const auto n=a.n_rows(),nc=c.n_rows();
        if (n>256 || nc==0 || nc>=n || c.n_cols()!=nc || !c.is_consistent())
            return inf;
        constexpr double low=0x1p-100,high=0x1p100;
        const auto normal_enough=[](double x) {
            const double s=std::abs(x);
            return x==0.0 || (s>=low && s<=high);
        };
        column_abs_.assign(nc,0);
        W a_inf=0,p_inf=0;
        for (std::size_t i=0;i<n;++i) {
            W row_a=0,row_p=0;
            for (auto k=a.row_offsets_data()[i];k<a.row_offsets_data()[i+1];++k) {
                const double x=a.values_data()[k];
                if (!normal_enough(x)) return inf;
                row_a=up(row_a+std::abs(static_cast<W>(x)));
            }
            for (const auto& [j,w]:p[i]) {
                if (j>=nc || !normal_enough(w)) return inf;
                const W term=std::abs(static_cast<W>(w));
                row_p=up(row_p+term);
                column_abs_[j]=up(column_abs_[j]+term);
            }
            a_inf=std::max(a_inf,row_a);
            p_inf=std::max(p_inf,row_p);
        }
        // The current producer is the two marker-based dot products in
        // GalerkinCSRProduct followed by paired averaging and pruning.
        // Certify only the exact symmetric stored result.
        for (std::size_t i=0;i<nc;++i)
            for (auto k=c.row_offsets_data()[i];k<c.row_offsets_data()[i+1];++k)
                if (c(c.columns_data()[k],i)!=c.values_data()[k]) return inf;
        // An input admitted above is a multiple of 2^-152 and at most
        // 2^100. Three factors and at most n sums per dot keep every
        // nonzero binary intermediate normal, even after cancellation.
        // Thus the standard gamma bound applies (two dots, at most
        // 2n operations each, plus paired average). |P|^T |A| |P| is
        // symmetric. The max absolute row sum is bounded by the product
        // of the three induced norms; explicit known prune adds nc*1e-30.
        constexpr W u=std::numeric_limits<double>::epsilon()*0.5L;
        const W x=up(static_cast<W>(4*n+2)*u);
        if (!(x<1)) return inf;
        const W gamma=up(x/down(1-x));
        const W pt_inf=*std::max_element(column_abs_.begin(),column_abs_.end());
        const W rounding=up(up(up(gamma*a_inf)*p_inf)*pt_inf);
        const W pruning=up(static_cast<W>(nc)*static_cast<W>(1e-30));
        return up(up(rounding+pruning)/lambda_min);
    }

};
} // namespace cfdx::core::detail
