#pragma once

#include "cfdx/core/linalg/sparse_matrix.h"
#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <optional>
#include <queue>
#include <functional>
#include <utility>
#include <vector>

namespace cfdx::core::detail {

// Bounds for the existing transfer's approximation and symmetric
// damped-Jacobi TWO-grid error with an exact Galerkin coarse solve.
// Multilevel acceptance additionally audits every stored coarse matrix.
struct AMGTransferPathCertificate {
    long double approximation_upper;
    long double omitted_negative_mass_upper;
    long double smoother_eigenvalue_upper;
    long double two_grid_error_upper;
    long double operator_eigenvalue_lower;
    long double operator_eigenvalue_upper;
};

// Frozen path witnesses for a single already-built transfer P. Candidate
// numeric updates need only validate the fixed graph, recompute resistances,
// and charge the precomputed paths. This plan cannot authorize reuse: its
// bound is for ideal exact-coarse damped-Jacobi two-grid, not arbitrary AMG.
class AMGTransferPathPlan {
    using W=long double;
    static constexpr W inf=std::numeric_limits<W>::infinity();
    static constexpr auto missing=std::numeric_limits<std::size_t>::max();
    struct Edge {std::size_t csr,anchor;};
    struct Term {W weight; std::vector<std::size_t> route;};
    struct Link {std::size_t node,edge;};
    using U=SparseMatrix::Index;
    static W up(W v) {return std::nextafter(v,inf);}
    static W down(W v) {return std::nextafter(v,-inf);}
    static bool supported()
    {
#ifdef __FAST_MATH__
        return false;
#endif
        return std::numeric_limits<W>::is_iec559 &&
               std::numeric_limits<W>::digits>std::numeric_limits<double>::digits &&
               std::fegetround()==FE_TONEAREST;
    }

public:
    template<class TransferRows>
    bool prepare(const SparseMatrix& a,const TransferRows& p,std::size_t n_coarse)
    {
        ready_=false;
        const auto n=a.n_rows();
        if (!supported() || n<2 || n>256 || a.n_cols()!=n || !a.is_consistent() ||
            p.size()!=n || n_coarse==0 || n_coarse>=n)
            return false;
        rows_.assign(a.row_offsets_data(),a.row_offsets_data()+n+1);
        cols_.assign(a.columns_data(),a.columns_data()+a.nnz());
        reverse_.assign(a.nnz(),missing);
        negative_.assign(a.nnz(),false);
        marg_.resize(n);
        diag_.resize(n);
        laplace_.clear();
        ground_.assign(n,{});
        terms_.assign(n,{});
        total_.resize(n);
        std::vector<std::vector<Link>> graph(n+1);
        std::vector<W> abs_rows(n,W{});
        const auto* v=a.values_data();
        const auto insert=[&](std::size_t i,std::size_t j,std::size_t k,std::size_t anchor) {
            const auto idx=laplace_.size();
            laplace_.push_back({k,anchor});
            graph[i].push_back({j,idx});graph[j].push_back({i,idx});
        };
        for (std::size_t i=0;i<n;++i) {
            W lower=0;
            bool diag=false;
            for (std::size_t k=rows_[i];k<rows_[i+1];++k) {
                const auto j=cols_[k];
                const W x=v[k];
                if (j>=n || !std::isfinite(x)) return false;
                if (j==i) {
                    if (!(x>0)) return false;
                    diag=true;
                } else {
                    if (x>0) return false;
                    const auto* begin=cols_.data()+rows_[j];
                    const auto* end=cols_.data()+rows_[j+1];
                    const auto* r=std::lower_bound(begin,end,i);
                    if (r==end || *r!=i || v[r-cols_.data()]!=x) return false;
                    reverse_[k]=static_cast<std::size_t>(r-cols_.data());
                    negative_[k]=x<0;
                    if (j>i && x<0) insert(i,j,k,missing);
                }
                if (x!=0) {
                    lower=down(lower+x);
                    abs_rows[i]=up(abs_rows[i]+std::abs(x));
                }
            }
            if (!diag || !std::isfinite(abs_rows[i])) return false;
            marg_[i]=lower;
            // Keep stable anchor topology across floating row cancellations;
            // discarding extra positive mass can only weaken the certificate.
            if (lower>up(8*std::numeric_limits<double>::epsilon()*abs_rows[i]))
                insert(i,n,missing,i);
        }
        if (graph[n].empty()) return false;
        resistance_.resize(laplace_.size());
        load_.resize(laplace_.size());
        if (!set_resistances(v)) return false;
        std::vector<std::size_t> injection(n_coarse,missing);
        for (std::size_t i=0;i<n;++i) {
            const auto& transfer=p[i];
            if (transfer.empty()) return false;
            std::size_t prev=missing;
            for (const auto& [j,w]:transfer) {
                if (j>=n_coarse || !std::isfinite(w) || (prev!=missing && j<=prev))
                    return false;
                prev=j;
            }
            if (transfer.size()==1 && transfer.front().second==1.0 &&
                injection[transfer.front().first]==missing)
                injection[transfer.front().first]=i;
        }
        for (const auto i:injection) if(i==missing) return false;

        std::vector<W> cost(n+1,inf);
        std::vector<std::size_t> parent(n+1,missing),last(n+1,missing);
        const auto walk=[&](std::size_t start) {
            std::fill(cost.begin(),cost.end(),inf);
            std::fill(parent.begin(),parent.end(),missing);
            std::fill(last.begin(),last.end(),missing);
            using Visit=std::pair<W,std::size_t>;
            std::priority_queue<Visit,std::vector<Visit>,std::greater<Visit>> todo;
            cost[start]=0;
            todo.emplace(0,start);
            while (!todo.empty()) {
                const auto [v0,i]=todo.top();todo.pop();
                if (v0!=cost[i]) continue;
                for (const auto& next:graph[i]) {
                    const W test=up(v0+resistance_[next.edge]);
                    if (test<cost[next.node]) {
                        cost[next.node]=test;parent[next.node]=i;last[next.node]=next.edge;
                        todo.emplace(test,next.node);
                    }
                }
            }
        };
        const auto extract=[&](std::size_t start,std::size_t end,
                               std::vector<std::size_t>& path) {
            while (end!=start) {
                if (path.size()>=n || last[end]==missing || parent[end]==missing)
                    return false;
                path.push_back(last[end]);end=parent[end];
            }
            return true;
        };
        walk(n);
        for (std::size_t i=0;i<n;++i)
            if (!extract(n,i,ground_[i])) return false;
        for (std::size_t i=0;i<n;++i) {
            walk(i);
            W lo=0,hi=0,total=0;
            for (const auto& [j,raw]:p[i]) {
                const W w=raw;
                if (w==0) continue;
                lo=down(lo+w);hi=up(hi+w);total=up(total+std::abs(w));
                if (injection[j]!=i) {
                    terms_[i].push_back({std::abs(w),{}});
                    if (!extract(i,injection[j],terms_[i].back().route)) return false;
                }
            }
            const W defect=std::max(up(1-lo),up(hi-1));
            total_[i]=up(total+defect);
            if (!std::isfinite(total_[i])) return false;
            if (defect>0) terms_[i].push_back({defect,ground_[i]});
        }
        ready_=true;
        return true;
    }

    std::optional<AMGTransferPathCertificate> compare(const SparseMatrix& a,double damping)
    {
        if (!ready_ || !supported() || !(damping>0.0) || !std::isfinite(damping) ||
            a.n_rows()!=marg_.size() || a.n_cols()!=marg_.size() ||
            a.nnz()!=cols_.size() || !a.is_consistent() ||
            !std::equal(rows_.begin(),rows_.end(),a.row_offsets_data()) ||
            !std::equal(cols_.begin(),cols_.end(),a.columns_data()))
            return std::nullopt;
        const auto* v=a.values_data();
        const auto n=a.n_rows();
        W lambda=0,raw_upper=0;
        for (std::size_t i=0;i<n;++i) {
            diag_[i]=0;marg_[i]=0;
            W abs_row=0;
            for (std::size_t k=rows_[i];k<rows_[i+1];++k) {
                const W x=v[k];
                if (!std::isfinite(x)) return std::nullopt;
                if (cols_[k]==i) {
                    if (!(x>0)) return std::nullopt;
                    diag_[i]=x;
                } else if (x>0 || (x<0)!=negative_[k] || v[reverse_[k]]!=x)
                    return std::nullopt;
                if (x!=0) {
                    marg_[i]=down(marg_[i]+x);
                    abs_row=up(abs_row+std::abs(x));
                }
            }
            if (!(diag_[i]>0) || !std::isfinite(abs_row)) return std::nullopt;
            lambda=std::max(lambda,up(abs_row/diag_[i]));
            raw_upper=std::max(raw_upper,abs_row);
        }
        if (!set_resistances(v)) return std::nullopt;
        const auto length=[&](const std::vector<std::size_t>& route) {
            W r=0;
            for (const auto e:route) r=up(r+resistance_[e]);
            return r;
        };
        W omitted=0,ground_trace=0;
        for (std::size_t i=0;i<n;++i) {
            const W r=length(ground_[i]);
            ground_trace=up(ground_trace+r);
            if (marg_[i]<0) omitted=up(omitted+up(-marg_[i]*r));
        }
        const W margin=down(1-omitted);
        if (!(margin>0)) return std::nullopt;
        std::fill(load_.begin(),load_.end(),W{});
        for (std::size_t i=0;i<n;++i) {
            const W source=up(diag_[i]*total_[i]);
            for (const auto& term:terms_[i]) {
                const W extra=up(up(source*term.weight)*length(term.route));
                for (const auto e:term.route) load_[e]=up(load_[e]+extra);
            }
        }
        const W C=up(*std::max_element(load_.begin(),load_.end())/margin);
        const W w=damping;
        const W beta=down(w*down(2-up(w*lambda)));
        if (!std::isfinite(C) || !std::isfinite(beta) || !(beta>0) || !(C>=beta))
            return std::nullopt;
        const W tau=up(1-down(beta/C));
        if (!(tau>=0 && tau<1)) return std::nullopt;
        const W raw_lower=down(margin/ground_trace);
        if (!(raw_lower>0) || !std::isfinite(raw_upper)) return std::nullopt;
        return AMGTransferPathCertificate{C,omitted,lambda,tau,raw_lower,raw_upper};
    }

private:
    bool set_resistances(const double* v) {
        for (std::size_t e=0;e<laplace_.size();++e) {
            const auto& edge=laplace_[e];
            const W w=edge.anchor==missing ? -static_cast<W>(v[edge.csr]) : marg_[edge.anchor];
            if (!(w>0) || !std::isfinite(w)) return false;
            resistance_[e]=up(1/w);
            if (!(resistance_[e]>0) || !std::isfinite(resistance_[e])) return false;
        }
        return true;
    }
    bool ready_=false;
    std::vector<U> rows_,cols_;
    std::vector<std::size_t> reverse_;
    std::vector<bool> negative_;
    std::vector<W> diag_,marg_,total_,resistance_,load_;
    std::vector<Edge> laplace_;
    std::vector<std::vector<std::size_t>> ground_;
    std::vector<std::vector<Term>> terms_;
};
} // namespace cfdx::core::detail
