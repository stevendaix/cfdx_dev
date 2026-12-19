#pragma once

// Experimental serial direct backend for the auxiliary PCD Kp only.
// The static fast path is attempted first. Unsafe pivots use the separate
// rectangular-front path, not an external package or a different solver.
#include "cfdx/core/linalg/solver_status.h"
#include "cfdx/core/linalg/sparse_matrix.h"
#include <algorithm>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>
#if defined(__SSE2__)
#include <xmmintrin.h>
#endif

namespace cfdx::core {
namespace native_multifrontal_detail {
using Vec=std::vector<double>;
using Index=std::size_t;
inline constexpr Index no_index=std::numeric_limits<Index>::max();
struct Entry {Index id;double a;};
struct Step {Index r,c;double d;std::vector<Entry> l,u;};
struct CSR {Index n=0;std::vector<Index> rows,cols;Vec v;};

struct PanelPlan {
    struct Insert {Index coeff, row,col;};
    struct Node {
        Index begin,pivots,parent=no_index;
        std::vector<Index> ids,scatter;
        std::vector<Insert> input;
    };
    Index n;
    std::vector<Index> rp,ci,order;
    std::vector<Node> nodes;
    size_t graph_fill=0,multiblock=0,max_front=0,max_panel=0;
    PanelPlan(const CSR& a,std::vector<Index> o,Index max_pivots):n(a.n),rp(a.rows),ci(a.cols),order(std::move(o)){
        if(n<1||n>25000||rp.size()!=size_t(n)+1||rp.front()!=0||rp.back()!=ci.size()||
           a.v.size()!=ci.size()||max_pivots<1||max_pivots>64||order.size()!=size_t(n))
            throw std::invalid_argument("CSR shape");
        std::vector<Index> pos(n,no_index);
        for(Index p=0;p<n;++p){
            Index id=order[p];
            if(id>=n||pos[id]!=no_index)throw std::invalid_argument("permutation");
            pos[id]=p;
        }

        std::vector<std::vector<Index>> pattern(n);

            // Each lower-neighbor list is the upper triangle of the
            // symmetrized structural envelope, ignoring coefficient values.
            std::vector<std::vector<Index>> earlier(n);
            for(Index i=0;i<n;++i){
                if(rp[i+1]<rp[i]||rp[i+1]>ci.size())throw std::invalid_argument("CSR offset");
                Index prev=no_index;
                for(Index p=rp[i];p<rp[i+1];++p){
                    Index j=ci[p];
                    if((prev!=no_index&&j<=prev)||j>=n)throw std::invalid_argument("CSR column");
                    prev=j;
                    if(i!=j)earlier[std::max(pos[i],pos[j])].push_back(std::min(pos[i],pos[j]));
                }
            }
            for(auto& row:earlier){
                std::sort(row.begin(),row.end());
                row.erase(std::unique(row.begin(),row.end()),row.end());
            }
            std::vector<Index> parent(n,no_index),chain(n,no_index),visited(n,no_index);
            // The first newly reached higher vertex is the parent. Path
            // compression here is transient and is not used as the tree.
            for(Index k=0;k<n;++k)for(Index i:earlier[k]){
                while(i!=no_index&&i<k){
                    const Index next=chain[i];chain[i]=k;
                    if(next==no_index)parent[i]=k;
                    i=next;
                }
            }
            // Enumerate each column pattern directly by walking from
            // original neighbors to their ancestors, one visit per k.
            for(Index k=0;k<n;++k){
                visited[k]=k;
                for(Index i:earlier[k])while(visited[i]!=k){
                    if(i>=k)throw std::logic_error("symbolic reach order");
                    visited[i]=k;pattern[i].push_back(k);
                    if(++graph_fill>4000000)throw std::length_error("symbolic fill cap");
                    i=parent[i];
                    if(i==no_index)throw std::logic_error("symbolic reach parent");
                }
            }
        std::vector<Index> home(n,no_index);
        for(Index k=0;k<n;){
            Index e=k+1;
            while(e<n&&e-k<max_pivots&&!pattern[e-1].empty()&&pattern[e-1].front()==e&&
                  pattern[e-1].size()==pattern[e].size()+1&&
                  std::equal(pattern[e-1].begin()+1,pattern[e-1].end(),pattern[e].begin()))++e;
            Node node{k,e-k,no_index,{},{},{}};
            for(Index p=k;p<e;++p){home[p]=nodes.size();node.ids.push_back(p);}
            node.ids.insert(node.ids.end(),pattern[e-1].begin(),pattern[e-1].end());
            if(node.ids.size()>2048)throw std::length_error("front dimension cap");
            max_front=std::max(max_front,node.ids.size());
            max_panel=std::max(max_panel,size_t(e-k));multiblock+=(e-k>1);
            nodes.push_back(std::move(node));k=e;
        }
        auto local=[](const Node& n,Index id){
            auto it=std::lower_bound(n.ids.begin(),n.ids.end(),id);
            if(it==n.ids.end()||*it!=id)throw std::logic_error("symbolic map");
            return static_cast<Index>(it-n.ids.begin());
        };
        for(auto& nd:nodes) if(nd.ids.size()>size_t(nd.pivots)){
            nd.parent=home[nd.ids[nd.pivots]];
            const auto& parent=nodes[nd.parent];
            for(size_t i=nd.pivots;i<nd.ids.size();++i)nd.scatter.push_back(local(parent,nd.ids[i]));
        }
        for(Index i=0;i<n;++i)for(Index p=rp[i];p<rp[i+1];++p){
            const Index r=pos[i],c=pos[ci[p]];
            auto& nd=nodes[home[std::min(r,c)]];
            nd.input.push_back({p,local(nd,r),local(nd,c)});
        }
    }
};

struct PanelNumeric {
    Index n;
    std::vector<Step> steps;
    size_t peak_front_payload=0,entries=0,rank_k=0,flops_schur=0;
    PanelNumeric(const CSR& a,const PanelPlan& s,bool blocked,size_t max_bytes=128u<<20):n(a.n) {
        if(n!=s.n||a.rows!=s.rp||a.cols!=s.ci||a.v.size()!=s.ci.size())
            throw std::invalid_argument("symbolic pattern differs");
        std::vector<Vec> fronts(s.nodes.size());
        size_t front_live=0,factor_payload=0;
        auto create=[&](size_t k)->Vec&{
            auto& f=fronts[k];const auto& nd=s.nodes[k];const size_t m=nd.ids.size();
            if(f.empty()){
                const size_t bytes=m*m*sizeof(double);
                if(bytes>max_bytes||front_live+factor_payload>max_bytes-bytes)throw std::length_error("front cap");
                front_live+=bytes;peak_front_payload=std::max(peak_front_payload,front_live);
                f.assign(m*m,0.0);
                for(const auto& p:nd.input){
                    const double v=a.v[p.coeff];
                    if(!std::isfinite(v))throw std::invalid_argument("nonfinite coefficient");
                    f[size_t(p.row)*m+p.col]=v;
                }
            }
            return f;
        };
        for(size_t fidx=0;fidx<s.nodes.size();++fidx){
            const auto& cfg=s.nodes[fidx];
            const size_t m=cfg.ids.size(),b=cfg.pivots;
            auto& f=create(fidx);
            auto at=[&](size_t i,size_t j)->double&{return f[i*m+j];};
            for(size_t k=0;k<b;++k){
                const double pivot=at(k,k);
                double max_col=0;
                for(size_t i=k;i<m;++i)max_col=std::max(max_col,std::abs(at(i,k)));
                if(!std::isfinite(pivot)||!std::isfinite(max_col)||pivot==0||std::abs(pivot)/max_col<.1)
                    throw std::domain_error("pivot needs postponement");
                const Index global=s.order[cfg.ids[k]];
                Step q{global,global,pivot,{},{}};
                for(size_t i=k+1;i<m;++i){
                    double a21=at(i,k)/pivot;
                    if(!std::isfinite(a21))throw std::overflow_error("front multiplier");
                    at(i,k)=a21;
                    if(a21!=0)q.l.push_back({s.order[cfg.ids[i]],a21});
                    const size_t bound=(blocked&&i>=b)?b:m;
                    for(size_t j=k+1;j<bound;++j)at(i,j)-=a21*at(k,j);
                }
                for(size_t j=k+1;j<m;++j)if(at(k,j)!=0)q.u.push_back({s.order[cfg.ids[j]],at(k,j)});
                const size_t add=sizeof(Step)+(q.u.capacity()+q.l.capacity())*sizeof(Entry);
                if(add>max_bytes||front_live+factor_payload>max_bytes-add)throw std::length_error("factor cap");
                factor_payload+=add;entries+=q.l.size()+q.u.size()+1;
                steps.push_back(std::move(q));
            }
            // Row-major rank-b update, independent implementation, no external BLAS.
            // Per-coefficient subtraction order is unchanged versus the scalar panel.
            if(blocked){
                rank_k+=(b>1&&m>b);flops_schur+=2*(m-b)*(m-b)*b;
                for(size_t i=b;i<m;++i)for(size_t k=0;k<b;++k){
                    const double l=at(i,k);
                    for(size_t j=b;j<m;++j)at(i,j)-=l*at(k,j);
                }
            }
            if(!std::all_of(f.begin(),f.end(),[](double x){return std::isfinite(x);}))
                throw std::overflow_error("nonfinite front");
            if(cfg.parent!=no_index){
                auto& parent=create(cfg.parent);
                const size_t dim=s.nodes[cfg.parent].ids.size();
                for(size_t i=b;i<m;++i)for(size_t j=b;j<m;++j)
                    parent[size_t(cfg.scatter[i-b])*dim+cfg.scatter[j-b]]+=at(i,j);
            }
            std::vector<double>().swap(f);
            front_live-=m*m*sizeof(double);
        }
        if(steps.size()!=size_t(n)||front_live)throw std::logic_error("unassembled front");
    }
    Vec solve(Vec b,bool transpose) const {
        if(b.size()!=size_t(n)) throw std::invalid_argument("RHS size");
        Vec x(n);
        if(!transpose){
            for(const auto& p:steps)
                for(const auto& l:p.l) b[l.id]-=l.a*b[p.r];
            for(auto it=steps.rbegin();it!=steps.rend();++it) {
                double rhs=b[it->r];
                for(const auto& u:it->u) rhs-=u.a*x[u.id];
                x[it->c]=rhs/it->d;
            }
        } else {
            for(const auto& p:steps) {
                b[p.c]/=p.d;
                for(const auto& u:p.u) b[u.id]-=u.a*b[p.c];
            }
            for(auto it=steps.rbegin();it!=steps.rend();++it) {
                double rhs=b[it->c];
                for(const auto& l:it->l) rhs-=l.a*x[l.id];
                x[it->r]=rhs;
            }
        }
        if(!std::all_of(x.begin(),x.end(),[](double v){return std::isfinite(v);}))
            throw std::overflow_error("nonfinite solution");
        return x;
    }
};
struct DelayedNumeric {
    struct Update{
        std::vector<Index> rows,cols,eligible_rows,eligible_cols;
        Vec value;
    };
    Index n;
    std::vector<Step> steps;
    size_t entries=0,transfers=0,asymmetric_transfers=0,pivot_swaps=0,peak_front_bytes=0,max_front=0;
    explicit DelayedNumeric(const CSR& a,const PanelPlan& s,size_t limit=128u<<20):n(a.n){
        if(n!=s.n||a.rows!=s.rp||a.cols!=s.ci||a.v.size()!=s.ci.size())
            throw std::invalid_argument("symbolic pattern differs");
        std::vector<std::vector<Update>> pending(s.nodes.size());
        std::vector<bool> used_row(n,false),used_col(n,false);
        size_t active=0,factor_bytes=0;
        auto account=[&](size_t add){
            if(add>limit||active+factor_bytes>limit-add)throw std::length_error("dynamic-front payload budget");
        };
        auto merge=[](auto& v){
            std::sort(v.begin(),v.end());
            v.erase(std::unique(v.begin(),v.end()),v.end());
        };
        auto locate=[](const auto& v,Index id){
            auto it=std::lower_bound(v.begin(),v.end(),id);
            if(it==v.end()||*it!=id)throw std::logic_error("dynamic front scatter");
            return size_t(it-v.begin());
        };
        for(size_t h=0;h<s.nodes.size();++h){
            const auto& nd=s.nodes[h];
            auto& in=pending[h];
            std::vector<Index> r=nd.ids,c=nd.ids;
            std::vector<Index> R(r.begin(),r.begin()+static_cast<std::ptrdiff_t>(nd.pivots)),Q=R;
            for(const auto& ch:in){
                r.insert(r.end(),ch.rows.begin(),ch.rows.end());
                c.insert(c.end(),ch.cols.begin(),ch.cols.end());
                R.insert(R.end(),ch.eligible_rows.begin(),ch.eligible_rows.end());
                Q.insert(Q.end(),ch.eligible_cols.begin(),ch.eligible_cols.end());
            }
            merge(r);merge(c);
            const size_t nr=r.size(),nc=c.size();
            if(nr>2048||nc>2048)throw std::length_error("dynamic front shape budget");
            max_front=std::max(max_front,std::max(nr,nc));
            const size_t front_bytes=nr*nc*sizeof(double);
            account(front_bytes);active+=front_bytes;peak_front_bytes=std::max(peak_front_bytes,active);
            Vec f(nr*nc);
            auto at=[&](size_t i,size_t j)->double&{return f[i*nc+j];};
            std::vector<bool> ownr(nr,false),ownc(nc,false),done_r(nr,false),done_c(nc,false);
            for(Index i:R){
                const auto k=locate(r,i);
                if(ownr[k]||used_row[i])throw std::logic_error("duplicate eligible row");
                ownr[k]=true;
            }
            for(Index j:Q){
                const auto k=locate(c,j);
                if(ownc[k]||used_col[j])throw std::logic_error("duplicate eligible column");
                ownc[k]=true;
            }
            if(R.size()!=Q.size())throw std::logic_error("unbalanced eligible set");
            merge(Q);
            for(const auto& nz:nd.input){
                const double val=a.v[nz.coeff];
                if(!std::isfinite(val))throw std::invalid_argument("nonfinite coefficient");
                at(locate(r,nd.ids[nz.row]),locate(c,nd.ids[nz.col]))=val;
            }
            for(const auto& child:in){
                std::vector<size_t> lr,lc;
                for(auto i:child.rows)lr.push_back(locate(r,i));
                for(auto j:child.cols)lc.push_back(locate(c,j));
                for(size_t i=0;i<lr.size();++i)for(size_t j=0;j<lc.size();++j){
                    auto& x=at(lr[i],lc[j]);x+=child.value[i*lc.size()+j];
                    if(!std::isfinite(x))throw std::overflow_error("front scatter");
                }
                active-=sizeof(double)*child.value.size();
            }
            std::vector<Update>().swap(in);
            for(Index col:Q){
                const size_t j=locate(c,col);
                double maxall=0,maxcandidate=0;
                size_t p=nr,diagonal=nr;
                for(size_t i=0;i<nr;++i)if(!done_r[i]){
                    const double v=std::abs(at(i,j));
                    maxall=std::max(maxall,v);
                    if(ownr[i]){
                        if(v>maxcandidate){maxcandidate=v;p=i;}
                        if(r[i]==col)diagonal=i;
                    }
                }
                // Compare without a floor that can vanish on subnormals:
                // the maximum is a divisor, and the ratio is <= 1.
                if(p==nr||maxall==0||maxcandidate/maxall<0.1)continue;
                if(diagonal!=nr&&std::abs(at(diagonal,j))/maxall>=0.1)p=diagonal;
                const Index rid=r[p],cid=c[j];
                if(used_row[rid]||used_col[cid])throw std::logic_error("pivot reused");
                const double d=at(p,j);
                Step q{s.order[rid],s.order[cid],d,{},{}};
                for(size_t k=0;k<nc;++k)if(k!=j&&!done_c[k]&&at(p,k)!=0)q.u.push_back({s.order[c[k]],at(p,k)});
                for(size_t i=0;i<nr;++i)if(i!=p&&!done_r[i]&&at(i,j)!=0){
                    const double l=at(i,j)/d;
                    if(!std::isfinite(l))throw std::overflow_error("pivot multiplier");
                    q.l.push_back({s.order[r[i]],l});
                    for(size_t k=0;k<nc;++k)if(k!=j&&!done_c[k]){
                        auto& v=at(i,k);v-=l*at(p,k);
                        if(!std::isfinite(v))throw std::overflow_error("pivot update");
                    }
                }
                const size_t add=sizeof(Step)+(q.u.capacity()+q.l.capacity())*sizeof(Entry);
                account(add);factor_bytes+=add;entries+=q.l.size()+q.u.size()+1;
                steps.push_back(std::move(q));pivot_swaps+=(rid!=cid);
                used_row[rid]=true;used_col[cid]=true;
                done_r[p]=true;done_c[j]=true;
            }
            Update child;
            std::vector<size_t> take_r,take_c;
            for(size_t i=0;i<nr;++i)if(!done_r[i]){
                take_r.push_back(i);child.rows.push_back(r[i]);if(ownr[i])child.eligible_rows.push_back(r[i]);
            }
            for(size_t j=0;j<nc;++j)if(!done_c[j]){
                take_c.push_back(j);child.cols.push_back(c[j]);if(ownc[j])child.eligible_cols.push_back(c[j]);
            }
            if(child.eligible_rows.size()!=child.eligible_cols.size())throw std::logic_error("unbalanced delay");
            if(nd.parent==no_index){
                if(!take_r.empty()||!take_c.empty())throw std::domain_error("root has no acceptable pivot");
            }else{
                if(nd.parent<=h)throw std::logic_error("invalid front tree");
                transfers+=child.eligible_cols.size();
                if(child.eligible_rows!=child.eligible_cols)++asymmetric_transfers;
                const size_t bytes=take_r.size()*take_c.size()*sizeof(double);
                account(bytes);active+=bytes;peak_front_bytes=std::max(peak_front_bytes,active);
                child.value.reserve(take_r.size()*take_c.size());
                for(size_t i:take_r)for(size_t j:take_c)child.value.push_back(at(i,j));
                pending[nd.parent].push_back(std::move(child));
            }
            active-=front_bytes;
        }
        if(steps.size()!=size_t(n)||active)throw std::logic_error("incomplete dynamic factor");
    }
    Vec solve(Vec b,bool transpose) const {
        if(b.size()!=size_t(n)) throw std::invalid_argument("RHS size");
        Vec x(n);
        if(!transpose){
            for(const auto& p:steps)
                for(const auto& l:p.l) b[l.id]-=l.a*b[p.r];
            for(auto it=steps.rbegin();it!=steps.rend();++it) {
                double rhs=b[it->r];
                for(const auto& u:it->u) rhs-=u.a*x[u.id];
                x[it->c]=rhs/it->d;
            }
        } else {
            for(const auto& p:steps) {
                b[p.c]/=p.d;
                for(const auto& u:p.u) b[u.id]-=u.a*b[p.c];
            }
            for(auto it=steps.rbegin();it!=steps.rend();++it) {
                double rhs=b[it->c];
                for(const auto& l:it->l) rhs-=l.a*x[l.id];
                x[it->r]=rhs;
            }
        }
        if(!std::all_of(x.begin(),x.end(),[](double v){return std::isfinite(v);}))
            throw std::overflow_error("nonfinite solution");
        return x;
    }
};

// Scale-weighted strict diagonal dominance is a sufficient certificate
// for the exact system represented by FP64 A,b, not a condition estimator.
using Wide=long double;
inline constexpr Wide INF=std::numeric_limits<Wide>::infinity();
inline Wide up(Wide x){return std::nextafter(x,INF);}
inline Wide down(Wide x){return std::nextafter(x,-INF);}
inline bool fp_model(){
#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
    return false;
#endif
    if(!std::numeric_limits<double>::is_iec559||!std::numeric_limits<Wide>::is_iec559||
       std::numeric_limits<Wide>::digits<std::numeric_limits<double>::digits||std::fegetround()!=FE_TONEAREST)
        return false;
#if defined(__SSE2__)
    if(_mm_getcsr()&((1u<<6)|(1u<<15)))return false;
#endif
    volatile double tiny=std::numeric_limits<double>::denorm_min(),one=1.0;
    volatile Wide tiny_w=std::numeric_limits<Wide>::denorm_min(),one_w=1.0L;
    // Some x87 environments round arithmetic to 53 bits while the type
    // remains extended precision. Reject a mismatching evaluation precision.
    volatile Wide ulp=std::numeric_limits<Wide>::epsilon();
    volatile Wide probe=one_w+ulp;
    return tiny*one>0 && tiny_w*one_w>0 && probe==std::nextafter(Wide(1),INF);
}
struct Certification {
    bool proved=false;
    Wide bound=INF,min_margin=0,max_residual=INF;
    Wide residual_l2_upper=INF,rhs_l2_lower=0;
    bool nonzero_rhs=false;
};
inline Certification certify(const CSR& A,const Vec& b,const Vec& x,const Vec& w){
    const Index n=A.n;
    if(!fp_model()||n<1||A.rows.size()!=size_t(n)+1||A.cols.size()!=A.v.size()||
       A.rows.front()!=0||A.rows.back()!=A.v.size()||
       b.size()!=size_t(n)||x.size()!=size_t(n)||w.size()!=size_t(n))return {};
    Wide wmax=0,ratio=0,minmargin=INF,res=0,rsum=0,bsum=0;
    bool nonzero_rhs=false;
    for(Index i=0;i<n;++i){
        if(!std::isfinite(b[i])||!std::isfinite(x[i])||!std::isfinite(w[i])||w[i]<=0||
           A.rows[i+1]<A.rows[i]||A.rows[i+1]>A.v.size())return {};
        wmax=std::max(wmax,Wide(w[i]));
        if(b[i]!=0.0){
            nonzero_rhs=true;
            const Wide wv=b[i];
            bsum=std::max(Wide(0),down(bsum+std::max(Wide(0),down(wv*wv))));
        }
    }
    for(Index i=0;i<n;++i){
        Wide diag=0,off=0,l=Wide(b[i]),u=l;Index prev=no_index;
        for(Index p=A.rows[i];p<A.rows[i+1];++p){
            Index j=A.cols[p];double a=A.v[p];
            if((prev!=no_index&&j<=prev)||j>=n||!std::isfinite(a))return {};
            prev=j;
            if(a==0)continue;
            const Wide aw=std::abs(Wide(a))*Wide(w[j]);
            if(!std::isfinite(aw))return {};
            if(i==j)diag=down(aw);
            else off=up(off+up(aw));
            if(x[j]!=0){
                const Wide value=Wide(a)*Wide(x[j]);
                if(!std::isfinite(value))return {};
                l=down(l-up(value));u=up(u-down(value));
                if(!std::isfinite(l)||!std::isfinite(u))return {};
            }
        }
        // If r=b-A*x, the normalized error e/w is maximized at row k.
        // Triangle inequality at k gives |r_k| >= margin_k * max |e/w|.
        const Wide margin=down(diag-off);
        if(!std::isfinite(margin)||margin<=0)return {};
        const Wide row_res=std::max(std::abs(l),std::abs(u));
        res=std::max(res,row_res);minmargin=std::min(minmargin,margin);
        if(row_res!=0)rsum=up(rsum+up(row_res*row_res));
        ratio=std::max(ratio,up(row_res/margin));
    }
    const Wide bound=up(ratio*wmax);
    if(!std::isfinite(bound))return {};
    const Wide residual_l2_upper=rsum>0?up(std::sqrt(rsum)):Wide(0);
    const Wide rhs_l2_lower=std::max(Wide(0),down(std::sqrt(bsum)));
    if(!std::isfinite(residual_l2_upper)||!std::isfinite(bsum)||
       (nonzero_rhs&&!(rhs_l2_lower>0)))return {};
    return {true,bound,minmargin,res,residual_l2_upper,rhs_l2_lower,nonzero_rhs};
}

// A deterministic fill-reducing baseline for arbitrary CSR without mesh IDs.
// Limits still apply if ordering cannot keep the experiment reasonably sparse.
inline std::vector<Index> rcm_order(const CSR& A) {
    std::vector<std::vector<Index>> adj(A.n);
    for(Index i=0;i<A.n;++i)for(Index e=A.rows[i];e<A.rows[i+1];++e){
        const Index j=A.cols[e];if(i==j)continue;
        adj[i].push_back(j);adj[j].push_back(i);
    }
    for(auto& row:adj){
        std::sort(row.begin(),row.end());
        row.erase(std::unique(row.begin(),row.end()),row.end());
    }
    const auto less=[&](Index a,Index b){
        return adj[a].size()!=adj[b].size()?adj[a].size()<adj[b].size():a<b;
    };
    for(auto& row:adj)std::sort(row.begin(),row.end(),less);
    std::vector<Index> seeds(A.n),result;
    std::iota(seeds.begin(),seeds.end(),0);
    std::sort(seeds.begin(),seeds.end(),less);
    std::vector<bool> visited(A.n,false);
    result.reserve(A.n);
    for(Index seed:seeds)if(!visited[seed]){
        const auto first=result.size();
        visited[seed]=true;result.push_back(seed);
        for(std::size_t p=first;p<result.size();++p)for(Index v:adj[result[p]])if(!visited[v]){
            visited[v]=true;result.push_back(v);
        }
        std::reverse(result.begin()+static_cast<std::ptrdiff_t>(first),result.end());
    }
    return result;
}
inline constexpr Index small_exact_degree_max_rows=1024;
// Bounded dense-bit symbolic scratch only; no numeric coefficients are inspected.
inline std::vector<Index> small_exact_degree_order(const CSR& a) {
    if(a.n==0||a.n>small_exact_degree_max_rows)return {};
    const Index words=(a.n+63)/64;
    std::vector<std::uint64_t> rows(a.n*words);
    for(Index i=0;i<a.n;++i)
        for(Index e=a.rows[i];e<a.rows[i+1];++e){
            const auto j=a.cols[e];
            if(i!=j){rows[i*words+j/64]|=std::uint64_t(1)<<(j%64);
                     rows[j*words+i/64]|=std::uint64_t(1)<<(i%64);}
        }
    auto count=[](std::uint64_t x){
#if defined(__GNUC__) || defined(__clang__)
        return static_cast<Index>(__builtin_popcountll(x));
#else
        Index n=0;for(;x;x&=x-1)++n;return n;
#endif
    };
    auto lowest=[](std::uint64_t x){
#if defined(__GNUC__) || defined(__clang__)
        return static_cast<Index>(__builtin_ctzll(x));
#else
        Index n=0;for(;!(x&1);x>>=1)++n;return n;
#endif
    };
    std::vector<std::uint64_t> buckets(a.n*words);
    std::vector<Index> degree(a.n,0),out;
    out.reserve(a.n);
    auto insert=[&](Index d,Index i){buckets[d*words+i/64]|=std::uint64_t(1)<<(i%64);};
    auto erase=[&](Index d,Index i){buckets[d*words+i/64]&=~(std::uint64_t(1)<<(i%64));};
    for(Index i=0;i<a.n;++i){
        for(Index k=0;k<words;++k)degree[i]+=count(rows[i*words+k]);
        insert(degree[i],i);
    }
    Index work=0,dmin=0;
    const Index budget=std::min<Index>(2000000,64*a.cols.size()+a.n);
    while(out.size()<a.n){
        Index v=a.n;
        while(v==a.n&&dmin<a.n){
            for(Index w=0;w<words;++w)if(auto bits=buckets[dmin*words+w]){
                v=w*64+lowest(bits);break;
            }
            if(v==a.n)++dmin;
        }
        if(v==a.n)return {};
        if(dmin && words>(budget-work)/dmin)return {};
        work+=dmin*words;
        erase(dmin,v);out.push_back(v);
        auto* pivot=&rows[v*words];
        for(Index k=0;k<words;++k)for(auto bits=pivot[k];bits;bits&=bits-1){
            auto u=k*64+lowest(bits);
            auto* next=&rows[u*words]; Index added=0;
            for(Index w=0;w<words;++w){added+=count(pivot[w]&~next[w]);next[w]|=pivot[w];}
            next[u/64]&=~(std::uint64_t(1)<<(u%64));next[v/64]&=~(std::uint64_t(1)<<(v%64));
            const auto nd=degree[u]+added-2; // union adds self; remove self and the eliminated neighbor
            if(nd!=degree[u]){erase(degree[u],u);degree[u]=nd;insert(nd,u);dmin=std::min(dmin,nd);}
        }
    }
    return out;
}

}  // namespace native_multifrontal_detail

enum class NativeKpRefusal {
    NONE, INVALID_INPUT, FP_ENVIRONMENT, RESOURCE_LIMIT, UNSTABLE_PIVOT,
    NONFINITE_ARITHMETIC, FACTORIZATION_ERROR, UNCERTIFIED_FORWARD_ERROR,
    FORWARD_ERROR_BUDGET, CONSERVATIVE_RESIDUAL_BUDGET, RECOMPUTED_RESIDUAL_BUDGET
};

inline const char* to_string(NativeKpRefusal reason) noexcept {
    switch (reason) {
        case NativeKpRefusal::NONE: return "none";
        case NativeKpRefusal::INVALID_INPUT: return "invalid_input";
        case NativeKpRefusal::FP_ENVIRONMENT: return "fp_environment";
        case NativeKpRefusal::RESOURCE_LIMIT: return "resource_limit";
        case NativeKpRefusal::UNSTABLE_PIVOT: return "unstable_pivot";
        case NativeKpRefusal::NONFINITE_ARITHMETIC: return "nonfinite_arithmetic";
        case NativeKpRefusal::FACTORIZATION_ERROR: return "factorization_error";
        case NativeKpRefusal::UNCERTIFIED_FORWARD_ERROR: return "uncertified_forward_error";
        case NativeKpRefusal::FORWARD_ERROR_BUDGET: return "forward_error_budget";
        case NativeKpRefusal::CONSERVATIVE_RESIDUAL_BUDGET: return "conservative_residual_budget";
        case NativeKpRefusal::RECOMPUTED_RESIDUAL_BUDGET: return "recomputed_residual_budget";
    }
    return "unknown";
}

struct NativeKpDiagnostics {
    NativeKpRefusal refusal=NativeKpRefusal::NONE;
    long double forward_bound=std::numeric_limits<long double>::quiet_NaN();
    long double relative_residual_upper=std::numeric_limits<long double>::quiet_NaN();
    std::size_t front_double_payload_peak=0;
    double symbolic_us=0.0,numeric_us=0.0,witness_us=0.0,triangular_us=0.0,certificate_us=0.0;
    bool reused_symbolic=false,reused_numeric=false;
};

class NativeMultifrontalKp {
    using CSR=native_multifrontal_detail::CSR;
    using Vec=native_multifrontal_detail::Vec;
    using Plan=native_multifrontal_detail::PanelPlan;
    using StaticFactor=native_multifrontal_detail::PanelNumeric;
    using DynamicFactor=native_multifrontal_detail::DelayedNumeric;
    const bool small_minimum_degree_;
    CSR cached_;
    std::unique_ptr<Plan> plan_;
    std::unique_ptr<StaticFactor> static_;
    std::unique_ptr<DynamicFactor> dynamic_;
    Vec weights_;
    std::size_t symbolic_builds_=0,numeric_builds_=0;
    NativeKpDiagnostics diagnostics_;
    using Clock=std::chrono::steady_clock;
    static double elapsed_us(Clock::time_point start) noexcept {
        return std::chrono::duration<double,std::micro>(Clock::now()-start).count();
    }

    Vec apply(const Vec& rhs) const {
        return static_?static_->solve(rhs,false):dynamic_->solve(rhs,false);
    }

public:
    explicit NativeMultifrontalKp(bool small_minimum_degree=false) noexcept
        : small_minimum_degree_(small_minimum_degree) {}
    static constexpr std::size_t max_minimum_degree_rows =
        native_multifrontal_detail::small_exact_degree_max_rows;
    static constexpr std::size_t max_rows=25000;
    static constexpr std::size_t max_nnz=2000000;
    std::size_t symbolic_builds() const noexcept {return symbolic_builds_;}
    std::size_t numeric_builds() const noexcept {return numeric_builds_;}
    bool used_delayed_pivots() const noexcept {return bool(dynamic_);}
    const NativeKpDiagnostics& diagnostics() const noexcept {return diagnostics_;}

    SolverResult solve(const SparseMatrix& a,const Vector& b,Vector& x,double tolerance) {
        SolverResult status;
        diagnostics_={};
        const auto refuse=[&](NativeKpRefusal reason) {
            diagnostics_.refusal=reason;
            return status;
        };
        const auto n=a.n_rows(),nz=a.nnz();
        if(n>max_rows||nz>max_nnz||(small_minimum_degree_&&n>max_minimum_degree_rows)) return refuse(NativeKpRefusal::RESOURCE_LIMIT);
        if(n==0||a.n_cols()!=n||nz==0||
           b.size()!=n||x.size()!=n||!b.is_valid()||!a.is_consistent()||
           !std::isfinite(tolerance)||tolerance<=0.0)
            return refuse(NativeKpRefusal::INVALID_INPUT);
        if(!native_multifrontal_detail::fp_model())return refuse(NativeKpRefusal::FP_ENVIRONMENT);
        const auto* ap=a.row_offsets_data();
        const auto* ai=a.columns_data();
        const auto* av=a.values_data();
        const bool same_pattern=plan_&&cached_.rows.size()==n+1&&cached_.cols.size()==nz&&
            std::equal(cached_.rows.begin(),cached_.rows.end(),ap)&&
            std::equal(cached_.cols.begin(),cached_.cols.end(),ai);
        const bool same_matrix=same_pattern&&(static_||dynamic_)&&cached_.v.size()==nz&&
            std::memcmp(cached_.v.data(),av,nz*sizeof(double))==0;
        diagnostics_.reused_symbolic=same_pattern;
        diagnostics_.reused_numeric=same_matrix;
        try {
            if(!same_matrix){
                static_.reset();dynamic_.reset();weights_.clear();
                if(!same_pattern){
                    plan_.reset();
                    cached_.n=n;
                    cached_.rows.assign(ap,ap+n+1);
                    cached_.cols.assign(ai,ai+nz);
                }
                cached_.v.assign(av,av+nz);
                if(!plan_){
                    const auto started=Clock::now();
                    auto order=small_minimum_degree_
                        ? native_multifrontal_detail::small_exact_degree_order(cached_)
                        : native_multifrontal_detail::rcm_order(cached_);
                    if(order.size()!=n) return refuse(NativeKpRefusal::RESOURCE_LIMIT);
                    plan_=std::make_unique<Plan>(cached_,std::move(order),16);
                    diagnostics_.symbolic_us=elapsed_us(started);
                    ++symbolic_builds_;
                }
                const auto started=Clock::now();
                try{static_=std::make_unique<StaticFactor>(cached_,*plan_,true);}
                catch(const std::domain_error&){
                    dynamic_=std::make_unique<DynamicFactor>(cached_,*plan_);
                }
                diagnostics_.numeric_us=elapsed_us(started);
                ++numeric_builds_;
                const auto witness_started=Clock::now();
                Vec sign(n,1.0);
                for(std::size_t i=0;i<n;++i)for(std::size_t p=ap[i];p<ap[i+1];++p)
                    if(ai[p]==i)sign[i]=std::copysign(1.0,av[p]);
                weights_=apply(sign);
                diagnostics_.witness_us=elapsed_us(witness_started);
            }
            diagnostics_.front_double_payload_peak=static_ ? static_->peak_front_payload
                                                            : dynamic_->peak_front_bytes;
            const Vec rhs(b.data(),b.data()+n);
            const auto triangular_started=Clock::now();
            const auto v=apply(rhs);
            diagnostics_.triangular_us=elapsed_us(triangular_started);
            const auto certificate_started=Clock::now();
            const auto certificate=native_multifrontal_detail::certify(cached_,rhs,v,weights_);
            diagnostics_.certificate_us=elapsed_us(certificate_started);
            // For a known witness w, require both the existing relative
            // residual budget and an independent absolute infinity bound.
            if(!certificate.proved)return refuse(NativeKpRefusal::UNCERTIFIED_FORWARD_ERROR);
            diagnostics_.forward_bound=certificate.bound;
            if(certificate.bound>1e-8L)return refuse(NativeKpRefusal::FORWARD_ERROR_BUDGET);
            // Bound the same L2-relative criterion, rather than deriving
            // an overconservative L2/inf bound from the largest residual row.
            const auto residual_upper = certificate.nonzero_rhs
                ? native_multifrontal_detail::up(
                    certificate.residual_l2_upper/certificate.rhs_l2_lower)
                : certificate.residual_l2_upper;
            diagnostics_.relative_residual_upper=residual_upper;
            if(!std::isfinite(residual_upper)||residual_upper>tolerance)
                return refuse(NativeKpRefusal::CONSERVATIVE_RESIDUAL_BUDGET);
            Vector candidate(n),residual(n);
            std::copy(v.begin(),v.end(),candidate.data());
            if(!candidate.is_valid())return refuse(NativeKpRefusal::NONFINITE_ARITHMETIC);
            a.matvec_into(candidate,residual);
            for(std::size_t i=0;i<n;++i)residual(i)=b(i)-residual(i);
            const double scale=b.norm2(),error=residual.norm2();
            if(!std::isfinite(scale)||!std::isfinite(error))
                return refuse(NativeKpRefusal::NONFINITE_ARITHMETIC);
            status.iterations=1;status.residual=error;
            status.residual_relative=scale>0?error/scale:error;
            if(!std::isfinite(status.residual_relative)||
               status.residual_relative>tolerance){
                // MAX_ITER_REACHED is usable for existing iterative
                // preconditioners. Here no candidate is published on refusal.
                return refuse(NativeKpRefusal::RECOMPUTED_RESIDUAL_BUDGET);
            }
            status.status=SolverStatus::CONVERGED;x=std::move(candidate);
            return status;
        }catch(const std::length_error&){
            diagnostics_.refusal=NativeKpRefusal::RESOURCE_LIMIT;
        }catch(const std::bad_alloc&){
            diagnostics_.refusal=NativeKpRefusal::RESOURCE_LIMIT;
        }catch(const std::domain_error&){
            diagnostics_.refusal=NativeKpRefusal::UNSTABLE_PIVOT;
        }catch(const std::overflow_error&){
            diagnostics_.refusal=NativeKpRefusal::NONFINITE_ARITHMETIC;
        }catch(const std::exception&){
            diagnostics_.refusal=NativeKpRefusal::FACTORIZATION_ERROR;
        }
        static_.reset();dynamic_.reset();weights_.clear();return status;
    }
};
}  // namespace cfdx::core
