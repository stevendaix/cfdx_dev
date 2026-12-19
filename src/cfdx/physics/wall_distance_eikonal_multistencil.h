#pragma once

#include "cfdx/physics/wall_distance.h"

#include <cstdint>

namespace cfdx::physics {

// Experimental Cartesian multi-stencil Eikonal method. Separate from the
// production dispatcher: geometric accuracy must be assessed independently.
namespace multistencil_eikonal_detail {
using Direction = std::array<int,3>;
inline constexpr std::array<Direction,13> directions = {{
    {1,0,0},{0,1,0},{0,0,1},
    {1,1,0},{1,-1,0},{1,0,1},{1,0,-1},{0,1,1},{0,1,-1},
    {1,1,1},{1,1,-1},{1,-1,1},{1,-1,-1}
}};

// Positive-part Godunov root for an orthogonal frame. Translate the
// quadratic to its smallest neighbour, avoiding cancellation of d^2 terms.
// Normalize lengths before forming their inverse squares.
inline double root(std::array<double,3> a, std::array<double,3> h) {
    for (std::size_t i=0;i<3;++i)
        for (std::size_t j=i+1;j<3;++j)
            if (a[j]<a[i]) { std::swap(a[i],a[j]); std::swap(h[i],h[j]); }
    const double inf=std::numeric_limits<double>::infinity();
    if (!std::isfinite(a[0])) return inf;
    double x=a[0]+h[0];
    for (std::size_t n=1;n<3 && std::isfinite(a[n]) && x>a[n];++n) {
        const double scale=*std::min_element(h.begin(),h.begin()+n+1);
        // Sum w*(z-delta)^2 = scale^2. Center at the newest
        // neighbour; earlier active deltas are nonnegative.
        double A=0.0,B=0.0,C=-1.0;
        for (std::size_t i=0;i<=n;++i) {
            const double w=scale/h[i];
            const double delta=(a[n]-a[i])/h[i];
            A+=w*w; B+=w*delta; C+=delta*delta;
        }
        // At the newest neighbour the residual is negative in exact
        // arithmetic; a rounded zero is already the causal root.
        if (C>=0.0) return a[n];
        const double disc=std::sqrt(B*B-A*C);
        x=a[n]+scale*(-C)/(B+disc);
    }
    return x;
}

struct Stencil {
    const WallDistanceGrid& g;
    std::array<double,13> lengths{};
    bool xy{},xz{},yz{},cubic{};
    std::array<std::ptrdiff_t,13> offsets{};
    std::vector<std::uint32_t> allowed;
    explicit Stencil(const WallDistanceGrid& grid):g(grid),allowed(grid.points.size(),0) {
        xy=g.spacing.x==g.spacing.y;
        xz=g.spacing.x==g.spacing.z;
        yz=g.spacing.y==g.spacing.z;
        cubic=xy && xz;
        for (std::size_t q=0;q<directions.size();++q) {
            const auto v=directions[q];
            lengths[q]=std::hypot(v[0]*g.spacing.x,
                                  v[1]*g.spacing.y,v[2]*g.spacing.z);
            offsets[q]=v[0]+v[1]*static_cast<std::ptrdiff_t>(g.nx)+
                v[2]*static_cast<std::ptrdiff_t>(g.nx*g.ny);
        }
        for (std::size_t k=0;k<g.nz;++k)
            for (std::size_t j=0;j<g.ny;++j)
                for (std::size_t i=0;i<g.nx;++i) {
                    const auto id=g.index(i,j,k);
                    if (g.solid[id]) continue;
                    for (std::size_t q=0;q<directions.size();++q) {
                        if (!enabled(q)) continue;
                        if (admissible(i,j,k,directions[q],1)) {
                            const auto neighbour=static_cast<std::size_t>(
                                static_cast<std::ptrdiff_t>(id)+offsets[q]);
                            // Reversing the step visits the same box corners.
                            // The forward check already includes the endpoint;
                            // the original cell passed the solid guard above.
                            allowed[id]|=1u<<(2*q+1);
                            allowed[neighbour]|=1u<<(2*q);
                        }
                    }
                }
    }
    bool enabled(std::size_t q) const {
        if (q<3) return true;
        if (q<5) return xy;
        if (q<7) return xz;
        if (q<9) return yz;
        return cubic;
    }

    // Reject a diagonal crossing a masked cell, including intermediate
    // corners of its grid box. This deliberately sacrifices some diagonals
    // next to solids instead of propagating through an unresolved corner.
    bool admissible(std::size_t i,
                     std::size_t j,std::size_t k,Direction v,int sign) const {
        const std::array<std::size_t,3> p={i,j,k}, dims={g.nx,g.ny,g.nz};
        std::array<std::size_t,3> endpoint=p;
        unsigned active=0;
        for (unsigned a=0;a<3;++a) {
            const int step=sign*v[a];
            if (step==0) continue;
            active|=1u<<a;
            if ((step<0 && p[a]==0) || (step>0 && p[a]+1==dims[a]))
                return false;
            endpoint[a]=step<0?p[a]-1:p[a]+1;
        }
        for (unsigned mask=active;mask;mask=(mask-1)&active) {
            const auto id=g.index(mask&1?endpoint[0]:i,mask&2?endpoint[1]:j,
                                  mask&4?endpoint[2]:k);
            if (g.solid[id]) return false;
        }
        return true;
    }

    double update(const std::vector<double>& d,std::size_t i,
                  std::size_t j,std::size_t k) const {
        const double inf=std::numeric_limits<double>::infinity();
        std::array<double,13> a{};
        a.fill(inf);
        const auto id=g.index(i,j,k);
        const auto mask=allowed[id];
        const auto signed_id=static_cast<std::ptrdiff_t>(id);
        for (std::size_t q=0;q<directions.size();++q) {
            if (mask&(1u<<(2*q)))
                a[q]=d[static_cast<std::size_t>(signed_id-offsets[q])];
            if (mask&(1u<<(2*q+1)))
                a[q]=std::min(a[q],d[static_cast<std::size_t>(signed_id+offsets[q])]);
        }
        const auto frame=[&](std::size_t p,std::size_t q,std::size_t r) {
            return root({a[p],a[q],a[r]},{lengths[p],lengths[q],lengths[r]});
        };
        double result=frame(0,1,2);
        // A frame can lower the incumbent only when its positive-part
        // gradient at the incumbent exceeds unity. Avoid solving losing
        // quadratics; directional slopes remain dimensionless.
        const auto slope2=[&](std::size_t p) {
            if (!(a[p]<result)) return 0.0;
            const double s=(result-a[p])/lengths[p];
            return s*s;
        };
        const auto try_frame=[&](std::size_t p,std::size_t q,std::size_t r) {
            if (!std::isfinite(result) || slope2(p)+slope2(q)+slope2(r)>1.0)
                result=std::min(result,frame(p,q,r));
        };
        if (xy) try_frame(3,4,2);
        if (xz) try_frame(5,6,1);
        if (yz) try_frame(7,8,0);
        // Body diagonals plus every orthogonal face-diagonal pair. These
        // are incomplete orthogonal frames, not fictitious three-axis
        // quadratics on non-orthogonal directions.
        if (cubic) {
            constexpr std::array<std::array<std::size_t,3>,4> orthogonal={{{4,6,8},
                {4,5,7},{3,6,7},{3,5,8}}};
            for (std::size_t p=9;p<13;++p) {
                if (!std::isfinite(a[p]) || a[p]>=result) continue;
                result=std::min(result,a[p]+lengths[p]);
                // Reuse the body slope while the incumbent is unchanged;
                // a face at or beyond it cannot change the causal root.
                double body_slope2=slope2(p);
                for (const auto q:orthogonal[p-9]) {
                    if (!(a[q]<result) || !(body_slope2+slope2(q)>1.0))
                        continue;
                    const double candidate=root({a[p],a[q],inf},
                                                {lengths[p],lengths[q],1.0});
                    if (candidate<result) {
                        result=candidate;
                        body_slope2=slope2(p);
                    }
                }
            }
        }
        return result;
    }
};
} // namespace multistencil_eikonal_detail

struct MultistencilEikonalResult {
    std::vector<double> distance;
    std::vector<unsigned char> fixed;
    std::size_t sweeps{}, seed_samples{}, active_samples{}, invalid_samples{};
    double defect_inf{std::numeric_limits<double>::infinity()};
    bool converged{};
};

inline MultistencilEikonalResult multistencil_eikonal(
    const WallSurface& surface,const WallDistanceGrid& g,std::size_t max_sweeps=100) {
    const double inf=std::numeric_limits<double>::infinity();
    if (g.nx<3 || g.ny<3 || g.nz<3 ||
        g.ny>std::numeric_limits<std::size_t>::max()/g.nx ||
        g.nz>std::numeric_limits<std::size_t>::max()/(g.nx*g.ny) ||
        g.points.size()!=g.nx*g.ny*g.nz || g.solid.size()!=g.points.size() ||
        g.points.size()>static_cast<std::size_t>(std::numeric_limits<std::ptrdiff_t>::max()) ||
        max_sweeps==0 || !std::isfinite(g.spacing.x) || !std::isfinite(g.spacing.y) ||
        !std::isfinite(g.spacing.z) ||
        !std::isfinite(g.origin.x) || !std::isfinite(g.origin.y) || !std::isfinite(g.origin.z) ||
        !(g.spacing.x>0 && g.spacing.y>0 && g.spacing.z>0))
        throw std::invalid_argument("multi-stencil Eikonal: invalid grid or budget");
    const double h=std::min({g.spacing.x,g.spacing.y,g.spacing.z});
    const double radius=1.6*std::max({g.spacing.x,g.spacing.y,g.spacing.z});
    if (!std::isfinite(radius) || !std::isfinite(radius*radius) || radius*radius==0.0)
        throw std::invalid_argument("multi-stencil Eikonal: invalid seed radius");
    const WallDistanceBvh bvh(surface);
    MultistencilEikonalResult r;
    r.distance.assign(g.points.size(),inf);
    r.fixed.assign(g.points.size(),0);
    for (std::size_t id=0;id<g.points.size();++id) {
        const std::size_t i=id%g.nx, j=(id/g.nx)%g.ny, k=id/(g.nx*g.ny);
        const WallDistanceVec3 expected={g.origin.x+g.spacing.x*static_cast<double>(i),
                                        g.origin.y+g.spacing.y*static_cast<double>(j),
                                        g.origin.z+g.spacing.z*static_cast<double>(k)};
        const auto p=g.points[id];
        if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z) ||
            p.x!=expected.x || p.y!=expected.y || p.z!=expected.z)
            throw std::invalid_argument("multi-stencil Eikonal: non-Cartesian grid points");
        if (g.solid[id]) continue;
        const double d=bvh.nearest_distance_within(g.points[id],radius);
        if (std::isfinite(d)) {
            r.distance[id]=d;
            r.fixed[id]=1;
            ++r.seed_samples;
        } else ++r.active_samples;
    }
    if (!r.seed_samples)
        throw std::invalid_argument("multi-stencil Eikonal: no wall seeds");
    const multistencil_eikonal_detail::Stencil stencil(g);
    for (std::size_t sweep=0;sweep<max_sweeps;++sweep) {
        double change=0.0;
        for (const int sx:{-1,1}) for (const int sy:{-1,1}) for (const int sz:{-1,1})
            for (std::size_t kk=0;kk<g.nz;++kk)
                for (std::size_t jj=0;jj<g.ny;++jj)
                    for (std::size_t ii=0;ii<g.nx;++ii) {
                        const auto i=sx>0?ii:g.nx-1-ii;
                        const auto j=sy>0?jj:g.ny-1-jj;
                        const auto k=sz>0?kk:g.nz-1-kk;
                        const auto id=g.index(i,j,k);
                        if (g.solid[id] || r.fixed[id]) continue;
                        const double c=stencil.update(r.distance,i,j,k);
                        if (c<r.distance[id]) {
                            change=std::max(change,std::abs(r.distance[id]-c));
                            r.distance[id]=c;
                        }
                    }
        r.sweeps=sweep+1;
        if (change<1e-10*h) break;
    }
    // A decrease-only iteration can stall on a subsolution. Re-evaluate the
    // actual returned field, including increases that would be required.
    r.defect_inf=0.0;
    for (std::size_t k=0;k<g.nz;++k)
        for (std::size_t j=0;j<g.ny;++j)
            for (std::size_t i=0;i<g.nx;++i) {
                const auto id=g.index(i,j,k);
                if (g.solid[id]) continue;
                if (!std::isfinite(r.distance[id]) || r.distance[id]<0) {
                    ++r.invalid_samples;
                    continue;
                }
                if (r.fixed[id]) continue;
                const double c=stencil.update(r.distance,i,j,k);
                if (!std::isfinite(c)) r.defect_inf=inf;
                else r.defect_inf=std::max(r.defect_inf,std::abs(c-r.distance[id])/h);
            }
    if (r.invalid_samples) r.defect_inf=inf;
    r.converged=std::isfinite(r.defect_inf) && r.defect_inf<1e-8;
    return r;
}

// Experimental multi-front variant. A caller must supply distinct complete
// wall components; no inference of connectivity from triangle IDs. Solve
// each front separately, then take the pointwise minimum. The component
// residuals, not the residual of a fused stencil, certify the solves. This
// is intentionally conservative: if any component fails (e.g. a disconnected
// fluid region), the aggregate is not certified, even if its minimum is finite.
struct SeparatedEikonalResult {
    std::vector<double> distance;
    std::size_t components{}, total_seeds{}, invalid_samples{};
    double maximum_component_defect{};
    bool converged{};
};

inline SeparatedEikonalResult separated_multistencil_eikonal(
    const std::vector<WallSurface>& surfaces,const WallDistanceGrid& g,
    std::size_t max_sweeps=100) {
    if (surfaces.empty())
        throw std::invalid_argument("separated Eikonal: no wall components");
    SeparatedEikonalResult result;
    result.distance.assign(g.points.size(),std::numeric_limits<double>::infinity());
    result.components=surfaces.size();
    result.converged=true;
    for (const auto& surface:surfaces) {
        const auto component=multistencil_eikonal(surface,g,max_sweeps);
        result.converged=result.converged && component.converged;
        result.total_seeds+=component.seed_samples;
        result.maximum_component_defect=std::max(result.maximum_component_defect,
                                                component.defect_inf);
        for (std::size_t id=0;id<result.distance.size();++id)
            result.distance[id]=std::min(result.distance[id],component.distance[id]);
    }
    for (std::size_t id=0;id<result.distance.size();++id)
        if (!g.solid[id] && !std::isfinite(result.distance[id])) ++result.invalid_samples;
    result.converged=result.converged && result.invalid_samples==0;
    return result;
}

} // namespace cfdx::physics
