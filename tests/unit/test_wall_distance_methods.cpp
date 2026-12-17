#include "cfdx/physics/wall_distance.h"

#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace cfdx::physics;


static WallDistanceVec3 cross_product(const WallDistanceVec3& a,const WallDistanceVec3& b) {
    return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};
}

// Retained brute-force oracle for ray_distance() regression tests.
static double brute_ray_distance(const WallSurface& surface,
                                 const WallDistanceVec3& p,
                                 const WallDistanceVec3& direction,
                                 double max_distance) {
    const double dn=wd_norm(direction);
    if(!(dn>1e-30) || !(max_distance>0.0))
        return std::numeric_limits<double>::infinity();
    const WallDistanceVec3 d=direction*(1.0/dn);
    double best=std::numeric_limits<double>::infinity();
    const double eps=1e-12*std::max(1.0,max_distance);
    for(const auto& tri:surface.triangles) {
        const auto& v0=surface.points[tri.v[0]];
        const auto& v1=surface.points[tri.v[1]];
        const auto& v2=surface.points[tri.v[2]];
        const auto e1=v1-v0, e2=v2-v0;
        const auto h=cross_product(d,e2);
        const double a=wd_dot(e1,h);
        if(std::abs(a)<1e-14) continue;
        const double inv_a=1.0/a;
        const auto offset=p-v0;
        const double u=inv_a*wd_dot(offset,h);
        if(u < -1e-12 || u > 1.0+1e-12) continue;
        const auto q=cross_product(offset,e1);
        const double v=inv_a*wd_dot(d,q);
        if(v < -1e-12 || u+v > 1.0+1e-12) continue;
        const double t=inv_a*wd_dot(e2,q);
        if(t>=-eps && t<=max_distance+eps)
            best=std::min(best,std::max(0.0,t));
    }
    return best;
}

static void require(bool ok,const char* msg) {
    if(!ok) throw std::runtime_error(msg);
}

int main() {
    // A malformed raw surface previously led to unchecked triangle index
    // reads in both the brute-force oracle and the BVH constructor.
    WallSurface invalid;
    invalid.points={{0,0,0},{1,0,0},{0,1,0}};
    invalid.triangles={{{0,1,999}}};
    bool bad_bvh_rejected=false, bad_oracle_rejected=false;
    try { (void)WallDistanceBvh(invalid); }
    catch (const std::invalid_argument&) { bad_bvh_rejected=true; }
    try { (void)exact_point_distance(invalid,{0.25,0.25,1.0}); }
    catch (const std::invalid_argument&) { bad_oracle_rejected=true; }
    require(bad_bvh_rejected && bad_oracle_rejected,
            "wall distance must reject invalid triangle connectivity");
    invalid.triangles={{{0,1,2}}};
    invalid.points[1].x=std::numeric_limits<double>::quiet_NaN();
    bad_bvh_rejected=false;
    try { (void)WallDistanceBvh(invalid); }
    catch (const std::invalid_argument&) { bad_bvh_rejected=true; }
    require(bad_bvh_rejected,"wall distance must reject NaN surface coordinates");

    WallSurface s;
    s.points={{0,0,0},{1,0,0},{1,1,0},{0,1,0},
              {0,0,1},{1,0,1},{1,1,1},{0,1,1}};
    const std::array<std::array<std::size_t,4>,6> q={{
        {{0,3,2,1}},{{4,5,6,7}},{{0,1,5,4}},{{1,2,6,5}},{{2,3,7,6}},{{3,0,4,7}}}};
    for(const auto& f:q) {
        s.triangles.push_back({{f[0],f[1],f[2]}});
        s.triangles.push_back({{f[0],f[2],f[3]}});
    }

    // A flat upwind neighborhood next to a cube edge must not change its
    // selected stencil because the unshifted local quadratic cancels.
    constexpr double h_n48=1.0/16.0;
    const auto full_cube_n48=make_wall_distance_grid(
        48,48,48,{-1.0+h_n48/2,-1.0+h_n48/2,-1.0+h_n48/2},
        {h_n48,h_n48,h_n48},
        [](WallDistanceVec3 p) {
            return p.x>0.0 && p.x<1.0 && p.y>0.0 && p.y<1.0 && p.z>0.0 && p.z<1.0;
        });
    const auto second_order_n48=compute_wall_distance(
        WallDistanceMethod::EIKONAL_SECOND_ORDER,s,full_cube_n48,12);
    require(second_order_n48.exact_wall_seed_samples==3656,
            "full-cube N48 witness must retain the original wall seeds");
    require(second_order_n48.converged,
            "second-order Eikonal must converge on the full-cube N48 witness");

    require(std::abs(exact_point_distance(s,{0.5,0.5,0.5})-0.5)<1e-12,
            "exact point-to-triangle distance is wrong");
    const WallDistanceBvh valid_bvh(s);
    bool invalid_query_rejected=false;
    try { (void)valid_bvh.nearest_distance({std::numeric_limits<double>::quiet_NaN(),0,0}); }
    catch (const std::invalid_argument&) { invalid_query_rejected=true; }
    require(invalid_query_rejected,"BVH must reject NaN query point");

    const auto g=make_wall_distance_grid(
        9,9,9,{-1,-1,-1},{0.25,0.25,0.25},
        [](const WallDistanceVec3& p){ return p.x>0.0 && p.x<1.0 && p.y>0.0 && p.y<1.0 && p.z>0.0 && p.z<1.0; });
    const auto ref=exact_reference(s,g);
    const std::array<WallDistanceMethod,9> methods={{
        WallDistanceMethod::EXACT_GEOMETRIC,
        WallDistanceMethod::SEARCH_BASED,
        WallDistanceMethod::MESH_WAVE,
        WallDistanceMethod::DIRECTIONAL_MESH_WAVE,
        WallDistanceMethod::POISSON,
        WallDistanceMethod::EIKONAL,
        WallDistanceMethod::HAMILTON_JACOBI,
        WallDistanceMethod::ADVECTION_DIFFUSION,
        WallDistanceMethod::HYBRID_POISSON_EIKONAL}};
    for(const auto method:methods) {
        const auto r=compute_wall_distance(method,s,g,20);
        std::cerr << "wall-distance method: " << wall_distance_method_name(method) << "\n";
        require(r.distance.size()==g.points.size(),"distance size mismatch");
        for(std::size_t i=0;i<r.distance.size();++i)
            if(!g.solid[i]) require(r.valid[i] && std::isfinite(r.distance[i]) && r.distance[i]>=0.0,
                                    "invalid wall distance");
    }

    const WallDistanceBvh bvh(s);
    require(bvh.triangle_count()==s.triangles.size(),"BVH triangle count mismatch");
    require(bvh.node_count()>0,"BVH is empty");
    // Ray-query regression: face interior, clipped hit, misses, and
    // intersections on triangle seams/edges/vertices must match the
    // historical brute-force triangle scan.
    const auto check_ray=[&](const WallDistanceVec3& origin,
                             const WallDistanceVec3& direction,double max_distance,
                             const char* message) {
        const double expected=brute_ray_distance(s,origin,direction,max_distance);
        const double actual=bvh.ray_distance(origin,direction,max_distance);
        if(std::isinf(expected)) require(std::isinf(actual),message);
        else require(std::isfinite(actual) && std::abs(actual-expected)<1e-12,message);
    };
    check_ray({0.5,0.5,0.5},{1,0,0},1.0,"BVH ray face hit differs from brute force");
    check_ray({0.5,0.5,0.5},{1,0,0},0.49,"BVH ray max-distance clipping differs");
    check_ray({2,2,2},{1,0,0},5.0,"BVH ray miss differs from brute force");
    check_ray({0.5,0.5,0.5},{1,1,0},1.0,"BVH ray edge hit differs from brute force");
    check_ray({0.5,0.5,0.5},{1,1,1},1.0,"BVH ray vertex hit differs from brute force");
    check_ray({-1e-13,0.5,-1.0},{0,0,1},2.0,"BVH pruning rejected a tolerance-level near-edge hit");
    check_ray({0.5,0.5,0.5},{2,0,0},1.0,"BVH ray direction normalization differs");
    check_ray({0.5,0.5,0.5},{0,0,0},1.0,"BVH zero-direction handling differs");
    check_ray({0.5,0.5,0.5},{1,0,0},0.0,"BVH non-positive range handling differs");

    const std::array<WallDistanceVec3,8> probes={{{-0.2,0.4,0.4},{0.5,0.5,-0.3},
        {1.2,0.2,0.7},{0.25,0.8,1.4},{-0.4,-0.2,0.3},{0.7,1.3,0.1},
        {1.4,1.4,1.4},{0.12,0.34,0.91}}};
    for(const auto& p:probes) {
        const double brute=exact_point_distance(s,p);
        const double accelerated=bvh.nearest_distance(p);
        require(std::abs(brute-accelerated)<1e-12,"BVH nearest distance mismatch");
    }
    const auto search=compute_wall_distance(WallDistanceMethod::SEARCH_BASED,s,g,20);
    for(std::size_t i=0;i<g.points.size();++i) if(!g.solid[i]) {
        const double brute=ref[i];
        if(brute<=1.0) require(std::abs(search.distance[i]-brute)<1e-12,
                               "search-based near-wall distance mismatch");
    }

    const auto mesh=compute_wall_distance(WallDistanceMethod::MESH_WAVE,s,g,40);
    const auto directional=compute_wall_distance(WallDistanceMethod::DIRECTIONAL_MESH_WAVE,s,g,40);
    const auto eik=compute_wall_distance(WallDistanceMethod::EIKONAL,s,g,40);
    const auto hj=compute_wall_distance(WallDistanceMethod::HAMILTON_JACOBI,s,g,40);
    const auto adv=compute_wall_distance(WallDistanceMethod::ADVECTION_DIFFUSION,s,g,40);
    bool directional_differs=false, hj_differs=false, adv_differs=false;
    for(std::size_t i=0;i<g.points.size();++i) if(!g.solid[i]) {
        directional_differs |= std::abs(mesh.distance[i]-directional.distance[i])>1e-13;
        hj_differs |= std::abs(eik.distance[i]-hj.distance[i])>1e-13;
        adv_differs |= std::abs(eik.distance[i]-adv.distance[i])>1e-13;
    }
    require(directional_differs,"directional mesh wave collapsed to isotropic mesh wave");
    require(hj_differs,"Hamilton-Jacobi collapsed to Eikonal");
    require(adv_differs,"advection-diffusion collapsed to Eikonal");

    // Canonical analytical test: an infinite planar wall at x=0 has
    // d(x,y,z)=x for x>=0, |grad d|=1 and laplacian(d)=0. This isolates
    // the PDE operators from geometry/corner errors.
    WallSurface plane;
    plane.points={{0,-1,-1},{0,1,-1},{0,1,1},{0,-1,1}};
    plane.triangles={{{0,1,2}},{{0,2,3}}};
    const auto pg=make_wall_distance_grid(
        9,5,5,{0,-1,-1},{0.25,0.5,0.5},
        [](const WallDistanceVec3& p){ return p.x<0.0; });
    const std::size_t pc=pg.index(4,2,2);
    std::vector<double> linear(pg.points.size(),0.0);
    for(std::size_t id=0;id<linear.size();++id) linear[id]=pg.points[id].x;
    require(std::abs(godunov_gradient_at(linear,pg,pc)-1.0)<1e-13,
            "Godunov gradient is not exact for d=x");
    require(std::abs(laplacian_at(linear,pg,pc))<1e-13,
            "Laplacian is not exact for the linear planar solution");
    const double hj_linear_residual =
        godunov_gradient_at(linear,pg,pc)-1.0-0.25*pg.points[pc].x*laplacian_at(linear,pg,pc);
    require(std::abs(hj_linear_residual)<1e-13,
            "Hamilton-Jacobi operator is not exact for the linear planar solution");

    // The cut-face cache must preserve the exact geometry-derived offsets and
    // the discrete operators used by the uncached implementation.
    WallSurface shifted_plane;
    shifted_plane.points={{0.1,-1,-1},{0.1,1,-1},{0.1,1,1},{0.1,-1,1}};
    shifted_plane.triangles={{{0,1,2}},{{0,2,3}}};
    const auto cg=make_wall_distance_grid(
        9,5,5,{0,-1,-1},{0.25,0.5,0.5},
        [](const WallDistanceVec3& p){ return p.x<0.1; });
    const WallDistanceBvh cbvh(shifted_plane);
    const WallDistanceCutFaceOffsetCache cache(cbvh,cg);
    require(cache.cut_node_count()<cg.points.size(),
            "sparse cut-face cache allocated offsets for every grid node");
    require(cache.storage_bytes()<cg.points.size()*sizeof(std::array<double,6>),
            "sparse cut-face cache uses more storage than a dense six-offset cache");
    std::vector<double> test_field(cg.points.size(),0.0);
    for(std::size_t id=0;id<test_field.size();++id)
        test_field[id]=cg.points[id].x+0.3*cg.points[id].y-0.2*cg.points[id].z;
    std::size_t fractional_cut_faces=0;
    for(std::size_t id=0;id<cg.points.size();++id) {
        if(cg.solid[id]) continue;
        const std::size_t k=id/(cg.nx*cg.ny), rem=id%(cg.nx*cg.ny);
        const std::size_t j=rem/cg.nx, i=rem%cg.nx;
        const std::array<std::size_t,6> q={{
            i>0?cg.index(i-1,j,k):0, i+1<cg.nx?cg.index(i+1,j,k):0,
            j>0?cg.index(i,j-1,k):0, j+1<cg.ny?cg.index(i,j+1,k):0,
            k>0?cg.index(i,j,k-1):0, k+1<cg.nz?cg.index(i,j,k+1):0}};
        const std::array<bool,6> exists={{
            i>0,i+1<cg.nx,j>0,j+1<cg.ny,k>0,k+1<cg.nz}};
        const std::array<double,3> spacing={{cg.spacing.x,cg.spacing.y,cg.spacing.z}};
        for(std::size_t face=0;face<6;++face) {
            if(!exists[face]) continue;
            const double h=spacing[face/2];
            const double expected=cg.solid[q[face]]
                ? poisson_wall_offset(cbvh,cg.points[id],cg.points[q[face]],h) : h;
            require(cache.delta(id,face)==expected,
                    "cached cut-face offset differs from direct BVH calculation");
            if(cg.solid[q[face]] && std::abs(expected-h)>1e-12) ++fractional_cut_faces;
        }
        require(std::abs(godunov_gradient_at(cbvh,test_field,cg,id,&cache)
                         -godunov_gradient_at(cbvh,test_field,cg,id))<1e-13,
                "cached and uncached Godunov gradients differ");
        require(std::abs(laplacian_at(cbvh,test_field,cg,id,cache)
                         -laplacian_at(cbvh,test_field,cg,id))<1e-13,
                "cached and uncached Laplacian operators differ");
        require(std::abs(poisson_laplacian_at(cbvh,test_field,cg,id,cache)
                         -poisson_laplacian_at(cbvh,test_field,cg,id))<1e-13,
                "cached and uncached Poisson Laplacians differ");
        require(std::abs(poisson_diagonal(cbvh,cg,id,cache)
                         -poisson_diagonal(cbvh,cg,id))<1e-13,
                "cached and uncached Poisson diagonals differ");
    }
    require(fractional_cut_faces>0,
            "cache equivalence test did not exercise a fractional cut-face offset");

    // Exercise the ray-miss fallback and the near-wall clamp independently.
    WallSurface fallback_plane;
    fallback_plane.points={{0.5,-1,-1},{0.5,1,-1},{0.5,1,1},{0.5,-1,1}};
    fallback_plane.triangles={{{0,1,2}},{{0,2,3}}};
    const WallDistanceBvh fallback_bvh(fallback_plane);
    const WallDistanceCutFaceOffsetCache fallback_cache(fallback_bvh,cg);
    bool fallback_observed=false;
    for(std::size_t id=0;id<cg.points.size();++id) {
        if(cg.solid[id]) continue;
        const std::size_t k=id/(cg.nx*cg.ny), rem=id%(cg.nx*cg.ny);
        const std::size_t j=rem/cg.nx, i=rem%cg.nx;
        const std::array<std::size_t,6> q={{
            i>0?cg.index(i-1,j,k):0, i+1<cg.nx?cg.index(i+1,j,k):0,
            j>0?cg.index(i,j-1,k):0, j+1<cg.ny?cg.index(i,j+1,k):0,
            k>0?cg.index(i,j,k-1):0, k+1<cg.nz?cg.index(i,j,k+1):0}};
        const std::array<bool,6> exists={{
            i>0,i+1<cg.nx,j>0,j+1<cg.ny,k>0,k+1<cg.nz}};
        const std::array<double,3> spacing={{cg.spacing.x,cg.spacing.y,cg.spacing.z}};
        for(std::size_t face=0;face<6;++face) {
            if(!exists[face] || !cg.solid[q[face]]) continue;
            const auto wd=poisson_wall_offset_diagnostic(
                fallback_bvh,cg.points[id],cg.points[q[face]],spacing[face/2]);
            require(fallback_cache.delta(id,face)==wd.delta,
                    "cached offset differs on BVH ray-miss fallback");
            fallback_observed |= wd.fallback;
        }
    }
    require(fallback_observed,"fallback equivalence test did not exercise a BVH ray miss");

    WallSurface near_wall_plane;
    near_wall_plane.points={{0.249,-1,-1},{0.249,1,-1},{0.249,1,1},{0.249,-1,1}};
    near_wall_plane.triangles={{{0,1,2}},{{0,2,3}}};
    const WallDistanceBvh near_wall_bvh(near_wall_plane);
    const WallDistanceCutFaceOffsetCache near_wall_cache(near_wall_bvh,cg);
    bool clamp_observed=false;
    for(std::size_t id=0;id<cg.points.size();++id) {
        if(cg.solid[id]) continue;
        const std::size_t k=id/(cg.nx*cg.ny), rem=id%(cg.nx*cg.ny);
        const std::size_t j=rem/cg.nx, i=rem%cg.nx;
        if(i==0 || !cg.solid[cg.index(i-1,j,k)]) continue;
        const auto q=cg.index(i-1,j,k);
        const auto wd=poisson_wall_offset_diagnostic(
            near_wall_bvh,cg.points[id],cg.points[q],cg.spacing.x);
        require(wd.ray_hit,"near-wall clamp test did not intersect the plane");
        require(near_wall_cache.delta(id,0)==wd.delta,
                "cached offset differs on near-wall clamp");
        require(wd.delta==wall_offset_relative_floor*cg.spacing.x,
                "near-wall offset did not respect the configured floor");
        clamp_observed=true;
    }
    require(clamp_observed,"near-wall clamp test found no cut face");
    const std::array<WallDistanceMethod,1> plane_methods={{
        WallDistanceMethod::EIKONAL}};
    for(const auto method:plane_methods) {
        const auto r=compute_wall_distance(method,plane,pg,120);
        for(std::size_t id=0;id<r.distance.size();++id) {
            const std::size_t k=id/(pg.nx*pg.ny), rem=id%(pg.nx*pg.ny), j=rem/pg.nx, i=rem%pg.nx;
            // The analytical d=x solution is used only where the Cartesian
            // stencil is complete. The outer boundary has a separate
            // numerical boundary condition and is not part of this operator
            // consistency test.
            if(pg.solid[id] || i==0 || i+1==pg.nx || j==0 || j+1==pg.ny || k==0 || k+1==pg.nz) continue;
            const double expected=pg.points[id].x;
            require(r.valid[id] && std::isfinite(r.distance[id]),
                    "analytical plane produced an invalid distance");
            if(std::abs(r.distance[id]-expected)>=2e-10) {
                const double grad=godunov_gradient_at(r.distance,pg,id);
                const double lap=laplacian_at(r.distance,pg,id);
                const double hj_res=grad-1.0-0.25*expected*lap;
                std::cerr << "planar failure method=" << wall_distance_method_name(method)
                          << " id=" << id << " i=" << i << " j=" << j << " k=" << k
                          << " x=" << expected << " value=" << r.distance[id]
                          << " error=" << std::abs(r.distance[id]-expected)
                          << " grad=" << grad << " lap=" << lap << " residual=" << hj_res << "\n";
                throw std::runtime_error("wall-distance PDE failed the analytical planar-wall solution");
            }
        }
    }

    // Poisson operator check independent of the seed-band initialization:
    // phi(x)=x*L-x^2/2 satisfies phi''=-1 for 0<x<L.
    const double L=2.0;
    std::vector<double> phi(pg.points.size(),0.0);
    std::vector<unsigned char> fixed(pg.points.size(),0);
    for(std::size_t id=0;id<phi.size();++id) {
        const double x=pg.points[id].x;
        phi[id]=x*L-0.5*x*x;
    }
    // The quadratic solution is tested only on complete Cartesian
    // stencils; the truncated outer boundary has its own numerical BC.
    double poisson_res=0.0;
    for(std::size_t id=0;id<phi.size();++id) {
        const std::size_t k=id/(pg.nx*pg.ny), rem=id%(pg.nx*pg.ny), j=rem/pg.nx, i=rem%pg.nx;
        if(i==0 || i+1==pg.nx || j==0 || j+1==pg.ny || k==0 || k+1==pg.nz) continue;
        const double h=pg.spacing.x;
        const double lap=(phi[pg.index(i-1,j,k)]-2.0*phi[id]+phi[pg.index(i+1,j,k)])/(h*h);
        poisson_res=std::max(poisson_res,std::abs(lap+1.0));
    }
    require(poisson_res<1e-13,
            "discrete Poisson operator is not exact for the analytical planar solution");


    // P2: diagonal planar manufactured solution.
    //
    // This case is NOT a fractional-cut test, despite the name it used to
    // carry.  The wall is the plane x+y=0 and the grid is uniform in x and y
    // with the same spacing h=4/(n-1) and origin -2, so a node satisfies
    // x+y = -4 + (i+j)*h, which is *exactly* zero on the diagonal i+j = n-1 at
    // every refinement (h=0.25/0.125/0.0625 all divide 4 exactly).  Those nodes
    // are marked solid by the x+y<=0 predicate, and phi = L*d - d^2/2 vanishes
    // there because d=0 on the wall, so the stored value 0 is the exact
    // solution.  poisson_wall_offset() then returns delta = h, and the closure
    // -phi_P/(h*delta) collapses to the ordinary 3-point term (0-phi_P)/h^2.
    // The stencil is therefore the standard Cartesian Laplacian evaluated on
    // exact data, which is exact for a quadratic.
    //
    // Consequence: this geometry cannot qualify the oblique closure order, and
    // the first-order trend previously asserted here does not exist.  Measured
    // cut-face defect is at the roundoff floor (4.3e-14 / 8.5e-14 / 4.7e-13 for
    // n=17/33/65), and its h^2-normalized value does not decrease monotonically
    // (2.7e-15 / 1.3e-15 / 1.8e-15) because it is noise, not truncation.  The
    // gate below therefore asserts what is actually true: on a grid-aligned
    // wall the Poisson operator is exact on cut cells as well as interior ones.
    //
    // A genuine fractional cut (delta != h) is a separate and much stronger
    // test, because the closure is not merely low-order there but inconsistent:
    // -phi_P/(h*delta) + (phi_E-phi_P)/h^2 tends to phi''*(1+delta/h)/2 instead
    // of phi'', a relative error of (1-delta/h)/2 that does not vanish with h.
    // A consistent non-uniform stencil needs the prefactor 2/(delta+h), which
    // couples opposite faces and so cannot be expressed as an independent
    // per-face contribution the way poisson_laplacian_at() currently is.
    // Qualifying and fixing that is tracked separately; it is deliberately not
    // smuggled into this rebase.
    for(const std::size_t n : {17u,33u,65u}) {
        const double h=4.0/static_cast<double>(n-1);
        const double inv_sqrt2=1.0/std::sqrt(2.0);
        WallSurface oblique;
        oblique.points={
            {-3.0*inv_sqrt2,  3.0*inv_sqrt2,-2.0},
            { 3.0*inv_sqrt2, -3.0*inv_sqrt2,-2.0},
            { 3.0*inv_sqrt2, -3.0*inv_sqrt2, 2.0},
            {-3.0*inv_sqrt2,  3.0*inv_sqrt2, 2.0}};
        oblique.triangles={{{0,1,2}},{{0,2,3}}};
        const auto og=make_wall_distance_grid(
            n,n,9,{-2.0,-2.0,-1.0},{h,h,0.25},
            [](const WallDistanceVec3& p){ return p.x+p.y<=0.0; });
        const WallDistanceBvh obvh(oblique);
        const double L_oblique=4.0;
        std::vector<double> oblique_phi(og.points.size(),0.0);
        for(std::size_t id=0;id<og.points.size();++id) if(!og.solid[id]) {
            const auto x=og.points[id];
            const double d=(x.x+x.y)*inv_sqrt2;
            oblique_phi[id]=L_oblique*d-0.5*d*d;
        }

        double interior_operator_res=0.0;
        double cut_operator_res=0.0;
        std::size_t cut_samples=0;
        std::size_t interior_samples=0;
        std::size_t outer_samples=0;
        std::size_t wall_nodes=0;
        std::size_t worst_cut_id=0;
        for(std::size_t id=0;id<og.points.size();++id) {
            // The gate below is only meaningful because the wall falls exactly
            // on grid nodes.  Count them so that a future change of origin or
            // spacing that breaks the alignment fails loudly here instead of
            // silently turning this into a much weaker test.
            if(!(std::abs(og.points[id].x+og.points[id].y)>0.0)) ++wall_nodes;
            if(og.solid[id]) continue;
            const auto x=og.points[id];
            const double d=(x.x+x.y)*inv_sqrt2;
            if(d<=0.0 || d>=1.75 || std::abs(x.z)>0.75) continue;

            const std::size_t k=id/(og.nx*og.ny);
            const std::size_t rem=id%(og.nx*og.ny);
            const std::size_t j=rem/og.nx;
            const std::size_t i=rem%og.nx;
            bool cut=false;
            bool outer=false;
            auto inspect=[&](std::size_t q,bool exists) {
                if(!exists) { outer=true; return; }
                if(og.solid[q]) cut=true;
            };
            inspect(i>0?og.index(i-1,j,k):0,i>0);
            inspect(i+1<og.nx?og.index(i+1,j,k):0,i+1<og.nx);
            inspect(j>0?og.index(i,j-1,k):0,j>0);
            inspect(j+1<og.ny?og.index(i,j+1,k):0,j+1<og.ny);
            inspect(k>0?og.index(i,j,k-1):0,k>0);
            inspect(k+1<og.nz?og.index(i,j,k+1):0,k+1<og.nz);

            // A missing face is an outer-domain face.  poisson_laplacian_at()
            // realizes homogeneous Neumann there by omitting the flux entirely,
            // so the manufactured quadratic field cannot satisfy -lap(phi)=1 on
            // those nodes: the omitted flux alone is O(1/h).  Such nodes are
            // neither fluid-fluid interior nodes nor wall-cut nodes and must
            // enter neither gate, or the outer-boundary defect is misreported
            // as an interior operator error.
            if(outer) { ++outer_samples; continue; }

            const double op=std::abs(-poisson_laplacian_at(obvh,oblique_phi,og,id)-1.0);
            if(cut) {
                ++cut_samples;
                if(op>cut_operator_res) {
                    cut_operator_res=op;
                    worst_cut_id=id;
                }
            } else {
                ++interior_samples;
                interior_operator_res=std::max(interior_operator_res,op);
            }
        }

        require(interior_samples>0,"oblique audit has no interior samples");
        require(cut_samples>0,"oblique audit has no cut-face samples");
        // h = 4/(n-1) is a power of two for n = 17/33/65, so i*h and -2+i*h are
        // exact and the plane x+y=0 is hit exactly by the n nodes of each of the
        // og.nz planes that satisfy i+j = n-1.
        require(wall_nodes==n*og.nz,
                "the diagonal wall no longer falls exactly on grid nodes, so the "
                "exactness gate below no longer describes this geometry");
        // The operator scales as 1/h^2, so its roundoff floor does too.  Gate
        // the h^2-normalized defect to keep a single mesh-independent
        // tolerance instead of one that silently tightens under refinement.
        require(interior_operator_res*h*h<1e-13,
                "oblique interior Poisson operator is not exact");
        // Same normalization and same tolerance as the interior gate: because
        // delta == h on this diagonal wall, cut nodes are held to exactly the
        // interior standard.  Measured margin is about 50x.
        require(std::isfinite(cut_operator_res) && cut_operator_res*h*h<1e-13,
                "grid-aligned cut-face Poisson operator is not exact");

        const double normalized_cut_residual=cut_operator_res*h*h;
        std::cerr << "oblique P2 N=" << n
                  << " h=" << h
                  << " interior_operator_inf=" << interior_operator_res
                  << " cut_operator_inf=" << cut_operator_res
                  << " normalized_cut_operator_inf=" << normalized_cut_residual
                  << " interior_samples=" << interior_samples
                  << " cut_samples=" << cut_samples
                  << " outer_samples=" << outer_samples
                  << " wall_nodes=" << wall_nodes
                  << " worst_cut_id=" << worst_cut_id << "\n";
    }

    // The hybrid method must be a genuine PDE solve, not an algebraic
    // combination of completed Poisson and Eikonal distance fields.
    const auto hybrid=compute_wall_distance(WallDistanceMethod::HYBRID_POISSON_EIKONAL,s,g,40);
    const auto poisson=compute_wall_distance(WallDistanceMethod::POISSON,s,g,40);
    const auto eikonal=compute_wall_distance(WallDistanceMethod::EIKONAL,s,g,40);
    bool differs_from_poisson=false, differs_from_eikonal=false;
    for(std::size_t i=0;i<g.points.size();++i) if(!g.solid[i]) {
        differs_from_poisson |= std::abs(hybrid.distance[i]-poisson.distance[i])>1e-10;
        differs_from_eikonal |= std::abs(hybrid.distance[i]-eikonal.distance[i])>1e-10;
    }
    require(differs_from_poisson || differs_from_eikonal,
            "hybrid method collapsed to an existing completed distance field");

    const auto exact=compute_wall_distance(WallDistanceMethod::EXACT_GEOMETRIC,s,g,20);
    const auto m=compare_wall_distance(g,ref,exact.distance,0.5);
    require(m.l2_relative<1e-14,"exact benchmark regression failed");
    std::cout<<"wall-distance method contract: PASS\n";
    return 0;
}