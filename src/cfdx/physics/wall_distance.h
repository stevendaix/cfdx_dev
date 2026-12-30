#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <queue>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace cfdx::physics {

struct WallDistanceVec3 {
    double x{0.0}, y{0.0}, z{0.0};
    WallDistanceVec3 operator+(const WallDistanceVec3& b) const { return {x+b.x,y+b.y,z+b.z}; }
    WallDistanceVec3 operator-(const WallDistanceVec3& b) const { return {x-b.x,y-b.y,z-b.z}; }
    WallDistanceVec3 operator*(double s) const { return {x*s,y*s,z*s}; }
};

inline double wd_dot(const WallDistanceVec3& a,const WallDistanceVec3& b) {
    return a.x*b.x+a.y*b.y+a.z*b.z;
}
inline double wd_norm2(const WallDistanceVec3& a) { return wd_dot(a,a); }
inline double wd_norm(const WallDistanceVec3& a) { return std::sqrt(wd_norm2(a)); }

struct WallTriangle { std::array<std::size_t,3> v{}; };

struct WallSurface {
    std::vector<WallDistanceVec3> points;
    std::vector<WallTriangle> triangles;
};

// Wall surfaces supplied directly by the public geometry API may not have
// passed the mesh importer's connectivity checks. Reject malformed indices
// and non-finite coordinates BEFORE any point/triangle or BVH access.
// Geometrically degenerate triangles remain permitted here for the existing
// explicit nearest_normal_fallbacks diagnostic; production mesh extraction
// filters degenerate polygon fan triangles separately.
inline void validate_wall_distance_surface(const WallSurface& surface) {
    if (surface.points.empty() || surface.triangles.empty())
        throw std::invalid_argument("wall distance surface is empty");
    for (const auto& p : surface.points)
        if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z))
            throw std::invalid_argument("wall distance surface has non-finite coordinates");
    for (const auto& t : surface.triangles)
        for (const auto vertex : t.v)
            if (vertex >= surface.points.size())
                throw std::invalid_argument("wall distance surface has an invalid triangle index");
}

inline void validate_wall_distance_point(const WallDistanceVec3& p) {
    if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z))
        throw std::invalid_argument("wall distance query point is non-finite");
}

enum class WallDistanceConvergenceStatus {
    DIRECT,
    CONVERGED,
    MAX_ITER,
    RESIDUAL_TOO_HIGH,
    RESIDUAL_STAGNATION,
    NOT_REPORTED,
    INVALID_FIELD
};

struct WallDistanceResult {
    std::vector<double> distance;
    std::vector<unsigned char> valid;
    std::string method;
    std::size_t iterations{0};
    double residual_inf{0.0};
    std::size_t auxiliary_iterations{0};
    double auxiliary_residual_inf{0.0};
    std::size_t poisson_wall_ray_hits{0};
    std::size_t poisson_wall_ray_misses{0};
    std::size_t poisson_wall_fallbacks{0};
    std::size_t poisson_wall_bad_alignment{0};
    double poisson_wall_min_alignment{1.0};
    double poisson_phi_min{0.0};
    double poisson_phi_max{0.0};
    double poisson_grad_min{0.0};
    double poisson_grad_max{0.0};
    double poisson_distance_l2_error{0.0};
    double poisson_distance_linf_error{0.0};
    // F-W1 (N11 backlog, #480): number of nearest_normal() calls that hit a
    // degenerate (zero-area) nearest triangle and returned the {1,0,0}
    // fallback instead of a real surface normal. Filled by the methods that
    // query the wall normal (directional mesh wave, Poisson cut-face audit);
    // zero means every queried normal was a genuine geometric normal.
    std::size_t nearest_normal_fallbacks{0};
    // F-W2 (N11 backlog, #480): number of pseudo-time updates in the explicit
    // transport steppers (Hamilton-Jacobi, hybrid Poisson+HJ) whose candidate
    // distance was negative and was clamped to zero. The clamp itself is
    // unchanged; this counter only makes it attributable in the result.
    std::size_t positivity_clamp_activations{0};
    // converged is a NUMERICAL/PDE or graph-termination certificate only.
    // Only the direct point-to-triangle methods are geometrically exact
    // relative to the input triangulated wall. Poisson's geometry error is
    // separately available in poisson_distance_l2_error.
    bool geometrically_exact_on_input_mesh{false};
    // Transport variants impose exact BVH Dirichlet data ONLY at outer
    // computational-boundary fluid nodes, never at interior active nodes.
    // Exposing their count is essential to interpret apparent 0% errors on
    // very coarse grids dominated by fixed boundary nodes.
    std::size_t exact_wall_seed_samples{0};
    std::size_t exact_outer_boundary_samples{0};
    // Interior fluid nodes on which the selected distance PDE actually ran.
    // Zero is an essential diagnostic: the entire field may have come from
    // BVH wall seeds and exact outer-boundary Dirichlet data instead.
    std::size_t active_pde_samples{0};
    bool converged{false};
    std::string stopping_reason{"not_reported"};
    WallDistanceConvergenceStatus convergence_status{WallDistanceConvergenceStatus::NOT_REPORTED};
};

struct WallDistanceAdvectionDiffusionResidualBreakdown {
    double interior_inf{0.0};
    double one_cut_axis_inf{0.0};
    double two_cut_axes_inf{0.0};
    double three_cut_axes_inf{0.0};
    std::size_t interior_samples{0};
    std::size_t one_cut_axis_samples{0};
    std::size_t two_cut_axes_samples{0};
    std::size_t three_cut_axes_samples{0};
    std::size_t max_residual_cell{std::numeric_limits<std::size_t>::max()};
    double max_residual_inf{0.0};
    double max_residual_advection{0.0};
    double max_residual_diffusion{0.0};
    double max_residual_lhs{0.0};
    std::size_t max_residual_i{0}, max_residual_j{0}, max_residual_k{0};
    double max_residual_x{0.0}, max_residual_y{0.0}, max_residual_z{0.0};
    double max_residual_distance{0.0};
    double max_residual_gx{0.0}, max_residual_gy{0.0}, max_residual_gz{0.0};
    double max_residual_gradient_norm{0.0};
    double max_residual_ux{0.0}, max_residual_uy{0.0}, max_residual_uz{0.0};
    std::size_t fixed_wall_seed_samples{0};
    std::size_t fixed_outer_boundary_samples{0};
    std::size_t active_wall_adjacent_samples{0};
};

// Interior non-cut stencil snapshot taken after an entire sweep.
struct WallDistanceAdvectionDiffusionProbe {
    std::size_t cell{0};
    double centre{0.0};
    std::array<double,6> neighbour{}; // x-, x+, y-, y+, z-, z+
};

struct WallDistanceAdvectionDiffusionIteration {
    std::size_t iteration{0};
    double max_change{0.0};
    std::size_t max_change_cell{std::numeric_limits<std::size_t>::max()};
    double residual_inf{std::numeric_limits<double>::infinity()};
    WallDistanceAdvectionDiffusionResidualBreakdown residual;
    std::vector<WallDistanceAdvectionDiffusionProbe> probes;
};

struct WallDistanceAdvectionDiffusionDiagnostics {
    std::vector<WallDistanceAdvectionDiffusionIteration> history;
    // Diagnostic-only sampling of the last requested sweeps; never changes the acceptance cadence.
    std::size_t dense_tail_sweeps{0};
    // Optional fixed spatial probes; only active interior non-cut rows are supported.
    std::vector<std::size_t> probe_cells;
};

enum class WallDistanceMethod {
    EXACT_GEOMETRIC,
    SEARCH_BASED,
    MESH_WAVE,
    DIRECTIONAL_MESH_WAVE,
    POISSON,
    EIKONAL,
    HAMILTON_JACOBI,
    ADVECTION_DIFFUSION,
    HYBRID_POISSON_EIKONAL,
    EIKONAL_SECOND_ORDER,
    ADVECTION_DIFFUSION_GODUNOV
};

// The generic default is now the exact BVH geometric distance on the input
// triangulated surface. EIKONAL remains an explicit opt-in approximation to
// |grad(d)| = 1; errors of several percent have been measured
// on the analytical cube benchmarks included with this audit.
//
// For SST, wall functions, wall shear, y+ and physical qualification, prefer
// SEARCH_BASED (exact point-to-triangle BVH distance on the input mesh) and
// qualify the actual wall-face geometry and wall-normal gradients separately.
// The PDE/transport models below are not interchangeable with exact distance.
// Poisson is an auxiliary smooth potential method, not a generally accurate
// substitute for the Euclidean distance. Directional mesh-wave is explicitly
// a different metric and requires a separately specified physical objective.
// The caller MUST check numerical convergence AND independent geometry error
// before promoting an approximate method to production for a new mesh.
inline constexpr WallDistanceMethod default_wall_distance_method =
    WallDistanceMethod::SEARCH_BASED;

// Shared gate: numerical transport residuals and the auxiliary Poisson field
// must satisfy the SAME strict physical-equation tolerance.
inline constexpr double wall_distance_transport_residual_tolerance = 1e-8;

inline const char* wall_distance_method_name(WallDistanceMethod m) {
    switch(m) {
        case WallDistanceMethod::EXACT_GEOMETRIC: return "exact_geometric";
        case WallDistanceMethod::SEARCH_BASED: return "search_based";
        case WallDistanceMethod::MESH_WAVE: return "mesh_wave";
        case WallDistanceMethod::DIRECTIONAL_MESH_WAVE: return "directional_mesh_wave";
        case WallDistanceMethod::POISSON: return "poisson";
        case WallDistanceMethod::EIKONAL: return "eikonal";
        case WallDistanceMethod::EIKONAL_SECOND_ORDER: return "eikonal_second_order";
        case WallDistanceMethod::HAMILTON_JACOBI: return "hamilton_jacobi";
        case WallDistanceMethod::ADVECTION_DIFFUSION: return "advection_diffusion";
        case WallDistanceMethod::ADVECTION_DIFFUSION_GODUNOV: return "advection_diffusion_godunov";
        case WallDistanceMethod::HYBRID_POISSON_EIKONAL: return "hybrid_poisson_eikonal";
    }
    return "unknown";
}

// Iteration budget for the iterative methods, indexed by a linear resolution n.
//
// A single constant budget across all resolutions and methods silently turns a
// convergence gate into a resolution gate. Each solver has its own cost law:
//
//   * Poisson is a Krylov solve; its iteration count grows like O(n). Measured
//     46 / 98 / 207 / 461 at n=16 / 32 / 64 / 128, a clean factor 2.2 per
//     refinement.
//   * Hamilton-Jacobi retains an explicit pseudo-time update with a
//     grid-dependent stability limit. Advection-diffusion and the hybrid now
//     use implicit Gauss-Seidel/Picard sweeps; their work per sweep grows with
//     the active grid and convergence depends on cut-cell geometry and the
//     nonlinear direction field. The previous explicit iteration counts are
//     historical evidence, not a valid cost model for the implicit solvers.
//
// Budgets below retain conservative resolution scaling pending matched
// refinement campaigns on the implicit methods. They are execution ceilings,
// not convergence certificates. Methods that are direct or purely graph-based
// ignore the budget entirely.
inline std::size_t wall_distance_iteration_budget(WallDistanceMethod method,
                                                  std::size_t n) {
    const double ratio=static_cast<double>(n)/16.0;
    switch(method) {
    case WallDistanceMethod::POISSON:
        return static_cast<std::size_t>(200.0*ratio);
    case WallDistanceMethod::HAMILTON_JACOBI:
    case WallDistanceMethod::ADVECTION_DIFFUSION:
    case WallDistanceMethod::ADVECTION_DIFFUSION_GODUNOV:
    case WallDistanceMethod::HYBRID_POISSON_EIKONAL:
        return static_cast<std::size_t>(1000.0*ratio*ratio);
    default:
        return 500;
    }
}

// Closest point on a (possibly degenerate) triangle.  Degenerate and nearly
// collinear faces are reduced to the nearest of their three closed edges.
// This also makes the brute-force and BVH oracles agree on malformed mesh
// inputs rather than silently returning a NaN or a wrong barycentric value.
inline WallDistanceVec3 closest_point_on_triangle(const WallDistanceVec3& p,
        const WallDistanceVec3& a,const WallDistanceVec3& b,
        const WallDistanceVec3& c) {
    auto segment=[&](const WallDistanceVec3& u,const WallDistanceVec3& v) {
        const auto e=v-u;
        const double len2=wd_norm2(e);
        const double t=len2>0.0 ? std::clamp(wd_dot(p-u,e)/len2,0.0,1.0) : 0.0;
        return u+e*t;
    };
    const auto ab=b-a, ac=c-a, bc=c-b;
    const WallDistanceVec3 cross{ab.y*ac.z-ab.z*ac.y,
                                  ab.z*ac.x-ab.x*ac.z,
                                  ab.x*ac.y-ab.y*ac.x};
    const double scale2=std::max({wd_norm2(ab),wd_norm2(ac),wd_norm2(bc)});
    if(!(scale2>0.0) || wd_norm2(cross) <= 1e-24*scale2*scale2) {
        const auto pa=segment(a,b), pb=segment(a,c), pc=segment(b,c);
        const double da=wd_norm2(p-pa), db=wd_norm2(p-pb), dc=wd_norm2(p-pc);
        return da<=db && da<=dc ? pa : (db<=dc ? pb : pc);
    }
    const auto ap=p-a;
    const double d1=wd_dot(ab,ap), d2=wd_dot(ac,ap);
    if(d1<=0.0 && d2<=0.0) return a;
    const auto bp=p-b;
    const double d3=wd_dot(ab,bp), d4=wd_dot(ac,bp);
    if(d3>=0.0 && d4<=d3) return b;
    const double vc=d1*d4-d3*d2;
    if(vc<=0.0 && d1>=0.0 && d3<=0.0) return a+ab*(d1/(d1-d3));
    const auto cp=p-c;
    const double d5=wd_dot(ab,cp), d6=wd_dot(ac,cp);
    if(d6>=0.0 && d5<=d6) return c;
    const double vb=d5*d2-d1*d6;
    if(vb<=0.0 && d2>=0.0 && d6<=0.0) return a+ac*(d2/(d2-d6));
    const double va=d3*d6-d5*d4;
    if(va<=0.0 && d4-d3>=0.0 && d5-d6>=0.0)
        return b+bc*((d4-d3)/((d4-d3)+(d5-d6)));
    const double den=va+vb+vc;
    if(!(den>0.0)) {
        // Arithmetic near a degenerate triangle: fail safely to its edges.
        const auto pa=segment(a,b), pb=segment(a,c), pc=segment(b,c);
        const double da=wd_norm2(p-pa), db=wd_norm2(p-pb), dc=wd_norm2(p-pc);
        return da<=db && da<=dc ? pa : (db<=dc ? pb : pc);
    }
    return a+ab*(vb/den)+ac*(vc/den);
}

inline double point_triangle_distance2(const WallDistanceVec3& p,
                                       const WallDistanceVec3& a,
                                       const WallDistanceVec3& b,
                                       const WallDistanceVec3& c) {
    return wd_norm2(p-closest_point_on_triangle(p,a,b,c));
}

struct WallDistanceAabb {
    WallDistanceVec3 lo{std::numeric_limits<double>::infinity(),
                         std::numeric_limits<double>::infinity(),
                         std::numeric_limits<double>::infinity()};
    WallDistanceVec3 hi{-std::numeric_limits<double>::infinity(),
                         -std::numeric_limits<double>::infinity(),
                         -std::numeric_limits<double>::infinity()};
};

inline WallDistanceAabb wall_distance_expand(WallDistanceAabb box,
                                              const WallDistanceVec3& p) {
    box.lo.x=std::min(box.lo.x,p.x); box.lo.y=std::min(box.lo.y,p.y); box.lo.z=std::min(box.lo.z,p.z);
    box.hi.x=std::max(box.hi.x,p.x); box.hi.y=std::max(box.hi.y,p.y); box.hi.z=std::max(box.hi.z,p.z);
    return box;
}

inline double wall_distance_aabb_distance2(const WallDistanceAabb& box,
                                            const WallDistanceVec3& p) {
    const auto axis=[](double x,double lo,double hi) {
        return x<lo ? lo-x : (x>hi ? x-hi : 0.0);
    };
    const double dx=axis(p.x,box.lo.x,box.hi.x);
    const double dy=axis(p.y,box.lo.y,box.hi.y);
    const double dz=axis(p.z,box.lo.z,box.hi.z);
    return dx*dx+dy*dy+dz*dz;
}

class WallDistanceBvh {
public:
    explicit WallDistanceBvh(const WallSurface& surface) : surface_(surface) {
        validate_wall_distance_surface(surface_);
        indices_.resize(surface_.triangles.size());
        for(std::size_t i=0;i<indices_.size();++i) indices_[i]=i;
        nodes_.reserve(indices_.size()*2);
        build(0,indices_.size());
    }

    // The BVH stores a non-owning reference and must not bind a temporary.
    // Without this guard WallDistanceBvh(make_surface()) would leave a
    // dangling surface_ reference immediately after construction.
    WallDistanceBvh(WallSurface&&) = delete;
    WallDistanceBvh(const WallSurface&&) = delete;

    double nearest_distance(const WallDistanceVec3& p) const {
        validate_wall_distance_point(p);
        double best2=std::numeric_limits<double>::infinity();
        nearest(0,p,best2);
        return std::sqrt(best2);
    }

    double nearest_distance_within(const WallDistanceVec3& p,double threshold) const {
        validate_wall_distance_point(p);
        if (std::isnan(threshold))
            throw std::invalid_argument("wall distance search threshold is NaN");
        if(threshold<0.0) return std::numeric_limits<double>::infinity();
        double best2=threshold*threshold;
        bool found=false;
        nearest_within(0,p,best2,found);
        return found ? std::sqrt(best2) : std::numeric_limits<double>::infinity();
    }

    // Distance from p to the first wall intersection along a grid-face ray.
    // This is the correct geometric quantity for a cut Dirichlet face:
    // the boundary lies on the segment joining the fluid node to the solid
    // neighbour.  nearest_distance()/nearest_normal() are not sufficient
    // near edges/corners because the closest surface point need not lie on
    // that face-normal ray.
    double ray_distance(const WallDistanceVec3& p,
                        const WallDistanceVec3& direction,
                        double max_distance) const {
        validate_wall_distance_point(p);
        validate_wall_distance_point(direction);
        if (std::isnan(max_distance))
            throw std::invalid_argument("wall distance ray maximum is NaN");
        const double dn=wd_norm(direction);
        if(!(dn>1e-30) || !(max_distance>0.0)) return std::numeric_limits<double>::infinity();
        const WallDistanceVec3 d=direction*(1.0/dn);
        const auto cross=[](const WallDistanceVec3& a,const WallDistanceVec3& b) {
            return WallDistanceVec3{
                a.y*b.z-a.z*b.y,
                a.z*b.x-a.x*b.z,
                a.x*b.y-a.y*b.x
            };
        };
        double best=std::numeric_limits<double>::infinity();
        // A ray limited to a micro-scale cut cell must not inherit an absolute
        // 1e-12 length tolerance from a unit-sized coordinate convention.
        const double eps=1e-12*max_distance;

        // Traverse the existing BVH rather than testing every triangle for
        // every cut-face ray. Wall offsets are queried repeatedly during the
        // pseudo-time iterations, so the former O(n_triangles) scan dominated
        // the inner stencil work on refined meshes.
        const auto intersects_box=[&](const WallDistanceAabb& box) {
            double tmin=0.0, tmax=std::min(max_distance,best);
            // The triangle test deliberately accepts barycentric coordinates
            // within 1e-12 of an edge. Expand AABBs by a scale-aware spatial
            // tolerance too, otherwise a near-edge hit accepted by the exact
            // test could be pruned first (especially for axis-parallel rays).
            // ULP allowance at the coordinate scale, plus a local ray-length
            // tolerance. A fixed 1e-12 in physical units is scale dependent.
            const double coordinate_scale=std::max({
                std::abs(p.x),std::abs(p.y),std::abs(p.z),
                std::abs(box.lo.x),std::abs(box.lo.y),std::abs(box.lo.z),
                std::abs(box.hi.x),std::abs(box.hi.y),std::abs(box.hi.z)
            });
            const double spatial_eps=
                32.0*std::numeric_limits<double>::epsilon()*coordinate_scale
                + 1e-12*max_distance;
            const auto slab=[&](double origin,double direction,double lo,double hi) {
                lo-=spatial_eps;
                hi+=spatial_eps;
                if(std::abs(direction)<1e-30) return origin>=lo && origin<=hi;
                double a=(lo-origin)/direction, b=(hi-origin)/direction;
                if(a>b) std::swap(a,b);
                tmin=std::max(tmin,a);
                tmax=std::min(tmax,b);
                return tmin<=tmax+eps;
            };
            return slab(p.x,d.x,box.lo.x,box.hi.x)
                && slab(p.y,d.y,box.lo.y,box.hi.y)
                && slab(p.z,d.z,box.lo.z,box.hi.z)
                && tmax>=-eps && tmin<=max_distance+eps;
        };
        const auto visit=[&](auto&& self,std::size_t node_id)->void {
            const Node& node=nodes_[node_id];
            if(!intersects_box(node.box)) return;
            if(node.leaf) {
                for(std::size_t i=node.begin;i<node.end;++i) {
                    const auto& tri=surface_.triangles[indices_[i]];
                    const auto& v0=surface_.points[tri.v[0]];
                    const auto& v1=surface_.points[tri.v[1]];
                    const auto& v2=surface_.points[tri.v[2]];
                    const auto e1=v1-v0;
                    const auto e2=v2-v0;
                    const auto h=cross(d,e2);
                    const double a=wd_dot(e1,h);
                    // Moller-Trumbore determinant is an AREA. Reject by
                    // relative parallelism, not by a dimensionful constant:
                    // an ordinary 1e-8 m triangle has area ~1e-16 m^2.
                    const double area_scale=wd_norm(e1)*wd_norm(e2);
                    if(!(area_scale>0.0) ||
                       std::abs(a)<=32.0*std::numeric_limits<double>::epsilon()*area_scale)
                        continue;
                    const double inv_a=1.0/a;
                    const auto offset=p-v0;
                    const double u=inv_a*wd_dot(offset,h);
                    if(u < -1e-12 || u > 1.0+1e-12) continue;
                    const auto q=cross(offset,e1);
                    const double v=inv_a*wd_dot(d,q);
                    if(v < -1e-12 || u+v > 1.0+1e-12) continue;
                    const double t=inv_a*wd_dot(e2,q);
                    if(t>=-eps && t<=max_distance+eps)
                        best=std::min(best,std::max(0.0,t));
                }
                return;
            }
            const double dl=wall_distance_aabb_distance2(nodes_[node.left].box,p);
            const double dr=wall_distance_aabb_distance2(nodes_[node.right].box,p);
            if(dl<dr) { self(self,node.left); self(self,node.right); }
            else { self(self,node.right); self(self,node.left); }
        };
        visit(visit,0);
        return best;
    }

    std::size_t triangle_count() const { return surface_.triangles.size(); }
    std::size_t node_count() const { return nodes_.size(); }

    // F-W1 (N11 backlog, #480): count of nearest_normal() calls whose nearest
    // triangle has a degenerate (zero-area) normal, so the {1,0,0} fallback
    // was returned instead of a real surface normal. The fallback value and
    // direction are unchanged; this counter only makes the silent fallback
    // attributable by the caller. Per BVH instance, monotonic, not reset.
    //
    // Concurrency contract (audit of #865): all queries of a constructed
    // BVH are read-only, and this counter is the only mutable state. It is
    // a std::atomic incremented with relaxed ordering, so concurrent
    // const nearest_normal() calls on the same instance are well defined:
    // the counter equals the exact number of fallbacks after any storm of
    // calls, and the returned fallback normal is unaffected. Relaxed
    // ordering is sufficient because the counter is a diagnostic tally,
    // never a synchronization point. Note: making the counter atomic
    // deletes the implicit copy constructor/assignment of WallDistanceBvh;
    // no current caller copies an instance (construction from a
    // WallSurface plus const-reference use only).
    std::size_t degenerate_normal_fallbacks() const {
        return degenerate_normal_fallbacks_.load(std::memory_order_relaxed);
    }

    // Closest geometric point, calculated only at seed nodes by the
    // wall-point wave. This is NOT an exact BVH query at every grid node.
    WallDistanceVec3 nearest_point(const WallDistanceVec3& p) const {
        validate_wall_distance_point(p);
        double best2=std::numeric_limits<double>::infinity();
        std::size_t best=0;
        nearest_triangle(0,p,best2,best);
        const auto& t=surface_.triangles[best];
        return closest_point_on_triangle(p,surface_.points[t.v[0]],
            surface_.points[t.v[1]],surface_.points[t.v[2]]);
    }

    WallDistanceVec3 nearest_normal(const WallDistanceVec3& p) const {
        validate_wall_distance_point(p);
        double best2=std::numeric_limits<double>::infinity();
        std::size_t best=0;
        nearest_triangle(0,p,best2,best);
        const auto& t=surface_.triangles[best];
        const auto ab=surface_.points[t.v[1]]-surface_.points[t.v[0]];
        const auto ac=surface_.points[t.v[2]]-surface_.points[t.v[0]];
        const WallDistanceVec3 n{ab.y*ac.z-ab.z*ac.y,
                                 ab.z*ac.x-ab.x*ac.z,
                                 ab.x*ac.y-ab.y*ac.x};
        const double nn=wd_norm(n);
        if(nn>1e-30) return n*(1.0/nn);
        // Degenerate triangle (collinear vertices): the cross product is the
        // zero vector and no geometric normal exists. The historical
        // behaviour is preserved exactly (unit +x fallback); the counter
        // above is what makes the fallback observable (F-W1). Relaxed
        // fetch_add keeps the tally exact under concurrent const calls
        // (see the concurrency contract on degenerate_normal_fallbacks()).
        degenerate_normal_fallbacks_.fetch_add(1,std::memory_order_relaxed);
        return WallDistanceVec3{1.0,0.0,0.0};
    }

private:
    struct Node {
        WallDistanceAabb box{};
        std::size_t begin{0}, end{0};
        std::size_t left{std::numeric_limits<std::size_t>::max()};
        std::size_t right{std::numeric_limits<std::size_t>::max()};
        bool leaf{false};
    };

    const WallSurface& surface_;
    std::vector<std::size_t> indices_;
    std::vector<Node> nodes_;
    // F-W1: mutated through const nearest_normal() so the degenerate-normal
    // fallback stays observable without changing the const query contract.
    // Atomic (relaxed) so the const-query API is also well defined under
    // concurrent calls on one instance; see the contract note on
    // degenerate_normal_fallbacks().
    mutable std::atomic<std::size_t> degenerate_normal_fallbacks_{0};
    static constexpr std::size_t leaf_size_=4;

    WallDistanceAabb triangle_box(std::size_t ti) const {
        const auto& t=surface_.triangles[ti];
        WallDistanceAabb box;
        box=wall_distance_expand(box,surface_.points[t.v[0]]);
        box=wall_distance_expand(box,surface_.points[t.v[1]]);
        box=wall_distance_expand(box,surface_.points[t.v[2]]);
        return box;
    }

    WallDistanceVec3 triangle_centroid(std::size_t ti) const {
        const auto& t=surface_.triangles[ti];
        return (surface_.points[t.v[0]]+surface_.points[t.v[1]]+surface_.points[t.v[2]])*(1.0/3.0);
    }

    std::size_t build(std::size_t begin,std::size_t end) {
        const std::size_t node_id=nodes_.size();
        nodes_.push_back({});
        Node& node=nodes_.back();
        node.begin=begin; node.end=end;
        for(std::size_t i=begin;i<end;++i) {
            const auto box=triangle_box(indices_[i]);
            node.box=wall_distance_expand(node.box,box.lo);
            node.box=wall_distance_expand(node.box,box.hi);
        }
        const std::size_t count=end-begin;
        if(count<=leaf_size_) {
            node.leaf=true;
            return node_id;
        }
        const auto extent=node.box.hi-node.box.lo;
        int axis=0;
        if(extent.y>extent.x && extent.y>=extent.z) axis=1;
        else if(extent.z>extent.x && extent.z>extent.y) axis=2;
        const std::size_t mid=begin+count/2;
        auto coord=[axis](const WallDistanceVec3& p) {
            return axis==0?p.x:(axis==1?p.y:p.z);
        };
        std::nth_element(indices_.begin()+static_cast<std::ptrdiff_t>(begin),
                         indices_.begin()+static_cast<std::ptrdiff_t>(mid),
                         indices_.begin()+static_cast<std::ptrdiff_t>(end),
                         [&](std::size_t a,std::size_t b) {
                             return coord(triangle_centroid(a))<coord(triangle_centroid(b));
                         });
        const std::size_t left=build(begin,mid);
        const std::size_t right=build(mid,end);
        nodes_[node_id].left=left;
        nodes_[node_id].right=right;
        return node_id;
    }

    void nearest_triangle(std::size_t node_id,const WallDistanceVec3& p,
                          double& best2,std::size_t& best) const {
        const Node& node=nodes_[node_id];
        const double box_d2=wall_distance_aabb_distance2(node.box,p);
        if(box_d2>=best2) return;
        if(node.leaf) {
            for(std::size_t i=node.begin;i<node.end;++i) {
                const std::size_t ti=indices_[i];
                const auto& t=surface_.triangles[ti];
                const double d2=point_triangle_distance2(
                    p,surface_.points[t.v[0]],surface_.points[t.v[1]],surface_.points[t.v[2]]);
                if(d2<best2) { best2=d2; best=ti; }
            }
            return;
        }
        const double dl=wall_distance_aabb_distance2(nodes_[node.left].box,p);
        const double dr=wall_distance_aabb_distance2(nodes_[node.right].box,p);
        if(dl<dr) { nearest_triangle(node.left,p,best2,best); nearest_triangle(node.right,p,best2,best); }
        else { nearest_triangle(node.right,p,best2,best); nearest_triangle(node.left,p,best2,best); }
    }

    void nearest_within(std::size_t node_id,const WallDistanceVec3& p,
                         double& best2,bool& found) const {
        const Node& node=nodes_[node_id];
        const double box_d2=wall_distance_aabb_distance2(node.box,p);
        if(box_d2>best2) return;
        if(node.leaf) {
            for(std::size_t i=node.begin;i<node.end;++i) {
                const auto& t=surface_.triangles[indices_[i]];
                const double d2=point_triangle_distance2(
                    p,surface_.points[t.v[0]],surface_.points[t.v[1]],surface_.points[t.v[2]]);
                if(d2<=best2) {
                    best2=d2;
                    found=true;
                }
            }
            return;
        }
        const Node& left=nodes_[node.left];
        const Node& right=nodes_[node.right];
        const double dl=wall_distance_aabb_distance2(left.box,p);
        const double dr=wall_distance_aabb_distance2(right.box,p);
        if(dl<dr) {
            nearest_within(node.left,p,best2,found);
            nearest_within(node.right,p,best2,found);
        } else {
            nearest_within(node.right,p,best2,found);
            nearest_within(node.left,p,best2,found);
        }
    }

    void nearest(std::size_t node_id,const WallDistanceVec3& p,double& best2) const {
        const Node& node=nodes_[node_id];
        if(wall_distance_aabb_distance2(node.box,p)>=best2) return;
        if(node.leaf) {
            for(std::size_t i=node.begin;i<node.end;++i) {
                const auto& t=surface_.triangles[indices_[i]];
                best2=std::min(best2,point_triangle_distance2(
                    p,surface_.points[t.v[0]],surface_.points[t.v[1]],surface_.points[t.v[2]]));
            }
            return;
        }
        const Node& left=nodes_[node.left];
        const Node& right=nodes_[node.right];
        const double dl=wall_distance_aabb_distance2(left.box,p);
        const double dr=wall_distance_aabb_distance2(right.box,p);
        if(dl<dr) {
            nearest(node.left,p,best2);
            nearest(node.right,p,best2);
        } else {
            nearest(node.right,p,best2);
            nearest(node.left,p,best2);
        }
    }
};

inline double exact_point_distance(const WallSurface& s,const WallDistanceVec3& p) {
    validate_wall_distance_surface(s);
    validate_wall_distance_point(p);
    double d2=std::numeric_limits<double>::infinity();
    for(const auto& t:s.triangles) {
        d2=std::min(d2,point_triangle_distance2(p,s.points[t.v[0]],s.points[t.v[1]],s.points[t.v[2]]));
    }
    return std::sqrt(d2);
}

struct WallDistanceGrid {
    std::size_t nx{0}, ny{0}, nz{0};
    WallDistanceVec3 origin{};
    WallDistanceVec3 spacing{1.0,1.0,1.0};
    std::vector<WallDistanceVec3> points;
    std::vector<unsigned char> solid;
    std::vector<std::vector<std::size_t>> neighbours;

    std::size_t index(std::size_t i,std::size_t j,std::size_t k) const {
        return (k*ny+j)*nx+i;
    }
};

inline WallDistanceGrid make_wall_distance_grid(std::size_t nx,std::size_t ny,std::size_t nz,
                                                 const WallDistanceVec3& origin,
                                                 const WallDistanceVec3& spacing,
                                                 const std::function<bool(const WallDistanceVec3&)>& inside) {
    if(nx<3 || ny<3 || nz<3 ||
       !std::isfinite(spacing.x) || !std::isfinite(spacing.y) || !std::isfinite(spacing.z) ||
       !(spacing.x>0.0 && spacing.y>0.0 && spacing.z>0.0) ||
       !std::isfinite(origin.x) || !std::isfinite(origin.y) || !std::isfinite(origin.z) ||
       ny>std::numeric_limits<std::size_t>::max()/nx ||
       nz>std::numeric_limits<std::size_t>::max()/(nx*ny) || !inside)
        throw std::invalid_argument("wall distance grid: invalid dimensions, spacing or predicate");
    WallDistanceGrid g; g.nx=nx; g.ny=ny; g.nz=nz; g.origin=origin; g.spacing=spacing;
    const std::size_t n=nx*ny*nz;
    g.points.resize(n); g.solid.resize(n,0); g.neighbours.resize(n);
    for(std::size_t k=0;k<nz;++k) for(std::size_t j=0;j<ny;++j) for(std::size_t i=0;i<nx;++i) {
        const std::size_t id=g.index(i,j,k);
        g.points[id]={origin.x+spacing.x*static_cast<double>(i),
                      origin.y+spacing.y*static_cast<double>(j),
                      origin.z+spacing.z*static_cast<double>(k)};
        g.solid[id]=inside(g.points[id])?1:0;
        constexpr std::array<std::array<int,3>,6> dirs={{{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}}};
        for(const auto& d:dirs) {
            const long ii=static_cast<long>(i)+d[0], jj=static_cast<long>(j)+d[1], kk=static_cast<long>(k)+d[2];
            if(ii>=0 && jj>=0 && kk>=0 && ii<static_cast<long>(nx) && jj<static_cast<long>(ny) && kk<static_cast<long>(nz))
                g.neighbours[id].push_back(g.index(static_cast<std::size_t>(ii),static_cast<std::size_t>(jj),static_cast<std::size_t>(kk)));
        }
    }
    return g;
}

inline std::vector<double> exact_reference(const WallSurface& s,const WallDistanceGrid& g) {
    std::vector<double> d(g.points.size(),std::numeric_limits<double>::infinity());
    for(std::size_t i=0;i<g.points.size();++i) if(!g.solid[i]) d[i]=exact_point_distance(s,g.points[i]);
    return d;
}

inline std::vector<double> search_based_reference(const WallSurface& s,const WallDistanceGrid& g,double threshold) {
    // Exact surface search accelerated by a BVH. The threshold argument is
    // retained for API compatibility, but it must never switch the method to
    // a vertex-distance approximation: the wall-distance contract is exact
    // point-to-triangle distance for every fluid query point.
    (void)threshold;
    const WallDistanceBvh bvh(s);
    std::vector<double> d(g.points.size(),std::numeric_limits<double>::infinity());
    for(std::size_t i=0;i<g.points.size();++i)
        if(!g.solid[i]) d[i]=bvh.nearest_distance(g.points[i]);
    return d;
}

inline std::vector<std::size_t> wall_seed_nodes(const WallDistanceBvh& bvh,const WallDistanceGrid& g,double seed_width) {
    std::vector<std::size_t> seeds;
    for(std::size_t i=0;i<g.points.size();++i)
        if(!g.solid[i] && std::isfinite(bvh.nearest_distance_within(g.points[i],seed_width)))
            seeds.push_back(i);
    return seeds;
}

inline std::vector<std::size_t> wall_seed_nodes(const WallSurface& s,const WallDistanceGrid& g,double seed_width) {
    const WallDistanceBvh bvh(s);
    return wall_seed_nodes(bvh,g,seed_width);
}

// Propagate a nearest-wall POSITION, not a sum of axis-aligned grid-edge
// distances. The latter is a Manhattan/chamfer metric with non-vanishing
// angular bias under Cartesian refinement (observed 29-32% error on a cube).
// The new method performs BVH queries at seeds only; downstream nodes inherit
// candidate wall points over the fluid graph and measure straight-line distance
// to them. It remains a graph approximation: labels may not cross a disconnected
// component, and an exact BVH query at every node is still more reliable.
inline WallDistanceResult graph_wave(const WallSurface& s,const WallDistanceGrid& g,bool directional) {
    const double seed_radius=1.6*std::max({g.spacing.x,g.spacing.y,g.spacing.z});
    const WallDistanceBvh bvh(s);
    const auto seeds=wall_seed_nodes(bvh,g,seed_radius);
    std::vector<double> d(g.points.size(),std::numeric_limits<double>::infinity());
    std::vector<WallDistanceVec3> wall_point(g.points.size());
    std::vector<WallDistanceVec3> wall_normal(g.points.size());
    using Item=std::pair<double,std::size_t>;
    std::priority_queue<Item,std::vector<Item>,std::greater<Item>> q;
    for(const auto id:seeds) {
        wall_point[id]=bvh.nearest_point(g.points[id]);
        if(directional) wall_normal[id]=bvh.nearest_normal(g.points[id]);
        d[id]=wd_norm(g.points[id]-wall_point[id]);
        q.push({d[id],id});
    }
    while(!q.empty()) {
        const auto [du,u]=q.top(); q.pop();
        if(du!=d[u]) continue;
        for(const auto v:g.neighbours[u]) {
            if(g.solid[v]) continue;
            const auto delta=g.points[v]-wall_point[u];
            const double length=wd_norm(delta);
            double candidate=length;
            if(directional && length>0.0) {
                // This anisotropic metric is DELIBERATELY not Euclidean wall
                // distance; tag it separately in the benchmark and do not use
                // it as SST wall-normal distance without its own validation.
                const double alignment=std::clamp(
                    std::abs(wd_dot(delta,wall_normal[u]))/length,0.0,1.0);
                candidate*=1.0+0.15*(1.0-alignment);
            }
            if(std::isfinite(candidate) && (!std::isfinite(d[v]) || candidate<d[v]-1e-14*std::max(1.0,d[v]))) {
                d[v]=candidate;
                wall_point[v]=wall_point[u];
                if(directional) wall_normal[v]=wall_normal[u];
                q.push({candidate,v});
            }
        }
    }
    WallDistanceResult r;
    r.distance=std::move(d);
    r.valid.assign(g.points.size(),1);
    r.method=directional?"directional_mesh_wave":"mesh_wave";
    r.iterations=0;
    r.exact_wall_seed_samples=seeds.size();
    r.nearest_normal_fallbacks=bvh.degenerate_normal_fallbacks();
    return r;
}

inline double poisson_wall_offset(const WallDistanceBvh& bvh,
                                  const WallDistanceVec3& p,
                                  const WallDistanceVec3& q,
                                  double h);

// Per-axis 1D Shortley-Weller stencil (Shortley & Weller 1938).
//
// For a fluid node P with a neighbour on each side of the axis, each
// neighbour is one of:
//   - absent (outside the grid): homogeneous Neumann, drop that side
//     entirely (matches the pre-existing outer-boundary treatment);
//   - fluid: distance = grid spacing h, value = f[q];
//   - solid (wall): distance = delta (BVH ray, clamped to
//     wall_offset_relative_floor*h), value = phi_wall = 0.
//
// When both sides are present, the true 2nd-order irregular-boundary
// stencil is
//     f''_P = 2/(h_-*(h_-+h_+)) * f_-
//           + 2/(h_+*(h_-+h_+)) * f_+
//           - 2/(h_-*h_+)       * f_P
// which is exact for a quadratic and reduces to (f_- + f_+ - 2 f_P)/h^2
// when h_- = h_+ = h.
//
// The previous per-face stencil (-f_P/(h*delta) on a solid face plus
// (f_q - f_P)/h^2 on the opposite fluid face) is inconsistent when
// delta != h: its relative error on the coefficient is (1 - delta/h)/2,
// independent of h. This produced ~97% L2 error on the complex wing-body
// benchmark. Tracked in #466.
//
// When only one side is present (grid edge), fall back to the one-sided
// per-face contribution so the outer-boundary treatment is unchanged.
inline double poisson_wall_offset(const WallDistanceBvh& bvh,
                                      const WallDistanceVec3& p,
                                      const WallDistanceVec3& q,
                                      double h);

namespace poisson_stencil_detail {

struct AxisNeighbour {
    bool present{false};
    double distance{0.0};  // h for fluid, delta for solid, ignored if !present
    double value{0.0};     // f[q] for fluid, 0 for solid (wall Dirichlet)
};


inline AxisNeighbour classify_neighbour(const WallDistanceBvh& bvh,
                                        const std::vector<double>& f,
                                        const WallDistanceGrid& g,
                                        const WallDistanceVec3& p,
                                        std::size_t q, bool exists, double h) {
    AxisNeighbour out;
    if (!exists) return out;
    if (g.solid[q]) {
        out.present = true;
        out.distance = poisson_wall_offset(bvh, p, g.points[q], h);
        out.value = 0.0;
    } else if (std::isfinite(f[q])) {
        out.present = true;
        out.distance = h;
        out.value = f[q];
    }
    return out;
}

// Contribution of one axis to the Laplacian at f[id].
inline double axis_laplacian(const AxisNeighbour& m,
                             const AxisNeighbour& p,
                             double h, double f_id) {
    if (m.present && p.present) {
        // Shortley-Weller 2nd-order irregular stencil.
        const double sum = m.distance + p.distance;
        return 2.0 * (m.value / (m.distance * sum)
                      + p.value / (p.distance * sum)
                      - f_id  / (m.distance * p.distance));
    }
    if (m.present) return (m.value - f_id) / (h * m.distance);
    if (p.present) return (p.value - f_id) / (h * p.distance);
    return 0.0;
}

// Contribution of one axis to the diagonal of A = -Laplacian.
inline double axis_diagonal(const AxisNeighbour& m,
                            const AxisNeighbour& p,
                            double h) {
    if (m.present && p.present) return 2.0 / (m.distance * p.distance);
    if (m.present) return 1.0 / (h * m.distance);
    if (p.present) return 1.0 / (h * p.distance);
    return 0.0;
}

// 2nd-order gradient at f_P for asymmetric neighbour distances.
//
// Derived by eliminating f''(P) from a two-point Taylor expansion at
// distances h_- and h_+ (each either the grid spacing h for a fluid
// neighbour or the wall offset delta for a solid neighbour):
//
//   f'(P) = [(h_+^2 - h_-^2)*f_P - h_+^2*f_- + h_-^2*f_+]
//         / [h_- * h_+ * (h_- + h_+)]
//
// Reduces to the standard centred difference (f_+ - f_-)/(2h) when
// h_- = h_+ = h, and to the correct O(h^2) one-sided cut-face formula
// when one side is a wall at distance delta. This is the gradient
// analogue of axis_laplacian above and must be used in the distance
// reconstruction d = sqrt(|grad phi|^2 + 2 phi) - |grad phi|, because
// that formula amplifies gradient error 1:1 into the reconstructed
// distance near the wall.
//
// The previous per-face gradient used -f_P/delta one-sided at cut
// cells, which is O(1) accurate as delta shrinks and produced ~713%
// near-wall error on the complex wing-body benchmark. Tracked in #466.
inline double axis_gradient(const AxisNeighbour& m,
                            const AxisNeighbour& p,
                            double h, double f_id) {
    if (m.present && p.present) {
        const double hm = m.distance;
        const double hp = p.distance;
        const double sum = hm + hp;
        return ((hp*hp - hm*hm) * f_id
                - hp*hp * m.value
                + hm*hm * p.value)
             / (hm * hp * sum);
    }
    if (m.present) return (f_id - m.value) / m.distance;
    if (p.present) return (p.value - f_id) / p.distance;
    (void)h;
    return 0.0;
}

} // namespace poisson_stencil_detail

// Immutable per-grid cache for cut-face offsets used by iterative transport
// stencils. Geometry, solid mask and spacing are fixed during a solve, so
// these values need not be recomputed by BVH ray queries on every iteration.
class WallDistanceCutFaceOffsetCache {
public:
    WallDistanceCutFaceOffsetCache(const WallDistanceBvh& bvh,
                                   const WallDistanceGrid& g)
        : node_offset_index_(g.points.size(), invalid_index),
          spacing_{{g.spacing.x,g.spacing.y,g.spacing.z}} {
        for(std::size_t id=0; id<g.points.size(); ++id) {
            if(g.solid[id]) continue;
            const std::size_t k=id/(g.nx*g.ny), rem=id%(g.nx*g.ny);
            const std::size_t j=rem/g.nx, i=rem%g.nx;
            const auto fill=[&](std::size_t slot,std::size_t q,bool exists,double h) {
                if(!exists || !g.solid[q]) return;
                if(node_offset_index_[id]==invalid_index) {
                    node_offset_index_[id]=offsets_.size();
                    offsets_.push_back({{g.spacing.x,g.spacing.x,g.spacing.y,
                                         g.spacing.y,g.spacing.z,g.spacing.z}});
                }
                offsets_[node_offset_index_[id]][slot]=
                    poisson_wall_offset(bvh,g.points[id],g.points[q],h);
            };
            fill(0,i>0?g.index(i-1,j,k):0,i>0,g.spacing.x);
            fill(1,i+1<g.nx?g.index(i+1,j,k):0,i+1<g.nx,g.spacing.x);
            fill(2,j>0?g.index(i,j-1,k):0,j>0,g.spacing.y);
            fill(3,j+1<g.ny?g.index(i,j+1,k):0,j+1<g.ny,g.spacing.y);
            fill(4,k>0?g.index(i,j,k-1):0,k>0,g.spacing.z);
            fill(5,k+1<g.nz?g.index(i,j,k+1):0,k+1<g.nz,g.spacing.z);
        }
    }

    double delta(std::size_t id,std::size_t face) const {
        const std::size_t index=node_offset_index_[id];
        return index==invalid_index ? spacing_[face/2] : offsets_[index][face];
    }

    std::size_t cut_node_count() const { return offsets_.size(); }

    std::size_t storage_bytes() const {
        return node_offset_index_.capacity()*sizeof(std::size_t)
             + offsets_.capacity()*sizeof(std::array<double,6>);
    }

private:
    static constexpr std::size_t invalid_index=std::numeric_limits<std::size_t>::max();
    std::vector<std::size_t> node_offset_index_;
    std::vector<std::array<double,6>> offsets_;
    std::array<double,3> spacing_;
};





inline double eikonal_update(const std::array<double,3>& a,
                                  const std::array<double,3>& h,
                                  double rhs) {
    if(rhs<=0.0) return 0.0;
    std::array<std::pair<double,double>,3> v{};
    std::size_t n=0;
    for(std::size_t q=0;q<3;++q) if(std::isfinite(a[q]) && h[q]>0.0) v[n++]={a[q],h[q]};
    if(n==0) return std::numeric_limits<double>::infinity();
    // n<=3 by construction.  Use a bounded insertion sort instead of
    // std::sort on a fixed-size array; GCC otherwise emits a spurious
    // -Warray-bounds warning after aggressive inlining of the 3-element case.
    for(std::size_t q=1;q<n;++q) {
        auto key=v[q];
        std::size_t j=q;
        while(j>0 && key.first<v[j-1].first) {
            v[j]=v[j-1];
            --j;
        }
        v[j]=key;
    }
    double A=0.0,B=0.0,C=-rhs*rhs;
    double x=v[0].first+v[0].second*rhs;
    for(std::size_t m=0;m<n;++m) {
        const double ai=v[m].first, hi=v[m].second;
        A+=1.0/(hi*hi); B+=-2.0*ai/(hi*hi); C+=ai*ai/(hi*hi);
        const double disc=std::max(0.0,B*B-4.0*A*C);
        x=(-B+std::sqrt(disc))/(2.0*A);
        if(m+1==n || x<=v[m+1].first) return x;
    }
    return x;
}

inline std::vector<double> eikonal_fast_sweep(const WallDistanceBvh& bvh,const WallDistanceGrid& g,
                                               std::size_t max_iter,std::size_t* used_iter=nullptr) {
    const double h=std::min({g.spacing.x,g.spacing.y,g.spacing.z});
    const auto seeds=wall_seed_nodes(bvh,g,1.6*std::max({g.spacing.x,g.spacing.y,g.spacing.z}));
    std::vector<unsigned char> fixed(g.points.size(),0);
    std::vector<double> d(g.points.size(),std::numeric_limits<double>::infinity());
    for(auto id:seeds) { d[id]=bvh.nearest_distance(g.points[id]); fixed[id]=1; }
    const std::array<int,2> signs={-1,1};
    std::size_t it_used=max_iter;
    for(std::size_t it=0;it<max_iter;++it) {
        double max_change=0.0;
        for(int sx:signs) for(int sy:signs) for(int sz:signs)
            for(std::size_t kk=0;kk<g.nz;++kk) for(std::size_t jj=0;jj<g.ny;++jj) for(std::size_t ii=0;ii<g.nx;++ii) {
                const std::size_t i=sx>0?ii:g.nx-1-ii, j=sy>0?jj:g.ny-1-jj, k=sz>0?kk:g.nz-1-kk;
                const std::size_t id=g.index(i,j,k);
                if(g.solid[id] || fixed[id]) continue;
                std::array<double,3> a={std::numeric_limits<double>::infinity(),
                                        std::numeric_limits<double>::infinity(),
                                        std::numeric_limits<double>::infinity()};
                if(i>0) a[0]=std::min(a[0],d[g.index(i-1,j,k)]);
                if(i+1<g.nx) a[0]=std::min(a[0],d[g.index(i+1,j,k)]);
                if(j>0) a[1]=std::min(a[1],d[g.index(i,j-1,k)]);
                if(j+1<g.ny) a[1]=std::min(a[1],d[g.index(i,j+1,k)]);
                if(k>0) a[2]=std::min(a[2],d[g.index(i,j,k-1)]);
                if(k+1<g.nz) a[2]=std::min(a[2],d[g.index(i,j,k+1)]);
                const double cand=eikonal_update(a,{g.spacing.x,g.spacing.y,g.spacing.z},1.0);
                if(std::isfinite(cand) && (!std::isfinite(d[id]) || cand<d[id])) {
                    const double old=d[id]; d[id]=cand;
                    if(std::isfinite(old)) max_change=std::max(max_change,std::abs(cand-old));
                    else max_change=std::max(max_change,cand);
                }
            }
        if(max_change<1e-10*h) { it_used=it+1; break; }
    }
    if(used_iter) *used_iter=it_used;
    return d;
}

inline std::vector<double> eikonal_fast_sweep(const WallSurface& s,const WallDistanceGrid& g,
                                               std::size_t max_iter,std::size_t* used_iter=nullptr) {
    const WallDistanceBvh bvh(s);
    return eikonal_fast_sweep(bvh,g,max_iter,used_iter);
}

// An upwind, locally second-order fast-sweeping solution of |grad d|=1.
// Smooth, causal axes use (3*d_i-4*d_1+d_2)/(2*h); near singularities,
// medial axes, boundaries and uncertain characteristics the update falls
// back to the monotone first-order Godunov formula. Near-wall seeds are
// evaluated by the exact surface BVH (not by a grid vertex approximation).
// This method remains APPROXIMATE and requires independent accuracy testing.
inline std::vector<double> second_order_eikonal_fast_sweep(
    const WallSurface& surface, const WallDistanceGrid& grid,
    std::size_t max_sweeps = 100,
    std::size_t* used_sweeps = nullptr)
{
    if (grid.points.size() != grid.nx * grid.ny * grid.nz ||
        grid.solid.size() != grid.points.size() ||
        grid.nx < 2 || grid.ny < 2 || grid.nz < 2 ||
        !(std::isfinite(grid.spacing.x) && grid.spacing.x > 0.0) ||
        !(std::isfinite(grid.spacing.y) && grid.spacing.y > 0.0) ||
        !(std::isfinite(grid.spacing.z) && grid.spacing.z > 0.0) ||
        max_sweeps == 0)
        throw std::invalid_argument("second_order_eikonal_fast_sweep: invalid grid or budget");

    const WallDistanceBvh bvh(surface);
    const double h_min = std::min({grid.spacing.x,grid.spacing.y,grid.spacing.z});
    const auto seeds = wall_seed_nodes(bvh,grid,1.6*std::max({grid.spacing.x,grid.spacing.y,grid.spacing.z}));
    if (seeds.empty())
        throw std::invalid_argument("second_order_eikonal_fast_sweep: no wall seeds");

    const double inf = std::numeric_limits<double>::infinity();
    const std::size_t n = grid.points.size();
    std::vector<double> distance(n,inf);
    std::vector<unsigned char> fixed(n,0);
    for (const auto id : seeds) {
        distance[id] = bvh.nearest_distance(grid.points[id]);
        fixed[id] = 1;
    }
    const std::array<int,2> directions = {1,-1};
    std::size_t used = max_sweeps;
    for (std::size_t sweep = 0; sweep < max_sweeps; ++sweep) {
        double max_change = 0.0;
        for (int sx : directions) for (int sy : directions) for (int sz : directions)
            for (std::size_t kk = 0; kk < grid.nz; ++kk)
                for (std::size_t jj = 0; jj < grid.ny; ++jj)
                    for (std::size_t ii = 0; ii < grid.nx; ++ii) {
                        const std::size_t i = sx > 0 ? ii : grid.nx-1-ii;
                        const std::size_t j = sy > 0 ? jj : grid.ny-1-jj;
                        const std::size_t k = sz > 0 ? kk : grid.nz-1-kk;
                        const std::size_t id = grid.index(i,j,k);
                        if (grid.solid[id] || fixed[id]) continue;
                        std::array<double,3> a = {inf,inf,inf};
                        std::array<double,3> h = {grid.spacing.x,grid.spacing.y,grid.spacing.z};
                        for (std::size_t axis = 0; axis < 3; ++axis) {
                            const std::size_t pos = axis == 0 ? i : (axis == 1 ? j : k);
                            const std::size_t max_pos = axis == 0 ? grid.nx : (axis == 1 ? grid.ny : grid.nz);
                            const std::size_t stride = axis == 0 ? 1 : (axis == 1 ? grid.nx : grid.nx*grid.ny);
                            const double minus = pos > 0 && !grid.solid[id-stride] ? distance[id-stride] : inf;
                            const double plus = pos+1 < max_pos && !grid.solid[id+stride] ? distance[id+stride] : inf;
                            const bool use_minus = minus <= plus;
                            const double d1 = use_minus ? minus : plus;
                            if (!std::isfinite(d1)) continue;
                            a[axis] = d1;
                            const bool second_available = use_minus ? pos >= 2 : pos+2 < max_pos;
                            if (!second_available) continue;
                            const std::size_t id2 = use_minus ? id-2*stride : id+2*stride;
                            if (grid.solid[id2] || !std::isfinite(distance[id2])) continue;
                            const double d2 = distance[id2];
                            if (d2 > d1) continue; // don't cross a ridge / reverse causality
                            const double extrapolated = (4.0*d1-d2)/3.0;
                            if (!std::isfinite(extrapolated)) continue;
                            a[axis] = extrapolated;
                            h[axis] *= 2.0/3.0;
                        }
                        double candidate = eikonal_update(a,h,1.0);
                        if (std::isfinite(candidate) && candidate >= 0.0 &&
                            (!std::isfinite(distance[id]) ||
                             std::abs(candidate-distance[id]) > 1e-14*h_min)) {
                            const double old = distance[id];
                            distance[id] = candidate;
                            max_change = std::max(max_change,
                                std::isfinite(old) ? std::abs(candidate-old) : candidate);
                        }
                    }
        if (max_change < 1e-11*h_min) { used = sweep+1; break; }
    }
    if (used_sweeps) *used_sweeps = used;
    return distance;
}

// Discrete Eikonal residual for the same second-order upwind stencil as the
// selectable fast sweeping update.  Never certify it with the first-order
// Godunov residual (the two discretizations differ at a smooth node).
inline double second_order_eikonal_residual_inf(
        const std::vector<double>& distance,const WallDistanceGrid& grid,
        const std::vector<unsigned char>& fixed) {
    if(distance.size()!=grid.points.size() || fixed.size()!=distance.size())
        throw std::invalid_argument("second-order Eikonal residual: size mismatch");
    double maximum=0.0;
    std::size_t active=0;
    const double inf=std::numeric_limits<double>::infinity();
    for(std::size_t k=0;k<grid.nz;++k)
    for(std::size_t j=0;j<grid.ny;++j)
    for(std::size_t i=0;i<grid.nx;++i) {
        const auto id=grid.index(i,j,k);
        if(grid.solid[id]) continue;
        if(!std::isfinite(distance[id]) || distance[id]<0.0) return inf;
        if(fixed[id]) continue;
        ++active;
        std::array<double,3> a={inf,inf,inf};
        std::array<double,3> h={grid.spacing.x,grid.spacing.y,grid.spacing.z};
        for(std::size_t axis=0;axis<3;++axis) {
            const auto pos=axis==0?i:(axis==1?j:k);
            const auto count=axis==0?grid.nx:(axis==1?grid.ny:grid.nz);
            const auto stride=axis==0?1:(axis==1?grid.nx:grid.nx*grid.ny);
            const double minus=pos>0 && !grid.solid[id-stride] ? distance[id-stride] : inf;
            const double plus=pos+1<count && !grid.solid[id+stride] ? distance[id+stride] : inf;
            const bool use_minus=minus<=plus;
            const double d1=use_minus?minus:plus;
            if(!std::isfinite(d1)) continue;
            a[axis]=d1;
            if(use_minus?pos<2:pos+2>=count) continue;
            const auto q=use_minus?id-2*stride:id+2*stride;
            if(grid.solid[q] || !std::isfinite(distance[q]) || distance[q]>d1) continue;
            a[axis]=(4.0*d1-distance[q])/3.0;
            h[axis]*=2.0/3.0;
        }
        double sum=0.0;
        for(std::size_t axis=0;axis<3;++axis) if(std::isfinite(a[axis])) {
            const double slope=std::max(0.0,(distance[id]-a[axis])/h[axis]);
            sum+=slope*slope;
        }
        maximum=std::max(maximum,std::abs(std::sqrt(sum)-1.0));
    }
    return active>0 ? maximum : inf;
}

inline double laplacian_at(const std::vector<double>& f,const WallDistanceGrid& g,
                           std::size_t id) {
    // Finite-volume-compatible seven-point operator on the active fluid graph.
    //
    // Every fluid-fluid or fluid-solid face contributes exactly once with
    // weight 1/h^2.  A missing outer neighbour is a zero-flux Neumann face and
    // therefore contributes nothing.  This is deliberately different from
    // the old mirrored-ghost stencil (2*(f_nb-f_i)): that stencil makes the
    // matrix non-symmetric at an outer boundary (boundary row -2/h^2 versus
    // interior row -1/h^2), so it is not a valid Euclidean-inner-product PCG
    // operator.
    const std::size_t k=id/(g.nx*g.ny), rem=id%(g.nx*g.ny), j=rem/g.nx, i=rem%g.nx;
    double l=0.0;
    auto add_face=[&](std::size_t q,bool exists,double h) {
        if(!exists) return; // homogeneous Neumann: zero flux
        const double w=1.0/(h*h);
        const double fq=g.solid[q] ? 0.0 : f[q];
        if(std::isfinite(fq)) l+=(fq-f[id])*w;
    };
    const std::size_t xm=i>0?g.index(i-1,j,k):0, xp=i+1<g.nx?g.index(i+1,j,k):0;
    const std::size_t ym=j>0?g.index(i,j-1,k):0, yp=j+1<g.ny?g.index(i,j+1,k):0;
    const std::size_t zm=k>0?g.index(i,j,k-1):0, zp=k+1<g.nz?g.index(i,j,k+1):0;
    add_face(xm,i>0,g.spacing.x); add_face(xp,i+1<g.nx,g.spacing.x);
    add_face(ym,j>0,g.spacing.y); add_face(yp,j+1<g.ny,g.spacing.y);
    add_face(zm,k>0,g.spacing.z); add_face(zp,k+1<g.nz,g.spacing.z);
    return l;
}

// BVH-aware laplacian used by the Hamilton-Jacobi and hybrid pseudo-time
// integrators. Wall neighbours contribute a Dirichlet zero-value flux at
// distance delta rather than at grid distance h. Shares the same
// Shortley-Weller irregular stencil as poisson_laplacian_at for
// consistency between the elliptic solve and the pseudo-time relaxation.
inline double laplacian_at(const WallDistanceBvh& bvh,
                           const std::vector<double>& f,
                           const WallDistanceGrid& g,
                           std::size_t id) {
    using poisson_stencil_detail::classify_neighbour;
    using poisson_stencil_detail::axis_laplacian;
    const std::size_t k=id/(g.nx*g.ny), rem=id%(g.nx*g.ny), j=rem/g.nx, i=rem%g.nx;
    const auto& p=g.points[id];
    const std::size_t xm=i>0?g.index(i-1,j,k):0, xp=i+1<g.nx?g.index(i+1,j,k):0;
    const std::size_t ym=j>0?g.index(i,j-1,k):0, yp=j+1<g.ny?g.index(i,j+1,k):0;
    const std::size_t zm=k>0?g.index(i,j,k-1):0, zp=k+1<g.nz?g.index(i,j,k+1):0;
    return axis_laplacian(classify_neighbour(bvh,f,g,p,xm,i>0,g.spacing.x),
                          classify_neighbour(bvh,f,g,p,xp,i+1<g.nx,g.spacing.x),
                          g.spacing.x,f[id])
         + axis_laplacian(classify_neighbour(bvh,f,g,p,ym,j>0,g.spacing.y),
                          classify_neighbour(bvh,f,g,p,yp,j+1<g.ny,g.spacing.y),
                          g.spacing.y,f[id])
         + axis_laplacian(classify_neighbour(bvh,f,g,p,zm,k>0,g.spacing.z),
                          classify_neighbour(bvh,f,g,p,zp,k+1<g.nz,g.spacing.z),
                          g.spacing.z,f[id]);
}

inline double godunov_gradient_at(const WallDistanceBvh& bvh,
                                  const std::vector<double>& d,const WallDistanceGrid& g,
                                  std::size_t id,
                                  const WallDistanceCutFaceOffsetCache* offsets=nullptr) {
    const std::size_t k=id/(g.nx*g.ny), rem=id%(g.nx*g.ny), j=rem/g.nx, i=rem%g.nx;
    auto component=[&](int axis)->double {
        double dm=0.0, dp=0.0;
        auto face=[&](std::size_t q,bool minus_side,double hh,std::size_t face_index) {
            if(g.solid[q]) {
                const double delta=offsets ? offsets->delta(id,face_index)
                                           : poisson_wall_offset(bvh,g.points[id],g.points[q],hh);
                if(delta>0.0 && std::isfinite(delta)) {
                    if(minus_side) dm=d[id]/delta;
                    else dp=-d[id]/delta;
                }
            } else if(std::isfinite(d[q])) {
                if(minus_side) dm=(d[id]-d[q])/hh;
                else dp=(d[q]-d[id])/hh;
            }
        };
        if(axis==0) {
            if(i>0) face(g.index(i-1,j,k),true,g.spacing.x,0);
            if(i+1<g.nx) face(g.index(i+1,j,k),false,g.spacing.x,1);
        } else if(axis==1) {
            if(j>0) face(g.index(i,j-1,k),true,g.spacing.y,2);
            if(j+1<g.ny) face(g.index(i,j+1,k),false,g.spacing.y,3);
        } else {
            if(k>0) face(g.index(i,j,k-1),true,g.spacing.z,4);
            if(k+1<g.nz) face(g.index(i,j,k+1),false,g.spacing.z,5);
        }
        // The upwind Eikonal Hamiltonian chooses one direction per axis.
        // Adding both squared slopes double-counts a medial ridge and
        // disagrees with eikonal_update(), which uses the nearest neighbour.
        return std::max({dm,-dp,0.0});
    };
    const double gx=component(0), gy=component(1), gz=component(2);
    return std::sqrt(gx*gx+gy*gy+gz*gz);
}

inline double godunov_gradient_at(const std::vector<double>& d,const WallDistanceGrid& g,
                                  std::size_t id) {
    const std::size_t k=id/(g.nx*g.ny), rem=id%(g.nx*g.ny), j=rem/g.nx, i=rem%g.nx;
    auto component=[&](int axis)->double {
        double dm=0.0, dp=0.0;
        if(axis==0) {
            if(i>0) {
                const auto m=g.index(i-1,j,k);
                if(g.solid[m]) dm=d[id]/g.spacing.x;
                else if(std::isfinite(d[m])) dm=(d[id]-d[m])/g.spacing.x;
            }
            if(i+1<g.nx) {
                const auto p=g.index(i+1,j,k);
                if(g.solid[p]) dp=-d[id]/g.spacing.x;
                else if(std::isfinite(d[p])) dp=(d[p]-d[id])/g.spacing.x;
            }
        } else if(axis==1) {
            if(j>0) {
                const auto m=g.index(i,j-1,k);
                if(g.solid[m]) dm=d[id]/g.spacing.y;
                else if(std::isfinite(d[m])) dm=(d[id]-d[m])/g.spacing.y;
            }
            if(j+1<g.ny) {
                const auto p=g.index(i,j+1,k);
                if(g.solid[p]) dp=-d[id]/g.spacing.y;
                else if(std::isfinite(d[p])) dp=(d[p]-d[id])/g.spacing.y;
            }
        } else {
            if(k>0) {
                const auto m=g.index(i,j,k-1);
                if(g.solid[m]) dm=d[id]/g.spacing.z;
                else if(std::isfinite(d[m])) dm=(d[id]-d[m])/g.spacing.z;
            }
            if(k+1<g.nz) {
                const auto p=g.index(i,j,k+1);
                if(g.solid[p]) dp=-d[id]/g.spacing.z;
                else if(std::isfinite(d[p])) dp=(d[p]-d[id])/g.spacing.z;
            }
        }
        // The upwind Eikonal Hamiltonian chooses one direction per axis.
        // Adding both squared slopes double-counts a medial ridge and
        // disagrees with eikonal_update(), which uses the nearest neighbour.
        return std::max({dm,-dp,0.0});
    };
    const double gx=component(0), gy=component(1), gz=component(2);
    return std::sqrt(gx*gx+gy*gy+gz*gz);
}


inline double laplacian_at(const WallDistanceBvh& bvh,
                           const std::vector<double>& f,
                           const WallDistanceGrid& g,
                           std::size_t id,
                           const WallDistanceCutFaceOffsetCache& offsets) {
    using poisson_stencil_detail::AxisNeighbour;
    using poisson_stencil_detail::axis_laplacian;
    const std::size_t k=id/(g.nx*g.ny), rem=id%(g.nx*g.ny), j=rem/g.nx, i=rem%g.nx;
    const auto side=[&](std::size_t q,bool exists,double h,std::size_t face) {
        AxisNeighbour out;
        if(!exists) return out;
        if(g.solid[q]) {
            out.present=true;
            out.distance=offsets.delta(id,face);
            out.value=0.0;
        } else if(std::isfinite(f[q])) {
            out.present=true;
            out.distance=h;
            out.value=f[q];
        }
        return out;
    };
    (void)bvh;
    const auto xm=i>0?g.index(i-1,j,k):0, xp=i+1<g.nx?g.index(i+1,j,k):0;
    const auto ym=j>0?g.index(i,j-1,k):0, yp=j+1<g.ny?g.index(i,j+1,k):0;
    const auto zm=k>0?g.index(i,j,k-1):0, zp=k+1<g.nz?g.index(i,j,k+1):0;
    return axis_laplacian(side(xm,i>0,g.spacing.x,0),side(xp,i+1<g.nx,g.spacing.x,1),g.spacing.x,f[id])
         + axis_laplacian(side(ym,j>0,g.spacing.y,2),side(yp,j+1<g.ny,g.spacing.y,3),g.spacing.y,f[id])
         + axis_laplacian(side(zm,k>0,g.spacing.z,4),side(zp,k+1<g.nz,g.spacing.z,5),g.spacing.z,f[id]);
}

// For DISTANCE transport, a missing outer-domain neighbour means free
// extrapolation of the wall distance (zero second derivative), not the
// homogeneous-Neumann condition appropriate for the *Poisson potential*.
// A one-sided Neumann Laplacian gave a spurious -1/h for the exact plane
// d(x)=x at the outflow boundary and contaminated H-J / hybrid throughout
// the domain. Keep Poisson's Neumann operator unchanged.
inline double transport_laplacian_at(const WallDistanceBvh& bvh,
        const std::vector<double>& f,const WallDistanceGrid& g,std::size_t id,
        const WallDistanceCutFaceOffsetCache* offsets=nullptr) {
    using poisson_stencil_detail::AxisNeighbour;
    using poisson_stencil_detail::axis_laplacian;
    const std::size_t k=id/(g.nx*g.ny),rem=id%(g.nx*g.ny),j=rem/g.nx,i=rem%g.nx;
    const auto side=[&](std::size_t q,std::size_t face,double h) {
        AxisNeighbour out;
        out.present=true;
        out.distance=g.solid[q] ? (offsets ? offsets->delta(id,face) :
            poisson_wall_offset(bvh,g.points[id],g.points[q],h)) : h;
        out.value=g.solid[q]?0.0:f[q];
        return out;
    };
    double sum=0.0;
    if(i>0 && i+1<g.nx)
        sum+=axis_laplacian(side(g.index(i-1,j,k),0,g.spacing.x),
            side(g.index(i+1,j,k),1,g.spacing.x),g.spacing.x,f[id]);
    if(j>0 && j+1<g.ny)
        sum+=axis_laplacian(side(g.index(i,j-1,k),2,g.spacing.y),
            side(g.index(i,j+1,k),3,g.spacing.y),g.spacing.y,f[id]);
    if(k>0 && k+1<g.nz)
        sum+=axis_laplacian(side(g.index(i,j,k-1),4,g.spacing.z),
            side(g.index(i,j,k+1),5,g.spacing.z),g.spacing.z,f[id]);
    return sum;
}

// Dirichlet data for a distance PDE at the finite artificial outer boundary.
// The wall seed band fixes data at the inner boundary; without independent
// outer data the regularized distance transport has an ill-posed truncation:
// homogeneous-Neumann at outflow forces a plane d=x to have zero wall-normal
// slope, although |grad(d)| must be one.  BVH here is only queried at
// OUTER BOUNDARY points (O(surface area)), never substituted into the
// transport solution at interior points.  Every anchored point is marked
// fixed and excluded from the PDE residual test.
inline std::size_t set_distance_outer_boundary(const WallDistanceBvh& bvh,
        const WallDistanceGrid& g,std::vector<double>& distance,
        std::vector<unsigned char>& fixed) {
    std::size_t count=0;
    for(std::size_t k=0;k<g.nz;++k)
    for(std::size_t j=0;j<g.ny;++j)
    for(std::size_t i=0;i<g.nx;++i) {
        if(i!=0 && i+1!=g.nx && j!=0 && j+1!=g.ny && k!=0 && k+1!=g.nz)
            continue;
        const auto id=g.index(i,j,k);
        if(g.solid[id]) continue;
        distance[id]=bvh.nearest_distance(g.points[id]);
        if(!fixed[id]) ++count;
        fixed[id]=1;
    }
    return count;
}

inline std::vector<double> hamilton_jacobi_distance(const WallSurface& s,const WallDistanceGrid& g,
                                                     std::size_t max_iter,double epsilon=0.25,
                                                     double relaxation=0.25,
                                                     std::size_t* used_iter=nullptr,
                                                     double* residual_out=nullptr,
                                                     std::size_t* clamp_activations=nullptr,
                                                     std::size_t* active_nodes_out=nullptr,
                                                     std::size_t* seed_count_out=nullptr) {
    // Modified Hamilton-Jacobi equation:
    //   |grad d| = 1 + Gamma(d) laplacian(d), Gamma(d)=epsilon*d.
    // Solve it by pseudo-time relaxation with an upwind/Godunov gradient
    // using a CFL-scale explicit step for the advection/diffusion update.
    // and a central Laplacian. The local pseudo-time step is diffusion-limited.
    const double h=std::min({g.spacing.x,g.spacing.y,g.spacing.z});
    const WallDistanceBvh bvh(s);
    const WallDistanceCutFaceOffsetCache offsets(bvh,g);
    const auto seeds=wall_seed_nodes(bvh,g,1.6*std::max({g.spacing.x,g.spacing.y,g.spacing.z}));
    std::vector<unsigned char> fixed(g.points.size(),0);
    // eikonal_fast_sweep uses the same seed criterion and already assigns exact
    // BVH distances to those nodes. Do not repeat the nearest-triangle queries.
    std::vector<double> d=eikonal_fast_sweep(bvh,g,std::max<std::size_t>(8,max_iter));
    for(auto id:seeds) fixed[id]=1;
    set_distance_outer_boundary(bvh,g,d,fixed);
    // Preserve the original ascending in-place update order, but avoid scanning
    // solid, fixed-seed and unreachable nodes on every pseudo-time iteration.
    std::vector<std::size_t> active_ids;
    active_ids.reserve(d.size());
    for(std::size_t id=0;id<d.size();++id)
        if(!g.solid[id] && !fixed[id] && std::isfinite(d[id])) active_ids.push_back(id);

    if(active_nodes_out) *active_nodes_out=active_ids.size();
    if(seed_count_out) *seed_count_out=seeds.size();

    const double inverse_spacing_sum=1.0/g.spacing.x+1.0/g.spacing.y+1.0/g.spacing.z;
    const double dt_adv_constant=0.9/inverse_spacing_sum;
    const double relaxation_factor=std::clamp(relaxation,0.1,1.0);
    const std::size_t steps=std::max<std::size_t>(20,max_iter);
    std::size_t used=steps;
    std::size_t clamps=0;
    double final_residual=std::numeric_limits<double>::infinity();
    const double inv_h2=1.0/(g.spacing.x*g.spacing.x)
                      +1.0/(g.spacing.y*g.spacing.y)
                      +1.0/(g.spacing.z*g.spacing.z);
    for(std::size_t it=0;it<steps;++it) {
        double max_change=0.0;
        for(const std::size_t id:active_ids) {
            const double grad=godunov_gradient_at(bvh,d,g,id,&offsets);
            const double gamma=epsilon*std::max(d[id],0.0);
            const double lap=transport_laplacian_at(bvh,d,g,id,&offsets);
            const double residual=grad-1.0-gamma*lap;
            // Use the full explicit CFL limits of the upwind advection and
            // central diffusion terms. The previous 0.25 safety factor was
            // unnecessarily restrictive and made H-J convergence ~4x slower.
            // 3-D CFL: dt*h^{-1} must account for all active
            // upwind directions.  0.9*h is only a 1-D bound and can violate
            // the monotone explicit stability limit when several components
            // of the Godunov gradient are active.
            const double dt_diff=gamma>0.0 ? 0.9/(2.0*gamma*inv_h2)
                                           : std::numeric_limits<double>::infinity();
            const double dt=relaxation_factor*std::min(dt_adv_constant,dt_diff);
            const double candidate=d[id]-dt*residual;
            if(candidate<0.0) ++clamps;  // F-W2: observable positivity clamp
            const double nd=std::max(0.0,candidate);
            max_change=std::max(max_change,std::abs(nd-d[id]));
            d[id]=nd;
        }
        // Pure Poisson mode deliberately does not overwrite the PDE solution with BVH seeds.
        if((it&3u)==3u || max_change<1e-10*h) {
            final_residual=0.0;
            for(const std::size_t id:active_ids) {
                final_residual=std::max(final_residual,std::abs(
                    godunov_gradient_at(bvh,d,g,id,&offsets)-1.0-
                    epsilon*std::max(d[id],0.0)*transport_laplacian_at(bvh,d,g,id,&offsets)));
            }
            if(final_residual<1e-8 && max_change<1e-9*h) { used=it+1; break; }
        }
    }
    if(used_iter) *used_iter=used;
    if(residual_out) *residual_out=final_residual;
    if(clamp_activations) *clamp_activations=clamps;
    return d;
}

inline double poisson_laplacian_at(const WallDistanceBvh& bvh,
                                   const std::vector<double>& f,
                                   const WallDistanceGrid& g,
                                   std::size_t id);

inline double poisson_residual_inf(const WallDistanceBvh& bvh,
                                      const std::vector<double>& phi,
                                      const WallDistanceGrid& g,
                                      const std::vector<unsigned char>& fixed) {
    // Public diagnostic: use exactly the same cut-face operator as PCG.
    double rmax=0.0;
    for(std::size_t id=0;id<phi.size();++id) {
        if(g.solid[id] || fixed[id] || !std::isfinite(phi[id])) continue;
        rmax=std::max(rmax,std::abs(-poisson_laplacian_at(bvh,phi,g,id)-1.0));
    }
    return rmax;
}

inline double poisson_wall_offset(const WallDistanceBvh& bvh,
                                      const WallDistanceVec3& p,
                                      const WallDistanceVec3& q,
                                      double h);
inline double poisson_laplacian_at(const WallDistanceBvh& bvh,
                                   const std::vector<double>& f,
                                   const WallDistanceGrid& g,
                                   std::size_t id);
inline double poisson_diagonal(const WallDistanceBvh& bvh,
                               const WallDistanceGrid& g,
                               std::size_t id);

struct WallDistancePoissonAudit {
    std::size_t fluid_nodes{0};
    std::size_t fluid_fluid_faces{0};
    std::size_t solid_faces{0};
    std::size_t outer_faces{0};
    double min_diagonal{std::numeric_limits<double>::infinity()};
    double max_diagonal{0.0};
    double min_diagonal_dominance{std::numeric_limits<double>::infinity()};
    double symmetry_error{0.0};
};

struct WallDistancePoissonOffsetAudit {
    double min_delta{std::numeric_limits<double>::infinity()};
    double max_delta{0.0};
    double min_delta_over_h{std::numeric_limits<double>::infinity()};
    double max_delta_over_h{0.0};
    double max_wall_coefficient{0.0};
    std::size_t max_wall_coefficient_cell{0};
    double max_wall_coefficient_delta{0.0};
    double max_wall_coefficient_h{0.0};
    WallDistanceVec3 max_wall_coefficient_point{};
    std::size_t degenerate_count{0};
    std::size_t solid_face_count{0};
    std::size_t ray_hit_count{0};
    std::size_t ray_miss_count{0};
    std::size_t fallback_count{0};
    std::size_t bad_alignment_count{0};
    double min_alignment{1.0};
};

struct WallDistancePoissonWallOffsetDiagnostic {
    double delta{0.0};
    bool ray_hit{false};
    bool fallback{false};
    bool bad_alignment{false};
    double alignment{1.0};
};

inline WallDistancePoissonWallOffsetDiagnostic poisson_wall_offset_diagnostic(
    const WallDistanceBvh& bvh,const WallDistanceVec3& p,
    const WallDistanceVec3& q,double h);

inline WallDistancePoissonOffsetAudit audit_poisson_wall_offsets(
    const WallDistanceBvh& bvh, const WallDistanceGrid& g) {
    WallDistancePoissonOffsetAudit a;
    for(std::size_t id=0; id<g.points.size(); ++id) {
        if(g.solid[id]) continue;
        const std::size_t k=id/(g.nx*g.ny), rem=id%(g.nx*g.ny), j=rem/g.nx, i=rem%g.nx;
        auto inspect=[&](std::size_t q, bool exists, double h) {
            if(!exists || !g.solid[q]) return;
            ++a.solid_face_count;
            const auto wd=poisson_wall_offset_diagnostic(bvh,g.points[id],g.points[q],h);
            const double delta=wd.delta;
            if(wd.ray_hit) ++a.ray_hit_count;
            else ++a.ray_miss_count;
            if(wd.fallback) ++a.fallback_count;
            if(wd.bad_alignment) ++a.bad_alignment_count;
            a.min_alignment=std::min(a.min_alignment,wd.alignment);
            if(!(std::isfinite(delta) && delta>0.0)) {
                ++a.degenerate_count;
                return;
            }
            const double ratio=delta/h;
            const double coeff=1.0/(h*delta);
            a.min_delta=std::min(a.min_delta,delta);
            a.max_delta=std::max(a.max_delta,delta);
            a.min_delta_over_h=std::min(a.min_delta_over_h,ratio);
            a.max_delta_over_h=std::max(a.max_delta_over_h,ratio);
            if(coeff>a.max_wall_coefficient) {
                a.max_wall_coefficient=coeff;
                a.max_wall_coefficient_cell=id;
                a.max_wall_coefficient_delta=delta;
                a.max_wall_coefficient_h=h;
                a.max_wall_coefficient_point=g.points[id];
            }
        };
        inspect(i>0?g.index(i-1,j,k):0,i>0,g.spacing.x);
        inspect(i+1<g.nx?g.index(i+1,j,k):0,i+1<g.nx,g.spacing.x);
        inspect(j>0?g.index(i,j-1,k):0,j>0,g.spacing.y);
        inspect(j+1<g.ny?g.index(i,j+1,k):0,j+1<g.ny,g.spacing.y);
        inspect(k>0?g.index(i,j,k-1):0,k>0,g.spacing.z);
        inspect(k+1<g.nz?g.index(i,j,k+1):0,k+1<g.nz,g.spacing.z);
    }
    if(!std::isfinite(a.min_delta)) a.min_delta=0.0;
    if(!std::isfinite(a.min_delta_over_h)) a.min_delta_over_h=0.0;
    return a;
}

inline WallDistancePoissonAudit audit_poisson_operator(const WallDistanceBvh& bvh,
                                                   const WallDistanceGrid& g) {
    WallDistancePoissonAudit a;
    const std::size_t n=g.points.size();

    auto offdiag=[&](std::size_t row,std::size_t col)->double {
        if(g.solid[row] || g.solid[col]) return 0.0;
        const std::size_t rk=row/(g.nx*g.ny), rr=row%(g.nx*g.ny), rj=rr/g.nx, ri=rr%g.nx;
        const std::size_t ck=col/(g.nx*g.ny), cr=col%(g.nx*g.ny), cj=cr/g.nx, ci=cr%g.nx;
        if(rj==cj && rk==ck && (ri+1==ci || ci+1==ri))
            return -1.0/(g.spacing.x*g.spacing.x);
        if(ri==ci && rk==ck && (rj+1==cj || cj+1==rj))
            return -1.0/(g.spacing.y*g.spacing.y);
        if(ri==ci && rj==cj && (rk+1==ck || ck+1==rk))
            return -1.0/(g.spacing.z*g.spacing.z);
        return 0.0;
    };

    for(std::size_t id=0;id<n;++id) {
        if(g.solid[id]) continue;
        ++a.fluid_nodes;
        const std::size_t k=id/(g.nx*g.ny), rem=id%(g.nx*g.ny), j=rem/g.nx, i=rem%g.nx;
        const double diag=poisson_diagonal(bvh,g,id);
        a.min_diagonal=std::min(a.min_diagonal,diag);
        a.max_diagonal=std::max(a.max_diagonal,diag);

        double abs_offdiag_sum=0.0;
        auto inspect=[&](std::size_t q,bool exists) {
            if(!exists) {
                ++a.outer_faces;
                return;
            }
            if(g.solid[q]) {
                ++a.solid_faces;
                return;
            }
            if(q>id) ++a.fluid_fluid_faces;
            abs_offdiag_sum += std::abs(offdiag(id,q));
            a.symmetry_error=std::max(
                a.symmetry_error,
                std::abs(offdiag(id,q)-offdiag(q,id)));
        };

        inspect(i>0?g.index(i-1,j,k):0,i>0);
        inspect(i+1<g.nx?g.index(i+1,j,k):0,i+1<g.nx);
        inspect(j>0?g.index(i,j-1,k):0,j>0);
        inspect(j+1<g.ny?g.index(i,j+1,k):0,j+1<g.ny);
        inspect(k>0?g.index(i,j,k-1):0,k>0);
        inspect(k+1<g.nz?g.index(i,j,k+1):0,k+1<g.nz);

        // For the actual operator A=-L:
        //   A_ii = sum(fluid-face weights) + sum(solid-face weights)
        //   A_ij = -fluid-face weight.
        // Therefore the diagonal dominance margin is exactly the total
        // Dirichlet contribution. This uses poisson_diagonal(), including
        // the BVH-based cut-face/wall-offset coefficient actually used by PCG.
        a.min_diagonal_dominance=std::min(
            a.min_diagonal_dominance, diag-abs_offdiag_sum);
    }

    if(!std::isfinite(a.min_diagonal)) a.min_diagonal=0.0;
    if(!std::isfinite(a.min_diagonal_dominance)) a.min_diagonal_dominance=0.0;
    return a;
}

// Minimum wall offset as a fraction of the local grid spacing.
//
// The cut-face Dirichlet contribution scales as 1/(h*delta). If delta is
// allowed to approach zero (wall arbitrarily close to a grid node), the
// diagonal coefficient of the Poisson operator diverges: on the complex
// benchmark we observed max_wall_coefficient = 3.3e12 against typical
// interior coefficients of ~23, producing a condition number of ~10^11
// and a PCG that converges to the wrong solution (residual small, phi
// pinned to zero over the corrupted row).
//
// Clamping delta from below at ~5% of h keeps the diagonal bounded by
// 20/h^2 while introducing at most a 5%*h positioning error at the wall,
// which is below the discretisation error of the one-sided ghost-cell
// closure itself. This is the standard treatment in cut-cell Poisson
// solvers (Shortley-Weller with epsilon-clamp).
inline constexpr double wall_offset_relative_floor = 0.05;

inline WallDistancePoissonWallOffsetDiagnostic poisson_wall_offset_diagnostic(
    const WallDistanceBvh& bvh,const WallDistanceVec3& p,
    const WallDistanceVec3& q,double h) {
    WallDistancePoissonWallOffsetDiagnostic out;
    const double floor=wall_offset_relative_floor*h;
    const auto segment=q-p;
    const double length=wd_norm(segment);
    const double ray=bvh.ray_distance(p,segment,length);
    if(std::isfinite(ray) && ray>0.0) {
        out.delta=std::clamp(ray,floor,h);
        out.ray_hit=true;
        return out;
    }

    out.fallback=true;
    const double d=bvh.nearest_distance(p);
    if(!std::isfinite(d) || d<=0.0) {
        out.delta=h;
        out.bad_alignment=true;
        out.alignment=0.0;
        return out;
    }

    const auto dir=segment*(1.0/std::max(length,1e-30));
    const auto n=bvh.nearest_normal(p);
    out.alignment=std::abs(wd_dot(n,dir));
    if(out.alignment<0.25) {
        out.bad_alignment=true;
        out.delta=std::clamp(d,floor,h);
    } else {
        out.delta=std::clamp(d/out.alignment,floor,h);
    }
    return out;
}

inline double poisson_wall_offset(const WallDistanceBvh& bvh,
                                      const WallDistanceVec3& p,
                                      const WallDistanceVec3& q,
                                      double h) {
    return poisson_wall_offset_diagnostic(bvh,p,q,h).delta;
}


inline double poisson_laplacian_at(const WallDistanceBvh& bvh,
                                   const std::vector<double>& f,
                                   const WallDistanceGrid& g,
                                   std::size_t id) {
    using poisson_stencil_detail::classify_neighbour;
    using poisson_stencil_detail::axis_laplacian;
    const std::size_t k=id/(g.nx*g.ny), rem=id%(g.nx*g.ny), j=rem/g.nx, i=rem%g.nx;
    const auto& p=g.points[id];
    const std::size_t xm=i>0?g.index(i-1,j,k):0, xp=i+1<g.nx?g.index(i+1,j,k):0;
    const std::size_t ym=j>0?g.index(i,j-1,k):0, yp=j+1<g.ny?g.index(i,j+1,k):0;
    const std::size_t zm=k>0?g.index(i,j,k-1):0, zp=k+1<g.nz?g.index(i,j,k+1):0;
    const auto xn=classify_neighbour(bvh,f,g,p,xm,i>0,g.spacing.x);
    const auto xP=classify_neighbour(bvh,f,g,p,xp,i+1<g.nx,g.spacing.x);
    const auto yn=classify_neighbour(bvh,f,g,p,ym,j>0,g.spacing.y);
    const auto yP=classify_neighbour(bvh,f,g,p,yp,j+1<g.ny,g.spacing.y);
    const auto zn=classify_neighbour(bvh,f,g,p,zm,k>0,g.spacing.z);
    const auto zP=classify_neighbour(bvh,f,g,p,zp,k+1<g.nz,g.spacing.z);
    return axis_laplacian(xn,xP,g.spacing.x,f[id])
         + axis_laplacian(yn,yP,g.spacing.y,f[id])
         + axis_laplacian(zn,zP,g.spacing.z,f[id]);
}


inline double poisson_laplacian_at(const WallDistanceBvh& bvh,
                                   const std::vector<double>& f,
                                   const WallDistanceGrid& g,
                                   std::size_t id,
                                   const WallDistanceCutFaceOffsetCache& offsets) {
    return laplacian_at(bvh,f,g,id,offsets);
}

inline double poisson_diagonal(const WallDistanceBvh& bvh,
                               const WallDistanceGrid& g,
                               std::size_t id) {
    using poisson_stencil_detail::AxisNeighbour;
    using poisson_stencil_detail::axis_diagonal;
    const std::size_t k=id/(g.nx*g.ny), rem=id%(g.nx*g.ny), j=rem/g.nx, i=rem%g.nx;
    const auto& p=g.points[id];
    // The diagonal only depends on presence and distance; values are
    // irrelevant. Inline a lightweight classifier so we never touch f[q].
    auto side=[&](std::size_t q, bool exists, double h) {
        AxisNeighbour out;
        if(!exists) return out;
        out.present=true;
        out.distance=g.solid[q]
            ? poisson_wall_offset(bvh,p,g.points[q],h)
            : h;
        return out;
    };
    const std::size_t xm=i>0?g.index(i-1,j,k):0, xp=i+1<g.nx?g.index(i+1,j,k):0;
    const std::size_t ym=j>0?g.index(i,j-1,k):0, yp=j+1<g.ny?g.index(i,j+1,k):0;
    const std::size_t zm=k>0?g.index(i,j,k-1):0, zp=k+1<g.nz?g.index(i,j,k+1):0;
    return axis_diagonal(side(xm,i>0,g.spacing.x),
                         side(xp,i+1<g.nx,g.spacing.x),g.spacing.x)
         + axis_diagonal(side(ym,j>0,g.spacing.y),
                         side(yp,j+1<g.ny,g.spacing.y),g.spacing.y)
         + axis_diagonal(side(zm,k>0,g.spacing.z),
                         side(zp,k+1<g.nz,g.spacing.z),g.spacing.z);
}


inline double poisson_diagonal(const WallDistanceBvh& bvh,
                               const WallDistanceGrid& g,
                               std::size_t id,
                               const WallDistanceCutFaceOffsetCache& offsets) {
    using poisson_stencil_detail::AxisNeighbour;
    using poisson_stencil_detail::axis_diagonal;
    const std::size_t k=id/(g.nx*g.ny), rem=id%(g.nx*g.ny), j=rem/g.nx, i=rem%g.nx;
    const auto side=[&](bool exists,std::size_t face) {
        AxisNeighbour out;
        if(!exists) return out;
        out.present=true;
        out.distance=offsets.delta(id,face);
        return out;
    };
    (void)bvh;
    return axis_diagonal(side(i>0,0),side(i+1<g.nx,1),g.spacing.x)
         + axis_diagonal(side(j>0,2),side(j+1<g.ny,3),g.spacing.y)
         + axis_diagonal(side(k>0,4),side(k+1<g.nz,5),g.spacing.z);
}


inline std::vector<double> poisson_potential(const WallDistanceBvh& bvh,const WallDistanceGrid& g,
                                               std::size_t max_iter,double,
                                               std::size_t* used_iter=nullptr,
                                               double* residual_out=nullptr,
                                               const WallDistanceCutFaceOffsetCache* offsets=nullptr) {
    // Solve the actual elliptic boundary-value problem
    //
    //     -laplacian(phi) = 1,    phi = 0 on the wall,
    //
    // with homogeneous Neumann treatment at the outer computational boundary.
    //
    // Solid neighbours are Dirichlet values phi_b=0 in the discrete operator.
    // Outer boundaries are homogeneous Neumann zero-flux faces.
    //
    // The discrete operator uses the 2nd-order Shortley-Weller irregular
    // stencil at cut cells (see poisson_laplacian_at). That stencil is
    // consistent to O(h^2) even on a wall arbitrarily close to a grid node,
    // but it is NOT symmetric when the two axis neighbours of a fluid node
    // see different distances (typical of cut cells). The previous PCG
    // solver here required an SPD operator; with the S-W stencil we use
    // BiCGStab, which handles non-symmetric operators. The system stays
    // positive-definite (a similarity transform of an SPD operator), so
    // BiCGStab remains an appropriate outer Krylov method. Diagonal Jacobi
    // preconditioning uses poisson_diagonal, which for the S-W stencil
    // gives the true 2/(hm*hp) diagonal entry.
    const std::size_t n=g.points.size();
    std::vector<double> phi(n,0.0);

    auto is_fluid=[](const WallDistanceGrid& grid,std::size_t id) {
        return !grid.solid[id];
    };

    auto diagonal=[&](std::size_t id) {
        const double d=offsets ? poisson_diagonal(bvh,g,id,*offsets)
                               : poisson_diagonal(bvh,g,id);
        return d>0.0 ? d : 1.0;
    };

    // A * x, evaluated only on fluid degrees of freedom.
    auto apply=[&](const std::vector<double>& x,std::vector<double>& y) {
        std::fill(y.begin(),y.end(),0.0);
        for(std::size_t id=0;id<n;++id) {
            if(!is_fluid(g,id)) continue;
            y[id] = offsets ? -poisson_laplacian_at(bvh,x,g,id,*offsets)
                            : -poisson_laplacian_at(bvh,x,g,id);
        }
    };

    // Diagonal Jacobi preconditioner: M^-1 z = y  <=>  z = D^-1 y.
    auto precondition=[&](const std::vector<double>& in,std::vector<double>& out) {
        std::fill(out.begin(),out.end(),0.0);
        for(std::size_t id=0;id<n;++id)
            if(is_fluid(g,id)) out[id]=in[id]/diagonal(id);
    };

    // BiCGStab state (Saad, Iterative Methods for Sparse Linear Systems,
    // Algorithm 7.7).
    std::vector<double> r(n,0.0), rhat(n,0.0), p(n,0.0), v(n,0.0);
    std::vector<double> s(n,0.0), t(n,0.0);
    std::vector<double> phat(n,0.0), shat(n,0.0);
    std::vector<double> Ax(n,0.0);

    // r0 = b - A x0 = 1 - A phi  (phi starts at zero, so r0 = 1 on fluid DOFs)
    apply(phi,Ax);
    double residual_inf=0.0;
    std::size_t fluid_count=0;
    for(std::size_t id=0;id<n;++id) {
        if(!is_fluid(g,id)) continue;
        r[id]=1.0-Ax[id];
        rhat[id]=r[id];
        residual_inf=std::max(residual_inf,std::abs(r[id]));
        ++fluid_count;
    }

    if(fluid_count==0) {
        if(used_iter) *used_iter=0;
        if(residual_out) *residual_out=0.0;
        return phi;
    }

    constexpr double abs_tol=1e-10;
    constexpr double breakdown_tol=1e-30;
    std::size_t used=0;

    if(residual_inf<=abs_tol) {
        if(used_iter) *used_iter=0;
        if(residual_out) *residual_out=residual_inf;
        return phi;
    }

    double rho_old=1.0, alpha=1.0, omega=1.0;

    for(std::size_t it=0;it<max_iter;++it) {
        double rho=0.0;
        for(std::size_t id=0;id<n;++id)
            if(is_fluid(g,id)) rho += rhat[id]*r[id];

        if(!std::isfinite(rho) || std::abs(rho)<=breakdown_tol) {
            used=it; break;
        }

        if(it==0) {
            for(std::size_t id=0;id<n;++id) if(is_fluid(g,id)) p[id]=r[id];
        } else {
            if(std::abs(rho_old)<=breakdown_tol || std::abs(omega)<=breakdown_tol) {
                used=it; break;
            }
            const double beta=(rho/rho_old)*(alpha/omega);
            for(std::size_t id=0;id<n;++id)
                if(is_fluid(g,id)) p[id]=r[id]+beta*(p[id]-omega*v[id]);
        }

        precondition(p,phat);
        apply(phat,v);

        double rhat_v=0.0;
        for(std::size_t id=0;id<n;++id)
            if(is_fluid(g,id)) rhat_v += rhat[id]*v[id];
        if(std::abs(rhat_v)<=breakdown_tol || !std::isfinite(rhat_v)) {
            used=it; break;
        }
        alpha=rho/rhat_v;

        // s = r - alpha v
        for(std::size_t id=0;id<n;++id)
            if(is_fluid(g,id)) s[id]=r[id]-alpha*v[id];

        double s_inf=0.0;
        for(std::size_t id=0;id<n;++id)
            if(is_fluid(g,id)) s_inf=std::max(s_inf,std::abs(s[id]));
        if(s_inf<=abs_tol) {
            // x <- x + alpha * phat, residual has been driven below tol
            for(std::size_t id=0;id<n;++id)
                if(is_fluid(g,id)) phi[id]+=alpha*phat[id];
            residual_inf=s_inf;
            used=it+1;
            break;
        }

        precondition(s,shat);
        apply(shat,t);

        double tt=0.0, ts=0.0;
        for(std::size_t id=0;id<n;++id) {
            if(!is_fluid(g,id)) continue;
            tt += t[id]*t[id];
            ts += t[id]*s[id];
        }
        if(!(tt>breakdown_tol) || !std::isfinite(tt)) {
            used=it; break;
        }
        omega=ts/tt;

        residual_inf=0.0;
        double max_change=0.0;
        for(std::size_t id=0;id<n;++id) {
            if(!is_fluid(g,id)) continue;
            const double delta=alpha*phat[id]+omega*shat[id];
            phi[id]+=delta;
            r[id]=s[id]-omega*t[id];
            residual_inf=std::max(residual_inf,std::abs(r[id]));
            max_change=std::max(max_change,std::abs(delta));
        }

        used=it+1;
        if(residual_inf<=abs_tol) break;
        if(std::abs(omega)<=breakdown_tol) break;

        // Stagnation is a numerical failure, not convergence.
        if(max_change==0.0 && residual_inf>abs_tol) break;

        rho_old=rho;
    }

    // A small BiCGStab recurrence residual is NOT a certificate of the
    // returned solution. Always recompute b-A*x using the production stencil.
    apply(phi,Ax);
    residual_inf=0.0;
    for(std::size_t id=0;id<n;++id)
        if(is_fluid(g,id)) residual_inf=std::max(residual_inf,std::abs(1.0-Ax[id]));
    if(used_iter) *used_iter=used;
    if(residual_out) *residual_out=residual_inf;

    return phi;
}

struct WallDistancePoissonReconstructionAudit {
    double phi_min{std::numeric_limits<double>::infinity()};
    double phi_max{-std::numeric_limits<double>::infinity()};
    double grad_min{std::numeric_limits<double>::infinity()};
    double grad_max{0.0};
    double distance_l2_error{0.0};
    double distance_linf_error{0.0};
};


inline double poisson_laplacian_at(const WallDistanceBvh& bvh,
                                   const std::vector<double>& f,
                                   const WallDistanceGrid& g,
                                   std::size_t id);

// P0/P1 numerical-audit contract: the gradient used by the Poisson
// reconstruction is kept in one place and uses the same wall offset as the
// Poisson face flux.  This does NOT make the Poisson-to-distance model exact;
// it only removes an implementation inconsistency between the elliptic solve
// and the post-processing operator.
inline double poisson_reconstruction_gradient_component(
    const WallDistanceBvh& bvh,const std::vector<double>& phi,
    const WallDistanceGrid& g,std::size_t id,int axis) {
    using poisson_stencil_detail::classify_neighbour;
    using poisson_stencil_detail::axis_gradient;
    const std::size_t k=id/(g.nx*g.ny), rem=id%(g.nx*g.ny), j=rem/g.nx, i=rem%g.nx;
    const auto& p=g.points[id];
    if(axis==0) {
        const std::size_t xm=i>0?g.index(i-1,j,k):0, xp=i+1<g.nx?g.index(i+1,j,k):0;
        return axis_gradient(classify_neighbour(bvh,phi,g,p,xm,i>0,g.spacing.x),
                             classify_neighbour(bvh,phi,g,p,xp,i+1<g.nx,g.spacing.x),
                             g.spacing.x,phi[id]);
    }
    if(axis==1) {
        const std::size_t ym=j>0?g.index(i,j-1,k):0, yp=j+1<g.ny?g.index(i,j+1,k):0;
        return axis_gradient(classify_neighbour(bvh,phi,g,p,ym,j>0,g.spacing.y),
                             classify_neighbour(bvh,phi,g,p,yp,j+1<g.ny,g.spacing.y),
                             g.spacing.y,phi[id]);
    }
    const std::size_t zm=k>0?g.index(i,j,k-1):0, zp=k+1<g.nz?g.index(i,j,k+1):0;
    return axis_gradient(classify_neighbour(bvh,phi,g,p,zm,k>0,g.spacing.z),
                         classify_neighbour(bvh,phi,g,p,zp,k+1<g.nz,g.spacing.z),
                         g.spacing.z,phi[id]);
}

// Numerically stable positive root of d^2 + 2|grad(phi)|d = 2phi.
// The naive sqrt(grad*grad+2phi)-grad loses all significant digits when
// phi << grad^2; rationalizing preserves near-wall positive distances.
inline double poisson_distance_from_potential(double phi,double grad) {
    if(!std::isfinite(phi) || !std::isfinite(grad) || grad<0.0)
        return std::numeric_limits<double>::quiet_NaN();
    const double p=std::max(0.0,phi);
    if(p==0.0) return 0.0;
    const double discriminant_root=std::hypot(grad,std::sqrt(2.0*p));
    return (2.0*p)/(discriminant_root+grad);
}

inline double poisson_reconstructed_distance(const WallDistanceBvh& bvh,
                                              const WallDistanceGrid& g,
                                              const std::vector<double>& phi,
                                              std::size_t id) {
    const double gx=poisson_reconstruction_gradient_component(bvh,phi,g,id,0);
    const double gy=poisson_reconstruction_gradient_component(bvh,phi,g,id,1);
    const double gz=poisson_reconstruction_gradient_component(bvh,phi,g,id,2);
    const double grad=std::sqrt(gx*gx+gy*gy+gz*gz);
    return poisson_distance_from_potential(phi[id],grad);
}

struct WallDistancePoissonManufacturedAudit {
    double operator_residual_inf{0.0};
    double gradient_error_inf{0.0};
    double reconstruction_l2_relative{0.0};
    double reconstruction_linf_relative{0.0};
    double eikonal_residual_inf{0.0};
    std::size_t samples{0};
};

// This audit deliberately separates three error sources:
//   (1) A_h(phi_exact)-b: consistency of the discrete Poisson operator;
//   (2) grad_h(phi_exact)-grad(phi_exact): reconstruction-gradient error;
//   (3) reconstructed d_h-d_exact: the Poisson-to-distance model itself.
// A small linear-solver residual alone cannot distinguish these effects.
inline WallDistancePoissonManufacturedAudit audit_poisson_manufactured(
    const WallDistanceBvh& bvh,const WallDistanceGrid& g,
    const std::vector<double>& phi_exact,
    const std::function<double(const WallDistanceVec3&)>& exact_distance,
    const std::function<WallDistanceVec3(const WallDistanceVec3&)>& exact_gradient) {
    if(phi_exact.size()!=g.points.size())
        throw std::invalid_argument("manufactured Poisson field size mismatch");
    WallDistancePoissonManufacturedAudit a;
    double e2=0.0, ref2=0.0, emax=0.0, refmax=0.0;
    for(std::size_t id=0;id<g.points.size();++id) {
        if(g.solid[id] || !std::isfinite(phi_exact[id])) continue;
        const auto x=g.points[id];
        const auto ge=exact_gradient(x);
        const double gx=poisson_reconstruction_gradient_component(bvh,phi_exact,g,id,0);
        const double gy=poisson_reconstruction_gradient_component(bvh,phi_exact,g,id,1);
        const double gz=poisson_reconstruction_gradient_component(bvh,phi_exact,g,id,2);
        const double ge_err=std::max({std::abs(gx-ge.x),std::abs(gy-ge.y),std::abs(gz-ge.z)});
        a.gradient_error_inf=std::max(a.gradient_error_inf,ge_err);
        const double op=std::abs(-poisson_laplacian_at(bvh,phi_exact,g,id)-1.0);
        a.operator_residual_inf=std::max(a.operator_residual_inf,op);
        const double d=poisson_reconstructed_distance(bvh,g,phi_exact,id);
        const double de=exact_distance(x);
        const double e=std::abs(d-de);
        e2+=e*e; ref2+=de*de; emax=std::max(emax,e); refmax=std::max(refmax,std::abs(de));
        a.eikonal_residual_inf=std::max(a.eikonal_residual_inf,std::abs(
            std::sqrt(gx*gx+gy*gy+gz*gz)-1.0));
        ++a.samples;
    }
    a.reconstruction_l2_relative=std::sqrt(e2/std::max(1e-30,ref2));
    a.reconstruction_linf_relative=emax/std::max(1e-30,refmax);
    return a;
}

inline std::vector<double> poisson_distance(const WallDistanceBvh& bvh,const WallDistanceGrid& g,
                                             std::size_t max_iter,double smooth,
                                             std::size_t* used_iter=nullptr,
                                             double* residual_out=nullptr,
                                             WallDistancePoissonReconstructionAudit* audit_out=nullptr) {
    std::vector<double> phi=poisson_potential(bvh,g,max_iter,smooth,used_iter,residual_out);
    std::vector<double> d(g.points.size(),std::numeric_limits<double>::infinity());
    for(std::size_t id=0;id<g.points.size();++id) if(!g.solid[id])
        d[id]=poisson_reconstructed_distance(bvh,g,phi,id);

    if(audit_out) {
        WallDistancePoissonReconstructionAudit a;
        double e2=0.0, ref2=0.0, emax=0.0, refmax=0.0;
        for(std::size_t id=0;id<g.points.size();++id) {
            if(g.solid[id] || !std::isfinite(phi[id]) || !std::isfinite(d[id])) continue;
            const double gx=poisson_reconstruction_gradient_component(bvh,phi,g,id,0);
            const double gy=poisson_reconstruction_gradient_component(bvh,phi,g,id,1);
            const double gz=poisson_reconstruction_gradient_component(bvh,phi,g,id,2);
            const double grad=std::sqrt(gx*gx+gy*gy+gz*gz);
            a.phi_min=std::min(a.phi_min,phi[id]);
            a.phi_max=std::max(a.phi_max,phi[id]);
            a.grad_min=std::min(a.grad_min,grad);
            a.grad_max=std::max(a.grad_max,grad);
            const double ref=bvh.nearest_distance(g.points[id]), e=d[id]-ref;
            e2+=e*e; ref2+=ref*ref;
            emax=std::max(emax,std::abs(e)); refmax=std::max(refmax,ref);
        }
        if(!std::isfinite(a.phi_min)) a.phi_min=0.0;
        if(!std::isfinite(a.grad_min)) a.grad_min=0.0;
        a.distance_l2_error=std::sqrt(e2/std::max(1e-30,ref2));
        a.distance_linf_error=emax/std::max(1e-30,refmax);
        *audit_out=a;
    }
    return d;
}

inline std::vector<double> poisson_distance(const WallSurface& s,const WallDistanceGrid& g,
                                             std::size_t max_iter,double smooth,
                                             std::size_t* used_iter=nullptr,
                                             double* residual_out=nullptr,
                                             WallDistancePoissonReconstructionAudit* audit_out=nullptr) {
    const WallDistanceBvh bvh(s);
    return poisson_distance(bvh,g,max_iter,smooth,used_iter,residual_out,audit_out);
}

inline double wall_distance_pde_residual_inf(WallDistanceMethod method,
                                                        const std::vector<double>& d,
                                                        const WallDistanceGrid& g,
                                                        const std::vector<unsigned char>* fixed=nullptr,
                                                        double advection_diffusion_gamma=0.05,
                                                        const WallDistanceBvh* bvh=nullptr,
                                                        double hamilton_jacobi_epsilon=0.25,
                                                        WallDistanceAdvectionDiffusionResidualBreakdown* breakdown=nullptr);

inline std::vector<double> advection_diffusion_distance(const WallSurface& s,const WallDistanceGrid& g,
                                                        std::size_t max_iter,double gamma=0.05,
                                                        std::size_t* used_iter=nullptr,
                                                        double* residual_out=nullptr,
                                                        std::size_t* active_nodes_out=nullptr,
                                                        std::size_t* seed_count_out=nullptr,
                                                        WallDistanceAdvectionDiffusionDiagnostics* diagnostics_out=nullptr,
                                                        bool* converged_out=nullptr) {
    if(diagnostics_out) diagnostics_out->history.clear();
    // NASA/Tucker transport form: U·∇d = 1 + Gamma ∇²d, with U derived
    // from the current distance field. Advection is first-order upwind and
    // diffusion is second-order central, matching the published formulation.
    const double h=std::min({g.spacing.x,g.spacing.y,g.spacing.z});
    const WallDistanceBvh bvh(s);
    const WallDistanceCutFaceOffsetCache offsets(bvh,g);
    const auto seeds=wall_seed_nodes(bvh,g,1.6*std::max({g.spacing.x,g.spacing.y,g.spacing.z}));
    std::vector<unsigned char> fixed(g.points.size(),0);
    std::vector<double> d=eikonal_fast_sweep(bvh,g,std::max<std::size_t>(8,max_iter/2));
    for(std::size_t id=0;id<d.size();++id) if(g.solid[id]) d[id]=0.0;
    for(auto id:seeds) { d[id]=bvh.nearest_distance(g.points[id]); fixed[id]=1; }
    set_distance_outer_boundary(bvh,g,d,fixed);
    if(active_nodes_out) {
        *active_nodes_out=0;
        for(std::size_t id=0;id<d.size();++id)
            if(!g.solid[id] && !fixed[id] && std::isfinite(d[id])) ++*active_nodes_out;
    }
    if(seed_count_out) *seed_count_out=seeds.size();
    std::size_t fixed_outer_boundary_samples=0;
    std::size_t active_wall_adjacent_samples=0;
    if(diagnostics_out) {
        for(std::size_t id=0;id<d.size();++id) {
            if(g.solid[id]) continue;
            const std::size_t k=id/(g.nx*g.ny), rem=id%(g.nx*g.ny);
            const std::size_t j=rem/g.nx, i=rem%g.nx;
            const bool outer=i==0 || i+1==g.nx || j==0 || j+1==g.ny || k==0 || k+1==g.nz;
            if(fixed[id] && outer) ++fixed_outer_boundary_samples;
            if(fixed[id] || !std::isfinite(d[id])) continue;
            const bool cut_x=(i>0 && g.solid[g.index(i-1,j,k)]) ||
                             (i+1<g.nx && g.solid[g.index(i+1,j,k)]);
            const bool cut_y=(j>0 && g.solid[g.index(i,j-1,k)]) ||
                             (j+1<g.ny && g.solid[g.index(i,j+1,k)]);
            const bool cut_z=(k>0 && g.solid[g.index(i,j,k-1)]) ||
                             (k+1<g.nz && g.solid[g.index(i,j,k+1)]);
            if(cut_x || cut_y || cut_z) ++active_wall_adjacent_samples;
        }
    }
    std::vector<std::array<std::size_t,6>> probe_neighbours;
    if(diagnostics_out) {
        for(const auto id:diagnostics_out->probe_cells) {
            if(id>=d.size() || g.solid[id] || fixed[id])
                throw std::invalid_argument("AD probe must name an active fluid cell");
            const auto k=id/(g.nx*g.ny), rem=id%(g.nx*g.ny), j=rem/g.nx, i=rem%g.nx;
            if(i==0 || i+1==g.nx || j==0 || j+1==g.ny || k==0 || k+1==g.nz)
                throw std::invalid_argument("AD probe must be interior");
            const std::array<std::size_t,6> neighbours={{
                g.index(i-1,j,k),g.index(i+1,j,k),g.index(i,j-1,k),
                g.index(i,j+1,k),g.index(i,j,k-1),g.index(i,j,k+1)}};
            for(const auto q:neighbours)
                if(g.solid[q]) throw std::invalid_argument("AD probe must not touch a cut face");
            probe_neighbours.push_back(neighbours);
        }
    }
    std::size_t used=max_iter;
    bool converged=false;
    const auto measure_residual=[&](std::size_t state_iteration, double max_change,
                                    std::size_t max_change_cell) {
        WallDistanceAdvectionDiffusionResidualBreakdown breakdown;
        const double residual=wall_distance_pde_residual_inf(
            WallDistanceMethod::ADVECTION_DIFFUSION,d,g,&fixed,gamma,&bvh,0.25,
            diagnostics_out ? &breakdown : nullptr);
        if(diagnostics_out) {
            breakdown.fixed_wall_seed_samples=seeds.size();
            breakdown.fixed_outer_boundary_samples=fixed_outer_boundary_samples;
            breakdown.active_wall_adjacent_samples=active_wall_adjacent_samples;
            WallDistanceAdvectionDiffusionIteration sample{
                state_iteration,max_change,max_change_cell,residual,breakdown,{}};
            for(std::size_t p=0;p<probe_neighbours.size();++p) {
                WallDistanceAdvectionDiffusionProbe probe;
                probe.cell=diagnostics_out->probe_cells[p];
                probe.centre=d[probe.cell];
                for(std::size_t f=0;f<6;++f) probe.neighbour[f]=d[probe_neighbours[p][f]];
                sample.probes.push_back(probe);
            }
            diagnostics_out->history.push_back(std::move(sample));
        }
        return residual;
    };
    double final_residual=std::numeric_limits<double>::infinity();
    if(max_iter==0) {
        // The returned Eikonal initialization is a well-defined field, but
        // there was no transport update to satisfy the dual gate.
        final_residual=measure_residual(0,std::numeric_limits<double>::infinity(),
            std::numeric_limits<std::size_t>::max());
    }
    for(std::size_t it=0;it<max_iter;++it) {
        double max_change=0.0;
        std::size_t max_change_cell=std::numeric_limits<std::size_t>::max();
        for(std::size_t ii=0;ii<d.size();++ii) {
            const std::size_t id=(it&1u) ? (d.size()-1-ii) : ii;
            if(g.solid[id]||fixed[id]||!std::isfinite(d[id])) continue;
            const std::size_t k=id/(g.nx*g.ny), rem=id%(g.nx*g.ny), j=rem/g.nx, i=rem%g.nx;
            const auto one=[&](int axis)->double {
                double gm=0.0,gp=0.0;
                if(axis==0) { if(i>0) gm=(d[id]-(g.solid[g.index(i-1,j,k)]?0.0:d[g.index(i-1,j,k)]))/
                        offsets.delta(id,0); if(i+1<g.nx) gp=((g.solid[g.index(i+1,j,k)]?0.0:d[g.index(i+1,j,k)])-d[id])/
                        offsets.delta(id,1); }
                if(axis==1) { if(j>0) gm=(d[id]-(g.solid[g.index(i,j-1,k)]?0.0:d[g.index(i,j-1,k)]))/
                        offsets.delta(id,2); if(j+1<g.ny) gp=((g.solid[g.index(i,j+1,k)]?0.0:d[g.index(i,j+1,k)])-d[id])/
                        offsets.delta(id,3); }
                if(axis==2) { if(k>0) gm=(d[id]-(g.solid[g.index(i,j,k-1)]?0.0:d[g.index(i,j,k-1)]))/
                        offsets.delta(id,4); if(k+1<g.nz) gp=((g.solid[g.index(i,j,k+1)]?0.0:d[g.index(i,j,k+1)])-d[id])/
                        offsets.delta(id,5); }
                return std::max(gm,0.0)+std::min(gp,0.0);
            };
            const double gx=one(0),gy=one(1),gz=one(2),gn=std::sqrt(gx*gx+gy*gy+gz*gz);
            const double ux=gn>1e-14?gx/gn:0.0, uy=gn>1e-14?gy/gn:0.0, uz=gn>1e-14?gz/gn:0.0;
            double diag=0.0,rhs=1.0;
            auto add_axis=[&](std::size_t m,bool has_m,std::size_t p,bool has_p,
                                   double hh,double u,std::size_t face_minus) {
                auto face_delta=[&](std::size_t q,bool plus)->double {
                    return g.solid[q] ? offsets.delta(id,face_minus+(plus?1u:0u)) : hh;
                };
                if(has_m) {
                    const double delta=face_delta(m,false);
                    const double w=(has_m && has_p) ? gamma/(hh*delta) : 0.0;
                    const double dm=g.solid[m]?0.0:d[m];
                    diag+=w; rhs+=w*dm;
                    if(u>0.0) {
                        const double a=u/delta;
                        diag+=a; if(!g.solid[m]) rhs+=a*d[m];
                    }
                }
                if(has_p) {
                    const double delta=face_delta(p,true);
                    const double w=(has_m && has_p) ? gamma/(hh*delta) : 0.0;
                    const double dp=g.solid[p]?0.0:d[p];
                    diag+=w; rhs+=w*dp;
                    if(u<0.0) {
                        const double a=-u/delta;
                        diag+=a; if(!g.solid[p]) rhs+=a*d[p];
                    }
                }
            };
            const std::size_t xm=i>0?g.index(i-1,j,k):0, xp=i+1<g.nx?g.index(i+1,j,k):0;
            const std::size_t ym=j>0?g.index(i,j-1,k):0, yp=j+1<g.ny?g.index(i,j+1,k):0;
            const std::size_t zm=k>0?g.index(i,j,k-1):0, zp=k+1<g.nz?g.index(i,j,k+1):0;
            add_axis(xm,i>0,xp,i+1<g.nx,g.spacing.x,ux,0);
            add_axis(ym,j>0,yp,j+1<g.ny,g.spacing.y,uy,2);
            add_axis(zm,k>0,zp,k+1<g.nz,g.spacing.z,uz,4);
            if(diag>0.0) {
                const double nd=rhs/diag;
                const double change=std::abs(nd-d[id]);
                if(change>max_change) {
                    max_change=change;
                    if(diagnostics_out) max_change_cell=id;
                }
                d[id]=nd;
            }
        }
        for(auto id:seeds) d[id]=bvh.nearest_distance(g.points[id]);
        // A budget can end between periodic residual checks. Certify the
        // returned field, even when the final sweep exhausts that budget.
        if((it&3u)==3u || max_change<1e-10*h || it+1==max_iter) {
            final_residual=measure_residual(it+1,max_change,max_change_cell);
            if(final_residual<wall_distance_transport_residual_tolerance && max_change<1e-8*h) {
                used=it+1;
                converged=true;
                break;
            }
        } else if(diagnostics_out && max_iter-it<=diagnostics_out->dense_tail_sweeps) {
            // Additional observation must not change the returned solution or convergence decision.
            (void)measure_residual(it+1,max_change,max_change_cell);
        }
    }
    if(used_iter) *used_iter=used;
    if(residual_out) *residual_out=final_residual;
    if(converged_out) *converged_out=converged;
    return d;
}

// Experimental monotone discretization of |grad d| - gamma Laplacian(d)=1.
// Opposing positive slopes do not cancel. Retain the historical cut-face
// diffusion stencil. For positive diffusion, the row is strictly increasing
// in the unknown and non-increasing in every neighbour.
struct WallDistanceGodunovRow {
    std::array<double,6> neighbour{}, inverse_delta{}, diffusion_weight{};
    std::pair<double,double> residual_and_derivative(double value) const {
        double diffusion=-1.0, diagonal=0.0, norm2=0.0, dot=0.0;
        for(std::size_t f=0;f<6;++f) {
            diffusion+=diffusion_weight[f]*(value-neighbour[f]);
            diagonal+=diffusion_weight[f];
        }
        for(std::size_t m=0;m<6;m+=2) {
            const auto p=m+1;
            const double a=(value-neighbour[m])*inverse_delta[m];
            const double b=(value-neighbour[p])*inverse_delta[p];
            const double slope=std::max({a,b,0.0});
            norm2+=slope*slope;
            if(slope>0.0) dot+=slope*(a>=b?inverse_delta[m]:inverse_delta[p]);
        }
        const double norm=std::sqrt(norm2);
        return {diffusion+norm,diagonal+(norm>0.0?dot/norm:0.0)};
    }
    // Diffusion-only root is an upper bound because H_G >= 0.
    // The global independent residual remains authoritative.
    double solve(double initial=std::numeric_limits<double>::quiet_NaN()) const {
        double diagonal=0.0,rhs=1.0;
        for(std::size_t f=0;f<6;++f) {
            if(!std::isfinite(neighbour[f]) || neighbour[f]<0.0 ||
               !std::isfinite(inverse_delta[f]) || inverse_delta[f]<0.0 ||
               !std::isfinite(diffusion_weight[f]) || diffusion_weight[f]<0.0)
                return std::numeric_limits<double>::quiet_NaN();
            diagonal+=diffusion_weight[f];
            rhs+=diffusion_weight[f]*neighbour[f];
        }
        if(!(diagonal>0.0)||!std::isfinite(diagonal)||!std::isfinite(rhs))
            return std::numeric_limits<double>::quiet_NaN();
        double lower=0.0,upper=rhs/diagonal;
        if(!std::isfinite(upper)) return std::numeric_limits<double>::quiet_NaN();
        // Reuse the previous cell value as a Newton seed, not as a
        // convergence certificate. The same bracket and residual apply.
        double value=std::isfinite(initial)?std::clamp(initial,lower,upper):upper;
        for(unsigned int it=0;it<64;++it) {
            const auto [residual,derivative]=residual_and_derivative(value);
            if(!std::isfinite(residual)||!std::isfinite(derivative)||!(derivative>0.0))
                return std::numeric_limits<double>::quiet_NaN();
            if(std::abs(residual)<=1e-12) return value;
            if(residual>0.0) upper=value;
            else lower=value;
            const double candidate=value-residual/derivative;
            const double next=(candidate>lower && candidate<upper)
                ? candidate : lower+0.5*(upper-lower);
            if(next==value) return value;
            value=next;
        }
        return value;
    }
};

inline WallDistanceGodunovRow wall_distance_godunov_row(
        const std::vector<double>& d,const WallDistanceGrid& g,std::size_t id,
        double gamma,const WallDistanceCutFaceOffsetCache* offsets) {
    WallDistanceGodunovRow row;
    const std::size_t k=id/(g.nx*g.ny),rem=id%(g.nx*g.ny),j=rem/g.nx,i=rem%g.nx;
    const auto face=[&](std::size_t f,std::size_t q,bool exists,bool paired,double h) {
        if(!exists) return;
        const double delta=offsets?offsets->delta(id,f):h;
        row.neighbour[f]=g.solid[q]?0.0:d[q];
        row.inverse_delta[f]=1.0/delta;
        if(paired) row.diffusion_weight[f]=gamma/(h*delta);
    };
    face(0,i?g.index(i-1,j,k):0,i>0,i+1<g.nx,g.spacing.x);
    face(1,i+1<g.nx?g.index(i+1,j,k):0,i+1<g.nx,i>0,g.spacing.x);
    face(2,j?g.index(i,j-1,k):0,j>0,j+1<g.ny,g.spacing.y);
    face(3,j+1<g.ny?g.index(i,j+1,k):0,j+1<g.ny,j>0,g.spacing.y);
    face(4,k?g.index(i,j,k-1):0,k>0,k+1<g.nz,g.spacing.z);
    face(5,k+1<g.nz?g.index(i,j,k+1):0,k+1<g.nz,k>0,g.spacing.z);
    return row;
}

// Evaluate the existing Godunov gradient independently of the scalar Newton
// iteration, and explicitly sum the diffusion fluxes.
inline double wall_distance_godunov_advection_residual(
        const std::vector<double>& d,const WallDistanceGrid& g,
        const std::vector<unsigned char>* fixed,double gamma,
        const WallDistanceBvh* bvh,const WallDistanceCutFaceOffsetCache* offsets) {
    if(d.size()!=g.points.size()||(fixed&&fixed->size()!=d.size())||g.solid.size()!=d.size())
        throw std::invalid_argument("Godunov residual shape mismatch");
    if(!(gamma>0.0)||!std::isfinite(gamma)||((bvh!=nullptr)!=(offsets!=nullptr)))
        throw std::invalid_argument("Godunov residual requires positive gamma and compatible geometry");
    double residual=0.0;
    for(std::size_t id=0;id<d.size();++id) {
        if(g.solid[id]) continue;
        if(!std::isfinite(d[id])||d[id]<0.0)
            return std::numeric_limits<double>::infinity();
        if(fixed&&(*fixed)[id]) continue;
        const auto row=wall_distance_godunov_row(d,g,id,gamma,offsets);
        double value=(bvh?godunov_gradient_at(*bvh,d,g,id,offsets)
                         :godunov_gradient_at(d,g,id))-1.0;
        for(std::size_t f=0;f<6;++f)
            value+=row.diffusion_weight[f]*(d[id]-row.neighbour[f]);
        if(!std::isfinite(value)) return std::numeric_limits<double>::infinity();
        residual=std::max(residual,std::abs(value));
    }
    return residual;
}

inline std::vector<double> godunov_advection_diffusion_distance(
        const WallSurface& s,const WallDistanceGrid& g,std::size_t max_iter,
        double gamma,std::size_t* used_iter,double* residual_out,
        std::size_t* active_nodes_out,std::size_t* seed_count_out) {
    if(!(gamma>0.0)||!std::isfinite(gamma))
        throw std::invalid_argument("Godunov advection-diffusion requires positive finite gamma");
    const double h=std::min({g.spacing.x,g.spacing.y,g.spacing.z});
    const WallDistanceBvh bvh(s);
    const WallDistanceCutFaceOffsetCache offsets(bvh,g);
    const auto seeds=wall_seed_nodes(bvh,g,1.6*std::max({g.spacing.x,g.spacing.y,g.spacing.z}));
    auto d=eikonal_fast_sweep(bvh,g,std::max<std::size_t>(8,max_iter/2));
    std::vector<unsigned char> fixed(d.size(),0);
    for(std::size_t id=0;id<d.size();++id) if(g.solid[id]) d[id]=0.0;
    for(const auto id:seeds) {d[id]=bvh.nearest_distance(g.points[id]);fixed[id]=1;}
    set_distance_outer_boundary(bvh,g,d,fixed);
    if(seed_count_out) *seed_count_out=seeds.size();
    if(active_nodes_out) {
        *active_nodes_out=0;
        for(std::size_t id=0;id<d.size();++id)
            if(!g.solid[id]&&!fixed[id]) ++*active_nodes_out;
    }
    std::size_t used=0;
    double residual=wall_distance_godunov_advection_residual(d,g,&fixed,gamma,&bvh,&offsets);
    for(std::size_t it=0;it<max_iter && !(residual<wall_distance_transport_residual_tolerance);++it) {
        double max_change=0.0;
        for(std::size_t ii=0;ii<d.size();++ii) {
            const auto id=(it&1u)?d.size()-1-ii:ii;
            if(g.solid[id]||fixed[id]) continue;
            const double next=wall_distance_godunov_row(d,g,id,gamma,&offsets).solve(d[id]);
            if(!std::isfinite(next)||next<0.0) {
                d[id]=std::numeric_limits<double>::quiet_NaN();
                if(used_iter) *used_iter=it+1;
                if(residual_out) *residual_out=std::numeric_limits<double>::infinity();
                return d;
            }
            max_change=std::max(max_change,std::abs(next-d[id]));
            d[id]=next;
        }
        used=it+1;
        if((it&3u)==3u||max_change<1e-10*h||used==max_iter)
            residual=wall_distance_godunov_advection_residual(d,g,&fixed,gamma,&bvh,&offsets);
    }
    if(used_iter) *used_iter=used;
    if(residual_out) *residual_out=residual;
    return d;
}

inline std::vector<double> hybrid_poisson_hamilton_jacobi_distance(
    const WallSurface& s,const WallDistanceGrid& g,std::size_t max_iter,
    double epsilon=0.25,double relaxation=0.9,
    std::size_t* used_iter=nullptr,double* residual_out=nullptr,
    double poisson_weight=1.0,
    std::size_t* poisson_iter_out=nullptr,double* poisson_residual_out=nullptr,
    std::size_t* clamp_activations=nullptr,
    std::size_t* active_nodes_out=nullptr,
    std::size_t* seed_count_out=nullptr) {
    // Tucker 2011: Poisson supplies an auxiliary front-propagation direction
    // (effectively a wall normal); H-J then propagates distance with that
    // direction, optionally blended with the evolving Eikonal direction.
    const double h=std::min({g.spacing.x,g.spacing.y,g.spacing.z});
    const WallDistanceBvh bvh(s);
    const WallDistanceCutFaceOffsetCache offsets(bvh,g);
    const auto seeds=wall_seed_nodes(bvh,g,1.6*std::max({g.spacing.x,g.spacing.y,g.spacing.z}));
    std::vector<unsigned char> fixed(g.points.size(),0);
    for(auto id:seeds) fixed[id]=1;

    std::size_t poisson_iter=0; double poisson_residual=0.0;
    const std::size_t poisson_max_iter=std::max<std::size_t>(200,4*max_iter);
    const auto phi=poisson_potential(bvh,g,poisson_max_iter,1.5,
                                     &poisson_iter,&poisson_residual,&offsets);
    if(poisson_iter_out) *poisson_iter_out=poisson_iter;
    if(poisson_residual_out) *poisson_residual_out=poisson_residual;

    std::vector<double> d(g.points.size(),std::numeric_limits<double>::infinity());
    auto grad_comp=[&](const std::vector<double>& f,std::size_t id,int a)->double {
        const std::size_t k=id/(g.nx*g.ny),rem=id%(g.nx*g.ny),j=rem/g.nx,i=rem%g.nx;
        if(a==0) {
            const bool hm=i>0, hp=i+1<g.nx;
            const auto im=hm?g.index(i-1,j,k):0, ip=hp?g.index(i+1,j,k):0;
            const bool fm=hm && !g.solid[im], fp=hp && !g.solid[ip];
            if(fm&&fp) return (f[ip]-f[im])/(2*g.spacing.x);
            if(fp) return (f[ip]-f[id])/g.spacing.x;
            if(fm) return (f[id]-f[im])/g.spacing.x;
        } else if(a==1) {
            const bool hm=j>0, hp=j+1<g.ny;
            const auto im=hm?g.index(i,j-1,k):0, ip=hp?g.index(i,j+1,k):0;
            const bool fm=hm && !g.solid[im], fp=hp && !g.solid[ip];
            if(fm&&fp) return (f[ip]-f[im])/(2*g.spacing.y);
            if(fp) return (f[ip]-f[id])/g.spacing.y;
            if(fm) return (f[id]-f[im])/g.spacing.y;
        } else {
            const bool hm=k>0, hp=k+1<g.nz;
            const auto im=hm?g.index(i,j,k-1):0, ip=hp?g.index(i,j,k+1):0;
            const bool fm=hm && !g.solid[im], fp=hp && !g.solid[ip];
            if(fm&&fp) return (f[ip]-f[im])/(2*g.spacing.z);
            if(fp) return (f[ip]-f[id])/g.spacing.z;
            if(fm) return (f[id]-f[im])/g.spacing.z;
        }
        return 0.0;
    };
    for(std::size_t id=0;id<d.size();++id) if(!g.solid[id]) {
        const double gx=grad_comp(phi,id,0),gy=grad_comp(phi,id,1),gz=grad_comp(phi,id,2);
        const double gn=std::sqrt(gx*gx+gy*gy+gz*gz);
        // At a Poisson-potential extremum grad(phi)=0 is a legitimate
        // medial-axis state: distance=sqrt(2*phi), NOT zero.
        d[id]=poisson_distance_from_potential(phi[id],gn);
    }
    for(auto id:seeds) d[id]=bvh.nearest_distance(g.points[id]);
    set_distance_outer_boundary(bvh,g,d,fixed);
    // The fixed set and finite-distance mask are invariant during transport.
    // Cache active IDs in ascending order for deterministic forward/reverse sweeps.
    std::vector<std::size_t> active_ids;
    active_ids.reserve(d.size());
    for(std::size_t id=0;id<d.size();++id)
        if(!g.solid[id] && !fixed[id] && std::isfinite(d[id])) active_ids.push_back(id);

    if(active_nodes_out) *active_nodes_out=active_ids.size();
    if(seed_count_out) *seed_count_out=seeds.size();

    const double relaxation_factor=std::clamp(relaxation,0.1,1.0);
    const double alpha=std::clamp(poisson_weight,0.0,1.0);
    const std::size_t steps=std::max<std::size_t>(20,max_iter);
    std::size_t used=steps; double final_residual=std::numeric_limits<double>::infinity();
    std::size_t clamps=0;

    // The Poisson field is immutable during transport. Cache its normalized
    // gradient once instead of rebuilding three finite-difference components
    // and a norm for every active node on every pseudo-time iteration.
    // Keep one entry per active ID to bound storage to the transport domain.
    std::vector<WallDistanceVec3> phi_direction;
    phi_direction.reserve(active_ids.size());
    for(const std::size_t id:active_ids) {
        const double px=grad_comp(phi,id,0),py=grad_comp(phi,id,1),pz=grad_comp(phi,id,2);
        const double pn=std::sqrt(px*px+py*py+pz*pz);
        phi_direction.push_back({pn>1e-14?px/pn:0.0,
                                 pn>1e-14?py/pn:0.0,
                                 pn>1e-14?pz/pn:0.0});
    }
    auto velocity=[&](std::size_t active_index,std::size_t id,
                      double& ux,double& uy,double& uz) {
        const auto& base=phi_direction[active_index];
        ux=base.x; uy=base.y; uz=base.z;
        if(alpha<1.0) {
            const double dx=grad_comp(d,id,0),dy=grad_comp(d,id,1),dz=grad_comp(d,id,2);
            const double dn=std::sqrt(dx*dx+dy*dy+dz*dz);
            if(dn>1e-14) {
                const double ex=dx/dn, ey=dy/dn, ez=dz/dn;
                // The Poisson potential uses a Neumann outer boundary,
                // whereas transported distance has exact geometric Dirichlet
                // data there. Reject auxiliary directions that disagree with
                // the evolving distance-front normal; otherwise corner
                // characteristics can remain incompatible with the boundary.
                const double cosine=ux*ex+uy*ey+uz*ez;
                const double trust=std::clamp((cosine-0.70)/0.30,0.0,1.0);
                const double local_alpha=alpha*trust;
                ux=local_alpha*ux+(1-local_alpha)*ex;
                uy=local_alpha*uy+(1-local_alpha)*ey;
                uz=local_alpha*uz+(1-local_alpha)*ez;
                const double n=std::sqrt(ux*ux+uy*uy+uz*uz);
                if(n>1e-14){ux/=n;uy/=n;uz/=n;}
            }
        }
    };

    for(std::size_t it=0;it<steps;++it) {
        double max_change=0.0;
        // A symmetric upwind Gauss-Seidel/Picard step replaces the explicit
        // pseudo-time update. The diagonal contains every positive face
        // contribution of -Gamma*Laplacian and U.grad(d). In particular,
        // for cut cells the Shortley-Weller coefficient uses 2/(dm+dp),
        // exactly as transport_laplacian_at() used in the true residual.
        // Freeze Gamma(d) and U at the beginning of each cell update; never
        // accept a small UPDATE as proof of a small nonlinear PDE residual.
        for(std::size_t sweep=0;sweep<2;++sweep) {
            for(std::size_t pos=0;pos<active_ids.size();++pos) {
                const std::size_t active_index=(sweep==0)
                    ? pos : active_ids.size()-1-pos;
                const std::size_t id=active_ids[active_index];
                const std::size_t k=id/(g.nx*g.ny), rem=id%(g.nx*g.ny),
                                  j=rem/g.nx, i=rem%g.nx;
                double ux,uy,uz; velocity(active_index,id,ux,uy,uz);
                const double gamma=epsilon*std::max(d[id],0.0);
                double diag=0.0, rhs=1.0;
                const auto axis=[&](int coord,std::size_t extent,
                                    std::size_t stride,double u,double h,
                                    std::size_t face) {
                    const bool has_minus=coord>0;
                    const bool has_plus=static_cast<std::size_t>(coord)+1<extent;
                    const std::size_t minus=has_minus?id-stride:0;
                    const std::size_t plus=has_plus?id+stride:0;
                    const double dm=has_minus?offsets.delta(id,face):h;
                    const double dp=has_plus?offsets.delta(id,face+1):h;
                    const auto include=[&](std::size_t q,double weight) {
                        diag+=weight;
                        if(!g.solid[q]) rhs+=weight*d[q];
                    };
                    if(has_minus) {
                        const double adv=u>0.0?u/dm:0.0;
                        const double diff=has_plus?gamma*2.0/((dm+dp)*dm):0.0;
                        include(minus,adv+diff);
                    }
                    if(has_plus) {
                        const double adv=u<0.0?-u/dp:0.0;
                        const double diff=has_minus?gamma*2.0/((dm+dp)*dp):0.0;
                        include(plus,adv+diff);
                    }
                };
                axis(static_cast<int>(i),g.nx,1,ux,g.spacing.x,0);
                axis(static_cast<int>(j),g.ny,g.nx,uy,g.spacing.y,2);
                axis(static_cast<int>(k),g.nz,g.nx*g.ny,uz,g.spacing.z,4);
                if(!(diag>0.0) || !std::isfinite(diag) || !std::isfinite(rhs))
                    continue; // true PDE residual remains nonzero: fail closed
                const double candidate=rhs/diag;
                if(!std::isfinite(candidate) || candidate<0.0) continue;
                const double nd=d[id]+relaxation_factor*(candidate-d[id]);
                max_change=std::max(max_change,std::abs(nd-d[id]));
                d[id]=nd;
            }
        }
        // Seed IDs are fixed and excluded from active_ids, so their exact
        // distances cannot change during transport. Re-querying the BVH for
        // every seed on every iteration was redundant work.
        if((it&3u)==3u||max_change<1e-10*h) {
            // Evaluate exactly the same upwind transport operator used by the
            // pseudo-time update. The previous diagnostic used a central
            // gradient here, so the reported residual could disagree with
            // the nonlinear operator actually being iterated.
            final_residual=0.0;
            for(std::size_t active_index=0;active_index<active_ids.size();++active_index) {
            const std::size_t id=active_ids[active_index];
                double ux,uy,uz; velocity(active_index,id,ux,uy,uz);
                const std::size_t k=id/(g.nx*g.ny),rem=id%(g.nx*g.ny),j=rem/g.nx,i=rem%g.nx;
                auto upwind=[&](double u,int axis)->double {
                    auto value=[&](std::size_t q)->double { return g.solid[q] ? 0.0 : d[q]; };
                    if(axis==0) {
                        if(u>=0.0) {
                            if(i==0) return 0.0;
                            const auto q=g.index(i-1,j,k);
                            return u*(d[id]-value(q))/offsets.delta(id,0);
                        }
                        if(i+1==g.nx) return 0.0;
                        const auto q=g.index(i+1,j,k);
                        return u*(value(q)-d[id])/offsets.delta(id,1);
                    }
                    if(axis==1) {
                        if(u>=0.0) {
                            if(j==0) return 0.0;
                            const auto q=g.index(i,j-1,k);
                            return u*(d[id]-value(q))/offsets.delta(id,2);
                        }
                        if(j+1==g.ny) return 0.0;
                        const auto q=g.index(i,j+1,k);
                        return u*(value(q)-d[id])/offsets.delta(id,3);
                    }
                    if(u>=0.0) {
                        if(k==0) return 0.0;
                        const auto q=g.index(i,j,k-1);
                        return u*(d[id]-value(q))/offsets.delta(id,4);
                    }
                    if(k+1==g.nz) return 0.0;
                    const auto q=g.index(i,j,k+1);
                    return u*(value(q)-d[id])/offsets.delta(id,5);
                };
                const double adv=upwind(ux,0)+upwind(uy,1)+upwind(uz,2);
                final_residual=std::max(final_residual,
                    std::abs(adv-1.0-epsilon*std::max(d[id],0.0)*transport_laplacian_at(bvh,d,g,id,&offsets)));
            }
            if(final_residual<1e-8&&max_change<1e-9*h){used=it+1;break;}
        }
    }
    if(used_iter) *used_iter=used;
    if(residual_out) *residual_out=final_residual;
    if(clamp_activations) *clamp_activations=clamps;
    return d;
}

inline double wall_distance_pde_residual_inf(WallDistanceMethod method,
                                                        const std::vector<double>& d,
                                                        const WallDistanceGrid& g,
                                                        const std::vector<unsigned char>* fixed,
                                                        double advection_diffusion_gamma,
                                                        const WallDistanceBvh* bvh,
                                                        double hamilton_jacobi_epsilon,
                                                        WallDistanceAdvectionDiffusionResidualBreakdown* breakdown) {
    if(breakdown) *breakdown={};
    if(d.size()!=g.points.size() || g.solid.size()!=g.points.size() ||
       (fixed && fixed->size()!=g.points.size()))
        throw std::invalid_argument("wall_distance_pde_residual_inf: field/grid size mismatch");
    if(method==WallDistanceMethod::ADVECTION_DIFFUSION_GODUNOV) {
        // The breakdown structure describes historical signed transport
        // only. The new scalar residual uses its own Hamiltonian.
        if(bvh) {
            const WallDistanceCutFaceOffsetCache offsets(*bvh,g);
            return wall_distance_godunov_advection_residual(
                d,g,fixed,advection_diffusion_gamma,bvh,&offsets);
        }
        return wall_distance_godunov_advection_residual(
            d,g,fixed,advection_diffusion_gamma,nullptr,nullptr);
    }
    double rmax=0.0;
    std::size_t fluid_samples=0;
    const auto accumulate=[&](double residual) {
        rmax=std::isfinite(residual)
            ? std::max(rmax,std::abs(residual))
            : std::numeric_limits<double>::infinity();
    };
    for(std::size_t id=0;id<d.size();++id) {
        if(g.solid[id]) continue;
        ++fluid_samples;
        // A missing or corrupt value is not a zero PDE residual. Check fixed
        // seeds too: otherwise an invalid boundary field can certify a solve.
        if(!std::isfinite(d[id]) || d[id]<0.0)
            return std::numeric_limits<double>::infinity();
        if(fixed && (*fixed)[id]) continue;
        if(method==WallDistanceMethod::EIKONAL) {
            const double grad=bvh ? godunov_gradient_at(*bvh,d,g,id)
                                  : godunov_gradient_at(d,g,id);
            accumulate(grad-1.0);
            continue;
        }
        if(method==WallDistanceMethod::HYBRID_POISSON_EIKONAL) {
            // This generic function has no Poisson-potential velocity field.
            // The hybrid's transport direction is not the Godunov gradient:
            // reporting a tiny Godunov residual here would certify a
            // DIFFERENT equation. Use the hybrid solver's residual_out.
            return std::numeric_limits<double>::infinity();
        }
        if(method==WallDistanceMethod::HAMILTON_JACOBI) {
            const double gamma=hamilton_jacobi_epsilon*std::max(d[id],0.0);
            const double grad=bvh ? godunov_gradient_at(*bvh,d,g,id)
                                  : godunov_gradient_at(d,g,id);
            const double lap=bvh ? transport_laplacian_at(*bvh,d,g,id)
                                 : laplacian_at(d,g,id);
            accumulate(grad-1.0-gamma*lap);
            continue;
        }
        if(method==WallDistanceMethod::ADVECTION_DIFFUSION) {
            const std::size_t k=id/(g.nx*g.ny), rem=id%(g.nx*g.ny), j=rem/g.nx, i=rem%g.nx;
            auto value=[&](std::size_t q)->double { return g.solid[q] ? 0.0 : d[q]; };
            auto one=[&](int axis)->double {
                double gm=0.0,gp=0.0;
                if(axis==0) {
                    if(i>0) gm=(d[id]-value(g.index(i-1,j,k)))/((bvh && g.solid[g.index(i-1,j,k)]) ? poisson_wall_offset(*bvh,g.points[id],g.points[g.index(i-1,j,k)],g.spacing.x) : g.spacing.x);
                    if(i+1<g.nx) gp=(value(g.index(i+1,j,k))-d[id])/((bvh && g.solid[g.index(i+1,j,k)]) ? poisson_wall_offset(*bvh,g.points[id],g.points[g.index(i+1,j,k)],g.spacing.x) : g.spacing.x);
                } else if(axis==1) {
                    if(j>0) gm=(d[id]-value(g.index(i,j-1,k)))/((bvh && g.solid[g.index(i,j-1,k)]) ? poisson_wall_offset(*bvh,g.points[id],g.points[g.index(i,j-1,k)],g.spacing.y) : g.spacing.y);
                    if(j+1<g.ny) gp=(value(g.index(i,j+1,k))-d[id])/((bvh && g.solid[g.index(i,j+1,k)]) ? poisson_wall_offset(*bvh,g.points[id],g.points[g.index(i,j+1,k)],g.spacing.y) : g.spacing.y);
                } else {
                    if(k>0) gm=(d[id]-value(g.index(i,j,k-1)))/((bvh && g.solid[g.index(i,j,k-1)]) ? poisson_wall_offset(*bvh,g.points[id],g.points[g.index(i,j,k-1)],g.spacing.z) : g.spacing.z);
                    if(k+1<g.nz) gp=(value(g.index(i,j,k+1))-d[id])/((bvh && g.solid[g.index(i,j,k+1)]) ? poisson_wall_offset(*bvh,g.points[id],g.points[g.index(i,j,k+1)],g.spacing.z) : g.spacing.z);
                }
                return std::max(gm,0.0)+std::min(gp,0.0);
            };
            const double gx=one(0), gy=one(1), gz=one(2);
            const double gn=std::sqrt(gx*gx+gy*gy+gz*gz);
            const double ux=gn>1e-14 ? gx/gn : 0.0;
            const double uy=gn>1e-14 ? gy/gn : 0.0;
            const double uz=gn>1e-14 ? gz/gn : 0.0;
            // Certify the same discrete equation as the in-place update in
            // advection_diffusion_distance(): normalized signed upwind U,
            // first-order face transport, and gamma/(h*delta) diffusion.
            // Godunov |grad d| plus a Shortley-Weller Laplacian is a different
            // operator and can stay O(1) after this solve reaches roundoff.
            double advection_lhs=0.0;
            double diffusion_lhs=0.0;
            const auto face=[&](std::size_t q,bool exists,bool minus_side,double h,double u,bool two_sided) {
                if(!exists) return;
                const double delta=(bvh && g.solid[q])
                    ? poisson_wall_offset(*bvh,g.points[id],g.points[q],h) : h;
                const double difference=d[id]-value(q);
                if(two_sided)
                    diffusion_lhs+=advection_diffusion_gamma*difference/(h*delta);
                if((minus_side && u>0.0) || (!minus_side && u<0.0))
                    advection_lhs+=std::abs(u)*difference/delta;
            };
            face(i>0?g.index(i-1,j,k):0,i>0,true,g.spacing.x,ux,i+1<g.nx);
            face(i+1<g.nx?g.index(i+1,j,k):0,i+1<g.nx,false,g.spacing.x,ux,i>0);
            face(j>0?g.index(i,j-1,k):0,j>0,true,g.spacing.y,uy,j+1<g.ny);
            face(j+1<g.ny?g.index(i,j+1,k):0,j+1<g.ny,false,g.spacing.y,uy,j>0);
            face(k>0?g.index(i,j,k-1):0,k>0,true,g.spacing.z,uz,k+1<g.nz);
            face(k+1<g.nz?g.index(i,j,k+1):0,k+1<g.nz,false,g.spacing.z,uz,k>0);
            const double lhs=advection_lhs+diffusion_lhs;
            const double row_residual=lhs-1.0;
            accumulate(row_residual);
            if(breakdown) {
                const bool cut_x=(i>0 && g.solid[g.index(i-1,j,k)]) ||
                                 (i+1<g.nx && g.solid[g.index(i+1,j,k)]);
                const bool cut_y=(j>0 && g.solid[g.index(i,j-1,k)]) ||
                                 (j+1<g.ny && g.solid[g.index(i,j+1,k)]);
                const bool cut_z=(k>0 && g.solid[g.index(i,j,k-1)]) ||
                                 (k+1<g.nz && g.solid[g.index(i,j,k+1)]);
                const unsigned int cut_axes=static_cast<unsigned int>(cut_x)+
                    static_cast<unsigned int>(cut_y)+static_cast<unsigned int>(cut_z);
                const double magnitude=std::isfinite(row_residual)
                    ? std::abs(row_residual) : std::numeric_limits<double>::infinity();
                if(magnitude>=breakdown->max_residual_inf) {
                    breakdown->max_residual_inf=magnitude;
                    breakdown->max_residual_cell=id;
                    breakdown->max_residual_advection=advection_lhs;
                    breakdown->max_residual_diffusion=diffusion_lhs;
                    breakdown->max_residual_lhs=lhs;
                    breakdown->max_residual_i=i;
                    breakdown->max_residual_j=j;
                    breakdown->max_residual_k=k;
                    breakdown->max_residual_x=g.points[id].x;
                    breakdown->max_residual_y=g.points[id].y;
                    breakdown->max_residual_z=g.points[id].z;
                    breakdown->max_residual_distance=d[id];
                    breakdown->max_residual_gx=gx;
                    breakdown->max_residual_gy=gy;
                    breakdown->max_residual_gz=gz;
                    breakdown->max_residual_gradient_norm=gn;
                    breakdown->max_residual_ux=ux;
                    breakdown->max_residual_uy=uy;
                    breakdown->max_residual_uz=uz;
                }
                const auto record=[&](double& maximum,std::size_t& samples) {
                    ++samples;
                    maximum=std::max(maximum,magnitude);
                };
                if(cut_axes==0) record(breakdown->interior_inf,breakdown->interior_samples);
                else if(cut_axes==1) record(breakdown->one_cut_axis_inf,breakdown->one_cut_axis_samples);
                else if(cut_axes==2) record(breakdown->two_cut_axes_inf,breakdown->two_cut_axes_samples);
                else record(breakdown->three_cut_axes_inf,breakdown->three_cut_axes_samples);
            }
        }
    }
    return fluid_samples>0 ? rmax : std::numeric_limits<double>::infinity();
}

// Default arguments deliberately not applied: callers must state the method
// they want. The overload below (compute_wall_distance(surface, grid, iter))
// exposes the recommended default at the call site so the choice remains
// visible in reviews.
// Viscosity regularization must vanish as the grid is refined if the
// objective is the EUCLIDEAN signed/unsigned distance, rather than the
// solution of a different finite-viscosity PDE.  The differential equations
// remain distinct; only their regularization amplitude is grid-consistent.
// These are conservative experimental defaults for the grid dispatcher, not
// tuned universal accuracy certificates.
inline double wall_distance_refinement_epsilon(const WallDistanceGrid& g) {
    const double h=std::min({g.spacing.x,g.spacing.y,g.spacing.z});
    const double diameter=std::max({static_cast<double>(g.nx-1)*g.spacing.x,
        static_cast<double>(g.ny-1)*g.spacing.y,
        static_cast<double>(g.nz-1)*g.spacing.z});
    return 0.25*h/diameter;
}
inline double wall_distance_refinement_diffusivity(const WallDistanceGrid& g) {
    // gamma has dimensions of length in U.grad(d)=1+gamma*laplacian(d).
    return 0.08*std::min({g.spacing.x,g.spacing.y,g.spacing.z});
}

inline WallDistanceResult compute_wall_distance(WallDistanceMethod method,const WallSurface& s,
                                                 const WallDistanceGrid& g,
                                                 std::size_t iterations=500,
                                                 WallDistanceAdvectionDiffusionDiagnostics* advection_diffusion_diagnostics=nullptr) {
    WallDistanceResult r;
    r.method=wall_distance_method_name(method);
    r.valid.assign(g.points.size(),1);
    switch(method) {
        case WallDistanceMethod::EXACT_GEOMETRIC:
            r.distance=exact_reference(s,g);
            r.converged=true;
            r.stopping_reason="direct";
            r.convergence_status=WallDistanceConvergenceStatus::DIRECT;
            r.geometrically_exact_on_input_mesh=true;
            break;
        case WallDistanceMethod::SEARCH_BASED:
            r.distance=search_based_reference(s,g,4.0*std::min({g.spacing.x,g.spacing.y,g.spacing.z}));
            r.converged=true;
            r.stopping_reason="direct";
            r.convergence_status=WallDistanceConvergenceStatus::DIRECT;
            r.geometrically_exact_on_input_mesh=true;
            break;
        case WallDistanceMethod::MESH_WAVE:
            r=graph_wave(s,g,false);
            r.converged=true;
            r.stopping_reason="graph_complete";
            r.convergence_status=WallDistanceConvergenceStatus::DIRECT;
            break;
        case WallDistanceMethod::DIRECTIONAL_MESH_WAVE:
            r=graph_wave(s,g,true);
            r.converged=true; // only label-propagation termination, NOT geometric accuracy
            // This legacy heuristic has no user-prescribed ignored direction.
            // It is not the directionalMeshWave metric defined by OpenFOAM.
            r.stopping_reason="graph_complete_nonstandard_directional_metric";
            r.convergence_status=WallDistanceConvergenceStatus::DIRECT;
            break;
        case WallDistanceMethod::POISSON: {
            // The Poisson potential is solved on all fluid nodes, rather than
            // propagated from exact wall-distance seeds.
            for(const auto solid:g.solid) if(!solid) ++r.active_pde_samples;
            WallDistancePoissonReconstructionAudit pa;
            r.distance=poisson_distance(s,g,iterations,1.5,&r.iterations,&r.residual_inf,&pa);
            const WallDistanceBvh pbvh(s);
            const auto wa=audit_poisson_wall_offsets(pbvh,g);
            r.poisson_wall_ray_hits=wa.ray_hit_count;
            r.poisson_wall_ray_misses=wa.ray_miss_count;
            r.poisson_wall_fallbacks=wa.fallback_count;
            r.poisson_wall_bad_alignment=wa.bad_alignment_count;
            // F-W1: degenerate-normal fallbacks observed on the audited cut
            // faces. nearest_normal() is only reached on the ray-miss
            // fallback path of poisson_wall_offset_diagnostic(), so this
            // counts the audited offsets whose fallback normal was degenerate.
            r.nearest_normal_fallbacks=pbvh.degenerate_normal_fallbacks();
            r.poisson_wall_min_alignment=wa.min_alignment;
            r.poisson_phi_min=pa.phi_min;
            r.poisson_phi_max=pa.phi_max;
            r.poisson_grad_min=pa.grad_min;
            r.poisson_grad_max=pa.grad_max;
            r.poisson_distance_l2_error=pa.distance_l2_error;
            r.poisson_distance_linf_error=pa.distance_linf_error;
            r.converged = std::isfinite(r.residual_inf) && r.residual_inf < 1e-8;
            r.convergence_status = r.converged ? WallDistanceConvergenceStatus::CONVERGED :
                                   (r.iterations >= iterations ? WallDistanceConvergenceStatus::MAX_ITER : WallDistanceConvergenceStatus::RESIDUAL_TOO_HIGH);
            r.stopping_reason = r.converged ? "converged" :
                                (r.iterations >= iterations ? "max_iter" : "residual_too_high");
            break;
        }
        case WallDistanceMethod::EIKONAL: {
            const WallDistanceBvh bvh(s);
            r.distance=eikonal_fast_sweep(s,g,iterations,&r.iterations);
            std::vector<unsigned char> fixed(g.points.size(),0);
            for(const auto id:wall_seed_nodes(bvh,g,1.6*std::max({g.spacing.x,g.spacing.y,g.spacing.z}))) {
                fixed[id]=1;
                ++r.exact_wall_seed_samples;
            }
            for (std::size_t id=0; id<g.points.size(); ++id)
                if (!g.solid[id] && !fixed[id]) ++r.active_pde_samples;
            r.residual_inf=wall_distance_pde_residual_inf(WallDistanceMethod::EIKONAL,r.distance,g,&fixed,0.05,&bvh);
            r.converged = std::isfinite(r.residual_inf) && r.residual_inf < 1e-8;
            r.convergence_status = r.converged ? WallDistanceConvergenceStatus::CONVERGED :
                                   (r.iterations >= iterations ? WallDistanceConvergenceStatus::MAX_ITER : WallDistanceConvergenceStatus::RESIDUAL_TOO_HIGH);
            r.stopping_reason = r.converged ? "converged" :
                                (r.iterations >= iterations ? "max_iter" : "residual_too_high");
            break;
        }
        case WallDistanceMethod::EIKONAL_SECOND_ORDER: {
            const WallDistanceBvh bvh(s);
            r.distance=second_order_eikonal_fast_sweep(s,g,iterations,&r.iterations);
            std::vector<unsigned char> fixed(g.points.size(),0);
            const double radius=1.6*std::max({g.spacing.x,g.spacing.y,g.spacing.z});
            for(const auto id:wall_seed_nodes(bvh,g,radius)) { fixed[id]=1; ++r.exact_wall_seed_samples; }
            for (std::size_t id=0; id<g.points.size(); ++id)
                if (!g.solid[id] && !fixed[id]) ++r.active_pde_samples;
            r.residual_inf=second_order_eikonal_residual_inf(r.distance,g,fixed);
            r.converged=std::isfinite(r.residual_inf) && r.residual_inf<1e-6;
            r.convergence_status=r.converged?WallDistanceConvergenceStatus::CONVERGED :
                (r.iterations>=iterations?WallDistanceConvergenceStatus::MAX_ITER:
                 WallDistanceConvergenceStatus::RESIDUAL_TOO_HIGH);
            r.stopping_reason=r.converged?"converged":
                (r.iterations>=iterations?"max_iter":"residual_too_high");
            break;
        }
        case WallDistanceMethod::HAMILTON_JACOBI: {
            r.distance=hamilton_jacobi_distance(s,g,iterations,wall_distance_refinement_epsilon(g),0.7,&r.iterations,&r.residual_inf,
                &r.positivity_clamp_activations,&r.active_pde_samples,&r.exact_wall_seed_samples);
            r.converged = std::isfinite(r.residual_inf) && r.residual_inf < 1e-6;
            r.convergence_status = r.converged ? WallDistanceConvergenceStatus::CONVERGED :
                                   (r.iterations >= iterations ? WallDistanceConvergenceStatus::MAX_ITER : WallDistanceConvergenceStatus::RESIDUAL_TOO_HIGH);
            r.stopping_reason = r.converged ? "converged" :
                                (r.iterations >= iterations ? "max_iter" : "residual_too_high");
            break;
        }
        case WallDistanceMethod::ADVECTION_DIFFUSION: {
            r.distance=advection_diffusion_distance(s,g,iterations,wall_distance_refinement_diffusivity(g),&r.iterations,&r.residual_inf,
                &r.active_pde_samples,&r.exact_wall_seed_samples,
                advection_diffusion_diagnostics,&r.converged);
            r.convergence_status = r.converged ? WallDistanceConvergenceStatus::CONVERGED :
                                   (r.iterations >= iterations ? WallDistanceConvergenceStatus::MAX_ITER : WallDistanceConvergenceStatus::RESIDUAL_TOO_HIGH);
            r.stopping_reason = r.converged ? "converged" :
                                (r.iterations >= iterations ? "max_iter" : "residual_too_high");
            break;
        }
        case WallDistanceMethod::ADVECTION_DIFFUSION_GODUNOV: {
            r.distance=godunov_advection_diffusion_distance(s,g,iterations,
                wall_distance_refinement_diffusivity(g),&r.iterations,&r.residual_inf,
                &r.active_pde_samples,&r.exact_wall_seed_samples);
            r.converged=std::isfinite(r.residual_inf) &&
                r.residual_inf<wall_distance_transport_residual_tolerance;
            r.convergence_status=r.converged?WallDistanceConvergenceStatus::CONVERGED:
                (r.iterations>=iterations?WallDistanceConvergenceStatus::MAX_ITER:
                 WallDistanceConvergenceStatus::RESIDUAL_TOO_HIGH);
            r.stopping_reason=r.converged?"converged":
                (r.iterations>=iterations?"max_iter":"residual_too_high");
            break;
        }
        case WallDistanceMethod::HYBRID_POISSON_EIKONAL: {
            std::size_t poisson_iter=0; double poisson_residual=0.0;
            r.distance=hybrid_poisson_hamilton_jacobi_distance(s,g,iterations,wall_distance_refinement_epsilon(g),0.45,
                &r.iterations,&r.residual_inf,0.25,&poisson_iter,&poisson_residual,
                &r.positivity_clamp_activations,&r.active_pde_samples,&r.exact_wall_seed_samples);
            r.auxiliary_iterations=poisson_iter;
            r.auxiliary_residual_inf=poisson_residual;
            r.converged = std::isfinite(r.residual_inf) &&
                r.residual_inf < wall_distance_transport_residual_tolerance &&
                std::isfinite(r.auxiliary_residual_inf) &&
                r.auxiliary_residual_inf < wall_distance_transport_residual_tolerance;
            r.convergence_status = r.converged ? WallDistanceConvergenceStatus::CONVERGED :
                                   (r.iterations >= iterations ? WallDistanceConvergenceStatus::MAX_ITER : WallDistanceConvergenceStatus::RESIDUAL_TOO_HIGH);
            r.stopping_reason = r.converged ? "converged" :
                (!std::isfinite(r.auxiliary_residual_inf) ||
                 r.auxiliary_residual_inf >= wall_distance_transport_residual_tolerance)
                    ? "auxiliary_poisson_residual_too_high" :
                (r.iterations >= iterations ? "max_iter" : "residual_too_high");
            break;
        }
    }
    // All five distance PDE methods can be fully constrained by BVH exact
    // wall seeds and outer-boundary data in very thin gaps. In such a case
    // the output really is exact point-to-triangle geometry, NOT a solved
    // Eikonal or transport PDE. Preserve this distinction in every result.
    if(method==WallDistanceMethod::EIKONAL ||
       method==WallDistanceMethod::EIKONAL_SECOND_ORDER ||
       method==WallDistanceMethod::HAMILTON_JACOBI ||
       method==WallDistanceMethod::ADVECTION_DIFFUSION ||
       method==WallDistanceMethod::ADVECTION_DIFFUSION_GODUNOV ||
       method==WallDistanceMethod::HYBRID_POISSON_EIKONAL) {
        std::size_t fluid_count=0;
        for(const auto solid:g.solid) if(!solid) ++fluid_count;
        if(method==WallDistanceMethod::EIKONAL ||
           method==WallDistanceMethod::EIKONAL_SECOND_ORDER)
            r.active_pde_samples=fluid_count>=r.exact_wall_seed_samples
                ? fluid_count-r.exact_wall_seed_samples : 0;
        if(fluid_count>0 && r.active_pde_samples==0) {
            r.converged=true;
            r.residual_inf=0.0; // an empty active discrete equation
            r.convergence_status=WallDistanceConvergenceStatus::DIRECT;
            r.stopping_reason="all_fluid_nodes_exact_bvh_seeds_or_outer_no_pde_solve";
            r.geometrically_exact_on_input_mesh=true;
        }
    }
    if(method==WallDistanceMethod::HAMILTON_JACOBI ||
       method==WallDistanceMethod::ADVECTION_DIFFUSION ||
       method==WallDistanceMethod::ADVECTION_DIFFUSION_GODUNOV ||
       method==WallDistanceMethod::HYBRID_POISSON_EIKONAL) {
        for(std::size_t k=0;k<g.nz;++k)
        for(std::size_t j=0;j<g.ny;++j)
        for(std::size_t i=0;i<g.nx;++i)
            if((i==0 || i+1==g.nx || j==0 || j+1==g.ny ||
                k==0 || k+1==g.nz) && !g.solid[g.index(i,j,k)])
                ++r.exact_outer_boundary_samples;
    }
    std::size_t fluid_samples=0, invalid_fluid_samples=0;
    for(std::size_t i=0;i<r.distance.size();++i) {
        if(g.solid[i]) { r.valid[i]=0; continue; }
        ++fluid_samples;
        if(!std::isfinite(r.distance[i]) || r.distance[i]<0.0) {
            r.valid[i]=0;
            ++invalid_fluid_samples;
        }
    }
    if(fluid_samples==0 || invalid_fluid_samples!=0) {
        r.converged=false;
        r.residual_inf=std::numeric_limits<double>::infinity();
        r.stopping_reason=fluid_samples==0 ? "no_fluid_samples" : "invalid_distance_field";
        r.convergence_status=WallDistanceConvergenceStatus::INVALID_FIELD;
    }
    return r;
}

// Convenience overload now defaults to the exact BVH distance on the input
// triangulated surface. Approximate PDE/graph methods must be opted into and
// qualified independently; the service API can enforce geometric accuracy.
inline WallDistanceResult compute_wall_distance(const WallSurface& s,
                                                 const WallDistanceGrid& g,
                                                 std::size_t iterations=500,
                                                 WallDistanceAdvectionDiffusionDiagnostics* advection_diffusion_diagnostics=nullptr) {
    return compute_wall_distance(default_wall_distance_method, s, g, iterations,
                                 advection_diffusion_diagnostics);
}

struct WallDistanceBenchmarkMetrics {
    double l2_relative{0.0};
    double linf_relative{0.0};
    double near_wall_l2_relative{0.0};
    double monotonicity_violations{0.0};
    std::size_t samples{0};
    std::size_t invalid_samples{0};
    std::size_t near_wall_samples{0};
};

inline WallDistanceBenchmarkMetrics compare_wall_distance(const WallDistanceGrid& g,
                                                          const std::vector<double>& ref,
                                                          const std::vector<double>& value,
                                                          double near_wall) {
    if(ref.size()!=g.points.size() || value.size()!=g.points.size() ||
       g.solid.size()!=g.points.size() || g.neighbours.size()!=g.points.size())
        throw std::invalid_argument("compare_wall_distance: field/grid size mismatch");
    if(!std::isfinite(near_wall) || near_wall<0.0)
        throw std::invalid_argument("compare_wall_distance: invalid near-wall width");
    double sum2=0.0, ref2=0.0, maxe=0.0, max_ref=0.0, near_sum2=0.0, near_ref2=0.0;
    std::size_t n=0, near_n=0, violations=0, invalid=0;
    for(std::size_t i=0;i<ref.size();++i) {
        if(g.solid[i]) continue;
        if(!std::isfinite(ref[i]) || !std::isfinite(value[i]) || ref[i]<0.0 || value[i]<0.0) {
            ++invalid;
            continue;
        }
        const double e=std::abs(value[i]-ref[i]); sum2+=e*e; ref2+=ref[i]*ref[i]; maxe=std::max(maxe,e); max_ref=std::max(max_ref,ref[i]); ++n;
        if(ref[i]<=near_wall) { near_sum2+=e*e; near_ref2+=ref[i]*ref[i]; ++near_n; }
        for(auto nb:g.neighbours[i]) if(!g.solid[nb] && ref[nb]>ref[i] && value[nb]+1e-12<value[i]) ++violations;
    }
    const double unavailable=std::numeric_limits<double>::infinity();
    // Never turn an empty set or a partially invalid field into an accuracy
    // success. Counts are retained so the caller can diagnose the failure.
    if(n==0 || invalid!=0 || !std::isfinite(sum2) || !std::isfinite(ref2) ||
       !std::isfinite(near_sum2) || !std::isfinite(near_ref2))
        return {unavailable,unavailable,unavailable,static_cast<double>(violations),n,invalid,near_n};
    return {std::sqrt(sum2/std::max(1e-30,ref2)),
            maxe/std::max(1e-30,max_ref),
            near_n>0 ? std::sqrt(near_sum2/std::max(1e-30,near_ref2)) : unavailable,
            static_cast<double>(violations),n,invalid,near_n};
}

} // namespace cfdx::physics
