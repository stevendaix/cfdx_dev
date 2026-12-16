// Independent analytical references, raw algorithms only; no BVH correction.
// c++ -std=c++17 -O3 -Isrc tests/benchmarks/wall_distance_eikonal_multistencil.cpp -o eikonal_bench
// ./eikonal_bench           # N17,33,65; all methods
// ./eikonal_bench --fine    # N128; first-order and experimental method only
#include "cfdx/physics/wall_distance_eikonal_multistencil.h"

#include <chrono>
#include <iomanip>
#include <iostream>

using namespace cfdx::physics;

namespace {
WallSurface cube(double x=0.0) {
    WallSurface s;
    s.points={{x,0,0},{x+1,0,0},{x+1,1,0},{x,1,0},
              {x,0,1},{x+1,0,1},{x+1,1,1},{x,1,1}};
    const std::array<std::array<std::size_t,4>,6> faces={{
        {0,3,2,1},{4,5,6,7},{0,1,5,4},{1,2,6,5},{2,3,7,6},{3,0,4,7}}};
    for (const auto& f:faces) {
        s.triangles.push_back({{f[0],f[1],f[2]}});
        s.triangles.push_back({{f[0],f[2],f[3]}});
    }
    return s;
}
WallDistanceVec3 rotate(WallDistanceVec3 p,double a) {
    const double x=p.x-0.5,y=p.y-0.5;
    return {0.5+std::cos(a)*x-std::sin(a)*y,
            0.5+std::sin(a)*x+std::cos(a)*y,p.z};
}
bool inside_cube(WallDistanceVec3 p,double x=0.0) {
    return p.x>x && p.x<x+1 && p.y>0 && p.y<1 && p.z>0 && p.z<1;
}
double analytic_cube(WallDistanceVec3 p,double x=0.0) {
    return std::hypot(std::max({0.0,x-p.x,p.x-x-1.0}),
                      std::max({0.0,-p.y,p.y-1.0}),
                      std::max({0.0,-p.z,p.z-1.0}));
}
void append(WallSurface& s,const WallSurface& other) {
    const auto offset=s.points.size();
    s.points.insert(s.points.end(),other.points.begin(),other.points.end());
    for (auto tri:other.triangles) {
        for (auto& vertex:tri.v) vertex+=offset;
        s.triangles.push_back(tri);
    }
}
} // namespace

int main(int argc,char** argv) {
    const bool fine=argc==2 && std::string(argv[1])=="--fine";
    if (argc!=1 && !fine) return 2;
    std::cout<<"geometry,n,method,l2_percent,linf_relative,near_wall_l2,"
             <<"analytic_inversions,bvh_inversions,strict_inversions,underestimates,"
             <<"invalid,converged,method_specific_defect,wall_seeds,seconds\n";
    for (const std::string geo:{"cube","rotated_cube","shifted_plane","two_cubes"})
        for (const int n:(fine?std::vector<int>{128}:std::vector<int>{17,33,65})) {
            const bool two=geo=="two_cubes";
            const double h=(two?3.0:2.0)/(n-1);
            auto s=cube();
            const double angle=std::acos(-1.0)/6;
            if (geo=="rotated_cube") for (auto& p:s.points) p=rotate(p,angle);
            if (geo=="shifted_plane")
                s={{{0.13,-9,-9},{0.13,9,-9},{0.13,9,9},{0.13,-9,9}},
                   {{{0,1,2}},{{0,2,3}}}};
            if (two) { s=cube(-0.65); append(s,cube(0.65)); }
            const auto trans=[&](auto p) { return geo=="rotated_cube"?rotate(p,-angle):p; };
            const auto inside=[&](auto p) {
                if (geo=="shifted_plane") return p.x<0.13;
                if (two) return inside_cube(p,-0.65)||inside_cube(p,0.65);
                return inside_cube(trans(p));
            };
            const auto exact=[&](auto p) {
                if (geo=="shifted_plane") return std::abs(p.x-0.13);
                if (two) return std::min(analytic_cube(p,-0.65),analytic_cube(p,0.65));
                return analytic_cube(trans(p));
            };
            const auto g=make_wall_distance_grid(n,n,n,two?WallDistanceVec3{-1,-1,-1}:
                                                 WallDistanceVec3{-0.5,-0.5,-0.5},
                                                 {h,h,h},inside);
            const auto bvh=search_based_reference(s,g,0);
            std::vector<double> ref(g.points.size(),std::numeric_limits<double>::infinity());
            for (std::size_t id=0;id<ref.size();++id)
                if (!g.solid[id]) {
                    ref[id]=exact(g.points[id]);
                    if (std::abs(ref[id]-bvh[id])>1e-12)
                        throw std::runtime_error("analytic and BVH references disagree");
                }
            for (int m=0;m<(two?4:3);++m) {
                if (fine && m==1) continue;
                const auto t0=std::chrono::steady_clock::now();
                std::vector<double> v;
                bool converged;
                double residual;
                std::size_t seeds;
                if (m<2) {
                    auto r=compute_wall_distance(m==0?WallDistanceMethod::EIKONAL:
                                                 WallDistanceMethod::EIKONAL_SECOND_ORDER,s,g,100);
                    v=std::move(r.distance);
                    converged=r.converged;
                    residual=r.residual_inf;
                    seeds=r.exact_wall_seed_samples;
                } else if (m==2) {
                    auto r=multistencil_eikonal(s,g,100);
                    v=std::move(r.distance);
                    converged=r.converged;
                    residual=r.defect_inf;
                    seeds=r.seed_samples;
                } else {
                    auto r=separated_multistencil_eikonal({cube(-0.65),cube(0.65)},g,100);
                    v=std::move(r.distance);
                    converged=r.converged;
                    residual=r.maximum_component_defect;
                    seeds=r.total_seeds;
                }
                const auto t1=std::chrono::steady_clock::now();
                const auto e=compare_wall_distance(g,ref,v,3*h);
                const auto e_bvh=compare_wall_distance(g,bvh,v,3*h);
                std::size_t strict=0,under=0;
                for (std::size_t id=0;id<ref.size();++id) {
                    if (g.solid[id] || !std::isfinite(v[id])) continue;
                    if (v[id]+1e-12<ref[id]) ++under;
                    for (auto nb:g.neighbours[id])
                        if (!g.solid[nb] && ref[nb]>ref[id]+1e-12 &&
                            v[nb]+1e-12<v[id]) ++strict;
                }
                std::cout<<std::setprecision(10)<<geo<<","<<n<<","
                         <<(m==0?"eikonal_o1":m==1?"eikonal_o2":m==2?"multistencil":"separated")
                         <<","<<100*e.l2_relative<<","<<e.linf_relative<<","<<e.near_wall_l2_relative
                         <<","<<e.monotonicity_violations<<","<<e_bvh.monotonicity_violations
                         <<","<<strict<<","<<under<<","<<e.invalid_samples<<","<<converged
                         <<","<<residual<<","<<seeds<<","
                         <<std::chrono::duration<double>(t1-t0).count()<<std::endl;
            }
        }
}
