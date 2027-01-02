#include "cfdx/physics/wall_distance_eikonal_multistencil.h"

#include <iostream>
#include <random>

using namespace cfdx::physics;

namespace {
void require(bool ok,const char* message) {
    if (!ok) throw std::runtime_error(message);
}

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

double exact_cube(WallDistanceVec3 p,double x=0.0) {
    return std::hypot(std::max({0.0,x-p.x,p.x-x-1.0}),
                      std::max({0.0,-p.y,p.y-1.0}),
                      std::max({0.0,-p.z,p.z-1.0}));
}
bool inside_cube(WallDistanceVec3 p,double x=0.0) {
    return p.x>x && p.x<x+1 && p.y>0 && p.y<1 && p.z>0 && p.z<1;
}
WallDistanceVec3 rotate(WallDistanceVec3 p,double a) {
    const double x=p.x-0.5,y=p.y-0.5;
    return {0.5+std::cos(a)*x-std::sin(a)*y,
            0.5+std::sin(a)*x+std::cos(a)*y,p.z};
}

void check_cube(bool rotated) {
    const double angle=rotated?std::acos(-1.0)/6:0.0;
    auto s=cube();
    for (auto& p:s.points) p=rotate(p,angle);
    const auto g=make_wall_distance_grid(33,33,33,{-0.5,-0.5,-0.5},
                                         {0.0625,0.0625,0.0625},[&](auto p) {
        return inside_cube(rotate(p,-angle));
    });
    const auto r=multistencil_eikonal(s,g,20);
    const auto old=compute_wall_distance(WallDistanceMethod::EIKONAL,s,g,20);
    std::vector<double> ref(g.points.size(),std::numeric_limits<double>::infinity());
    for (std::size_t id=0;id<ref.size();++id)
        if (!g.solid[id]) ref[id]=exact_cube(rotate(g.points[id],-angle));
    const auto e=compare_wall_distance(g,ref,r.distance,0.1875);
    const auto b=compare_wall_distance(g,ref,old.distance,0.1875);
    require(r.converged && r.active_samples>20000,"cube did not exercise the PDE");
    require(r.seed_samples==old.exact_wall_seed_samples,"changed seed band");
    require(e.invalid_samples==0 && e.l2_relative<0.6*b.l2_relative,
            "multi-stencil cube accuracy regression");
    for (std::size_t id=0;id<ref.size();++id)
        if (!g.solid[id]) for (auto nb:g.neighbours[id])
            require(g.solid[nb] || ref[nb]<=ref[id]+1e-12 ||
                    r.distance[nb]+1e-12>=r.distance[id],"strict cube ordering inversion");
    for (std::size_t id=0;id<r.fixed.size();++id)
        if (r.fixed[id]) require(std::abs(r.distance[id]-ref[id])<1e-12,"mutated seed");
}

void check_plane() {
    // Stretching the grid disables non-orthogonal rotated frames.
    const WallSurface s={{{0.13,-9,-9},{0.13,9,-9},{0.13,9,9},{0.13,-9,9}},
                         {{{0,1,2}},{{0,2,3}}}};
    const auto g=make_wall_distance_grid(17,7,7,{-0.5,-0.5,-0.5},
                                         {0.125,0.0625,0.25},
                                         [](auto p){return p.x<0.13;});
    const auto r=multistencil_eikonal(s,g,20);
    require(r.converged && r.active_samples>0,"stretched plane convergence");
    for (std::size_t id=0;id<r.distance.size();++id)
        if (!g.solid[id]) require(std::abs(r.distance[id]-(g.points[id].x-0.13))<1e-12,
                                  "stretched plane not exact");

    // A disconnected unseeded region cannot be reached across a solid mask.
    auto isolated=g;
    for (std::size_t k=0;k<g.nz;++k)
        for (std::size_t j=0;j<g.ny;++j) isolated.solid[g.index(11,j,k)]=1;
    const auto broken=multistencil_eikonal(s,isolated,20);
    require(!broken.converged && broken.invalid_samples>0 &&
            std::isinf(broken.defect_inf),"unseeded region falsely accepted");
    auto malformed=g;
    malformed.points.back().x+=0.01;
    bool rejected=false;
    try { (void)multistencil_eikonal(s,malformed,20); }
    catch (const std::invalid_argument&) { rejected=true; }
    require(rejected,"non-Cartesian layout accepted");
    rejected=false;
    try { (void)multistencil_eikonal(s,g,0); }
    catch (const std::invalid_argument&) { rejected=true; }
    require(rejected,"zero budget accepted");
}

void check_separated_fronts() {
    const auto left=cube(-0.65),right=cube(0.65);
    auto joined=left;
    const auto offset=joined.points.size();
    joined.points.insert(joined.points.end(),right.points.begin(),right.points.end());
    for (auto t:right.triangles) {
        for (auto& vertex:t.v) vertex+=offset;
        joined.triangles.push_back(t);
    }
    const auto g=make_wall_distance_grid(33,33,33,{-1,-1,-1},
                                         {0.09375,0.09375,0.09375},[](auto p) {
        return inside_cube(p,-0.65)||inside_cube(p,0.65);
    });
    const auto fused=multistencil_eikonal(joined,g,20);
    const auto split=separated_multistencil_eikonal({left,right},g,20);
    const auto reversed=separated_multistencil_eikonal({right,left},g,20);
    require(fused.converged && split.converged,"two-front stencil convergence");
    require(split.components==2 && split.distance==reversed.distance,
            "component order changed field");
    std::vector<double> ref(g.points.size(),std::numeric_limits<double>::infinity());
    std::size_t fused_under=0;
    for (std::size_t id=0;id<ref.size();++id) {
        if (g.solid[id]) continue;
        ref[id]=std::min(exact_cube(g.points[id],-0.65),exact_cube(g.points[id],0.65));
        if (fused.distance[id]+1e-12<ref[id]) ++fused_under;
        require(split.distance[id]+1e-12>=ref[id],"separated fronts underestimate");
    }
    require(fused_under>0,"two-front counterexample no longer exercised");
    const auto e=compare_wall_distance(g,ref,split.distance,0.28125);
    require(e.invalid_samples==0 && e.monotonicity_violations==0,
            "separated fronts violate geometry ordering");
}

void check_reciprocal_mask() {
    using namespace multistencil_eikonal_detail;
    std::mt19937 rng(83527);
    const std::array<WallDistanceVec3,5> spacings={{{1,1,1},{1,1,2},{1,2,1},
                                                     {2,1,1},{1,2,3}}};
    for (std::size_t trial=0;trial<512;++trial) {
        const std::size_t nx=3+rng()%8,ny=3+rng()%8,nz=3+rng()%8;
        const auto g=make_wall_distance_grid(nx,ny,nz,{0,0,0},
            spacings[trial%spacings.size()],
            [&](auto){return rng()%100<trial%101;});
        const Stencil stencil(g);
        for (std::size_t k=0;k<nz;++k) for (std::size_t j=0;j<ny;++j)
            for (std::size_t i=0;i<nx;++i) {
                const auto id=g.index(i,j,k);
                std::uint32_t expected=0;
                if (!g.solid[id]) for (std::size_t q=0;q<directions.size();++q)
                    if (stencil.enabled(q)) {
                        if (stencil.admissible(i,j,k,directions[q],-1))
                            expected|=1u<<(2*q);
                        if (stencil.admissible(i,j,k,directions[q],1))
                            expected|=1u<<(2*q+1);
                    }
                require(stencil.allowed[id]==expected,"reciprocal mask changed a link");
            }
    }
}

void check_pruning() {
    using namespace multistencil_eikonal_detail;
    const auto g=make_wall_distance_grid(3,3,3,{0,0,0},{1,1,1},[](auto){return false;});
    const Stencil stencil(g);
    const double inf=std::numeric_limits<double>::infinity();
    std::mt19937 rng(12345);
    std::uniform_real_distribution<double> sample(0.0,4.0);
    std::vector<double> d(g.points.size());
    const auto id=g.index(1,1,1);
    for (int trial=0;trial<8192;++trial) {
        for (auto& v:d) {
            switch (trial<4096 ? 0 : 1+(trial-4096)%3) {
                case 0:
                    v=rng()%4==0?inf:sample(rng);
                    break;
                case 1:
                    v=rng()%4==0?inf:static_cast<double>(rng()%5);
                    break;
                case 2:
                    v=rng()%4==0?std::nextafter(1.0,inf):1.0;
                    break;
                default:
                    v=rng()%4==0?std::nextafter(1.0,0.0):1.0;
                    break;
            }
        }
        std::array<double,13> a{};
        for (std::size_t q=0;q<directions.size();++q)
            a[q]=std::min(d[static_cast<std::size_t>(static_cast<std::ptrdiff_t>(id)-stencil.offsets[q])],
                          d[static_cast<std::size_t>(static_cast<std::ptrdiff_t>(id)+stencil.offsets[q])]);
        double expected=inf;
        const auto frame=[&](std::size_t p,std::size_t q,std::size_t r) {
            expected=std::min(expected,root({a[p],a[q],a[r]},
                {stencil.lengths[p],stencil.lengths[q],stencil.lengths[r]}));
        };
        frame(0,1,2); frame(3,4,2); frame(5,6,1); frame(7,8,0);
        for (std::size_t p=9;p<13;++p) for (std::size_t q=3;q<9;++q) {
            const auto u=directions[p],v=directions[q];
            if (u[0]*v[0]+u[1]*v[1]+u[2]*v[2]==0)
                expected=std::min(expected,root({a[p],a[q],inf},
                    {stencil.lengths[p],stencil.lengths[q],1.0}));
        }
        const double actual=stencil.update(d,1,1,1);
        require((std::isinf(expected) && std::isinf(actual)) ||
                std::abs(actual-expected)<1e-14,"pruning changed stencil root");
    }
}

void check_root() {
    using multistencil_eikonal_detail::root;
    const double inf=std::numeric_limits<double>::infinity();
    const double value=root({1e9,1e9,1e9},{0.25,0.25,0.25});
    require(std::abs((value-1e9)-0.25/std::sqrt(3.0))<1e-7,"shift stability");
    require(root({1.0,inf,inf},{0.25,0.25,0.25})==1.25,"one-direction root");
    require(std::isinf(root({inf,inf,inf},{1.0,1.0,1.0})),"no causal neighbour");
    for (int i=0;i<20;++i) {
        const double d=0.03*i;
        const double a=root({d,0.4,0.7},{0.2,0.3,0.4});
        const double b=root({d+0.001,0.4,0.7},{0.2,0.3,0.4});
        require(b>=a,"nonmonotone orthogonal update");
        const auto sq=[](double x){return x*x;};
        const double norm2=sq(std::max(0.0,a-d)/0.2)+
            sq(std::max(0.0,a-0.4)/0.3)+sq(std::max(0.0,a-0.7)/0.4);
        require(std::abs(norm2-1.0)<1e-12,"root fails positive-part equation");
    }
}
} // namespace

int main() {
    check_root();
    check_plane();
    check_cube(false);
    check_cube(true);
    check_separated_fronts();
    check_pruning();
    check_reciprocal_mask();
    std::cout<<"PASS: causal roots, stretched plane, invalid/disconnected grid, aligned and rotated cubes, separated fronts 8192 stencil comparisons and reciprocal masks\n";
}
