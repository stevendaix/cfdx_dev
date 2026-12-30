#include "cfdx/physics/wall_distance.h"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
using namespace cfdx::physics;

int main(int argc,char** argv) {
    if(argc!=4) {std::cerr<<"usage: native {init|evaluate|certify} N prefix\n";return 2;}
    const std::string mode=argv[1],prefix=argv[3];
    std::size_t n=std::stoul(argv[2]);
    if(n<8||n>128) return 2;
    const double h=2./(n-1);
    WallSurface surface;
    surface.points={{0,0,0},{1,0,0},{1,1,0},{0,1,0},{0,0,1},{1,0,1},{1,1,1},{0,1,1}};
    const std::array<std::array<std::size_t,4>,6> q={{{{0,3,2,1}},{{4,5,6,7}},{{0,1,5,4}},{{1,2,6,5}},{{2,3,7,6}},{{3,0,4,7}}}};
    for(const auto& f:q){surface.triangles.push_back({{f[0],f[1],f[2]}});surface.triangles.push_back({{f[0],f[2],f[3]}});}
    const auto g=make_wall_distance_grid(n,n,n,{-.5,-.5,-.5},{h,h,h},[](const WallDistanceVec3& p){
        return p.x>=0&&p.x<=1&&p.y>=0&&p.y<=1&&p.z>=0&&p.z<=1;});
    const WallDistanceBvh bvh(surface);
    auto d=eikonal_fast_sweep(bvh,g,64);
    std::vector<unsigned char> fixed(d.size(),0), kind(d.size(),0);
    for(std::size_t id=0;id<d.size();++id) if(g.solid[id]) d[id]=0.0;
    for(auto id:wall_seed_nodes(bvh,g,1.6*h)) {fixed[id]=1;d[id]=bvh.nearest_distance(g.points[id]);}
    set_distance_outer_boundary(bvh,g,d,fixed);
    std::size_t active=0,cut=0;
    for(std::size_t id=0;id<d.size();++id) {
        kind[id]=g.solid[id]?2:fixed[id]?1:0;
        if(kind[id]!=0) continue;
        ++active;
        const auto i=id%n,j=id/n%n,k=id/(n*n);
        if(i==0||j==0||k==0||i+1==n||j+1==n||k+1==n) return 3;
        for(auto q:{id-1,id+1,id-n,id+n,id-n*n,id+n*n}) if(g.solid[q]) ++cut;
    }
    const auto residual=[&](const std::vector<double>& x) {
        return wall_distance_pde_residual_inf(WallDistanceMethod::ADVECTION_DIFFUSION,x,g,&fixed,.08*h,&bvh);
    };
    std::cout<<std::setprecision(17)<<"N="<<n<<" active="<<active<<" cut="<<cut<<" initial_residual="<<residual(d)<<'\n';
    if(cut!=0) return 3; // Python research stencil valid only on active non-cut interior rows.
    if(mode=="init") {
        std::ofstream a(prefix+".initial",std::ios::binary), b(prefix+".mask",std::ios::binary);
        a.write(reinterpret_cast<const char*>(d.data()),d.size()*sizeof(double));
        b.write(reinterpret_cast<const char*>(kind.data()),kind.size());
        return a&&b?0:4;
    }
    if(mode!="certify" && mode!="evaluate") return 2;
    const auto read=[&](const std::string& path,std::vector<double>& x) {
        std::ifstream in(path,std::ios::binary);
        return static_cast<bool>(in.read(reinterpret_cast<char*>(x.data()),x.size()*sizeof(double))) &&
            in.peek()==std::char_traits<char>::eof();
    };
    std::vector<double> prev(d.size()),curr(d.size());
    if(!read(prefix+".out",curr)) return 4;
    if(mode=="certify") {
        if(!read(prefix+".prev",prev)) return 4;
    } else {
        prev=curr; // evaluate only; never report or accept an update gate.
    }
    double update=0;std::size_t corrupt=0,fixed_drift=0;
    for(std::size_t id=0;id<d.size();++id) {
        if(!std::isfinite(curr[id])||curr[id]<0||!std::isfinite(prev[id])||prev[id]<0) ++corrupt;
        if(kind[id]&&(curr[id]!=d[id]||prev[id]!=d[id])) ++fixed_drift;
        if(!kind[id]) update=std::max(update,std::abs(curr[id]-prev[id]));
    }
    if(corrupt||fixed_drift) {std::cout<<"invalid="<<corrupt<<" fixed_drift="<<fixed_drift<<"\n";return 5;}
    std::vector<double> reference(d.size(),0.),analytic(d.size(),0.);
    double oracle_difference=0;
    for(std::size_t id=0;id<d.size();++id) if(!g.solid[id]) {
        reference[id]=bvh.nearest_distance(g.points[id]);
        const auto p=g.points[id];
        const double ox=p.x<0?-p.x:(p.x>1?p.x-1:0);
        const double oy=p.y<0?-p.y:(p.y>1?p.y-1:0);
        const double oz=p.z<0?-p.z:(p.z>1?p.z-1:0);
        analytic[id]=std::sqrt(ox*ox+oy*oy+oz*oz);
        oracle_difference=std::max(oracle_difference,std::abs(reference[id]-analytic[id]));
    }
    if(oracle_difference>1e-12) return 7;
    const auto m=compare_wall_distance(g,analytic,curr,2*h);
    const auto bvh_metrics=compare_wall_distance(g,reference,curr,2*h);
    auto res=residual(curr);auto prevres=residual(prev);
    std::cout<<"native_residual="<<res;
    if(mode=="certify") std::cout<<" previous_residual="<<prevres<<" max_update="<<update<<" gate_update="<<1e-8*h;
    else std::cout<<" update_gate=not_evaluated";
    std::cout<<" fixed_drift="<<fixed_drift<<" relative_l2="<<m.l2_relative<<" relative_linf="<<m.linf_relative
             <<" near_l2="<<m.near_wall_l2_relative<<" monotonicity_violations="<<m.monotonicity_violations<<" bvh_violations="<<bvh_metrics.monotonicity_violations<<" oracle_difference="<<oracle_difference<<"\n";
    return (mode=="evaluate" || (res<1e-8&&update<1e-8*h))?0:6;
}
