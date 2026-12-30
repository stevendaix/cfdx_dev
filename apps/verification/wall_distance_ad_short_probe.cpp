#include "cfdx/physics/wall_distance.h"
#include <iostream>
#include <iomanip>
#include <string>
using namespace cfdx::physics;
int main(int argc,char** argv){
    constexpr std::size_t n=128;
    std::size_t budget=96;
    if(argc>2) {std::cerr<<"usage: wall_distance_ad_short_probe [sweeps (1..512)]\n";return 2;}
    if(argc==2) {
        try {
            std::size_t used=0;
            const std::string input=argv[1];
            const auto v=std::stoul(input,&used);
            if(used!=input.size() || v<1 || v>512) throw std::invalid_argument("budget");
            budget=v;
        } catch(const std::exception&) {
            std::cerr<<"invalid short diagnostic budget (1..512)\n";return 2;
        }
    }
    WallSurface surface;
    surface.points={{0,0,0},{1,0,0},{1,1,0},{0,1,0},{0,0,1},{1,0,1},{1,1,1},{0,1,1}};
    const std::array<std::array<std::size_t,4>,6> q={{{{0,3,2,1}},{{4,5,6,7}},{{0,1,5,4}},{{1,2,6,5}},{{2,3,7,6}},{{3,0,4,7}}}};
    for(const auto& f:q){surface.triangles.push_back({{f[0],f[1],f[2]}});surface.triangles.push_back({{f[0],f[2],f[3]}});}
    const double h=2./(n-1);
    auto grid=make_wall_distance_grid(n,n,n,{-.5,-.5,-.5},{h,h,h},[](const WallDistanceVec3& p){
        return p.x>=0&&p.x<=1&&p.y>=0&&p.y<=1&&p.z>=0&&p.z<=1;});
    WallDistanceAdvectionDiffusionDiagnostics d;d.dense_tail_sweeps=24;
    d.probe_cells={21121,21249,16549,16550,606337,622721};
    const auto r=compute_wall_distance(WallDistanceMethod::ADVECTION_DIFFUSION,surface,grid,budget,&d);
    std::cerr<<std::setprecision(16)<<"n="<<n<<" budget="<<budget<<" residual="<<r.residual_inf<<" converged="<<r.converged<<" iterations="<<r.iterations<<"\n";
    std::cout<<"iteration,residual,maxcell,probe,centre,xm,xp,ym,yp,zm,zp\n"<<std::setprecision(17);
    for(const auto& s:d.history) {
        for(const auto& p:s.probes){std::cout<<s.iteration<<','<<s.residual_inf<<','<<s.residual.max_residual_cell<<','<<p.cell<<','<<p.centre;for(double v:p.neighbour)std::cout<<','<<v;std::cout<<'\n';}
    }
}
