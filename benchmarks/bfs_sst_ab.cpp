#include "cfdx/physics/steady_incompressible_solver.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using namespace cfdx::core;
using namespace cfdx::physics;

// One layer of hexahedra, step height 1, reduced SST diagnostic domain [-4,20] x [0,9].
static Mesh step_mesh(int n, int refine) {
    Mesh m;
    const int up=3*n, down=6*n*refine, nx=up+down, ny=4*n;
    auto id=[=](int i,int j,int k)->FaceIndex {return (i*(ny+1)+j)*2+k;};
    m.points().resize((nx+1)*(ny+1)*2);
    const bool graded=std::getenv("BFS_GRADED")!=nullptr;
    auto spacing=[](int count,double length) {
        double lo=1.,hi=10.;
        for(int iter=0;iter<60;++iter) {
            double q=(lo+hi)/2;
            if(.001*(std::pow(q,count)-1)/(q-1)<length) lo=q;
            else hi=q;
        }
        return (lo+hi)/2;
    };
    const double lower=spacing(n,1),upper=spacing(3*n/2,4);
    auto height=[&](int j) {
        if(!graded) return j<=n?std::pow(double(j)/n,2):5-4*std::cos(3.141592653589793*(j-n)/(3*n));
        if(j<n) return .001*(std::pow(lower,j)-1)/(lower-1);
        int row=std::min(j-n,ny-j);
        double y=.001*(std::pow(upper,row)-1)/(upper-1);
        return j-n<=ny-j?1+y:9-y;
    };
    for(int i=0;i<=nx;i++) for(int j=0;j<=ny;j++) for(int k=0;k<2;k++)
        m.points().set(id(i,j,k),i<=up?(i-up)*4.0/up:(i-up)*20.0/down,height(j),double(k));
    std::map<std::vector<FaceIndex>,FaceIndex> ids;
    std::vector<int> owner, neighbour;
    std::vector<std::string> names;
    for(int i=0;i<nx;i++) for(int j=i<up?n:0;j<ny;j++) {
        std::vector<FaceIndex> faces;
        auto face=[&](std::vector<FaceIndex> v,std::string name) {
            auto key=v;
            std::sort(key.begin(),key.end());
            auto [it,added]=ids.emplace(key,owner.size());
            faces.push_back(it->second);
            if(added) {
                m.faces().push_face(v);
                owner.push_back(m.n_cells());
                neighbour.push_back(-1);
                names.push_back(name);
            } else neighbour[it->second]=m.n_cells();
        };
        auto a=id(i,j,0),b=id(i+1,j,0),c=id(i+1,j+1,0),d=id(i,j+1,0);
        face({a,d,c,b},"front");
        face({a+1,b+1,c+1,d+1},"back");
        face({a,b,b+1,a+1},"wall");
        face({d,d+1,c+1,c},"wall");
        face({a,a+1,d+1,d},i==0?"inlet"+std::to_string(j):"wall");
        face({b,c,c+1,b+1},"outlet");
        m.cells().push_cell(faces);
    }
    m.ownership().resize(owner.size());
    std::map<std::string,Patch> patches;
    for(size_t f=0;f<owner.size();f++) {
        m.ownership().set_owner(f,owner[f]);
        m.ownership().set_neighbour(f,neighbour[f]);
        if(neighbour[f]<0) patches[names[f]].face_ids.push_back(f);
    }
    for(auto& [name,p]:patches) {
        p.name=name;
        p.type=name=="wall"?PatchType::WALL:name.starts_with("inlet")?PatchType::INLET:
               name=="outlet"?PatchType::OUTLET:PatchType::EMPTY;
        m.boundary().add_patch(p);
    }
    return m;
}

int main(int argc,char** argv) try {
    if(argc!=12) return 2;
    int level=std::stoi(argv[1]);
    if(level<4 || level>64) return 2;
    std::string scheme=argv[2];
    int refine=std::stoi(argv[3]);
    if(level%2 || refine<1 || refine>4) return 2;
    Mesh mesh=step_mesh(level,refine);
    if(!mesh.topo_validate().ok) return 3;

    constexpr double Re_h=37500.0;
    constexpr double U_bulk=1.0;
    constexpr double rho=1.0;
    constexpr double nu=U_bulk/Re_h;

    Field<double,Location::CELL> U(mesh.n_cells(),"U","m/s",3);
    Field<double,Location::CELL> p(mesh.n_cells(),"p","Pa",1);
    U.fill(0.0); p.fill(0.0);

    VelocityBoundaryConditions ubc;

    ubc["inlet"]={VelocityBoundaryCondition::Type::FIXED_VALUE,{1.0,0.0,0.0}};
    ubc["outlet"]={VelocityBoundaryCondition::Type::ZERO_GRADIENT,{0,0,0}};
    ubc["wall"]={VelocityBoundaryCondition::Type::FIXED_VALUE,{0,0,0}};
    ubc["front"]={VelocityBoundaryCondition::Type::ZERO_GRADIENT,{0,0,0}};
    ubc["back"]={VelocityBoundaryCondition::Type::ZERO_GRADIENT,{0,0,0}};

    ScalarBoundaryConditions pbc;
    pbc["inlet"]={ScalarBoundaryType::ZERO_GRADIENT,0,0};
    pbc["outlet"]={ScalarBoundaryType::FIXED_VALUE,0,0};
    pbc["wall"]={ScalarBoundaryType::ZERO_GRADIENT,0,0};
    pbc["front"]={ScalarBoundaryType::ZERO_GRADIENT,0,0};
    pbc["back"]={ScalarBoundaryType::ZERO_GRADIENT,0,0};

    IncompressibleSolverControls c;
    c.algorithm=PressureVelocityAlgorithm::SIMPLE;
    c.density=rho; c.kinematic_viscosity=nu;
    c.linear_max_iterations=3000; c.linear_tolerance=1e-10;
    c.convergence.max_iterations=std::stoi(argv[7]);
    c.convergence.relative_tolerance=1e-8;
    c.convergence.continuity_tolerance=1e-8;
    c.coupling.alpha_u=std::stod(argv[4]); c.coupling.alpha_p=std::stod(argv[8]);
    c.use_bounded_convection=true;
    if(scheme=="upwind") c.convection_scheme=ConvectionScheme::UPWIND;
    else if(scheme=="tvd") c.convection_scheme=ConvectionScheme::TVD;
    else if(scheme=="sou") c.convection_scheme=ConvectionScheme::SECOND_ORDER_UPWIND;
    else return 2;
    c.pressure_reference_cell=0;
    c.pressure_reference_value=0.0;
    c.diagnostics.iteration_trace=true;
    c.diagnostics.iteration_trace_frequency=10;

    const auto geometry=build_fv_geometry(mesh);
    const double k=std::stod(argv[5]);
    const double omega=k/(nu*std::stod(argv[6]));
    SSTProductionState state(mesh.n_cells());
    const auto distance=compute_mesh_cell_wall_distance(mesh,geometry,{"wall"});
    for(size_t i=0;i<mesh.n_cells();++i) state.wall_distance(i)=distance.distance[i];
    state.strain_rate.fill(0.0);
    state.k.fill(k);
    state.omega.fill(omega);
    state.nu_t.fill(k/omega);
    SSTProductionRuntime runtime;
    runtime.state=&state;
    runtime.transport.sst_frozen_blending_sweeps=std::stoul(argv[11]);
    runtime.transport.sst_picard_damping=std::stod(argv[9]);
    runtime.transport.model=TurbulenceModel::SST;
    runtime.transport.density=rho;
    runtime.transport.molecular_viscosity=nu;
    runtime.wall_patch_names={"wall"};
    runtime.wall_omega_sst_patches={"wall"};
    runtime.k_boundary_conditions=pbc;
    runtime.k_boundary_conditions["wall"]={ScalarBoundaryType::FIXED_VALUE,0,0};
    runtime.k_boundary_conditions["inlet"]={ScalarBoundaryType::FIXED_VALUE,k,0};
    runtime.k_boundary_conditions["outlet"]={ScalarBoundaryType::ZERO_GRADIENT,0,0};
    runtime.omega_boundary_conditions=runtime.k_boundary_conditions;
    runtime.omega_boundary_conditions.erase("wall");
    runtime.omega_boundary_conditions["inlet"]={ScalarBoundaryType::FIXED_VALUE,omega,0};
    // Approximate CMP32 displacement and momentum thickness at -4h.
    // Mirror at the upper wall. Turbulence inputs remain a sensitivity study.
    for(const auto& patch:mesh.boundary().patches()) {
        if(patch.type!=PatchType::INLET) continue;
        const double y=geometry.face_centres[patch.face_ids.front()].y;
        const double t=std::min(1.0,std::min(y-1,9-y)*12.7/19.0);
        const double u=std::pow(t,0.254)*(1+0.1708532*(1-t));
        ubc[patch.name]={VelocityBoundaryCondition::Type::FIXED_VALUE,{u,0,0}};
        pbc[patch.name]=pbc.at("inlet");
        runtime.k_boundary_conditions[patch.name]=runtime.k_boundary_conditions.at("inlet");
        runtime.omega_boundary_conditions[patch.name]=runtime.omega_boundary_conditions.at("inlet");
    }
    ubc.erase("inlet");
    pbc.erase("inlet");
    runtime.k_boundary_conditions.erase("inlet");
    runtime.omega_boundary_conditions.erase("inlet");
    runtime.omega_face_values=make_sst_wall_omega_face_values(
        mesh,geometry,runtime.wall_omega_sst_patches,runtime.transport);
    runtime.allow_bounded_provisional_transport=true;
    runtime.max_transport_iterations=10;
    runtime.loose_transport_iterations=std::stoul(argv[10]);
    c.sst_runtime=&runtime;
    c.initialization.mode=InitializationMode::Uniform;
    c.initialization.uniform_velocity={1,0,0};
    c.require_post_sst_momentum_reassembly=true;
    const auto solve=solve_steady_incompressible(mesh,U,p,ubc,pbc,c);
    std::cout<<"SST converged="<<solve.converged<<" iterations="<<solve.iterations;
    if(!solve.history.empty()) std::cout<<" continuity="<<solve.history.back().continuity_linf;
    std::cout<<std::endl;
    if(!solve.converged) return 4;

    ScalarBoundaryConditions grad_bc;
    grad_bc=pbc;
    grad_bc["outlet"]={ScalarBoundaryType::ZERO_GRADIENT,0,0};
    grad_bc["wall"]={ScalarBoundaryType::FIXED_VALUE,0,0};
    grad_bc["front"]={ScalarBoundaryType::ZERO_GRADIENT,0,0};
    grad_bc["back"]={ScalarBoundaryType::ZERO_GRADIENT,0,0};

    Field<double,Location::CELL> ux(mesh.n_cells(),"ux","m/s",1);
    Field<double,Location::CELL> uy(mesh.n_cells(),"uy","m/s",1);
    for(std::size_t i=0;i<mesh.n_cells();++i) {
        ux(i)=U.component_data(0)[i];
        uy(i)=U.component_data(1)[i];
    }
    const auto gux=gauss_gradient_with_boundary(ux,mesh,geometry,grad_bc);
    const auto guy=gauss_gradient_with_boundary(uy,mesh,geometry,grad_bc);

    struct Tau { double x; double tau; };
    std::vector<Tau> tau;
    const auto& patch=mesh.boundary().patch(mesh.boundary().find("wall"));
    for(const auto f:patch.face_ids) {
        const auto fc=geometry.face_centres[f];
        if(fc.x < 0.0 || std::abs(fc.y) > 1e-8) continue;
        const double txy=rho*nu*(gux.component_data(1)[mesh.ownership().owner(f)] +
                                 guy.component_data(0)[mesh.ownership().owner(f)]);
        tau.push_back({fc.x,txy});
    }
    std::sort(tau.begin(),tau.end(),[](const Tau&a,const Tau&b){return a.x<b.x;});
    if(tau.size()<2) throw std::runtime_error("BFS wall-shear extraction returned too few downstream faces");

    double lr=std::numeric_limits<double>::quiet_NaN();
    for(std::size_t i=1;i<tau.size();++i) {
        if(tau[i-1].tau<=0.0 && tau[i].tau>0.0) {
            const double a=tau[i-1].tau, b=tau[i].tau;
            const double w=(-a)/(b-a);
            lr=tau[i-1].x+w*(tau[i].x-tau[i-1].x);
            break;
        }
    }
    if(!std::isfinite(lr)) return 5;

    const auto& last=solve.history.back();
    std::cout<<"BFS_SST level="<<level
             <<" Lr_over_step="<<lr
             <<" continuity="<<last.continuity_linf
             <<" refine="<<refine<<" scheme="<<scheme<<" cells="<<mesh.n_cells()<<" iterations="<<solve.iterations<<"\n";

} catch(const std::exception& e) {
    std::cerr<<e.what()<<std::endl;
    return 1;
}
