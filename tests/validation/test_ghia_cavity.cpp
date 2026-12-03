#include "cfdx/physics/steady_incompressible_solver.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
#include <chrono>
#include <cstdlib>

using namespace cfdx::core;
using namespace cfdx::physics;

namespace {

struct CavityCase { double reynolds; std::size_t nx; std::size_t ny; std::size_t max_iterations; };
struct Sample { double coordinate; double reference; };
struct Comparison { double rms = 0.0; double max_abs = 0.0; double max_relative_to_lid = 0.0; };
struct CavityResult { Field<double, Location::CELL> velocity; IncompressibleSolveResult solve; FvGeometry geometry; };

Mesh make_cavity_mesh(std::size_t nx, std::size_t ny)
{
    if (nx < 4 || ny < 4) throw std::invalid_argument("cavity mesh is too small");
    Mesh mesh;
    mesh.points().resize((nx + 1) * (ny + 1) * 2);
    const auto point_id = [nx](std::size_t i, std::size_t j, std::size_t k) {
        return (j * (nx + 1) + i) * 2 + k;
    };
    for (std::size_t j=0;j<=ny;++j) for (std::size_t i=0;i<=nx;++i) {
        const double x=static_cast<double>(i)/static_cast<double>(nx);
        const double y=static_cast<double>(j)/static_cast<double>(ny);
        mesh.points().set(point_id(i,j,0),x,y,0.0);
        mesh.points().set(point_id(i,j,1),x,y,1.0);
    }

    std::map<std::vector<std::size_t>,std::size_t> face_map;
    std::vector<std::vector<std::size_t>> cell_faces(nx*ny);
    // Ownership is sized after face creation because shared faces are deduplicated.
    auto add_or_get_face=[&](std::initializer_list<std::size_t> vertices,std::size_t cell) {
        std::vector<std::size_t> sorted(vertices);
        std::sort(sorted.begin(),sorted.end());
        const auto found=face_map.find(sorted);
        if(found!=face_map.end()) {
            mesh.ownership().set_neighbour(found->second,static_cast<int>(cell));
            return found->second;
        }
        const std::size_t face=mesh.faces().n_faces();
        mesh.faces().push_face(vertices);
        mesh.ownership().resize(mesh.faces().n_faces());
        face_map.emplace(std::move(sorted),face);
        mesh.ownership().set_owner(face,cell);
        mesh.ownership().set_neighbour(face,FaceOwnership::BOUNDARY);
        return face;
    };

    for(std::size_t j=0;j<ny;++j) for(std::size_t i=0;i<nx;++i) {
        const std::size_t cell=j*nx+i;
        const std::size_t a=point_id(i,j,0), b=point_id(i+1,j,0);
        const std::size_t c=point_id(i+1,j+1,0), d=point_id(i,j+1,0);
        const std::size_t e=point_id(i,j,1), f=point_id(i+1,j,1);
        const std::size_t g=point_id(i+1,j+1,1), h=point_id(i,j+1,1);
        cell_faces[cell]={
            add_or_get_face({a,d,c,b},cell), add_or_get_face({e,f,g,h},cell),
            add_or_get_face({a,b,f,e},cell), add_or_get_face({d,h,g,c},cell),
            add_or_get_face({a,e,h,d},cell), add_or_get_face({b,c,g,f},cell)};
    }
    for(const auto& faces:cell_faces) mesh.cells().push_cell(faces);

    Patch bottom; bottom.name="bottom"; bottom.type=PatchType::WALL;
    Patch top; top.name="top"; top.type=PatchType::WALL;
    Patch left; left.name="left"; left.type=PatchType::WALL;
    Patch right; right.name="right"; right.type=PatchType::WALL;
    Patch front; front.name="front"; front.type=PatchType::WALL;
    Patch back; back.name="back"; back.type=PatchType::WALL;

    for(std::size_t f=0;f<mesh.n_faces();++f) {
        if(mesh.ownership().neighbour(f)>=0) continue;
        const auto& all_vertices=mesh.faces().vertices();
        const auto begin=all_vertices.begin()+static_cast<std::ptrdiff_t>(mesh.faces().face_offset(f));
        const auto end=begin+static_cast<std::ptrdiff_t>(mesh.faces().face_size(f));
        double x=0,y=0,z=0;
        for(auto it=begin;it!=end;++it) { x+=mesh.points().x(*it); y+=mesh.points().y(*it); z+=mesh.points().z(*it); }
        const double nverts=static_cast<double>(mesh.faces().face_size(f));
        x/=nverts; y/=nverts; z/=nverts;
        constexpr double tol=1e-12;
        if(std::abs(y)<tol) bottom.face_ids.push_back(f);
        else if(std::abs(y-1)<tol) top.face_ids.push_back(f);
        else if(std::abs(x)<tol) left.face_ids.push_back(f);
        else if(std::abs(x-1)<tol) right.face_ids.push_back(f);
        else if(std::abs(z)<tol) front.face_ids.push_back(f);
        else if(std::abs(z-1)<tol) back.face_ids.push_back(f);
        else throw std::runtime_error("cavity: unclassified boundary face");
    }
    mesh.boundary().add_patch(bottom); mesh.boundary().add_patch(top);
    mesh.boundary().add_patch(left); mesh.boundary().add_patch(right);
    mesh.boundary().add_patch(front); mesh.boundary().add_patch(back);
    return mesh;
}

CavityResult solve_cavity(
    const CavityCase& test,
    PressureVelocityAlgorithm algorithm = PressureVelocityAlgorithm::SIMPLE,
    PreconditionerModel preconditioner = PreconditionerModel::Auto,
    bool pressure_line_search = false)
{
    Mesh mesh=make_cavity_mesh(test.nx,test.ny);
    Field<double,Location::CELL> U(mesh.n_cells(),"U","m/s",3);
    Field<double,Location::CELL> p(mesh.n_cells(),"p","Pa",1);
    U.fill(0.0); p.fill(0.0);

    VelocityBoundaryConditions ubc;
    ubc["bottom"]={VelocityBoundaryCondition::Type::FIXED_VALUE,{0,0,0}};
    ubc["left"]={VelocityBoundaryCondition::Type::FIXED_VALUE,{0,0,0}};
    ubc["right"]={VelocityBoundaryCondition::Type::FIXED_VALUE,{0,0,0}};
    ubc["front"]={VelocityBoundaryCondition::Type::FIXED_VALUE,{0,0,0}};
    ubc["back"]={VelocityBoundaryCondition::Type::FIXED_VALUE,{0,0,0}};
    ubc["top"]={VelocityBoundaryCondition::Type::FIXED_VALUE,{1,0,0}};

    ScalarBoundaryConditions pbc;
    for(const char* name:{"bottom","top","left","right","front","back"})
        pbc[name]={ScalarBoundaryType::ZERO_GRADIENT,0.0,0.0};

    IncompressibleSolverControls controls;
    controls.algorithm=algorithm;
    controls.density=1.0;
    controls.kinematic_viscosity=1.0/test.reynolds;
    controls.linear_max_iterations=10000;
    controls.linear_tolerance=1e-8;
    // Automatic pressure policy selects CG/native AMG on this mesh. The
    // incompressible solver keeps the hierarchy across SIMPLE iterations and
    // refreshes only numerical level coefficients when values change.
    // Use an interior gauge cell rather than the lower-left corner. This keeps
    // the pressure reference away from a corner where several wall BCs meet.
    controls.pressure_reference_cell=(test.ny/2)*test.nx+(test.nx/2);
    controls.pressure_reference_value=0.0;
    controls.coupling.alpha_u=0.7;
    controls.coupling.alpha_p=0.3;
    controls.pressure_continuity_line_search.enabled = pressure_line_search;
    if (const char* affine = std::getenv("CFDX_GHIA_AFFINE_FLUX_TRIALS")) {
        if (std::string(affine) != "1" || !pressure_line_search)
            throw std::invalid_argument("Ghia affine trials require --quick-line-search and env=1");
        controls.pressure_continuity_line_search.affine_flux_trials = true;
    }
    controls.coupling.coupled_max_iterations=5000;
    controls.coupling.coupled_linear_tolerance=1e-10;
    controls.coupled_linear_solver.krylov=KrylovModel::FGMRES;
    controls.coupled_linear_solver.preconditioner=preconditioner;
    // #894 evidence: an explicit coupled request inherits the generic
    // LinearSolverRequest default restart (40). On the 32x32 PCD
    // qualification system (4*nx*ny = 4096 unknowns) FGMRES(40) exhausted
    // the whole 5000-iteration budget (125 restart cycles) and stalled at
    // a true relative residual of 4.803775e-09 against the 1e-10 coupled
    // linear gate, with three identical relaxation retries - the same
    // restart-truncation plateau signature documented twice in
    // steady_incompressible_solver.h (Poiseuille 512-cap plateau near
    // 1e-7; 16x32 cavity 512-cap stall at 3.66e-12 against a 1e-12 gate),
    // where the fix was to stop truncating the Krylov space below the
    // system dimension. The automatic coupled policy already implements
    // that rule; the explicit PCD request bypassed it. Mirror the policy
    // here so the restart is never the convergence bottleneck: full
    // coupled space for systems of at most 4096 unknowns, 512 above
    // (memory cap), always bounded by the system dimension. No tolerance,
    // gate or acceptance criterion is modified.
    const std::size_t coupled_unknowns=4*test.nx*test.ny;
    const std::size_t coupled_budget=controls.coupling.coupled_max_iterations;
    controls.coupled_linear_solver.gmres_restart=static_cast<int>(
        coupled_unknowns<=4096
            ? std::min<std::size_t>(coupled_unknowns,
                                    std::max<std::size_t>(1024,coupled_budget))
            : std::min<std::size_t>(coupled_unknowns,512));
    // #870 (N8-PCD, nested counterpart of the #898/fiche-16 fix): the NESTED
    // PCD convection-diffusion solve (Fp, the -Fp^-1 action of pcd_schur.h,
    // invoked by CoupledBlockSchurAMGPreconditioner through solve_fp)
    // inherits the same generic LinearSolverRequest default restart (40)
    // that stalled the coupled solve before #898 - truncated far below its
    // own budget (pcd_convection_diffusion_max_iterations). With the default
    // adaptive KrylovControls the 100-iteration budget is consumed as 2-3
    // truncated cycles (40 then 35/30: the adaptive policy shrinks the
    // restart when a cycle reduces well). Production signature (run
    // 38743667702): the first coupled solve converges (zero mass flux, Fp
    // proportional to Kp, true relative residual 9.70666e-11); at the
    // second nonlinear iteration the mass flux is non-zero, Fp is genuinely
    // convective, and every Fp apply exhausts its budget on a
    // 1.4e-8..2.9e-6 relative floor (~16000 best-effort lines, 720 s
    // timeout). Each best-effort apply carries that relative error into
    // the preconditioner action - which then is not a fixed linear map -
    // so the outer FGMRES can never reduce below its preconditioner noise
    // floor to the 1e-10 coupled gate. FP64 twin of the 32x32 gauged Fp
    // (exact assembly + ILU0 + GMRES replicas, 3 proxy velocity fields x 5
    // RHS): status quo stalls at 3e-7..2e-5; the same operators with a
    // restart never truncated below the nested budget (bounded by the
    // pressure dimension and the 512 memory cap) converge in 53-56
    // iterations, and the measured need is ~3.6x below the doubled budget.
    // Mirror the #898 rule on the nested path; converged solves exit
    // early, so the extra budget costs nothing on a healthy solve. No
    // tolerance, gate or acceptance criterion is modified. Kp
    // (pcd_laplacian_*) is unchanged: the single-inverse PCD action never
    // invokes it (see pcd_schur.h). Method sheet 18.
    const std::size_t pressure_unknowns=test.nx*test.ny;
    const std::size_t pcd_fp_budget=200;
    controls.pcd_convection_diffusion_max_iterations=pcd_fp_budget;
    controls.pcd_convection_diffusion_linear_solver.gmres_restart=
        static_cast<int>(std::min<std::size_t>(
            pressure_unknowns,std::max<std::size_t>(512,pcd_fp_budget)));
    // (2026-10-19 evidence, diag run 39165057880 pinned at faeb6457): with
    // the #870 restart fix in place, every nested Fp apply now CONVERGES,
    // and the 32x32 PCD qualification converges in 51 nonlinear iterations -
    // but in 874.7 s wall clock, past its unchanged 720 s ctest budget. The
    // measured per-stage cost is ~17-18 s per nonlinear iteration, each
    // dominated by the coupled FGMRES solve whose every Krylov iteration
    // applies the PCD Schur action, i.e. one nested Fp solve of 53-56
    // FGMRES+ILU0 iterations (the #870 twin evidence). The 16x16 preflight
    // passes in 34.9 s (54 iterations), so the per-stage cost grows ~26x
    // for a 4x pressure dimension while ILU0 keeps the same flat local
    // smoothing quality. The PCD laplacian (Kp) default already solves its
    // nested pressure operator with NativeAMG, and the N8 LSC/BFBt nested
    // pressure solve already uses NativeAMG on its nonsymmetric stabilized
    // convection-diffusion pressure operator. Use the same nested
    // preconditioner model for Fp here. Only the nested linear
    // preconditioner model changes: no tolerance, gate, budget, restart or
    // acceptance criterion is modified, and the SIMPLE paths never read
    // these PCD controls.
    controls.pcd_convection_diffusion_linear_solver.preconditioner =
        PreconditionerModel::NativeAMG;

    // Trace the effective coupled preconditioner and restart in future
    // validation-total evidence (COUPLED_PRECONDITIONER stderr line).
    if(algorithm==PressureVelocityAlgorithm::COUPLED)
        controls.diagnostics.coupled_matrix_summary=true;
    controls.use_bounded_convection=true;
    controls.convection_scheme=ConvectionScheme::UPWIND;
    controls.coupling.alpha_u=0.7;
    controls.coupling.alpha_p=0.3;
    controls.diagnostics.iteration_trace=true;
    controls.diagnostics.iteration_trace_frequency=50;
    controls.convergence.max_iterations=test.max_iterations;
    controls.convergence.relative_tolerance=1e-8;
    controls.convergence.continuity_tolerance=1e-8;

    std::cerr<<"GHIA START Re="<<test.reynolds
             <<" grid="<<test.nx<<"x"<<test.ny
             <<" max_outer_iterations="<<test.max_iterations<<"\n";
    const auto solve=solve_steady_incompressible(mesh,U,p,ubc,pbc,controls);
    if(!solve.converged)
        throw std::runtime_error("Ghia cavity did not converge for Re="+std::to_string(test.reynolds));
    if (algorithm == PressureVelocityAlgorithm::SIMPLE) {
        const auto& pressure_context=solve.pressure_linear_context;
        if(pressure_context.full_setups!=1 ||
           pressure_context.solves!=solve.iterations ||
           pressure_context.full_setups+
                   pressure_context.numeric_updates+
                   pressure_context.unchanged_reuses!=
               pressure_context.solves)
            throw std::runtime_error(
                "Ghia pressure solver did not reuse its preconditioner lifecycle");
        std::cerr<<"GHIA PRESSURE_CONTEXT full_setups="
                 <<pressure_context.full_setups
                 <<" numeric_updates="<<pressure_context.numeric_updates
                 <<" unchanged_reuses="<<pressure_context.unchanged_reuses
                 <<" solves="<<pressure_context.solves<<"\n";
    }
    std::cout<<"N8_GHIA_MODEL algorithm="
             <<(algorithm == PressureVelocityAlgorithm::COUPLED ? "COUPLED" : "SIMPLE")
             <<" preconditioner="<<to_string(preconditioner)
             <<" iterations="<<solve.iterations
             <<" true_momentum_residual="<<solve.history.back().momentum_equation_residual
             <<" continuity="<<solve.history.back().continuity_linf
             <<"\n";
    return {std::move(U),solve,build_fv_geometry(mesh)};
}

double interpolate_line(const Field<double,Location::CELL>& U,
                        const FvGeometry&,
                        std::size_t nx, std::size_t ny,
                        bool horizontal_component,
                        double coordinate)
{
    const double centre=0.5;
    const double eps=1e-12;
    if (coordinate<=eps || coordinate>=1.0-eps)
        return horizontal_component
            ? (coordinate>=1.0-eps ? 1.0 : 0.0)
            : 0.0;

    const double* values=U.component_data(horizontal_component?0:1);
    const double qx=horizontal_component ? centre : coordinate;
    const double qy=horizontal_component ? coordinate : centre;

    const double fx=qx*static_cast<double>(nx)-0.5;
    const double fy=qy*static_cast<double>(ny)-0.5;
    const long ix0=std::clamp(static_cast<long>(std::floor(fx)),0L,static_cast<long>(nx)-2L);
    const long iy0=std::clamp(static_cast<long>(std::floor(fy)),0L,static_cast<long>(ny)-2L);
    const std::size_t i0=static_cast<std::size_t>(ix0);
    const std::size_t j0=static_cast<std::size_t>(iy0);
    const double tx=std::clamp(fx-static_cast<double>(ix0),0.0,1.0);
    const double ty=std::clamp(fy-static_cast<double>(iy0),0.0,1.0);

    const auto at=[&](std::size_t i,std::size_t j) {
        return values[j*nx+i];
    };
    const double v00=at(i0,j0);
    const double v10=at(i0+1,j0);
    const double v01=at(i0,j0+1);
    const double v11=at(i0+1,j0+1);
    return (1.0-ty)*((1.0-tx)*v00+tx*v10)
         + ty*((1.0-tx)*v01+tx*v11);
}

Comparison compare(const Field<double,Location::CELL>& U,const FvGeometry& geometry,
                   std::size_t nx,std::size_t ny,bool horizontal_component,const std::vector<Sample>& samples)
{
    double sum2=0.0,max_abs=0.0;
    for(const auto& sample:samples) {
        const double error=std::abs(interpolate_line(U,geometry,nx,ny,horizontal_component,sample.coordinate)-sample.reference);
        sum2+=error*error; max_abs=std::max(max_abs,error);
    }
    return {std::sqrt(sum2/static_cast<double>(samples.size())),max_abs,max_abs};
}

std::vector<Sample> u_reference(double re)
{
    static const double y[]={0.0000,0.0547,0.0625,0.0703,0.1016,0.1719,0.2813,0.4531,0.5000,0.6172,0.7344,0.8516,0.9531,0.9609,0.9688,0.9766,1.0000};
    static const double u100[]={0.00000,-0.03717,-0.04192,-0.04775,-0.06434,-0.10150,-0.15662,-0.21090,-0.20581,-0.13641,0.00332,0.23151,0.68717,0.73722,0.78871,0.84123,1.00000};
    static const double u400[]={0.00000,-0.08186,-0.09266,-0.10338,-0.14612,-0.24299,-0.32726,-0.17119,-0.11477,0.02135,0.16256,0.29093,0.55892,0.61756,0.68439,0.75837,1.00000};
    static const double u1000[]={0.00000,-0.18109,-0.20196,-0.22220,-0.29730,-0.38289,-0.27805,-0.10648,-0.06080,0.05702,0.18719,0.33304,0.46604,0.51117,0.57492,0.65928,1.00000};
    const double* values=re==100.0?u100:(re==400.0?u400:u1000);
    std::vector<Sample> result; for(std::size_t i=0;i<17;++i) result.push_back({y[i],values[i]}); return result;
}

std::vector<Sample> v_reference(double re)
{
    static const double x[]={0.0000,0.0625,0.0703,0.0781,0.0938,0.1563,0.2266,0.2344,0.5000,0.8047,0.8594,0.9063,0.9453,0.9531,0.9609,0.9688,1.0000};
    static const double v100[]={0.00000,0.09233,0.10091,0.10890,0.12317,0.16077,0.17507,0.17527,0.05454,-0.24533,-0.22445,-0.16914,-0.10313,-0.08864,-0.07391,-0.05906,0.00000};
    static const double v400[]={0.00000,0.18360,0.19713,0.20920,0.22965,0.28124,0.30203,0.30174,0.05186,-0.38598,-0.44993,-0.23827,-0.22847,-0.19254,-0.15663,-0.12146,0.00000};
    static const double v1000[]={0.00000,0.27485,0.29012,0.30353,0.32627,0.37095,0.33075,0.32235,0.02526,-0.31966,-0.42665,-0.51500,-0.39188,-0.33714,-0.27669,-0.21388,0.00000};
    const double* values=re==100.0?v100:(re==400.0?v400:v1000);
    std::vector<Sample> result; for(std::size_t i=0;i<17;++i) result.push_back({x[i],values[i]}); return result;
}

struct CaseMetrics { Comparison u; Comparison v; };
struct Profile { std::vector<double> u; std::vector<double> v; };
struct ValidationResult { CavityResult solution; CaseMetrics metrics; };

ValidationResult run_case(
    const CavityCase& test,
    PressureVelocityAlgorithm algorithm = PressureVelocityAlgorithm::SIMPLE,
    PreconditionerModel preconditioner = PreconditionerModel::Auto,
    bool pressure_line_search = false,
    bool check_reference_profile = true)
{
    auto result=solve_cavity(test, algorithm, preconditioner, pressure_line_search);
    const auto u=compare(result.velocity,result.geometry,test.nx,test.ny,true,u_reference(test.reynolds));
    const auto v=compare(result.velocity,result.geometry,test.nx,test.ny,false,v_reference(test.reynolds));
    std::cout<<"GHIA Re="<<test.reynolds<<" grid="<<test.nx<<"x"<<test.ny
             <<" iterations="<<result.solve.iterations
             <<" continuity="<<result.solve.history.back().continuity_linf
             <<" continuity_norm="<<result.solve.history.back().continuity_normalized
             <<" momentum_eq="<<result.solve.history.back().momentum_equation_residual
             <<" U_RMS="<<u.rms<<" U_max="<<u.max_abs<<" V_RMS="<<v.rms<<" V_max="<<v.max_abs<<"\n";
    // The 64x64 first-order-upwind Re=1000 case is deliberately harder than
    // the Re=100/400 references. Keep separate, measured gates rather than
    // weakening the lower-Re acceptance criteria.
    const bool high_re=test.reynolds>=1000.0;
    const double max_allowed=high_re?0.14:(test.nx>=64?0.10:0.15);
    const double rms_allowed=high_re?0.085:0.075;
    if(check_reference_profile &&
       (u.max_abs>max_allowed || v.max_abs>max_allowed ||
        u.rms>rms_allowed || v.rms>rms_allowed))
        throw std::runtime_error("Ghia velocity profile mismatch");
    if(result.solve.history.back().continuity_linf>1e-7 ||
       !std::isfinite(result.solve.history.back().continuity_normalized) ||
       !std::isfinite(result.solve.history.back().momentum_equation_residual) ||
       result.solve.history.back().momentum_equation_residual>1e-7)
        throw std::runtime_error("Ghia physical residual gate failed");
    return {{std::move(result.velocity), std::move(result.solve), std::move(result.geometry)}, {u,v}};
}

Profile sample_profile(const CavityResult& result, std::size_t nx, std::size_t ny)
{
    Profile profile;
    for (const auto& sample : u_reference(100.0))
        profile.u.push_back(interpolate_line(result.velocity, result.geometry, nx, ny, true, sample.coordinate));
    for (const auto& sample : v_reference(100.0))
        profile.v.push_back(interpolate_line(result.velocity, result.geometry, nx, ny, false, sample.coordinate));
    return profile;
}

double rms_difference(const std::vector<double>& a, const std::vector<double>& b)
{
    if (a.size() != b.size() || a.empty())
        throw std::invalid_argument("profile comparison size mismatch");
    double sum2 = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        const double d = a[i] - b[i];
        sum2 += d * d;
    }
    return std::sqrt(sum2 / static_cast<double>(a.size()));
}

double max_difference(const std::vector<double>& a, const std::vector<double>& b)
{
    if (a.size() != b.size() || a.empty())
        throw std::invalid_argument("profile comparison size mismatch");
    double max_abs = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i)
        max_abs = std::max(max_abs, std::abs(a[i] - b[i]));
    return max_abs;
}

double observed_order(double coarse_error, double fine_error)
{
    if (!(coarse_error > 0.0) || !(fine_error > 0.0))
        throw std::runtime_error("Ghia self-convergence error is zero or invalid");
    return std::log(coarse_error / fine_error) / std::log(2.0);
}

} // namespace

int main(int argc, char** argv)
{
    try {
        const bool quick = argc == 2 && std::string(argv[1]) == "--quick";
        const bool quick_ls = argc == 2 && std::string(argv[1]) == "--quick-line-search";
        const bool gate = argc == 2 && std::string(argv[1]) == "--gate";
        const bool pcd_preflight = argc == 2 && std::string(argv[1]) == "--pcd-preflight";
        const bool pcd = argc == 2 && std::string(argv[1]) == "--pcd";
        const bool profile_study = argc == 2 && std::string(argv[1]) == "--profile-study";
        const bool al_export = argc == 2 && std::string(argv[1]) == "--al-export";
        const bool al_export_16 = argc == 2 && std::string(argv[1]) == "--al-export-16";
        const bool al_export_re = argc == 3 && std::string(argv[1]) == "--al-export-re";
        if (argc > 1 && !quick && !quick_ls && !gate && !pcd_preflight && !pcd && !profile_study && !al_export && !al_export_16 && !al_export_re)
            throw std::invalid_argument("usage: test_ghia_cavity [--quick|--gate|--pcd-preflight|--pcd|--profile-study|--al-export|--al-export-16|--al-export-re <Re>]");

        if (al_export || al_export_16 || al_export_re) {
            const char* capture_prefix = std::getenv("CFDX_CAPTURE_COUPLED_PREFIX");
            if (capture_prefix == nullptr || *capture_prefix == '\0')
                throw std::invalid_argument(
                    "--al-export requires CFDX_CAPTURE_COUPLED_PREFIX to name the output prefix");
            double reynolds = 100.0;
            if (al_export_re) {
                char* end = nullptr;
                reynolds = std::strtod(argv[2], &end);
                if (end == argv[2] || *end != '\0' || !std::isfinite(reynolds) || reynolds <= 0.0)
                    throw std::invalid_argument("--al-export-re expects a finite positive Reynolds number");
            }
            const CavityCase export_case = al_export
                ? CavityCase{100.0,4,4,1500}
                : CavityCase{reynolds,16,16,2500};
            const auto result = solve_cavity(export_case, PressureVelocityAlgorithm::COUPLED);
            const auto& final = result.solve.history.back();
            std::cout << "GHIA_AL_EXPORT mesh=" << export_case.nx << "x" << export_case.ny
                      << " Re=" << export_case.reynolds << " iterations="
                      << result.solve.iterations
                      << " momentum_residual=" << final.momentum_equation_residual
                      << " continuity_linf=" << final.continuity_linf
                      << " criteria=unchanged\n";
            return 0;
        }

        if (profile_study) {
            const std::vector<CavityCase> cases{
                {100.0,20,20,2500}, {100.0,40,40,4000},
                {100.0,80,80,8000}, {100.0,160,160,16000}};
            std::vector<Profile> profiles;
            std::vector<std::size_t> resolutions;
            std::cout << std::setprecision(17);
            std::cout << "CFDX_CASE,Re,N,iterations,continuity_linf,continuity_normalized,momentum_equation_residual,U_RMS,U_max,V_RMS,V_max\n";
            std::cout << "CFDX_PROFILE,Re,N,component,coordinate,value,reference,abs_error\n";
            for (const auto& test : cases) {
                auto result = solve_cavity(test);
                const auto u = compare(result.velocity, result.geometry, test.nx, test.ny, true, u_reference(test.reynolds));
                const auto v = compare(result.velocity, result.geometry, test.nx, test.ny, false, v_reference(test.reynolds));
                const auto profile = sample_profile(result, test.nx, test.ny);
                const auto& final = result.solve.history.back();
                std::cout << "CFDX_CASE," << test.reynolds << "," << test.nx << ","
                          << result.solve.iterations << "," << final.continuity_linf << ","
                          << final.continuity_normalized << "," << final.momentum_equation_residual << ","
                          << u.rms << "," << u.max_abs << "," << v.rms << "," << v.max_abs << "\n";
                const auto ur = u_reference(test.reynolds);
                const auto vr = v_reference(test.reynolds);
                for (std::size_t i = 0; i < profile.u.size(); ++i)
                    std::cout << "CFDX_PROFILE," << test.reynolds << "," << test.nx << ",u,"
                              << ur[i].coordinate << "," << profile.u[i] << "," << ur[i].reference << ","
                              << std::abs(profile.u[i] - ur[i].reference) << "\n";
                for (std::size_t i = 0; i < profile.v.size(); ++i)
                    std::cout << "CFDX_PROFILE," << test.reynolds << "," << test.nx << ",v,"
                              << vr[i].coordinate << "," << profile.v[i] << "," << vr[i].reference << ","
                              << std::abs(profile.v[i] - vr[i].reference) << "\n";
                profiles.push_back(profile);
                resolutions.push_back(test.nx);
            }
            std::cout << "CFDX_SELF_CONVERGENCE,component,N_coarse,N_fine,rms_difference\n";
            for (std::size_t i = 1; i < profiles.size(); ++i) {
                std::cout << "CFDX_SELF_CONVERGENCE,u," << resolutions[i-1] << ","
                          << resolutions[i] << "," << rms_difference(profiles[i-1].u, profiles[i].u) << "\n";
                std::cout << "CFDX_SELF_CONVERGENCE,v," << resolutions[i-1] << ","
                          << resolutions[i] << "," << rms_difference(profiles[i-1].v, profiles[i].v) << "\n";
            }
            std::cout << "CFDX_PROFILE_STUDY: COMPLETE\n";
            return 0;
        }

        // Merge-gated observed-order smoke check. Three resolutions are the
        // minimum for a Richardson-style order from successive differences, so
        // this runs 16/32/64 rather than 32/64/128: the 128x128 solve alone
        // dominates the full campaign. This is a regression tripwire on
        // monotonic convergence and positive order, not a substitute for the
        // full campaign, which stays behind CFDX_ENABLE_LONG_VALIDATION.
        if (gate) {
            const auto r16 = run_case({100.0,16,16,2500});
            const auto r32 = run_case({100.0,32,32,2500});
            const auto r64 = run_case({100.0,64,64,5000});

            const auto profile16 = sample_profile(r16.solution, 16, 16);
            const auto profile32 = sample_profile(r32.solution, 32, 32);
            const auto profile64 = sample_profile(r64.solution, 64, 64);

            const double u_rms_16_32 = rms_difference(profile16.u, profile32.u);
            const double u_rms_32_64 = rms_difference(profile32.u, profile64.u);
            const double v_rms_16_32 = rms_difference(profile16.v, profile32.v);
            const double v_rms_32_64 = rms_difference(profile32.v, profile64.v);
            const double u_max_16_32 = max_difference(profile16.u, profile32.u);
            const double u_max_32_64 = max_difference(profile32.u, profile64.u);

            const double p_u_rms = observed_order(u_rms_16_32, u_rms_32_64);
            const double p_v_rms = observed_order(v_rms_16_32, v_rms_32_64);
            const double p_u_max = observed_order(u_max_16_32, u_max_32_64);
            std::cout << "GHIA_ORDER_GATE Re=100 grid=16/32/64"
                      << " observed_order U_RMS=" << p_u_rms
                      << " V_RMS=" << p_v_rms
                      << " U_max=" << p_u_max
                      << " dU_RMS(16,32)=" << u_rms_16_32
                      << " dU_RMS(32,64)=" << u_rms_32_64
                      << " dV_RMS(16,32)=" << v_rms_16_32
                      << " dV_RMS(32,64)=" << v_rms_32_64 << "\n";
            if (!(u_rms_32_64 < u_rms_16_32) ||
                !(v_rms_32_64 < v_rms_16_32) ||
                !(u_max_32_64 < u_max_16_32) ||
                !(p_u_rms > 0.50) || !(p_v_rms > 0.50) || !(p_u_max > 0.50))
                throw std::runtime_error("Ghia merge-gated observed order is insufficient");
            std::cout << "GHIA_ORDER_GATE: PASS\n";
            return 0;
        }

        if (pcd_preflight || pcd) {
            const auto start = std::chrono::steady_clock::now();
            const CavityCase test = pcd_preflight
                ? CavityCase{100.0,16,16,1000}
                : CavityCase{100.0,32,32,5000};
            const auto result = run_case(
                test,
                PressureVelocityAlgorithm::COUPLED,
                PreconditionerModel::PCD);
            (void)result;
            const double elapsed = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - start).count();
            std::cout << "N8_PCD_STAGE stage="
                      << (pcd_preflight ? "preflight-16x16" : "qualification-32x32")
                      << " elapsed_s=" << elapsed << "\\n";
            std::cout << (pcd_preflight
                ? "GHIA_CAVITY_N8_PCD_PREFLIGHT: PASS\\n"
                : "GHIA_CAVITY_N8_PCD: PASS\\n");
            return 0;
        }
        // This test qualifies the pressure line-search contract, not the
        // Ghia profile. A smaller cavity keeps the diagnostic in the fast
        // suite while retaining the independent continuity/residual gates.
        const CavityCase quick_case = quick_ls
            ? CavityCase{100.0,16,16,2500}
            : CavityCase{100.0,32,32,5000};
        const auto quick_result = run_case(
            quick_case, PressureVelocityAlgorithm::SIMPLE,
            PreconditionerModel::Auto, quick_ls, !quick_ls);
        if (quick_ls) {
            const auto& history = quick_result.solution.solve.history;
            bool evaluated = false;
            for (const auto& entry : history) {
                if (std::isfinite(entry.pressure_line_search_norm_before)) {
                    evaluated = true;
                    if (entry.pressure_line_search_norm_after >
                        entry.pressure_line_search_norm_before * (1.0 + 1e-9))
                        throw std::runtime_error("Ghia pressure line search increased continuity");
                }
            }
            if (!evaluated) throw std::runtime_error("Ghia did not exercise line search");
            std::cout << "GHIA_CAVITY_PRESSURE_LINE_SEARCH: PASS\n";
            return 0;
        }
        if (quick) {
            std::cout << "GHIA_CAVITY_QUICK: PASS\n";
            return 0;
        }

        // The full campaign consumes the 32x32 result solved above: the
        // non-quick path already ran it with the reference-profile gate,
        // exactly like master solved 32x32 once for both consumers.
        // Re-declaring a fresh run_case here would re-solve the cavity
        // and double that cost; the previous restructure dropped the
        // binding, leaving r32 undeclared on this path.
        const auto& r32 = quick_result;
        const auto r64 = run_case({100.0,64,64,5000});
        const auto r128 = run_case({100.0,128,128,12000});
        run_case({400.0,64,64,9000});
        const auto r1000_64 = run_case({1000.0,64,64,15000});

        const auto profile32 = sample_profile(r32.solution, 32, 32);
        const auto profile64 = sample_profile(r64.solution, 64, 64);
        const auto profile128 = sample_profile(r128.solution, 128, 128);

        const double u_rms_32_64 = rms_difference(profile32.u, profile64.u);
        const double u_rms_64_128 = rms_difference(profile64.u, profile128.u);
        const double v_rms_32_64 = rms_difference(profile32.v, profile64.v);
        const double v_rms_64_128 = rms_difference(profile64.v, profile128.v);
        const double u_max_32_64 = max_difference(profile32.u, profile64.u);
        const double u_max_64_128 = max_difference(profile64.u, profile128.u);
        const double v_max_32_64 = max_difference(profile32.v, profile64.v);
        const double v_max_64_128 = max_difference(profile64.v, profile128.v);

        const double p_v_max = observed_order(v_max_32_64, v_max_64_128);
        const double p_v_rms = observed_order(v_rms_32_64, v_rms_64_128);
        const double p_u_max = observed_order(u_max_32_64, u_max_64_128);
        const double p_u_rms = observed_order(u_rms_32_64, u_rms_64_128);
        std::cout << "GHIA Re=100 observed_order"
                  << " U_RMS=" << p_u_rms
                  << " U_max=" << p_u_max
                  << " V_RMS=" << p_v_rms
                  << " V_max=" << p_v_max
                  << " dU_RMS(32,64)=" << u_rms_32_64
                  << " dU_RMS(64,128)=" << u_rms_64_128
                  << " dV_RMS(32,64)=" << v_rms_32_64
                  << " dV_RMS(64,128)=" << v_rms_64_128 << "\n";
        (void)r1000_64;
        if (!(u_rms_64_128 < u_rms_32_64) ||
            !(v_rms_64_128 < v_rms_32_64) ||
            !(u_max_64_128 < u_max_32_64) ||
            !(v_max_64_128 < v_max_32_64) ||
            !(p_u_rms > 0.50) || !(p_v_rms > 0.50) ||
            !(p_u_max > 0.50) || !(p_v_max > 0.50))
            throw std::runtime_error("Ghia Re=100 mesh convergence is insufficient");
        std::cout<<"GHIA_CAVITY_VALIDATION: PASS\n";
        return 0;
    } catch(const std::exception& e) {
        std::cerr<<"GHIA_CAVITY_VALIDATION: FAIL: "<<e.what()<<"\n";
        return 1;
    }
}
