// Explicit A/B of native preconditioners and numerical refresh on matched matrices.
// Failed solves remain in the CSV; they do not contribute certified timings.
#include "cfdx/core/linalg/linear_solver_dispatch.h"
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

using namespace cfdx::core;
namespace {
using Clock=std::chrono::steady_clock;
double ms(Clock::time_point a,Clock::time_point b) {
    return std::chrono::duration<double,std::milli>(b-a).count();
}
SparseMatrix diffusion(std::size_t n,double ax,double ay,double ad,double scale,
                       bool rotate_diagonals=false) {
    SparseMatrix A(n*n,n*n);
    for(std::size_t y=0;y<n;++y) for(std::size_t x=0;x<n;++x) {
        const auto i=y*n+x;
        // Homogeneous Dirichlet graph diffusion plus positive mass.
        // Include diagonal-neighbour entries even when their weight is zero.
        const auto link=[&](std::size_t j,double a) { A.push_back(i,j,-scale*a); };
        if(x) link(i-1,ax);
        if(x+1<n) link(i+1,ax);
        if(y) link(i-n,ay);
        if(y+1<n) link(i+n,ay);
        const double diagonal = rotate_diagonals ? 0.01 : ad;
        const double antidiagonal = rotate_diagonals ? ad : 0.01;
        if(x && y) link(i-n-1,diagonal);
        if(x+1<n && y+1<n) link(i+n+1,diagonal);
        if(x+1<n && y) link(i-n+1,antidiagonal);
        if(x && y+1<n) link(i+n-1,antidiagonal);
        A.push_back(i,i,scale*(1.+2.*ax+2.*ay+2.*ad+0.02));
    }
    A.finalize();
    return A;
}
struct Scenario { const char* name; double ax,ay,ad; };
struct Model { const char* name; PreconditionerModel id; };
const Model models[]={
    {"jacobi",PreconditionerModel::Jacobi},
    {"line",PreconditionerModel::AnisotropicLine},
    {"line_amg",PreconditionerModel::AnisotropicLineAMG},
    {"native_amg",PreconditionerModel::NativeAMG},
    {"anisotropic_sa",PreconditionerModel::AnisotropicSmoothedAggregationAMG},
    {"directional",PreconditionerModel::DirectionalSemiCoarseningAMG}
};
bool evaluate(const char* scenario,const char* stage,const char* mode,
              const char* name,const SparseMatrix& A,const Vector& exact,
              Preconditioner& pc,ReusablePreconditionerContext& context) {
    Vector b(A.n_rows(),0.0);
    A.matvec_into(exact,b);
    Vector x(A.n_rows(),0.0);
    const auto t0=Clock::now();
    const bool ready=context.prepare(A);
    const auto t1=Clock::now();
    SolverResult result;
    result.status=SolverStatus::NOT_APPLICABLE;
    if(ready) {
        context.record_solve();
        result=solve_fgmres(A,b,x,40,500,1e-10,&pc,PrecisionPolicy{},false);
    }
    const auto t2=Clock::now();
    const double residual=physical_relative_residual(A,x,b);
    const double error=(x-exact).norm2()/exact.norm2();
    const bool pass=ready && result.status==SolverStatus::CONVERGED &&
        std::isfinite(residual) && residual<=1e-10 &&
        std::isfinite(error) && error<2e-6;
    const auto& stats=context.stats();
    const auto* amg=dynamic_cast<const NativeAMGPreconditioner*>(&pc);
    if (!pass) {
        std::cerr << "NATIVE_REUSE_REJECT scenario=" << scenario
                  << " n=" << A.n_rows() << " stage=" << stage
                  << " mode=" << mode << " model=" << name
                  << " setup_ok=" << ready
                  << " status=" << static_cast<int>(result.status)
                  << " true_residual=" << residual << " solution_error=" << error;
        if (amg) std::cerr << " detail=" << amg->last_error();
        std::cerr << '\n';
    }
    std::cout << A.n_rows() << ',' << scenario << ',' << stage << ',' << mode
              << ',' << name << ',' << ready << ',' << static_cast<int>(result.status)
              << ',' << result.iterations << ',' << residual << ',' << error
              << ',' << ms(t0,t1) << ',' << ms(t1,t2) << ',' << ms(t0,t2)
              << ',' << stats.full_setups << ',' << stats.numeric_updates
              << ',' << stats.unchanged_reuses << ',';
    if(amg) std::cout << amg->hierarchy_builds() << ',' << amg->numeric_updates()
                      << ',' << amg->orphan_column_anchor_rows()
                      << ',' << amg->hierarchy_level_sizes().size()
                      << ',' << amg->grid_complexity()
                      << ',' << amg->operator_complexity()
                      << ',' << amg->refresh_staging_resize_events()
                      << ',' << amg->refresh_staging_graph_copies();
    else std::cout << "NA,NA,NA,NA,NA,NA,NA,NA";
    std::cout << ',' << pass << '\n';
    return pass;
}
}
int main(int argc,char** argv) {
    try {
        const std::size_t n=argc>1?std::stoul(argv[1]):64;
        if(n<8 || n>128) throw std::invalid_argument("side must be 8..128");
        const Scenario cases[]={{"isotropic",1.,1.,0.01},
            {"x_1e3",1e3,1.,0.01},{"y_1e3",1.,1e3,0.01},
            {"oblique_1e3",0.5,0.5,1e3},{"x_1e5",1e5,1.,0.01}};
        std::cout << std::setprecision(16)
            << "n,scenario,stage,mode,preconditioner,setup_ok,status,iterations,"
            << "true_relative_residual,relative_solution_error,prepare_ms,solve_ms,total_ms,"
            << "context_full_setups,context_numeric_updates,context_unchanged_reuses,"
            << "native_hierarchy_builds,native_numeric_updates,orphan_column_anchor_rows,"
            "levels,grid_complexity,operator_complexity,staging_resize_events,staging_graph_copies,qualified\n";
        bool all=true;
        for(const auto& sc:cases) {
            const auto base=diffusion(n,sc.ax,sc.ay,sc.ad,1.);
            // Change relative coefficients, not only the common scale.
            const auto changed=diffusion(n,1.10*sc.ax,0.90*sc.ay,sc.ad,1.25);
            // Rotate the full stencil by 90 degrees, including diagonal couplings.
            const auto rotated=diffusion(n,0.90*sc.ay,1.10*sc.ax,sc.ad,1.25,true);
            Vector exact(n*n,0.0), second(n*n,0.0);
            for(std::size_t i=0;i<exact.size();++i) {
                exact(i)=1.+std::sin(.018*static_cast<double>(i))+
                    .2*std::cos(.13*static_cast<double>(i));
                second(i)=.7+std::cos(.023*static_cast<double>(i));
            }
            for(const auto& model:models) {
                auto pc=make_scalar_preconditioner(model.id,false,false);
                ReusablePreconditionerContext reuse(*pc);
                // All cases are attempted, even after a failure. Never time
                // an unqualified solve as a successful performance result.
                all=evaluate(sc.name,"initial","reuse",model.name,base,exact,*pc,reuse)&&all;
                all=evaluate(sc.name,"rhs_only","reuse",model.name,base,second,*pc,reuse)&&all;
                all=evaluate(sc.name,"coefficients","reuse",model.name,changed,exact,*pc,reuse)&&all;
                all=evaluate(sc.name,"rotated","reuse",model.name,rotated,exact,*pc,reuse)&&all;
                for(const auto stage:{0,1,2}) {
                    auto fresh=make_scalar_preconditioner(model.id,false,false);
                    ReusablePreconditionerContext cold(*fresh);
                    all=evaluate(sc.name,stage==0?"rhs_only":stage==1?"coefficients":"rotated",
                        "cold",model.name,stage==0?base:stage==1?changed:rotated,
                        stage==0?second:exact,*fresh,cold)&&all;
                }
            }
        }
        return all?0:1;
    } catch(const std::exception& e) {
        std::cerr << "NATIVE_REUSE_BENCH_FAIL: " << e.what() << '\n';
        return 2;
    }
}
