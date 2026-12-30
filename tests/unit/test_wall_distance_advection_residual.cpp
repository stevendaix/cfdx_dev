#include "cfdx/physics/wall_distance.h"
#include <cmath>
#include <iostream>
using namespace cfdx::physics;
int main() {
    int failed=0;
    const auto expect=[&](bool ok,const char* message){if(!ok){++failed;std::cerr<<message<<'\n';}};
    // Manufactured stationary ridge for the actual discrete transport rule.
    // Opposing derivatives cancel in U. With h=1/4, gamma=1/20 and
    // d_E=d_W=1/4, gamma*(2*d_P-d_E-d_W)/h^2=1 gives d_P=7/8.
    auto g=make_wall_distance_grid(5,3,3,{0,-1,-1},{.25,1,1},
        [](const WallDistanceVec3& p){return p.x<=0 || p.x>=1;});
    std::vector<double> d(g.points.size(),0.0);
    std::vector<unsigned char> fixed(g.points.size(),1);
    for(std::size_t id=0;id<d.size();++id)
        if(!g.solid[id]) d[id]=g.points[id].x==.5 ? .875 : .25;
    const auto centre=g.index(2,1,1);fixed[centre]=0;
    WallDistanceAdvectionDiffusionResidualBreakdown interior_breakdown;
    const double stationary=wall_distance_pde_residual_inf(
        WallDistanceMethod::ADVECTION_DIFFUSION,d,g,&fixed,.05,nullptr,.25,
        &interior_breakdown);
    expect(stationary<1e-13,"stationary transport row was measured with another operator");
    expect(interior_breakdown.interior_samples==1 &&
           interior_breakdown.one_cut_axis_samples==0 &&
           interior_breakdown.max_residual_cell==centre,
           "interior residual classification or maximum-cell provenance is wrong");
    expect(std::abs(interior_breakdown.max_residual_lhs-
                    interior_breakdown.max_residual_advection-
                    interior_breakdown.max_residual_diffusion)<1e-14 &&
           std::abs(interior_breakdown.max_residual_lhs-1.0)<1e-13,
           "interior worst-row advection/diffusion balance is inconsistent");
    expect(interior_breakdown.max_residual_gradient_norm==0.0 &&
           interior_breakdown.max_residual_ux==0.0 &&
           interior_breakdown.max_residual_uy==0.0 &&
           interior_breakdown.max_residual_uz==0.0,
           "symmetric ridge must report zero signed direction");
    // Zero field must retain the unit source even when U is undefined/zero.
    std::fill(d.begin(),d.end(),0.0);
    expect(std::abs(wall_distance_pde_residual_inf(
        WallDistanceMethod::ADVECTION_DIFFUSION,d,g,&fixed,.05)-1.0)<1e-13,
        "zero gradient erased the unit source");

    // Fractional wall at x=.1: at P=.25, d=(x-.1)^2 gives d_P=.0225,
    // d_E=.16, delta_W=.15. U=1, transport=.15 and the assembled diffusion
    // Laplacian is -.0225/(.25*.15)+(.16-.0225)/.25^2=1.6.
    // Hence |.15-1-.05*1.6|=.93, versus .95 with Shortley-Weller.
    WallSurface wall;wall.points={{.1,-4,-4},{.1,4,-4},{.1,4,4},{.1,-4,4}};
    wall.triangles={{{0,1,2}},{{0,2,3}}};WallDistanceBvh bvh(wall);
    auto cut=make_wall_distance_grid(5,3,3,{0,-1,-1},{.25,1,1},
        [](const WallDistanceVec3& p){return p.x<.1;});
    std::vector<double> quadratic(cut.points.size(),0.0);
    std::vector<unsigned char> mask(cut.points.size(),1);
    for(std::size_t id=0;id<quadratic.size();++id)
        if(!cut.solid[id])quadratic[id]=std::pow(cut.points[id].x-.1,2);
    mask[cut.index(1,1,1)]=0;
    WallDistanceAdvectionDiffusionResidualBreakdown cut_breakdown;
    const double fractional=wall_distance_pde_residual_inf(
        WallDistanceMethod::ADVECTION_DIFFUSION,quadratic,cut,&mask,.05,&bvh,.25,
        &cut_breakdown);
    expect(std::abs(fractional-.93)<1e-13,"fractional-wall residual changed the assembled diffusion stencil");
    expect(cut_breakdown.one_cut_axis_samples==1 &&
           cut_breakdown.interior_samples==0 &&
           cut_breakdown.max_residual_cell==cut.index(1,1,1),
           "fractional cut residual classification or maximum-cell provenance is wrong");
    expect(std::abs(cut_breakdown.max_residual_lhs-
                    cut_breakdown.max_residual_advection-
                    cut_breakdown.max_residual_diffusion)<1e-14 &&
           std::abs(cut_breakdown.max_residual_inf-
                    std::abs(cut_breakdown.max_residual_lhs-1.0))<1e-13,
           "cut-cell worst-row advection/diffusion balance is inconsistent");
    expect(std::abs(cut_breakdown.max_residual_gradient_norm-.15)<1e-13 &&
           std::abs(cut_breakdown.max_residual_ux-1.0)<1e-13 &&
           cut_breakdown.max_residual_uy==0.0 && cut_breakdown.max_residual_uz==0.0,
           "fractional-cut gradient provenance is inconsistent");
    // A stationary fractional-cut row with nonzero U also distinguishes the
    // operators without relying on the old zero-gradient skip: d_P=.2,
    // d_E=.95 gives transport=4/3 and the assembled Laplacian=20/3.
    // Thus transport-gamma*lap=1, while the S-W residual is 1/12.
    for(std::size_t id=0;id<quadratic.size();++id)
        if(!cut.solid[id])quadratic[id]=.2+3.0*(cut.points[id].x-.25);
    const double stationary_cut=wall_distance_pde_residual_inf(
        WallDistanceMethod::ADVECTION_DIFFUSION,quadratic,cut,&mask,.05,&bvh);
    expect(stationary_cut<1e-13,"stationary cut row was certified with a different diffusion operator");

    // Exercise the remaining cut-axis classes independently. Only the centre
    // node is active, so the sample count and maximum-cell provenance are exact.
    for(unsigned int expected_cut_axes:{2u,3u}) {
        const auto classified=make_wall_distance_grid(3,3,3,{0,0,0},{1,1,1},
            [expected_cut_axes](const WallDistanceVec3& p) {
                return p.x<1.0 || p.y<1.0 ||
                       (expected_cut_axes==3u && p.z<1.0);
            });
        std::vector<double> field(classified.points.size(),0.25);
        std::vector<unsigned char> fixed_rows(classified.points.size(),1);
        const auto active=classified.index(1,1,1);
        fixed_rows[active]=0;
        WallDistanceAdvectionDiffusionResidualBreakdown classified_breakdown;
        (void)wall_distance_pde_residual_inf(
            WallDistanceMethod::ADVECTION_DIFFUSION,field,classified,&fixed_rows,
            .05,nullptr,.25,&classified_breakdown);
        const std::size_t two_axis_samples=
            expected_cut_axes==2u ? classified_breakdown.two_cut_axes_samples : 0u;
        const std::size_t three_axis_samples=
            expected_cut_axes==3u ? classified_breakdown.three_cut_axes_samples : 0u;
        expect(two_axis_samples+three_axis_samples==1 &&
               classified_breakdown.max_residual_cell==active,
               "two/three cut-axis residual classification or provenance is wrong");
    }

    // A budget not divisible by the residual check cadence must certify
    // the field after the last sweep, not the preceding checkpoint.
    WallSurface finite_wall;
    finite_wall.points={{.1,-.25,-.25},{.1,.25,-.25},{.1,.25,.25},{.1,-.25,.25}};
    finite_wall.triangles={{{0,1,2}},{{0,2,3}}};
    const auto budget_grid=make_wall_distance_grid(17,9,9,{0.,-1.,-1.},{.125,.25,.25},
        [](const WallDistanceVec3& p){
            return p.x<.1 && std::abs(p.y)<=.25 && std::abs(p.z)<=.25;
        });
    const WallDistanceBvh budget_bvh(finite_wall);
    const auto budget_seeds=wall_seed_nodes(budget_bvh,budget_grid,1.6*.25);
    for(const std::size_t budget:{0u,1u,5u}) {
        WallDistanceAdvectionDiffusionDiagnostics trace;
        const auto exhausted=compute_wall_distance(
            WallDistanceMethod::ADVECTION_DIFFUSION,finite_wall,budget_grid,budget,&trace);
        auto returned_field=exhausted.distance;
        std::vector<unsigned char> returned_fixed(budget_grid.points.size(),0);
        for(const auto seed:budget_seeds) returned_fixed[seed]=1;
        set_distance_outer_boundary(budget_bvh,budget_grid,returned_field,returned_fixed);
        const double independently_measured=wall_distance_pde_residual_inf(
            WallDistanceMethod::ADVECTION_DIFFUSION,returned_field,budget_grid,&returned_fixed,
            wall_distance_refinement_diffusivity(budget_grid),&budget_bvh);
        expect(exhausted.iterations==budget && !exhausted.converged,
            "short transport run was not reported as exhausted");
        expect(std::isfinite(independently_measured) &&
            std::abs(exhausted.residual_inf-independently_measured)<1e-13,
            "exhausted transport reported a residual from a different iterate");
        expect(!trace.history.empty() && trace.history.back().iteration==budget,
            "transport trace omitted the returned iterate");
        if(budget==5) {
            WallDistanceAdvectionDiffusionDiagnostics dense;
            dense.dense_tail_sweeps=5;
            const auto probe_id=budget_grid.index(13,4,4);
            dense.probe_cells={probe_id};
            const auto dense_result=compute_wall_distance(
                WallDistanceMethod::ADVECTION_DIFFUSION,finite_wall,budget_grid,budget,&dense);
            expect(dense_result.distance==exhausted.distance &&
                   dense_result.residual_inf==exhausted.residual_inf &&
                   dense_result.iterations==exhausted.iterations &&
                   dense_result.converged==exhausted.converged,
                   "dense diagnostic changed the transport result");
            expect(dense.history.size()==5,"dense diagnostic omitted a sweep");
            for(std::size_t i=0;i<dense.history.size();++i) {
                expect(dense.history[i].iteration==i+1,"dense diagnostic sweep order incorrect");
                expect(dense.history[i].probes.size()==1 &&
                       dense.history[i].probes[0].cell==probe_id,"fixed probe missing or moved");
                if(dense.history[i].probes.size()==1) {
                    const auto separate=compute_wall_distance(
                        WallDistanceMethod::ADVECTION_DIFFUSION,finite_wall,budget_grid,i+1);
                    expect(dense.history[i].probes[0].centre==separate.distance[probe_id],
                        "probe centre not measured after the stated sweep");
                }
            }
            if(!dense.history.empty() && dense.history.back().probes.size()==1) {
                const auto& p=dense.history.back().probes.front();
                expect(p.centre==dense_result.distance[probe_id],"probe centre not from returned sweep");
                const std::array<std::size_t,6> neighbours={{
                    budget_grid.index(12,4,4),budget_grid.index(14,4,4),
                    budget_grid.index(13,3,4),budget_grid.index(13,5,4),
                    budget_grid.index(13,4,3),budget_grid.index(13,4,5)}};
                for(std::size_t f=0;f<6;++f)
                    expect(p.neighbour[f]==dense_result.distance[neighbours[f]],
                        "probe neighbour not from returned sweep");
            }
            for(const auto invalid:{budget_grid.points.size(),budget_grid.index(0,0,0)}) {
                WallDistanceAdvectionDiffusionDiagnostics bad;
                bad.probe_cells={invalid};
                bool rejected=false;
                try {
                    (void)compute_wall_distance(WallDistanceMethod::ADVECTION_DIFFUSION,
                        finite_wall,budget_grid,1,&bad);
                } catch(const std::invalid_argument&) { rejected=true; }
                expect(rejected,"invalid or fixed AD probe accepted");
            }
        }
        if(budget==0 && !trace.history.empty())
            expect(std::isinf(trace.history.back().max_change),
                "a zero-sweep diagnostic must not invent a measured update");

    }

    // Native N128 short-run witness: sweep 36, cell 21121. The signed
    // normalized AD equation is not a monotone scalar row: the same six
    // neighbours admit three distinct roots. This documents the historical
    // operator, not a desired accuracy property or a new convergence gate.
    {
        const double h=2.0/127.0;
        const auto local=make_wall_distance_grid(3,3,3,{0,0,0},{h,h,h},
            [](const WallDistanceVec3&){return false;});
        const auto centre_id=local.index(1,1,1);
        const std::array<std::size_t,6> ids={{
            local.index(0,1,1),local.index(2,1,1),local.index(1,0,1),
            local.index(1,2,1),local.index(1,1,0),local.index(1,1,2)}};
        std::vector<double> field(local.points.size(),0.0);
        std::vector<unsigned char> mask(field.size(),1);
        mask[centre_id]=0;
        const std::array<double,6> neighbour={{
            .69606031994356499,.69654215926280594,.70986975491477056,
            .71577899259395295,.69606031994356499,.69654215926280616}};
        for(std::size_t f=0;f<6;++f) field[ids[f]]=neighbour[f];
        const auto signed_residual=[&](double value) {
            field[centre_id]=value;
            WallDistanceAdvectionDiffusionResidualBreakdown row;
            const auto abs_residual=wall_distance_pde_residual_inf(
                WallDistanceMethod::ADVECTION_DIFFUSION,field,local,&mask,.08*h,nullptr,.25,&row);
            expect(row.interior_samples==1 && row.max_residual_cell==centre_id &&
                std::abs(abs_residual-std::abs(row.max_residual_lhs-1.0))<1e-13,
                "N128 local witness residual provenance mismatch");
            return row.max_residual_lhs-1.0;
        };
        const std::array<double,3> roots={{
            .7058307992414128,.711122812391594,.7157588113105173}};
        for(const auto root:roots) {
            const auto f=signed_residual(root);
            const auto left=signed_residual(root-1e-6*h);
            const auto right=signed_residual(root+1e-6*h);
            expect(std::abs(f)<1e-10 && left*right<0.0,
                "N128 signed AD distinct root witness changed");
            std::cout<<"N128 witness root="<<root<<" native_signed_residual="<<f
                     <<" bracket_signs="<<left<<","<<right<<'\n';
        }
    }

    // The old signed direction cancels at a symmetric ridge.
    WallDistanceGodunovRow row;
    row.neighbour={.25,.25,0.,0.,0.,0.};
    row.inverse_delta={4.,4.,0.,0.,0.,0.};
    row.diffusion_weight={.8,.8,0.,0.,0.,0.};
    const double root=row.solve();
    expect(std::abs(root-(.25+1./5.6))<1e-12,"Godunov ridge root incorrect");
    expect(std::abs(row.residual_and_derivative(root).first)<1e-12,
        "Godunov local root residual too high");
    for(double initial:{0.0,root,100.0})
        expect(std::abs(row.solve(initial)-root)<1e-12,
            "Godunov warm start changed the local equation root");
    // Certify the manufactured ridge through the public generic residual,
    // with the transverse planes constant at the central value.
    for(std::size_t id=0;id<d.size();++id)
        if(!g.solid[id]) d[id]=g.points[id].x==.5?root:.25;
    expect(wall_distance_pde_residual_inf(
        WallDistanceMethod::ADVECTION_DIFFUSION_GODUNOV,d,g,&fixed,.05)<1e-12,
        "generic Godunov residual does not certify the manufactured ridge");
    expect(wall_distance_pde_residual_inf(
        WallDistanceMethod::ADVECTION_DIFFUSION_GODUNOV,quadratic,cut,&mask,.05,&bvh)<1e-12,
        "generic Godunov cut residual differs from the solved stencil");
    d[g.index(1,1,1)]=std::numeric_limits<double>::quiet_NaN();
    expect(!std::isfinite(wall_distance_pde_residual_inf(
        WallDistanceMethod::ADVECTION_DIFFUSION_GODUNOV,d,g,&fixed,.05)),
        "generic Godunov residual accepted a corrupt fixed value");
    row.neighbour[1]+=.000001;
    expect(std::abs(row.solve()-root)<.000001,
        "Godunov ridge update discontinuous under asymmetric perturbation");
    row.neighbour[0]+=.05;
    expect(row.solve()>=root,"Godunov row violates monotone neighbour dependence");
    auto plane_grid=make_wall_distance_grid(17,9,9,{0.,-1.,-1.},{.125,.25,.25},
        [](const WallDistanceVec3& p){return p.x<.1;});
    const auto experimental=compute_wall_distance(
        WallDistanceMethod::ADVECTION_DIFFUSION_GODUNOV,wall,plane_grid,500);
    expect(experimental.active_pde_samples>0,"Godunov test has no active PDE samples");
    expect(experimental.converged && experimental.residual_inf<1e-8,
        "Godunov plane solve did not satisfy strict residual gate");
    expect(!experimental.geometrically_exact_on_input_mesh,
        "Godunov PDE incorrectly reported exact geometric distance");

    std::cout<<"stationary_residual="<<stationary<<" fractional_residual="<<fractional
             <<" stationary_cut_residual="<<stationary_cut<<" failed="<<failed<<'\n';
    return failed==0?0:1;
}
