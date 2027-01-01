#include "cfdx/physics/wall_distance_service.h"

#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

using namespace cfdx::physics;

static void require(bool ok,const char* message) {
    if (!ok) throw std::runtime_error(message);
}

static WallSurface cube() {
    WallSurface s;
    s.points={{0,0,0},{1,0,0},{1,1,0},{0,1,0},
              {0,0,1},{1,0,1},{1,1,1},{0,1,1}};
    constexpr std::array<std::array<std::size_t,4>,6> faces={{{{0,1,2,3}},
        {{4,5,6,7}},{{0,1,5,4}},{{1,2,6,5}},{{2,3,7,6}},{{3,0,4,7}}}};
    for (const auto& f:faces) {
        s.triangles.push_back({{f[0],f[1],f[2]}});
        s.triangles.push_back({{f[0],f[2],f[3]}});
    }
    return s;
}

int main() {
    const auto surface=cube();
    const auto grid=make_wall_distance_grid(9,9,9,{-0.5,-0.5,-0.5},
        {0.25,0.25,0.25},[](WallDistanceVec3 p) {
            return p.x>0&&p.x<1&&p.y>0&&p.y<1&&p.z>0&&p.z<1;
        });

    // Production default: exact BVH, no ambiguity with legacy Eikonal default.
    const auto legacy_default=compute_wall_distance(surface,grid,20);
    require(legacy_default.method=="search_based" &&
            legacy_default.geometrically_exact_on_input_mesh,
            "generic dispatcher did not switch to the exact default");
    const auto safe=require_qualified_wall_distance(surface,grid);
    require(safe.quality.approved_for_euclidean_wall_distance,"default not approved");
    require(safe.quality.decision==WallDistanceDecision::EXACT_TRIANGULATED_SURFACE,
            "default not exact");
    require(safe.quality.method_family=="bvh_point_triangle","wrong default route");
    require(safe.selected.geometrically_exact_on_input_mesh,"missing exact provenance");
    require(!safe.quality.entirely_replaced_by_bvh,"direct BVH must not be called fallback");

    // The exported postprocessor can receive a geometrically exact field for
    // a *different* surface, with the same grid, validity mask and method.
    auto moved=surface;
    for (auto& p:moved.points) if (p.x==1.0) p.x-=0.03125;
    for (const auto direct:{WallDistanceMethod::SEARCH_BASED,WallDistanceMethod::EXACT_GEOMETRIC}) {
        WallDistanceServiceOptions opts;
        opts.method=direct;
        const auto before=compute_wall_distance(direct,surface,grid);
        const auto fresh=require_qualified_wall_distance(moved,grid,opts);
        for (auto scope:{WallDistanceCheckScope::ALL_FLUID_NODES,
                         WallDistanceCheckScope::SAMPLED_MONITORING,WallDistanceCheckScope::NONE}) {
            opts.check_scope=scope;
            const auto ok=assess_wall_distance_field(fresh.raw,direct,moved,grid,opts);
            require(ok.quality.decision==WallDistanceDecision::EXACT_TRIANGULATED_SURFACE,
                    "fresh direct field not exact");
            const auto stale=assess_wall_distance_field(before,direct,moved,grid,opts);
            require(!stale.quality.algorithm_qualified,
                    "stale direct field called algorithm-qualified");
            require(!stale.quality.approved_for_euclidean_wall_distance,
                    "stale direct field certified on new surface");
            require(stale.quality.geometry_tolerance_violations>0 &&
                    stale.quality.geometry_checked_nodes==stale.quality.fluid_nodes &&
                    stale.quality.decision==WallDistanceDecision::REJECTED_GEOMETRIC_ERROR,
                    "stale geometry was not independently checked");
        }
        auto altered=before;
        altered.distance[0]=std::nextafter(altered.distance[0],1.0);
        const auto near=assess_wall_distance_field(altered,direct,surface,grid,opts);
        require(!near.quality.algorithm_qualified,
                "nonexact direct field called algorithm-qualified");
        require(near.quality.geometry_within_tolerance &&
                !near.quality.approved_for_euclidean_wall_distance,
                "one ulp is within tolerance but not exact");
        auto mislabelled=before;
        mislabelled.method="unrelated";
        bool rejected=false;
        try { (void)assess_wall_distance_field(mislabelled,direct,surface,grid,opts); }
        catch (const std::invalid_argument&) { rejected=true; }
        require(rejected,"direct method and raw label disagree");
        opts.on_failure=WallDistanceFailureAction::EXPLICIT_FULL_BVH;
        const auto restored=assess_wall_distance_field(before,direct,moved,grid,opts);
        require(restored.quality.entirely_replaced_by_bvh && restored.raw.distance==before.distance &&
                restored.selected.distance==require_qualified_wall_distance(moved,grid).selected.distance,
                "stale direct recovery lost raw or differs from fresh BVH");
    }

    // A raw Eikonal field and a BVH field are DIFFERENT algorithms. Neither
    // a tiny PDE residual nor the geometric oracle may rewrite raw outputs.
    WallDistanceServiceOptions eik;
    eik.method=WallDistanceMethod::EIKONAL;
    eik.max_iterations=500;
    eik.absolute_tolerance=0.0;
    eik.relative_tolerance=1e-12;
    const auto unqualified=audit_wall_distance_service(surface,grid,eik);
    require(unqualified.quality.fluid_nodes>0,"empty fluid test");
    require(unqualified.quality.geometry_checked_nodes==unqualified.quality.fluid_nodes,
            "not a full-field check");
    require(unqualified.quality.geometry_tolerance_violations>0,"no Eikonal accuracy test");
    require(!unqualified.quality.approved_for_euclidean_wall_distance,"inaccurate PDE accepted");
    require(!unqualified.quality.entirely_replaced_by_bvh,"unexpected BVH substitution");
    require(unqualified.raw.distance==unqualified.selected.distance,"raw distances were rewritten");
    require(unqualified.quality.active_pde_nodes>0,"Eikonal active nodes not reported");
    bool threw=false;
    try { (void)require_qualified_wall_distance(surface,grid,eik); }
    catch (const std::domain_error&) { threw=true; }
    require(threw,"production route accepted inaccurate Eikonal");

    eik.on_failure=WallDistanceFailureAction::EXPLICIT_FULL_BVH;
    const auto fallback=require_qualified_wall_distance(surface,grid,eik);
    require(fallback.quality.entirely_replaced_by_bvh,"missing explicit fallback");
    require(fallback.quality.decision==WallDistanceDecision::FULL_BVH_FALLBACK,
            "incorrect fallback provenance");
    require(!fallback.raw.geometrically_exact_on_input_mesh,
            "fallback falsely certified original method");
    require(fallback.selected.geometrically_exact_on_input_mesh,
            "full fallback was not geometrically exact");
    require(fallback.selected.method=="search_based_bvh_full_fallback",
            "fallback is not labelled");
    require(fallback.quality.geometry_tolerance_violations>0,
            "original errors erased from diagnostics");
    for (std::size_t i=0;i<grid.points.size();++i) if (!grid.solid[i])
        require(std::abs(fallback.selected.distance[i]-safe.selected.distance[i])<1e-12,
                "fallback did not replace WHOLE field");

    // The exported postprocessor must also accept the service's own saved
    // BVH fallback, without losing the label or trusting stale geometry.
    WallDistanceServiceOptions reload;
    const auto rechecked=assess_wall_distance_field(
        fallback.selected,reload.method,surface,grid,reload);
    require(rechecked.quality.decision==WallDistanceDecision::EXACT_TRIANGULATED_SURFACE &&
            rechecked.selected.method==fallback.selected.method,
            "saved BVH fallback cannot be checked again");
    const auto outdated=assess_wall_distance_field(
        fallback.selected,reload.method,moved,grid,reload);
    require(outdated.quality.decision==WallDistanceDecision::REJECTED_GEOMETRIC_ERROR,
            "saved BVH fallback trusted on a changed surface");
    reload.method=WallDistanceMethod::EXACT_GEOMETRIC;
    threw=false;
    try { (void)assess_wall_distance_field(fallback.selected,reload.method,surface,grid,reload); }
    catch (const std::invalid_argument&) { threw=true; }
    require(threw,"saved BVH fallback mislabelled as brute force");

    // Sampled monitoring never qualifies a whole field, even if the sampled
    // points happen to be exact and an interior unsampled node is wrong.
    WallDistanceResult fake=safe.raw;
    fake.method=wall_distance_method_name(WallDistanceMethod::EIKONAL);
    fake.active_pde_samples=1;
    fake.converged=true;
    std::size_t fluid_ordinal=0,corrupt=grid.points.size();
    for (std::size_t i=0;i<grid.points.size();++i) if (!grid.solid[i]) {
        if (fluid_ordinal==1) { corrupt=i; break; }
        ++fluid_ordinal;
    }
    require(corrupt<grid.points.size(),"no unsampled node");
    fake.distance[corrupt]+=0.5;
    WallDistanceServiceOptions monitor=eik;
    monitor.on_failure=WallDistanceFailureAction::REJECT;
    monitor.check_scope=WallDistanceCheckScope::SAMPLED_MONITORING;
    monitor.sampling_stride=3;
    const auto sampled=assess_wall_distance_field(fake,WallDistanceMethod::EIKONAL,
                                                   surface,grid,monitor);
    require(sampled.quality.geometry_checked_nodes<sampled.quality.fluid_nodes,
            "monitor was not sampled");
    require(sampled.quality.geometry_tolerance_violations==0,
            "corrupt node unexpectedly sampled");
    require(sampled.quality.decision==WallDistanceDecision::MONITORING_ONLY,
            "monitoring falsely certified output");
    require(!sampled.quality.approved_for_euclidean_wall_distance,
            "sampled monitoring approved SST field");
    monitor.check_scope=WallDistanceCheckScope::ALL_FLUID_NODES;
    const auto exhaustive=assess_wall_distance_field(fake,WallDistanceMethod::EIKONAL,
                                                      surface,grid,monitor);
    require(exhaustive.quality.geometry_tolerance_violations==1,
            "full check missed injected geometry error");
    require(exhaustive.quality.decision==WallDistanceDecision::REJECTED_GEOMETRIC_ERROR,
            "wrong full-check verdict");

    // Non-Euclidean directional heuristics must not be accidentally promoted
    // to y+ / SST even if they match BVH at every tested point by coincidence.
    WallDistanceServiceOptions directional;
    directional.method=WallDistanceMethod::DIRECTIONAL_MESH_WAVE;
    auto directional_fake=safe.raw;
    directional_fake.method=wall_distance_method_name(directional.method);
    directional_fake.converged=true;
    directional_fake.geometrically_exact_on_input_mesh=false;
    const auto mismatch=assess_wall_distance_field(
        directional_fake,directional.method,surface,grid,directional);
    require(mismatch.quality.geometry_tolerance_violations==0,"bad synthetic reference");
    require(mismatch.quality.decision==WallDistanceDecision::REJECTED_METRIC_MISMATCH,
            "directional metric was promoted to Euclidean physics");

    // Full geometry agreement cannot assert PDE qualification if no PDE node
    // actually participated or the raw iteration did not converge.
    eik.on_failure=WallDistanceFailureAction::REJECT;
    auto only_seeds=safe.raw;
    only_seeds.method=wall_distance_method_name(eik.method);
    only_seeds.geometrically_exact_on_input_mesh=false;
    only_seeds.active_pde_samples=0;
    only_seeds.converged=true;
    const auto unsolved=assess_wall_distance_field(only_seeds,eik.method,surface,grid,eik);
    require(unsolved.quality.geometry_within_tolerance,"synthetic exact seed wrong");
    require(!unsolved.quality.solver_actually_exercised,"empty PDE mislabeled as solved");
    require(unsolved.quality.decision==WallDistanceDecision::REJECTED_NUMERICAL_FAILURE,
            "all-BVH seeds certified an Eikonal solve");

    only_seeds.active_pde_samples=1;
    only_seeds.converged=false;
    const auto nonconverged=assess_wall_distance_field(only_seeds,eik.method,surface,grid,eik);
    require(nonconverged.quality.decision==WallDistanceDecision::REJECTED_NUMERICAL_FAILURE,
            "low geometry error hid numerical failure");

    // A corrupted UNSAMPLED value must still fail field-integrity validation.
    fake.distance[corrupt]=std::numeric_limits<double>::quiet_NaN();
    monitor.check_scope=WallDistanceCheckScope::SAMPLED_MONITORING;
    const auto nonfinite=assess_wall_distance_field(fake,eik.method,surface,grid,monitor);
    require(nonfinite.quality.invalid_fluid_nodes==1,"non-finite node was overlooked");
    require(nonfinite.quality.decision==WallDistanceDecision::REJECTED_INVALID_FIELD,
            "non-finite unsampled node was accepted");

    // An offline claim cannot contain more active PDE or seeded nodes
    // than exist in the fluid domain. Geometry agreement is not a defense
    // against contradictory solver-coverage metadata.
    for (const auto method:{WallDistanceMethod::POISSON, WallDistanceMethod::EIKONAL,
            WallDistanceMethod::EIKONAL_SECOND_ORDER, WallDistanceMethod::HAMILTON_JACOBI,
            WallDistanceMethod::ADVECTION_DIFFUSION,
            WallDistanceMethod::ADVECTION_DIFFUSION_GODUNOV,
            WallDistanceMethod::HYBRID_POISSON_EIKONAL}) {
        WallDistanceServiceOptions opts;
        opts.method=method;
        auto raw=safe.raw;
        raw.method=wall_distance_method_name(method);
        raw.geometrically_exact_on_input_mesh=false;
        raw.converged=true;
        const auto fluid=safe.quality.fluid_nodes;
        for (const auto counts:{std::array<std::size_t,2>{fluid+1,0},
                 {std::numeric_limits<std::size_t>::max(),0},
                 {1,fluid+1},{1,fluid},{fluid,1},
                 {fluid,std::numeric_limits<std::size_t>::max()}}) {
            raw.active_pde_samples=counts[0];
            raw.exact_wall_seed_samples=counts[1];
            const auto checked=assess_wall_distance_field(raw,method,surface,grid,opts);
            require(checked.quality.geometry_within_tolerance &&
                    !checked.quality.solver_actually_exercised &&
                    !checked.quality.algorithm_qualified &&
                    !checked.quality.approved_for_euclidean_wall_distance &&
                    checked.quality.decision==WallDistanceDecision::REJECTED_NUMERICAL_FAILURE,
                    "impossible PDE coverage certified by geometric agreement");
        }
        raw.active_pde_samples=fluid;
        raw.exact_wall_seed_samples=0;
        const auto boundary=assess_wall_distance_field(raw,method,surface,grid,opts);
        require(boundary.quality.solver_actually_exercised,
                "valid count boundary incorrectly rejected");
    }

    // A real, correctly labelled BVH output cannot certify mesh-wave.
    WallDistanceServiceOptions mesh_wave;
    mesh_wave.method=WallDistanceMethod::MESH_WAVE;
    for (const auto scope:{WallDistanceCheckScope::ALL_FLUID_NODES,
                          WallDistanceCheckScope::SAMPLED_MONITORING,
                          WallDistanceCheckScope::NONE}) {
        mesh_wave.check_scope=scope;
        threw=false;
        try { (void)assess_wall_distance_field(safe.raw,mesh_wave.method,surface,grid,mesh_wave); }
        catch (const std::invalid_argument&) { threw=true; }
        require(threw,"BVH result mislabelled as mesh-wave");
    }

    // Explicitly unsupported inputs must fail closed, not turn into an oracle.
    auto invalid=eik;
    invalid.relative_tolerance=std::numeric_limits<double>::infinity();
    threw=false;
    try { (void)audit_wall_distance_service(surface,grid,invalid); }
    catch (const std::invalid_argument&) { threw=true; }
    require(threw,"infinite tolerance accepted");
    invalid=eik;
    invalid.check_scope=WallDistanceCheckScope::SAMPLED_MONITORING;
    invalid.sampling_stride=0;
    threw=false;
    try { (void)audit_wall_distance_service(surface,grid,invalid); }
    catch (const std::invalid_argument&) { threw=true; }
    require(threw,"zero sampling stride accepted");
    invalid=eik;
    invalid.check_scope=WallDistanceCheckScope::NONE;
    const auto unchecked=assess_wall_distance_field(only_seeds,eik.method,surface,grid,invalid);
    require(!unchecked.quality.approved_for_euclidean_wall_distance,
            "unchecked field certified");

    // The dispatcher must reject a damaged grid BEFORE a graph/PDE method
    // can dereference a neighbour or index outside its arrays.
    auto damaged=grid;
    damaged.neighbours[0].push_back(grid.points.size()+1);
    threw=false;
    try { (void)audit_wall_distance_service(surface,damaged,eik); }
    catch (const std::invalid_argument&) { threw=true; }
    require(threw,"invalid grid neighbour reached the PDE dispatcher");
    damaged=grid;
    damaged.nx+=1;
    threw=false;
    try { (void)audit_wall_distance_service(surface,damaged,eik); }
    catch (const std::invalid_argument&) { threw=true; }
    require(threw,"wrong grid dimensions reached the PDE dispatcher");

    std::cout<<"PASS: exact default, raw Eikonal preserved, full BVH fallback, "
                "sampled diagnostics not certified, numerical & metric gates\n";
    return 0;
}
