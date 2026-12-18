// V70: exercise BOTH the atomic SST transaction helper and the actual
// production rollback pattern (NonlinearStateRollback + phi/SST snapshots).
// A projected state must either publish all five components or none.
#include "cfdx/physics/sst_production_coupling.h"
#include "cfdx/physics/timestep_control.h"
#include <array>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>
using namespace cfdx::physics;
using namespace cfdx::core;
static void require(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
int main(){
    Field<double,Location::CELL> u(2,"u","m/s",3),p(2,"p","Pa",1);
    Field<double,Location::FACE> phi(3,"phi","kg/s",1);
    SSTProductionState sst(2);
    for(std::size_t i=0;i<2;++i) {
        u.component_data(0)[i]=10.+static_cast<double>(i);
        u.component_data(1)[i]=2.;u.component_data(2)[i]=0.;
        p(i)=3.+static_cast<double>(i);
        sst.k(i)=.1+static_cast<double>(i)*.01;
        sst.omega(i)=20.+static_cast<double>(i);
        sst.nu_t(i)=.005;sst.wall_distance(i)=.01;
        sst.strain_rate(i)=3.;
    }
    phi(0)=-1.;phi(1)=1.;phi(2)=1.;
    const auto old_u=u; const auto old_p=p; const auto old_phi=phi;
    const auto old_sst=snapshot_sst_production_state(sst);
    SSTCoupledStateTransaction transaction(u,p,phi,sst);
    transaction.begin();
    u.component_data(0)[0]+=12.;p(0)+=100.;phi(0)+=.25;
    sst.k(0)+=.1;sst.omega(0)+=3.;sst.nu_t(0)+=.02;
    // Simulate an independent F_phys rejection and require FULL rollback.
    transaction.rollback();
    require(!transaction.active(),"rejected transaction remained active");
    for(std::size_t i=0;i<2;++i) {
        for(std::size_t d=0;d<3;++d)
            require(u.component_data(d)[i]==old_u.component_data(d)[i],"U leaked");
        require(p(i)==old_p(i),"pressure leaked");
        require(sst.k(i)==old_sst.k(i),"k leaked");
        require(sst.omega(i)==old_sst.omega(i),"omega leaked");
        require(sst.nu_t(i)==old_sst.nu_t(i),"nu_t leaked");
        require(sst.wall_distance(i)==old_sst.wall_distance(i),"wall distance leaked");
        require(sst.strain_rate(i)==old_sst.strain_rate(i),"strain leaked");
    }
    for(std::size_t f=0;f<3;++f)
        require(phi(f)==old_phi(f),"mass flux leaked");
    // Positive counterpart: an atomic commit publishes all fields together.
    transaction.begin();
    u.component_data(0)[0]+=1.;p(0)+=2.;phi(0)+=.1;
    sst.k(0)+=.01;sst.omega(0)+=.02;sst.nu_t(0)+=.03;
    transaction.commit();
    require(!transaction.active() && u.component_data(0)[0]==11. &&
        p(0)==5. && std::abs(phi(0)+.9)<1e-14 &&
        std::abs(sst.k(0)-.11)<1e-14 &&
        std::abs(sst.omega(0)-20.02)<1e-14 &&
        std::abs(sst.nu_t(0)-.035)<1e-14,
        "atomic full state commit failed");
    // Match the actual steady COUPLED loop: only U/p use
    // NonlinearStateRollback; carrier phi and SST are explicitly restored
    // from the SAME outer-iteration snapshots in the catch/retry paths.
    const auto accepted_u=u; const auto accepted_p=p;
    const auto accepted_flux=phi;
    const auto accepted_sst=snapshot_sst_production_state(sst);
    NonlinearStateRollback actual_outer(u,p);
    actual_outer.begin();
    const auto flux_snapshot=phi;
    const auto sst_snapshot=snapshot_sst_production_state(sst);
    u.component_data(0)[1]+=5.;p(1)+=10.;phi(2)+=.5;
    sst.k(1)+=.12;sst.omega(1)+=.33;sst.nu_t(1)+=.01;
    actual_outer.reject();
    phi=flux_snapshot;
    restore_sst_production_state(sst,sst_snapshot);
    require(!actual_outer.active(),"production rollback remained active");
    for(std::size_t i=0;i<2;++i){
        for(std::size_t d=0;d<3;++d)
            require(u.component_data(d)[i]==accepted_u.component_data(d)[i],
                    "production rollback U leak");
        require(p(i)==accepted_p(i),"production rollback p leak");
        require(sst.k(i)==accepted_sst.k(i),"production rollback k leak");
        require(sst.omega(i)==accepted_sst.omega(i),"production rollback omega leak");
        require(sst.nu_t(i)==accepted_sst.nu_t(i),"production rollback nut leak");
    }
    for(std::size_t f=0;f<3;++f)
        require(phi(f)==accepted_flux(f),"production rollback phi leak");
    // A1: the REAL orchestration (advance_sst_production_iterate_transactionally)
    // refreshes the derived SST fields (wall_distance, strain_rate, nu_t) from
    // the carrier BEFORE transport. A rejected transport must roll those
    // refreshed derived fields back too, so the next outer iteration
    // reconstructs the face-value trace from the restored state, never from a
    // rejected trial. The previous cases exercise the transaction class by
    // hand; this one traverses the production orchestration seam.
    {
        using namespace cfdx::core;
        Mesh mesh;
        mesh.points().resize(8);
        const double coords[8][3]={{0,0,0},{1,0,0},{1,1,0},{0,1,0},
                                   {0,0,1},{1,0,1},{1,1,1},{0,1,1}};
        for(std::size_t i=0;i<8;++i)
            mesh.points().set(i,coords[i][0],coords[i][1],coords[i][2]);
        const std::vector<std::vector<FaceIndex>> faces={{0,3,2,1},{4,5,6,7},
            {0,1,5,4},{3,7,6,2},{0,4,7,3},{1,2,6,5}};
        for(const auto& face:faces)mesh.faces().push_face(face);
        mesh.ownership().resize(faces.size());
        for(std::size_t f=0;f<faces.size();++f){
            mesh.ownership().set_owner(f,0);
            mesh.ownership().set_neighbour(f,FaceOwnership::BOUNDARY);
        }
        mesh.cells().push_cell({0,1,2,3,4,5});
        Patch wall;wall.name="wall";wall.type=PatchType::WALL;
        wall.face_ids={0,1,2,3,4,5};mesh.boundary().add_patch(wall);

        Field<double,Location::CELL> u(1,"u","m/s",3),p(1,"p","Pa",1);
        Field<double,Location::FACE> phi(6,"phi","kg/s",1);
        SSTProductionState sst(1);
        u.component_data(0)[0]=10.;u.component_data(1)[0]=2.;u.component_data(2)[0]=0.;
        p(0)=3.;
        sst.k(0)=.1;sst.omega(0)=20.;sst.nu_t(0)=.005;
        sst.wall_distance(0)=.01;sst.strain_rate(0)=3.;
        for(std::size_t f=0;f<6;++f)phi(f)=0.;
        const auto old_u=u;const auto old_p=p;const auto old_phi=phi;
        const auto old_sst=snapshot_sst_production_state(sst);

        TurbulenceTransportControls c;c.model=TurbulenceModel::SST;
        ScalarBoundaryConditions k_bcs,omega_bcs;
        k_bcs.emplace("wall",ScalarBoundaryCondition{ScalarBoundaryType::FIXED_VALUE,0.1,0.0});
        omega_bcs.emplace("wall",ScalarBoundaryCondition{ScalarBoundaryType::FIXED_VALUE,20.0,0.0});
        const std::map<std::string,std::array<double,3>> fixed_velocity;
        const std::vector<std::string> wall_patches{"wall"};

        // Control: the derived-state refresh really mutates the derived fields,
        // so the rollback assertions below are non-vacuous.
        {
            SSTProductionState probe=sst;
            refresh_sst_production_derived_state_from_mesh(
                probe,mesh,c,u,fixed_velocity,wall_patches);
            require(probe.wall_distance(0)!=old_sst.wall_distance(0) ||
                    probe.strain_rate(0)!=old_sst.strain_rate(0) ||
                    probe.nu_t(0)!=old_sst.nu_t(0),
                    "A1 control: derived-state refresh did not mutate SST fields");
        }

        // Forced rejection: a single inner iteration cannot reach 1e-8 and
        // provisional progress is disabled, so the transport must reject.
        auto result=advance_sst_production_iterate_transactionally(
            mesh,u,p,phi,sst,c,fixed_velocity,wall_patches,k_bcs,omega_bcs,
            1,1e-8,nullptr,false,nullptr);
        require(!result.committed,"A1: forced rejection unexpectedly committed");
        require(!result.provisional,"A1: forced rejection unexpectedly provisional");

        // Carrier AND every SST field (including the refreshed derived fields)
        // must be bit-for-bit restored to the pre-call snapshot.
        for(std::size_t d=0;d<3;++d)
            require(u.component_data(d)[0]==old_u.component_data(d)[0],
                    "A1: U leaked after rejected transaction");
        require(p(0)==old_p(0),"A1: pressure leaked after rejected transaction");
        for(std::size_t f=0;f<6;++f)
            require(phi(f)==old_phi(f),"A1: mass flux leaked after rejected transaction");
        require(sst.k(0)==old_sst.k(0),"A1: k leaked after rejected transaction");
        require(sst.omega(0)==old_sst.omega(0),"A1: omega leaked after rejected transaction");
        require(sst.nu_t(0)==old_sst.nu_t(0),"A1: nu_t leaked after rejected transaction");
        require(sst.wall_distance(0)==old_sst.wall_distance(0),
                "A1: refreshed wall_distance leaked after rejected transaction");
        require(sst.strain_rate(0)==old_sst.strain_rate(0),
                "A1: refreshed strain_rate leaked after rejected transaction");
    }
    std::cout<<"V70_ATOMIC_CARRIER_SST_ROLLBACK_PASS rejected=2 committed=1 a1_orchestration_rollback=1\n";
}