// A conductive CHT interface is conformal and impermeable, and both regions
// advance the same physical step. Invalid contracts fail before any mutation.
#include "audit/chain_fixture.h"
#include "cfdx/physics/cht_solver.h"
#include "common/test_harness.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <vector>

using namespace cfdx::core;
using namespace cfdx::physics;
using namespace cfdx::testing;

struct PairFixture {
    Mesh a=make_1d_chain(1), b=make_1d_chain(1);
    FvGeometry ga,gb;
    Field<double,Location::FACE> fa{a.n_faces(),"F","kg/s",1};
    Field<double,Location::FACE> fb{b.n_faces(),"F","kg/s",1};
    Field<double,Location::CELL> ta{1,"T","K",1},tb{1,"T","K",1};
    Field<double,Location::CELL> qa{1,"Q","W/m3",1},qb{1,"Q","W/m3",1};
    EnergySolverControls ea,eb;
    ChtInterfaceControls c;
    PairFixture()
    {
        for (std::size_t i=0;i<b.n_points();++i)
            b.points().set(i,b.points().x(i)+1.0,b.points().y(i),b.points().z(i));
        ga=build_fv_geometry(a); gb=build_fv_geometry(b);
        fa.fill(0.0); fb.fill(0.0); qa.fill(0.0); qb.fill(0.0);
        ta.fill(300.0); tb.fill(300.0);
        ea.density=eb.density=1.0; ea.cp=eb.cp=1.0;
        ea.conductivity=eb.conductivity=1.0; ea.dt=eb.dt=1.0;
        ea.relaxation=eb.relaxation=1.0;
        c.region1_patch="outlet"; c.region2_patch="inlet";
        c.max_iterations=200;
    }
    ChtSolveResult solve()
    {
        return solve_two_region_cht(a,ga,b,gb,fa,fb,ta,tb,qa,qb,ea,eb,c);
    }
    void unchanged() const
    {
        EXPECT_NEAR(ta(0),300.0,0.0); EXPECT_NEAR(tb(0),300.0,0.0);
    }
};

static Mesh make_cht_transient_tile(bool right) {
    constexpr int nx=1,n=2;
    constexpr double shear_y=0.5,shear_z=-0.15,stretch=1.4;
    Mesh m;
    const auto index=[&](int i,int j,int k) {return size_t(i+(nx+1)*(j+(n+1)*k));};
    m.points().resize(size_t((nx+1)*(n+1)*(n+1)));
    for(int k=0;k<=n;++k) for(int j=0;j<=n;++j) for(int i=0;i<=nx;++i) {
        const double x=double(i)/nx;
        m.points().set(index(i,j,k),x+(right?1.:0.),
                       std::pow(double(j)/n,stretch)+(right?x*shear_y:0.),
                       std::pow(double(k)/n,1./stretch)+(right?x*shear_z:0.));
    }
    std::map<std::vector<FaceIndex>,std::size_t> lookup;
    std::vector<std::size_t> owner, interface;
    std::vector<int64_t> neighbour;
    for(int k=0;k<n;++k) for(int j=0;j<n;++j) for(int i=0;i<nx;++i) {
        const auto p=[&](int di,int dj,int dk){return FaceIndex(index(i+di,j+dj,k+dk));};
        const size_t cell=size_t(i+nx*(j+n*k));
        std::vector<size_t> faces;
        const auto add=[&](std::vector<FaceIndex> v,bool is_interface=false) {
            auto key=v;
            std::sort(key.begin(),key.end());
            auto [it,new_face]=lookup.emplace(key,m.faces().n_faces());
            if(new_face) {
                m.faces().push_face(v);owner.push_back(cell);neighbour.push_back(FaceOwnership::BOUNDARY);
                if(is_interface) interface.push_back(it->second);
            } else neighbour[it->second]=static_cast<int64_t>(cell);
            faces.push_back(it->second);
        };
        add({p(0,0,0),p(0,0,1),p(0,1,1),p(0,1,0)},right&&i==0);
        add({p(1,0,0),p(1,1,0),p(1,1,1),p(1,0,1)},!right&&i==nx-1);
        add({p(0,0,0),p(1,0,0),p(1,0,1),p(0,0,1)});
        add({p(0,1,0),p(0,1,1),p(1,1,1),p(1,1,0)});
        add({p(0,0,0),p(0,1,0),p(1,1,0),p(1,0,0)});
        add({p(0,0,1),p(1,0,1),p(1,1,1),p(0,1,1)});
        m.cells().push_cell(faces);
    }
    m.ownership().resize(owner.size());
    Patch joined;joined.name="join";joined.type=PatchType::WALL;joined.face_ids=interface;
    // The pair matcher must not rely on equal order.
    if(right) std::reverse(joined.face_ids.begin(),joined.face_ids.end());
    m.boundary().add_patch(joined);
    for(size_t f=0;f<owner.size();++f) {
        m.ownership().set_owner(f,owner[f]);m.ownership().set_neighbour(f,neighbour[f]);
        if(neighbour[f]<0 && std::find(interface.begin(),interface.end(),f)==interface.end()) {
            Patch wall;wall.name="face_"+std::to_string(f);wall.type=PatchType::WALL;wall.face_ids={f};
            m.boundary().add_patch(wall);
        }
    }
    return m;
}

int main()
{
    run_case("cht_accepts_adjacent_opposed_interface", [] {
        PairFixture f;
        const auto pairs=match_cht_interface(f.a,f.ga,f.b,f.gb,f.c);
        EXPECT_TRUE(pairs.size()==1);
        EXPECT_TRUE(f.solve().converged);
        f.unchanged();
    });
    run_case("cht_rejects_coincident_domains_with_parallel_outward_normals", [] {
        PairFixture f;
        f.c.region2_patch="outlet";
        EXPECT_THROW_WITH(match_cht_interface(f.a,f.ga,f.a,f.ga,f.c),
                          std::invalid_argument,"opposite outward normals");
    });
    run_case("cht_rejects_empty_interface", [] {
        PairFixture f;
        f.a.boundary().patch(1).face_ids.clear();
        f.b.boundary().patch(0).face_ids.clear();
        f.ga=build_fv_geometry(f.a); f.gb=build_fv_geometry(f.b);
        EXPECT_THROW_WITH(f.solve(),std::invalid_argument,"non-empty");
        f.unchanged();
    });
    run_case("cht_rejects_nonfinite_interface_controls", [] {
        PairFixture f;
        f.c.matching_tolerance=std::numeric_limits<double>::quiet_NaN();
        EXPECT_THROW_WITH(f.solve(),std::invalid_argument,"interface controls");
        f.unchanged();
    });
    run_case("cht_rejects_different_physical_steps", [] {
        for (const double dt : {0.0,0.5,2.0}) {
            PairFixture f;
            f.eb.dt=dt;
            EXPECT_THROW_WITH(f.solve(),std::invalid_argument,"same physical time step");
            f.unchanged();
        }
    });
    run_case("cht_rejects_mass_transport_at_impermeable_interface", [] {
        for (const bool first : {true,false}) {
            PairFixture f;
            if(first) f.fa(1)=1e-12;
            else f.fb(0)=-1e-12;
            EXPECT_THROW_WITH(f.solve(),std::invalid_argument,"impermeable");
            f.unchanged();
        }
    });
    run_case("cht_rejects_malformed_second_region_before_first_solve", [] {
        PairFixture f;
        f.qb(0)=std::numeric_limits<double>::quiet_NaN();
        EXPECT_THROW_WITH(f.solve(),std::invalid_argument,"region source");
        f.unchanged();
    });
    run_case("cht_uses_regional_heat_rates_across_nearly_matching_interfaces", [] {
        for (const bool area_mismatch : {false,true}) {
            PairFixture f;
            if (area_mismatch) {
                for (std::size_t i=0;i<f.b.n_points();++i)
                    f.b.points().set(i,f.b.points().x(i),
                                     f.b.points().y(i)*(1.0+5e-9),
                                     f.b.points().z(i));
                f.gb=build_fv_geometry(f.b);
                EXPECT_TRUE(f.ga.face_area_vectors[1].mag()!=f.gb.face_area_vectors[0].mag());
            } else {
                // Both declarations agree within the interface input tolerance;
                // the regional equation is authoritative even in that case.
                f.c.conductivity2=1.0+8e-13;
            }
            f.tb.fill(400.0);
            f.ea.dt=f.eb.dt=0.05;
            f.c.tolerance=1e-14;
            f.c.temperature_tolerance=1e-12;

            const auto result=f.solve();
            EXPECT_TRUE(result.converged);
            // Adiabatic elsewhere, no sources, rho*cp=1: the only exchanged
            // power is the signed storage change of each regional control volume.
            const double p1=f.ga.cell_volumes[0]*(f.ta(0)-300.0)/f.ea.dt;
            const double p2=f.gb.cell_volumes[0]*(f.tb(0)-400.0)/f.eb.dt;
            EXPECT_TRUE(p1>0.0 && p2<0.0);
            const double regional_imbalance=std::abs(p1+p2)/std::max(std::abs(p1),std::abs(p2));
            const double a1=f.ga.face_area_vectors[1].mag();
            const double a2=f.gb.face_area_vectors[0].mag();
            const double resistance=0.5/a1+0.5/a2
                +f.ea.dt/f.ga.cell_volumes[0]+f.eb.dt/f.gb.cell_volumes[0];
            const double exact_power=100.0/resistance;
            EXPECT_NEAR(p1,exact_power,2e-10);
            EXPECT_NEAR(p2,-exact_power,2e-10);
            EXPECT_TRUE(regional_imbalance<5e-14);
        }
    });
    run_case("cht_skew_interface_conserves_manufactured_affine_temperature", [] {
        PairFixture f;
        // The interface at x=1 is unchanged; only its right owner is skewed.
        // T = 300 + 100x + 30y - 20z therefore has exactly 100 W across
        // the unit-area interface on both sides. A normal-only audit misses
        // the tangential correction and accepts the wrong temperature.
        for (std::size_t i=0;i<f.b.n_points();++i) {
            const double x=f.b.points().x(i);
            f.b.points().set(i,x,f.b.points().y(i)+0.5*(x-1.0),
                             f.b.points().z(i)-0.15*(x-1.0));
        }
        const auto split_wall = [](Mesh& mesh) {
            const auto faces=mesh.boundary().patch(2).face_ids;
            mesh.boundary().patch(2).face_ids.clear();
            for (const auto face : faces) {
                Patch patch;
                patch.name="face_"+std::to_string(face);
                patch.type=PatchType::WALL;
                patch.face_ids={face};
                mesh.boundary().add_patch(patch);
            }
        };
        split_wall(f.a);
        split_wall(f.b);
        f.ga=build_fv_geometry(f.a);
        f.gb=build_fv_geometry(f.b);
        const auto exact = [](const Vec3& p) {
            return 300.0+100.0*p.x+30.0*p.y-20.0*p.z;
        };
        const auto external_bc = [&](const Mesh& mesh, const FvGeometry& geometry,
                                     std::size_t interface_face) {
            ScalarBoundaryConditions bc;
            for (std::size_t face=0;face<mesh.n_faces();++face)
                if (face!=interface_face)
                    bc[mesh.boundary().patch(geometry.face_patch[face]).name]={
                        ScalarBoundaryType::FIXED_VALUE,exact(geometry.face_centres[face]),0.0};
            return bc;
        };
        const auto ba=external_bc(f.a,f.ga,1),bb=external_bc(f.b,f.gb,0);
        f.ta(0)=exact(f.ga.cell_centres[0]);
        f.tb(0)=exact(f.gb.cell_centres[0]);
        f.ea.dt=f.eb.dt=0.1;
        f.ea.relaxation=f.eb.relaxation=0.9;
        f.ea.tolerance=f.eb.tolerance=1e-12;
        f.ea.temperature_tolerance=f.eb.temperature_tolerance=1e-12;
        f.ea.linear_tolerance=f.eb.linear_tolerance=1e-14;
        f.c.tolerance=1e-11;
        f.c.temperature_tolerance=1e-12;

        const auto result=solve_two_region_cht(f.a,f.ga,f.b,f.gb,f.fa,f.fb,
            f.ta,f.tb,f.qa,f.qb,f.ea,f.eb,f.c,ba,bb);
        EXPECT_TRUE(result.converged);
        EXPECT_NEAR(f.ta(0),exact(f.ga.cell_centres[0]),1e-9);
        EXPECT_NEAR(f.tb(0),exact(f.gb.cell_centres[0]),1e-9);
        const double interface_temperature=exact(f.ga.face_centres[1]);
        ScalarBoundaryFaceValues va,vb;
        va.values[f.c.region1_patch].assign(f.a.n_faces(),interface_temperature);
        vb.values[f.c.region2_patch].assign(f.b.n_faces(),interface_temperature);
        const auto q1=reconstruct_energy_face_flux(f.a,f.ga,f.fa,f.ta,f.ea,ba,&va);
        const auto q2=reconstruct_energy_face_flux(f.b,f.gb,f.fb,f.tb,f.eb,bb,&vb);
        EXPECT_NEAR(q1(1),-100.0,1e-9);
        EXPECT_NEAR(q2(0),100.0,1e-9);
    });
    run_case("cht_rejects_nonboundary_interface_face", [] {
        PairFixture f;
        f.a.ownership().set_neighbour(1,0);
        EXPECT_THROW_WITH(f.solve(),std::invalid_argument,"boundary faces");
        f.unchanged();
    });
    const auto check_skew_transient = [](double k2, bool reverse_regions) {
        auto a=make_cht_transient_tile(false),b=make_cht_transient_tile(true);
        const auto ga=build_fv_geometry(a),gb=build_fv_geometry(b);
        constexpr double advance=2.5,dt=0.1;
        const auto exact = [k2](const Vec3& p) {
            return 300.0+100.0*std::min(p.x,1.0)+100.0/k2*std::max(p.x-1.0,0.0)+30.0*p.y-20.0*p.z;
        };
        const auto exterior = [&](const Mesh& mesh, const FvGeometry& geometry) {
            ScalarBoundaryConditions bc;
            for (std::size_t face=0;face<mesh.n_faces();++face)
                if (mesh.ownership().neighbour(face)<0 && geometry.face_patch[face]>0)
                    bc[mesh.boundary().patch(geometry.face_patch[face]).name]={
                        ScalarBoundaryType::FIXED_VALUE,exact(geometry.face_centres[face]),0.0};
            return bc;
        };
        auto ba=exterior(a,ga),bb=exterior(b,gb);
        EnergySolverControls ea;
        ea.cp=1.3; ea.density=1.15; ea.dt=dt; ea.relaxation=0.9;
        ea.tolerance=ea.temperature_tolerance=1e-12;
        ea.linear_tolerance=1e-14;
        auto eb=ea;
        eb.conductivity=k2; eb.cp=0.87; eb.density=1.85;
        ChtInterfaceControls c;
        c.region1_patch=c.region2_patch="join"; c.conductivity2=k2;
        c.tolerance=1e-11; c.temperature_tolerance=1e-12; c.max_iterations=300;
        Field<double,Location::FACE> fa(a.n_faces(),"F","kg/s",1),fb(b.n_faces(),"F","kg/s",1);
        Field<double,Location::CELL> ta(a.n_cells(),"T","K",1),tb(b.n_cells(),"T","K",1);
        Field<double,Location::CELL> sa(a.n_cells(),"Q","W/m3",1),sb(b.n_cells(),"Q","W/m3",1);
        fa.fill(0.0); fb.fill(0.0);
        sa.fill(ea.density*ea.cp*advance/dt);
        sb.fill(eb.density*eb.cp*advance/dt);
        for (std::size_t i=0;i<ta.size();++i) ta(i)=exact(ga.cell_centres[i])-advance;
        for (std::size_t i=0;i<tb.size();++i) tb(i)=exact(gb.cell_centres[i])-advance;
        const auto olda=ta,oldb=tb;
        auto reversed=c;
        std::swap(reversed.conductivity1,reversed.conductivity2);
        const auto result=reverse_regions
            ? solve_two_region_cht(b,gb,a,ga,fb,fa,tb,ta,sb,sa,eb,ea,reversed,bb,ba)
            : solve_two_region_cht(a,ga,b,gb,fa,fb,ta,tb,sa,sb,ea,eb,c,ba,bb);
        EXPECT_TRUE(result.converged);
        const auto check_storage = [&](const auto& temperature,const auto& prior,
                                      const FvGeometry& geometry,const EnergySolverControls& e) {
            long double defect=0.0L;
            for (std::size_t i=0;i<temperature.size();++i) {
                EXPECT_NEAR(temperature(i),exact(geometry.cell_centres[i]),1e-9);
                defect+=static_cast<long double>(e.density)*e.cp*geometry.cell_volumes[i]*
                    ((static_cast<long double>(temperature(i))-prior(i))-advance)/e.dt;
            }
            EXPECT_NEAR(static_cast<double>(defect),0.0,1e-9);
        };
        check_storage(ta,olda,ga,ea);
        check_storage(tb,oldb,gb,eb);
        // The returned cell fields must also agree with the analytical
        // interface trace. The independent physical audit on the actual
        // trace is exercised by the separate instrumented witness.
        const auto pairs=match_cht_interface(a,ga,b,gb,c);
        EXPECT_TRUE(pairs.size()==4);
        ScalarBoundaryFaceValues va,vb;
        va.values["join"].resize(a.n_faces());
        vb.values["join"].resize(b.n_faces());
        for (const auto& p : pairs) {
            const double Tgamma=exact(ga.face_centres[p.face1]);
            va.values["join"][p.face1]=Tgamma;
            vb.values["join"][p.face2]=Tgamma;
        }
        const auto qa=reconstruct_energy_face_flux(a,ga,fa,ta,ea,ba,&va);
        const auto qb=reconstruct_energy_face_flux(b,gb,fb,tb,eb,bb,&vb);
        for (const auto& p : pairs) {
            const double watts=100.0*ga.face_area_vectors[p.face1].mag();
            EXPECT_NEAR(qa(p.face1),-watts,1e-9);
            EXPECT_NEAR(qb(p.face2),watts,1e-9);
        }
    };
    run_case("cht_skew_transient_interface_preserves_heterogeneous_affine_power", [&] {
        check_skew_transient(4.0,false);
    });
    run_case("cht_skew_transient_reversed_regions_conductivity_ratio_16", [&] {
        check_skew_transient(16.0,true);
    });
    return run_all();
}
