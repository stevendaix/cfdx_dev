#include "cfdx/core/numerics/conservation.h"
#include "cfdx/physics/nonlinear_face_residual_certificate.h"
#include "cfdx/physics/momentum_face_budget.h"
#include "cfdx/physics/momentum_vector_power_budget.h"
#include "../validation/naca_qualification_state_io.h"
#include "cfdx/core/mesh/mesh.h"
#include "common/test_harness.h"
#include <array>
#include <cmath>
#include <limits>
#include <vector>

using namespace cfdx::core;
using namespace cfdx::testing;

static Mesh make_unit_cube()
{
    Mesh m;
    m.points().resize(8);
    const double p[8][3] = {
        {0,0,0},{1,0,0},{1,1,0},{0,1,0},
        {0,0,1},{1,0,1},{1,1,1},{0,1,1}
    };
    for (std::size_t i=0; i<8; ++i) m.points().set(i,p[i][0],p[i][1],p[i][2]);
    m.faces().push_face({0,3,2,1});
    m.faces().push_face({4,5,6,7});
    m.faces().push_face({0,1,5,4});
    m.faces().push_face({3,7,6,2});
    m.faces().push_face({0,4,7,3});
    m.faces().push_face({1,2,6,5});
    m.ownership().resize(6);
    for (std::size_t f=0; f<6; ++f) {
        m.ownership().set_owner(f,0);
        m.ownership().set_neighbour(f,FaceOwnership::BOUNDARY);
    }
    m.cells().push_cell({0,1,2,3,4,5});
    return m;
}

static Mesh make_two_cell_chain()
{
    Mesh m;
    m.points().resize(12);
    const double p[12][3] = {
        {0,0,0},{0.5,0,0},{0.5,1,0},{0,1,0},{0,0,1},{0.5,0,1},
        {1,0,0},{1,1,0},{1,0,1},{1,1,1},{0.5,1,1},{0.5,0,1}
    };
    for (std::size_t i=0; i<12; ++i) m.points().set(i,p[i][0],p[i][1],p[i][2]);

    m.faces().push_face({0,4,5,3});
    m.faces().push_face({1,2,10,11});
    m.faces().push_face({0,1,11,4});
    m.faces().push_face({3,5,10,2});
    m.faces().push_face({0,3,2,1});
    m.faces().push_face({4,11,10,5});
    m.faces().push_face({6,7,9,8});
    m.faces().push_face({1,6,8,11});
    m.faces().push_face({2,10,9,7});
    m.faces().push_face({1,2,7,6});
    m.faces().push_face({11,8,9,10});

    m.ownership().resize(11);
    for (std::size_t f=0; f<11; ++f) {
        m.ownership().set_owner(f,0);
        m.ownership().set_neighbour(f,FaceOwnership::BOUNDARY);
    }
    m.ownership().set_owner(1,0);
    m.ownership().set_neighbour(1,1);
    for (std::size_t f=6; f<11; ++f) m.ownership().set_owner(f,1);

    m.cells().push_cell({0,1,2,3,4,5});
    m.cells().push_cell({1,6,7,8,9,10});
    return m;
}

int main()
{
    run_case("naca_same_mesh_face_flux_roundtrip_and_geometry_guard", [] {
        const Mesh m=make_unit_cube();
        const auto g=cfdx::physics::build_fv_geometry(m);
        Field<double,Location::FACE> flux(m.n_faces(),"mass","kg/s",1);
        for (std::size_t f=0; f<m.n_faces(); ++f)
            flux(f)=0.0025*static_cast<double>(f+1);
        const std::string path="cfdx_naca_flux_restart_roundtrip.csv";
        cfdx::validation::naca_write_face_flux_csv(path,m,g,flux);
        const auto read=cfdx::validation::naca_read_face_flux_csv(path,m,g);
        EXPECT_TRUE(read.size() == m.n_faces());
        for (std::size_t f=0; f<m.n_faces(); ++f)
            EXPECT_NEAR(read[f],flux(f),1e-15);
        auto bad_geometry=g;
        bad_geometry.face_area_vectors[0].x+=1.0;
        EXPECT_THROW(cfdx::validation::naca_read_face_flux_csv(
            path,m,bad_geometry),std::invalid_argument);
        std::remove(path.c_str());
    });
    run_case("momentum_face_budget_separates_physical_and_bounded_operator", [] {
        const Mesh m = make_unit_cube();
        const auto g = cfdx::physics::build_fv_geometry(m);
        Field<double,Location::FACE> mass(m.n_faces(), "mass", "kg/s", 1);
        Field<double,Location::FACE> collocated(m.n_faces(), "Uface", "kg/s", 1);
        Field<double,Location::CELL> u(m.n_cells(), "u", "m/s", 1);
        Field<double,Location::CELL> gradp(m.n_cells(), "gradp", "N/m3", 1);
        Field<double,Location::CELL> body(m.n_cells(), "body", "N/m3", 1);
        mass.fill(0.0); collocated.fill(0.0);
        mass(0) = 1.0; collocated(0) = 0.5;
        u(0) = 2.0; gradp(0) = 1.0; body(0) = 0.25;
        const auto budget = cfdx::physics::diagnose_momentum_face_budget(
            m, g, mass, u, gradp, body, {0.0}, {},
            cfdx::physics::ConvectionScheme::UPWIND, 1.0, true, &collocated,
            nullptr, nullptr, nullptr, nullptr, true);
        EXPECT_TRUE(budget.raw_convection_face_force.size() == m.n_faces());
        EXPECT_TRUE(budget.raw_viscous_face_force.size() == m.n_faces());
        EXPECT_TRUE(budget.raw_pressure_cell_force.size() == m.n_cells());
        EXPECT_NEAR(budget.raw_pressure_cell_force[0], 1.0, 1e-12);
        EXPECT_NEAR(budget.raw_body_force_cell_force[0], -0.25, 1e-12);
        EXPECT_NEAR(budget.raw_temporal_cell_force[0], 0.0, 1e-12);
        const auto& b = budget.cells.at(0);
        EXPECT_NEAR(b.convection, 2.0, 1e-12);
        EXPECT_NEAR(b.viscous, 0.0, 1e-12);
        EXPECT_NEAR(b.pressure, 1.0, 1e-12);
        EXPECT_NEAR(b.body_force, -0.25, 1e-12);
        EXPECT_NEAR(b.mass_divergence, 1.0, 1e-12);
        EXPECT_NEAR(b.bounded_divergence, -2.0, 1e-12);
        EXPECT_NEAR(b.collocated_difference, 1.0, 1e-12);
        EXPECT_NEAR(b.physical_residual, 2.75, 1e-12);
        EXPECT_NEAR(b.bounded_operator_residual, 0.75, 1e-12);
    });
    for (const bool source_overflows : {true,false}) {
        run_case(source_overflows ? "momentum_face_budget_rejects_integrated_source_overflow"
                                 : "momentum_face_budget_rejects_scatter_overflow",
                 [source_overflows] {
            auto m = make_unit_cube();
            if (source_overflows) {
                for (std::size_t i = 0; i < m.n_points(); ++i)
                    m.points().set(i, 2.0*m.points().x(i), m.points().y(i), m.points().z(i));
            }
            const auto g = cfdx::physics::build_fv_geometry(m);
            Field<double,Location::FACE> mass(m.n_faces(), "mass", "kg/s", 1);
            Field<double,Location::CELL> u(m.n_cells(), "u", "m/s", 1);
            Field<double,Location::CELL> gradp(m.n_cells(), "gradp", "N/m3", 1);
            Field<double,Location::CELL> body(m.n_cells(), "body", "N/m3", 1);
            constexpr double large = std::numeric_limits<double>::max();
            mass.fill(0.0);
            u.fill(0.0);
            gradp.fill(source_overflows ? large : 0.0);
            body.fill(source_overflows ? large : 0.0);
            if (!source_overflows) {
                // Both inputs are finite and U=0, but the accumulated cell
                // mass divergence is unrepresentable even with bounding off.
                mass(0) = mass(1) = 0.75*large;
            }
            EXPECT_THROW_WITH(cfdx::physics::diagnose_momentum_face_budget(
                m, g, mass, u, gradp, body, {0.0}, {},
                cfdx::physics::ConvectionScheme::UPWIND, 1.0, false),
                std::invalid_argument, "nonfinite integrated");
        });
    }
    run_case("momentum_face_budget_two_cell_internal_flux_is_antisymmetric", [] {
        const Mesh m = make_two_cell_chain();
        // This minimal topology fixture has deliberately degenerate vertex
        // faces. Supply an explicit nondegenerate two-cell FVM geometry: the
        // diagnostic must use owner/neighbour signs, not a vertex fan.
        cfdx::physics::FvGeometry g;
        g.cell_centres = {{0,0,0},{1,0,0}};
        g.cell_volumes = {1.0,1.0};
        g.face_centres.resize(m.n_faces());
        g.face_area_vectors.resize(m.n_faces(), {1,0,0});
        g.face_patch.assign(m.n_faces(), m.boundary().n_patches());
        for (std::size_t f = 0; f < m.n_faces(); ++f) {
            const auto owner = m.ownership().owner(f);
            g.face_centres[f] = g.cell_centres[owner] + cfdx::core::Vec3{0.5,0,0};
        }
        Field<double,Location::FACE> mass(m.n_faces(), "mass", "kg/s", 1);
        Field<double,Location::CELL> u(m.n_cells(), "u", "m/s", 1);
        Field<double,Location::CELL> zero(m.n_cells(), "zero", "N/m3", 1);
        mass.fill(0.0); zero.fill(0.0);
        mass(1) = 3.0; u(0) = 2.0; u(1) = 4.0;
        const auto budget = cfdx::physics::diagnose_momentum_face_budget(
            m, g, mass, u, zero, zero, {0.0,0.0}, {},
            cfdx::physics::ConvectionScheme::UPWIND, 1.0, true,
            nullptr, nullptr, nullptr, nullptr, nullptr, true);
        EXPECT_NEAR(budget.raw_convection_face_force[1], 6.0, 1e-12);
        EXPECT_NEAR(budget.raw_viscous_face_force[1], 0.0, 1e-12);
        EXPECT_NEAR(budget.cells[0].convection, 6.0, 1e-12);
        EXPECT_NEAR(budget.cells[1].convection, -6.0, 1e-12);
        EXPECT_NEAR(budget.cells[0].mass_divergence, 3.0, 1e-12);
        EXPECT_NEAR(budget.cells[1].mass_divergence, -3.0, 1e-12);
        EXPECT_NEAR(budget.cells[0].bounded_operator_residual, 0.0, 1e-12);
        EXPECT_NEAR(budget.cells[1].bounded_operator_residual, 6.0, 1e-12);
    });
    run_case("uniform_closed_flux_has_zero_local_and_global_balance", [] {
        const Mesh m = make_unit_cube();
        Field<double,Location::FACE> phi(m.n_faces(),"phi","m3/s",1);
        phi.fill(0.0);
        const auto d = audit_face_flux_conservation(m, phi);
        EXPECT_NEAR(d.global_boundary_flux, 0.0, 1e-15);
        EXPECT_NEAR(d.max_local_imbalance, 0.0, 1e-15);
        EXPECT_NEAR(d.l2_local_imbalance, 0.0, 1e-15);
        EXPECT_NEAR(d.global_cell_balance, 0.0, 1e-15);
        EXPECT_TRUE(d.worst_cell == 0);
        EXPECT_TRUE(d.boundary_faces == 6);
    });

    run_case("internal_face_is_accounted_once", [] {
        const Mesh m = make_two_cell_chain();
        Field<double,Location::FACE> phi(m.n_faces(),"phi","m3/s",1);
        phi.fill(0.0);
        phi(1) = 2.5;
        const auto d = audit_face_flux_conservation(m, phi);
        EXPECT_NEAR(d.l1_local_imbalance, 5.0, 1e-15);
        EXPECT_NEAR(d.global_boundary_flux, 0.0, 1e-15);
        EXPECT_NEAR(d.global_cell_balance, 0.0, 1e-15);
        EXPECT_TRUE(d.worst_cell_imbalance > 0.0);
    });

    run_case("nonzero_boundary_flux_matches_global_cell_balance", [] {
        const Mesh m = make_unit_cube();
        Field<double,Location::FACE> phi(m.n_faces(),"phi","m3/s",1);
        phi.fill(0.0);
        phi(0) = 3.0;
        const auto d = audit_face_flux_conservation(m, phi);
        EXPECT_NEAR(d.global_boundary_flux, 3.0, 1e-15);
        EXPECT_NEAR(d.global_cell_balance, 3.0, 1e-15);
    });

    run_case("mass_normalization_never_certifies_an_overflowed_boundary_scale", [] {
        const auto mesh = make_unit_cube();
        Field<double,Location::FACE> flux(mesh.n_faces());
        flux.fill(0.0);
        // Same owner in face order: signed balance is F/2, L1 boundary
        // is 5F/2, and the mathematical normalized defect is 1/5.
        flux(0) = 1e100;
        flux(1) = -1e100;
        flux(2) = 5e99;
        const auto ordinary = audit_face_flux_conservation(mesh, flux);
        EXPECT_NEAR(normalized_mass_balance(ordinary), 0.2, 1e-15);

        flux(0) = 1e308;
        flux(1) = -1e308;
        flux(2) = 5e307;
        const auto overflowed = audit_face_flux_conservation(mesh, flux);
        EXPECT_TRUE(overflowed.nonfinite_faces == 0);
        EXPECT_TRUE(overflowed.l1_local_imbalance == 5e307);
        EXPECT_TRUE(std::isinf(overflowed.global_abs_boundary_flux));
        EXPECT_TRUE(std::isinf(normalized_mass_balance(overflowed)));

        flux.fill(0.0);
        flux(0) = std::numeric_limits<double>::quiet_NaN();
        const auto missing = audit_face_flux_conservation(mesh, flux);
        EXPECT_TRUE(missing.nonfinite_faces == 1);
        EXPECT_TRUE(std::isinf(normalized_mass_balance(missing)));
        flux(0) = 0.0;
        EXPECT_TRUE(normalized_mass_balance(audit_face_flux_conservation(mesh, flux)) == 0.0);
    });

    run_case("boundedness_detects_overshoot_without_tolerance_inflation", [] {
        const auto d = audit_boundedness({0.0, 0.25, 0.75, 1.0}, 0.0, 1.0);
        EXPECT_TRUE(d.bounded());
        EXPECT_NEAR(d.minimum, 0.0, 1e-15);
        EXPECT_NEAR(d.maximum, 1.0, 1e-15);

        const auto b = audit_boundedness({0.0, 0.25, 1.0001, -0.01}, 0.0, 1.0);
        EXPECT_TRUE(!b.bounded());
        EXPECT_TRUE(b.above_upper == 1);
        EXPECT_TRUE(b.below_lower == 1);
        EXPECT_TRUE(b.maximum_violation > 0.0);
        EXPECT_TRUE(b.minimum_violation > 0.0);
    });

    run_case("cell_field_boundedness_uses_native_field_storage", [] {
        Field<double,Location::CELL> k(3,"k","m2/s2",1);
        k(0)=1e-12; k(1)=0.2; k(2)=2.0;
        EXPECT_TRUE(audit_positive_field(k).bounded());
        k(1)=-1e-8;
        EXPECT_TRUE(!audit_positive_field(k).bounded());
    });

    run_case("positive_fields_reject_negative_and_nonfinite_values", [] {
        EXPECT_TRUE(audit_positive_field({1e-12, 0.1, 10.0}).bounded());
        const auto bad = audit_positive_field({0.1, -1e-8, 1.0});
        EXPECT_TRUE(!bad.bounded());
        EXPECT_TRUE(bad.below_lower == 1);
        const auto nan = audit_positive_field({1.0, std::numeric_limits<double>::quiet_NaN()});
        EXPECT_TRUE(!nan.bounded());
        EXPECT_TRUE(nan.nonfinite == 1);
    });

    run_case("generic_cell_balance_is_reusable_for_any_conserved_quantity", [] {
        const std::vector<double> face_balance{2.0, -1.0, -1.0};
        const std::vector<double> source_integral{-2.0, 0.5, 0.5};
        // Each cell must close independently: 2-2=0, -1+0.5-(-0.5)=0,
        // and -1+0.5-(-0.5)=0.
        const std::vector<double> accumulation{0.0, -0.5, -0.5};
        const auto r = audit_cell_balance(face_balance, source_integral, &accumulation);
        EXPECT_TRUE(r.finite());
        EXPECT_TRUE(r.closed(1e-15));
        EXPECT_NEAR(r.residual, 0.0, 1e-15);
        EXPECT_NEAR(r.l1_cell_residual, 0.0, 1e-15);
        EXPECT_NEAR(r.l2_cell_residual, 0.0, 1e-15);
        EXPECT_NEAR(r.max_cell_residual, 0.0, 1e-15);
    });

    run_case("generic_cell_balance_detects_nonfinite_component", [] {
        const double nan = std::numeric_limits<double>::quiet_NaN();
        const std::vector<double> face_balance{1.0, nan};
        const std::vector<double> source_integral{-1.0, 0.0};
        const auto r = audit_cell_balance(face_balance, source_integral);
        EXPECT_TRUE(!r.finite());
        EXPECT_TRUE(r.nonfinite_balance == 1);
    });

    run_case("generic_mesh_balance_reuses_independent_face_reconstruction", [] {
        const Mesh m = make_unit_cube();
        Field<double,Location::FACE> flux(m.n_faces(),"flux","kg/s",1);
        Field<double,Location::CELL> source(m.n_cells(),"source","kg/s",1);
        flux.fill(0.0);
        source.fill(0.0);
        flux(0) = 2.0;
        source(0) = -2.0;
        const auto r = audit_cell_balance(m, flux, source);
        EXPECT_TRUE(r.closed(1e-15));
        EXPECT_NEAR(r.normalized_residual, 0.0, 1e-15);
    });

    run_case("integrated_balance_is_independent_of_linear_residual", [] {
        const Mesh m = make_unit_cube();
        Field<double,Location::FACE> flux(m.n_faces(),"flux","u",1);
        Field<double,Location::CELL> source(m.n_cells(),"source","u/V",1);
        flux.fill(0.0); source.fill(0.0);
        flux(0) = 2.0;
        source(0) = -2.0;
        const std::vector<double> volumes{1.0};
        const auto r = audit_integrated_balance(m, flux, source, volumes);
        EXPECT_NEAR(r.residual, 0.0, 1e-15);
        EXPECT_NEAR(r.normalized_residual, 0.0, 1e-15);
        EXPECT_TRUE(r.worst_cell == 0);
    });

    run_case("nonlinear_face_certificate_rejects_local_cancellation_of_global_residual", [] {
        const Mesh m = make_two_cell_chain();
        Field<double, Location::FACE> flux(m.n_faces(), "flux", "N", 1);
        Field<double, Location::CELL> source(m.n_cells(), "source", "N/m3", 1);
        flux.fill(0.0);
        source.fill(0.0);
        flux(1) = 3.0;  // +3 in owner, -3 in neighbour, GLOBAL zero
        const std::vector<double> volume{0.5, 0.5};
        const auto balance = audit_integrated_balance(m, flux, source, volume);
        const auto physical = cfdx::physics::certify_nonlinear_face_residual(
            balance, flux, source, volume);
        EXPECT_NEAR(balance.residual, 0.0, 1e-15);
        EXPECT_NEAR(balance.normalized_residual, 0.0, 1e-15);
        EXPECT_NEAR(physical.local_linf, 3.0, 1e-14);
        EXPECT_NEAR(physical.local_relative, 1.0, 1e-14);
        EXPECT_TRUE(physical.finite);
    });

    run_case("nonlinear_face_certificate_closes_backward_euler_momentum_acceleration", [] {
        const Mesh m = make_unit_cube();
        Field<double, Location::FACE> flux(m.n_faces(), "flux", "N", 1);
        Field<double, Location::CELL> source(m.n_cells(), "source", "N/m3", 1);
        Field<double, Location::CELL> acc(m.n_cells(), "negative_dt", "N", 1);
        const std::vector<double> volume{1.0};
        flux.fill(0.0);
        source(0) = -4.0;
        acc(0) = cfdx::physics::momentum_audit_negative_accumulation(
            3.0, 1.0, 1.0, 2.0, 1.0, 1.0, 0.0, false);
        EXPECT_NEAR(acc(0), -4.0, 1e-14);
        const auto balanced = audit_integrated_balance(m, flux, source, volume, &acc);
        const auto cert = cfdx::physics::certify_nonlinear_face_residual(
            balanced, flux, source, volume, &acc);
        EXPECT_NEAR(cert.local_linf, 0.0, 1e-14);
        EXPECT_NEAR(cert.local_relative, 0.0, 1e-14);
        const auto missing_time = audit_integrated_balance(m, flux, source, volume);
        EXPECT_NEAR(missing_time.max_cell_residual, 4.0, 1e-14);
    });

    run_case("nonlinear_face_certificate_closes_variable_step_bdf2_acceleration", [] {
        // dt=2, previous dt=1: w=2, a0=9, a1=4, denom=5, b=6.
        // dU/dt=(5*4-9*2+4*1)/6 = 1.
        const double accumulation = cfdx::physics::momentum_audit_negative_accumulation(
            4.0, 2.0, 1.0, 3.0, 2.0, 2.0, 1.0, true);
        EXPECT_NEAR(accumulation, -6.0, 1e-14);
        EXPECT_THROW((void)cfdx::physics::momentum_audit_negative_accumulation(
            4.0, 2.0, 1.0, 3.0, 2.0, 2.0, 0.0, true), std::invalid_argument);
    });

    run_case("independent_face_convergence_gate_keeps_original_tolerance", [] {
        using cfdx::physics::independent_momentum_face_residual_gate;
        EXPECT_TRUE(independent_momentum_face_residual_gate(
            {0.0, 1e-9, 1e-8}, 1e-8));
        EXPECT_TRUE(!independent_momentum_face_residual_gate(
            {0.0, 1e-9, 1.000001e-8}, 1e-8));
        EXPECT_TRUE(!independent_momentum_face_residual_gate(
            {0.0, -1e-12, 0.0}, 1e-8));
        EXPECT_TRUE(!independent_momentum_face_residual_gate(
            {0.0, std::numeric_limits<double>::quiet_NaN(), 0.0}, 1e-8));
        EXPECT_THROW((void)independent_momentum_face_residual_gate(
            {0.0, 0.0, 0.0}, 0.0), std::invalid_argument);
    });

    run_case("boundedness_reports_worst_cell_without_clipping", [] {
        Field<double,Location::CELL> phi(4,"phi","1",1);
        phi(0)=0.0; phi(1)=1.0; phi(2)=1.25; phi(3)=-0.2;
        const auto r = audit_boundedness(phi,0.0,1.0);
        EXPECT_TRUE(!r.bounded());
        EXPECT_TRUE(r.above_upper == 1);
        EXPECT_TRUE(r.below_lower == 1);
        EXPECT_TRUE(r.worst_cell == 2 || r.worst_cell == 3);
        EXPECT_TRUE(r.worst_violation > 0.0);
    });


    run_case("independent_face_assembly_accepts_internal_antisymmetry_and_boundary_zero", [] {
        const Mesh m = make_two_cell_chain();
        std::vector<double> owner(m.n_faces(), 0.0);
        std::vector<double> neighbour(m.n_faces(), 0.0);
        owner[1] = 2.5;
        neighbour[1] = -2.5;

        const auto d = audit_face_assembly(m, owner, neighbour);
        EXPECT_TRUE(d.finite());
        EXPECT_TRUE(d.antisymmetric());
        EXPECT_TRUE(d.internal_faces == 1);
        EXPECT_TRUE(d.boundary_faces == m.n_faces() - 1);
        EXPECT_TRUE(d.mismatched_faces == 0);
        EXPECT_NEAR(d.max_abs_mismatch, 0.0, 1e-15);
    });

    run_case("independent_face_assembly_reports_internal_sign_mismatch_and_face_id", [] {
        const Mesh m = make_two_cell_chain();
        std::vector<double> owner(m.n_faces(), 0.0);
        std::vector<double> neighbour(m.n_faces(), 0.0);
        owner[1] = 2.5;
        neighbour[1] = -2.4;

        const auto d = audit_face_assembly(m, owner, neighbour);
        EXPECT_TRUE(!d.antisymmetric());
        EXPECT_TRUE(d.mismatched_faces == 1);
        EXPECT_TRUE(d.worst_face == 1);
        EXPECT_NEAR(d.max_abs_mismatch, 0.1, 1e-14);
    });

    run_case("independent_face_assembly_rejects_nonzero_boundary_neighbour_contribution", [] {
        const Mesh m = make_unit_cube();
        std::vector<double> owner(m.n_faces(), 0.0);
        std::vector<double> neighbour(m.n_faces(), 0.0);
        owner[3] = 4.0;
        neighbour[3] = 1e-6;

        const auto d = audit_face_assembly(m, owner, neighbour);
        EXPECT_TRUE(!d.antisymmetric());
        EXPECT_TRUE(d.mismatched_faces == 1);
        EXPECT_TRUE(d.worst_face == 3);
        EXPECT_NEAR(d.max_abs_mismatch, 1e-6, 1e-15);
    });

    run_case("independent_face_assembly_marks_nonfinite_contributions", [] {
        const Mesh m = make_unit_cube();
        std::vector<double> owner(m.n_faces(), 0.0);
        std::vector<double> neighbour(m.n_faces(), 0.0);
        owner[2] = std::numeric_limits<double>::quiet_NaN();

        const auto d = audit_face_assembly(m, owner, neighbour);
        EXPECT_TRUE(!d.finite());
        EXPECT_TRUE(!d.antisymmetric());
        EXPECT_TRUE(d.nonfinite_faces == 1);
    });

    run_case("raw_face_power_oracle_matches_independent_cell_scatter", [] {
        const Mesh mesh = make_two_cell_chain();
        Field<double,Location::CELL> velocity(2,"U","m/s",3);
        velocity(0,0)=1.0; velocity(0,1)=-0.5; velocity(0,2)=2.0;
        velocity(1,0)=-0.25; velocity(1,1)=1.5; velocity(1,2)=0.75;

        using V = cfdx::physics::MomentumVector3;
        cfdx::physics::MomentumRawFacePowerInput input;
        input.convection_face_forces.resize(mesh.n_faces());
        input.viscous_face_forces.resize(mesh.n_faces());
        input.transpose_viscous_face_forces.resize(mesh.n_faces());
        for (std::size_t f=0; f<mesh.n_faces(); ++f) {
            const double q=static_cast<double>(f+1);
            input.convection_face_forces[f]={0.1*q,-0.2*q,0.05*q};
            input.viscous_face_forces[f]={-0.03*q,0.04*q,0.02*q};
            input.transpose_viscous_face_forces[f]={0.01*q,0.015*q,-0.025*q};
        }
        input.pressure_cell_forces={{0.7,-0.2,0.1},{-0.3,0.6,0.2}};
        input.body_force_cell_forces={{0.1,0.2,-0.4},{0.5,-0.1,0.3}};
        input.temporal_cell_forces={{-0.2,0.1,0.05},{0.15,-0.25,0.4}};

        const auto power=cfdx::physics::evaluate_momentum_raw_face_power(mesh,velocity,input);
        EXPECT_TRUE(std::isfinite(power.physical_residual));

        // Independent cell-scatter route for each face contribution. The
        // raw-face API intentionally exposes aggregate face work, not a
        // separate internal/boundary decomposition.
        const auto scattered_face_work=[&](const std::vector<V>& face_forces) {
            std::vector<V> force(2,V{0.0,0.0,0.0});
            for (std::size_t f=0; f<mesh.n_faces(); ++f) {
                const auto owner=mesh.ownership().owner(f);
                const auto neighbour=mesh.ownership().neighbour(f);
                for (std::size_t d=0; d<3; ++d) {
                    force[owner][d]+=face_forces[f][d];
                    if (neighbour>=0)
                        force[static_cast<std::size_t>(neighbour)][d]-=face_forces[f][d];
                }
            }
            double work=0.0;
            for (std::size_t cell=0; cell<2; ++cell)
                for (std::size_t d=0; d<3; ++d)
                    work+=velocity(cell,d)*force[cell][d];
            return work;
        };
        EXPECT_NEAR(power.convection,
                    scattered_face_work(input.convection_face_forces),1e-14);
        EXPECT_NEAR(power.viscous,
                    scattered_face_work(input.viscous_face_forces),1e-14);
        EXPECT_NEAR(power.transpose_viscous,
                    scattered_face_work(input.transpose_viscous_face_forces),1e-14);

        // Check each cell source separately to exclude cancellation between channels.
        const auto independent_source_work = [&](const std::vector<V>& cell_forces) {
            double work=0.0;
            for (std::size_t cell=0; cell<2; ++cell)
                for (std::size_t d=0; d<3; ++d)
                    work+=velocity(cell,d)*cell_forces[cell][d];
            return work;
        };
        EXPECT_NEAR(power.pressure,
                    independent_source_work(input.pressure_cell_forces),1e-14);
        EXPECT_NEAR(power.body_force,
                    independent_source_work(input.body_force_cell_forces),1e-14);
        EXPECT_NEAR(power.temporal,
                    independent_source_work(input.temporal_cell_forces),1e-14);

        // Independent cell-scatter route: assemble signed forces per cell,
        // then pair with cell velocity. This is intentionally separate from
        // the oracle's (U_owner-U_neighbour).F face-jump evaluation.
        std::vector<V> cell_force(2,V{0.0,0.0,0.0});
        const auto scatter=[&](const std::vector<V>& face_forces) {
            for (std::size_t f=0; f<mesh.n_faces(); ++f) {
                const auto owner=mesh.ownership().owner(f);
                const auto neighbour=mesh.ownership().neighbour(f);
                for (std::size_t d=0; d<3; ++d) {
                    cell_force[owner][d]+=face_forces[f][d];
                    if (neighbour>=0)
                        cell_force[static_cast<std::size_t>(neighbour)][d]-=face_forces[f][d];
                }
            }
        };
        scatter(input.convection_face_forces);
        scatter(input.viscous_face_forces);
        scatter(input.transpose_viscous_face_forces);
        for (std::size_t cell=0; cell<2; ++cell)
            for (std::size_t d=0; d<3; ++d)
                cell_force[cell][d]+=input.pressure_cell_forces[cell][d]
                    +input.body_force_cell_forces[cell][d]
                    +input.temporal_cell_forces[cell][d];
        double scattered_work=0.0;
        for (std::size_t cell=0; cell<2; ++cell)
            for (std::size_t d=0; d<3; ++d)
                scattered_work+=velocity(cell,d)*cell_force[cell][d];
        EXPECT_NEAR(power.physical_residual,scattered_work,2e-14);

        // Reversing an internal face orientation and its force must preserve work.
        Mesh reversed=mesh;
        reversed.ownership().set_owner(1,1);
        reversed.ownership().set_neighbour(1,0);
        auto reversed_input=input;
        for (auto* forces : {&reversed_input.convection_face_forces,
                             &reversed_input.viscous_face_forces,
                             &reversed_input.transpose_viscous_face_forces})
            for (double& value : (*forces)[1]) value=-value;
        const auto reversed_power=cfdx::physics::evaluate_momentum_raw_face_power(
            reversed,velocity,reversed_input);
        EXPECT_NEAR(reversed_power.physical_residual,power.physical_residual,2e-14);
    });

    run_case("raw_face_power_oracle_matches_independent_cell_scatter_per_operator", [] {
        const Mesh mesh=make_two_cell_chain();
        Field<double,Location::CELL> velocity(2,"U","m/s",3);
        velocity(0,0)=1.0; velocity(0,1)=-0.5; velocity(0,2)=2.0;
        velocity(1,0)=-0.25; velocity(1,1)=1.5; velocity(1,2)=0.75;
        using V=cfdx::physics::MomentumVector3;
        cfdx::physics::MomentumRawFacePowerInput input;
        input.convection_face_forces.resize(mesh.n_faces());
        input.viscous_face_forces.resize(mesh.n_faces());
        input.transpose_viscous_face_forces.resize(mesh.n_faces());
        for(std::size_t f=0;f<mesh.n_faces();++f) {
            const double q=static_cast<double>(f+1);
            input.convection_face_forces[f]={0.1*q,-0.2*q,0.05*q};
            input.viscous_face_forces[f]={-0.03*q,0.04*q,0.02*q};
            input.transpose_viscous_face_forces[f]={0.01*q,0.015*q,-0.025*q};
        }
        input.pressure_cell_forces={{0.7,-0.2,0.1},{-0.3,0.6,0.2}};
        input.body_force_cell_forces={{0.1,0.2,-0.4},{0.5,-0.1,0.3}};
        input.temporal_cell_forces={{-0.2,0.1,0.05},{0.15,-0.25,0.4}};
        const auto power=cfdx::physics::evaluate_momentum_raw_face_power(mesh,velocity,input);
        EXPECT_TRUE(std::isfinite(power.physical_residual));
        EXPECT_TRUE(std::abs(power.convection_internal)>0.0);
        EXPECT_TRUE(std::abs(power.convection_boundary)>0.0);
        EXPECT_TRUE(std::abs(power.viscous_internal)>0.0);
        EXPECT_TRUE(std::abs(power.viscous_boundary)>0.0);
        EXPECT_TRUE(std::abs(power.transpose_viscous_internal)>0.0);
        EXPECT_TRUE(std::abs(power.transpose_viscous_boundary)>0.0);
        EXPECT_NEAR(power.convection,power.convection_internal+power.convection_boundary,1e-14);
        EXPECT_NEAR(power.viscous,power.viscous_internal+power.viscous_boundary,1e-14);
        EXPECT_NEAR(power.transpose_viscous,
                    power.transpose_viscous_internal+power.transpose_viscous_boundary,1e-14);

        // Independent scatter route, checked per channel to prevent cancellation.
        const auto scatter_work=[&](const std::vector<V>& face_forces,
                                    const std::vector<V>& source_forces) {
            std::vector<V> cell_force(2,V{0.0,0.0,0.0});
            for(std::size_t f=0;f<mesh.n_faces();++f) {
                const auto owner=mesh.ownership().owner(f);
                const auto neighbour=mesh.ownership().neighbour(f);
                for(std::size_t d=0;d<3;++d) {
                    cell_force[owner][d]+=face_forces[f][d];
                    if(neighbour>=0)
                        cell_force[static_cast<std::size_t>(neighbour)][d]-=face_forces[f][d];
                }
            }
            for(std::size_t cell=0;cell<2;++cell)
                for(std::size_t d=0;d<3;++d)
                    cell_force[cell][d]+=source_forces[cell][d];
            double work=0.0;
            for(std::size_t cell=0;cell<2;++cell)
                for(std::size_t d=0;d<3;++d)
                    work+=velocity(cell,d)*cell_force[cell][d];
            return work;
        };
        const std::vector<V> zero_faces(mesh.n_faces(),V{0.0,0.0,0.0});
        const std::vector<V> zero_sources(2,V{0.0,0.0,0.0});
        EXPECT_NEAR(power.convection,scatter_work(input.convection_face_forces,zero_sources),2e-14);
        EXPECT_NEAR(power.viscous,scatter_work(input.viscous_face_forces,zero_sources),2e-14);
        EXPECT_NEAR(power.transpose_viscous,
                    scatter_work(input.transpose_viscous_face_forces,zero_sources),2e-14);
        EXPECT_NEAR(power.pressure,scatter_work(zero_faces,input.pressure_cell_forces),2e-14);
        EXPECT_NEAR(power.body_force,scatter_work(zero_faces,input.body_force_cell_forces),2e-14);
        EXPECT_NEAR(power.temporal,scatter_work(zero_faces,input.temporal_cell_forces),2e-14);
        EXPECT_NEAR(power.physical_residual,power.convection+power.viscous+
                    power.transpose_viscous+power.pressure+power.body_force+power.temporal,2e-14);

        // Face orientation reversal plus force reversal must preserve work.
        Mesh reversed=mesh;
        reversed.ownership().set_owner(1,1);
        reversed.ownership().set_neighbour(1,0);
        auto reversed_input=input;
        for(auto* forces : {&reversed_input.convection_face_forces,
                            &reversed_input.viscous_face_forces,
                            &reversed_input.transpose_viscous_face_forces})
            for(double& value:(*forces)[1]) value=-value;
        const auto reversed_power=cfdx::physics::evaluate_momentum_raw_face_power(
            reversed,velocity,reversed_input);
        EXPECT_NEAR(reversed_power.physical_residual,power.physical_residual,2e-14);
    });

    run_case("raw_face_power_oracle_rejects_bad_topology_shape_and_nonfinite_data", [] {
        const Mesh mesh=make_two_cell_chain();
        Field<double,Location::CELL> velocity(2,"U","m/s",3);
        velocity(0,0)=1.0; velocity(0,1)=0.0; velocity(0,2)=0.0;
        velocity(1,0)=0.0; velocity(1,1)=1.0; velocity(1,2)=0.0;
        cfdx::physics::MomentumRawFacePowerInput input;
        input.convection_face_forces.resize(mesh.n_faces(),{1.0,0.0,0.0});
        input.viscous_face_forces.resize(mesh.n_faces(),{0.0,0.0,0.0});
        input.transpose_viscous_face_forces.resize(mesh.n_faces(),{0.0,0.0,0.0});
        input.pressure_cell_forces.resize(2,{0.0,0.0,0.0});
        input.body_force_cell_forces.resize(2,{0.0,0.0,0.0});
        input.temporal_cell_forces.resize(2,{0.0,0.0,0.0});
        Mesh bad_neighbour=mesh;
        bad_neighbour.ownership().set_neighbour(1,99);
        EXPECT_THROW(cfdx::physics::evaluate_momentum_raw_face_power(
            bad_neighbour,velocity,input),std::invalid_argument);
        Mesh bad_sentinel=mesh;
        bad_sentinel.ownership().set_neighbour(0,-2);
        EXPECT_THROW(cfdx::physics::evaluate_momentum_raw_face_power(
            bad_sentinel,velocity,input),std::invalid_argument);
        auto bad_shape=input;
        bad_shape.viscous_face_forces.pop_back();
        EXPECT_THROW(cfdx::physics::evaluate_momentum_raw_face_power(
            mesh,velocity,bad_shape),std::invalid_argument);
        auto bad_force=input;
        bad_force.convection_face_forces[0][0]=std::numeric_limits<double>::quiet_NaN();
        EXPECT_THROW(cfdx::physics::evaluate_momentum_raw_face_power(
            mesh,velocity,bad_force),std::invalid_argument);
        auto overflow=input;
        overflow.body_force_cell_forces[0][0]=std::numeric_limits<double>::max();
        velocity(0,0)=2.0;
        EXPECT_THROW(cfdx::physics::evaluate_momentum_raw_face_power(
            mesh,velocity,overflow),std::invalid_argument);
    });

    run_case("raw_face_positive_graph_diffusion_has_nonnegative_work", [] {
        const Mesh mesh=make_two_cell_chain();
        Field<double,Location::CELL> velocity(2,"U","m/s",3);
        velocity(0,0)=1.0; velocity(0,1)=-0.5; velocity(0,2)=2.0;
        velocity(1,0)=-0.25; velocity(1,1)=1.5; velocity(1,2)=0.75;
        cfdx::physics::MomentumRawFacePowerInput input;
        input.convection_face_forces.resize(mesh.n_faces(),{0.0,0.0,0.0});
        input.viscous_face_forces.resize(mesh.n_faces());
        input.transpose_viscous_face_forces.resize(mesh.n_faces(),{0.0,0.0,0.0});
        input.pressure_cell_forces.resize(2,{0.0,0.0,0.0});
        input.body_force_cell_forces.resize(2,{0.0,0.0,0.0});
        input.temporal_cell_forces.resize(2,{0.0,0.0,0.0});
        double expected_internal=0.0;
        double expected_boundary=0.0;
        for(std::size_t f=0;f<mesh.n_faces();++f) {
            const std::size_t owner=mesh.ownership().owner(f);
            const auto neighbour=mesh.ownership().neighbour(f);
            const double conductance=0.25+0.1*static_cast<double>(f+1);
            for(std::size_t d=0;d<3;++d) {
                const double jump=neighbour>=0
                    ? velocity(owner,d)-velocity(static_cast<std::size_t>(neighbour),d)
                    : velocity(owner,d); // homogeneous Dirichlet boundary value
                input.viscous_face_forces[f][d]=conductance*jump;
                if(neighbour>=0) expected_internal+=conductance*jump*jump;
                else expected_boundary+=conductance*jump*jump;
            }
        }
        const auto power=cfdx::physics::evaluate_momentum_raw_face_power(mesh,velocity,input);
        EXPECT_TRUE(power.viscous_internal>=0.0);
        EXPECT_TRUE(power.viscous_boundary>=0.0);
        EXPECT_TRUE(power.viscous>0.0);
        EXPECT_NEAR(power.viscous_internal,expected_internal,2e-14);
        EXPECT_NEAR(power.viscous_boundary,expected_boundary,2e-14);
        EXPECT_NEAR(power.viscous,expected_internal+expected_boundary,2e-14);
    });

    run_case("production_raw_force_capture_reconciles_vector_face_and_cell_power", [] {
        const Mesh mesh = make_two_cell_chain();
        cfdx::physics::FvGeometry geometry;
        geometry.cell_centres = {{0,0,0},{1,0,0}};
        geometry.cell_volumes = {1.0,1.0};
        geometry.face_centres.resize(mesh.n_faces());
        geometry.face_area_vectors.resize(mesh.n_faces(), {1,0,0});
        geometry.face_patch.assign(mesh.n_faces(), mesh.boundary().n_patches());
        for (std::size_t face=0; face<mesh.n_faces(); ++face) {
            const auto owner=mesh.ownership().owner(face);
            geometry.face_centres[face] =
                geometry.cell_centres[owner] + cfdx::core::Vec3{0.5,0,0};
        }
        Field<double,Location::CELL> velocity(mesh.n_cells(),"U","m/s",3);
        velocity(0,0)=1.0; velocity(0,1)=-0.5; velocity(0,2)=2.0;
        velocity(1,0)=-0.25; velocity(1,1)=1.5; velocity(1,2)=0.75;
        Field<double,Location::FACE> mass(mesh.n_faces(),"mass","kg/s",1);
        mass.fill(0.0);
        mass(0)=0.2;
        mass(1)=0.5;
        std::array<cfdx::physics::MomentumFaceBudget,3> budgets;
        for (std::size_t d=0; d<3; ++d) {
            Field<double,Location::CELL> component(mesh.n_cells(),"u","m/s",1);
            Field<double,Location::CELL> pressure(mesh.n_cells(),"gradp","N/m3",1);
            Field<double,Location::CELL> body(mesh.n_cells(),"body","N/m3",1);
            for (std::size_t cell=0; cell<mesh.n_cells(); ++cell) {
                component(cell)=velocity(cell,d);
                pressure(cell)=0.1*(1.0+static_cast<double>(cell+d));
                body(cell)=0.03*(1.0+static_cast<double>(2*cell+d));
            }
            budgets[d]=cfdx::physics::diagnose_momentum_face_budget(
                mesh,geometry,mass,component,pressure,body,{0.0,0.0},{},
                cfdx::physics::ConvectionScheme::UPWIND,1.0,false,
                nullptr,nullptr,nullptr,nullptr,nullptr,true);
        }
        const std::array<const cfdx::physics::MomentumFaceBudget*,3> ptrs{
            &budgets[0],&budgets[1],&budgets[2]};
        const auto raw_input=cfdx::physics::make_momentum_raw_face_power_input(
            ptrs,mesh.n_faces(),mesh.n_cells());
        const auto raw=cfdx::physics::evaluate_momentum_raw_face_power(
            mesh,velocity,raw_input);
        const auto scattered=cfdx::physics::aggregate_momentum_vector_power(
            ptrs,velocity);
        const auto close=[](double a,double b) {
            const double scale=std::max(std::abs(a),std::abs(b));
            return std::abs(a-b) <=
                512.0*std::numeric_limits<double>::epsilon()*std::max(scale,1e-300);
        };
        EXPECT_TRUE(close(raw.convection,scattered.total.convection));
        EXPECT_TRUE(close(raw.viscous,scattered.total.viscous));
        EXPECT_TRUE(close(raw.transpose_viscous,scattered.total.transpose_viscous));
        EXPECT_TRUE(close(raw.pressure,scattered.total.pressure));
        EXPECT_TRUE(close(raw.body_force,scattered.total.body_force));
        EXPECT_TRUE(close(raw.temporal,scattered.total.temporal));
        EXPECT_TRUE(close(raw.physical_residual,scattered.total.physical_residual));
    });

    run_case("vector_momentum_power_aggregates_integrated_component_budgets", [] {
        using cfdx::physics::MomentumFaceBudget;
        std::array<MomentumFaceBudget, 3> storage;
        const std::array<const MomentumFaceBudget*, 3> budgets{
            &storage[0], &storage[1], &storage[2]};
        for (auto& budget : storage) {
            budget.cells.resize(2);
            budget.matrix_closure_checked = true;
        }

        // Cell 0: all physical momentum terms are nonzero across components.
        auto& x = storage[0].cells[0];
        x.convection = 1.0; x.viscous = 2.0; x.transpose_viscous = 3.0;
        x.pressure = 4.0; x.body_force = 5.0; x.temporal = 6.0;
        x.physical_residual = 21.0; x.bounded_divergence = -7.0;
        x.bounded_operator_residual = 14.0;
        auto& y = storage[1].cells[0];
        y.convection = 2.0; y.viscous = 0.0; y.transpose_viscous = -1.0;
        y.pressure = 1.0; y.body_force = -2.0; y.temporal = 0.0;
        y.physical_residual = 0.0; y.bounded_divergence = 4.0;
        y.bounded_operator_residual = 4.0;
        auto& z = storage[2].cells[0];
        z.convection = -1.0; z.viscous = 1.0; z.transpose_viscous = 0.0;
        z.pressure = 2.0; z.body_force = 1.0; z.temporal = -1.0;
        z.physical_residual = 2.0; z.bounded_divergence = -0.5;
        z.bounded_operator_residual = 1.5;
        for (std::size_t d = 0; d < 3; ++d) {
            storage[d].matrix_closure_linf = static_cast<double>(d + 1);
            storage[d].matrix_closure_relative_linf = 0.1 * static_cast<double>(d + 1);
        }

        Field<double, Location::CELL> velocity(2, "U", "m/s", 3);
        velocity(0,0) = 2.0; velocity(0,1) = 3.0; velocity(0,2) = 4.0;
        velocity(1,0) = 0.0; velocity(1,1) = 0.0; velocity(1,2) = 0.0;

        const auto power = cfdx::physics::aggregate_momentum_vector_power(budgets, velocity);
        EXPECT_NEAR(power.total.convection, 4.0, 1e-14);
        EXPECT_NEAR(power.total.viscous, 8.0, 1e-14);
        EXPECT_NEAR(power.total.transpose_viscous, 3.0, 1e-14);
        EXPECT_NEAR(power.total.pressure, 19.0, 1e-14);
        EXPECT_NEAR(power.total.body_force, 8.0, 1e-14);
        EXPECT_NEAR(power.total.temporal, 8.0, 1e-14);
        EXPECT_NEAR(power.total.physical_residual, 50.0, 1e-14);
        EXPECT_NEAR(power.total.bounded_divergence, -4.0, 1e-14);
        EXPECT_NEAR(power.total.bounded_operator_residual, 46.0, 1e-14);
        EXPECT_TRUE(power.matrix_closure_checked[0] &&
                    power.matrix_closure_checked[1] &&
                    power.matrix_closure_checked[2]);
        EXPECT_NEAR(power.matrix_closure_linf[2], 3.0, 0.0);
        EXPECT_NEAR(power.matrix_closure_relative_linf[1], 0.2, 1e-15);

        // Stored residuals must agree with the signed term decomposition.
        storage[0].cells[0].physical_residual += 1.0;
        EXPECT_THROW(cfdx::physics::aggregate_momentum_vector_power(budgets, velocity),
                     std::invalid_argument);
        storage[0].cells[0].physical_residual -= 1.0;
        storage[0].cells[0].bounded_operator_residual += 1.0;
        EXPECT_THROW(cfdx::physics::aggregate_momentum_vector_power(budgets, velocity),
                     std::invalid_argument);
        storage[0].cells[0].bounded_operator_residual -= 1.0;
        // A fixed absolute tolerance would hide this tiny but material mismatch.
        storage[1].cells[1].physical_residual = 1e-20;
        EXPECT_THROW(cfdx::physics::aggregate_momentum_vector_power(budgets, velocity),
                     std::invalid_argument);
        storage[1].cells[1].physical_residual = 0.0;

        // Finite operands whose sum overflows must not pass through an
        // infinite scale/tolerance comparison.
        storage[0].cells[1].convection = std::numeric_limits<double>::max();
        storage[0].cells[1].viscous = std::numeric_limits<double>::max();
        EXPECT_THROW(cfdx::physics::aggregate_momentum_vector_power(budgets, velocity),
                     std::invalid_argument);
        storage[0].cells[1].convection = 0.0;
        storage[0].cells[1].viscous = 0.0;

        // A missing component cell or a nonfinite accepted velocity is fatal.
        storage[2].cells.pop_back();
        EXPECT_THROW(cfdx::physics::aggregate_momentum_vector_power(budgets, velocity),
                     std::invalid_argument);
        storage[2].cells.resize(2);
        velocity(0,1) = std::numeric_limits<double>::quiet_NaN();
        EXPECT_THROW(cfdx::physics::aggregate_momentum_vector_power(budgets, velocity),
                     std::invalid_argument);
    });

    return run_all();
}
