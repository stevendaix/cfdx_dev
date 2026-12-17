#include "cfdx/physics/finite_volume_transport.h"
#include "common/test_harness.h"
#include <cmath>
#include <limits>
#include <string>

using namespace cfdx::core;
using namespace cfdx::physics;
using namespace cfdx::testing;

static Mesh make_1d_chain(std::size_t n)
{
    if (n == 0) throw std::invalid_argument("make_1d_chain: n must be positive");
    Mesh m;
    m.points().resize(8 * n);
    const double dx = 1.0 / static_cast<double>(n);
    for (std::size_t i = 0; i < n; ++i) {
        const double x0 = dx * static_cast<double>(i);
        const double x1 = dx * static_cast<double>(i + 1);
        const std::size_t b = 8 * i;
        const double p[8][3] = {
            {x0,0,0}, {x1,0,0}, {x1,1,0}, {x0,1,0},
            {x0,0,1}, {x1,0,1}, {x1,1,1}, {x0,1,1}
        };
        for (std::size_t q = 0; q < 8; ++q)
            m.points().set(b + q, p[q][0], p[q][1], p[q][2]);
    }
    std::vector<std::size_t> left, right, y0, y1, z0, z1, internal;
    auto add_face = [&](std::initializer_list<std::size_t> v) {
        const std::size_t id = m.faces().n_faces();
        m.faces().push_face(std::vector<FaceIndex>(v.begin(), v.end()));
        return id;
    };
    left.push_back(add_face({0,4,7,3}));
    right.push_back(add_face({8*(n-1)+1,8*(n-1)+2,8*(n-1)+6,8*(n-1)+5}));
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t b = 8 * i;
        y0.push_back(add_face({b,b+1,b+5,b+4}));
        y1.push_back(add_face({b+3,b+7,b+6,b+2}));
        z0.push_back(add_face({b,b+3,b+2,b+1}));
        z1.push_back(add_face({b+4,b+5,b+6,b+7}));
    }
    for (std::size_t i = 0; i + 1 < n; ++i) {
        const std::size_t b = 8 * i;
        internal.push_back(add_face({b+1,b+2,b+6,b+5}));
    }
    m.ownership().resize(m.n_faces());
    m.ownership().set_owner(left[0], 0);
    m.ownership().set_neighbour(left[0], FaceOwnership::BOUNDARY);
    m.ownership().set_owner(right[0], n - 1);
    m.ownership().set_neighbour(right[0], FaceOwnership::BOUNDARY);
    for (std::size_t i = 0; i < n; ++i) {
        for (const auto f : {y0[i], y1[i], z0[i], z1[i]}) {
            m.ownership().set_owner(f, i);
            m.ownership().set_neighbour(f, FaceOwnership::BOUNDARY);
        }
    }
    for (std::size_t i = 0; i + 1 < n; ++i) {
        m.ownership().set_owner(internal[i], i);
        m.ownership().set_neighbour(internal[i], static_cast<std::int64_t>(i + 1));
    }
    for (std::size_t i = 0; i < n; ++i)
        m.cells().push_cell({i == 0 ? left[0] : internal[i-1],
                             i + 1 == n ? right[0] : internal[i],
                             y0[i], y1[i], z0[i], z1[i]});

    Patch inlet; inlet.name = "inlet"; inlet.type = PatchType::WALL;
    inlet.face_ids = left;
    Patch outlet; outlet.name = "outlet"; outlet.type = PatchType::WALL;
    outlet.face_ids = right;
    Patch wall; wall.name = "wall"; wall.type = PatchType::WALL;
    for (const auto f : y0) wall.face_ids.push_back(f);
    for (const auto f : y1) wall.face_ids.push_back(f);
    for (const auto f : z0) wall.face_ids.push_back(f);
    for (const auto f : z1) wall.face_ids.push_back(f);
    m.boundary().add_patch(inlet);
    m.boundary().add_patch(outlet);
    m.boundary().add_patch(wall);
    return m;
}

static Mesh make_two_cell_stretched_chain()
{
    Mesh m;
    m.points().resize(16);
    const double x0[2]={0.0,0.25};
    const double x1[2]={0.25,1.0};
    for (std::size_t i=0;i<2;++i) {
        const std::size_t b=8*i;
        const double p[8][3] = {
            {x0[i],0,0},{x1[i],0,0},{x1[i],1,0},{x0[i],1,0},
            {x0[i],0,1},{x1[i],0,1},{x1[i],1,1},{x0[i],1,1}
        };
        for (std::size_t q=0;q<8;++q)
            m.points().set(b+q,p[q][0],p[q][1],p[q][2]);
    }
    auto add_face=[&](std::initializer_list<std::size_t> v) {
        const std::size_t id=m.faces().n_faces();
        m.faces().push_face(std::vector<FaceIndex>(v.begin(),v.end()));
        return id;
    };
    const std::size_t left=add_face({0,4,7,3});
    const std::size_t right=add_face({9,10,14,13});
    std::vector<std::size_t> y0,y1,z0,z1;
    for (std::size_t i=0;i<2;++i) {
        const std::size_t b=8*i;
        y0.push_back(add_face({b,b+1,b+5,b+4}));
        y1.push_back(add_face({b+3,b+7,b+6,b+2}));
        z0.push_back(add_face({b,b+3,b+2,b+1}));
        z1.push_back(add_face({b+4,b+5,b+6,b+7}));
    }
    const std::size_t internal=add_face({1,2,6,5});
    m.ownership().resize(m.n_faces());
    m.ownership().set_owner(left,0);
    m.ownership().set_neighbour(left,FaceOwnership::BOUNDARY);
    m.ownership().set_owner(right,1);
    m.ownership().set_neighbour(right,FaceOwnership::BOUNDARY);
    for (std::size_t i=0;i<2;++i) {
        for (const auto f:{y0[i],y1[i],z0[i],z1[i]}) {
            m.ownership().set_owner(f,i);
            m.ownership().set_neighbour(f,FaceOwnership::BOUNDARY);
        }
    }
    m.ownership().set_owner(internal,0);
    m.ownership().set_neighbour(internal,1);
    m.cells().push_cell({left,internal,y0[0],y1[0],z0[0],z1[0]});
    m.cells().push_cell({internal,right,y0[1],y1[1],z0[1],z1[1]});
    Patch inlet; inlet.name="inlet"; inlet.type=PatchType::WALL; inlet.face_ids={left};
    Patch outlet; outlet.name="outlet"; outlet.type=PatchType::WALL; outlet.face_ids={right};
    Patch wall; wall.name="wall"; wall.type=PatchType::WALL;
    for (const auto f:y0) wall.face_ids.push_back(f);
    for (const auto f:y1) wall.face_ids.push_back(f);
    for (const auto f:z0) wall.face_ids.push_back(f);
    for (const auto f:z1) wall.face_ids.push_back(f);
    m.boundary().add_patch(inlet);
    m.boundary().add_patch(outlet);
    m.boundary().add_patch(wall);
    return m;
}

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
    Patch wall;
    wall.name = "wall";
    wall.type = PatchType::WALL;
    wall.face_ids = {0,1,2,3,4,5};
    m.boundary().add_patch(wall);
    return m;
}

int main()
{
    for (const bool overflow : {false, true}) {
        for (const int mode : {0, 2}) {
            const std::string path = mode==0 ? "assembly" : "flux";
            run_case("series_diffusion_" + path + (overflow ? "_overflow" : "_underflow"),
                     [overflow,mode] {
                const Mesh m=make_1d_chain(2);
                auto g=build_fv_geometry(m);
                const int axial=overflow ? 250 : -298;
                const int transverse=overflow ? 250 : -200;
                const auto scale_centres=[axial,transverse](auto& points) {
                    for (auto& v : points) {
                        v.x=std::scalbn(v.x,axial);
                        v.y=std::scalbn(v.y,transverse);
                        v.z=std::scalbn(v.z,transverse);
                    }
                };
                scale_centres(g.cell_centres);
                scale_centres(g.face_centres);
                for (auto& v : g.face_area_vectors) {
                    v.x=std::scalbn(v.x,2*transverse);
                    v.y=std::scalbn(v.y,axial+transverse);
                    v.z=std::scalbn(v.z,axial+transverse);
                }
                for (auto& v : g.cell_volumes)
                    v=std::scalbn(v,axial+2*transverse);
                Field<double,Location::FACE> flux(m.n_faces(),"flux","kg/s",1);
                Field<double,Location::CELL> su(2,"Su","1/s",1), sp(2,"Sp","1/s",1);
                Field<double,Location::CELL> psi(2,"psi","unit",1);
                flux.fill(0.0); su.fill(0.0); sp.fill(0.0);
                psi(0)=1.0; psi(1)=0.0;
                const double gamma=std::scalbn(1.0,overflow ? -830 : 800);
                // Analytical half distances: 2^(axial-2), area: 2^(2*transverse).
                const double D=std::scalbn(1.0,overflow ? -579 : 699);
                const std::vector<double> extra(2,D);
                const std::vector<double> insulating{gamma,0.0}, equal{gamma,gamma};
                const std::vector<double> unequal{gamma,2.0*gamma};
                const double asymmetric=(4.0/3.0)*D;
                if (mode==2) {
                    std::size_t interior=m.n_faces();
                    for (std::size_t f=0; f<m.n_faces(); ++f)
                        if (m.ownership().neighbour(f)>=0) interior=f;
                    EXPECT_TRUE(interior<m.n_faces());
                    const auto reconstruct=[&](double uniform, const std::vector<double>* cell) {
                        return reconstruct_scalar_transport_flux(m,g,flux,psi,uniform,{},true,
                            ConvectionScheme::UPWIND,nullptr,cell);
                    };
                    EXPECT_TRUE(reconstruct(gamma,nullptr)(interior)==D);
                    EXPECT_TRUE(reconstruct(0.0,&insulating)(interior)==0.0);
                    const auto F=reconstruct(0.0,&equal);
                    EXPECT_TRUE(F(interior)==D);
                    for (std::size_t f=0; f<m.n_faces(); ++f)
                        if (f!=interior) EXPECT_TRUE(F(f)==0.0);
                    EXPECT_TRUE(reconstruct(0.0,&unequal)(interior)==asymmetric);
                } else {
                    const auto eq=[&](double uniform, const std::vector<double>* cell) {
                        return assemble_scalar_equation(m,g,flux,uniform,su,sp,{},true,
                            nullptr,&extra,nullptr,cell,ConvectionScheme::UPWIND,nullptr,nullptr,false);
                    };
                    EXPECT_TRUE(eq(gamma,nullptr).matrix(0,1)==-D);
                    EXPECT_TRUE(eq(0.0,&insulating).matrix(0,1)==0.0);
                    const auto A=eq(0.0,&equal);
                    EXPECT_TRUE(A.matrix(0,1)==-D && A.matrix(1,0)==-D);
                    EXPECT_TRUE(A.matrix(0,0)==2.0*D && A.matrix(1,1)==2.0*D);
                    EXPECT_TRUE(eq(0.0,&unequal).matrix(0,1)==-asymmetric);
                }
            });
        }
    }

    run_case("series_diffusion_keeps_finite_nonorthogonal_correction", [] {
        const Mesh m=make_1d_chain(2);
        auto g=build_fv_geometry(m);
        for (auto& v : g.cell_centres) v *= std::scalbn(1.0,250);
        for (auto& v : g.face_centres) v *= std::scalbn(1.0,250);
        for (auto& v : g.face_area_vectors) v *= std::scalbn(1.0,500);
        for (auto& v : g.cell_volumes) v *= std::scalbn(1.0,750);
        std::size_t interior=m.n_faces();
        for (std::size_t f=0; f<m.n_faces(); ++f)
            if (m.ownership().neighbour(f)>=0) interior=f;
        EXPECT_TRUE(interior<m.n_faces());
        auto& surface=g.face_area_vectors[interior];
        surface.y=0.5*surface.x;
        Field<double,Location::CELL> psi(2,"psi","unit",1);
        psi(0)=1.0; psi(1)=0.0;
        ScalarBoundaryConditions bc;
        bc["inlet"]={ScalarBoundaryType::FIXED_VALUE,1.5,0.0};
        bc["outlet"]={ScalarBoundaryType::FIXED_VALUE,-0.5,0.0};
        const double gamma=std::scalbn(1.0,-830);
        const double analytic=std::scalbn(1.0,-581);
        const auto uniform=compute_nonorthogonal_diffusion_face_fluxes(m,g,psi,gamma,bc);
        EXPECT_NEAR(uniform[interior]/analytic,1.0,1e-12);
        const std::vector<double> cell{gamma,gamma};
        const auto variable=compute_nonorthogonal_diffusion_face_fluxes(m,g,psi,0.0,bc,&cell);
        EXPECT_NEAR(variable[interior]/analytic,1.0,1e-12);
    });

    run_case("flux_imbalance_metrics_do_not_hide_local_cancellation", [] {
        const auto metrics = flux_imbalance_metrics({10.0, -10.0});
        EXPECT_NEAR(metrics.signed_global, 0.0, 1e-14);
        EXPECT_NEAR(metrics.global_l1, 20.0, 1e-14);
        EXPECT_NEAR(metrics.local_linf, 10.0, 1e-14);
    });

    run_case("assembled_flux_imbalance_exposes_local_cancellation", [] {
        const Mesh m = make_1d_chain(2);
        const FvGeometry g = build_fv_geometry(m);
        Field<double,Location::FACE> flux(m.n_faces(),"phi","kg/s",1);
        Field<double,Location::CELL> su(m.n_cells(),"Su","K/s",1);
        Field<double,Location::CELL> sp(m.n_cells(),"Sp","1/s",1);
        flux.fill(0.0); su.fill(0.0); sp.fill(0.0);
        std::size_t internal = m.n_faces();
        for (std::size_t face = 0; face < m.n_faces(); ++face) {
            if (m.ownership().neighbour(face) >= 0) {
                internal = face;
                break;
            }
        }
        EXPECT_TRUE(internal < m.n_faces());
        flux(internal) = 1.0;
        ScalarBoundaryConditions bc;
        const auto eq = assemble_scalar_equation(m,g,flux,1.0,su,sp,bc);
        EXPECT_NEAR(eq.signed_global_imbalance, 0.0, 1e-14);
        EXPECT_NEAR(eq.global_l1_imbalance, 2.0, 1e-14);
        EXPECT_NEAR(eq.max_local_imbalance, 1.0, 1e-14);
        EXPECT_NEAR(eq.max_imbalance, 1.0, 1e-14);
    });

    run_case("geometric_interpolation_weight_uses_longitudinal_projection", [] {
        const Vec3 owner(0.0,0.0,0.0);
        const Vec3 neighbour(1.0,0.0,0.0);
        const Vec3 skew_face(0.5,0.5,0.0);
        // The face is halfway along the centre line but has a transverse
        // offset. Euclidean distance gives sqrt(0.5), projection gives 0.5.
        EXPECT_NEAR(geometric_interpolation_weight(
            skew_face,owner,&neighbour),0.5,1e-12);
    });

    run_case("two_point_gauss_face_interpolation_has_affine_skewness_defect", [] {
        const Vec3 owner(0.0, 0.0, 0.0);
        const Vec3 neighbour(1.0, 0.0, 0.0);
        const Vec3 skew_face(0.5, 0.5, 0.0);
        const auto weight = geometric_interpolation_weight(
            skew_face, owner, &neighbour);

        // phi(x,y)=2x+3y+1 is affine. The owner/neighbour interpolation
        // reconstructs the value at (0.5,0,0), not at the skew face centre
        // (0.5,0.5,0), so it must not be advertised as generally linear-exact.
        const auto phi = [](const Vec3& x) {
            return 2.0 * x.x + 3.0 * x.y + 1.0;
        };
        const double reconstructed =
            (1.0 - weight) * phi(owner) + weight * phi(neighbour);
        const double exact_face_value = phi(skew_face);

        EXPECT_NEAR(weight, 0.5, 1e-12);
        EXPECT_NEAR(reconstructed, 2.0, 1e-12);
        EXPECT_NEAR(exact_face_value, 3.5, 1e-12);
        EXPECT_NEAR(reconstructed - exact_face_value, -1.5, 1e-12);
    });

    run_case("linear_and_blended_interpolation_are_exact_on_stretched_orthogonal_mesh", [] {
        const Mesh m=make_two_cell_stretched_chain();
        const FvGeometry g=build_fv_geometry(m);
        const auto cache=make_geometry_cache(m);
        Field<double,Location::CELL> phi(m.n_cells(),"phi","m",1);
        Field<double,Location::FACE> flux(m.n_faces(),"mdot","kg/s",1);
        flux.fill(1.0);
        for (std::size_t c=0;c<m.n_cells();++c)
            phi(c)=g.cell_centres[c].x;
        std::size_t internal=m.n_faces();
        for (std::size_t f=0;f<m.n_faces();++f)
            if (m.ownership().neighbour(f)>=0) { internal=f; break; }
        EXPECT_TRUE(internal<m.n_faces());
        const auto linear=interpolate_cell_to_face(
            phi,m,cache,InterpScheme::LINEAR);
        const auto blended=interpolate_cell_to_face(
            phi,m,cache,InterpScheme::BLENDED,&flux,LimiterType::NONE,nullptr,1.0);
        const double exact=g.face_centres[internal].x;
        EXPECT_NEAR(linear(internal),exact,1e-12);
        EXPECT_NEAR(blended(internal),exact,1e-12);
    });

    run_case("interface_diffusion_uses_geometric_half_cell_resistances", [] {
        const Mesh m=make_two_cell_stretched_chain();
        const FvGeometry g=build_fv_geometry(m);
        Field<double,Location::FACE> flux(m.n_faces(),"phi","m3/s",1);
        Field<double,Location::CELL> su(m.n_cells(),"su","unit/s",1);
        Field<double,Location::CELL> sp(m.n_cells(),"sp","1/s",1);
        Field<double,Location::CELL> phi(m.n_cells(),"phi","unit",1);
        flux.fill(0.0); su.fill(0.0); sp.fill(0.0);
        phi(0)=0.0; phi(1)=1.0;
        ScalarBoundaryConditions bc;
        bc["inlet"]={ScalarBoundaryType::ZERO_GRADIENT,0.0,0.0};
        bc["outlet"]={ScalarBoundaryType::ZERO_GRADIENT,0.0,0.0};
        bc["wall"]={ScalarBoundaryType::ZERO_GRADIENT,0.0,0.0};
        const std::vector<double> gamma{1.0,4.0};
        const auto eq=assemble_scalar_equation(
            m,g,flux,0.0,su,sp,bc,false,nullptr,nullptr,nullptr,&gamma);
        // The internal face is at x=0.25: d_Pf=0.125, d_Nf=0.375,
        // area=1, Gamma_P=1 and Gamma_N=4.
        const double expected=1.0/(0.125/1.0+0.375/4.0);
        EXPECT_NEAR(eq.matrix(0,0),expected,1e-12);
        EXPECT_NEAR(eq.matrix(1,1),expected,1e-12);
        EXPECT_NEAR(expected,32.0/7.0,1e-12);
        const auto reconstructed=reconstruct_scalar_transport_flux(
            m,g,flux,phi,0.0,bc,false,ConvectionScheme::UPWIND,nullptr,&gamma);
        std::size_t internal=m.n_faces();
        for (std::size_t f=0;f<m.n_faces();++f)
            if (m.ownership().neighbour(f)>=0) { internal=f; break; }
        EXPECT_TRUE(internal<m.n_faces());
        EXPECT_NEAR(reconstructed(internal),-expected,1e-12);
    });

    run_case("scalar_dirichlet_diffusion_matches_one_cell_oracle", [] {
        const Mesh m = make_unit_cube();
        const FvGeometry g = build_fv_geometry(m);
        Field<double,Location::FACE> flux(m.n_faces(),"phi","kg/s",1);
        Field<double,Location::CELL> su(m.n_cells(),"Su","K/s",1);
        Field<double,Location::CELL> sp(m.n_cells(),"Sp","1/s",1);
        flux.fill(0.0);
        su.fill(1.0);
        sp.fill(0.0);

        ScalarBoundaryConditions bc;
        bc["wall"] = {ScalarBoundaryType::FIXED_VALUE, 0.0, 0.0};
        const auto eq = assemble_scalar_equation(m,g,flux,1.0,su,sp,bc);

        EXPECT_NEAR(eq.matrix(0,0), 12.0, 1e-12);
        EXPECT_NEAR(eq.rhs(0), 1.0, 1e-12);

        Vector x(1,0.0);
        const auto r = solve_scalar_equation(eq,x,{100,1e-14,1.0});
        EXPECT_TRUE(r.status == SolverStatus::CONVERGED);
        EXPECT_NEAR(x(0),1.0/12.0,1e-12);
        EXPECT_NEAR(scalar_equation_residual_inf(eq,x),0.0,1e-12);
    });

    run_case("scalar_residual_pair_uses_same_physical_norm_and_scale", [] {
        const auto check_identity_case = [](double a0, double a1, double b0,
                                            double b1, double x0, double x1,
                                            double expected_inf, double expected_relative,
                                            cfdx::core::LinearScalingModel scaling) {
            ScalarEquation eq;
            eq.matrix = SparseMatrix(2,2);
            eq.matrix.push_back(0,0,a0);
            eq.matrix.push_back(1,1,a1);
            eq.matrix.finalize();
            eq.rhs = Vector(2);
            eq.rhs(0)=b0; eq.rhs(1)=b1;
            Vector x(2);
            x(0)=x0; x(1)=x1;
            ScalarSolveControls controls{20,1e-3,1.0};
            controls.problem=cfdx::core::LinearProblemKind::Diffusion;
            controls.linear_solver.krylov=cfdx::core::KrylovModel::CG;
            controls.linear_solver.preconditioner=cfdx::core::PreconditionerModel::Jacobi;
            controls.linear_solver.scaling=scaling;
            // The supplied oracle is the ORIGINAL initial residual, not
            // necessarily the residual of the returned solution. Symmetric
            // equilibration requests a tighter inner tolerance and may solve
            // further even when the initial PHYSICAL residual is acceptable.
            const double rhs_inf=std::max(std::abs(b0),std::abs(b1));
            const double initial_inf=std::max(std::abs(a0*x0-b0),
                                               std::abs(a1*x1-b1));
            EXPECT_NEAR(initial_inf,expected_inf,1e-10);
            EXPECT_NEAR(initial_inf/rhs_inf,expected_relative,1e-12);
            const auto result=solve_scalar_equation(eq,x,controls);
            EXPECT_TRUE(result.status==SolverStatus::CONVERGED);
            // Independently evaluate the ORIGINAL equation on the returned
            // unscaled x. No scaled/recursive Krylov norm may replace this.
            const double physical_inf=std::max(std::abs(a0*x(0)-b0),
                                                std::abs(a1*x(1)-b1));
            const double physical_relative=physical_inf/rhs_inf;
            EXPECT_TRUE(physical_inf<=initial_inf+1e-10);
            EXPECT_NEAR(result.residual_before_relaxation,physical_inf,1e-10);
            EXPECT_NEAR(result.residual_after_relaxation,physical_inf,1e-10);
            EXPECT_NEAR(result.residual_relative_before_relaxation,physical_relative,1e-12);
            EXPECT_NEAR(result.residual_relative_after_relaxation,physical_relative,1e-12);
        };

        // Initial candidate is already admissible under the solver tolerance,
        // so alpha=1 leaves it unchanged. Both diagnostics must report the
        // same physical L-infinity residual, not a Krylov L2 residual.
        check_identity_case(1.0,1.0,3.0,4.0,2.9996,3.9996,
                            0.0004,0.0001,cfdx::core::LinearScalingModel::None);

        // CG is mathematically valid only if equilibration preserves SPD.
        // Symmetric diagonal equilibration, not unilateral row scaling, is
        // the qualified CG path. Diagnostics remain on the ORIGINAL system.
        // Symmetric equilibration tightens the inner Krylov target by one
        // decade before the original-system residual is certified. Keep this
        // initial guess inside that tightened target so the physical residual
        // remains nonzero and the L-infinity diagnostic is exercised.
        check_identity_case(1.0e6,1.0,3.0e6,4.0,2.9999,3.9996,
                            100.0,100.0/3.0e6,
                            cfdx::core::LinearScalingModel::SymmetricDiagonal);
    });

    run_case("fallback_cg_is_for_strictly_spd_matrices_only", [] {
        SparseMatrix nonsymmetric(2,2);
        nonsymmetric.push_back(0,0,4.0);
        nonsymmetric.push_back(0,1,-2.0);
        nonsymmetric.push_back(1,0,-1.0);
        nonsymmetric.push_back(1,1,4.0);
        nonsymmetric.finalize();
        EXPECT_TRUE(!scalar_cg_fallback_spd_certificate(nonsymmetric));
        SparseMatrix indefinite(2,2);
        indefinite.push_back(0,0,2.0);
        indefinite.push_back(0,1,3.0);
        indefinite.push_back(1,0,3.0);
        indefinite.push_back(1,1,2.0);
        indefinite.finalize();
        EXPECT_TRUE(!scalar_cg_fallback_spd_certificate(indefinite));
        SparseMatrix spd(2,2);
        spd.push_back(0,0,4.0);
        spd.push_back(0,1,-1.0);
        spd.push_back(1,0,-1.0);
        spd.push_back(1,1,4.0);
        spd.finalize();
        EXPECT_TRUE(scalar_cg_fallback_spd_certificate(spd));
    });
    run_case("cg_rejects_nonsymmetric_row_scaling", [] {
        ScalarEquation eq;
        eq.matrix = SparseMatrix(2, 2);
        eq.matrix.push_back(0,0,2.0);
        eq.matrix.push_back(1,1,3.0);
        eq.matrix.finalize();
        eq.rhs = Vector(2,1.0);
        Vector solution(2,0.0);
        ScalarSolveControls controls{10,1e-8,1.0};
        controls.problem = cfdx::core::LinearProblemKind::Diffusion;
        controls.linear_solver.krylov = cfdx::core::KrylovModel::CG;
        controls.linear_solver.preconditioner = cfdx::core::PreconditionerModel::Jacobi;
        controls.linear_solver.scaling = cfdx::core::LinearScalingModel::Row;
        EXPECT_THROW(solve_scalar_equation(eq,solution,controls),std::invalid_argument);
    });

    run_case("scalar_relaxation_residual_matches_closed_form_oracle", [] {
        ScalarEquation eq;
        eq.matrix=SparseMatrix(2,2);
        eq.matrix.push_back(0,0,6.0); eq.matrix.push_back(0,1,-2.0);
        eq.matrix.push_back(1,0,-2.0); eq.matrix.push_back(1,1,6.0);
        eq.matrix.finalize();
        eq.rhs=Vector(2); eq.rhs(0)=0.5; eq.rhs(1)=0.5;
        Vector x(2,0.0);
        ScalarSolveControls controls{20,1e-12,0.25};
        controls.problem=cfdx::core::LinearProblemKind::Diffusion;
        controls.linear_solver.krylov=cfdx::core::KrylovModel::CG;
        controls.linear_solver.preconditioner=cfdx::core::PreconditionerModel::Jacobi;
        const auto result=solve_scalar_equation(eq,x,controls);
        EXPECT_TRUE(result.status==SolverStatus::CONVERGED);
        EXPECT_NEAR(x(0),1.0/32.0,1e-14);
        EXPECT_NEAR(x(1),1.0/32.0,1e-14);
        EXPECT_NEAR(result.residual_after_relaxation,3.0/8.0,1e-14);
        EXPECT_NEAR(result.residual_relative_after_relaxation,3.0/4.0,1e-14);
    });

    run_case("relaxed_scalar_solve_reports_returned_field_residual", [] {
        const Mesh m = make_1d_chain(2);
        const FvGeometry g = build_fv_geometry(m);
        Field<double,Location::FACE> flux(m.n_faces(),"phi","kg/s",1);
        Field<double,Location::CELL> su(m.n_cells(),"Su","K/s",1);
        Field<double,Location::CELL> sp(m.n_cells(),"Sp","1/s",1);
        flux.fill(0.0);
        su.fill(1.0);
        sp.fill(0.0);
        ScalarBoundaryConditions bc;
        bc["inlet"] = {ScalarBoundaryType::FIXED_VALUE, 0.0, 0.0};
        bc["outlet"] = {ScalarBoundaryType::FIXED_VALUE, 0.0, 0.0};
        const auto eq = assemble_scalar_equation(m,g,flux,1.0,su,sp,bc);
        Vector x(m.n_cells(),0.0);
        const auto r = solve_scalar_equation(eq,x,{100,1e-12,0.25});
        EXPECT_TRUE(r.status == SolverStatus::CONVERGED);
        EXPECT_NEAR(r.residual_before_relaxation, 0.0, 1e-12);
        EXPECT_NEAR(r.residual_after_relaxation, scalar_equation_residual_inf(eq,x), 1e-14);
        EXPECT_TRUE(r.residual_after_relaxation > r.residual_before_relaxation);
        EXPECT_NEAR(r.residual_relative_before_relaxation, r.residual_relative, 1e-14);
        EXPECT_NEAR(r.residual_relative_after_relaxation,
                    r.residual_after_relaxation /
                        std::max(std::abs(eq.rhs(0)), std::abs(eq.rhs(1))), 1e-14);
    });

    run_case("exact_one_cell_solution_is_not_under_relaxed", [] {
        const Mesh m = make_unit_cube();
        const FvGeometry g = build_fv_geometry(m);
        Field<double,Location::FACE> flux(m.n_faces(),"phi","kg/s",1);
        Field<double,Location::CELL> su(m.n_cells(),"Su","K/s",1);
        Field<double,Location::CELL> sp(m.n_cells(),"Sp","1/s",1);
        flux.fill(0.0);
        su.fill(1.0);
        sp.fill(0.0);

        ScalarBoundaryConditions bc;
        bc["wall"] = {ScalarBoundaryType::FIXED_VALUE, 0.0, 0.0};
        const auto eq = assemble_scalar_equation(m,g,flux,1.0,su,sp,bc);

        Vector x(1,0.0);
        const auto r = solve_scalar_equation(eq,x,{100,1e-14,0.25});
        EXPECT_TRUE(r.status == SolverStatus::CONVERGED);
        EXPECT_NEAR(x(0),1.0/12.0,1e-12);
        EXPECT_NEAR(r.residual,0.0,1e-12);
        EXPECT_NEAR(scalar_equation_residual_inf(eq,x),0.0,1e-12);
    });

    run_case("zero_gradient_inflow_does_not_reduce_owner_diagonal", [] {
        const Mesh m = make_unit_cube();
        const FvGeometry g = build_fv_geometry(m);
        Field<double,Location::FACE> flux(m.n_faces(),"phi","m3/s",1);
        Field<double,Location::CELL> su(m.n_cells(),"Su","1/s",1);
        Field<double,Location::CELL> sp(m.n_cells(),"Sp","1/s",1);
        flux.fill(0.0); su.fill(0.0); sp.fill(0.0);
        flux(0) = 1.0;
        flux(1) = -1.0;
        ScalarBoundaryConditions bc;
        bc["wall"] = {ScalarBoundaryType::ZERO_GRADIENT,0.0,0.0};
        const auto eq = assemble_scalar_equation(m,g,flux,0.0,su,sp,bc,false);
        EXPECT_NEAR(eq.diagonal[0],1.0,1e-12);
    });

    run_case("bounded_zero_gradient_inflow_has_no_artificial_sink", [] {
        const Mesh m = make_unit_cube();
        const FvGeometry g = build_fv_geometry(m);
        Field<double,Location::FACE> flux(m.n_faces(),"phi","m3/s",1);
        Field<double,Location::CELL> su(m.n_cells(),"Su","1/s",1);
        Field<double,Location::CELL> sp(m.n_cells(),"Sp","1/s",1);
        flux.fill(0.0); su.fill(0.0); sp.fill(0.0);
        flux(0) = 1.0;
        flux(1) = -1.0;
        ScalarBoundaryConditions bc;
        bc["wall"] = {ScalarBoundaryType::ZERO_GRADIENT,0.0,0.0};
        std::vector<double> extra_diagonal{10.0};
        const auto eq = assemble_scalar_equation(
            m,g,flux,0.0,su,sp,bc,true,nullptr,&extra_diagonal);
        EXPECT_NEAR(eq.diagonal[0],10.0,1e-12);
    });

    run_case("scalar_constant_state_is_exactly_preserved", [] {
        const Mesh m = make_unit_cube();
        const FvGeometry g = build_fv_geometry(m);
        Field<double,Location::FACE> flux(m.n_faces(),"phi","kg/s",1);
        Field<double,Location::CELL> su(m.n_cells(),"Su","1/s",1);
        Field<double,Location::CELL> sp(m.n_cells(),"Sp","1/s",1);
        flux.fill(0.0);
        su.fill(0.0);
        sp.fill(0.0);

        ScalarBoundaryConditions bc;
        bc["wall"] = {ScalarBoundaryType::FIXED_VALUE, 3.0, 0.0};
        const auto eq = assemble_scalar_equation(m,g,flux,2.0,su,sp,bc);

        Vector x(1,3.0);
        EXPECT_NEAR(scalar_equation_residual_inf(eq,x),0.0,1e-12);
    });

    run_case("tvd_linear_reconstruction_is_second_order_bounded", [] {
        const Mesh m = make_1d_chain(3);
        const FvGeometry g = build_fv_geometry(m);
        Field<double,Location::FACE> flux(m.n_faces(),"phi","m3/s",1);
        Field<double,Location::CELL> su(m.n_cells(),"su","unit/s",1);
        Field<double,Location::CELL> sp(m.n_cells(),"sp","1/s",1);
        Field<double,Location::CELL> phi(m.n_cells(),"phi","unit",1);
        flux.fill(0.0); su.fill(0.0); sp.fill(0.0);
        phi(0)=0.25; phi(1)=0.50; phi(2)=0.75;
        // Positive x-directed advection crosses the internal face from cell 1
        // to cell 2. Cell 1 is an interior cell, so the Gauss gradient is exact
        // for this linear field. The Darwish-Moukalled successive-slope ratio
        // is therefore r=1 and MINMOD retains the centred face value 0.625.
        // The deferred correction is F*(phi_f-phi_P)=0.125.
        // Identify the internal face by topology rather than by a fragile
        // hard-coded face number.
        bool found_target_face = false;
        for (std::size_t f = 0; f < m.n_faces(); ++f) {
            const auto owner = m.ownership().owner(f);
            const auto neighbour = m.ownership().neighbour(f);
            if (owner == 1 && neighbour == 2) {
                flux(f) = 1.0;
                found_target_face = true;
                break;
            }
        }
        EXPECT_TRUE(found_target_face);
        std::vector<double> extra_diagonal{1.0, 1.0, 1.0};
        ScalarBoundaryConditions bc;
        bc["inlet"]={ScalarBoundaryType::FIXED_VALUE,0.0,0.0};
        bc["outlet"]={ScalarBoundaryType::FIXED_VALUE,1.0,0.0};
        bc["wall"]={ScalarBoundaryType::ZERO_GRADIENT,0.0,0.0};
        const auto upwind = assemble_scalar_equation(
            m,g,flux,0.0,su,sp,bc,true,nullptr,&extra_diagonal,nullptr,nullptr,
            ConvectionScheme::UPWIND,&phi);
        const auto tvd = assemble_scalar_equation(
            m,g,flux,0.0,su,sp,bc,true,nullptr,&extra_diagonal,nullptr,nullptr,
            ConvectionScheme::TVD,&phi);
        const auto vanleer = assemble_scalar_equation(
            m,g,flux,0.0,su,sp,bc,true,nullptr,&extra_diagonal,nullptr,nullptr,
            ConvectionScheme::TVD_VANLEER,&phi);
        EXPECT_NEAR(vanleer.rhs(1)-upwind.rhs(1),-0.125,1e-12);
        EXPECT_NEAR(vanleer.rhs(2)-upwind.rhs(2), 0.125,1e-12);
        const auto face_flux = reconstruct_scalar_transport_flux(
            m,g,flux,phi,0.0,bc,true,ConvectionScheme::TVD_VANLEER);
        for (std::size_t f=0; f<m.n_faces(); ++f)
            if (m.ownership().owner(f)==1 && m.ownership().neighbour(f)==2)
                EXPECT_NEAR(face_flux(f),0.625,1e-12);
        EXPECT_NEAR(tvd.rhs(1)-upwind.rhs(1),-0.125,1e-12);
        EXPECT_NEAR(tvd.rhs(2)-upwind.rhs(2), 0.125,1e-12);
        EXPECT_NEAR(tvd.rhs(1)+tvd.rhs(2),upwind.rhs(1)+upwind.rhs(2),1e-12);
    });

    run_case("vanleer_tvd_nonlinear_face_bounded_and_conservative", [] {
        const Mesh m = make_1d_chain(3);
        const FvGeometry g = build_fv_geometry(m);
        Field<double,Location::FACE> flux(m.n_faces(),"mass_flux","",1);
        Field<double,Location::CELL> src(m.n_cells(),"src","",1);
        Field<double,Location::CELL> sp(m.n_cells(),"sp","",1);
        Field<double,Location::CELL> phi(m.n_cells(),"phi","",1);
        flux.fill(0.0); src.fill(0.0); sp.fill(0.0);
        phi(0)=0.25; phi(1)=0.5; phi(2)=0.9;
        std::size_t target=m.n_faces();
        for (std::size_t f=0;f<m.n_faces();++f)
            if (m.ownership().owner(f)==1 && m.ownership().neighbour(f)==2) {
                flux(f)=1.0; target=f; break;
            }
        EXPECT_TRUE(target<m.n_faces());
        const std::vector<double> regularization(3,1.0);
        ScalarBoundaryConditions bc;
        bc["inlet"]={ScalarBoundaryType::FIXED_VALUE,0.0,0.0};
        bc["outlet"]={ScalarBoundaryType::FIXED_VALUE,1.0,0.0};
        bc["wall"]={ScalarBoundaryType::ZERO_GRADIENT,0.0,0.0};
        const auto eq_min=assemble_scalar_equation(
            m,g,flux,0.0,src,sp,bc,true,nullptr,&regularization,nullptr,nullptr,
            ConvectionScheme::TVD,&phi);
        const auto eq_van=assemble_scalar_equation(
            m,g,flux,0.0,src,sp,bc,true,nullptr,&regularization,nullptr,nullptr,
            ConvectionScheme::TVD_VANLEER,&phi);
        const auto f_min=reconstruct_scalar_transport_flux(
            m,g,flux,phi,0.0,bc,true,ConvectionScheme::TVD);
        const auto f_van=reconstruct_scalar_transport_flux(
            m,g,flux,phi,0.0,bc,true,ConvectionScheme::TVD_VANLEER);
        EXPECT_TRUE(f_min(target)>=phi(1) && f_min(target)<=phi(2));
        EXPECT_TRUE(f_van(target)>=phi(1) && f_van(target)<=phi(2));
        EXPECT_TRUE(f_van(target)>f_min(target)+1e-8);
        EXPECT_NEAR(eq_van.rhs(1)-eq_min.rhs(1),
                    -(f_van(target)-f_min(target)),1e-12);
        EXPECT_NEAR(eq_van.rhs(2)-eq_min.rhs(2),
                    f_van(target)-f_min(target),1e-12);
    });
    run_case("vanalbada_tvd_affine_exact_bounded_and_conservative", [] {
        const Mesh m = make_1d_chain(3);
        const auto geom = build_fv_geometry(m);
        Field<double,Location::FACE> mass(m.n_faces(),"mass","",1);
        Field<double,Location::CELL> src(m.n_cells(),"src","",1);
        Field<double,Location::CELL> sp(m.n_cells(),"sp","",1);
        Field<double,Location::CELL> q(m.n_cells(),"q","",1);
        mass.fill(0.0); src.fill(0.0); sp.fill(0.0);
        q(0)=0.25; q(1)=0.50; q(2)=0.75;
        std::size_t face=m.n_faces();
        for (std::size_t f=0; f<m.n_faces(); ++f)
            if (m.ownership().owner(f)==1 && m.ownership().neighbour(f)==2) {
                mass(f)=1.0; face=f; break;
            }
        EXPECT_TRUE(face < m.n_faces());
        ScalarBoundaryConditions bc;
        bc["inlet"]={ScalarBoundaryType::FIXED_VALUE,0.0,0.0};
        bc["outlet"]={ScalarBoundaryType::FIXED_VALUE,1.0,0.0};
        bc["wall"]={ScalarBoundaryType::ZERO_GRADIENT,0.0,0.0};
        const std::vector<double> regularization(3,1.0);
        const auto up=assemble_scalar_equation(
            m,geom,mass,0.0,src,sp,bc,true,nullptr,&regularization,nullptr,nullptr,
            ConvectionScheme::UPWIND,&q);
        for (double fraction : {0.0,0.25,0.5,1.0}) {
            const auto eq=assemble_scalar_equation(
                m,geom,mass,0.0,src,sp,bc,true,nullptr,&regularization,nullptr,nullptr,
                ConvectionScheme::TVD_VANALBADA,&q,nullptr,true,nullptr,fraction);
            const auto flux=reconstruct_scalar_transport_flux(
                m,geom,mass,q,0.0,bc,true,ConvectionScheme::TVD_VANALBADA,
                nullptr,nullptr,nullptr,nullptr,fraction);
            const double target=0.5+0.125*fraction;
            EXPECT_NEAR(flux(face),target,1e-12);
            EXPECT_NEAR(eq.rhs(1)-up.rhs(1),-0.125*fraction,1e-12);
            EXPECT_NEAR(eq.rhs(2)-up.rhs(2),+0.125*fraction,1e-12);
            EXPECT_NEAR(eq.rhs(1)+eq.rhs(2),up.rhs(1)+up.rhs(2),1e-12);
        }
    });
    run_case("vanalbada_nonlinear_face_matches_deferred_rhs", [] {
        const Mesh m = make_1d_chain(3);
        const auto geom = build_fv_geometry(m);
        Field<double,Location::FACE> mass(m.n_faces(),"mass","",1);
        Field<double,Location::CELL> src(m.n_cells(),"src","",1);
        Field<double,Location::CELL> sp(m.n_cells(),"sp","",1);
        Field<double,Location::CELL> q(m.n_cells(),"q","",1);
        mass.fill(0.0); src.fill(0.0); sp.fill(0.0);
        q(0)=0.25; q(1)=0.5; q(2)=0.9;
        std::size_t face=m.n_faces();
        for (std::size_t f=0; f<m.n_faces(); ++f)
            if (m.ownership().owner(f)==1 && m.ownership().neighbour(f)==2) {
                mass(f)=1.0; face=f; break;
            }
        EXPECT_TRUE(face < m.n_faces());
        ScalarBoundaryConditions bc;
        bc["inlet"]={ScalarBoundaryType::FIXED_VALUE,0.0,0.0};
        bc["outlet"]={ScalarBoundaryType::FIXED_VALUE,1.0,0.0};
        bc["wall"]={ScalarBoundaryType::ZERO_GRADIENT,0.0,0.0};
        const std::vector<double> regularization(3,1.0);
        const auto up=assemble_scalar_equation(
            m,geom,mass,0.0,src,sp,bc,true,nullptr,&regularization,nullptr,nullptr,
            ConvectionScheme::UPWIND,&q);
        for (double fraction : {0.0,0.5,1.0}) {
            const auto eq=assemble_scalar_equation(
                m,geom,mass,0.0,src,sp,bc,true,nullptr,&regularization,nullptr,nullptr,
                ConvectionScheme::TVD_VANALBADA,&q,nullptr,true,nullptr,fraction);
            const auto f=reconstruct_scalar_transport_flux(
                m,geom,mass,q,0.0,bc,true,ConvectionScheme::TVD_VANALBADA,
                nullptr,nullptr,nullptr,nullptr,fraction);
            EXPECT_TRUE(f(face)>=q(1)-1e-12 && f(face)<=q(2)+1e-12);
            EXPECT_NEAR(eq.rhs(1)-up.rhs(1),-(f(face)-q(1)),1e-12);
            EXPECT_NEAR(eq.rhs(2)-up.rhs(2),+(f(face)-q(1)),1e-12);
            EXPECT_NEAR(eq.rhs(1)+eq.rhs(2),up.rhs(1)+up.rhs(2),1e-12);
        }
        EXPECT_THROW(reconstruct_scalar_transport_flux(
            m,geom,mass,q,0.0,bc,true,ConvectionScheme::TVD_VANALBADA,
            nullptr,nullptr,nullptr,nullptr,-0.25), std::invalid_argument);
    });
    run_case("tvd_continuation_conserves_faces_and_matches_deferred_rhs", [] {
        const Mesh m = make_1d_chain(3);
        const auto geometry = build_fv_geometry(m);
        Field<double,Location::FACE> flux(m.n_faces(),"flux","",1);
        Field<double,Location::CELL> src(m.n_cells(),"src","",1);
        Field<double,Location::CELL> sp(m.n_cells(),"sp","",1);
        Field<double,Location::CELL> psi(m.n_cells(),"psi","",1);
        flux.fill(0.0); src.fill(0.0); sp.fill(0.0);
        psi(0)=0.25; psi(1)=0.5; psi(2)=0.9;
        std::size_t target=m.n_faces();
        for (std::size_t f=0; f<m.n_faces(); ++f)
            if (m.ownership().owner(f)==1 && m.ownership().neighbour(f)==2) {
                flux(f)=1.0; target=f; break;
            }
        EXPECT_TRUE(target < m.n_faces());
        ScalarBoundaryConditions bc;
        bc["inlet"]={ScalarBoundaryType::FIXED_VALUE,0.0,0.0};
        bc["outlet"]={ScalarBoundaryType::FIXED_VALUE,1.0,0.0};
        bc["wall"]={ScalarBoundaryType::ZERO_GRADIENT,0.0,0.0};
        const std::vector<double> regularization(m.n_cells(),1.0);
        const auto upwind=assemble_scalar_equation(
            m,geometry,flux,0.0,src,sp,bc,true,nullptr,&regularization,nullptr,nullptr,
            ConvectionScheme::UPWIND,&psi);
        const auto upwind_flux=reconstruct_scalar_transport_flux(
            m,geometry,flux,psi,0.0,bc,true,ConvectionScheme::UPWIND);
        const auto full=assemble_scalar_equation(
            m,geometry,flux,0.0,src,sp,bc,true,nullptr,&regularization,nullptr,nullptr,
            ConvectionScheme::TVD_VANLEER,&psi);
        const auto full_flux=reconstruct_scalar_transport_flux(
            m,geometry,flux,psi,0.0,bc,true,ConvectionScheme::TVD_VANLEER);
        for (double fraction : {0.0, 0.25, 0.5, 1.0}) {
            const auto eq=assemble_scalar_equation(
                m,geometry,flux,0.0,src,sp,bc,true,nullptr,&regularization,nullptr,nullptr,
                ConvectionScheme::TVD_VANLEER,&psi,nullptr,true,nullptr,fraction);
            const auto flux_face=reconstruct_scalar_transport_flux(
                m,geometry,flux,psi,0.0,bc,true,ConvectionScheme::TVD_VANLEER,
                nullptr,nullptr,nullptr,nullptr,fraction);
            EXPECT_NEAR(eq.rhs(1)-upwind.rhs(1),
                        fraction*(full.rhs(1)-upwind.rhs(1)),1e-12);
            EXPECT_NEAR(eq.rhs(2)-upwind.rhs(2),
                        fraction*(full.rhs(2)-upwind.rhs(2)),1e-12);
            EXPECT_NEAR(eq.rhs(1)+eq.rhs(2),
                        upwind.rhs(1)+upwind.rhs(2),1e-12);
            EXPECT_NEAR(flux_face(target), upwind_flux(target) +
                        fraction*(full_flux(target)-upwind_flux(target)),1e-12);
            EXPECT_NEAR(eq.rhs(1)-upwind.rhs(1),
                        -(flux_face(target)-upwind_flux(target)),1e-12);
            EXPECT_NEAR(eq.matrix.nnz(),upwind.matrix.nnz(),0.0);
            EXPECT_TRUE(flux_face(target)>=psi(1)-1e-12 &&
                        flux_face(target)<=psi(2)+1e-12);
        }
        EXPECT_THROW(assemble_scalar_equation(
            m,geometry,flux,0.0,src,sp,bc,true,nullptr,&regularization,nullptr,nullptr,
            ConvectionScheme::TVD_VANLEER,&psi,nullptr,true,nullptr,-0.01),
            std::invalid_argument);
        EXPECT_THROW(reconstruct_scalar_transport_flux(
            m,geometry,flux,psi,0.0,bc,true,ConvectionScheme::TVD_VANLEER,
            nullptr,nullptr,nullptr,nullptr,
            std::numeric_limits<double>::quiet_NaN()), std::invalid_argument);
    });

    run_case("tvd_requires_convected_field", [] {
        const Mesh m = make_unit_cube();
        const auto g = build_fv_geometry(m);
        Field<double,Location::FACE> flux(m.n_faces(),"phi","m3/s",1);
        Field<double,Location::CELL> su(m.n_cells(),"su","unit/s",1);
        Field<double,Location::CELL> sp(m.n_cells(),"sp","1/s",1);
        flux.fill(0.0); su.fill(0.0); sp.fill(0.0);
        ScalarBoundaryConditions bc;
        bc["wall"] = {ScalarBoundaryType::FIXED_VALUE, 1.0, 0.0};
        EXPECT_THROW(
            assemble_scalar_equation(
                m, g, flux, 1.0, su, sp, bc, true, nullptr, nullptr, nullptr,
                nullptr, ConvectionScheme::TVD, nullptr),
            std::invalid_argument);
    });

    run_case("second_order_upwind_constant_state_preserves_constant", [] {
        const Mesh m = make_unit_cube();
        auto g = build_fv_geometry(m);
        Field<double,Location::FACE> flux(m.n_faces(),"phi","kg/s",1);
        flux.fill(1.0);
        Field<double,Location::CELL> phi(m.n_cells(),"phi","unit",1);
        Field<double,Location::CELL> su(m.n_cells(),"su","unit",1);
        Field<double,Location::CELL> sp(m.n_cells(),"sp","unit",1);
        phi.fill(3.5);
        su.fill(0.0);
        sp.fill(0.0);
        ScalarBoundaryConditions bc;
        bc["wall"] = {ScalarBoundaryType::FIXED_VALUE,3.5,0.0};
        const auto eq = assemble_scalar_equation(
            m,g,flux,1.0,su,sp,bc,true,nullptr,nullptr,nullptr,nullptr,
            ConvectionScheme::SECOND_ORDER_UPWIND,&phi);
        Vector x(m.n_cells(),3.5);
        EXPECT_NEAR(scalar_equation_residual_inf(eq,x),0.0,1e-12);
    });

    run_case("bounded_convection_constant_state_has_zero_residual", [] {
        const Mesh m = make_unit_cube();
        const FvGeometry g = build_fv_geometry(m);
        Field<double,Location::FACE> flux(m.n_faces(),"phi","m3/s",1);
        Field<double,Location::CELL> su(m.n_cells(),"Su","1/s",1);
        Field<double,Location::CELL> sp(m.n_cells(),"Sp","1/s",1);
        flux.fill(0.0);
        su.fill(0.0);
        sp.fill(0.0);
        ScalarBoundaryConditions bc;
        bc["wall"] = {ScalarBoundaryType::ZERO_GRADIENT,0.0,0.0};
        EXPECT_THROW(assemble_scalar_equation(m,g,flux,0.0,su,sp,bc,true),
                     std::runtime_error);
    });

    run_case("high_resolution_reconstructed_flux_matches_assembly_when_unbounded_control_off", [] {
        const Mesh m = make_1d_chain(3);
        const FvGeometry g = build_fv_geometry(m);
        Field<double,Location::FACE> flux(m.n_faces(),"phi","m3/s",1);
        Field<double,Location::CELL> su(m.n_cells(),"su","unit/s",1);
        Field<double,Location::CELL> sp(m.n_cells(),"sp","1/s",1);
        Field<double,Location::CELL> phi(m.n_cells(),"phi","unit",1);
        flux.fill(0.0); su.fill(0.0); sp.fill(0.0);
        phi(0)=0.0; phi(1)=1.0; phi(2)=0.1;
        std::size_t target_face=m.n_faces();
        for (std::size_t f=0; f<m.n_faces(); ++f) {
            if (m.ownership().owner(f)==1 && m.ownership().neighbour(f)==2) {
                target_face=f;
                flux(f)=1.0;
                break;
            }
        }
        EXPECT_TRUE(target_face<m.n_faces());

        ScalarBoundaryConditions bc;
        bc["inlet"]={ScalarBoundaryType::ZERO_GRADIENT,0.0,0.0};
        bc["outlet"]={ScalarBoundaryType::ZERO_GRADIENT,0.0,0.0};
        bc["wall"]={ScalarBoundaryType::ZERO_GRADIENT,0.0,0.0};
        std::vector<double> extra_diagonal{1.0,1.0,1.0};
        for (const auto scheme : {ConvectionScheme::SECOND_ORDER_UPWIND,
                                  ConvectionScheme::TVD}) {
            const auto upwind_eq = assemble_scalar_equation(
                m,g,flux,0.0,su,sp,bc,false,nullptr,&extra_diagonal,nullptr,nullptr,
                ConvectionScheme::UPWIND,&phi);
            const auto high_eq = assemble_scalar_equation(
                m,g,flux,0.0,su,sp,bc,false,nullptr,&extra_diagonal,nullptr,nullptr,
                scheme,&phi);
            const auto upwind_flux = reconstruct_scalar_transport_flux(
                m,g,flux,phi,0.0,bc,false,ConvectionScheme::UPWIND);
            const auto high_flux = reconstruct_scalar_transport_flux(
                m,g,flux,phi,0.0,bc,false,scheme);
            const double face_correction=high_flux(target_face)-upwind_flux(target_face);
            EXPECT_NEAR(high_eq.rhs(1)-upwind_eq.rhs(1),-face_correction,1e-12);
            EXPECT_NEAR(high_eq.rhs(2)-upwind_eq.rhs(2), face_correction,1e-12);
        }
    });

    run_case("high_resolution_flux_boundedness_is_independent_of_source_correction", [] {
        const Mesh m = make_1d_chain(3);
        const FvGeometry g = build_fv_geometry(m);
        Field<double,Location::FACE> flux(m.n_faces(),"mass_flux","kg/s",1);
        Field<double,Location::CELL> su(m.n_cells(),"su","unit/s",1);
        Field<double,Location::CELL> sp(m.n_cells(),"sp","1/s",1);
        Field<double,Location::CELL> phi(m.n_cells(),"phi","unit",1);
        flux.fill(0.0); su.fill(0.0); sp.fill(0.0);
        phi(0)=0.0; phi(1)=1.0; phi(2)=1.01;
        std::size_t target = m.n_faces();
        for (std::size_t f = 0; f < m.n_faces(); ++f) {
            if (m.ownership().owner(f) == 1 && m.ownership().neighbour(f) == 2) {
                flux(f) = 1.0;
                target = f;
                break;
            }
        }
        EXPECT_TRUE(target < m.n_faces());
        const std::vector<double> extra_diagonal{1.0, 1.0, 1.0};
        ScalarBoundaryConditions bc;
        bc["inlet"] = {ScalarBoundaryType::FIXED_VALUE, 0.0, 0.0};
        bc["outlet"] = {ScalarBoundaryType::FIXED_VALUE, 1.01, 0.0};
        bc["wall"] = {ScalarBoundaryType::ZERO_GRADIENT, 0.0, 0.0};

        for (const auto scheme : {ConvectionScheme::SECOND_ORDER_UPWIND, ConvectionScheme::TVD}) {
            const auto equation = assemble_scalar_equation(
                m, g, flux, 0.0, su, sp, bc, false, nullptr, &extra_diagonal,
                nullptr, nullptr, scheme, &phi);
            const auto reconstructed = reconstruct_scalar_transport_flux(
                m, g, flux, phi, 0.0, bc, false, scheme);
            EXPECT_NEAR(reconstructed(target), 1.01, 1e-12);
            const auto upwind = assemble_scalar_equation(
                m, g, flux, 0.0, su, sp, bc, false, nullptr, &extra_diagonal,
                nullptr, nullptr, ConvectionScheme::UPWIND, &phi);
            EXPECT_NEAR(equation.rhs(1) - upwind.rhs(1), -0.01, 1e-10);
        }
    });

    run_case("reconstructed_fixed_value_boundary_flux_matches_upwind_matrix", [] {
        const Mesh m = make_unit_cube();
        const FvGeometry g = build_fv_geometry(m);
        Field<double,Location::FACE> flux(m.n_faces(),"phi","m3/s",1);
        Field<double,Location::CELL> su(m.n_cells(),"Su","unit/s",1);
        Field<double,Location::CELL> sp(m.n_cells(),"Sp","1/s",1);
        Field<double,Location::CELL> phi(m.n_cells(),"phi","unit",1);
        flux.fill(0.0); su.fill(0.0); sp.fill(0.0);
        phi(0)=2.0;
        flux(0)=-1.0;  // inflow: prescribed boundary value is upwind
        flux(1)= 1.0;  // outflow: owner-cell value is upwind

        ScalarBoundaryConditions bc;
        bc["wall"]={ScalarBoundaryType::FIXED_VALUE,5.0,0.0};
        const auto eq = assemble_scalar_equation(m,g,flux,0.0,su,sp,bc,false);
        const auto reconstructed = reconstruct_scalar_transport_flux(
            m,g,flux,phi,0.0,bc,false,ConvectionScheme::UPWIND);

        double net_reconstructed_flux = 0.0;
        for (std::size_t f=0; f<m.n_faces(); ++f)
            net_reconstructed_flux += reconstructed(f);
        const double matrix_residual = eq.matrix(0,0)*phi(0)-eq.rhs(0);

        // Independent balance: (-1)*5 + (+1)*2 = -3.
        EXPECT_NEAR(net_reconstructed_flux,-3.0,1e-12);
        EXPECT_NEAR(matrix_residual,-3.0,1e-12);
        EXPECT_NEAR(net_reconstructed_flux,matrix_residual,1e-12);
    });

    run_case("scalar_numeric_workspace_preserves_buffers_and_last_valid_equation", [] {
        const Mesh mesh=make_1d_chain(3);
        const auto geometry=build_fv_geometry_with_scalar_csr(mesh);
        Field<double,Location::FACE> flux(mesh.n_faces(),"phi","kg/s",1);
        Field<double,Location::CELL> su(mesh.n_cells(),"Su","1/s",1);
        Field<double,Location::CELL> sp(mesh.n_cells(),"Sp","1/s",1);
        flux.fill(0.0); su.fill(1.0); sp.fill(-1.0);
        ScalarAssemblyWorkspace work;
        ScalarEquation eq;
        assemble_scalar_equation_into(eq,mesh,geometry,flux,1.0,su,sp,
            {},true,nullptr,nullptr,nullptr,nullptr,ConvectionScheme::UPWIND,
            nullptr,nullptr,true,nullptr,1.0,&work);
        const auto* values=eq.matrix.values_data();
        const auto* columns=eq.matrix.columns_data();
        const auto* offsets=eq.matrix.row_offsets_data();
        const auto* rhs=eq.rhs.data();
        const auto* diag=eq.diagonal.data();
        const auto* scratch=work.csr_values.data();
        const auto* diffusion_scratch=work.nonorthogonal_diffusion_flux.data();
        std::fill(work.nonorthogonal_diffusion_flux.begin(), work.nonorthogonal_diffusion_flux.end(), 99.0);
        su.fill(2.0);
        assemble_scalar_equation_into(eq,mesh,geometry,flux,2.0,su,sp,
            {},true,nullptr,nullptr,nullptr,nullptr,ConvectionScheme::UPWIND,
            nullptr,nullptr,true,nullptr,1.0,&work);
        EXPECT_TRUE(eq.matrix.values_data()==values && eq.matrix.columns_data()==columns &&
            eq.matrix.row_offsets_data()==offsets && eq.rhs.data()==rhs &&
            eq.diagonal.data()==diag && work.csr_values.data()==scratch &&
            work.nonorthogonal_diffusion_flux.data()==diffusion_scratch);
        EXPECT_TRUE(std::all_of(work.nonorthogonal_diffusion_flux.begin(),
            work.nonorthogonal_diffusion_flux.end(), [](double v){return v==0.0;}));
        const auto expected=assemble_scalar_equation(
            mesh,build_fv_geometry(mesh),flux,2.0,su,sp);
        EXPECT_TRUE(eq.matrix.nnz()==expected.matrix.nnz());
        for (std::size_t i=0;i<eq.matrix.nnz();++i)
            EXPECT_TRUE(eq.matrix.values_data()[i]==expected.matrix.values_data()[i]);
        for (std::size_t i=0;i<mesh.n_cells();++i)
            EXPECT_TRUE(eq.rhs(i)==expected.rhs(i));
        const double before=eq.matrix(0,0);
        su(0)=std::numeric_limits<double>::quiet_NaN();
        EXPECT_THROW(assemble_scalar_equation_into(eq,mesh,geometry,flux,2.0,su,sp),
                     std::invalid_argument);
        EXPECT_TRUE(eq.matrix(0,0)==before && eq.rhs(0)==expected.rhs(0));
    });

    run_case("symbolic_scalar_csr_exactly_matches_legacy_assembly", [] {
        const Mesh m=make_1d_chain(3);
        const auto legacy=build_fv_geometry(m);
        const auto cached=build_fv_geometry_with_scalar_csr(m);
        EXPECT_TRUE(cached.scalar_csr_pattern != nullptr);
        Field<double,Location::FACE> flux(m.n_faces(),"phi","kg/s",1);
        Field<double,Location::CELL> phi(m.n_cells(),"psi","1",1);
        Field<double,Location::CELL> su(m.n_cells(),"Su","1/s",1);
        Field<double,Location::CELL> sp(m.n_cells(),"Sp","1/s",1);
        phi(0)=0.25; phi(1)=0.5; phi(2)=0.75;
        su.fill(0.125); sp.fill(-0.2);
        ScalarBoundaryConditions bc;
        bc["inlet"]={ScalarBoundaryType::FIXED_VALUE,0.2,0.0};
        bc["outlet"]={ScalarBoundaryType::ZERO_GRADIENT,0.0,0.0};
        bc["wall"]={ScalarBoundaryType::ZERO_GRADIENT,0.0,0.0};
        const std::vector<double> extra{1.0,2.0,3.0};
        const std::vector<double> gamma{0.1,0.2,0.3};
        const ConvectionScheme schemes[]={
            ConvectionScheme::UPWIND,ConvectionScheme::CENTRAL,
            ConvectionScheme::BLENDED,ConvectionScheme::QUICK,
            ConvectionScheme::QUICK_BOUNDED,ConvectionScheme::SECOND_ORDER_UPWIND,
            ConvectionScheme::TVD,ConvectionScheme::TVD_VANLEER,
            ConvectionScheme::TVD_VANALBADA,ConvectionScheme::MUSCL_CELL_LIMITED};
        for (const double sign : {-1.0,0.0,1.0}) {
            flux.fill(0.0);
            for (std::size_t f=0; f<m.n_faces(); ++f)
                if (m.ownership().neighbour(f)>=0) flux(f)=sign*0.4;
            for (const bool bounded : {false,true})
            for (const bool variable_diffusion : {false,true})
            for (const auto scheme : schemes) {
                const auto assemble=[&](const FvGeometry& g) {
                    return assemble_scalar_equation(m,g,flux,0.0,su,sp,bc,bounded,
                        nullptr,&extra,nullptr,variable_diffusion ? &gamma : nullptr,
                        scheme,&phi);
                };
                const auto a=assemble(legacy), b=assemble(cached);
                EXPECT_TRUE(a.matrix.nnz()==b.matrix.nnz());
                EXPECT_TRUE(a.has_deferred_nonorthogonal_diffusion==b.has_deferred_nonorthogonal_diffusion);
                EXPECT_TRUE(b.matrix.is_consistent());
                for (std::size_t i=0; i<=m.n_cells(); ++i)
                    EXPECT_TRUE(a.matrix.row_offsets_data()[i]==b.matrix.row_offsets_data()[i]);
                for (std::size_t k=0; k<a.matrix.nnz(); ++k) {
                    EXPECT_TRUE(a.matrix.columns_data()[k]==b.matrix.columns_data()[k]);
                    EXPECT_NEAR(a.matrix.values_data()[k],b.matrix.values_data()[k],0.0);
                }
                for (std::size_t c=0; c<m.n_cells(); ++c) {
                    EXPECT_NEAR(a.rhs(c),b.rhs(c),0.0);
                    EXPECT_NEAR(a.diagonal[c],b.diagonal[c],0.0);
                }
                EXPECT_NEAR(a.signed_global_imbalance,b.signed_global_imbalance,0.0);
                EXPECT_NEAR(a.global_l1_imbalance,b.global_l1_imbalance,0.0);
                EXPECT_NEAR(a.max_local_imbalance,b.max_local_imbalance,0.0);
            }
        }
        const Mesh different=m;
        EXPECT_THROW(cached.scalar_csr_pattern->require_match(different),std::invalid_argument);
        EXPECT_THROW(cached.scalar_csr_pattern->slot(0,2),std::logic_error);
    });

    run_case("all_reconstruction_schemes_have_initialized_gradients", [] {
        const Mesh m = make_1d_chain(3);
        const FvGeometry g = build_fv_geometry(m);
        Field<double,Location::FACE> flux(m.n_faces(),"phi","m3/s",1);
        Field<double,Location::CELL> phi(m.n_cells(),"phi","unit",1);
        Field<double,Location::CELL> su(m.n_cells(),"su","unit/s",1);
        Field<double,Location::CELL> sp(m.n_cells(),"sp","1/s",1);
        flux.fill(0.0); su.fill(0.0); sp.fill(0.0);
        phi(0)=0.25; phi(1)=0.50; phi(2)=0.75;
        for (std::size_t f=0; f<m.n_faces(); ++f) {
            if (m.ownership().neighbour(f) >= 0) {
                flux(f)=1.0;
                break;
            }
        }
        ScalarBoundaryConditions bc;
        bc["inlet"]={ScalarBoundaryType::ZERO_GRADIENT,0.0,0.0};
        bc["outlet"]={ScalarBoundaryType::ZERO_GRADIENT,0.0,0.0};
        bc["wall"]={ScalarBoundaryType::ZERO_GRADIENT,0.0,0.0};
        const ConvectionScheme schemes[] = {
            ConvectionScheme::UPWIND,
            ConvectionScheme::SECOND_ORDER_UPWIND,
            ConvectionScheme::TVD,
            ConvectionScheme::CENTRAL,
            ConvectionScheme::BLENDED,
            ConvectionScheme::QUICK,
            ConvectionScheme::QUICK_BOUNDED
        };
        std::vector<double> extra_diagonal{1.0,1.0,1.0};
        for (const auto scheme : schemes) {
            const auto reconstructed = reconstruct_scalar_transport_flux(
                m,g,flux,phi,0.0,bc,true,scheme);
            EXPECT_TRUE(reconstructed.size() == m.n_faces());
            for (std::size_t f=0; f<m.n_faces(); ++f)
                EXPECT_TRUE(std::isfinite(reconstructed(f)));
            const auto assembled = assemble_scalar_equation(
                m,g,flux,0.0,su,sp,bc,true,nullptr,&extra_diagonal,nullptr,nullptr,
                scheme,&phi);
            EXPECT_TRUE(assembled.rhs.size() == m.n_cells());
        }
    });

    return run_all();
}
