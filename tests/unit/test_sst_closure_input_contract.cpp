#include "cfdx/physics/sst_solver.h"
#include "cfdx/physics/turbulence_transport.h"
#include "common/test_harness.h"

#include <cmath>
#include <limits>
#include <stdexcept>

using namespace cfdx::physics;
using namespace cfdx::testing;

int main() {
    run_case("healthy_sst_source_and_eddy_viscosity", [] {
        TurbulenceTransportControls c;
        c.model = TurbulenceModel::SST;
        const auto q=sst_cell_sources(2.0,5.0,3.0,0.3,0.8,0.0,c);
        EXPECT_NEAR(q.nut, 0.31*2.0/(3.0*0.8), 1e-14);
        EXPECT_NEAR(turbulence_nu_t(2.0,5.0,3.0,0.1,c,-1.0,0.8),q.nut,1e-14);
    });
    run_case("nonfinite_blending_factors_rejected", [] {
        TurbulenceTransportControls c;
        c.model = TurbulenceModel::SST;
        const double nan=std::numeric_limits<double>::quiet_NaN();
        const double inf=std::numeric_limits<double>::infinity();
        for (const double invalid : {nan,inf,-inf}) {
            EXPECT_THROW_WITH(sst_cell_sources(2.0,5.0,3.0,invalid,0.8,0.0,c),
                              std::invalid_argument,"SST");
            EXPECT_THROW_WITH(sst_cell_sources(2.0,5.0,3.0,0.3,invalid,0.0,c),
                              std::invalid_argument,"SST");
            EXPECT_THROW_WITH(turbulence_nu_t(2.0,5.0,3.0,0.1,c,-1.0,invalid),
                              std::invalid_argument,"SST");
        }
    });
    run_case("nonphysical_sst_blending_and_strain_rejected", [] {
        TurbulenceTransportControls c;
        c.model = TurbulenceModel::SST;
        for (const double invalid_f : {-0.01, 1.01}) {
            EXPECT_THROW_WITH(sst_cell_sources(2.0,5.0,3.0,invalid_f,0.8,0.0,c),
                              std::invalid_argument,"SST");
            EXPECT_THROW_WITH(sst_cell_sources(2.0,5.0,3.0,0.3,invalid_f,0.0,c),
                              std::invalid_argument,"SST");
        }
        EXPECT_THROW_WITH(sst_cell_sources(2.0,5.0,-1.0,0.3,0.8,0.0,c),
                          std::invalid_argument,"SST");
        EXPECT_THROW_WITH(turbulence_nu_t(2.0,5.0,-1.0,0.1,c,-1.0,0.8),
                          std::invalid_argument,"SST");
    });
    run_case("sst_eddy_viscosity_rejects_nonfinite_inputs", [] {
        const double nan=std::numeric_limits<double>::quiet_NaN();
        const double inf=std::numeric_limits<double>::infinity();
        for (const double invalid : {nan, inf, -inf}) {
            EXPECT_THROW_WITH(sst_eddy_viscosity(invalid,5.0,3.0),
                              std::invalid_argument,"SST");
            EXPECT_THROW_WITH(sst_eddy_viscosity(2.0,invalid,3.0),
                              std::invalid_argument,"SST");
            EXPECT_THROW_WITH(sst_eddy_viscosity(2.0,5.0,invalid),
                              std::invalid_argument,"SST");
            EXPECT_THROW_WITH(sst_eddy_viscosity(2.0,5.0,3.0,invalid),
                              std::invalid_argument,"SST");
        }
    });
    run_case("nonfinite_sst_strain_and_cross_gradient_rejected", [] {
        TurbulenceTransportControls c;
        c.model = TurbulenceModel::SST;
        const double nan=std::numeric_limits<double>::quiet_NaN();
        EXPECT_THROW_WITH(sst_cell_sources(2.0,5.0,nan,0.3,0.8,0.0,c),
                          std::invalid_argument,"SST");
        EXPECT_THROW_WITH(sst_cell_sources(2.0,5.0,3.0,0.3,0.8,nan,c),
                          std::invalid_argument,"SST");
        EXPECT_THROW_WITH(turbulence_nu_t(2.0,5.0,nan,0.1,c,-1.0,0.8),
                          std::invalid_argument,"SST");
    });
    run_case("implicit_production_does_not_invent_wall_owner_tangent", [] {
        TurbulenceTransportControls c;
        c.model=TurbulenceModel::SST;
        const double k=2., omega=5., strain=3., wall_g=.2;
        const auto plain=sst_cell_sources(k,omega,strain,1.,1.,0.,c,wall_g,.001);
        c.sst_implicit_production_experimental=true;
        const auto split=sst_cell_sources(k,omega,strain,1.,1.,0.,c,wall_g,.001);
        EXPECT_NEAR(split.sk,plain.sk,0.);
        EXPECT_NEAR(split.spk,plain.spk,0.);
        EXPECT_NEAR(split.sw,plain.sw,0.);
        EXPECT_NEAR(split.spw,plain.spw,0.);
    });
    run_case("implicit_production_uses_the_active_local_cap_derivative", [] {
        TurbulenceTransportControls c;
        c.model=TurbulenceModel::SST;
        c.density=1.2;
        c.sst_wall_production_limiter=.25;
        c.sst_wall_limiter_distance=.02;
        const double k=2., omega=5., strain=3., eps=1.e-5;
        for(const double wall_g:{-1.,10.}) {
            const auto plain=sst_cell_sources(k,omega,strain,1.,1.,0.,c,wall_g,.001);
            const auto plus=sst_cell_sources(k+eps,omega,strain,1.,1.,0.,c,wall_g,.001);
            const auto minus=sst_cell_sources(k-eps,omega,strain,1.,1.,0.,c,wall_g,.001);
            const double tangent=(plus.sk-minus.sk)/(2.*eps);
            EXPECT_NEAR(tangent,c.sst_wall_production_limiter*c.beta_star*c.density*omega,1.e-11);
            auto implicit=c;
            implicit.sst_implicit_production_experimental=true;
            const auto split=sst_cell_sources(k,omega,strain,1.,1.,0.,implicit,wall_g,.001);
            EXPECT_NEAR(split.spk-plain.spk,tangent,1.e-11);
            EXPECT_NEAR(split.sk+k*split.spk,plain.sk+k*plain.spk,1.e-14);
            EXPECT_NEAR(split.sw,plain.sw,0.);
            EXPECT_NEAR(split.gamma_k,plain.gamma_k,0.);
        }
    });
    run_case("implicit_production_matches_unlimited_nonwall_tangent", [] {
        TurbulenceTransportControls c;
        c.model=TurbulenceModel::SST;
        const double k=2., omega=5., strain=.7, f2=.4;
        const auto plain=sst_cell_sources(k,omega,strain,1.,f2,0.,c);
        c.sst_implicit_production_experimental=true;
        const auto split=sst_cell_sources(k,omega,strain,1.,f2,0.,c);
        EXPECT_NEAR(split.spk-plain.spk,plain.sk/k,1.e-14);
        EXPECT_NEAR(split.sk+k*split.spk,plain.sk+k*plain.spk,1.e-14);
        EXPECT_TRUE(split.spk<0.);
    });
    return run_all();
}
