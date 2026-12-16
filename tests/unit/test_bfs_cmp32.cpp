#include "../../benchmarks/bfs_pitot.h"
#include "../../benchmarks/bfs_cmp32.h"
#include "common/test_harness.h"
#include <limits>

using namespace cfdx::testing;
int main() {
    run_case("cmp32_discrete_moments_on_nonuniform_faces", [] {
        for (int n : {12, 27, 48}) {
            std::vector<bfs::Strip> strips;
            for (int i=0; i<n; ++i) {
                double a=50.8*i*i/(n*n), b=50.8*(i+1)*(i+1)/(n*n);
                strips.push_back({(a+b)/2,b-a});
            }
            const auto p=bfs::fit_cmp32(strips);
            double previous=0, star=0, theta=0;
            for (auto s : strips) {
                double u=p.velocity(s.distance_mm);
                EXPECT_TRUE(u>=previous && u<=1);
                previous=u;
                star+=(1-u)*s.width_mm;
                theta+=u*(1-u)*s.width_mm;
            }
            EXPECT_TRUE(std::abs(star-2.7)<1e-10);
            EXPECT_TRUE(std::abs(theta-1.9)<1e-10);
            EXPECT_TRUE(p.velocity(0)==0 && p.velocity(19)==1);
        }
    });
    run_case("cmp32_rejects_invalid_or_unresolved_inlet", [] {
        EXPECT_THROW(bfs::fit_cmp32({{20,40}}),std::invalid_argument);
        EXPECT_THROW(bfs::fit_cmp32({{1,-1}}),std::invalid_argument);
        EXPECT_THROW(bfs::fit_cmp32({{1,1}}),std::invalid_argument);
        EXPECT_THROW(bfs::fit_cmp32({{std::numeric_limits<double>::quiet_NaN(),1}}),
                     std::invalid_argument);
    });
    run_case("cmp32_pitot_profiles_against_station_one_ldv", [] {
        // Driver & Seegmiller, CMP32, R.ST0, station 1. Y/H and U/Ur.
        const double ldv[][2] = {
        {1.10,0.657},
        {1.15,0.696},
        {1.20,0.719},
        {1.30,0.760},
        {1.40,0.790},
        {1.50,0.818},
        {1.70,0.870},
        {2.00,0.926},
        {2.40,0.982},
        {2.80,1.003},
        {3.20,1.003},
        {3.60,1.000},
        {4.00,1.001},
        {5.00,1.001},
        {6.00,1.000},
        {7.50,1.001},
        {8.20,0.943},
        };
        double previous=0, measured=0;
        const bfs::InletProfile legacy{0.254,0.1708532,0,0};
        for (auto& sample : ldv) {
            const double y=sample[0], u=sample[1];
            previous+=std::pow(legacy.velocity(12.7*std::min(y-1,9-y))-u,2);
            measured+=std::pow(bfs::pitot_velocity(y)-u,2);
        }
        EXPECT_TRUE(std::abs(std::sqrt(previous/17)-0.02693125227628)<1e-10);
        EXPECT_TRUE(std::abs(std::sqrt(measured/17)-0.01035462906873)<1e-10);
        EXPECT_TRUE(bfs::pitot_velocity(1)==0 && bfs::pitot_velocity(9)==0);
        EXPECT_TRUE(bfs::pitot_velocity(5)==1);
        EXPECT_THROW(bfs::pitot_velocity(0),std::invalid_argument);
    });
    return run_all();
}
