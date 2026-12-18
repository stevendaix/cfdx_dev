#include "../../benchmarks/bfs_reattachment.h"
#include "common/test_harness.h"
#include <limits>

using namespace cfdx::testing;
using bfs::reattachment;

int main() {
    run_case("signed_crossing_interpolates_in_x_order", [] {
        const auto c = reattachment({{4,3},{1,1},{3,3},{2,-1}});
        EXPECT_TRUE(c && c->point && *c->point == 2.25);
        EXPECT_TRUE(!reattachment({{1,1},{2,0},{3,1},{4,-1}}));
        EXPECT_TRUE(!reattachment({{1,-1},{2,0},{3,-1},{4,0}}));
    });
    run_case("wall_zero_requires_opposite_signs_and_unique_position", [] {
        const auto single = reattachment({{1,-2},{2,0},{3,1},{4,1}});
        EXPECT_TRUE(single && single->point && *single->point == 2);
        const auto plateau = reattachment({{1,-1},{2,0},{3,0},{4,1}});
        EXPECT_TRUE(plateau && !plateau->point && plateau->left == 2 && plateau->right == 3);
    });
    run_case("check_all_wall_samples_before_accepting_crossing", [] {
        EXPECT_THROW(reattachment({{1,-1},{2,1},{3,1}}), std::invalid_argument);
        EXPECT_THROW(reattachment({{1,-1},{2,1},{3,1},{3,1}}), std::invalid_argument);
        EXPECT_THROW(reattachment({{1,-1},{2,1},{3,1},{4,std::numeric_limits<double>::quiet_NaN()}}),
                     std::invalid_argument);
    });
    return run_all();
}
