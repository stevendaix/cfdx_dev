#include "cfdx/core/linalg/umfpack_pressure.h"
#include "common/test_harness.h"

using namespace cfdx::core;
using namespace cfdx::testing;

int main() {
    run_case("pressure_reuses_only_matching_factors", [] {
        UmfpackPressure solver;
        Vector b(2), x(2);
        auto check = [&](double diagonal, bool upper, double y) {
            SparseMatrix a(2, 2);
            a.push_back(0, 0, diagonal);
            a.push_back(upper ? 0 : 1, upper ? 1 : 0, 3.);
            a.push_back(1, 1, 2.);
            a.finalize();
            b(0) = diagonal + (upper ? 3.*y : 0.);
            b(1) = 2.*y + (upper ? 0. : 3.);
            auto result = solver.solve(a, b, x, 1e-12);
            EXPECT_TRUE(result.status == SolverStatus::CONVERGED);
            EXPECT_TRUE(std::abs(x(0)-1.) < 1e-12);
            EXPECT_TRUE(std::abs(x(1)-y) < 1e-12);
        };
        check(4., true, 2.);
        check(4., true, -1.);
        check(7., true, -1.);
        check(7., false, -1.);
        SparseMatrix singular(2, 2);
        singular.push_back(0, 0, 1.);
        singular.finalize();
        EXPECT_THROW(solver.solve(singular, b, x, 1e-12), std::runtime_error);
        check(7., false, 1.);
    });
    return run_all();
}
