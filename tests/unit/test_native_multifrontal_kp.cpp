#include "cfdx/core/linalg/native_multifrontal_kp.h"
#include "common/test_harness.h"

using namespace cfdx::core;
using namespace cfdx::testing;

SparseMatrix fixture(double d, bool extra = false) {
    SparseMatrix a(4,4);
    for (std::size_t i=0;i<4;++i) {
        a.push_back(i,i,d+0.125*static_cast<double>(i));
        if (i) a.push_back(i,i-1,-1.0);
        if (i+1<4) a.push_back(i,i+1,-0.5);
    }
    if (extra) a.push_back(3,0,-0.25);
    a.finalize();
    return a;
}

bool native_kp_certificate_links_across_translation_units();

int main() {
    run_case("Kp certificate links across translation units", [] {
        EXPECT_TRUE(native_kp_certificate_links_across_translation_units());
    });
    run_case("minimum degree is deterministic on a star and postpones the hub", [] {
        using namespace native_multifrontal_detail;
        CSR a{5,{0,5,7,9,11,13},{0,1,2,3,4,0,1,0,2,0,3,0,4},Vec(13,1)};
        const auto order=small_exact_degree_order(a);
        EXPECT_TRUE((order==std::vector<Index>{1,2,3,0,4}));
        EXPECT_TRUE(small_exact_degree_order(a)==order);
    });
    run_case("opt-in minimum degree retains the exact Kp certificate and cache", [] {
        NativeMultifrontalKp solver(true);
        const auto a=fixture(4.0,true);
        Vector rhs(4,1.0),x(4,-2.0);
        for(int i=0;i<2;++i){
            const auto result=solver.solve(a,rhs,x,1e-10);
            EXPECT_TRUE(result.status==SolverStatus::CONVERGED);
            EXPECT_TRUE(solver.diagnostics().relative_residual_upper<=1e-10L);
            EXPECT_TRUE(solver.diagnostics().forward_bound<=1e-8L);
        }
        EXPECT_TRUE(solver.symbolic_builds()==1);
        EXPECT_TRUE(solver.numeric_builds()==1);
    });
    run_case("minimum degree limit cannot publish or silently switch methods", [] {
        NativeMultifrontalKp solver(true);
        const auto n=NativeMultifrontalKp::max_minimum_degree_rows+1;
        SparseMatrix a(n,n);
        for(std::size_t i=0;i<n;++i)a.push_back(i,i,1.0);
        a.finalize();
        Vector rhs(n,1.0),x(n,-2.0);
        solver.solve(a,rhs,x,1e-10);
        EXPECT_TRUE(solver.diagnostics().refusal==NativeKpRefusal::RESOURCE_LIMIT);
        for(std::size_t i=0;i<n;++i)EXPECT_NEAR(x(i),-2.0,0.0);
    });
    run_case("Kp certified, symbolic and numeric reuse have distinct keys", [] {
        const auto first=fixture(4.0);
        const auto second=fixture(4.5);
        const auto third=fixture(5.0,true);
        Vector rhs(4);
        for (std::size_t i=0;i<4;++i) rhs(i)=1.0+static_cast<double>(i);
        NativeMultifrontalKp solver;
        Vector x(4,-2.0);
        for (auto a : {first,first,second,third}) {
            const auto result=solver.solve(a,rhs,x,1e-10);
            EXPECT_TRUE(result.status==SolverStatus::CONVERGED);
            EXPECT_TRUE(result.residual_relative<=1e-10);
            EXPECT_TRUE(solver.diagnostics().refusal==NativeKpRefusal::NONE);
            EXPECT_TRUE(solver.diagnostics().forward_bound<=1e-8L);
            EXPECT_TRUE(solver.diagnostics().relative_residual_upper<=1e-10L);
            EXPECT_TRUE(!solver.used_delayed_pivots());
            const auto ax=a.matvec(x);
            for (std::size_t i=0;i<4;++i) EXPECT_NEAR(ax[i],rhs(i),1e-12);
        }
        EXPECT_TRUE(solver.symbolic_builds()==2);
        EXPECT_TRUE(solver.numeric_builds()==3);
    });
    run_case("a delayed pivot passes only after both solution checks", [] {
        SparseMatrix a(2,2);
        a.push_back(0,0,100.0);a.push_back(0,1,-40.0);
        a.push_back(1,0,-0.5);a.push_back(1,1,1.0);a.finalize();
        NativeMultifrontalKp solver;
        Vector x(2,7.0),b(2,1.0);
        EXPECT_TRUE(solver.solve(a,b,x,1e-10).status==SolverStatus::CONVERGED);
        EXPECT_TRUE(solver.used_delayed_pivots());
        const auto ax=a.matvec(x);
        EXPECT_NEAR(ax[0],1.0,1e-12);
        EXPECT_NEAR(ax[1],1.0,1e-12);
    });
    run_case("singular and uncertified systems do not publish a candidate", [] {
        SparseMatrix a(2,2);
        a.push_back(0,0,1.0);a.push_back(0,1,-1.0);
        a.push_back(1,0,-1.0);a.push_back(1,1,1.0);a.finalize();
        NativeMultifrontalKp solver;
        Vector x(2,7.0),b(2,1.0);
        EXPECT_TRUE(solver.solve(a,b,x,1e-10).status==SolverStatus::NOT_APPLICABLE);
        EXPECT_TRUE(x(0)==7.0 && x(1)==7.0);
        EXPECT_TRUE(solver.diagnostics().refusal==NativeKpRefusal::UNSTABLE_PIVOT);
        SparseMatrix weak(2,2);
        weak.push_back(0,1,1.0);weak.push_back(1,0,2.0);weak.finalize();
        EXPECT_TRUE(solver.solve(weak,b,x,1e-10).status==SolverStatus::NOT_APPLICABLE);
        EXPECT_TRUE(solver.used_delayed_pivots());
        EXPECT_TRUE(solver.diagnostics().refusal==NativeKpRefusal::UNCERTIFIED_FORWARD_ERROR);
        EXPECT_TRUE(x(0)==7.0 && x(1)==7.0);
    });
    run_case("unattainable residual cannot return an accepted nested status", [] {
        auto a=fixture(4.0);
        NativeMultifrontalKp solver;
        Vector x(4,7.0),b(4,1.0);
        b(0)=1.25;
        EXPECT_TRUE(solver.solve(a,b,x,1e-30).status==SolverStatus::NOT_APPLICABLE);
        EXPECT_TRUE(solver.diagnostics().refusal==NativeKpRefusal::CONSERVATIVE_RESIDUAL_BUDGET);
        EXPECT_TRUE(solver.diagnostics().relative_residual_upper>1e-30L);
        for (std::size_t i=0;i<4;++i) EXPECT_TRUE(x(i)==7.0);
    });
    run_case("noncanonical or oversize input is rejected without publication", [] {
        NativeMultifrontalKp solver;
        Vector x(4,2.0),b(4,1.0);
        auto changing=fixture(4.0);
        changing.columns_data()[0]=99;
        EXPECT_TRUE(solver.solve(changing,b,x,1e-10).status==SolverStatus::NOT_APPLICABLE);
        EXPECT_TRUE(solver.symbolic_builds()==0);
        EXPECT_TRUE(solver.diagnostics().refusal==NativeKpRefusal::INVALID_INPUT);
        EXPECT_TRUE(x(0)==2.0);
        const auto extent=NativeMultifrontalKp::max_rows+1;
        SparseMatrix oversize(extent,extent);
        Vector large_x(extent,3.0),large_rhs(extent,0.0);
        EXPECT_TRUE(solver.solve(oversize,large_rhs,large_x,1e-10).status==
                    SolverStatus::NOT_APPLICABLE);
        EXPECT_TRUE(large_x(0)==3.0);
        EXPECT_TRUE(solver.diagnostics().refusal==NativeKpRefusal::RESOURCE_LIMIT);
    });
    return run_all();
}
