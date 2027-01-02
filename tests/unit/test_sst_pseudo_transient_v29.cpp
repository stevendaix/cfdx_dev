#include "cfdx/physics/sst_solver.h"
#include "cfdx/physics/sst_pseudo_transient_v29.h"
#include "cfdx/physics/sst_openfoam_weighted_owner_v29.h"
#include "common/test_harness.h"
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>
using namespace cfdx::physics;
using namespace cfdx::testing;

namespace {
ScalarEquation two_cell(double b0=2.,double b1=8.) {
    ScalarEquation q;
    q.matrix=cfdx::core::SparseMatrix(2,2);
    q.matrix.push_back(0,0,4.);
    q.matrix.push_back(0,1,-1.);
    q.matrix.push_back(1,0,-2.);
    q.matrix.push_back(1,1,5.);
    q.matrix.finalize();
    q.rhs=cfdx::core::Vector(2,0.);
    q.rhs(0)=b0;q.rhs(1)=b1;
    q.diagonal={4.,5.};
    return q;
}
double coeff(const ScalarEquation& q,int i,int j) {
    for (auto p=q.matrix.row_offsets_data()[i];p<q.matrix.row_offsets_data()[i+1];++p)
        if (q.matrix.columns_data()[p]==static_cast<std::uint32_t>(j))
            return q.matrix.values_data()[p];
    return 0.;
}
}
int main() {
    run_case("v29_pseudo_time_adds_local_mass_and_preserves_stationary_root",[]{
        auto eq=two_cell();
        cfdx::core::Vector old(2,0.);old(0)=1.;old(1)=2.;
        auto a=sst_add_local_pseudo_time_v29(eq,old,0.5);
        EXPECT_TRUE(a.shifted_rows==2 && a.skipped_wall_rows==0);
        EXPECT_NEAR(coeff(eq,0,0),12.,1e-13);
        EXPECT_NEAR(coeff(eq,1,1),15.,1e-13);
        EXPECT_NEAR(coeff(eq,0,1),-1.,1e-13);
        EXPECT_NEAR(eq.rhs(0),10.,1e-13);
        EXPECT_NEAR(eq.rhs(1),28.,1e-13);
        // F(x*)=0 implies (A+M)x*=b+Mx*: the fixed point is unchanged.
        EXPECT_NEAR(coeff(eq,0,0)*old(0)+coeff(eq,0,1)*old(1)-eq.rhs(0),0.,1e-13);
        EXPECT_NEAR(coeff(eq,1,0)*old(0)+coeff(eq,1,1)*old(1)-eq.rhs(1),0.,1e-13);
    });
    run_case("v29_wall_owner_row_is_not_given_pseudo_mass",[]{
        auto eq=two_cell();
        cfdx::core::Vector old(2,1.);
        auto a=sst_add_local_pseudo_time_v29(eq,old,1.,{0,1});
        EXPECT_TRUE(a.shifted_rows==1 && a.skipped_wall_rows==1);
        EXPECT_NEAR(coeff(eq,0,0),8.,1e-13);
        EXPECT_NEAR(coeff(eq,1,1),5.,1e-13);
        EXPECT_NEAR(eq.rhs(1),8.,1e-13);
    });
    run_case("v29_invalid_pseudo_mass_is_transactional",[]{
        auto eq=two_cell();
        const auto original=eq;
        cfdx::core::Vector old(2,1.);
        old(1)=std::numeric_limits<double>::infinity();
        EXPECT_THROW(sst_add_local_pseudo_time_v29(eq,old,0.5),std::invalid_argument);
        EXPECT_NEAR(coeff(eq,0,0),coeff(original,0,0),0.);
        EXPECT_NEAR(eq.rhs(0),original.rhs(0),0.);
        EXPECT_THROW(sst_add_local_pseudo_time_v29(eq,old,0.),std::invalid_argument);
    });
    run_case("v29_pseudo_mass_cached_diagonal_overflow_is_transactional",[]{
        auto q=two_cell();
        const double max=std::numeric_limits<double>::max();
        const auto* columns=q.matrix.columns_data();
        for (auto k=q.matrix.row_offsets_data()[1];k<q.matrix.row_offsets_data()[2];++k)
            if (columns[k]==1) q.matrix.values_data()[k]=0.25*max;
        // The two stored diagonal representations are finite but the
        // cached diagonal update alone would overflow.
        q.diagonal[1]=0.9*max;
        const auto original=q;
        cfdx::core::Vector old(2,0.);
        EXPECT_THROW(sst_add_local_pseudo_time_v29(q,old,1.),std::invalid_argument);
        for (std::size_t row=0; row<2; ++row) {
            EXPECT_NEAR(q.rhs(row),original.rhs(row),0.);
            EXPECT_NEAR(q.diagonal[row],original.diagonal[row],0.);
            for (std::size_t col=0; col<2; ++col)
                EXPECT_NEAR(coeff(q,row,col),coeff(original,row,col),0.);
        }
    });
    run_case("v29_pseudo_mass_cached_diagonal_must_equal_csr_on_shifted_rows",[]{
        cfdx::core::Vector old(2,1.);
        for (double cfl : {0.125,1.,16.}) for (std::size_t row=0; row<2; ++row) {
            for (double stale : {2.,8.,std::nextafter(row==0 ? 4. : 5.,
                                                      std::numeric_limits<double>::infinity())}) {
                auto q=two_cell();q.diagonal[row]=stale;
                const auto before=q;
                EXPECT_THROW_WITH(sst_add_local_pseudo_time_v29(q,old,cfl),
                    std::invalid_argument,"inconsistent assembled diagonal");
                for (std::size_t i=0;i<2;++i) {
                    EXPECT_NEAR(q.rhs(i),before.rhs(i),0.);
                    EXPECT_NEAR(q.diagonal[i],before.diagonal[i],0.);
                    for (std::size_t j=0;j<2;++j)
                        EXPECT_NEAR(coeff(q,i,j),coeff(before,i,j),0.);
                }
            }
            // Fixed owner rows are not shifted, so stale cache there is
            // outside this operation's active-row contract.
            auto q=two_cell();q.diagonal[row]*=2.;
            const auto before=q;
            std::vector<unsigned char> mask(2,0); mask[row]=1;
            const auto audit=sst_add_local_pseudo_time_v29(q,old,cfl,mask);
            EXPECT_TRUE(audit.shifted_rows==1 && audit.skipped_wall_rows==1);
            EXPECT_NEAR(q.rhs(row),before.rhs(row),0.);
            EXPECT_NEAR(q.diagonal[row],before.diagonal[row],0.);
            for (std::size_t j=0;j<2;++j)
                EXPECT_NEAR(coeff(q,row,j),coeff(before,row,j),0.);
        }
    });
    run_case("v29_pseudo_mass_large_finite_diagonals_remain_valid",[]{
        auto q=two_cell();
        const double max=std::numeric_limits<double>::max();
        const auto* columns=q.matrix.columns_data();
        for (auto k=q.matrix.row_offsets_data()[1];k<q.matrix.row_offsets_data()[2];++k)
            if (columns[k]==1) q.matrix.values_data()[k]=0.25*max;
        q.diagonal[1]=0.25*max;
        cfdx::core::Vector old(2,0.);
        auto a=sst_add_local_pseudo_time_v29(q,old,1.);
        EXPECT_TRUE(a.shifted_rows==2);
        EXPECT_NEAR(q.diagonal[1],0.5*max,0.);
        EXPECT_NEAR(coeff(q,1,1),0.5*max,0.);
        EXPECT_NEAR(q.rhs(1),8.,0.);
    });
    run_case("v29_cfl_changes_only_after_physical_selection",[]{
        SSTV29PseudoTimeState a;
        EXPECT_NEAR(a.cfl,0.5,0.);
        a.selected(1.,0.8);
        EXPECT_NEAR(a.cfl,1.,1e-13);
        a.selected(1.,0.999);
        EXPECT_NEAR(a.cfl,1.25,1e-13);
        a.rejected();
        EXPECT_NEAR(a.cfl,0.625,1e-13);
        EXPECT_THROW(a.selected(1.,1.1),std::invalid_argument);
        EXPECT_NEAR(a.cfl,0.625,1e-13);
    });
    run_case("v29_openfoam_full_owner_eliminates_offcell_column",[]{
        auto q=two_cell();
        const auto a=sst_apply_weighted_owner_matrix_v29(
            q,{1,0},{3.,0.},{1.,0.});
        EXPECT_TRUE(a.full_rows==1 && a.eliminated_offdiagonals==1);
        EXPECT_NEAR(coeff(q,0,0),4.,0.);
        EXPECT_NEAR(coeff(q,0,1),0.,0.);
        EXPECT_NEAR(q.rhs(0),12.,1e-13);
        EXPECT_NEAR(coeff(q,1,0),0.,0.);
        EXPECT_NEAR(q.rhs(1),14.,1e-13);
        EXPECT_NEAR(coeff(q,1,1),5.,0.);
        // Original interior residual at x=[3, 14/5] is unchanged.
        EXPECT_NEAR(-2.*3.+5.*(14./5.)-8.,0.,1e-13);
    });
    run_case("v29_openfoam_fractional_weight_matches_fractional_setvalue",[]{
        EXPECT_NEAR(sst_v29_openfoam_wall_weight(0.1),0.,0.);
        EXPECT_NEAR(sst_v29_openfoam_wall_weight(.55),.5,1e-14);
        EXPECT_NEAR(sst_v29_openfoam_wall_weight(1.),1.,1e-14);
        auto q=two_cell();
        EXPECT_THROW(sst_apply_weighted_owner_matrix_v29(
            q,{1,0},{10.,0.},{.55,0.},true),std::invalid_argument);
        EXPECT_NEAR(coeff(q,0,0),4.,0.);
        auto a=sst_apply_weighted_owner_matrix_v29(
            q,{1,0},{10.,0.},{.55,0.},false);
        EXPECT_TRUE(a.partial_rows==1 && a.full_rows==0);
        EXPECT_NEAR(coeff(q,0,0),8.,1e-13);
        EXPECT_NEAR(q.rhs(0),42.,1e-12);
        EXPECT_NEAR(coeff(q,1,0),-2.,0.);
    });
    run_case("v29_weighted_matrix_rejects_bad_input_before_mutation",[]{
        auto q=two_cell();
        EXPECT_THROW(sst_apply_weighted_owner_matrix_v29(
            q,{1,0},{1.,0.},{2.,0.}),std::invalid_argument);
        EXPECT_NEAR(coeff(q,0,0),4.,0.);
        EXPECT_NEAR(q.rhs(0),2.,0.);
    });
    run_case("v29_full_owner_rhs_overflow_is_transactional",[]{
        auto q=two_cell();
        const auto original=q;
        EXPECT_THROW(sst_apply_weighted_owner_matrix_v29(
            q,{1,1},{std::numeric_limits<double>::max(),1.},{1.,1.}),
            std::invalid_argument);
        for (std::size_t row=0; row<2; ++row) {
            EXPECT_NEAR(q.rhs(row),original.rhs(row),0.);
            EXPECT_NEAR(q.diagonal[row],original.diagonal[row],0.);
            for (std::size_t col=0; col<2; ++col)
                EXPECT_NEAR(coeff(q,row,col),coeff(original,row,col),0.);
        }
    });
    run_case("v29_partial_owner_diagonal_overflow_is_transactional",[]{
        auto q=two_cell();
        const double large=0.75*std::numeric_limits<double>::max();
        const auto* columns=q.matrix.columns_data();
        for (auto k=q.matrix.row_offsets_data()[0];k<q.matrix.row_offsets_data()[1];++k)
            if (columns[k]==0) q.matrix.values_data()[k]=large;
        q.diagonal[0]=large;
        const auto original=q;
        EXPECT_THROW(sst_apply_weighted_owner_matrix_v29(
            q,{1,0},{0.125,0.},{.55,0.},false),std::invalid_argument);
        for (std::size_t row=0; row<2; ++row) {
            EXPECT_NEAR(q.rhs(row),original.rhs(row),0.);
            EXPECT_NEAR(q.diagonal[row],original.diagonal[row],0.);
            for (std::size_t col=0; col<2; ++col)
                EXPECT_NEAR(coeff(q,row,col),coeff(original,row,col),0.);
        }
    });
    run_case("v29_options_off_by_default_and_independent",[]{
        TurbulenceTransportControls c;c.model=TurbulenceModel::SST;
        EXPECT_TRUE(!c.sst_pseudo_transient_v29_experimental);
        EXPECT_TRUE(!c.sst_weighted_wall_matrix_v29_experimental);
        c.sst_pseudo_transient_v29_experimental=true;
        EXPECT_THROW(validate_turbulence_controls(c),std::invalid_argument);
        c.sst_jfnk_v22_experimental=true;
        validate_turbulence_controls(c);
        c.sst_weighted_wall_matrix_v29_experimental=true;
        EXPECT_THROW(validate_turbulence_controls(c),std::invalid_argument);
        c.sst_owner_consistent_projection_v21=true;
        validate_turbulence_controls(c);
    });
    run_case("v29_owner_cached_diagonal_must_equal_csr_on_active_rows",[]{
        // Exact witness on finite ordinary numbers: A00=4, cache=8,
        // target=3. Old full projection builds 4*x=24 while eliminating
        // the adjacent column at 3. Old partial penalty uses 8 instead of 4.
        // Both cases must fail before changing *any* row.
        for (double coverage : {0.55,1.}) for (double stale : {2.,8.,16.}) {
            for (std::size_t changed=0;changed<2;++changed) {
                auto q=two_cell();q.diagonal[changed]=stale;
                const auto before=q;
                EXPECT_THROW_WITH(sst_apply_weighted_owner_matrix_v29(
                    q,{1,1},{3.,2.},{coverage,coverage},false),
                    std::invalid_argument,"inconsistent assembled diagonal");
                for (std::size_t i=0;i<2;++i) {
                    EXPECT_NEAR(q.rhs(i),before.rhs(i),0.);
                    EXPECT_NEAR(q.diagonal[i],before.diagonal[i],0.);
                    for (std::size_t j=0;j<2;++j)
                        EXPECT_NEAR(coeff(q,i,j),coeff(before,i,j),0.);
                }
            }
        }
        // Mutating numeric CSR storage is legal for reassembly, but a
        // nonpositive/nonfinite actual diagonal cannot certify an owner.
        for (double bad : {0.,-4.,std::numeric_limits<double>::quiet_NaN(),
                           std::numeric_limits<double>::infinity()}) {
            auto q=two_cell();q.matrix.values_data()[0]=bad;
            EXPECT_THROW_WITH(sst_apply_weighted_owner_matrix_v29(
                q,{1,0},{3.,0.},{1.,0.}),std::invalid_argument,"inconsistent assembled diagonal");
            EXPECT_TRUE(q.rhs(0)==2. && q.rhs(1)==8. && q.diagonal[0]==4.);
            EXPECT_TRUE(coeff(q,0,1)==-1. && coeff(q,1,0)==-2.);
            if (std::isnan(bad)) EXPECT_TRUE(std::isnan(coeff(q,0,0)));
            else EXPECT_TRUE(coeff(q,0,0)==bad);
        }
        // A skipped row and an unmasked row do not consume their cached
        // diagonal in this operation. Preserve that existing no-op contract.
        auto skipped=two_cell();skipped.diagonal={8.,10.};
        const auto result=sst_apply_weighted_owner_matrix_v29(skipped,{1,0},{3.,0.},{0.1,0.});
        EXPECT_TRUE(result.skipped_rows==1 && result.full_rows==0 && result.partial_rows==0);
        EXPECT_TRUE(skipped.diagonal[0]==8. && skipped.diagonal[1]==10.);
        EXPECT_TRUE(coeff(skipped,0,0)==4. && coeff(skipped,1,1)==5.);
        EXPECT_TRUE(skipped.rhs(0)==2. && skipped.rhs(1)==8.);
    });
    run_case("v29_owner_rhs_zero_underflow_is_transactional_and_exact_subnormal_remains_valid",[]{
        // Both factors normal and strictly positive; their exact product is
        // 2^-1200, which cannot be represented in FP64. A finite zero is
        // not an admissible positive owner constraint.
        auto q=two_cell();
        const auto small=std::ldexp(1.,-600);
        q.matrix.values_data()[0]=small;q.diagonal[0]=small;
        const auto before=q;
        EXPECT_THROW_WITH(sst_apply_weighted_owner_matrix_v29(
            q,{1,0},{small,0.},{1.,0.}),std::invalid_argument,"fixed owner RHS underflow");
        EXPECT_TRUE(q.rhs(0)==before.rhs(0) && q.rhs(1)==before.rhs(1));
        EXPECT_TRUE(q.diagonal==before.diagonal);
        for (std::size_t i=0;i<2;++i) for (std::size_t j=0;j<2;++j)
            EXPECT_TRUE(coeff(q,i,j)==coeff(before,i,j));
        // A nonzero rounded subnormal RHS may also fix the wrong value.
        // d=minsub, target=1.5: tie-to-even gives RHS=2*minsub, x=2.
        const double denorm=std::numeric_limits<double>::denorm_min();
        for (double t : {1.25,1.5,1.75}) {
            auto lossy=two_cell();lossy.matrix.values_data()[0]=denorm;lossy.diagonal[0]=denorm;
            const auto prior=lossy;
            EXPECT_THROW_WITH(sst_apply_weighted_owner_matrix_v29(
                lossy,{1,0},{t,0.},{1.,0.}),std::invalid_argument,"fixed owner RHS underflow");
            EXPECT_TRUE(lossy.diagonal==prior.diagonal && lossy.rhs(0)==prior.rhs(0) && lossy.rhs(1)==prior.rhs(1));
            for (std::size_t i=0;i<2;++i) for (std::size_t j=0;j<2;++j)
                EXPECT_TRUE(coeff(lossy,i,j)==coeff(prior,i,j));
        }
        // Positive exact subnormal RHS is not blanket-rejected.
        auto valid=two_cell();
        valid.matrix.values_data()[0]=denorm;valid.diagonal[0]=denorm;
        const auto audit=sst_apply_weighted_owner_matrix_v29(valid,{1,0},{1.,0.},{1.,0.});
        EXPECT_TRUE(audit.full_rows==1 && audit.eliminated_offdiagonals==1);
        EXPECT_TRUE(coeff(valid,0,0)==denorm && valid.rhs(0)==denorm);
        EXPECT_TRUE(valid.rhs(0)/coeff(valid,0,0)==1. && valid.rhs(1)==10.);
    });
    return run_all();
}
