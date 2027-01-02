// M0.8-T01 — Tests for SparseMatrix (CSR)\n// Includes assembly-order and storage-invariant regressions.

#include "cfdx/core/linalg/sparse_matrix.h"
#include "cfdx/core/linalg/vector.h"
#include "cfdx/core/linalg/preconditioner.h"
#include "common/test_harness.h"
#include <limits>

using namespace cfdx::core;
using namespace cfdx::testing;

int main() {
    run_case("sparse_matrix_default", []() {
        SparseMatrix A;
        EXPECT_TRUE(A.n_rows() == 0);
        EXPECT_TRUE(A.n_cols() == 0);
        EXPECT_TRUE(A.nnz() == 0);
    });

    run_case("sparse_matrix_explicit", []() {
        SparseMatrix A(3, 3);
        EXPECT_TRUE(A.n_rows() == 3);
        EXPECT_TRUE(A.n_cols() == 3);
    });

    run_case("sparse_matrix_push_back", []() {
        SparseMatrix A(2, 2);
        A.push_back(0, 0, 1.0);
        A.push_back(0, 1, 2.0);
        A.push_back(1, 1, 3.0);
        A.finalize();
        EXPECT_TRUE(A.nnz() == 3);
        EXPECT_TRUE(A(0, 0) == 1.0);
        EXPECT_TRUE(A(0, 1) == 2.0);
        EXPECT_TRUE(A(1, 1) == 3.0);
        EXPECT_TRUE(A(1, 0) == 0.0);
    });

    run_case("numeric_csr_refresh_retains_storage_and_rejects_bad_candidate", []() {
        const std::vector<SparseMatrix::Index> offsets{0,2,4}, columns{0,1,0,1};
        auto A=SparseMatrix::from_sorted_csr(2,2,offsets,columns,{4.,-1.,-1.,4.});
        const auto* values=A.values_data();
        const auto* rows=A.row_offsets_data();
        const auto* cols=A.columns_data();
        A.replace_sorted_csr_values(offsets,columns,{5.,-2.,-2.,5.});
        EXPECT_TRUE(A.values_data()==values && A.row_offsets_data()==rows &&
                    A.columns_data()==cols);
        EXPECT_TRUE(A(0,0)==5. && A(1,0)==-2.);
        EXPECT_THROW(A.replace_sorted_csr_values(offsets,columns,
            {8.,-2.,-2.,std::numeric_limits<double>::quiet_NaN()}),std::invalid_argument);
        EXPECT_THROW(A.replace_sorted_csr_values(offsets,{1,0,0,1},
            {8.,-2.,-2.,8.}),std::invalid_argument);
        EXPECT_TRUE(A(0,0)==5. && A(1,1)==5.);
        EXPECT_TRUE(A.is_consistent());
    });

    run_case("sparse_matrix_consistent", []() {
        SparseMatrix A(2, 2);
        A.push_back(0, 0, 1.0);
        A.push_back(1, 1, 2.0);
        A.finalize();
        EXPECT_TRUE(A.is_consistent());
    });

    run_case("sparse_matrix_row_out_of_range", []() {
        SparseMatrix A(2, 2);
        EXPECT_THROW(A.push_back(5, 0, 1.0), std::out_of_range);
    });

    run_case("sparse_matrix_col_out_of_range", []() {
        SparseMatrix A(2, 2);
        EXPECT_THROW(A.push_back(0, 5, 1.0), std::out_of_range);
    });

    run_case("sparse_matrix_matvec", []() {
        // A = [1 2 0]
        //     [0 0 3]
        SparseMatrix A(2, 3);
        A.push_back(0, 0, 1.0);
        A.push_back(0, 1, 2.0);
        A.push_back(1, 2, 3.0);
        A.finalize();

        Vector x(3);
        x(0) = 1.0;
        x(1) = 2.0;
        x(2) = 3.0;

        auto y = A.matvec(x);
        EXPECT_TRUE(y.size() == 2);
        EXPECT_TRUE(y[0] == 1.0 * 1.0 + 2.0 * 2.0);  // 5.0
        EXPECT_TRUE(y[1] == 3.0 * 3.0);               // 9.0
    });

    run_case("sparse_matrix_matvec_transpose", []() {
        SparseMatrix A(2, 3);
        A.push_back(0, 0, 1.0);
        A.push_back(0, 1, 2.0);
        A.push_back(1, 2, 3.0);
        A.finalize();

        Vector x(2);
        x(0) = 1.0;
        x(1) = 2.0;

        auto y = A.matvec_transpose(x);
        EXPECT_TRUE(y.size() == 3);
        EXPECT_TRUE(y[0] == 1.0 * 1.0);  // 1.0
        EXPECT_TRUE(y[1] == 2.0 * 1.0);  // 2.0
        EXPECT_TRUE(y[2] == 3.0 * 2.0);  // 6.0
    });

    run_case("sparse_matrix_clear", []() {
        SparseMatrix A(2, 2);
        A.push_back(0, 0, 1.0);
        A.push_back(1, 1, 2.0);
        A.finalize();
        A.clear();
        EXPECT_TRUE(A.nnz() == 0);
        EXPECT_TRUE(A.is_consistent());
    });

    run_case("sparse_matrix_transpose_dimension_mismatch", []() {
        SparseMatrix A(2, 3);
        A.push_back(0, 0, 1.0);
        A.push_back(1, 2, 2.0);
        A.finalize();

        Vector wrong(3);
        EXPECT_THROW(A.matvec_transpose(wrong), std::runtime_error);
    });

    run_case("sparse_matrix_csr_row_offsets_and_transpose_are_exact", []() {
        SparseMatrix A(3, 2);
        A.push_back(0, 0, 2.0);
        A.push_back(0, 1, -1.0);
        A.push_back(1, 0, 4.0);
        A.push_back(2, 1, 3.0);
        A.finalize();

        EXPECT_TRUE(A.is_consistent());
        EXPECT_TRUE(A.nnz() == 4);
        EXPECT_TRUE(A.row_offsets_data()[0] == 0);
        EXPECT_TRUE(A.row_offsets_data()[1] == 2);
        EXPECT_TRUE(A.row_offsets_data()[2] == 3);
        EXPECT_TRUE(A.row_offsets_data()[3] == 4);

        Vector x(2);
        x(0) = 5.0;
        x(1) = 7.0;
        const auto y = A.matvec(x);
        EXPECT_NEAR(y[0], 3.0, 1e-14);
        EXPECT_NEAR(y[1], 20.0, 1e-14);
        EXPECT_NEAR(y[2], 21.0, 1e-14);

        Vector xt(3);
        xt(0) = 11.0;
        xt(1) = -2.0;
        xt(2) = 3.0;
        const auto yt = A.matvec_transpose(xt);
        EXPECT_NEAR(yt[0], 14.0, 1e-14);
        EXPECT_NEAR(yt[1], -2.0, 1e-14);
    });

    run_case("sparse_matrix_finalize_reorders_out_of_order_rows_and_columns", []() {
        SparseMatrix A(3, 4);
        A.push_back(2, 3, 30.0);
        A.push_back(0, 2, 2.0);
        A.push_back(1, 3, 13.0);
        A.push_back(0, 0, 1.0);
        A.push_back(2, 1, 21.0);
        A.push_back(1, 0, 10.0);
        A.finalize();
        EXPECT_TRUE(A.is_consistent());
        EXPECT_TRUE(A.row_offsets_data()[1] == 2);
        EXPECT_TRUE(A.row_offsets_data()[2] == 4);
        EXPECT_TRUE(A.row_offsets_data()[3] == 6);
        EXPECT_TRUE(A(0, 0) == 1.0);
        EXPECT_TRUE(A(0, 2) == 2.0);
        EXPECT_TRUE(A(1, 0) == 10.0);
        EXPECT_TRUE(A(1, 3) == 13.0);
    });

    run_case("sparse_matrix_duplicate_entries_accumulate_consistently", []() {
        SparseMatrix A(1, 2);
        A.push_back(0, 0, 1.5);
        A.push_back(0, 0, 2.5);
        A.push_back(0, 1, -1.0);
        A.finalize();
        EXPECT_TRUE(A.is_consistent());
        EXPECT_TRUE(A.nnz() == 2); // duplicate (0,0) assembled exactly once
        EXPECT_NEAR(A(0, 0), 4.0, 1e-14);
        Vector x(2);
        x(0) = 2.0;
        x(1) = 3.0;
        EXPECT_NEAR(A.matvec(x)[0], 5.0, 1e-14);
    });

    run_case("duplicate_diagonal_does_not_desynchronize_jacobi_and_operator", []() {
        // A unique-CSR contract is essential: the old Jacobi used the first
        // diagonal (2), while A*x used the sum of both contributions (4).
        SparseMatrix A(2, 2);
        A.push_back(1, 1, 8.0);
        A.push_back(0, 0, 2.0);
        A.push_back(0, 1, -1.0);
        A.push_back(0, 0, 2.0);
        A.push_back(1, 0, -1.0);
        A.finalize();
        EXPECT_TRUE(A.is_consistent());
        EXPECT_TRUE(A.nnz() == 4);
        JacobiPreconditioner M;
        EXPECT_TRUE(M.setup(A));
        Vector r(2, 0.0), z(2, 0.0);
        r(0) = 4.0; r(1) = 8.0;
        EXPECT_TRUE(M.apply(r, z));
        EXPECT_NEAR(z(0), 1.0, 1e-14);
        EXPECT_NEAR(z(1), 1.0, 1e-14);
        EXPECT_TRUE(A.row_offsets_data()[1] == 2);
        EXPECT_TRUE(A.columns_data()[0] == 0 && A.columns_data()[1] == 1);
    });
    run_case("duplicate_assembly_cancellation_and_overflow_are_explicit", []() {
        SparseMatrix cancellation(1, 1);
        cancellation.push_back(0, 0, 1e100);
        cancellation.push_back(0, 0, -1e100);
        cancellation.push_back(0, 0, 3.0);
        cancellation.finalize();
        EXPECT_TRUE(cancellation.is_consistent());
        EXPECT_TRUE(cancellation.nnz() == 1);
        EXPECT_NEAR(cancellation(0, 0), 3.0, 0.0);

        SparseMatrix overflow(1, 1);
        overflow.push_back(0, 0, std::numeric_limits<double>::max());
        overflow.push_back(0, 0, std::numeric_limits<double>::max());
        EXPECT_THROW(overflow.finalize(), std::overflow_error);
        // Still unfinalized after a failed consolidation. No partial CSR.
        EXPECT_TRUE(overflow.nnz() == 2);
    });

    run_case("jacobi_failed_numeric_update_preserves_previous_inverse", []() {
        SparseMatrix A(2, 2);
        A.push_back(0, 0, 2.0);
        A.push_back(1, 1, 4.0);
        A.finalize();
        JacobiPreconditioner M;
        EXPECT_TRUE(M.setup(A));
        Vector r(2, 0.0), z(2, 0.0);
        r(0) = 4.0; r(1) = 8.0;
        EXPECT_TRUE(M.apply(r, z));
        EXPECT_NEAR(z(0), 2.0, 0.0);
        EXPECT_NEAR(z(1), 2.0, 0.0);
        SparseMatrix invalid(2, 2);
        invalid.push_back(0, 0, 1.0);
        invalid.push_back(1, 1, 0.0);
        invalid.finalize();
        EXPECT_TRUE(!M.update_values(invalid));
        EXPECT_TRUE(M.apply(r, z));
        EXPECT_NEAR(z(0), 2.0, 0.0);
        EXPECT_NEAR(z(1), 2.0, 0.0);
        SparseMatrix underflow(2, 2);
        underflow.push_back(0, 0, std::numeric_limits<double>::denorm_min());
        underflow.push_back(1, 1, 4.0);
        underflow.finalize();
        EXPECT_TRUE(!M.update_values(underflow));
        EXPECT_TRUE(M.apply(r, z));
        EXPECT_NEAR(z(0), 2.0, 0.0);
        EXPECT_NEAR(z(1), 2.0, 0.0);
    });

    run_case("sparse_matrix_finalize_is_idempotent", []() {
        SparseMatrix A(1, 2);
        A.push_back(0, 1, 2.0);
        A.push_back(0, 0, 1.0);
        A.finalize();
        A.finalize();
        EXPECT_TRUE(A.is_consistent());
        EXPECT_TRUE(A(0, 0) == 1.0);
    });

    run_case("sparse_matrix_rejects_nonfinite_assembly_value", []() {
        SparseMatrix A(1, 1);
        EXPECT_THROW(A.push_back(0, 0, std::nan("")), std::invalid_argument);
        EXPECT_THROW(A.push_back(0, 0, std::numeric_limits<double>::infinity()), std::invalid_argument);
    });

    run_case("sparse_matrix_rejects_push_after_finalize", []() {
        SparseMatrix A(1, 1);
        A.push_back(0, 0, 1.0);
        A.finalize();
        EXPECT_THROW(A.push_back(0, 0, 2.0), std::logic_error);
    });

    run_case("sparse_matrix_detects_mutated_nonfinite_storage", []() {
        SparseMatrix A(1, 1);
        A.push_back(0, 0, 1.0);
        A.finalize();
        A.values_data()[0] = std::nan("");
        EXPECT_FALSE(A.is_consistent());
    });

    run_case("sparse_matrix_clear_restores_empty_csr", []() {
        SparseMatrix A(3, 3);
        A.push_back(0, 0, 1.0);
        A.push_back(1, 1, 2.0);
        A.push_back(2, 2, 3.0);
        A.finalize();
        A.clear();

        EXPECT_TRUE(A.n_rows() == 3);
        EXPECT_TRUE(A.n_cols() == 3);
        EXPECT_TRUE(A.nnz() == 0);
        EXPECT_TRUE(A.row_offsets_data()[0] == 0);
        EXPECT_TRUE(A.row_offsets_data()[1] == 0);
        EXPECT_TRUE(A.row_offsets_data()[2] == 0);
        EXPECT_TRUE(A.row_offsets_data()[3] == 0);
        EXPECT_TRUE(A.is_consistent());
    });

    return run_all();
}
