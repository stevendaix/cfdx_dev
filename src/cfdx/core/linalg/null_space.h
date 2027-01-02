#pragma once

#include "cfdx/core/linalg/sparse_matrix.h"
#include "cfdx/core/linalg/vector.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace cfdx::core {

/// Orthonormal basis and projector for known null modes of a linear operator.
/// This mirrors the useful core of PETSc MatNullSpace without introducing a
/// PETSc dependency. Incompatible right-hand sides are detected, never fixed
/// silently.
class NullSpaceProjector {
public:
    explicit NullSpaceProjector(std::vector<Vector> basis)
        : dimension_(basis.empty() ? 0 : basis.front().size()) {
        if (basis.empty() || dimension_ == 0)
            throw std::invalid_argument("null space basis must not be empty");

        basis_.reserve(basis.size());
        for (auto vector : basis) {
            if (vector.size() != dimension_)
                throw std::invalid_argument("null space basis dimension mismatch");
            if (!vector.is_valid())
                throw std::invalid_argument("null space basis contains non-finite values");
            double input_norm = stable_norm(vector);
            if (!(input_norm > 0.0))
                throw std::invalid_argument("null space basis contains a zero vector");

            // The supplied mode represents a direction, not a magnitude.
            // Avoid losing that direction when its norm overflows or is
            // subnormal and normal rounding would destroy normalization.
            // Keep the existing arithmetic for ordinary representable norms.
            if (!std::isfinite(input_norm) ||
                input_norm < std::numeric_limits<double>::min()) {
                const double scale = vector.norm_inf();
                if (!(scale > 0.0) || !std::isfinite(scale))
                    throw std::invalid_argument("null space basis has invalid scale");
                for (std::size_t i = 0; i < dimension_; ++i)
                    vector(i) /= scale;
                input_norm = stable_norm(vector);
                if (!(input_norm > 0.0) || !std::isfinite(input_norm))
                    throw std::invalid_argument("null space basis has invalid scaled norm");
            }

            // Two modified Gram-Schmidt passes limit loss of orthogonality for
            // user-provided near-null-space vectors.
            for (int pass = 0; pass < 2; ++pass) {
                for (const auto& accepted : basis_) {
                    const double coefficient = vector.dot(accepted);
                    for (std::size_t i = 0; i < dimension_; ++i)
                        vector(i) -= coefficient * accepted(i);
                }
            }
            const double norm = stable_norm(vector);
            const double threshold = 64.0 * std::numeric_limits<double>::epsilon() *
                                     std::sqrt(static_cast<double>(dimension_)) *
                                     input_norm;
            if (!(norm > threshold) || !std::isfinite(norm))
                throw std::invalid_argument("null space basis is linearly dependent");
            const double inverse_norm = 1.0 / norm;
            if (std::isfinite(inverse_norm)) vector *= inverse_norm;
            else {
                for (std::size_t i = 0; i < dimension_; ++i)
                    vector(i) /= norm;
            }
            if (!vector.is_valid())
                throw std::invalid_argument("null space basis normalization is non-finite");
            basis_.push_back(std::move(vector));
        }
    }

    static NullSpaceProjector constant(std::size_t dimension) {
        if (dimension == 0)
            throw std::invalid_argument("constant null space requires a positive dimension");
        return NullSpaceProjector({Vector(dimension, 1.0)});
    }

    std::size_t dimension() const noexcept { return dimension_; }
    std::size_t basis_size() const noexcept { return basis_.size(); }
    const std::vector<Vector>& basis() const noexcept { return basis_; }

    void remove(Vector& vector) const {
        check_vector(vector);
        for (const auto& mode : basis_) {
            const double coefficient = vector.dot(mode);
            for (std::size_t i = 0; i < dimension_; ++i)
                vector(i) -= coefficient * mode(i);
        }
    }

    void remove(std::vector<double>& vector) const {
        if (vector.size() != dimension_)
            throw std::invalid_argument("null space projection dimension mismatch");
        for (const auto value : vector)
            if (!std::isfinite(value))
                throw std::invalid_argument("cannot project a non-finite vector");
        for (const auto& mode : basis_) {
            double coefficient = 0.0;
            for (std::size_t i = 0; i < dimension_; ++i)
                coefficient += vector[i] * mode(i);
            for (std::size_t i = 0; i < dimension_; ++i)
                vector[i] -= coefficient * mode(i);
        }
    }

    double component_norm(const Vector& vector) const {
        check_vector(vector);
        double squared = 0.0;
        for (const auto& mode : basis_) {
            const double coefficient = vector.dot(mode);
            squared += coefficient * coefficient;
        }
        return std::sqrt(std::max(0.0, squared));
    }

    bool is_compatible(const Vector& rhs,
                       double relative_tolerance = 1e-12,
                       double absolute_tolerance = 1e-14) const {
        if (!(relative_tolerance >= 0.0) || !std::isfinite(relative_tolerance) ||
            !(absolute_tolerance >= 0.0) || !std::isfinite(absolute_tolerance))
            throw std::invalid_argument("null space compatibility tolerances must be finite and non-negative");
        const double threshold = absolute_tolerance + relative_tolerance * rhs.norm2();
        return component_norm(rhs) <= threshold;
    }

    double operator_residual(const SparseMatrix& matrix) const {
        if (matrix.n_rows() != dimension_ || matrix.n_cols() != dimension_)
            throw std::invalid_argument("null space operator dimension mismatch");

        // The relative certificate must be invariant under a common nonzero
        // scaling of A, even when its unscaled Frobenius norm is not representable.
        static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==8,
                      "null space certificate requires IEEE binary64");
        constexpr std::uint64_t magnitude = UINT64_C(0x7fffffffffffffff);
        constexpr std::uint64_t implicit = UINT64_C(0x0010000000000000);
        const auto bits = [](double x) {
            std::uint64_t u;
            std::memcpy(&u, &x, sizeof(u));
            return u;
        };
        std::uint64_t max_bits = 0;
        bool has_subnormal = false;
        double scale = 0.0;
        for (std::size_t k = 0; k < matrix.nnz(); ++k) {
            const double value = matrix.values_data()[k];
            if (!std::isfinite(value))
                throw std::invalid_argument("null space operator contains non-finite values");
            const auto abs_bits = bits(value) & magnitude;
            max_bits = std::max(max_bits, abs_bits);
            has_subnormal |= abs_bits - std::uint64_t{1} < implicit - std::uint64_t{1};
        }
        if (max_bits == 0) return 0.0;
        std::memcpy(&scale, &max_bits, sizeof(scale));
        const auto evaluate = [&](const auto& ratio) {
            double matrix_norm = 0.0;
            for (std::size_t k = 0; k < matrix.nnz(); ++k)
                matrix_norm = std::hypot(matrix_norm, ratio(matrix.values_data()[k]));
            double worst = 0.0;
            const auto* row = matrix.row_offsets_data();
            const auto* col = matrix.columns_data();
            const auto* val = matrix.values_data();
            for (const auto& mode : basis_) {
                double product_norm = 0.0;
                for (std::size_t i = 0; i < dimension_; ++i) {
                    double product = 0.0;
                    for (std::size_t k = row[i]; k < row[i + 1]; ++k)
                        product += ratio(val[k]) * mode(col[k]);
                    product_norm = std::hypot(product_norm, product);
                }
                const double relative = product_norm / matrix_norm;
                if (!std::isfinite(relative))
                    return std::numeric_limits<double>::infinity();
                worst = std::max(worst, relative);
            }
            return worst;
        };
        if (!has_subnormal)
            return evaluate([scale](double value) { return value / scale; });
        int normal_exponent = 0;
        const double normal_fraction = max_bits >= implicit
            ? std::frexp(scale, &normal_exponent) : 1.0;
        const auto normalized = [&](double value) {
            const auto repr = bits(value);
            const auto mag = repr & magnitude;
            if (mag >= implicit) return value / scale;
            const auto integer = static_cast<double>(mag);
            const auto abs_ratio = max_bits < implicit
                ? integer / static_cast<double>(max_bits)
                : std::ldexp(integer / normal_fraction, -1074 - normal_exponent);
            return repr != mag ? -abs_ratio : abs_ratio;
        };
        return evaluate(normalized);
    }

    bool is_null_space(const SparseMatrix& matrix,
                       double relative_tolerance = 1e-12) const {
        if (!(relative_tolerance >= 0.0) || !std::isfinite(relative_tolerance))
            throw std::invalid_argument("null space operator tolerance must be finite and non-negative");
        return operator_residual(matrix) <= relative_tolerance;
    }

private:
    static double stable_norm(const Vector& vector) {
        double norm = 0.0;
        for (std::size_t i = 0; i < vector.size(); ++i)
            norm = std::hypot(norm, vector(i));
        return norm;
    }

    void check_vector(const Vector& vector) const {
        if (vector.size() != dimension_)
            throw std::invalid_argument("null space projection dimension mismatch");
        if (!vector.is_valid())
            throw std::invalid_argument("cannot project a non-finite vector");
    }

    std::size_t dimension_ = 0;
    std::vector<Vector> basis_;
};

} // namespace cfdx::core
