#pragma once

#include "cfdx/core/linalg/linear_operator.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

namespace cfdx::core {

// T_k((theta-lambda)/delta) / T_k(theta/delta), including the
// exceptional first step T_2 = 2 t T_1 - T_0. No division by delta.
inline double chebyshev_step(double theta, double delta, std::size_t k,
                             double& alpha) {
    if (!k) {
        alpha = 1.0 / theta;
        return 0.0;
    }
    const double shift = (k == 1 ? 0.5 : 0.25) * (delta * alpha) * delta;
    alpha = 1.0 / (theta - shift);
    return shift * alpha;
}

class ChebyshevSmoother {
public:
    struct Controls {
        std::size_t degree = 2;
        double lambda_min = 0.05;
        double lambda_max = 0.0; // <= 0: estimate from operator
        double damping = 1.0;
        std::size_t spectral_iterations = 8;
    };

    ChebyshevSmoother() = default;

    explicit ChebyshevSmoother(const Controls& controls) : c_(controls)
    {
        validate_controls();
    }

    void apply(const LinearOperatorBase& A,
               const Vector& rhs,
               Vector& x) const
    {
        if (rhs.size() != A.rows() || A.rows() != A.cols())
            throw std::invalid_argument("Chebyshev dimension mismatch");
        if (&rhs == &x) {
            const Vector saved_rhs = rhs;
            apply(A, saved_rhs, x);
            return;
        }
        if (x.size() != rhs.size()) {
            x.resize(rhs.size());
            x.fill(0.0);
        }

        const double lmax =
            c_.lambda_max > 0.0 ? c_.lambda_max : estimate_lambda_max(A);
        validate_spectrum(lmax);

        // Preserve the usual FP64 recurrence. Scale extreme spectra before
        // forming the midpoint or its reciprocal; both can overflow even
        // though the polynomial correction itself is representable.
        const double largest = std::numeric_limits<double>::max();
        const bool scaled = lmax > largest - c_.lambda_min || lmax < 8.0 / largest;
        const double divisor = scaled ? lmax : 1.0;
        const double upper = lmax / divisor;
        const double lower = c_.lambda_min / divisor;
        const double theta = 0.5 * (upper + lower);
        const double delta = 0.5 * (upper - lower);
        Vector r(rhs.size());
        Vector Ar(rhs.size());
        Vector xprev(x);

        double alpha = 1.0 / theta;
        double beta = 0.0;
        for (std::size_t k = 0; k < c_.degree; ++k) {
            A.apply(x, Ar);
            for (std::size_t i = 0; i < rhs.size(); ++i)
                r(i) = rhs(i) - Ar(i);

            beta = chebyshev_step(theta, delta, k, alpha);

            bool scaled_correction = scaled;
            if (!scaled && c_.damping != 1.0) {
                const int exponent = std::ilogb(c_.damping) + std::ilogb(alpha);
                // Borderline exponents use the exact same scaled fallback.
                scaled_correction = exponent < std::numeric_limits<double>::min_exponent - 1 ||
                    exponent >= std::numeric_limits<double>::max_exponent - 1;
            }
            if (scaled_correction) {
                for (std::size_t i = 0; i < rhs.size(); ++i) {
                    const double old = x(i);
                    const double update = scaled_update(r(i), alpha, c_.damping, divisor);
                    x(i) += update + beta * (x(i) - xprev(i));
                    xprev(i) = old;
                }
            } else {
                const double damped_alpha = c_.damping * alpha;
                for (std::size_t i = 0; i < rhs.size(); ++i) {
                    const double old = x(i);
                    x(i) += damped_alpha * r(i) + beta * (x(i) - xprev(i));
                    xprev(i) = old;
                }
            }
        }
    }

    double lambda_max(const LinearOperatorBase& A) const
    {
        return c_.lambda_max > 0.0 ? c_.lambda_max : estimate_lambda_max(A);
    }

private:
    static double scaled_update(double residual, double alpha, double damping,
                                double scale)
    {
        if (!std::isfinite(residual)) return residual;
        int er = 0, ea = 0, ed = 0, es = 0;
        const double mr = std::frexp(residual, &er);
        const double ma = std::frexp(alpha, &ea);
        const double md = std::frexp(damping, &ed);
        const double ms = std::frexp(scale, &es);
        return std::scalbn((mr * ma * md) / ms, er + ea + ed - es);
    }

    void validate_controls() const
    {
        if (c_.degree == 0 || !(c_.lambda_min > 0.0) ||
            !(c_.lambda_max >= 0.0) || !(c_.damping > 0.0) ||
            !std::isfinite(c_.damping) || c_.spectral_iterations == 0)
            throw std::invalid_argument("invalid Chebyshev controls");
    }

    void validate_spectrum(double lmax) const
    {
        if (!(lmax >= c_.lambda_min) || !std::isfinite(lmax))
            throw std::invalid_argument("invalid Chebyshev spectrum");
    }

    double estimate_lambda_max(const LinearOperatorBase& A) const
    {
        // A constant seed lies in the kernel of a Neumann Laplacian.
        Vector q(A.cols(), 1.0);
        for (std::size_t i = 0; i < q.size(); ++i)
            q(i) = (i % 2 ? -1.0 : 1.0) * (1.0 + (i % 13) / 13.0);
        Vector Aq(A.rows());
        const double norm0 = q.norm2();
        if (!(norm0 > 0.0)) throw std::invalid_argument("empty Chebyshev operator");
        for (std::size_t i = 0; i < q.size(); ++i) q(i) /= norm0;

        double estimate = c_.lambda_min;
        for (std::size_t iter = 0; iter < c_.spectral_iterations; ++iter) {
            A.apply(q, Aq);
            const double norm = Aq.norm2();
            if (!std::isfinite(norm)) throw std::invalid_argument("nonfinite spectrum");
            if (!(norm > 0.0))
                return c_.lambda_min;
            estimate = std::max(estimate, std::abs(q.dot(Aq)));
            for (std::size_t i = 0; i < q.size(); ++i)
                q(i) = Aq(i) / norm;
        }
        return std::max(estimate, c_.lambda_min);
    }

    Controls c_{};
};

} // namespace cfdx::core
