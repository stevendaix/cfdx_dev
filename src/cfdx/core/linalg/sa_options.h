#pragma once
#include <cstddef>

namespace cfdx::core {

// Opt-in scalar smoothed aggregation. Chebyshev requires a caller-known
// positive (semi)definite operator on the compatible subspace.
struct SAOptions {
    std::size_t chebyshev_degree = 0;
    bool mis2_finest = false;
    bool normalized_strength = false;
    bool reuse_interpolation = false;

    bool active() const noexcept {
        return chebyshev_degree || mis2_finest || normalized_strength || reuse_interpolation;
    }
};

} // namespace cfdx::core
