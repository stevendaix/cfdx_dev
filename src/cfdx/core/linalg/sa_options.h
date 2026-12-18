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
    std::size_t coarse_direct_limit = 16;

    bool active() const noexcept {
        return chebyshev_degree || mis2_finest || normalized_strength || reuse_interpolation ||
               coarse_direct_limit != 16;
    }
};

} // namespace cfdx::core
