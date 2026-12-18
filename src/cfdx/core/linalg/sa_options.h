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
    // Extends existing MIS-2 to the second aggregation step, when enabled.
    bool mis2_second_level = false;

    bool active() const noexcept {
        return chebyshev_degree || mis2_finest || normalized_strength || reuse_interpolation ||
               coarse_direct_limit != 16 || mis2_second_level;
    }
};

} // namespace cfdx::core
