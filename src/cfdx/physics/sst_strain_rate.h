#pragma once

#include "cfdx/core/numerics/gradient.h"
#include "cfdx/physics/finite_volume_transport.h"
#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <map>
#include <stdexcept>
#include <vector>

namespace cfdx::physics {

namespace sst_strain_detail {
inline std::uint64_t encoding(double x)
{
    std::uint64_t bits;
    static_assert(sizeof bits == sizeof x);
    std::memcpy(&bits, &x, sizeof bits);
    return bits;
}

inline double from_encoding(std::uint64_t bits)
{
    double x;
    std::memcpy(&x, &bits, sizeof x);
    return x;
}

// Compare weight*|S|^2 against (p+q)^2, without rounding shear sums.
// weight=4 lets us compare at a midpoint whose half-ULP is unrepresentable.
inline int compare_strain_square(const std::array<double, 9>& g, double p,
                                 double q = 0.0, bool double_strain = false)
{
    static_assert(std::numeric_limits<double>::is_iec559 &&
                  std::numeric_limits<double>::digits == 53 &&
                  std::numeric_limits<double>::max_exponent == 1024 &&
                  std::numeric_limits<double>::min_exponent == -1021);
    // Signed base-2^16 digits in units of 2^-2252. Decode stored
    // coefficients as integers so DAZ cannot discard their subnormal bits.
    using I = std::int64_t;
    const I weight = double_strain ? 4 : 1;
    constexpr I radix = 65536;
    constexpr std::uint64_t fraction_mask = (std::uint64_t{1} << 52) - 1;
    std::array<I, 270> bins{};
    const auto product = [&](double x, double y, I weight) {
        const auto xb = encoding(x), yb = encoding(y);
        const auto xe = static_cast<int>((xb >> 52) & 2047);
        const auto ye = static_cast<int>((yb >> 52) & 2047);
        const I a = static_cast<I>((xb & fraction_mask) + (xe ? (std::uint64_t{1} << 52) : 0));
        const I b = static_cast<I>((yb & fraction_mask) + (ye ? (std::uint64_t{1} << 52) : 0));
        if (a == 0 || b == 0) return;
        const int ex = xe ? xe - 1022 : -1021;
        const int ey = ye ? ye - 1022 : -1021;
        const unsigned shift = static_cast<unsigned>(ex + ey + 2146);
        if ((xb ^ yb) >> 63) weight = -weight;
        const I unit = weight * (I{1} << (shift % 16));
        for (unsigned i = 0; i < 4; ++i)
            for (unsigned j = 0; j < 4; ++j)
                bins[shift / 16 + i + j] +=
                    unit * ((a >> (16 * i)) & 65535) * ((b >> (16 * j)) & 65535);
    };
    const auto pair = [&](double x, double y, I sign) {
        product(x, x, sign);
        product(y, y, sign);
        product(x, y, 2 * sign);
    };
    for (unsigned i : {0u, 4u, 8u}) product(g[i], g[i], 2 * weight);
    pair(g[1], g[3], weight);
    pair(g[2], g[6], weight);
    pair(g[5], g[7], weight);
    pair(p, q, -1);

    // Low to high, using mathematical floor even for negative values.
    I carry = 0;
    bool nonzero = false;
    for (const I bin : bins) {
        const I v = bin + carry;
        nonzero |= (v % radix != 0);
        carry = v / radix - (v % radix < 0);
    }
    return carry < 0 ? -1 : (carry > 0 || nonzero ? 1 : 0);
}
// Exact low-end rounding even when DAZ/FTZ would erase a stored gradient or
// the result. Positive binary64 encodings are ordered; the search is
// bounded by a normal power of two, and compares original bits throughout.
inline double round_small_strain(const std::array<double, 9>& g)
{
    constexpr auto sign = std::uint64_t{1} << 63;
    const auto is_zero = [=](double x) { return (encoding(x) & ~sign) == 0; };
    const auto cancel = [&](double x, double y) {
        return (is_zero(x) && is_zero(y)) || (encoding(x) ^ encoding(y)) == sign;
    };
    if (is_zero(g[0]) && is_zero(g[4]) && is_zero(g[8]) &&
        cancel(g[1], g[3]) && cancel(g[2], g[6]) && cancel(g[5], g[7]))
        return 0.0;
    std::uint64_t lo = 0;
    // Put m=2^-1022. The caller's max rounded absolute term is below 8m.
    // DAZ can hide <m per operand (both hidden gives <2m); FTZ can hide
    // <m of an exact sum. Even allowing normal rounding, diagonals <8m
    // and exact shear sums <10m give |S| < sqrt(6*64+3*100)m < 32m.
    std::uint64_t hi = encoding(0x1p-1017);
    if (compare_strain_square(g, from_encoding(hi)) >= 0)
        throw std::invalid_argument("sst_strain_rate_magnitude: invalid low-end bracket");
    while (hi - lo > 1) {
        const auto mid = lo + (hi - lo) / 2;
        const int cmp = compare_strain_square(g, from_encoding(mid));
        if (cmp == 0) return from_encoding(mid);
        if (cmp < 0) hi = mid;
        else lo = mid;
    }
    const int rounding = std::fegetround();
    if (rounding == FE_DOWNWARD || rounding == FE_TOWARDZERO)
        return from_encoding(lo);
    if (rounding == FE_UPWARD)
        return from_encoding(hi);
    const int cmp = compare_strain_square(g, from_encoding(lo), from_encoding(hi), true);
    if (cmp > 0) return from_encoding(hi);
    if (cmp < 0) return from_encoding(lo);
    return from_encoding((lo & 1) == 0 ? lo : hi);
}
} // namespace sst_strain_detail


// Return the SST strain-rate magnitude |S| = sqrt(2 S_ij S_ij) from the
// nine components of grad(U), ordered as du_i/dx_j with j varying fastest.
inline double sst_strain_rate_magnitude(const std::array<double, 9>& grad_u)
{
    for (const double value : grad_u) {
        if (!std::isfinite(value))
            throw std::invalid_argument("sst_strain_rate_magnitude: non-finite velocity gradient");
    }

    const double sxx = grad_u[0];
    const double syy = grad_u[4];
    const double szz = grad_u[8];
    const double sxy = 0.5 * (grad_u[1] + grad_u[3]);
    const double sxz = 0.5 * (grad_u[2] + grad_u[6]);
    const double syz = 0.5 * (grad_u[5] + grad_u[7]);
    const double norm_squared = 2.0 * (
        sxx * sxx + syy * syy + szz * szz +
        2.0 * (sxy * sxy + sxz * sxz + syz * syz));
    constexpr double cap = std::numeric_limits<double>::max();
    // In a directed mode, overflow of an intermediate positive square
    // can saturate at max(); that is not a valid square for sqrt().
    // Keep the historical fast path for normal values in the default mode.
    if (norm_squared >= std::numeric_limits<double>::min() && norm_squared < cap)
        return std::sqrt(norm_squared);
    if (norm_squared == cap && std::fegetround() == FE_TONEAREST)
        return std::sqrt(norm_squared);

    // Scaling preserves a representable magnitude when its square overflows
    // or underflows. Use the paired shear sums directly: halving a tiny
    // shear before scaling can round it away even when |S| is nonzero.
    const std::array<double, 6> terms{
        sxx, syy, szz, grad_u[1] + grad_u[3],
        grad_u[2] + grad_u[6], grad_u[5] + grad_u[7]};
    double scale = 0.0;
    for (const double value : terms)
        scale = std::max(scale, std::abs(value));
    // Below this bound a subnormal input/result may be flushed by hardware,
    // or a rounded intermediate may cross the directed-rounding boundary.
    // The normal fast path and larger scaled fallback remain unchanged.
    if (scale < 0x1p-1019)
        return sst_strain_detail::round_small_strain(grad_u);
    if (!std::isfinite(scale))
        throw std::invalid_argument("sst_strain_rate_magnitude: strain-rate magnitude overflow");
    double scaled_square = 0.0;
    for (std::size_t i = 0; i < terms.size(); ++i) {
        const double ratio = terms[i] / scale;
        scaled_square += (i < 3 ? 2.0 : 1.0) * ratio * ratio;
    }
    const double magnitude = scale * std::sqrt(scaled_square);
    // Resolve the high-end boundary from the original gradient, including
    // residual shear cancellation that was rounded in the scaled seed.
    if (scale >= 0x1p1021) {
        const int cmp = sst_strain_detail::compare_strain_square(grad_u, cap);
        if (cmp > 0)
            throw std::invalid_argument("sst_strain_rate_magnitude: strain-rate magnitude overflow");
        if (cmp == 0) return cap;
        // A rounded product at infinity is a seed, not proof of overflow.
        double x = std::isfinite(magnitude) ? magnitude : cap;
        const int rounding = std::fegetround();
        const bool downward = rounding == FE_DOWNWARD || rounding == FE_TOWARDZERO;
        const bool upward = rounding == FE_UPWARD;
        for (;;) {
            const int side = sst_strain_detail::compare_strain_square(grad_u, x);
            if (side == 0) return x;
            const double y = std::nextafter(x, side < 0 ? 0.0 : cap);
            if (downward || upward) {
                const int next_side = sst_strain_detail::compare_strain_square(grad_u, y);
                if (next_side == 0) return y;
                if (next_side != side)
                    return upward ? (side < 0 ? x : y) : (side < 0 ? y : x);
                x = y;
                continue;
            }
            const int mid = sst_strain_detail::compare_strain_square(grad_u, x, (y - x) / 2.0);
            if (mid == 0)
                return std::fmod(x / std::abs(y - x), 2.0) == 0.0 ? x : y;
            if (mid != side) return x;
            x = y;
        }
    }
    if (!std::isfinite(magnitude))
        throw std::invalid_argument("sst_strain_rate_magnitude: strain-rate magnitude overflow");
    return magnitude;
}

// Compute the cell-centred SST strain-rate magnitude from the production
// velocity field using the baseline Gauss gradient operator. The gradient
// operator's existing boundary treatment is preserved, not replaced here.
inline cfdx::core::Field<double, cfdx::core::Location::CELL>
compute_sst_strain_rate(
    const cfdx::core::Field<double, cfdx::core::Location::CELL>& velocity,
    const cfdx::core::Mesh& mesh)
{
    using namespace cfdx::core;
    if (velocity.dimension() != 3 || velocity.size() != mesh.n_cells())
        throw std::invalid_argument("compute_sst_strain_rate: velocity must be a 3-component cell field");

    const GeometryCache geometry = make_geometry_cache(mesh);
    Field<double, Location::CELL> u(mesh.n_cells(), "u", "m/s", 1);
    Field<double, Location::CELL> v(mesh.n_cells(), "v", "m/s", 1);
    Field<double, Location::CELL> w(mesh.n_cells(), "w", "m/s", 1);
    for (std::size_t cell = 0; cell < mesh.n_cells(); ++cell) {
        for (std::size_t component = 0; component < 3; ++component) {
            if (!std::isfinite(velocity.component_data(component)[cell]))
                throw std::invalid_argument("compute_sst_strain_rate: non-finite velocity");
        }
        u(cell) = velocity.component_data(0)[cell];
        v(cell) = velocity.component_data(1)[cell];
        w(cell) = velocity.component_data(2)[cell];
    }
    const auto grad_u = compute_gradient_gauss(u, mesh, geometry);
    const auto grad_v = compute_gradient_gauss(v, mesh, geometry);
    const auto grad_w = compute_gradient_gauss(w, mesh, geometry);

    Field<double, Location::CELL> strain(
        mesh.n_cells(), "sst_strain_rate", "1/s", 1);
    for (std::size_t cell = 0; cell < mesh.n_cells(); ++cell) {
        const std::array<double, 9> grad{
            grad_u.component_data(0)[cell], grad_u.component_data(1)[cell],
            grad_u.component_data(2)[cell], grad_v.component_data(0)[cell],
            grad_v.component_data(1)[cell], grad_v.component_data(2)[cell],
            grad_w.component_data(0)[cell], grad_w.component_data(1)[cell],
            grad_w.component_data(2)[cell]};
        strain(cell) = sst_strain_rate_magnitude(grad);
    }
    return strain;
}


// Compute SST strain rate with explicit fixed-value velocity boundaries. The
// map is keyed by mesh patch name and contains the prescribed (Ux, Uy, Uz).
// Patches absent from the map use zero-gradient extrapolation, matching the
// production velocity-boundary contract; EMPTY extrusion faces are excluded.
// This overload is intended for production coupling, where boundary values must
// influence the strain invariant used by the SST closure.
inline cfdx::core::Field<double, cfdx::core::Location::CELL>
compute_sst_strain_rate_with_boundary_values(
    const cfdx::core::Field<double, cfdx::core::Location::CELL>& velocity,
    const cfdx::core::Mesh& mesh,
    const std::map<std::string, std::array<double, 3>>& fixed_boundary_values)
{
    using namespace cfdx::core;
    if (velocity.dimension() != 3 || velocity.size() != mesh.n_cells())
        throw std::invalid_argument(
            "compute_sst_strain_rate_with_boundary_values: velocity must be a 3-component cell field");

    for (const auto& [patch_name, values] : fixed_boundary_values) {
        (void)patch_name;
        for (const double value : values) {
            if (!std::isfinite(value))
                throw std::invalid_argument(
                    "compute_sst_strain_rate_with_boundary_values: non-finite boundary velocity");
        }
    }
    for (std::size_t cell = 0; cell < mesh.n_cells(); ++cell) {
        for (std::size_t component = 0; component < 3; ++component) {
            if (!std::isfinite(velocity.component_data(component)[cell]))
                throw std::invalid_argument(
                    "compute_sst_strain_rate_with_boundary_values: non-finite velocity");
        }
    }

    const FvGeometry geometry = build_fv_geometry(mesh);
    const std::size_t n_faces = mesh.n_faces();
    const std::size_t n_patches = mesh.boundary().n_patches();
    std::vector<std::size_t> face_patch(n_faces, n_patches);
    std::map<std::string, PatchType> patch_types;
    for (std::size_t patch = 0; patch < n_patches; ++patch) {
        const auto& boundary_patch = mesh.boundary().patch(patch);
        if (!patch_types.emplace(boundary_patch.name, boundary_patch.type).second)
            throw std::invalid_argument(
                "compute_sst_strain_rate_with_boundary_values: duplicate boundary patch name");
        for (const auto face : boundary_patch.face_ids) {
            if (face >= n_faces)
                throw std::invalid_argument(
                    "compute_sst_strain_rate_with_boundary_values: patch face out of range");
            if (face_patch[face] != n_patches)
                throw std::invalid_argument(
                    "compute_sst_strain_rate_with_boundary_values: face belongs to multiple patches");
            face_patch[face] = patch;
        }
    }
    for (const auto& [patch_name, values] : fixed_boundary_values) {
        (void)values;
        const auto found = patch_types.find(patch_name);
        if (found == patch_types.end())
            throw std::invalid_argument(
                "compute_sst_strain_rate_with_boundary_values: fixed-value boundary references an unknown patch");
        if (found->second == PatchType::EMPTY)
            throw std::invalid_argument(
                "compute_sst_strain_rate_with_boundary_values: EMPTY patches cannot prescribe velocity values");
    }

    const auto gradient_component = [&](std::size_t component) {
        Field<double, Location::CELL> scalar(
            mesh.n_cells(), "velocity_component", "m/s", 1);
        for (std::size_t cell = 0; cell < mesh.n_cells(); ++cell)
            scalar(cell) = velocity.component_data(component)[cell];
        ScalarBoundaryConditions boundary;
        for (const auto& entry : fixed_boundary_values)
            boundary[entry.first] = {ScalarBoundaryType::FIXED_VALUE,
                                     entry.second[component], 0.0};
        return compute_boundary_aware_wls_gradient(
            scalar, mesh, geometry, boundary);
    };

    const auto grad_u = gradient_component(0);
    const auto grad_v = gradient_component(1);
    const auto grad_w = gradient_component(2);
    Field<double, Location::CELL> strain(
        mesh.n_cells(), "sst_strain_rate", "1/s", 1);
    for (std::size_t cell = 0; cell < mesh.n_cells(); ++cell) {
        const std::array<double, 9> grad{
            grad_u.component_data(0)[cell], grad_u.component_data(1)[cell],
            grad_u.component_data(2)[cell], grad_v.component_data(0)[cell],
            grad_v.component_data(1)[cell], grad_v.component_data(2)[cell],
            grad_w.component_data(0)[cell], grad_w.component_data(1)[cell],
            grad_w.component_data(2)[cell]};
        strain(cell) = sst_strain_rate_magnitude(grad);
    }
    return strain;
}

} // namespace cfdx::physics
