#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace bfs {
// Symmetric reconstruction at x/h=-4. Lengths in mm (TH-03.json).
struct Strip { double distance_mm, width_mm; };
struct InletProfile {
    double exponent, correction, displacement, momentum;
    double velocity(double distance_mm) const {
        const double t = std::min(distance_mm / 19., 1.);
        return std::pow(t, exponent) * (1. + correction * (1. - t));
    }
};

inline InletProfile fit_cmp32(const std::vector<Strip>& half) {
    for (auto s : half)
        if (!(s.distance_mm > 0 && s.width_mm > 0) ||
            !std::isfinite(s.distance_mm) || !std::isfinite(s.width_mm))
            throw std::invalid_argument("Invalid inlet strip");
    // Enforce displacement analytically, then solve for momentum thickness.
    auto profile = [&](double exponent) {
        double base = 0, slope = 0;
        for (auto s : half) {
            const double t = std::min(s.distance_mm / 19., 1.);
            const double u = std::pow(t, exponent);
            base += (1.-u) * s.width_mm;
            slope += u * (1.-t) * s.width_mm;
        }
        if (!(slope > 0)) throw std::invalid_argument("Unresolved inlet layer");
        InletProfile p{exponent, (base - 2.7)/slope, 0, 0};
        for (auto s : half) {
            const double u = p.velocity(s.distance_mm);
            p.displacement += (1.-u) * s.width_mm;
            p.momentum += u * (1.-u) * s.width_mm;
        }
        return p;
    };
    double lo = 0.05, hi = 0.5;
    for (int i = 0; i < 55; ++i) {
        const double mid = (lo + hi)/2.;
        if (profile(mid).momentum > 1.9) lo = mid;
        else hi = mid;
    }
    const auto p = profile((lo + hi)/2.);
    if (!(std::abs(p.momentum - 1.9) < 1e-10 && std::abs(p.displacement - 2.7) < 1e-10 &&
          p.correction > -1 && p.correction <= p.exponent))
        throw std::invalid_argument("Cannot match CMP32 moments on this inlet grid");
    return p;
}
} // namespace bfs
