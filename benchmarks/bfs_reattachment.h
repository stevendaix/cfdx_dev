#pragma once
#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <vector>

namespace bfs {
struct WallSample { double x, tau; };
struct Crossing { double left, right; std::optional<double> point; };

// Same signed crossing and zero plateau convention as the TH-03 diagnostic.
inline std::optional<Crossing> reattachment(std::vector<WallSample> samples) {
    if (samples.size() < 4) throw std::invalid_argument("Too few downstream wall samples");
    for (const auto& s : samples)
        if (!std::isfinite(s.x) || !std::isfinite(s.tau) || s.x < 0)
            throw std::invalid_argument("Invalid downstream wall sample");
    std::sort(samples.begin(), samples.end(), [](auto a, auto b) { return a.x < b.x; });
    for (std::size_t i = 1; i < samples.size(); ++i)
        if (samples[i].x == samples[i-1].x)
            throw std::invalid_argument("Duplicate downstream wall coordinate");
    std::optional<std::size_t> negative;
    for (std::size_t i = 0; i < samples.size(); ++i) {
        const auto& b = samples[i];
        if (b.tau < 0) negative = i;
        if (b.tau <= 0 || !negative) continue;
        const auto j = *negative;
        const auto& a = samples[j];
        if (i == j + 1) {
            const double scale = std::max(-a.tau, b.tau);
            const double weight = (-a.tau/scale) / (b.tau/scale - a.tau/scale);
            return Crossing{a.x, b.x, a.x + weight * (b.x - a.x)};
        }
        Crossing zeros{samples[j+1].x, samples[i-1].x, std::nullopt};
        if (i == j + 2) zeros.point = zeros.left;
        return zeros;
    }
    return std::nullopt;
}
} // namespace bfs
