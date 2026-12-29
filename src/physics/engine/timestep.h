#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>

namespace tl::phys {

// Consume whole ticks only. Retain the fractional tick even on overloaded frames.
// The tolerance allows roundoff from repeated subtraction at integral boundaries.
inline int consumeTicks(double& remainder, double elapsed, double interval,
                        int limit, uint64_t* dropped = nullptr) {
    if (!(elapsed > 0) || !std::isfinite(elapsed) || !(interval > 0) ||
        !std::isfinite(interval) || limit <= 0) return 0;
    const double total = elapsed + remainder;
    const double ticks = total / interval;
    if (!std::isfinite(ticks)) return 0;
    const double count = std::floor(ticks + 1e-10);
    remainder = std::max(0.0, total - count * interval);
    if (count > limit && dropped) {
        const double lost = count - limit;
        constexpr uint64_t max = std::numeric_limits<uint64_t>::max();
        *dropped = lost >= double(max - *dropped) ? max : *dropped + uint64_t(lost);
    }
    return int(std::min(count, double(limit)));
}

// Fraction of a sphere displaced below a horizontal free surface, by cap volume.
inline double submergedFraction(double surfaceY, double centerY, double radius) {
    const double t = std::clamp(0.5 + 0.5 * (surfaceY - centerY) / radius, 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

} // namespace tl::phys
