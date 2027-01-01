#pragma once

#include <algorithm>

namespace tl::phys {

// At nominal generation 0.25 and 65% surface allocation, a fully
// overturning breaker supplies a 3 mm column in about 0.41 seconds.
inline constexpr double coastalBreakerRate = 0.045;

// Gas is a column [m], count is areal density [1/m²]. Admit one parcel at
// its specified bubble volume. Clipping just one moment changes the radius
// of bubbles that were already present. Mirror in coast_gpu_sim.slang.
inline double admitFoam(double& gas, double& count, double offered, double radius,
                        double gasMax, double countMax) {
    const double v = 4.18879020478639 * radius * radius * radius;
    if (!(v > 0.0)) return 0.0;
    const double add = std::max(0.0, std::min({offered, gasMax-gas, (countMax-count)*v}));
    gas += add;
    count += add / v;
    return add;
}

} // namespace tl::phys
