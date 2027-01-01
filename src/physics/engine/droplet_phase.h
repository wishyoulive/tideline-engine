#pragma once
#include <array>

namespace tl::phys {

// Unpolarised angular redistribution after the unresolved forward fraction
// has been folded into transmission. Units are inverse steradians.
struct DropletPhase {
    static constexpr int angles=256, radii=25;
    static constexpr std::array<double,3> wavelengths{615.e-9,550.e-9,465.e-9};
    // Each row spans 0 to pi inclusive. Row j has r_eff = 2^(j/4) µm.
    // RGB stores the three phase functions. Alpha is the mean of the
    // original asymmetry parameters before forward removal.
    using Sample=std::array<float,4>;
    using Table=std::array<Sample,angles*radii>;
    static const Table& table();
    static double asymmetry(double effectiveRadiusM);
};

} // namespace tl::phys
