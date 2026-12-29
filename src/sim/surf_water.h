#pragma once
#include <algorithm>
#include <cmath>

namespace tl {

// Solver data at one source. A missing sample (negative coverage) permits
// offline scenes and sources beyond the active area to use the sea-state model.
struct SurfWater {
    float coverage = -1;
    float surfacePerM2 = 0, submergedPerM2 = 0;
    float gasDepthM = 0, tkeM2S2 = 0, depthM = 0;
    bool valid() const {
        return coverage >= 0 && coverage <= 1 && surfacePerM2 >= 0 && submergedPerM2 >= 0 &&
               gasDepthM >= 0 && tkeM2S2 >= 0 && depthM >= 0 &&
               std::isfinite(surfacePerM2+submergedPerM2+gasDepthM+tkeM2S2+depthM);
    }
    float radiusM() const {
        if (gasDepthM <= 0 || submergedPerM2 <= 0) return 0;
        return std::clamp(std::cbrt(0.2387324146f*gasDepthM/submergedPerM2),1e-5f,2e-3f);
    }
};

// Interpolate extensive quantities first. A tiny shallow remnant should not
// receive the same weight as a whole breaking wave in the neighbouring tile.
struct SurfWaterSum {
    double cells = 0, wet = 0, surface = 0, submerged = 0, gas = 0, tke = 0, depth = 0;
    SurfWaterSum& add(const SurfWaterSum& v, double w) {
        cells += w*v.cells; wet += w*v.wet; surface += w*v.surface;
        submerged += w*v.submerged; gas += w*v.gas; tke += w*v.tke; depth += w*v.depth;
        return *this;
    }
    SurfWater mean() const {
        if (!(cells > 0) || !(wet >= 0 && wet <= cells)) return {};
        if (wet == 0) return SurfWater{0};
        SurfWater result{float(wet/cells),float(surface/wet),float(submerged/wet),
                         float(gas/wet),float(tke/wet),float(depth/wet)};
        return result.valid() ? result : SurfWater{};
    }
};

} // namespace tl
