#pragma once
#include <algorithm>
#include <cmath>

namespace tl {

// Fade the reliability of a finite solver window over its outermost tile.
// A dry cell inside the domain is a valid measurement, distinct from an
// offshore point where no measurements exist.
inline float surfWaterEdgeWeight(float tilesToEdge) {
    if (!(tilesToEdge > 0)) return 0;
    const float t = std::min(tilesToEdge,1.0f);
    return t*t*(3-2*t);
}

// Solver data at one source. A missing sample (negative coverage) permits
// offline scenes and sources beyond the active area to use the sea-state model.
struct SurfWater {
    float coverage = -1;
    float surfacePerM2 = 0, submergedPerM2 = 0;
    float gasDepthM = 0, tkeM2S2 = 0, depthM = 0;
    float confidence = 1;
    bool valid() const {
        return confidence >= 0 && confidence <= 1 && coverage >= 0 && coverage <= 1 && surfacePerM2 >= 0 && submergedPerM2 >= 0 &&
               gasDepthM >= 0 && tkeM2S2 >= 0 && depthM >= 0 &&
               std::isfinite(surfacePerM2+submergedPerM2+gasDepthM+tkeM2S2+depthM);
    }
    float weight() const { return valid() ? confidence : 0; }
    float radiusM() const {
        if (!valid() || gasDepthM <= 0 || submergedPerM2 <= 0) return 0;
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
    SurfWater mean(float confidence=1) const {
        if (!(confidence >= 0 && confidence <= 1) || !(cells > 0) || !(wet >= 0 && wet <= cells)) return {};
        if (wet == 0) return SurfWater{0,0,0,0,0,0,confidence};
        SurfWater result{float(wet/cells),float(surface/wet),float(submerged/wet),
                         float(gas/wet),float(tke/wet),float(depth/wet),confidence};
        return result.valid() ? result : SurfWater{};
    }
};

} // namespace tl
