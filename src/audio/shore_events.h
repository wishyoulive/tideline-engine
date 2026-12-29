#pragma once
#include "audio/audio.h"
#include "audio/rock_mesh.h"

namespace tl {

struct ShoreAudioSample {
    float wetness = 0, bedChange = 0, coverage = 0, activity = -1;
};

// Sample the already reduced coast_tiles.slang shore image on the game thread.
// Tiles are cell-centred. Clamp interpolation at the edge, fall back outside it.
inline ShoreAudioSample sampleShoreAudio(const float* tiles, float x, float z) {
    constexpr int nx = SHORE_NX / 32, nz = SHORE_NZ / 32;
    float u = (x-SHORE_X0) / (32*SHORE_CELL), v = (z-SHORE_Z0) / (32*SHORE_CELL);
    if (!tiles || !(u >= 0 && v >= 0 && u < nx && v < nz)) return {};
    u = std::max(0.0f,u-0.5f);
    v = std::max(0.0f,v-0.5f);
    int i = int(u), j = int(v);
    float s[4]{};
    for (int a = 0; a <= 1; ++a) for (int b = 0; b <= 1; ++b) {
        const float* t = tiles + 4*(std::min(j+b,nz-1)*nx + std::min(i+a,nx-1));
        float weight = (a ? u-i : 1-(u-i)) * (b ? v-j : 1-(v-j));
        if (!(t[3] >= 0 && t[3] <= 1024)) return {};
        for (int k = 0; k < 4; ++k) {
            if (!std::isfinite(t[k])) return {};
            s[k] += weight*t[k];
        }
    }
    float coverage = s[3]/1024;
    // Channel B is mean foam + 0.25 * wetness over inundated cells.
    return {clampf(s[0],0,1), clampf(s[1],-0.5f,0.5f), coverage,
            clampf(4*s[2],0,1) * std::min(1.0f,coverage*8)};
}

inline void applyShoreContact(FootstepContact& foot, const MaterialRec& mat,
                              const ShoreAudioSample& sample, float ground, float sea) {
    foot.grainDiameterM = mat.p[1].y;
    foot.grainDensityKgM3 = mat.p[4].w;
    uint32_t flags = uint32_t(mat.p[5].x);
    foot.rockiness = (flags & MF_ROCK) ? 1.0f : (flags & MF_GRAVEL) ? 0.45f : 0.0f;
    if (!(flags & MF_ROCK)) ground += sample.bedChange;
    float capillary = clampf(1 - (ground-sea)/0.12f,0,1);
    foot.moisture = std::max(capillary, sample.wetness);
    foot.waterDepthM = std::max(0.0f,sea-ground);
    foot.compaction = clampf(0.15f + 0.55f*foot.moisture - sample.bedChange,0,1);
}

} // namespace tl
