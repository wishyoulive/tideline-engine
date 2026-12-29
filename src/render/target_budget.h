#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace tl {
constexpr uint64_t textureMiB = 1024ull * 1024;

struct TargetPlan {
    int vw, vh, rw, rh, bw, bh, shadow;
    bool staged=false, hasUI=true;
    uint64_t bytes() const {
        // Fixed images: ten RGBA32F coast grids, R32 elevation and RGBA8
        // material, footprints, heightfield, sky, cloud volume/noise, tile maps.
        constexpr uint64_t fixed = 132 * textureMiB + 3ull * 128 * 80 * 16 + 8ull * 8 * 8 * 16; // catchment, ground, minerals and weather
        return fixed + (staged ? 20ull : 12ull) * vw * vh + 12ull * rw * rh +
               16ull * bw * bh + 4ull * shadow * shadow;
    }
    uint64_t total(int width, int height) const {
        return bytes() + 4ull * width * height + (hasUI ? 4ull * width * height : 4);
    }
};

inline TargetPlan planTargets(int width, int height, double scale, double reflection,
                              double bloom, int shadow, uint64_t budget, int upscale=3, bool hasUI=true){
    shadow = 1 << int(std::round(std::log2(std::clamp(shadow, 512, 32768))));
    auto sizeAt = [&](double s){
        int w = std::max(32, int(std::lround(width * s)));
        int h = std::max(32, int(std::lround(height * s)));
        // Above 80% the extra image traffic can cost more than it saves.
        // A budget shortfall falls back to the single pass at the same scale.
        TargetPlan plan{w, h, std::max(2, int(w * reflection)), std::max(2, int(h * reflection)),
                        std::max(1, int(w * bloom)), std::max(1, int(h * bloom)), shadow,
                        upscale > 0 && w*5 <= width*4 && h*5 <= height*4, hasUI};
        if(plan.total(width,height)>budget) plan.staged=false;
        return plan;
    };
    scale = std::clamp(scale, 0.25, 1.0);
    auto fits = [&](double s){ return sizeAt(s).total(width, height) <= budget; };
    // Prefer a sharp primary view. Reduce oversized shadow maps and secondary
    // passes before sacrificing scene resolution. Never downsize physics or UI.
    while(shadow > 2048 && !fits(scale)) shadow /= 2;
    if(!fits(scale)) bloom = std::min(bloom, 0.25);
    if(!fits(scale)) reflection = std::min(reflection, 0.25);
    while(shadow > 512 && !fits(scale)) shadow /= 2;
    if(fits(scale)) return sizeAt(scale);
    double low = 0.25;
    for(int i = 0; i < 16; ++i){
        double mid = (low + scale) / 2;
        if(fits(mid)) low = mid; else scale = mid;
    }
    return sizeAt(low);
}

// A dead band and slow recovery keep isolated shader compilation stalls or
// shadow refreshes from causing repeated target reallocations.
struct AdaptiveScale {
    double limit = 1, average = 0;
    int frames = 0;

    void sample(double fps, double gpuMs, double current){
        if(fps <= 0){ *this = {}; return; }
        if(!(gpuMs > 0) || !std::isfinite(gpuMs)) return;
        average = average > 0 ? average * 0.90 + gpuMs * 0.10 : gpuMs;
        if(++frames < 45) return;
        frames = 0;
        double ratio = average * fps / 1000;
        if(ratio > 1.08){
            double desired = current / std::sqrt(ratio);
            limit = std::clamp(std::floor(desired * 16) / 16, 0.25, 1.0);
        } else if(ratio < 0.78){
            limit = std::min(1.0, limit + 1.0 / 16);
        }
    }
};
} // namespace tl
