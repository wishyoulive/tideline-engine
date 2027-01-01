#pragma once
#include "physics/engine/droplet_phase.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace tl {
constexpr uint64_t textureMiB = 1024ull * 1024;

struct SkyLayers {
    int w=0,h=0,rw=0,rh=0;
    bool operator==(const SkyLayers&) const = default;
    uint64_t bytes() const { return 8ull*w*h+8ull*rw*rh; }
};

struct TargetPlan {
    int vw, vh, rw, rh, bw, bh, shadow;
    bool staged=false, hasUI=true;
    SkyLayers clouds{};
    uint64_t bytes() const {
        // Fixed images: ten RGBA32F coast grids, R32 elevation and RGBA8
        // material, footprints, heightfield, sky, cloud volume/noise, tile maps.
        constexpr uint64_t fixed = 132 * textureMiB + 3ull * 128 * 80 * 16 + 8ull * 8 * 16 * 16; // catchment, ground, minerals and weather
        // Litter is an RGBA8 mip chain from 1024² through 32². Leave
        // space even when travelling from an empty chart into woodland.
        constexpr uint64_t litter = 4ull * (1024*1024*4-32*32)/3;
        return fixed + litter + sizeof(phys::DropletPhase::Table) +
               (staged ? 20ull : 12ull) * vw * vh + 12ull * rw * rh +
               16ull * bw * bh + 4ull * shadow * shadow + clouds.bytes();
    }
    uint64_t total(int width, int height) const {
        return bytes() + 4ull * width * height + (hasUI ? 4ull * width * height : 4);
    }
};

inline TargetPlan planTargets(int width, int height, double scale, double reflection,
                              double bloom, int shadow, uint64_t budget, int upscale=3, bool hasUI=true,
                              double minScale=0.25, double cloudScale=1){
    shadow = 1 << int(std::round(std::log2(std::clamp(shadow, 512, 32768))));
    auto sizeAt = [&](double s){
        int w = std::max(32, int(std::lround(width * s)));
        int h = std::max(32, int(std::lround(height * s)));
        // Above 80% the extra image traffic can cost more than it saves.
        // A budget shortfall falls back to the single pass at the same scale.
        TargetPlan plan{w, h, std::max(2, int(w * reflection)), std::max(2, int(h * reflection)),
                        std::max(1, int(w * bloom)), std::max(1, int(h * bloom)), shadow,
                        upscale > 0 && w*5 <= width*4 && h*5 <= height*4, hasUI};
        if(cloudScale>=0.25 && cloudScale<1 && w>=64 && h>=64){
            auto scaled=[&](int d){return int(std::ceil(d*cloudScale));};
            plan.clouds.w=scaled(w);
            plan.clouds.h=scaled(h);
            if(plan.rw>=64 && plan.rh>=64){
                plan.clouds.rw=scaled(plan.rw);
                plan.clouds.rh=scaled(plan.rh);
            }
            // If the extra targets do not fit, draw sky directly at native
            // scene resolution. Never displace the primary view or the UI.
            if(plan.total(width,height)>budget) plan.clouds={};
        }
        if(plan.total(width,height)>budget) plan.staged=false;
        return plan;
    };
    minScale=std::clamp(minScale,0.125,0.25);
    scale = std::clamp(scale, minScale, 1.0);
    auto fits = [&](double s){ return sizeAt(s).total(width, height) <= budget; };
    // Prefer a sharp primary view. Reduce oversized shadow maps and secondary
    // passes before sacrificing scene resolution. Never downsize physics or UI.
    while(shadow > 2048 && !fits(scale)) shadow /= 2;
    if(!fits(scale)) bloom = std::min(bloom, 0.25);
    if(!fits(scale)) reflection = std::min(reflection, 0.25);
    while(shadow > 512 && !fits(scale)) shadow /= 2;
    if(fits(scale)) return sizeAt(scale);
    double low = minScale;
    for(int i = 0; i < 16; ++i){
        double mid = (low + scale) / 2;
        if(fits(mid)) low = mid; else scale = mid;
    }
    return sizeAt(low);
}

// Act quickly when the initial load is excessive, then require sustained
// headroom to increase resolution. One median window ignores shader warmup,
// isolated shadow refreshes and occasional scheduler stalls.
struct AdaptiveScale {
    static constexpr int window=7;
    std::array<double,window> times{}, fixed{};
    double limit=1, floor=0.25, cap=1, fps=0;
    int width=0, height=0, frames=0, headroom=0;

    bool configure(int w,int h,double target,double upper){
        target=target>=1 ? std::min(target,144.0) : 0;
        upper=std::clamp(upper,0.25,1.0);
        if(w==width && h==height && target==fps && upper==cap) return false;
        width=w; height=h; fps=target; limit=cap=upper;
        frames=headroom=0;
        floor=0.25;
        if(fps>0){
            const double pixels=std::max(1.,double(w)*h);
            // Budget for a 720p first frame at 60 Hz, even on a 4K desktop.
            // Keep the HUD native and never reduce the coast grid or its dt.
            floor=std::clamp(std::sqrt(768.*432/pixels),0.125,cap);
            limit=std::clamp(std::sqrt(1280.*720*60/(pixels*fps)),floor,cap);
        }
        return true;
    }

    void sample(double gpuMs,double fixedMs,double current){
        if(fps<=0 || !(gpuMs>0) || !std::isfinite(gpuMs)) return;
        times[frames]=gpuMs;
        fixed[frames]=std::clamp(fixedMs,0.,gpuMs);
        if(++frames<window) return;
        frames=0;
        std::sort(times.begin(),times.end());
        std::sort(fixed.begin(),fixed.end());
        const double elapsed=times[window/2], target=1000./fps;
        if(elapsed>target){
            // Swash and the final output resolve do not scale with the 3D
            // viewport. Avoid assuming a quarter as many pixels saves 75%.
            const double baseline=std::min(fixed[window/2],elapsed*0.90);
            const double ratio=std::max(0.,(target*0.91-baseline)/(elapsed-baseline));
            limit=std::clamp(std::floor(current*std::sqrt(ratio)*64)/64,floor,cap);
            headroom=0;
        }else if(elapsed<target*0.76 && current+1./width>=limit){
            if(++headroom>=6){
                limit=std::min(cap,limit*1.125);
                headroom=0;
            }
        }else headroom=0;
    }
};
} // namespace tl
