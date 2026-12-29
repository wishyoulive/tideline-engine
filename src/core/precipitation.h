#pragma once
#include "core/params.h"
#include <algorithm>
#include <cmath>

namespace tl {

// Live weather and manual presets share the foliage model's water-equivalent
// flux scale (kg/m²/s). Only the liquid fraction wets leaves and makes rain noise.
struct Precipitation {
    static constexpr double maxFlux = 0.008;
    float intensity, airTempC, snowFraction;
    float liquid() const { return intensity * (1.0f - snowFraction); }
};

inline Precipitation precipitation(const Params& params, float observed = 0.0f, float airTempC = 22.0f){
    const float amount = params.getf("weather.precipitation", -1.0f);
    if(!std::isfinite(observed)) observed = 0.0f;
    if(!std::isfinite(airTempC)) airTempC = 22.0f;
    const float temp = params.getf("weather.airTempC", -100.0f);
    if(temp > -100.0f) airTempC = std::clamp(temp, -80.0f, 60.0f);
    // Mixed rain and wet snow around freezing, pure snow below -1 C.
    const float t = std::clamp((2.0f - airTempC) / 3.0f, 0.0f, 1.0f);
    return {std::clamp(amount >= 0.0f ? amount : observed, 0.0f, 1.0f), airTempC, t * t * (3.0f - 2.0f * t)};
}

// One isolated discharge per storm interval. The same simulation clock drives
// headless rendering, interactive lighting and the audio event (no RNG state).
struct Lightning {
    double time = 0.0;
    float x = 0, z = 0, strength = 0, flash = 0;
};

inline Lightning lightningAt(const Params& params, const Precipitation& p, double time){
    if(p.liquid() <= 0.55f || params.get("weather.lightning", 0.0) < 0.5) return {};
    const float clouds = params.getf("sky.clouds", 0.16f);
    if(clouds <= 0.5f || params.get("debug.view") != 0.0) return {};
    const double interval = std::floor(time / 12.0);
    auto random = [](double x){ double v = std::sin(x) * 43758.5453; return v - std::floor(v); };
    Lightning s;
    s.time = interval * 12.0 + 2.0 + 3.0 * random(interval * 17.371);
    const float age = float(time - s.time);
    if(age < 0 || age >= 0.72f) return {};
    const double angle = 6.28318530718 * random(interval * 9.13);
    const float range = 750.0f + 750.0f * float(random(interval * 3.73 + 1.18));
    s.x = range * float(std::sin(angle));
    s.z = -range * float(std::cos(angle));
    s.strength = std::clamp((p.liquid() - 0.55f) * 3.5f, 0.0f, 1.0f)
               * std::clamp((clouds - 0.5f) * 3.0f, 0.0f, 1.0f);
    s.flash = s.strength * std::min(age * 40.0f, 1.0f) * std::exp(-age * 8.0f);
    return s;
}

} // namespace tl
