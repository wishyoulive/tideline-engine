#pragma once
#include <algorithm>
#include <cmath>

namespace tl {

// The finite-volume grid always advances as a unit. Sharing a timestep on
// both sides of every face preserves equal and opposite fluxes. A completed
// frame supplies max(|q|/h + sqrt(g*h)), including the wetting front.
struct WaveTimestep {
    float measured = 0, gravity = 0, tide = 0, wind = 0, swell = 0;
    int substeps = 0;
    bool pending = false;

    void observe(const float* tiles, int count) {
        measured = 0;
        for(int i=0; i<count; ++i){
            const float v = tiles[i];
            if(!std::isfinite(v) || v < 0 || v >= 1e20f){
                measured = 0;
                return;
            }
            measured = std::max(measured, v);
        }
    }

    // The transport CFL does not resolve rapid deceleration at a rough
    // wetting front. Estimate the Manning rate at critical flow in a 1 cm
    // film (the solver's face velocity depth floor), or the dry cutoff if
    // deeper. For q' = q/(1 + rate*dt), limiting the loss to one quarter
    // gives rate*dt <= 1/3. Never demand more than the reference CFL.
    static int dragSteps(float dt, float g, float manning, float minDepth, int reference) {
        if (!(dt > 0 && g > 0 && manning > 0)) return 1;
        const float h = std::max(0.01f, minDepth);
        const float rate = g*manning*manning*std::sqrt(g*h) / (h*std::cbrt(h));
        const float steps = 3*dt*rate;
        if (!std::isfinite(steps) || steps >= reference) return reference;
        return std::max(1, int(std::ceil(steps)));
    }

    // A change in forcing or external impulses invalidates the forecast.
    // The safety allowance covers growth between successive observations.
    // The configured velocity cap remains the cold-start/reference bound.
    float advectiveBound(float dt, float g, float depth, float cap,
                         float level, float speed, float amplitude, bool disturbed) const {
        const float c = std::sqrt(std::max(g,0.0f)*std::max(depth,0.01f));
        if(disturbed || !(measured>0) || dt>0.05f || g!=gravity ||
           std::abs(tide-level)>0.02f || std::abs(wind-speed)>1.0f ||
           std::abs(swell-amplitude)>0.1f || std::abs(speed)>30.0f)
            return std::max(cap,measured-c);
        const float prediction = 1.25f*std::max(measured,c) + 0.5f + g*dt;
        return std::max(measured-c, std::min(cap,prediction-c));
    }
};

} // namespace tl
