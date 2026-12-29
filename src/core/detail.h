#pragma once
#include "core/math.h"
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace tl::detail {

// A view is immutable for the whole frame. Distances are measured to the
// nearest point on a bound so a large tree beside the camera stays detailed
// even when its origin is far away. Screen error uses the *scene* height.
struct Sample {
    float pixelsPerMetre = 0;
    float tolerance = 1;
    bool protectedArea = true;
    bool visible = true;
    int maxStride = 1;

    // Errors are measured in world metres. Refine at the error limit and
    // only coarsen below 75% of it. All geometry levels share their boundary.
    int meshLevel(float halfError, float quarterError, int previous) const {
        if(protectedArea) return 0;
        const float half = halfError * pixelsPerMetre;
        const float quarter = std::max(quarterError,halfError) * pixelsPerMetre;
        if(quarter <= tolerance*(previous==2 ? 1.0f : 0.75f)) return 2;
        if(half <= tolerance*(previous>=1 ? 1.0f : 0.75f)) return 1;
        return 0;
    }
    // Slow, independent states can integrate several elapsed intervals. The
    // solver supplies a bound on apparent displacement over one base tick.
    // Contacts and coupled fluxes always retain their own stability limits.
    int stride(float motionPerTick, int previous=1) const {
        if(protectedArea || !(motionPerTick>=0)) return 1;
        if(!visible) return maxStride;
        int result=1;
        while(result*2<=maxStride){
            const float error = (result*2-1)*motionPerTick*pixelsPerMetre;
            if(error>tolerance*(previous>result ? 1.0f : 0.75f)) break;
            result*=2;
        }
        return result;
    }
};

struct View {
    V3 eye{}, direction{0,0,-1};
    float focal = 1, cosEdge = 0, sinEdge = 1;
    float tolerance = 1, radius = 8;
    int maxStride = 4;
    bool enabled = false;

    void project(V3 position, V3 forward, int width, int height, float fovDegrees) {
        eye=position;
        direction=normalize(forward);
        const float tanY=std::tan(0.5f*radians(clampf(fovDegrees,1,175)));
        const float h=float(std::max(1,height)), aspect=float(std::max(1,width))/h;
        focal=0.5f*h/tanY;
        const float diagonal=tanY*std::sqrt(1+aspect*aspect);
        cosEdge=1/std::sqrt(1+diagonal*diagonal);
        sinEdge=diagonal*cosEdge;
    }

    Sample sample(V3 center, float extent, bool interaction=false) const {
        V3 delta = center-eye;
        const float d2=dot(delta,delta);
        const float nearest = std::sqrt(d2)-extent;
        const float depth=dot(delta,direction);
        const float lateral=std::sqrt(std::max(0.0f,d2-depth*depth));
        const bool visible = lateral*cosEdge-depth*sinEdge <= extent && depth+extent >= 0;
        // Near the edge, perspective magnifies the projected error. Limit the
        // denominator to the nearest visible plane of the bounding sphere.
        const float scale=focal/std::max(0.1f,visible ? depth-extent : nearest);
        return {scale,tolerance, !enabled || interaction || !(nearest>radius), visible, maxStride};
    }
};

// Stable staggering keeps unrelated entities from bunching onto one tick.
// A promotion flushes all elapsed time, including the triggering tick.
struct Clock {
    double pending = 0;
    uint8_t stride = 1, ticks = 0;

    double advance(double dt, int requested, uint64_t tick, uint32_t id) {
        if(!(dt>0) || !std::isfinite(dt)) return 0;
        pending += dt;
        ++ticks;
        const bool promote=requested<stride;
        stride=uint8_t(std::clamp(requested,1,16));
        if(!promote && ticks<stride && ((tick+id)%stride)!=0) return 0;
        double elapsed=pending;
        pending=0;
        ticks=0;
        return elapsed;
    }
};

} // namespace tl::detail
