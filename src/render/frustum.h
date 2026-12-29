#pragma once
#include "core/math.h"

namespace tl {

// Use the water surface as the near plane of the reflected camera. Along
// a ray from the mirrored eye, depth increases as A - height / distance.
// Offsetting the old far clip plane instead can reverse the depth test.
// At or below the interface, keep ordinary perspective and let fragments
// reject submerged material so a zero-height view stays well-conditioned.
inline M4 mirrorProjection(const M4& clip,float sea,float eyeHeight,float tanY,
                           V3 forward,V3 up){
    auto m=clip*mirrorY(sea);
    if(eyeHeight-sea>0.02f){
        float top=std::max(0.1f,-forward.y+std::abs(up.y)*tanY);
        float k=0.9999f/top;
        m.m[2]=0; m.m[6]=k; m.m[10]=0; m.m[14]=-sea*k;
    }
    return m;
}

// Conservative world-space support tests for a Vulkan clip volume
// (-w <= x,y <= w and 0 <= z <= w). Extracting the actual planes also
// handles an oblique mirror and an orthographic sun, at any camera pitch.
struct Frustum {
    struct Plane { V3 normal; float offset; };
    Plane planes[6];

    explicit Frustum(const float rows[4][4]) {
        for(int i=0;i<6;++i){
            const float sign=(i&1) ? -1 : 1;
            auto coeff=[&](int k){ return (i==4 ? 0.0f : rows[3][k])+sign*rows[i/2][k]; };
            V3 n{coeff(0),coeff(1),coeff(2)};
            float scale=std::sqrt(dot(n,n));
            // A degenerate far plane imposes no restriction.
            planes[i]=scale>1e-12f ? Plane{n*(1/scale),coeff(3)/scale} : Plane{{},1};
        }
    }

    bool sphere(V3 center,float radius) const {
        for(const auto& p:planes)
            if(dot(p.normal,center)+p.offset < -radius-0.01f) return false;
        return true;
    }

    bool box(V3 center,V3 extent) const {
        for(const auto& p:planes){
            auto n=p.normal;
            const float bound=std::abs(n.x)*extent.x+std::abs(n.y)*extent.y+std::abs(n.z)*extent.z;
            if(dot(n,center)+p.offset < -bound-0.01f) return false;
        }
        return true;
    }
};

} // namespace tl
