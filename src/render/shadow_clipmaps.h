#pragma once
#include "core/math.h"
#include <algorithm>
#include <cmath>

namespace tl {

// Four independently cached footprints in one D32 atlas. The first footprint
// preserves the requested texel pitch even when a full map exceeds GPU limits.
// All levels share light-space Z so a fragment can blend comparisons.
struct SunClipmaps {
    static constexpr int count=4;
    static constexpr float depth=640.f;
    struct Tile {
        float clip[4][4]{};
        float span=0;
        float texel=0;
        // Reconstruct from the inner light-space coordinates without reading
        // three more matrices in every fragment.
        float offsetX=0,offsetY=0,scale=1;
        double lastUpdate=0;
        bool dirty=true;
    };
    Tile tiles[count];
    float pitch=0;
    static int resolution(int requested){
        return 1<<int(std::round(std::log2(std::clamp(requested,512,32768))));
    }
    static float firstSpan(int atlas,int requested){
        return float(atlas/2)*56.f/resolution(requested);
    }
    // Quantize in light space. Snapping only world XZ makes even the smallest
    // eye motion crawl across the receiver for a non-cardinal sun azimuth.
    void project(V3 focus,V3 sun,int atlas,int requested){
        int side=atlas/2;
        float span=firstSpan(atlas,requested);
        pitch=span/side;
        float ratio=std::cbrt(224.f/span);
        const V3 z=normalize(sun);
        const V3 x=normalize(cross(z*-1.f,std::abs(z.y)>0.999f?V3{0,0,1}:V3{0,1,0}));
        const V3 y=cross(x,z*-1.f);
        // Use a common depth origin to keep static tiles valid on camera
        // translation parallel to the light, even for very narrow footprints.
        float origin=std::round(dot(focus,z)/64.f)*64.f;
        for(int k=0;k<count;++k){
            auto& t=tiles[k];
            if(k==count-1) span=224.f;
            float texel=span/side;
            // One camera recenter per 1/16 of a tile. The blend band leaves
            // more than a full step on both sides of a tile.
            float step=span/16;
            float cx=std::round(dot(focus,x)/step)*step;
            float cy=std::round(dot(focus,y)/step)*step;
            float s=2/span;
            const float m[4][4]={
                {x.x*s,x.y*s,x.z*s,-cx*s},
                {y.x*s,y.y*s,y.z*s,-cy*s},
                {-z.x/depth,-z.y/depth,-z.z/depth,0.5f+origin/depth},
                {0,0,0,1}
            };
            for(int i=0;i<4;++i) for(int j=0;j<4;++j){
                if(t.clip[i][j]!=m[i][j]) t.dirty=true;
                t.clip[i][j]=m[i][j];
            }
            t.span=span;
            t.texel=texel;
            t.scale=tiles[0].span/span;
            t.offsetX=m[0][3]-tiles[0].clip[0][3]*t.scale;
            t.offsetY=m[1][3]-tiles[0].clip[1][3]*t.scale;
            span*=ratio;
        }
    }
    // A time jump, edit or sun change invalidates the cached depth. Large
    // footprints can age longer since the same motion covers fewer texels.
    bool update(double time,float hz,bool force){
        bool any=false;
        for(int k=0;k<count;++k){
            auto& t=tiles[k];
            if(force || time<t.lastUpdate || (hz>0 && (time-t.lastUpdate)*hz+1e-6>=double(1<<k)))
                t.dirty=true;
            if(t.dirty) any=true;
        }
        return any;
    }
    void rendered(int k,double time){
        tiles[k].lastUpdate=time;
        tiles[k].dirty=false;
    }
};

} // namespace tl
