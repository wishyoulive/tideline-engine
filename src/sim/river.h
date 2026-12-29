#pragma once
#include "physics/engine/river_inlet.h"
#include "world/world.h"

namespace tl {
inline phys::RiverInlet riverInlet(const RiverChart& chart, double runoff){
    if(chart.outlet<0 || !(chart.widthM>0 && runoff>0)) return {};
    double velocity=chart.velocityMps*runoff;
    return {chart.sourceX,chart.widthM*0.5,chart.depthM*velocity,-velocity*chart.sourceDxDz,-velocity};
}

// Initialise a current following a widening, curved channel. Interior
// discharges evolve freely after the initial frame. Only the upstream
// finite-volume faces continue receiving the prescribed external flow.
struct RiverSection {
    double center=0, halfWidth=0, stage=0, speed=0, slope=0, taper=0, fade=0, maxDepth=0;
    RiverSection(const RiverChart& r, double z, double runoff){
        if(r.outlet<0 || !(r.widthM>0) || z<=-54) return;
        halfWidth=0.5*r.widthAt(z);
        center=r.centerX(z);
        slope=(r.centerX(z+0.05)-r.centerX(z-0.05))*10;
        taper=(r.widthAt(z+0.05)-r.widthAt(z-0.05))*5;
        fade=smoothstep(-54,-4,float(z));
        speed=r.velocityMps*runoff*0.5*r.widthM/halfWidth*fade;
        stage=r.slope*std::max(z,0.);
        maxDepth=r.depthM;
    }
    template<class T>
    void apply(double x, double bed, double tide, T& h, T& qx, T& qz) const {
        if(!(std::abs(x-center)<halfWidth)) return;
        double lateral=(x-center)/halfWidth;
        double profile=1-lateral*lateral;
        double depth=std::max(0.,tide+stage-bed);
        double q=-speed*std::min(depth,maxDepth*profile);
        double weight=fade*smoothstep(0,0.1f,float(profile));
        h=T(std::lerp(double(h),depth,weight));
        qx=T(std::lerp(double(qx),q*(slope+lateral*taper),weight));
        qz=T(std::lerp(double(qz),q,weight));
    }
};
} // namespace tl
