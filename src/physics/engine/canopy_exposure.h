#pragma once

#include "physics/engine/foliage.h"
#include <algorithm>
#include <cmath>

namespace tl::phys::fol {

// Sun projects toward the light. Wind points downwind. Form these axes
// once per weather sample, independently of the number of crowns or eyes.
struct CanopyForcing {
    double elevation, sx, sz, wx, wz, diffuse;
    explicit CanopyForcing(const FoliageWeather& e){
        elevation=std::max(0.,std::sin(e.sunElevationRad));
        const double invSlope=std::cos(e.sunElevationRad)/std::max(elevation,0.05);
        sx=std::sin(e.sunAzimuthRad)*invSlope;
        sz=-std::cos(e.sunAzimuthRad)*invSlope;
        wx=std::sin(e.windDirRad);
        wz=std::cos(e.windDirRad);
        diffuse=0.19+0.45*std::clamp(e.cloudCover,0.,1.);
    }
};

// Integrate direct and diffuse optical depth and wind attenuation at
// either a seed bed or an animal's eye. Coordinates are metres relative
// to the trunk. The wind wake widens with distance from the plant.
struct CanopyExposure {
    double direct=0, sky=0, wake=0;
    static double crownRadius2(const Plant& p){
        return std::max(0.09,p.crownArea/rd::kPi);
    }
    static double crownHeight(const Plant& p){return p.y+0.65*p.height;}
    void add(const CanopyForcing& f,const Plant& p,double dx,double dz,
             double r2,double radius2,double y){
        const double height=crownHeight(p)-y;
        if(height<=0 || p.leafArea<=0) return;
        const double lai=p.leafArea/(rd::kPi*radius2);
        const double x=dx+height*f.sx,z=dz+height*f.sz,shadow=x*x+z*z;
        if(shadow<8*radius2)
            direct+=0.58*lai*std::exp(-shadow/radius2)/std::max(0.15,f.elevation);
        if(r2<8*radius2) sky+=0.58*lai*std::exp(-r2/radius2);
        const double along=dx*f.wx+dz*f.wz;
        if(along>0 && along<6*height){
            const double lateral=dx*f.wz-dz*f.wx;
            const double width2=radius2+(0.16*along)*(0.16*along);
            if(lateral*lateral<8*width2)
                wake+=0.7*lai*(radius2/width2)*std::exp(-lateral*lateral/width2-along/(3*height));
        }
    }
    double transmission(const CanopyForcing& f) const {
        return (1-f.diffuse)*std::exp(-direct)+f.diffuse*std::exp(-sky);
    }
    double shelter() const {return -std::expm1(-wake);}
};

} // namespace tl::phys::fol
