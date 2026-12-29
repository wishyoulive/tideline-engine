#pragma once
#include "physics/engine/scene_motion.h"
#include <algorithm>
#include <cmath>
#include <span>

namespace tl::phys {

// A strike spends at most 6% of the tool work on flying fragments. Give the
// chips the same specific energy so a small chip cannot acquire an arbitrarily
// large velocity. The residual work goes to the cut and internal dissipation.
inline void ejectFragments(std::span<RoundBody> pieces, rd::Vec3 point,
                           rd::Vec3 normal, double workJ, unsigned seed) {
    using rd::Vec3; using rd::kPi;
    double mass=0, maxRadius=0;
    for(const auto& b:pieces){
        mass+=b.massKg;
        maxRadius=std::max(maxRadius,b.radius);
    }
    if(!(mass>0 && maxRadius>0 && workJ>0)) return;
    normal=lengthSq(normal)>1e-10 ? normalized(normal) : Vec3{0,1,0};
    const Vec3 t=normalized(cross(normal,std::abs(normal.y)<0.9 ? Vec3{0,1,0} : Vec3{1,0,0}));
    const Vec3 u=cross(normal,t);
    const double phase=double(seed*2654435761u)/4294967296.0*(2*kPi);
    const double spread=pieces.size()>1 ? 1.1*maxRadius/std::sin(kPi/pieces.size()) : 0;
    // K = (0.5 + 0.2 * 0.45²) m v² for a spinning solid sphere.
    const double speed=std::min(6.0,std::sqrt(0.06*workJ/(mass*(0.5+0.2*0.45*0.45))));
    for(size_t i=0;i<pieces.size();++i){
        auto& b=pieces[i];
        const double angle=phase+2*kPi*i/pieces.size();
        Vec3 radial=t*std::cos(angle)+u*std::sin(angle);
        const Vec3 pos=point+normal*(maxRadius*1.08)+radial*spread;
        const Vec3 velocity=normalized(normal+radial*0.74+Vec3{0,0.3,0})*speed;
        const Vec3 spin=cross(normal,radial)*(0.45*speed/std::max(b.radius,0.001));
        for(int k=0;k<3;++k){
            b.pos[k]=pos[k];
            b.vel[k]=velocity[k];
            b.angVel[k]=spin[k];
        }
    }
}

} // namespace tl::phys
