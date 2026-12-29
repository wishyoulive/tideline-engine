#pragma once
#include <algorithm>
#include <cmath>

namespace tl::phys {

// Integrated horizontal drag and outward momentum from entry [N s].
struct WaterImpulse {
    double x, z, jx, jz, radial=0;
    double gasM3=0, bubbles=0; // submerged gas volume and number at release pressure
};

// Deposit discharge [m^2/s] at cell centres. A radial pulse goes to four
// cardinal neighbours and has zero net horizontal impulse. The rectangular
// grid truncates at its edges. Each backend applies depth and speed limits.
template<class Deposit>
void scatterImpulse(const WaterImpulse& r, double x0, double z0, double cell,
                    int nx, int nz, Deposit deposit) {
    const double fx=(r.x-x0)/cell-0.5, fz=(r.z-z0)/cell-0.5;
    if(!(fx>=-1 && fx<nx && fz>=-1 && fz<nz) || !std::isfinite(r.jx+r.jz+r.radial+r.gasM3+r.bubbles)) return;
    const double scale=1/(1025*cell*cell);
    const int cx=int(std::floor(fx+0.5)), cz=int(std::floor(fz+0.5));
    for(int j=std::max(cz-1,0);j<=std::min(cz+1,nz-1);++j){
        for(int i=std::max(cx-1,0);i<=std::min(cx+1,nx-1);++i){
            const double w=std::max(0.0,1-std::abs(i-fx))*std::max(0.0,1-std::abs(j-fz));
            const double radial=std::abs(i-cx)+std::abs(j-cz)==1 ? r.radial*0.25 : 0;
            if(!w && !radial) continue;
            const double invArea=w/(cell*cell);
            deposit(i,j,(w*r.jx+radial*(i-cx))*scale,(w*r.jz+radial*(j-cz))*scale,
                    std::max(0.,r.gasM3)*invArea,std::max(0.,r.bubbles)*invArea);
        }
    }
}

} // namespace tl::phys
