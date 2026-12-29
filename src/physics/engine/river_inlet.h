#pragma once
#include <algorithm>
#include <cmath>

namespace tl::phys {

// Inward flux at the +Z boundary. All public quantities in SI units.
// The profile integrates to 4/3 * halfWidth * peak across both banks.
struct RiverInlet {
    double center=0, halfWidth=0, peak=0, vx=0, vz=0;
    double meanFlux(double x, double dx) const {
        if(!(halfWidth>0 && peak>0 && dx>0 && vz<0)) return 0;
        const double left=std::max(-halfWidth,x-center);
        const double right=std::min(halfWidth,x+dx-center);
        if(!(right>left)) return 0;
        // Integrate about the face midpoint. Subtracting primitives at a
        // distant bank loses small-cell fluxes for kilometre-wide mouths.
        const double mid=0.5*(left+right)/halfWidth;
        const double span=(right-left)/halfWidth;
        return peak*((right-left)/dx)*std::max(0.,1-mid*mid-span*span/12);
    }
};

} // namespace tl::phys
