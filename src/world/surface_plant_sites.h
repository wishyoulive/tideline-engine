#pragma once
// Shared internals for the living patch and the surrounding forest.
#include "world/surface_plants.h"
#include <algorithm>
#include <span>

namespace tl::plantSites {
using phys::fol::PlantPlacement;
using phys::fol::Species;

inline double ramp(double lo,double hi,double x) {
    double u=std::clamp((x-lo)/(hi-lo),0.,1.);
    return u*u*(3-2*u);
}

struct Habitat {
    int i,j,k;
    double summer,storage,rain,cover,canopy,palms,pines,sand,elevation,depth;
};

struct Site {
    PlantPlacement plant;
    double moisture;
};

// A second cohort can occupy gaps after competition with the original
// seed bank. Its habitat-dependent weight controls the probability of rooting.
using Recruit=double (*)(const Habitat&,double height,double grove,double draw,Species& species);
inline constexpr double maxRadiusM=500;
std::vector<Site> sample(
    const World&,const phys::PlanetTerrain&,const SurfaceFrame&,double density,
    const SurfaceRivers*,double radius,std::span<const PlantPlacement> live={},
    Recruit recruit=nullptr,phys::fol::FoliageWeather* establishment=nullptr);

} // namespace tl::plantSites
