#pragma once
#include "world/surface_plants.h"
#include <span>

namespace tl {

class SurfaceRivers;

// The root, heading, age and seed survive promotion to living tissue.
// Height and radius describe the above-ground crown envelope in metres.
struct ForestTree : phys::fol::PlantPlacement {
    float height=0, radius=0, moisture=0;
    phys::fol::PlantPlacement placement() const { return *this; }
};

// Woody sites up to 500 m from the surface frame, nearest first. Existing
// live stems keep their roots and are excluded from the returned additions.
std::vector<ForestTree> forestStand(
    const World&,const phys::PlanetTerrain&,const SurfaceFrame&,
    std::span<const phys::fol::PlantPlacement> live,double density=1,
    double radiusM=500,double cloud=0.16,const SurfaceRivers* rivers=nullptr);

} // namespace tl
