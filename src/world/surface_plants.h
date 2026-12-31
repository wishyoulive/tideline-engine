#pragma once
#include "physics/engine/foliage.h"
#include "world/surface_route.h"

namespace tl {

struct World;
class SurfaceRivers;

// Generate the initial plants in a 105 m radius around the surface frame.
// The per-plant seed, orientation, age and germination sites are earth-fixed.
// An optional copy of the initialization weather receives the growing-season
// temperature and root-zone moisture. Preserve the current weather for play.
inline constexpr double surfacePlantRadiusM=105.;
std::vector<phys::fol::PlantPlacement> surfacePlants(
    const World& world,const phys::PlanetTerrain& planet,const SurfaceFrame& frame,
    double density=1,uint32_t cap=384,phys::fol::FoliageWeather* establishment=nullptr,
    const SurfaceRivers* rivers=nullptr);

} // namespace tl
