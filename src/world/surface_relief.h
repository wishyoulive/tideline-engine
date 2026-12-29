#pragma once
#include "world/surface_route.h"

namespace tl {

// Metres above the planet's sea level, sampled every metre from (x0,z0)
// in the given surface frame. X is contiguous. Camera height is ignored.
// Each dimension must be 1..2048 and each coordinate within +/-2048 m.
// Returns false without changing heights on invalid input.
bool surfaceRelief(const phys::PlanetTerrain& planet,uint32_t seed,const SurfaceFrame& frame,
                   double x0,double z0,int nx,int nz,std::vector<float>& heights);

} // namespace tl
