#pragma once
#include "world/surface_route.h"
#include "world/world.h"

namespace tl {

// One contiguous local simulation window. The geographic position, yaw and
// vector rotation are computed together before departing the current window.
struct SurfaceTransfer {
    int64_t destination=0;
    SurfaceLocal from,to;
    double yawDeg=0, turnDeg=0;
    void rotate(double& x,double& z) const;
    void move(double& x,double& z) const;
};

bool buildSurfaceChart(World& world,const phys::PlanetTerrain& planet,int64_t region);
bool surfaceCrossing(const World& world,SurfaceLocal local,double yawDeg,SurfaceTransfer& transfer,
                     double hysteresisM=0.75);
bool surfaceJourney(const World& world,SurfaceLocal local,double yawDeg,
                    const phys::GeoPoint& destination,SurfaceTransfer& transfer);

} // namespace tl
