#pragma once
#include "physics/engine/planet.h"
#include <cstdint>

namespace tl {

// Bearings run clockwise from true north. +Z points inland on the coastal
// chart and +X is 90° clockwise from it. Camera yaw zero faces -Z.
struct SurfaceFrame {
    phys::GeoPoint origin;
    double zBearingDeg=0;
};
struct SurfaceLocal { double x=0, z=0; }; // metres in the tangent frame
struct SurfaceLeg { double bearingDeg=0, distanceM=0; };

// Direct moves transport both axes along the geodesic. Negative distance
// traces the same geodesic backwards. Heights pass through unchanged.
// All bool functions leave the outputs untouched on failure.
bool surfaceTravel(const SurfaceFrame& start,double bearingDeg,double signedMetres,SurfaceFrame& out);
bool surfaceMove(const SurfaceFrame& start,SurfaceLocal offset,SurfaceFrame& out);

// Inverse and interpolation follow a shortest leg, ignoring height for
// surface distances. Interpolation also linearly interpolates height.
bool surfaceLeg(const phys::GeoPoint& start,const phys::GeoPoint& end,SurfaceLeg& out);
bool surfaceLocal(const SurfaceFrame& start,const phys::GeoPoint& point,SurfaceLocal& out);
bool surfaceInterpolate(const SurfaceFrame& start,const phys::GeoPoint& end,double fraction,SurfaceFrame& out);
bool surfaceRebase(const SurfaceFrame& oldFrame,const SurfaceFrame& newFrame,
                   SurfaceLocal& position,double& yawDeg);

// Geocentric quadtree cells with a persistent, reversible ID. The bounds
// are conservative for every face, including corners and polar cells.
inline constexpr int surfaceRegionLevel=17;
inline constexpr double surfaceRegionRadiusM=70.; // centre to any owned point
inline constexpr double surfaceRegionWidthM=98.;  // along either cube edge
int64_t surfaceRegion(const phys::GeoPoint& point); // 0 denotes an invalid point
bool surfaceRegionValid(int64_t id);
bool surfaceTile(int64_t id,phys::TileKey& tile);
bool surfaceFrame(int64_t id,SurfaceFrame& out);

} // namespace tl
