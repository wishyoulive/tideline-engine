#pragma once
#include "world/surface_route.h"
#include <span>
#include <vector>

namespace tl {

// Mean-flow section in a local chart. Positive transverse offsets point
// to the right looking downstream. The water surface is at stageM.
struct SurfaceRiverSample {
    int cell=-1;
    double stageM=0, depthM=0, widthM=0;
    double acrossM=0, bankM=0; // signed from centre, signed from bank (wet < 0)
    double dirX=0, dirZ=0, velocityMps=0;
    double oceanBlend=0; // mouth connection to local tide and salinity
};

struct SurfaceRiverPoint {
    double x=0,z=0,stationM=0; // station along the global drainage arc
    double stageM=0,widthM=0,depthM=0;
    double dirX=0,dirZ=0,velocityMps=0;
    double skew=0; // signed fraction of channel depth shifted to the outside bend
    double halfX=0,halfZ=0;
    SurfaceLocal edge(double side) const { return {x+side*halfX,z+side*halfZ}; }
};

struct SurfaceRiverStrip {
    int cell=-1,receiver=-1,order=0;
    bool outlet=false;
    double lengthM=0,dischargeM3s=0;
    // Increasing station, clipped to the local window plus a grading halo.
    // A spring or junction has a rounded cap outside [0,lengthM].
    std::vector<SurfaceRiverPoint> points;
    double mouthWeight(double stationM) const;
private:
    friend class SurfaceRivers;
    double axisX=0,axisZ=0,invPitch=0,gradeLimit=0;
    double sideMin=0,sideMax=0,maxWidth=0;
    SurfaceRiverSample section(double x,double z,double& bankGrade) const;
};

// A static reconstruction of the planet's routed mean annual discharge.
// Independent of the seaward swash boundary used in coastal river mode.
class SurfaceRivers {
public:
    // A square of +/- extentM about frame.origin. Failed builds retain
    // the previous window. An empty set of reaches is a successful build.
    bool build(const phys::PlanetTerrain&,const SurfaceFrame&,double extentM=512);
    const std::vector<SurfaceRiverStrip>& strips() const { return strips_; }
    bool empty() const { return strips_.empty(); }
    // Returns cell=-1 beyond the channel and its near bank. Samples are
    // geometric. Pre-existing ocean cells take precedence when carving.
    SurfaceRiverSample sample(double x,double z) const;
    // Intersect the water surface with the actual (possibly edited) bed.
    // A higher sea surface takes precedence at submerged outlets.
    SurfaceRiverSample water(double x,double z,double bed,double tide) const;
    double mirrorStage(double x,double z,double tide) const;

    // Apply once to the original metre-spaced relief, row-major (X first).
    // Rejected grids and pre-existing sea elevations are left untouched.
    bool carve(double x0,double z0,int nx,int nz,std::span<float> heights) const;
private:
    double extent_=0;
    std::vector<SurfaceRiverStrip> strips_;
};

} // namespace tl
