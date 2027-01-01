#pragma once

#include "physics/vector3.h"
#include <cstdint>
#include <span>
#include <vector>

namespace tl {

struct World;
struct GroundCrown { float x,z,radius; }; // crown centre and horizontal radius, metres

// Three float4s for instancing. Width is the full footprint, not a radius.
struct GroundTuft {
    float x,y,z,yaw;           // root at heightAt, radians from +Z towards +X
    float height,width,kind,seed; // metres, 0 grass / 1 herb / 2 litter, [0,1)
    float nx,nz,moisture,shade;   // terrain normal XZ, moisture and overhead shade [0,1]
};
static_assert(sizeof(GroundTuft)==48);

// Reset on a new chart or when replacing tree or rock sites. No references
// to the input spans survive reset. Independent tiles may be sampled concurrently.
class GroundCoverField {
public:
    static constexpr int tileSize=8;
    void reset(const World&,std::span<const GroundCrown> crowns={});
    // Replace out for the half-open tile at (tx,tz)*tileSize. Lower densities
    // select nested subsets without shifting or resizing any surviving tufts.
    void tile(const World&,int tx,int tz,std::vector<GroundTuft>& out,float density=1) const;

private:
    struct Climate {
        int i,j,k;
        float summer,elevation,soil,water,forest,sand;
    };
    struct Influence {
        float x,z,blocked2,canopy2;
        int next;
    };
    phys::Vec3 origin{},ex{},ez{},up{};
    std::vector<Climate> climates;
    std::vector<Influence> cover;
    std::vector<int> heads;
    uint64_t seed=0;
    int64_t cachedRegion=0;
    bool globe=false;
};

} // namespace tl
