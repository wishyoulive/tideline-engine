#pragma once
#include "world/shore_state.h"
#include "../../shaders/rock_aggregate.slangh"

namespace tl::rock {

inline V3 localPoint(const RockRec& r, V3 world) {
    V3 p = world - V3{r.centerRad.x, r.centerRad.y, r.centerRad.z};
    const auto a = r.radiiRot;
    float c = std::cos(a.w), s = std::sin(a.w);
    return {(c*p.x-s*p.z)/a.x, p.y/a.y, (s*p.x+c*p.z)/a.z};
}

inline RockAggregate sample(const RockRec& r, V3 q) {
    V3 p = rockFabric(r, q);
    RockCell cluster = rockCell(p / rockClusterPitch(r), rockClusterSeed(r));
    RockCell grain = rockCell(p / std::max(1e-6f, r.clast.x), uint(r.ident.x));
    auto a = rockConstituents(r, rockBed(r, q), cluster, grain);
    // The two macroscopic cavities have separate vent and volume accounting.
    for (F4 c : {r.cavity, r.cavity2}) {
        V3 delta = q - V3{c.x, c.y, c.z};
        if (dot(delta, delta) < c.w*c.w) { a.density = 0; a.strength = 0; }
    }
    return a;
}

// Each vesicle lies entirely within one lattice cube and its own Voronoi
// cell (jitter <= 0.22, radius <= 0.27). Skip the other 26 sites here.
struct Pore {
    V3 delta;
    float radius;
    bool contains() const { return dot(delta, delta) < radius*radius; }
};
inline Pore pore(const RockRec& r, V3 lattice) {
    V3 cell{floor(lattice.x+0.5f), floor(lattice.y+0.5f), floor(lattice.z+0.5f)};
    auto id = rockSite(int(cell.x), int(cell.y), int(cell.z), rockClusterSeed(r));
    return {lattice-cell-rockJitter(id), rockPoreRadius(r, id)};
}

inline bool emptyAt(const RockRec& r, V3 q) {
    for (F4 c : {r.cavity,r.cavity2}) {
        V3 v=q-V3{c.x,c.y,c.z};
        if (dot(v,v)<c.w*c.w) return true;
    }
    return pore(r,rockFabric(r,q)/rockClusterPitch(r)).contains();
}

} // namespace tl::rock
