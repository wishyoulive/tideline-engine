#pragma once
#include "core/math.h"
#include <cstddef>
#include <span>
#include <vector>

namespace tl {
struct World;
class RockMesh;

// Local static occluders. Ground occupies the first groundTriangles
// primitives, using the exact finest terrain grid and edited base heights.
// The water solver and footprints displace only raster vertices, so terrain
// rays should start above both the base triangle and its displaced surface.
struct SceneTriangles {
    std::vector<V3> vertices;
    std::vector<uint32_t> indices;
    uint32_t groundTriangles=0, rockTriangles=0, gravelTriangles=0, clastTriangles=0;
    size_t bytes() const {return vertices.size()*sizeof(V3)+indices.size()*sizeof(uint32_t);}

    // Include whole triangles meeting an XZ square of half-size radius.
    // Supply clastStream only if updated after each clast pose change. Its
    // layout matches drawClasts, three 12-float vertices per world-space face.
    // On invalid input, no triangles or an exceeded output budget return
    // false with empty output so stale occluders cannot survive a rebuild.
    bool gather(const World&,const RockMesh&,std::span<const float> terrainX,
                std::span<const float> terrainZ,V3 center,float radius,size_t maxBytes,
                std::span<const float> clastStream={});
};
} // namespace tl
