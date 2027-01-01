#pragma once
#include "core/math.h"
#include <vector>

namespace tl {

// Unit-height, unit-width ground cover. Each indexed surface has explicit
// edges, tips and a curved midrib, so its shadow needs no cutout texture.
struct GroundVertex {
    V3 position,normal;
    float u,v,seed,part;
};
static_assert(sizeof(GroundVertex)==40);

struct GroundMesh {
    std::vector<GroundVertex> vertices;
    std::vector<uint32_t> indices;
};

// 0 grass, 1 broadleaf rosette, 2 fallen leaves. Level 0 is closest.
GroundMesh groundMesh(unsigned kind,unsigned level);

} // namespace tl
