#pragma once
#include <cstdint>
#include <vector>

namespace tl {

// Metres, Y up. Two-sided foliage uses u across the organ (rib at 0.5)
// and v along it. Wood wraps u around the axis and uses metres for v.
struct ForestVertex {
    float x,y,z,nx,ny,nz,u,v;
    float kind;  // 0 wood, 1 pine spray, 2 palm frond
    float shade; // local ambient visibility
    float flex;  // local wind weight, in addition to whole-stem sway
    float seed;  // normalized phase, constant per bough or frond
};
static_assert(sizeof(ForestVertex)==12*sizeof(float));

struct ForestMesh {
    std::vector<ForestVertex> vertices;
    std::vector<uint32_t> indices;
};

// Four variants and four detail levels per species. Nominal height/radius
// are 8/4.5 m for palms and 6.13/2.16 m for coastal pine.
ForestMesh buildForestTree(bool palm,unsigned variant,unsigned lod);

} // namespace tl
