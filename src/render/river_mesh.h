#pragma once
#include <cstdint>
#include <span>
#include <vector>

namespace tl {
struct SurfaceRiverStrip;

struct RiverVertex {
    float x,stage,z;                    // local position, stage above mean sea level (m)
    float station,across,halfWidth;     // downstream offset and signed right (m), bank at |across|=halfWidth
    float velocityX,velocityZ,oceanBlend; // local flow (m/s), 1 at a true sea outlet
    float stationBase=0; // whole 256 m blocks, identical for every vertex of one strip
    double stationM() const { return double(stationBase)+station; }
};
static_assert(sizeof(RiverVertex)==10*sizeof(float));

struct RiverMesh {
    std::vector<RiverVertex> vertices;
    std::vector<uint32_t> indices;
    bool overlapping=false; // complex crossings fell back to depth-tested ribbons
};

// Clip the channel and a 1.5 m bank apron to [-extentM,extentM] on X/Z.
// Derive water depth from the live terrain surface in the fragment shader.
RiverMesh buildRiverMesh(std::span<const SurfaceRiverStrip> strips,float extentM=511.5f);

} // namespace tl
