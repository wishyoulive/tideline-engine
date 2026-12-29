#pragma once
// Shared coast grid contract (CPU physics engine <-> renderer shaders).
// Must match shaders/common.slang SWASH_* constants and src/world/shore_state.h SHORE_*.
#include <cstdint>
#include <string>
#include "world/shore_state.h"

namespace tl {

static constexpr int   SWASH_NX   = 1024;
static constexpr int   SWASH_NZ   = 640;
static constexpr float SWASH_X0   = -128.0f;
static constexpr float SWASH_Z0   = -72.0f;
static constexpr float SWASH_CELL = 0.25f;
static constexpr int   SWASH_SUB_MAX = 64;

static_assert(SHORE_NX == SWASH_NX && SHORE_NZ == SWASH_NZ, "coast grid must match shore/material texture grid");
static_assert(SWASH_NX % 8 == 0 && SWASH_NZ % 8 == 0, "coast workgroups must be complete for barriers");
static constexpr int COAST_SIGNAL_TILES = (SWASH_NX/8) * (SWASH_NZ/8);

// CPU fallback engine grid (upsampled into the full-resolution GPU snapshot textures).
static constexpr int   COAST_CPU_NX   = 384;
static constexpr int   COAST_CPU_NZ   = 240;
static constexpr float COAST_CPU_CELL = 0.6666667f;

inline void swashCellCenter(int i, int j, float& x, float& z) {
    x = SWASH_X0 + (i + 0.5f) * SWASH_CELL;
    z = SWASH_Z0 + (j + 0.5f) * SWASH_CELL;
}
inline bool swashWorldToCell(float x, float z, float& fi, float& fj) {
    fi = (x - SWASH_X0) / SWASH_CELL - 0.5f;
    fj = (z - SWASH_Z0) / SWASH_CELL - 0.5f;
    return fi >= -0.5f && fi <= SWASH_NX - 0.5f && fj >= -0.5f && fj <= SWASH_NZ - 0.5f;
}
constexpr double swashCellArea() { return (double)SWASH_CELL * (double)SWASH_CELL; }

// Foam state layout contract (RGBA32F):
//   foamTex:    (Ft thick whitecap [m], Fr raft [m], Gb submerged bubble column [m], Nb [1/m^2])
//   foamAuxTex: (advected dx, dz [m], Ns surface bubble number [1/m^2], age [s])
static constexpr float FOAM_S_STRAND = 0.02f;
static constexpr float FOAM_PHI_T = 0.65f;
static constexpr float FOAM_PHI_R = 0.75f;

enum class SwashInitMode { Beach, Dry, Bowl, Channel };
bool parseSwashInitMode(const std::string& s, SwashInitMode& out);
const char* swashInitModeName(SwashInitMode m);

} // namespace tl
