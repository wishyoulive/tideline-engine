#pragma once
// Canonical universal shore / material / rock state definitions (CPU side).
// Mirrors shaders/surface.slang and shaders/shore_state.slang (std430 float4 layout).
#include <cstdint>
#include <vector>
#include <span>
#include "core/math.h"

namespace tl {

// 16-byte aligned float4 compatible with shader float4 / std430.
struct alignas(16) F4 {
    float x = 0, y = 0, z = 0, w = 0;
};
inline F4 mk4(float x, float y, float z, float w) { F4 r; r.x=x; r.y=y; r.z=z; r.w=w; return r; }
static_assert(sizeof(F4) == 16, "F4 must be 16 bytes");

// One lithology / substrate material. 128 bytes = 8 float4:
//   p0 = rho_bulk [kg/m3], E [Pa], nu, porosity
//   p1 = permeability [m2], d50 [m], manning n, cohesion [Pa]
//   p2 = albedo linear rgb, wetDarkening
//   p3 = quartz, feldspar, mica, mafic fractions (mineral table)
//   p4 = cementFrac, matrixFrac, sigmaPhi (grain sorting), grainDensity [kg/m3]
//   p5 = flags (float bits), erodibility, roughness, acousticFlowResistivity [Pa s / m2]
//   p6 = strataFreq, strataContrast, albedoVariation, reserved
//   p7 = reserved
struct alignas(16) MaterialRec { F4 p[8]; };
static_assert(sizeof(MaterialRec) == 128, "MaterialRec must be 128 bytes");

// One boulder multi-phase aggregate record. 512 bytes = 32 float4 (matches shaders/surface.slang).
struct alignas(16) RockRec {
    F4 centerRad;   // xyz world centre, w vertical offset from mesh bake (GPU only)
    F4 radiiRot;    // rx, ry, rz, rot [rad] (same transform as the mesh generator)
    F4 ident;       // x=seed (as float, exact for < 2^24), y=material index, z=flags, w=subdiv
    F4 mass;        // x=volume [m3], y=mass [kg], z=rho_bulk [kg/m3], w=porosity
    F4 strata;      // x=tiltX, y=tiltZ, z=frequency, w=phase
    F4 strataColA;  // rgb, w=contrast
    F4 strataColB;  // rgb, w=lamina frequency / roughness
    F4 cavity;      // local centre xyz (normalized boulder q-space), w=radius
    F4 cavity2;     // local centre xyz, w=radius
    F4 mineralMix;  // x=quartz, y=feldspar, z=mica, w=mafic
    F4 clast;       // x=d50 [m], y=sigma_phi, z=matrix fraction, w=cement fraction
    F4 joints[5];   // n.xyz, d : joint plane dot(q,n) = d in local normalized q-space
    F4 pad[16];     // [0] base, top, strike count, vent mask. [1..15] local unit direction + depth.
};
static_assert(sizeof(RockRec) == 512, "RockRec must be 512 bytes");

// WorldData SSBO. Keep procedural seeds in integer storage so the bit
// pattern survives even when it would encode a NaN as a float.
struct alignas(16) WorldData {
    MaterialRec mat[32];
    RockRec rock[64];
    uint32_t region[4]; // seed variation, two signed material tile indices, sector width in metres
    F4 materialBasis;   // map local XZ to metres along the two Earth-fixed texture axes
    F4 materialOrigin;  // fine residual and wrapped macro position
    F4 habitat;         // annual temperature C, rainfall m, aridity index, sand fraction
};
static_assert(sizeof(WorldData) == 36928, "WorldData layout must match shaders/surface.slang");

// shore_step UBO (128 bytes = float4 u[8]):
//   u[0]=(nx,nz,substep,canonicalFlag) u[1]=(x0,z0,cell,dt)
//   u[2]=(time,seaLevel,gravity,friction) u[3]=(capillary,exnerErode,exnerDeposit,rhoBulk)
//   u[4]=(mobileDepth,armourRate,compactRate,maxDz)
//   u[5]=(windSpeed,windAngle,windDrag,capillaryScale)
//   u[6]=(sedimentErode,sedimentDeposit,shieldsCrit,settling) u[7]=(dryTau,retention,gain,applyRunoff)
struct ShoreUB { float u[8][4]; };
static_assert(sizeof(ShoreUB) == 128, "ShoreUB must be 128 bytes");

static constexpr int SHORE_NX = 1024;
static constexpr int SHORE_NZ = 640;
static constexpr float SHORE_X0 = -128.0f;
static constexpr float SHORE_Z0 = -72.0f;
static constexpr float SHORE_CELL = 0.25f;

enum MaterialId : int {
    MAT_SAND = 0,
    MAT_GRAVEL = 1,
    MAT_DUNE_SAND = 2,
    MAT_SANDSTONE = 3,
    MAT_GRANITE = 4,
    MAT_BASALT = 5,
    MAT_GNEISS = 6,
    MAT_CLIFF = 7,
    MAT_ACTIVE_COUNT = 8
};

enum MatFlagBits : uint32_t {
    MF_ROCK = 1u,       // solid rock (non-porous sand behaviour)
    MF_ERODIBLE = 2u,   // mobile sediment available for Exner exchange
    MF_GRAVEL = 4u,     // coarse lag / armouring source
    MF_COHESIVE = 8u,   // cohesive sand / dampness retention
    MF_OBSTACLE = 16u,  // solid boulder obstacle baked into swash bed
    MF_CLIFF = 32u      // terrain bedrock / headland
};

struct RockClast {
    V3 center;
    float radius, massKg;
    uint32_t parent;
    V3 sourceQ{}; // position in the parent aggregate before separation
};
struct FractureResult {
    float massKg=0, ventedAirKg=0;
};
FractureResult fractureRock(struct World& w, uint32_t rock, V3 point, float joules);

void buildMaterialTable(std::vector<MaterialRec>& mats);
void buildRockSpecs(struct World& w);
void buildMaterialTexture(const World& w, std::vector<uint8_t>& rgbaOut,const RockRec* patch=nullptr);
void buildMaterialPatch(const World& w,std::vector<uint8_t>& rgbaOut,float x,float z,float reach);

// Cache the original scatter in each sector. An edit can move a stone vertically
// without re-running the placement filter or changing a distant stone's seed.
struct GravelGeometry {
    struct Piece {
        uint32_t first, count;
        float x,z,bed,baked=0,offset=0;
    };
    std::vector<Piece> pieces;
    std::vector<float> vertices;
    std::vector<uint32_t> indices;
    uint32_t base=0;
};

// Deterministic boulder solid representation shared by mesh, swash obstacle, mass and shading.
float rockSurfaceRadius(const RockRec& r, V3 dir);
bool  rockSolidLocal(const RockRec& r, V3 q);
float rockTopAtWorld(const RockRec& r, float wx, float wz);
// Same impact-refined surface as the visible aggregate, relative to its
// centre in world axes. Omits material attributes, debris and gravel.
// Invalid geometry or a subdivision outside 0..6 yields an empty mesh.
void rockContactMesh(const RockRec& r,std::vector<V3>& offsets,std::vector<uint32_t>& triangles);
void  generateRockMeshData(const World& w, std::vector<float>& v, std::vector<uint32_t>& idx,
                           bool includeClasts=true,GravelGeometry* gravel=nullptr,
                           std::span<const RockRec> bodies={});
void  generateRockClastMeshData(const World& w, const RockClast& clast,
                                std::vector<float>& v, std::vector<uint32_t>& idx);

} // namespace tl
