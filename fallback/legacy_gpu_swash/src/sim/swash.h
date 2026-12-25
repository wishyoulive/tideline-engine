#pragma once
// Swash / shallow-water simulation shared definitions (CPU side).
// Mirrors shaders/common.slang (grid constants) and shaders/swash_sim.slang (SwashUB layout).
// See docs/SWASH_SIM.md for the solver equations and parameter meanings.
#include <cstdint>
#include <string>
#include <vector>
#include "world/world.h"

namespace tl {

// ---------------------------------------------------------------- shared grid contract
// Must match shaders/common.slang SWASH_* constants and shaders/swash_sim.slang.
static constexpr int   SWASH_NX   = 1024;
static constexpr int   SWASH_NZ   = 640;
static constexpr float SWASH_X0   = -128.0f;   // world x of cell (0,*) outer edge
static constexpr float SWASH_Z0   = -72.0f;    // world z of cell (*,0) outer edge (seaward)
static constexpr float SWASH_CELL = 0.25f;     // metres per cell
static constexpr int   SWASH_SUB_MAX = 64;     // hard cap on CFL substeps per frame call

// SwashUB: fixed 128 bytes = float4 u[8], std430-safe. Layout (see docs/SWASH_SIM.md):
//   u[0] = (nx, nz, substep, frame)
//   u[1] = (x0, z0, cell, dt)                     dt = substep timestep [s]
//   u[2] = (time, seaLevel, gravity, friction)
//   u[3] = (infiltration, evaporation, drainage, foamGen)
//   u[4] = (foamDecay, foamStrand, foamMinDepth, foamMax)
//   u[5] = (inflowAmp, inflowPeriod, inflowMean, inflowAngle)
//   u[6] = (inflowAmp2, inflowPeriod2, inflowPhase, minDepth)
//   u[7] = (sedimentErode, sedimentDeposit, maxSpeed, pad)
// Extended closure fields (documented agreement 2026-12-22, see discussion.md):
//   u[8] = (turbCs, turbDamp, shieldsCrit, settling)
//   u[9] = (windDrag, windSpeed, windAngle, pad)
//   u[10] = (playerX, playerZ, bodyRadiusM, wadeStrength 0/1)   -- live player coupling
//   u[11] = (playerVelX, playerVelZ, footstepImpulse, pad)
// Extended to float4 u[12] (192 B) for wading/body interaction; 0 strength in headless --shot
// keeps the deterministic solver baseline bit-identical.
// TKE / air entrainment storage: bedTex.a (was reserved 0) = TKE [m^2/s^2].
struct SwashUB {
    float u[12][4];
    void zero() { for (auto& r : u) for (float& v : r) v = 0.0f; }
};
static_assert(sizeof(SwashUB) == 192, "SwashUB must be exactly 192 bytes (std430 float4[12])");

// Foam population closure / renderer-discovered parameters (w3-foam-population).
// Layout mirrors shaders/swash_sim.slang FoamUB; 192 B = float4 f[12].
//   f[0] = (kThick0, kRaft, raftYield, subFrac)
//   f[1] = (C_brk, C_tke, aInjSub, aInjSurf)
//   f[2] = (K_ep, aMin, HmixMax, advMax)
//   f[3] = (C_cs, C_ct, C_brksurf, C_kb)
//   f[4] = (aRef, kStrandMul, strandScale, ageMax)
//   f[5] = (FtMax, FrMax, GbMax, NsMax)
//   f[6] = (C_wind, C_rock, populationEnable, 0)   // z: 0 = legacy scalar F, 1 = population
//   f[7..11] reserved
struct FoamUB {
    float f[12][4];
    void zero() { for (auto& r : f) for (float& v : r) v = 0.0f; }
};
static_assert(sizeof(FoamUB) == 192, "FoamUB must be exactly 192 bytes (std430 float4[12])");

// Foam texture state layout (RGBA32F 1024x640, row-major j*NX+i):
//   foamTex:    (Ft thick whitecap air volume/area [m], Fr raft air volume/area [m],
//                Gb submerged bubble-column air volume/area [m], Nb submerged bubble number/area [m^-2])
//   foamAuxTex: (dx, dz advected material-coordinate displacement [m],
//                Ns surface bubble number/area [m^-2], age [s])
static constexpr float FOAM_S_STRAND = 0.02f;   // legacy inventory unit -> gas volume [m] per bed.z unit
static constexpr float FOAM_PHI_T = 0.65f;
static constexpr float FOAM_PHI_R = 0.75f;


// ---------------------------------------------------------------- grid helpers
inline void swashCellCenter(int i, int j, float& x, float& z) {
    x = SWASH_X0 + (i + 0.5f) * SWASH_CELL;
    z = SWASH_Z0 + (j + 0.5f) * SWASH_CELL;
}
// World -> fractional cell index (cell center = integer); returns false outside domain.
inline bool swashWorldToCell(float x, float z, float& fi, float& fj) {
    fi = (x - SWASH_X0) / SWASH_CELL - 0.5f;
    fj = (z - SWASH_Z0) / SWASH_CELL - 0.5f;
    return fi >= -0.5f && fi <= SWASH_NX - 0.5f && fj >= -0.5f && fj <= SWASH_NZ - 0.5f;
}
constexpr double swashCellArea() { return (double)SWASH_CELL * (double)SWASH_CELL; }
constexpr double swashDomainVolumeFactor() { return swashCellArea(); }

// ---------------------------------------------------------------- runtime parameter snapshot
struct SwashParams {
    float enabled      = 1.0f;
    float friction     = 0.025f;
    float infiltration = 2e-4f;
    float evaporation  = 5e-4f;
    float drainage     = 2e-3f;
    float foamGen      = 1.0f;
    float foamDecay    = 0.35f;
    float foamStrand   = 0.5f;
    float foamMinDepth = 0.02f;
    float foamMax      = 1.0f;
    float inflowMean   = 0.0f;
    float inflowAmp    = 0.32f;
    float inflowPeriod = 9.0f;
    float inflowAmp2   = 0.12f;
    float inflowPeriod2= 5.5f;
    float inflowPhase  = 0.0f;
    float inflowAngle  = 0.0f;
    float sedimentErode   = 0.02f;
    float sedimentDeposit = 0.02f;
    float minDepth     = 1e-4f;
    float maxSpeed     = 20.0f;
    float substeps     = 3.0f;
    float gravity      = 9.81f;
    float seaLevel     = 0.0f;
    // Extra closure constants (runtime params; packed into SwashUB pad / documented by kernel).
    float turbCs       = 0.12f;   // Smagorinsky / mixing-length coefficient
    float turbDamp     = 0.2f;    // turbulence dissipation rate [1/s]
    float shieldsCrit  = 0.045f;  // critical Shields parameter
    float settling     = 0.01f;   // sediment settling velocity [m/s]
    float windDrag     = 0.0012f; // surface wind drag coefficient
    float windSpeed    = 4.5f;
    float windAngle    = 0.0f;
    float capillary    = 0.2f;    // capillary fringe thickness used by CPU init [m]
    // Canonical shore/material state coupling (w2).
    float canonical    = 1.0f;    // 1 = canonical matTex/shoreTex path, 0 = legacy solver hash
    float exnerErode   = 4e-4f;   // max erosion thickness rate [m/s]
    float exnerDeposit = 1.0f;    // settling deposition multiplier
    float rhoBulk      = 1643.0f; // deposited bed bulk density [kg/m3]
    float mobileDepth  = 0.06f;   // finite mobile sediment inventory thickness [m]
    float armourRate   = 0.5f;    // armouring rate [1/s]
    float compactRate  = 0.02f;   // swash consolidation compaction rate
    float maxDz        = 0.25f;   // bed delta clamp [m]
    float dryTau       = 90.0f;   // persistent wetness drying e-folding time [s]
    float shoreShieldsCrit = 0.04f; // canonical Exner mobilization threshold (independent of legacy solver)
    // ---- w3 foam population parameters (swash.foam.*) ----
    float foamPopulation = 1.0f;  // 1 = population solver (default), 0 = legacy scalar F
    float foamKThick0 = 0.8f;
    float foamKRaft = 0.12f;
    float foamRaftYield = 0.012f;
    float foamSubFrac = 0.35f;
    float foamCBrk = 0.0009f;
    float foamCTke = 0.00015f;
    float foamAInjSub = 1.5e-4f;
    float foamAInjSurf = 5.0e-4f;
    float foamKEp = 2.0e-12f;
    float foamAMin = 5.0e-6f;
    float foamHmixMax = 0.5f;
    float foamAdvMax = 32.0f;
    float foamCCs = 0.5f;
    float foamCCt = 0.6f;
    float foamCBrkSurf = 0.8f;
    float foamCKb = 0.1f;
    float foamARef = 1.0e-3f;
    float foamKStrandMul = 0.5f;
    float foamStrandScale = 0.02f;
    float foamAgeMax = 600.0f;
    float foamFtMax = 0.003f;
    float foamFrMax = 0.00012f;
    float foamGbMax = 0.0002f;
    float foamNsMax = 1.0e12f;
    float foamCWind = 0.25f;
    float foamCRock = 0.0f;
    // CPU-side initial injection (debug / validation tests; default 0 = zero foam)
    float foamInitFt = 0.0f;
    float foamInitFr = 0.0f;
    float foamInitGb = 0.0f;
    float foamInitAb = 1.5e-4f;
    float foamInitAs = 5.0e-4f;
    float foamInitAge = 0.0f;
};

// Reads all swash.* / core.gravity / ocean.tide / wind.* params fresh from the registry.
SwashParams readSwashParams();

// General UBO packers (implemented in swash.cpp; kept in one place so kernel layout
// changes are a single edit). fillSwashUB packs per-substep values.
void fillSwashUB(SwashUB& ub, const SwashParams& p, int substep, uint32_t frame,
                 float time, float dtSub);
void fillFoamUB(FoamUB& ub, const SwashParams& p);

// CFL substep count: max(requested, ceil(frameDt / dtCfl)), capped at SWASH_SUB_MAX.
// cfl = 0.45 safety factor; wave speed bound = maxSpeed + sqrt(gravity * hBound).
int swashSubstepCount(float frameDt, int requested, float gravity, float maxSpeed,
                      float hBound, float cell, float cfl = 0.45f);

// ---------------------------------------------------------------- CPU state initialisation
enum class SwashInitMode { Beach, Dry, Bowl, Channel };
bool parseSwashInitMode(const std::string& s, SwashInitMode& out);
const char* swashInitModeName(SwashInitMode m);

struct SwashInitResult {
    double volumeM3 = 0.0;   // initial global water volume [m^3]
    double minBed   = 0.0;   // minimum terrain height in domain [m]
    double maxBed   = 0.0;   // maximum terrain height in domain [m]
    float  maxDepth = 0.0f;  // maximum initial water depth [m]
    float  hBound   = 1.0f;  // conservative depth bound used for CFL planning [m]
    int    wetCells = 0;
};

// Builds initial RGBA32F state/bed arrays (row-major j*SWASH_NX+i) from terrain + forcing only.
//   state: (h [m], qx [m^2/s], qy [m^2/s], foam [0..1 areal concentration])
//   bed:   (wetness [0..1], suspended sediment, stranded foam [0..1], 0)
// Modes are generic test set-ups; the GPU kernel itself has no mode branches:
//   beach   - hydrostatic column to seaLevel over terrain, wetness 1 submerged + capillary fringe.
//   dry     - no water, dry bed.
//   bowl    - closed-basin standing water at seaLevel over terrain (wetness 1 submerged, no fringe).
//   channel - river-like: fill to seaLevel + 0.55 m with initial along-+z momentum q = h*0.9 m/s.
SwashInitResult buildSwashInitialState(const World& w, SwashInitMode mode, float seaLevel,
                                       float inflowMean, float hBoundExtra,
                                       std::vector<float>& state, std::vector<float>& bed,
                                       const std::vector<float>* elevOverride = nullptr);

} // namespace tl
