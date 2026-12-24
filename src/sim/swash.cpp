// Swash simulation CPU support: parameter snapshot, UBO packing, CFL planning and
// generic initial-condition builders (terrain + forcing only; no biome branches).
#include "sim/swash.h"
#include "core/params.h"
#include <algorithm>
#include <cmath>
#include <cstring>

namespace tl {

SwashParams readSwashParams() {
    auto& P = Params::I();
    SwashParams p;
    p.enabled      = P.getf("swash.enabled", 1.0);
    p.friction     = P.getf("swash.friction", 0.025);
    p.infiltration = P.getf("swash.infiltration", 2e-4);
    p.evaporation  = P.getf("swash.evaporation", 5e-4);
    p.drainage     = P.getf("swash.drainage", 2e-3);
    p.foamGen      = P.getf("swash.foamGen", 0.25);
    p.foamDecay    = P.getf("swash.foamDecay", 0.65);
    p.foamStrand   = P.getf("swash.foamStrand", 0.5);
    p.foamMinDepth = P.getf("swash.foamMinDepth", 0.02);
    p.foamMax      = P.getf("swash.foamMax", 1.0);
    p.inflowMean   = P.getf("swash.inflow.mean", 0.0);
    p.inflowAmp    = P.getf("swash.inflow.amp", 0.235) * P.getf("ocean.swell", 1.0);
    p.inflowPeriod = P.getf("swash.inflow.period", 9.0);
    p.inflowAmp2   = P.getf("swash.inflow.amp2", 0.12);
    p.inflowPeriod2= P.getf("swash.inflow.period2", 5.5);
    p.inflowPhase  = P.getf("swash.inflow.phase", 0.0);
    p.inflowAngle  = P.getf("swash.inflow.angle", 0.0);
    p.sedimentErode   = P.getf("swash.sediment.erode", 0.02);
    p.sedimentDeposit = P.getf("swash.sediment.deposit", 0.02);
    p.minDepth     = P.getf("swash.minDepth", 1e-4);
    p.maxSpeed     = P.getf("swash.maxSpeed", 20.0);
    p.substeps     = P.getf("swash.substeps", 3.0);
    p.gravity      = P.getf("core.gravity", 9.81);
    p.seaLevel     = P.getf("ocean.tide", 0.0);
    p.turbCs       = P.getf("swash.turb.cs", 0.12);
    p.turbDamp     = P.getf("swash.turb.damp", 0.2);
    p.shieldsCrit  = P.getf("swash.sediment.shieldsCrit", 0.045);
    p.settling     = P.getf("swash.sediment.settling", 0.01);
    p.windDrag     = P.getf("swash.wind.drag", 0.0012);
    p.windSpeed    = P.getf("wind.speed", 4.5);
    p.windAngle    = P.getf("wind.angle", 0.0);
    p.capillary    = P.getf("shore.capillary", 0.20);
    p.canonical    = P.getf("shore.canonical", 1.0);
    p.exnerErode   = P.getf("shore.exner.erode", 6e-5);
    p.exnerDeposit = P.getf("shore.exner.deposit", 120.0);
    p.rhoBulk      = P.getf("shore.rhoBulk", 1643.0);
    p.mobileDepth  = P.getf("shore.mobileDepth", 0.06);
    p.armourRate   = P.getf("shore.armour.rate", 0.5);
    p.compactRate  = P.getf("shore.compact.rate", 0.02);
    p.maxDz        = P.getf("shore.maxDz", 0.06);
    p.dryTau       = P.getf("shore.dryTau", 45.0);
    p.shoreShieldsCrit = P.getf("shore.shieldsCrit", 0.04);
    p.capillary    = 0.2f;
    // ---- w3 foam population parameters ----
    p.foamPopulation = P.getf("swash.foam.population", 1.0);
    p.foamKThick0    = P.getf("swash.foam.kThick0", 0.55);
    p.foamKRaft      = P.getf("swash.foam.kRaft", 0.06);
    p.foamRaftYield  = P.getf("swash.foam.raftYield", 0.06);
    p.foamSubFrac    = P.getf("swash.foam.subFrac", 0.35);
    p.foamCBrk       = P.getf("swash.foam.C_brk", 0.060);
    p.foamCTke       = P.getf("swash.foam.C_tke", 0.006);
    p.foamAInjSub    = P.getf("swash.foam.aInjSub", 1.5e-4);
    p.foamAInjSurf   = P.getf("swash.foam.aInjSurf", 5.0e-4);
    p.foamKEp        = P.getf("swash.foam.K_ep", 2.0e-12);
    p.foamAMin       = P.getf("swash.foam.aMin", 5.0e-6);
    p.foamHmixMax    = P.getf("swash.foam.HmixMax", 0.5);
    p.foamAdvMax     = P.getf("swash.foam.advMax", 32.0);
    p.foamCCs        = P.getf("swash.foam.C_cs", 0.5);
    p.foamCCt        = P.getf("swash.foam.C_ct", 0.6);
    p.foamCBrkSurf   = P.getf("swash.foam.C_brksurf", 0.8);
    p.foamCKb        = P.getf("swash.foam.C_kb", 0.1);
    p.foamARef       = P.getf("swash.foam.aRef", 1.0e-3);
    p.foamKStrandMul = P.getf("swash.foam.kStrandMul", 0.5);
    p.foamStrandScale= P.getf("swash.foam.strandScale", 0.02);
    p.foamAgeMax     = P.getf("swash.foam.ageMax", 600.0);
    p.foamFtMax      = P.getf("swash.foam.FtMax", 0.08);
    p.foamFrMax      = P.getf("swash.foam.FrMax", 0.03);
    p.foamGbMax      = P.getf("swash.foam.GbMax", 0.05);
    p.foamNsMax      = P.getf("swash.foam.NsMax", 1.0e12);
    p.foamCWind      = P.getf("swash.foam.C_wind", 0.25);
    p.foamCRock      = P.getf("swash.foam.C_rock", 0.0);
    p.foamInitFt     = P.getf("swash.foam.initFt", 0.0);
    p.foamInitFr     = P.getf("swash.foam.initFr", 0.0);
    p.foamInitGb     = P.getf("swash.foam.initGb", 0.0);
    p.foamInitAb     = P.getf("swash.foam.initAb", 1.5e-4);
    p.foamInitAs     = P.getf("swash.foam.initAs", 5.0e-4);
    p.foamInitAge    = P.getf("swash.foam.initAge", 0.0);
    return p;
}

void fillSwashUB(SwashUB& ub, const SwashParams& p, int substep, uint32_t frame,
                 float time, float dtSub) {
    ub.zero();
    // u[0] = (nx, nz, substep, frame)
    ub.u[0][0] = (float)SWASH_NX; ub.u[0][1] = (float)SWASH_NZ;
    ub.u[0][2] = (float)substep;  ub.u[0][3] = (float)frame;
    // u[1] = (x0, z0, cell, dt)
    ub.u[1][0] = SWASH_X0; ub.u[1][1] = SWASH_Z0; ub.u[1][2] = SWASH_CELL; ub.u[1][3] = dtSub;
    // u[2] = (time, seaLevel, gravity, friction)
    ub.u[2][0] = time; ub.u[2][1] = p.seaLevel; ub.u[2][2] = p.gravity; ub.u[2][3] = p.friction;
    // u[3] = (infiltration, evaporation, drainage, foamGen)
    ub.u[3][0] = p.infiltration; ub.u[3][1] = p.evaporation; ub.u[3][2] = p.drainage; ub.u[3][3] = p.foamGen;
    // u[4] = (foamDecay, foamStrand, foamMinDepth, foamMax)
    ub.u[4][0] = p.foamDecay; ub.u[4][1] = p.foamStrand; ub.u[4][2] = p.foamMinDepth; ub.u[4][3] = p.foamMax;
    // u[5] = (inflowAmp, inflowPeriod, inflowMean, inflowAngle)
    ub.u[5][0] = p.inflowAmp; ub.u[5][1] = p.inflowPeriod; ub.u[5][2] = p.inflowMean; ub.u[5][3] = p.inflowAngle;
    // u[6] = (inflowAmp2, inflowPeriod2, inflowPhase, minDepth)
    ub.u[6][0] = p.inflowAmp2; ub.u[6][1] = p.inflowPeriod2; ub.u[6][2] = p.inflowPhase; ub.u[6][3] = p.minDepth;
    // u[7] = (sedimentErode, sedimentDeposit, maxSpeed, canonicalShoreFlag)
    ub.u[7][0] = p.sedimentErode; ub.u[7][1] = p.sedimentDeposit; ub.u[7][2] = p.maxSpeed; ub.u[7][3] = p.canonical;
    // u[8] = (turbCs, turbDamp, shieldsCrit, settling)  [extended closure contract]
    ub.u[8][0] = p.turbCs; ub.u[8][1] = p.turbDamp; ub.u[8][2] = p.shieldsCrit; ub.u[8][3] = p.settling;
    // u[9] = (windDrag, windSpeed, windAngle, pad)
    ub.u[9][0] = p.windDrag; ub.u[9][1] = p.windSpeed; ub.u[9][2] = p.windAngle; ub.u[9][3] = 0.0f;
}

void fillFoamUB(FoamUB& ub, const SwashParams& p) {
    ub.zero();
    auto set=[&](int i, float a, float b, float c, float d){ ub.f[i][0]=a; ub.f[i][1]=b; ub.f[i][2]=c; ub.f[i][3]=d; };
    set(0, p.foamKThick0, p.foamKRaft, p.foamRaftYield, p.foamSubFrac);
    set(1, p.foamCBrk, p.foamCTke, p.foamAInjSub, p.foamAInjSurf);
    set(2, p.foamKEp, p.foamAMin, p.foamHmixMax, p.foamAdvMax);
    set(3, p.foamCCs, p.foamCCt, p.foamCBrkSurf, p.foamCKb);
    set(4, p.foamARef, p.foamKStrandMul, p.foamStrandScale, p.foamAgeMax);
    set(5, p.foamFtMax, p.foamFrMax, p.foamGbMax, p.foamNsMax);
    set(6, p.foamCWind, p.foamCRock, p.foamPopulation, 0.0f);
}

int swashSubstepCount(float frameDt, int requested, float gravity, float maxSpeed,
                      float hBound, float cell, float cfl) {
    if (!(frameDt > 0.0f)) return 1;
    float c = std::fabs(maxSpeed) + std::sqrt(std::max(0.0f, gravity) * std::max(hBound, 0.01f));
    float dtMax = std::max(1e-6f, cfl * cell / std::max(c, 1e-3f));
    int n = std::max(1, requested);
    int nCfl = (int)std::ceil(frameDt / dtMax - 1e-6f);
    n = std::max(n, nCfl);
    n = std::min(n, SWASH_SUB_MAX);
    return n;
}

bool parseSwashInitMode(const std::string& s, SwashInitMode& out) {
    if (s.empty() || s == "beach") { out = SwashInitMode::Beach; return true; }
    if (s == "dry")   { out = SwashInitMode::Dry;   return true; }
    if (s == "bowl")  { out = SwashInitMode::Bowl;  return true; }
    if (s == "channel") { out = SwashInitMode::Channel; return true; }
    return false;
}
const char* swashInitModeName(SwashInitMode m) {
    switch (m) {
        case SwashInitMode::Beach: return "beach";
        case SwashInitMode::Dry: return "dry";
        case SwashInitMode::Bowl: return "bowl";
        case SwashInitMode::Channel: return "channel";
    }
    return "beach";
}

SwashInitResult buildSwashInitialState(const World& w, SwashInitMode mode, float seaLevel,
                                       float inflowMean, float hBoundExtra,
                                       std::vector<float>& state, std::vector<float>& bed,
                                       const std::vector<float>* elevOverride) {
    (void)inflowMean;
    SwashInitResult res;
    const size_t n = (size_t)SWASH_NX * (size_t)SWASH_NZ;
    state.assign(n * 4, 0.0f);
    bed.assign(n * 4, 0.0f);
    res.minBed = 1e30; res.maxBed = -1e30;

    const float capillary = 0.20f;      // capillary fringe band [m] for the beach init
    const float channelFill = 0.55f;    // channel init water column above sea level [m]
    const float channelU = 0.9f;        // channel init along-channel (+z) velocity [m/s]
    const double A = swashCellArea();
    double vol = 0.0;

    for (int j = 0; j < SWASH_NZ; ++j) {
        for (int i = 0; i < SWASH_NX; ++i) {
            float x, z; swashCellCenter(i, j, x, z);
            float bz = elevOverride ? (*elevOverride)[((size_t)j * SWASH_NX + i)] : w.heightAt(x, z);
            res.minBed = std::min(res.minBed, (double)bz);
            res.maxBed = std::max(res.maxBed, (double)bz);
            float h = 0.0f, qx = 0.0f, qy = 0.0f, foam = 0.0f;
            float wet = 0.0f;
            switch (mode) {
                case SwashInitMode::Beach: {
                    h = std::max(0.0f, seaLevel - bz);
                    if (h > 0.0f) wet = 1.0f;
                    else wet = std::min(1.0f, std::max(0.0f, 1.0f - (bz - seaLevel) / capillary));
                    break;
                }
                case SwashInitMode::Dry: {
                    h = 0.0f; wet = 0.0f;
                    break;
                }
                case SwashInitMode::Bowl: {
                    // Standing water pooled in the terrain basin at sea level, no capillary fringe.
                    h = std::max(0.0f, seaLevel - bz);
                    wet = h > 0.0f ? 1.0f : 0.0f;
                    break;
                }
                case SwashInitMode::Channel: {
                    // River-like test: water column + initial momentum along +z (landward);
                    // constant seaward-boundary inflow sustains the flow without ocean assumptions.
                    h = std::max(0.0f, (seaLevel + channelFill) - bz);
                    qy = h * channelU;
                    wet = h > 0.0f ? 1.0f : 0.0f;
                    break;
                }
            }
            if (!(h > 0.0f)) { h = 0.0f; qx = 0.0f; qy = 0.0f; foam = 0.0f; }
            size_t idx = ((size_t)j * SWASH_NX + i) * 4;
            state[idx + 0] = h; state[idx + 1] = qx; state[idx + 2] = qy; state[idx + 3] = foam;
            bed[idx + 0] = wet; bed[idx + 1] = 0.0f; bed[idx + 2] = 0.0f; bed[idx + 3] = 0.0f;
            res.maxDepth = std::max(res.maxDepth, h);
            vol += (double)h * A;
            if (h > 1e-3f) res.wetCells++;
        }
    }
    res.volumeM3 = vol;
    res.hBound = std::max(1.0f, seaLevel + hBoundExtra - (float)res.minBed + 0.5f);
    return res;
}

} // namespace tl
