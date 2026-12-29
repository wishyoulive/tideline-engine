#include "sim/coast_world.h"
#include "sim/river.h"
#include "core/params.h"
#include <algorithm>
#include <cmath>
#include <cstdio>

namespace tl {

bool parseSwashInitMode(const std::string& s, SwashInitMode& out) {
    if (s.empty() || s == "beach") { out = SwashInitMode::Beach; return true; }
    if (s == "dry") { out = SwashInitMode::Dry; return true; }
    if (s == "bowl") { out = SwashInitMode::Bowl; return true; }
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

void CoastWorldSim::readParams() {
    auto& P = Params::I();
    auto& p = sim.params;
    p.river = riverInlet(river,P.get("swash.runoff",1));
    sim.gravity = std::max(0.0,P.get("core.gravity",9.81));
    if(sim.grid) sim.grid->gravity = sim.gravity;
    p.friction = P.getf("swash.friction", 0.025f);
    p.infiltration = P.getf("swash.infiltration", 2e-4f);
    p.evaporation = P.getf("swash.evaporation", 0.004f);
    p.drainage = P.getf("swash.drainage", 0.02f);
    p.foamGen = P.getf("swash.foamGen", 0.25f);
    p.foamDecay = P.getf("swash.foamDecay", 0.65f);
    p.foamStrand = P.getf("swash.foamStrand", 0.5f);
    p.foamMinDepth = P.getf("swash.foamMinDepth", 0.02f);
    p.foamMax = P.getf("swash.foamMax", 1.0f);
    p.sedimentErode = P.getf("swash.sediment.erode", 0.02f);
    p.sedimentDeposit = P.getf("swash.sediment.deposit", 0.02f);
    p.minDepth = P.getf("swash.minDepth", 1e-4f);
    p.maxSpeed = P.getf("swash.maxSpeed", 20.0f);
    p.substeps = P.getf("swash.substeps", 1.0f);
    p.turbCs = P.getf("swash.turb.cs", 0.12f);
    p.turbDamp = P.getf("swash.turb.damp", 0.2f);
    p.shieldsCrit = P.getf("swash.sediment.shieldsCrit", 0.045f);
    p.settling = P.getf("swash.sediment.settling", 0.01f);
    p.windDrag = P.getf("swash.wind.drag", 0.0012f);
    p.windSpeed = P.getf("wind.speed", 4.5f);
    p.windAngle = P.getf("wind.angle", 0.0f);
    p.canonical = P.getf("shore.canonical", 1.0f) > 0.5f ? 1 : 0;
    p.capillary = P.getf("shore.capillary", 0.2f);
    p.exnerErode = P.getf("shore.exner.erode", 6e-5f);
    p.exnerDeposit = P.getf("shore.exner.deposit", 120.0f);
    p.shoreShieldsCrit = P.getf("shore.shieldsCrit", 0.04f);
    p.rhoBulk = P.getf("shore.rhoBulk", 1643.0f);
    p.mobileDepth = P.getf("shore.mobileDepth", 0.06f);
    p.armourRate = P.getf("shore.armour.rate", 0.5f);
    p.compactRate = P.getf("shore.compact.rate", 0.02f);
    p.maxDz = P.getf("shore.maxDz", 0.06f);
    p.dryTau = P.getf("shore.dryTau", 45.0f);
    p.foamPopulation = P.getf("swash.foam.population", 1.0f) > 0.5f;
    p.foamKThick0 = P.getf("swash.foam.kThick0", 1.4f);
    p.foamKRaft = P.getf("swash.foam.kRaft", 0.30f);
    p.foamRaftYield = P.getf("swash.foam.raftYield", 0.012f);
    p.foamSubFrac = P.getf("swash.foam.subFrac", 0.35f);
    p.foamCBrk = P.getf("swash.foam.C_brk", 1.1f);
    p.foamCTke = P.getf("swash.foam.C_tke", 0.010f);
    p.foamAInjSub = P.getf("swash.foam.aInjSub", 1.5e-4f);
    p.foamAInjSurf = P.getf("swash.foam.aInjSurf", 5.0e-4f);
    p.foamKEp = P.getf("swash.foam.K_ep", 2e-12f);
    p.foamAMin = P.getf("swash.foam.aMin", 5e-6f);
    p.foamFTMax = P.getf("swash.foam.FtMax", 0.003f);
    p.foamFRMax = P.getf("swash.foam.FrMax", 0.00012f);
    p.foamGBMax = P.getf("swash.foam.GbMax", 0.0002f);
    p.foamNsMax = P.getf("swash.foam.NsMax", 1.0e12f);
    p.foamStrandScale = P.getf("swash.foam.strandScale", 0.02f);
    p.foamKStrandMul = P.getf("swash.foam.kStrandMul", 1.2f);
    p.foamCWind = P.getf("swash.foam.C_wind", 0.25f);
    p.foamCRock = P.getf("swash.foam.C_rock", 1.0f);
    p.foamAdvMax = P.getf("swash.foam.advMax", 32.0f);
    p.foamAgeMax = P.getf("swash.foam.ageMax", 600.0f);
    p.foamInitFt = P.getf("swash.foam.initFt", 0.0f);
    p.foamInitFr = P.getf("swash.foam.initFr", 0.0f);
    p.foamInitGb = P.getf("swash.foam.initGb", 0.0f);
    p.foamInitAb = P.getf("swash.foam.initAb", 1.5e-4f);
    p.foamInitAs = P.getf("swash.foam.initAs", 5.0e-4f);
    p.foamInitAge = P.getf("swash.foam.initAge", 0.0f);
}

phys::CoastalMaterial CoastWorldSim::materialAt(const World& world,double x,double z) {
    tl::phys::CoastalMaterial cm;
    const int gx = std::clamp((int)((x - SWASH_X0) / SHORE_CELL), 0, SHORE_NX - 1);
    const int gz = std::clamp((int)((z - SWASH_Z0) / SHORE_CELL), 0, SHORE_NZ - 1);
    const size_t gk = (size_t)gz * (size_t)SHORE_NX + (size_t)gx;
    if (world.matTex.size() >= (gk + 1) * 4u) {
        const uint8_t* px = &world.matTex[gk * 4u];
        const uint32_t flags = px[1];
        cm.rock = (flags & MF_ROCK) != 0 || (flags & MF_OBSTACLE) != 0 || (flags & MF_CLIFF) != 0;
        cm.obstacle = (flags & MF_OBSTACLE) != 0;
        cm.erodible = ((flags & MF_ERODIBLE) != 0) && !cm.rock;
        cm.gravel = (flags & MF_GRAVEL) != 0;
        cm.d50 = 5.0e-5 * std::pow(2.0, (px[2] / 255.0) * 11.0);
        cm.manningMul = std::max(0.3, std::min(2.5, (px[3] / 255.0) * 2.5));
        cm.infiltrationMul = cm.rock ? 0.12 : (cm.gravel ? 0.55 : 1.0);
    }
    return cm;
}

bool CoastWorldSim::init(const World& world, const std::string& mode, float seaLevel, double capillary) {
    SwashInitMode m = SwashInitMode::Beach;
    if (!parseSwashInitMode(mode, m)) {
        fprintf(stderr, "[coast] unknown --sim-init '%s', falling back to beach\n", mode.c_str());
        m = SwashInitMode::Beach;
    }
    initMode = static_cast<int>(m);
    river = world.riverMode() && m==SwashInitMode::Beach ? world.site.river : RiverChart{};
    readParams();
    const int nx = COAST_CPU_NX, ny = COAST_CPU_NZ;
    const size_t n = static_cast<size_t>(nx) * static_cast<size_t>(ny);
    std::vector<double> elev(n, 0.0);
    std::vector<tl::phys::CoastalMaterial> mats(n);
    double minB = 1e30, maxB = -1e30;
    for (int j = 0; j < ny; ++j) {
        const double z = SWASH_Z0 + (j + 0.5) * COAST_CPU_CELL;
        for (int i = 0; i < nx; ++i) {
            const double x = SWASH_X0 + (i + 0.5) * COAST_CPU_CELL;
            double e = world.heightAt(static_cast<float>(x), static_cast<float>(z));
            const float rockTop = world.rockTopAt(static_cast<float>(x), static_cast<float>(z));
            if (rockTop > e) e = rockTop;
            const size_t k = static_cast<size_t>(j) * nx + i;
            elev[k] = e;
            minB = std::min(minB, e); maxB = std::max(maxB, e);
            mats[k] = materialAt(world,x,z);
        }
    }
    // CPU fallback grid is independent of the full-res material texture.
    if (world.matTex.empty()) {
        fprintf(stderr, "[coast] material texture empty (using fallback material properties)\n");
    }
    if (!sim.init(nx, ny, SWASH_X0, SWASH_Z0, COAST_CPU_CELL, 9.81, elev, mats, seaLevel)) {
        fprintf(stderr, "[coast] CoastalSim init failed\n");
        return false;
    }
    readParams();
    sim.params.oceanEdges = world.surfaceMode() && m==SwashInitMode::Beach;
    sim.setInitialState(initMode, seaLevel, capillary);
    applyRiverCurrent();
    initialVolume = sim.volume();
    initialMinBed = minB; initialMaxBed = maxB;
    initialMaxDepth = static_cast<float>(sim.maxDepth());
    initialWetCells = sim.wetCells();
    fprintf(stderr, "[coast] new physics engine: grid=%dx%d cell=%.4f sea=%.3f vol=%.3f min_bed=%.3f max_bed=%.3f max_depth=%.3f wet=%d\n",
            nx, ny, COAST_CPU_CELL, seaLevel, initialVolume, minB, maxB, initialMaxDepth, initialWetCells);
    return true;
}

void CoastWorldSim::applyRiverCurrent(){
    if(river.outlet<0 || !sim.grid) return;
    auto& g=*sim.grid;
    double runoff=Params::I().get("swash.runoff",1);
    for(int j=0;j<sim.ny;++j){
        RiverSection section(river,sim.z0+(j+0.5)*sim.cell,runoff);
        for(int i=0;i<sim.nx;++i){
            int k=j*sim.nx+i;
            section.apply(sim.x0+(i+0.5)*sim.cell,g.bed[k],sim.seaLevel,g.h[k],g.qx[k],g.qy[k]);
            if(g.h[k]>sim.params.minDepth) sim.wetness[k]=1;
        }
    }
}

void CoastWorldSim::applyInitialWaveField(const float waveUbo[23][4]) {
    if (!sim.grid || !waveUbo) return;
    tl::phys::CoastalWaveForcing wf;
    wf.enabled = true;
    wf.count = std::max(0, std::min(10, static_cast<int>(std::lround(waveUbo[0][0]))));
    wf.chop = waveUbo[2][3];
    wf.seaLevel = sim.seaLevel;
    wf.inflowMean = Params::I().getf("swash.inflow.mean", 0.0f);
    for (int i = 0; i < wf.count; ++i) {
        auto& c = wf.comp[i];
        c.kx = waveUbo[3 + i][0]; c.kz = waveUbo[3 + i][1];
        c.k0 = waveUbo[3 + i][2]; c.amp = waveUbo[3 + i][3];
        c.omega = waveUbo[13 + i][0]; c.phase = waveUbo[13 + i][1];
        c.flags = static_cast<int>(std::lround(waveUbo[13 + i][3]));
    }
    sim.superposeIncidentWaves(wf, 0.0);
    applyRiverCurrent();
    initialVolume = sim.volume();
    initialMaxDepth = static_cast<float>(sim.maxDepth());
    initialWetCells = sim.wetCells();
}

// One 2 m catchment cell covers 3x3 CPU cells or 8x8 GPU cells.
// Apply a spatially uniform depth within each block to preserve volume.
void CoastWorldSim::receiveRunoff(const phys::Hydrology& source) {
    using Grid = phys::Hydrology;
    static_assert(COAST_CPU_NX==Grid::nx*3 && COAST_CPU_NZ==Grid::nz*3);
    if(!sim.grid || !source.hasRunoff()) return;
    for(int j=0; j<Grid::nz; ++j) for(int i=0; i<Grid::nx; ++i) {
        double amount = source.image[j*Grid::nx+i].runoff;
        if(amount<=0) continue;
        for(int b=0;b<3;++b) for(int a=0;a<3;++a)
            sim.grid->h[(3*j+b)*COAST_CPU_NX+3*i+a] += amount;
    }
}

void CoastWorldSim::step(double time, float dt, const float waveUbo[23][4],
                         bool wading, float playerX, float playerZ, float playerVX, float playerVZ,
                         float playerFootImpulse, double rainFlux) {
    if (!sim.grid) return;
    readParams();
    sim.seaLevel = Params::I().getf("ocean.tide", 0.0f);
    tl::phys::CoastalWaveForcing wf;
    if (waveUbo) {
        wf.enabled = true;
        wf.count = std::max(0, std::min(10, static_cast<int>(std::lround(waveUbo[0][0]))));
        wf.chop = waveUbo[2][3];
        wf.seaLevel = sim.seaLevel;
        wf.inflowMean = Params::I().getf("swash.inflow.mean", 0.0f);
        for (int i = 0; i < wf.count; ++i) {
            auto& c = wf.comp[i];
            c.kx = waveUbo[3 + i][0];
            c.kz = waveUbo[3 + i][1];
            c.k0 = waveUbo[3 + i][2];
            c.amp = waveUbo[3 + i][3];
            c.omega = waveUbo[13 + i][0];
            c.phase = waveUbo[13 + i][1];
            c.flags = static_cast<int>(std::lround(waveUbo[13 + i][3]));
        }
    }
    sim.waves = wf;
    auto& p = sim.params;
    p.rainFlux = rainFlux;
    p.wadeActive = wading;
    p.playerX = playerX; p.playerZ = playerZ;
    p.playerVX = playerVX; p.playerVZ = playerVZ;
    p.playerRadius = 0.36;
    p.footImpulse = playerFootImpulse;
    sim.step(static_cast<double>(dt), time);
}

} // namespace tl
