#pragma once
// Consumer bridge between the world/parameters and the engine-owned CoastalSim.
// The bridge builds the coast bed from World and translates runtime parameters into engine
// simulation intent; it never owns simulation equations. Renderer reads snapshots only.
#include "sim/coast_contract.h"
#include "world/world.h"
#include "physics/engine/coastal.h"
#include "physics/engine/hydrology.h"
#include <string>
#include <vector>

namespace tl {

class CoastWorldSim {
public:
    tl::phys::CoastalSim sim;
    double initialVolume = 0.0;
    double initialMinBed = 0.0, initialMaxBed = 0.0;
    float initialMaxDepth = 0.0f;
    int initialWetCells = 0;
    int initMode = 0;
    RiverChart river;

    bool init(const World& world, const std::string& mode, float seaLevel, double capillary);
    static phys::CoastalMaterial materialAt(const World& world,double x,double z);
    static phys::CoastalWaveForcing forcing(const float waveUbo[23][4], double seaLevel);
    void applyInitialWaveField(const float waveUbo[23][4], double time);
    void applyRiverCurrent();
    void readParams();
    void receiveRunoff(const phys::Hydrology& source);
    void step(double time, float dt, const float waveUbo[23][4],
              bool wading, float playerX, float playerZ, float playerVX, float playerVZ,
              float playerFootImpulse, double rainFlux);

    const std::vector<double>& stateH() const { return sim.grid->h; }
    double volume() const { return sim.volume(); }
};

} // namespace tl
