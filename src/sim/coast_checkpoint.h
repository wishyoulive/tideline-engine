#pragma once
#include "sim/coast_contract.h"
#include "sim/wave_timestep.h"
#include "sim/surf_water.h"
#include <vector>
#include <array>

namespace tl {

inline constexpr int DUST_COUNT=300,SAND_COUNT=1500,SPRAY_COUNT=4000;
inline constexpr int sceneParticles=DUST_COUNT+SAND_COUNT+SPRAY_COUNT;

struct SwashAudioStats {
    float waveEnergy=0.25f; // ~0.05 calm .. ~1.5 storm
    float shoreFlow=0;      // mean wet-cell speed [m/s]
    float foam=0;
    bool valid=false;
};

struct CoastCheckpoint {
    using Block=std::vector<uint8_t>;
    static constexpr size_t planeBytes=size_t(SWASH_NX)*SWASH_NZ*sizeof(F4);
    static constexpr size_t particleBytes=sceneParticles*2*sizeof(F4);
    static constexpr int patchSide=12,patchCells=patchSide*patchSide,maxPatches=64;
    struct Probe { int x,z; };
    int backend=-1,mode=0;
    uint32_t frame=0;
    double initialVolume=0,minBed=0,tileTime=0;
    WaveTimestep step;
    SwashAudioStats sound;
    bool shoreValid=false;
    std::vector<Probe> probes;
    std::vector<F4> samples;
    std::vector<SurfWaterSum> water;
    std::vector<float> shore;
    Block cpu, particles;
    // GPU fields in upload order. The unused ping-pong destination and
    // reduction scratch can be overwritten completely on the next step.
    std::array<Block,5> planes;
    bool active() const { return backend>=0; }
};
} // namespace tl
