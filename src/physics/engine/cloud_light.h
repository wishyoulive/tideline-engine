#pragma once
#include "physics/vector3.h"
#include "world/shore_state.h"
#include <span>

namespace tl::phys {

// x and z form the horizontal plane. Data are x-fastest, then z, then y,
// matching the atmospheric grid on the CPU and the volume texture.
struct CloudLight {
    static constexpr unsigned defaultSweeps=16, maxSweeps=64;
    struct Grid {
        int nx,ny,nz;
        double dx,dy,dz;
    };
    struct Budget {
        double incident=0, directEscape=0, diffuseEscape=0;
        double absorbed=0, remaining=0;
        unsigned sweeps=0;
        bool valid=false;
        double imbalance() const {
            return incident-directEscape-diffuseEscape-absorbed-remaining;
        }
    };
    // Extinction channels in 1/m: droplets, ice, precipitation, unused.
    // Output xyz = first angular moment in the direction of photon travel,
    // w = total angular integral, each relative to the normal solar beam.
    // Optional beam output is the mean direct transmission in each cell,
    // using the same forward delta removal as the scattered source.
    // Each sweep integrates all scattering orders inside each cell, then
    // transfers light to the rest of the grid. Excludes the direct beam.
    // Flux totals use a unit beam of 1 W/m².
    static Budget solve(Grid grid, std::span<const F4> extinction, Vec3 toSun,
                        std::span<F4> light, unsigned sweeps=defaultSweeps,
                        double tolerance=0.0005, double dropletG=.85,
                        std::span<float> transmission={});
};
} // namespace tl::phys
