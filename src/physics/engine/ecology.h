#pragma once
#include <cstdint>

namespace tl::phys::fol {

// Individual intertidal scavenger. The home range and skeleton index are
// reconstructed from the habitat seed. Mass fields track dry organic matter.
struct Crab {
    double x=0, z=0, vx=0, vz=0, yaw=0, gait=0;
    double reserveKg=0.0008, age=0, wasteKg=0, trait=1;
    uint32_t generation=0;
    bool alive=true;
    double homeX=0, homeZ=0;
    uint32_t rig=0;
};

} // namespace tl::phys::fol
