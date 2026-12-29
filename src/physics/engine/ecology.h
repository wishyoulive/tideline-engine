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
    // Escape direction and intensity survive brief loss of sight. The
    // signed side preference decays after navigating around an obstacle.
    double alert=0, retreatX=0, retreatZ=0, feeding=0, detour=0;

    static constexpr double capacityKg=0.002;
    static constexpr double joulesPerKg=16.7e6;
    double energyJ() const { return reserveKg*joulesPerKg; }
    bool validEncounter() const {
        const double d=retreatX*retreatX+retreatZ*retreatZ;
        return alert>=0 && alert<=1 && feeding>=0 && feeding<=1 &&
               detour>=-1 && detour<=1 && d<=1.00000001 &&
               (alert==0 || d>=0.99999999);
    }
};

} // namespace tl::phys::fol
