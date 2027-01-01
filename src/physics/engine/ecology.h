#pragma once
#include "physics/engine/scene_motion.h"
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

// Local shorebird, with the territory centre and current foot-plane height
// in the associated rig. Distances in metres, times in seconds, angles in
// radians. Food, reserves and losses use the crab's dry-matter equivalent.
struct Shorebird {
    enum Joint : unsigned {
        Body, Neck, Head, Tail, LeftLeg, LeftShin, LeftFoot, RightLeg, RightShin, RightFoot,
        LeftWing, LeftHand, RightWing, RightHand, joints
    };
    static constexpr unsigned maxCount=3;
    static constexpr double range=12, startKg=.0042, feedBelowKg=.0045, capacityKg=.009;
    static constexpr double throat=.087, upper=.099, lower=.108, arm=.116;
    static constexpr rd::Vec3 billTip{0,-.026,.116};
    uint32_t rig=0, captures=0;
    double x=0,z=0,vx=0,vy=0,vz=0,yaw=0;
    double age=0,stride=0,beat=0,spread=0,alert=0,probe=0,cooldown=0;
    double reserveKg=startKg, ingestedKg=0, wasteKg=0;
    bool alive() const { return reserveKg>0; }
    bool operator==(const Shorebird&) const = default;
};

// Shared short-range occlusion test for predators and their prey.
bool wildlifeRay(const SceneQuery&,rd::Vec3 start,rd::Vec3 end);

} // namespace tl::phys::fol
