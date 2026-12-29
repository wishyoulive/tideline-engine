#pragma once
#include "world/rock_support.h"
#include "world/shore_state.h"
#include <array>
#include <cmath>
#include <map>

namespace tl {

// Only independent coordinates leave the region. Geometry and fixed
// reference heights come from the reproducible undisturbed rock field.
struct RockFall {
    double depth=0, speed=0; // metres down from rest, m/s down
};
struct RockMotionState {
    std::map<uint32_t,RockFall> rocks;
    uint64_t awake=0;
    double elapsed=0;
    static constexpr double interval=1./120.;
    double depth(uint32_t id) const {
        auto it=rocks.find(id);
        return it==rocks.end()?0.:it->second.depth;
    }
    bool valid(size_t count=64) const {
        if(count>64 || (count<64 && (awake>>count)) || !(elapsed>=0 && elapsed<interval) ||
           (!awake && elapsed!=0)) return false;
        for(const auto& [id,m]:rocks)
            if(id>=count || !(m.depth>=0 && m.depth<=4100 && m.speed>=0 && m.speed<=1e5) ||
               (m.speed>0 && !(awake&(uint64_t(1)<<id)))) return false;
        return true;
    }
};

struct FallWater {
    double level=-1e9;
    double density=1025;
};
struct RockImpact {
    V3 point{};
    int support=-1;
    double relativeSpeed=0, heatJ=0;
};
struct RockMotionResult {
    uint64_t moved=0;
    std::array<RockImpact,64> impacts{};
    // Absolute vertical momentum dissipated by the water. The coast
    // solver accepts a symmetric horizontal disturbance from this budget.
    std::array<double,64> dragNs{};
    double workJ=0, buoyancyJ=0, dragJ=0, impactJ=0;
};

class RockDynamics {
    std::vector<RockRec> reference;
    RockSupportSolver solver;
    RockMotionState current;
    void apply(World& w, uint32_t id, double depth) const;
    uint64_t nearby(const World& w,double x,double z,double radius) const;
    void tick(World& w,double g,const std::array<FallWater,64>& water,RockMotionResult& result);
public:
    void reset(const World& w);
    const RockMotionState& state() const { return current; }
    float referenceY(size_t id) const {return reference.at(id).centerRad.y;}
    // Apply saved cuts to original coordinates, then apply the final drop.
    // This also makes repeatedly loading the same checkpoint idempotent.
    void rewind(World& w);
    bool poseAtStrike(World& w,uint32_t id,double depth) const;
    bool restore(World& w,const RockMotionState& state);
    void wake(const World& w,double x,double z,double radius);
    RockMotionResult advance(World& w,double dt,double gravity,const std::array<FallWater,64>& water={});
};
} // namespace tl
