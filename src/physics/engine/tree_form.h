#pragma once
#include <algorithm>
#include <array>
#include <cstdint>

// The standing forest and the contact simulation share the same low
// frequency shape in tree space. Each organ still has its own variation.
namespace tl::phys::fol::tree {
struct Scale { double height,radius; };
inline Scale scale(uint32_t seed,double days,double moisture) {
    const double age=days>0?std::min(1.,days/600):1.;
    const double vigor=(.90+.10*age)*(.92+.10*std::clamp(moisture,0.,1.));
    // Preserve the stand's SplitMix64 draws without a planet.cpp
    // dependency in standalone plant simulations.
    auto unit=[](uint64_t x){
        x+=0x9E3779B97F4A7C15ULL;
        x=(x^(x>>30))*0xBF58476D1CE4E5B9ULL;
        x=(x^(x>>27))*0x94D049BB133111EBULL;
        return double((x^(x>>31))>>11)/9007199254740992.;
    };
    return {vigor*(.89+.22*unit(seed)),vigor*(.83+.34*unit(seed+1u))};
}

struct Habit {
    double heading,phase,lean,bow;
};
inline Habit habit(bool palm,unsigned variant) {
    // Heading and crown phase in radians, horizontal offsets in metres.
    constexpr std::array<Habit,4> palmHabit{{
        {1.14,4.27,.63,-.19},{3.75,5.13,1.05,.16},{4.91,.52,.40,.09},{.34,2.37,.89,-.11}}};
    constexpr std::array<Habit,4> pineHabit{{
        {3.14,.35,.15,.04},{4.25,1.65,.29,-.05},{2.29,3.72,.23,.03},{.83,5.44,.19,.05}}};
    return (palm?palmHabit:pineHabit)[variant%4];
}
constexpr double goldenAngle=2.39996323;
constexpr double pineStem=5.62,palmStem=5.18;
constexpr double reach(double t) { return 1.965-1.41*t*(.61+.39*t); }
constexpr double frondAge(uint32_t i) { return std::min(1.,i/16.); }
constexpr double frondPitch(double age) { return .40+1.23*age; }
constexpr double frondRise(double age) { return .07+.15*age; }
constexpr double frondArc(double age) { return .78+1.13*age; }
constexpr double frondBend(double t) { return t*(.64+.36*t); }
} // namespace tl::phys::fol::tree
