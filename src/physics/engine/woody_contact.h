#pragma once

#include "physics/engine/scene_motion.h"
#include <cstddef>
#include <vector>

namespace tl::phys::fol {

struct FoliageSystem;

// Immutable between rebuilds. Geometry is copied from the live world poses
// so queries stay valid even if a plant or detached part changes address.
class WoodyContact {
public:
    static constexpr int material = Obstacle::timber;
    void rebuild(const FoliageSystem& foliage,bool structures=false);
    void clear();
    std::size_t size() const { return segments.size(); }
    // Deepest overlap, with ties in source order. Leaves out untouched on a miss.
    bool overlap(rd::Vec3 center, double radius, Obstacle& out) const;
    // Furthest clear position along a short reach, from a clear eye or
    // hand pose to the requested grip. Static overlap is resolved separately.
    rd::Vec3 reach(rd::Vec3 from, rd::Vec3 to, double radius) const;

private:
    struct Segment {
        rd::Vec3 base, axis;
        double length, r0, r1, slope, side;
    };
    struct Bounds {
        rd::Vec3 lo, hi;
        std::size_t first, last, skip;
    };
    std::vector<Segment> segments;
    std::vector<Bounds> plants, tree;
    void split(std::size_t begin, std::size_t end);
};

} // namespace tl::phys::fol
