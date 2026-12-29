#pragma once
#include "core/math.h"
#include <cstdint>
#include <memory>

namespace tl {
struct World;

struct RockSupport {
    bool valid = false;
    int onRock = -1;           // limiting rock, or -1 for the terrain
    double dropM = 0;          // legal travel along -Y from the current pose
    double terrainDropM = 0;   // ignoring all neighboring rocks
    double footprintM2 = 0;
    double supportM2 = 0;      // estimated current projected contact area
    double workJ = 0;          // gravitational energy released over dropM
    V3 contact{};              // point on the limiting support in world metres
};

// Read-only query. Retain one solver between edits and settling ticks.
// Shape, translation and changes to the underlying terrain are detected.
class RockSupportSolver {
public:
    RockSupportSolver();
    ~RockSupportSolver();
    RockSupportSolver(RockSupportSolver&&) noexcept;
    RockSupportSolver& operator=(RockSupportSolver&&) noexcept;
    RockSupport evaluate(const World& world,std::uint32_t rock);
    void clear() noexcept;
private:
    struct Cache;
    std::unique_ptr<Cache> cache_;
};
} // namespace tl
