#pragma once
#include "world/ground_cover.h"
#include <array>
#include <vector>

namespace tl {

// Red is a chart-scale estimate of the accumulated fall from nearby crowns.
// GBA form a separate 2 m repeat of resolved slopes and plant fragments.
struct LitterMap {
    static constexpr int size=1024, levels=6;
    using Pixel=std::array<uint8_t,4>;
    std::array<size_t,levels> offset{};
    std::vector<Pixel> pixels;
    void build(std::span<const GroundCrown> crowns,uint32_t seed);
};
} // namespace tl
