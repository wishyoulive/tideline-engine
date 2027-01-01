#pragma once
#include "world/surface_region.h"
#include <cstdint>
#include <map>

namespace tl {

struct SurfaceFrame;

// Each shovel operation changes a one-metre square in its original chart.
// A destination window samples those squares directly. It never writes its
// filtered copy back into the world or into an inactive region's record.
struct Earthworks {
    static constexpr int side=1024, levels=11;
    static constexpr double maxVolume=32000; // full range of the surface heightfield
    using Cells=std::map<uint32_t,double>;
    std::map<int64_t,Cells> volume; // chart, row-major source cell, signed m³

    bool change(int64_t chart,uint32_t index,double cubicMetres);
    double netVolume() const;
    struct Window {
        Cells depth; // metres, positive upwards
        int pitch=1; // metres, number of cells per row is side / pitch
        unsigned charts=0;
        double netVolume() const;
    };
    // A fixed 1024 m square with cells of width 2^level metres.
    // Boundary cells retain only their share of each stroke.
    bool project(int64_t chart,unsigned level,Window& out) const;
    bool project(const SurfaceFrame& frame,unsigned level,Window& out) const;
};

} // namespace tl
