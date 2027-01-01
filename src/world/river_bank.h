#pragma once
#include "physics/engine/hydrology.h"
#include "world/surface_river.h"
#include <algorithm>

namespace tl {

// Newly generated charts only. The sea-only initial water table also
// leaves the sediment under a highland river nearly empty. Establish a
// shallow saturated bank with a graded transition back to upland soil.
// After initialization rainfall, drainage and plant uptake act on this
// finite inventory. No stage clamp or hidden source runs on live ticks.
inline void initialRiverGroundwater(phys::Hydrology& g,const SurfaceRivers& rivers,
                                    double x0,double z0,double tide,double seaSalt){
    using Water=phys::Groundwater;
    auto& cells=g.aquifer.state.cells;
    if(rivers.empty() || cells.size()!=g.count) return;
    for(int j=0;j<g.nz;++j) for(int i=0;i<g.nx;++i){
        int k=j*g.nx+i;
        if(g.terrain[k]<=tide || g.substrate[k]==phys::ColumnMaterial::Rock) continue;
        const auto r=rivers.sample(x0+(i+.5)*g.dx,z0+(j+.5)*g.dx);
        double stage=r.stageM+tide*r.oceanBlend;
        if(r.cell<0 || stage<=tide || r.bankM>=6) continue;
        double bank=std::max(0.,r.bankM);
        double depth=std::max(0.,g.terrain[k]-stage+.035*bank);
        double target=(Water::thickness-depth)*1000*Water::medium(g.substrate[k]).porosity;
        auto& pore=cells[k];
        if(target<=pore.water) continue;
        double t=std::clamp((6-bank)/4.5,0.,1.);
        double water=(target-pore.water)*t*t*(3-2*t);
        pore.add(Water::Parcel::liquid(water,Water::solute(water,seaSalt*r.oceanBlend),g.columns[k].deepC));
    }
}

} // namespace tl
