#pragma once
#include "sim/state_block.h"
#include "physics/engine/hydrology.h"
#include <cstring>

namespace tl {

// Group like components for lossless packing. No padding, gas headspaces
// or embedded solid rock travel in the two dissolved groundwater phases.
template<bool reading, class Archive, class State>
void carbonateArchive(Archive& a,State& s,bool hasAquifer){
    using F=phys::CarbonateField;
    constexpr size_t cells=phys::Hydrology::count;
    constexpr size_t length=cells*(10*sizeof(double)+sizeof(uint32_t)+2*sizeof(float));
    bool active=!s.cells.empty();
    if constexpr(!reading){
        if(!F::valid(s)){ a.good=false; return; }
    }
    a(active);
    if(!a.good || !active) return;
    a(s.phase,s.co2Pa,s.grainDiameterM);
    auto totals=[&](auto& t){ a(t.carbon,t.calcium,t.alkalinity); };
    auto& b=s.budget;
    totals(b.initial);
    totals(b.rain);
    totals(b.spray);
    totals(b.sea);
    totals(b.runoff);
    totals(b.leached);
    a(b.air,b.dissolved,b.reactionJ,b.sensibleJ,b.bathJ);
    if(!a.good) return;
    constexpr size_t limit=length+length/state_block::block+16;
    std::vector<uint8_t> packed,raw;
    if constexpr(reading){
        a.block(packed,limit);
        if(!a.good || !unpackState(packed,raw,length) || raw.size()!=length){
            a.good=false;
            return;
        }
        s.cells.resize(cells);
    } else raw.resize(length);
    size_t cursor=0;
    auto field=[&](auto get){
        for(auto& cell:s.cells){
            auto& value=get(cell);
            if constexpr(reading) std::memcpy(&value,raw.data()+cursor,sizeof(value));
            else std::memcpy(raw.data()+cursor,&value,sizeof(value));
            cursor+=sizeof(value);
        }
    };
    using C=F::Cell;
    using P=phys::CarbonateState;
    for(auto phase:{&C::film,&C::soil,&C::ground})
        for(auto part:{&P::dic,&P::calcium,&P::alkalinity})
            field([&](auto& cell)->auto& {return cell.*phase.*part;});
    field([](auto& c)->auto& {return c.film.calcite;});
    field([](auto& c)->auto& {return c.wetTicks;});
    field([](auto& c)->auto& {return c.pH;});
    field([](auto& c)->auto& {return c.omega;});
    if(!hasAquifer) for(const auto& c:s.cells)
        if(c.ground.dic!=0 || c.ground.calcium!=0 || c.ground.alkalinity!=0){ a.good=false; return; }
    if constexpr(reading) a.good &= F::valid(s);
    else {
        packed=packState(raw);
        if(packed.empty()){ a.good=false; return; }
        a.block(packed,limit);
    }
}

} // namespace tl
