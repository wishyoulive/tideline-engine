#pragma once
#include "sim/state_block.h"
#include "physics/engine/hydrology.h"
#include <cstring>

namespace tl {

// Group like components for lossless packing. No padding, gas headspaces
// or embedded solid rock travel in the two dissolved groundwater phases.
template<bool reading, class Archive, class State>
void carbonateArchive(Archive& a,State& s,bool hasAquifer,uint32_t version){
    using F=phys::CarbonateField;
    constexpr size_t cells=phys::Hydrology::count;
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
    // A legacy region can be paged out again before it has ever been
    // activated and seeded from its real substrate and water reservoirs.
    if(version>=19) a(s.oxygenReady);
    if(s.oxygenReady) {
        if(version<19){ a.good=false; return; }
        a(b.initial.oxygen,b.initial.labile,b.rain.oxygen,b.sea.oxygen,
          b.runoff.oxygen,b.leached.oxygen,b.airOxygen,b.respired);
    }
    if(!a.good) return;
    const size_t length=cells*((s.oxygenReady ? 14 : 10)*sizeof(double)+sizeof(uint32_t)+2*sizeof(float));
    const size_t limit=length+length/state_block::block+16;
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
    if(s.oxygenReady){
        for(auto phase:{&C::film,&C::soil,&C::ground})
            field([&](auto& cell)->auto& {return (cell.*phase).oxygen;});
        field([](auto& c)->auto& {return c.labile;});
    }
    if(!hasAquifer) for(const auto& c:s.cells)
        if(c.ground.dic || c.ground.calcium || c.ground.alkalinity || c.ground.oxygen){ a.good=false; return; }
    if constexpr(reading) a.good &= F::valid(s);
    else {
        packed=packState(raw);
        if(packed.empty()){ a.good=false; return; }
        a.block(packed,limit);
    }
}

} // namespace tl
