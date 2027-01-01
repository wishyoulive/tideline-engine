#pragma once
#include "physics/engine/provisions.h"
#include "physics/engine/hydrology.h"
#include "physics/engine/fabric.h"

namespace tl::phys {

// Transactions on finite stocks. A failed transfer must leave both
// inventories, column energy, display snapshot and audit totals intact.
struct ProvisionExchange {
    static constexpr double area=Hydrology::dx*Hydrology::dx;
    static constexpr double minKg=.001;
    static CarbonateState scale(CarbonateState s,double f){
        CarbonateState q{s.dic*f,s.alkalinity*f,s.calcium*f};
        q.oxygen=s.oxygen*f;
        return q;
    }
    static bool film(WaterVessel& v,Hydrology& h,int i,bool pour,double room,const ColumnForcing& boundary){
        if(!v.level || !v.valid() || !(room>=0) || i<0 || i>=int(h.cells.size()) ||
           (pour && !v.hasResidue()) || boundary.marine) return false;
        auto cell=h.cells[i];
        auto& column=h.columns[i];
        const auto m=column_detail::medium(h.substrate[i]);
        const double heat=column_detail::skinEnergy(m,cell,column.surfaceC);
        CarbonateState film;
        if(h.carbonate.enabled()) film=h.carbonate.state.cells[i].film;
        WaterPortion q;
        auto vessel=v;
        if(pour){
            q=vessel.empty();
            cell.water+=q.waterKg/area;
            cell.snow+=q.iceKg/area;
            cell.salt+=q.saltKg*(1000/area);
            film.addDissolved(scale(q.traces,1/area));
        } else {
            const double dissolved=columnDissolvedGm2(cell.water,cell.salt);
            const double available=(cell.water+.001*dissolved)*area;
            const double take=std::min({available,vessel.room(),room});
            if(!(take>=minKg)) return false;
            const double f=take/available;
            q={cell.water*f*area,dissolved*f*(area*.001),column.surfaceC,.85};
            q.traces=scale(film.takeDissolved(f),area);
            if(!vessel.add(q)) return false;
            cell.water*=1-f;
            cell.salt-=dissolved*f;
        }
        if(!validCarbonate(film)) return false;
        const double sign=pour ? -1. : 1.;
        const double total=cell.snow+cell.water;
        const double temp=column_detail::equilibrate(heat-sign*q.heatJ()/area,
            column_detail::skinCapacity(m,cell)+w3d::Ci*total,total,cell.salt,cell.water);
        cell.snow=total-cell.water;
        if(!(temp> -273.15 && temp<=1500)) return false;
        h.cells[i]=cell;
        column.surfaceC=temp;
        v=vessel;
        if(h.carbonate.enabled()){
            auto& state=h.carbonate.state;
            state.cells[i].film=film;
            auto& b=state.budget.carried;
            b.carbon+=sign*q.traces.dic;
            b.alkalinity+=sign*q.traces.alkalinity;
            b.calcium+=sign*q.traces.calcium;
            b.oxygen+=sign*q.traces.oxygen;
        }
        h.budget.carriedKg+=sign*q.solvent();
        h.budget.carriedSaltG+=sign*1000*q.saltKg;
        if(pour) h.budget.externalJ+=q.heatJ();
        else h.budget.exportedJ+=q.heatJ();
        h.editFilm(i,boundary);
        return true;
    }

    // Only a connected patch of sheet inside arm's reach can be squeezed.
    // Apply the same fraction to its tributary areas after a successful fill.
    template<class Reach>
    static double rain(WaterVessel& v,Fabric& sheet,double room,double airC,Reach reach){
        std::vector<Fabric::Node*> picked;
        double available=0;
        for(auto& n:sheet.nodes) if(n.attached && n.water>0 && n.area>0 && reach(n.pos)){
            available+=n.area*n.water;
            picked.push_back(&n);
        }
        const double take=std::min({room,v.room(),available});
        if(!(take>=minKg)) return 0;
        auto q=WaterPortion::solution(take,0,std::clamp(airC,0.,80.),0.);
        q.traces=carbonateRain(take,q.tempC);
        if(!v.add(q)) return 0;
        for(auto* n:picked) n->water*=1-take/available;
        return take;
    }
};

} // namespace tl::phys
