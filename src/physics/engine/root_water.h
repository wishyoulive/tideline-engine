#pragma once
#include "physics/engine/hydrology.h"
#include "physics/engine/foliage.h"

namespace tl::phys {

// Root hairs compete for the same finite supply. Sample along each living
// root, partition stocks before biological integration and debit only the
// volume that actually entered tissue. Deferred plants consume no water.
struct RootWater {
    struct Link {
        int cell;
        double contact,availability,salinity,offer;
    };
    struct Span { size_t start; double area; };
    std::vector<Span> spans;
    std::vector<Link> links;
    std::vector<fol::FoliageLocalEnv> locals;
    std::vector<double> demand;
    double lastResidualKg=0;

    void prepare(Hydrology& g,const fol::FoliageSystem& plants,
                 const std::vector<fol::FoliageLocalEnv>* coast,double x0,double z0){
        constexpr double area=Hydrology::dx*Hydrology::dx;
        const auto& pore=g.aquifer.state.cells;
        if(coast) locals=*coast;
        else locals.assign(plants.plants.size(),{});
        spans.clear();
        links.clear();
        demand.assign(g.count,0.);
        for(const auto& plant:plants.plants){
            auto& range=spans.emplace_back(Span{links.size(),0});
            if(plant.animal || plant.looseOrgan || plant.construction) continue;
            for(size_t j=0;j<plant.nodes.size();++j){
                const auto& node=plant.nodes[j];
                if(node.kind!=fol::NodeKind::Root || node.broken || node.health<=0 ||
                   j>=plant.tissues.size() || plant.tissues[j].rootArea<=0) continue;
                const auto& q=node.worldQuat;
                auto tip=rd::Quat(q[3],q[0],q[1],q[2]).rotate({0,node.length,0});
                // Two-point Gauss nodes along the axis, before joining the
                // capacities of neighboring cells under a single plant.
                for(double t:{0.2113248654051871,0.7886751345948129}){
                    int x=int(std::floor((node.worldPos[0]+tip.x*t-x0)/g.dx));
                    int z=int(std::floor((node.worldPos[2]+tip.z*t-z0)/g.dx));
                    if(x<0 || z<0 || x>=g.nx || z>=g.nz) continue;
                    int i=z*g.nx+x;
                    double y=node.worldPos[1]+tip.y*t;
                    const auto& c=g.cells[i];
                    const double rootDepth=std::max(0.0,g.terrain[i]-y);
                    const double depth=Groundwater::waterDepth(pore[i],g.substrate[i]);
                    double rise=std::max(0.,depth-rootDepth);
                    const double capillary=g.substrate[i]==ColumnMaterial::Soil ? 0.85 :
                                           g.substrate[i]==ColumnMaterial::Sand ? 0.34 : 0.12;
                    const double connected=pore[i].water>0 ? 1/(1+std::pow(rise/capillary,2)) : 0;
                    const double film=std::clamp(c.soil/g.soilCapacity,0.,1.);
                    const double salt=c.soil>0 ? c.brine/(c.soil+c.brine*0.001) : 0;
                    double moisture=film+(1-film)*connected;
                    double salinity=moisture>0 ? (salt*film+pore[i].salinity()*(1-film)*connected)/moisture : 0;
                    double weight=node.health*plant.tissues[j].rootArea*0.5;
                    range.area+=weight;
                    links.push_back({i,weight,moisture,salinity,0});
                    demand[i]+=weight*moisture;
                }
            }
        }
        spans.push_back({links.size(),0});
        for(size_t k=0;k<locals.size();++k){
            if(!(spans[k].area>0)) continue; // Unmapped roots use the external boundary.
            double moisture=0,salt=0,allocation=0;
            for(size_t j=spans[k].start;j<spans[k+1].start;++j){
                auto& link=links[j];
                const auto& deep=pore[link.cell];
                double pool=g.cells[link.cell].soil+std::max(0.,deep.water-deep.salt/columnSolubility);
                double fraction=link.contact*link.availability;
                moisture+=fraction;
                salt+=fraction*link.salinity;
                if(demand[link.cell]>0) link.offer=area*pool*fraction/demand[link.cell];
                allocation+=link.offer;
            }
            auto& l=locals[k];
            double rootWater=std::clamp(moisture/spans[k].area,0.,1.);
            l.soilMoisture=rootWater;
            if(moisture>0) l.saltMul=std::min(3.,l.saltMul+salt/(moisture*35));
            if(moisture>0 && plants.plants[k].species==fol::Species::RiverSedge)
                l.salinityGkg=std::max(l.salinityGkg,salt/moisture);
            l.availableWaterKg=allocation;
        }
    }

    void settle(Hydrology& g,const fol::FoliageSystem& plants){
        auto& budget=g.aquifer.state;
        lastResidualKg=0;
        for(size_t k=0;k<plants.plants.size();++k){
            const auto& flux=plants.plants[k].exchange;
            if(locals[k].availableWaterKg<0) continue;
            budget.transpiredKg+=flux.transpiredKg;
            budget.latentJ+=flux.latentJ;
            if(flux.uptakeKg<=0) continue;
            double used=0;
            double factor=flux.uptakeKg/locals[k].availableWaterKg;
            for(size_t j=spans[k].start;j<spans[k+1].start;++j){
                const auto& link=links[j];
                if(link.offer>0) used+=g.aquifer.withdraw(g,link.cell,link.offer*factor);
            }
            lastResidualKg+=std::abs(used-flux.uptakeKg);
        }
    }
};

} // namespace tl::phys
