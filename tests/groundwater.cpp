#include "physics/engine/root_water.h"
#include <cassert>
#include <cstdio>
#include <algorithm>
using namespace tl;
using namespace tl::phys;
using namespace tl::phys::fol;

struct Total{
    long double water=0,salt=0,heat=0;
    explicit Total(const Hydrology& g){
        for(int i=0;i<g.count;++i){
            const auto& c=g.cells[i];
            const auto& p=g.aquifer.state.cells[i];
            assert(Groundwater::valid(p));
            water+=c.water+c.snow+c.soil+p.water;
            salt+=c.salt+c.brine+p.salt;
            heat+=columnEnergyJm2(g.columns[i],g.substrate[i],c)+p.heat;
        }
        water*=g.dx*g.dx; salt*=g.dx*g.dx; heat*=g.dx*g.dx;
    }
    void check(const Hydrology& g) const {
        Total after(g);
        auto& b=g.budget;
        auto& a=g.aquifer.state;
        double waterResidual=after.water-water-(b.precipitation-b.evaporation-b.runoff+a.sea.water-a.uptake.water);
        double saltResidual=after.salt-salt-(b.marineSalt-b.exportedSalt+a.sea.salt);
        // Percolate has already crossed the surface control volume. Retain
        // that enthalpy when considering the combined surface and aquifer.
        double heatResidual=after.heat-heat-(b.externalJ-b.exportedJ+a.recharge.heat+a.sea.heat-a.uptake.heat);
        printf("Residuals %.4g kg, %.4g g, %.4g J (relative %.3g)\n",
               waterResidual,saltResidual,heatResidual,heatResidual/double(heat));
        fflush(stdout);
        assert(std::abs(waterResidual)<1e-6 && std::abs(saltResidual)<2e-5 && std::abs(heatResidual)<5);
    }
};

int main(){
    Hydrology h;
    h.reset();
    Hydrology::Forcing f;
    f.thermodynamic=true;
    f.boundary.seaC=17;
    f.boundary.solarWm2=600;
    for(int i=0;i<h.count;++i){
        h.terrain[i]=(i%h.nx-8)*0.054;
        h.substrate[i]=ColumnMaterial(i%3);
        h.cells[i].water=(i%9)*0.01;
        h.cells[i].soil=0.65;
        h.cells[i].brine=1.5;
    }
    h.aquifer.initialize(h,0,35,0.67);
    h.aquifer.state.cells[415].water+=450;
    h.aquifer.state.cells[414]=Groundwater::Parcel::liquid(300,1,11);
    Total initial(h);
    for(int t=0;t<100;++t){
        f.rain=t<40 ? 0.001 : 0;
        f.tide=0.1*std::sin(0.1*t);
        h.advance(0.1,f);
    }
    initial.check(h);
    auto& a=h.aquifer.state;
    assert(a.springs.water>0 && a.recharge.water>0 && a.sea.water!=0 && a.sea.salt!=0);
    assert(std::abs(a.recharge.water-h.budget.drainage)<1e-8);

    FoliageSystem garden;
    FoliageWeather weather;
    weather.windSpeed=2;
    weather.humidity=0.28;
    weather.sunElevationRad=1.25;
    std::vector<PlantPlacement> group;
    for(unsigned i=0;i<12;++i){
        PlantPlacement p;
        p.x=39.99;
        p.y=0.64;
        p.z=23.98;
        p.seed=i+545;
        p.species=Species(i%4);
        group.push_back(p);
    }
    garden.initialize(group,weather);
    // A fully hydrated root can transpire for a while before taking
    // additional water. First give the stand 20 minutes without recharge.
    FoliageLocalEnv closed;
    closed.availableWaterKg=0;
    for(auto& p:garden.plants)
        for(int i=0;i<20;++i) stepPlant(p,60,weather,0,&closed);
    RootWater roots;
    roots.prepare(h,garden,nullptr,0,0);
    assert(roots.links.size()>12);
    double offered=0,stock=0;
    for(auto& l:roots.locals) offered+=l.availableWaterKg;
    for(int i=0;i<h.count;++i) if(roots.demand[i]>0)
        stock+=(h.cells[i].soil+std::max(0.,a.cells[i].water-a.cells[i].salt/columnSolubility))*h.dx*h.dx;
    assert(offered>0 && std::abs(stock-offered)<1e-7);
    detail::View view;
    view.enabled=true;
    view.project({1,2,1},{0,0,-1},640,360,60);
    int deferred=0;
    for(int i=0;i<400;++i){
        weather.time+=0.05;
        roots.prepare(h,garden,nullptr,0,0);
        garden.stepPlants(0.05,weather,1,&roots.locals,&view);
        deferred+=garden.deferredPlants;
        roots.settle(h,garden);
        assert(roots.lastResidualKg<1e-11);
    }
    printf("12 competing plants, %.9f kg drawn, %.9f kg transpired, %d deferred\n",
           a.uptake.water,a.transpiredKg,deferred);
    assert(a.uptake.water>0 && a.transpiredKg>0 && deferred>0);
    initial.check(h);
    for(auto& p:a.cells) p={};
    for(auto& p:h.cells) p={};
    roots.prepare(h,garden,nullptr,0,0);
    for(auto& l:roots.locals) assert(l.availableWaterKg==0);
    garden.stepPlants(0.05,weather,1,&roots.locals,&view);
    for(auto& p:garden.plants) assert(!p.exchange.uptakeKg);
    puts("PASS aquifer flow, heat, salt, tide, capillarity and root competition");
}
