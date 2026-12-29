#include "physics/engine/hydrology.h"
#include <cassert>
#include <cstdio>
#include <random>
using H=tl::phys::Hydrology;
using namespace tl::phys;

static double water(const H& h){
    long double mass=0;
    for(auto& c:h.cells) mass+=c.water+c.soil+c.snow;
    return double(mass*H::dx*H::dx);
}
static double salt(const H& h){
    long double mass=0;
    for(auto& c:h.cells) mass+=c.salt+c.brine;
    return double(mass*H::dx*H::dx);
}
int main(){
    H a;
    a.reset();
    H::Forcing f;
    f.thermodynamic=true;
    f.boundary.solarWm2=790;
    f.boundary.windMs=3;
    f.boundary.currentAm2=2e-8;
    f.tempC=25;
    f.boundary.humidity=0.35;
    f.boundary.skyC=17;
    for(int i=0;i<H::count;++i) {
        a.substrate[i]=static_cast<ColumnMaterial>(i%3);
        a.terrain[i]=i%H::nx<40 ? -2.0 : 2.0;
    }
    H reference=a;
    auto full=f;
    full.reuse=false;
    for(int j=0;j<30;++j){
        a.advance(0.1,f);
        reference.advance(0.1,full);
        assert(a.solved==6 && a.reused+a.solved==H::count);
        assert(reference.solved==H::count && reference.reused==0);
        for(int i=0;i<H::count;++i){
            assert(a.columns[i].surfaceC==reference.columns[i].surfaceC);
            assert(a.columns[i].chargeCm2==reference.columns[i].chargeCm2);
        }
    }
    assert(a.surface[0].conductivity>a.surface[50].conductivity);
    assert(a.surface[50].temperatureC>15 && a.budget.jouleJ>0);
    std::mt19937 rng(4321);
    auto random=[&](){return std::generate_canonical<double,32>(rng);};
    a.reset();
    for(int i=0;i<H::count;++i){
        auto& c=a.cells[i];
        a.substrate[i]=static_cast<ColumnMaterial>(i%3);
        a.terrain[i]=(i%H::nx-20)*0.018+0.01*random();
        c.soil=3*random(); c.brine=50*c.soil*random();
        c.water=10*random(); c.salt=150*random(); c.snow=0.15*random();
        a.columns[i].surfaceC=random()*28-5;
        a.columns[i].deepC=6+random()*6;
        a.heatWm2[i]=i%83==0 ? 215 : 0;
    }
    const double w=water(a), s=salt(a), energy=a.energyJ();
    a.refresh();
    f.tempC=-2; f.snow=0.006; f.rain=0.002;
    for(int j=0;j<110;++j){
        if(j==40){ f.tempC=27; f.snow=0; f.rain=0.006; }
        if(j==65){ f.rain=0; f.tide=0.2; }
        if(j==90) f.tide=-0.15;
        a.advance(0.1,f);
        const auto& b=a.budget;
        double dw=water(a)-w-(b.precipitation-b.drainage-b.runoff-b.evaporation);
        double ds=salt(a)-s-(b.marineSalt-b.leachedSalt-b.exportedSalt);
        double de=a.energyJ()-energy-(b.externalJ-b.exportedJ);
        if(j==109 || std::abs(de)>0.02)
            std::printf("tick %d water %.10g kg, salt %.10g g, heat %.10g J on %.4g J\n",j,dw,ds,de,energy);
        assert(std::abs(dw)<1e-6 && std::abs(ds)<1e-6);
        assert(std::abs(de)<0.02);
        for(int i=0;i<H::count;++i){
            const auto& c=a.cells[i];
            assert(c.water>=0 && c.snow>=0 && c.salt>=0 && c.brine>=0 && c.soil>=0);
            assert(a.surface[i].temperatureC==float(a.columns[i].surfaceC));
            assert(a.surface[i].conductivity>0);
        }
    }
    auto& b=a.budget;
    assert(b.groundC!=0 && b.jouleJ>0 && b.exportedJ>0 && b.leachedSalt>0);
    std::puts("Surface heat, charge, runoff enthalpy, brine drainage and exact dry column reuse passed");
}
