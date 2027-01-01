#include "physics/engine/hydrology.h"
#include <cassert>
#include <cmath>
#include <cstdio>
using H=tl::phys::Hydrology;

static void balance(const H& h,double water0=0,double salt0=0) {
    double w=0, s=0;
    for(const auto& c:h.cells) {
        assert(c.water>=-1e-11 && c.snow>=0 && c.salt>=-1e-11 && c.soil>=-1e-11 && c.brine>=-1e-11);
        w+=c.water+c.snow+c.soil;
        s+=c.salt+c.brine;
    }
    auto b=h.budget;
    const double dw=water0+b.precipitation-b.drainage-b.runoff-b.evaporation-w*H::dx*H::dx;
    const double ds=salt0+b.marineSalt-b.leachedSalt-b.exportedSalt-s*H::dx*H::dx;
    std::printf("water error %.4g kg, salt error %.4g g\n",dw,ds);
    assert(std::abs(dw)<1e-7 && std::abs(ds)<1e-7);
}

// Isolate a single sloping face. Each skin and deep layer start at the
// same temperature so advection is the only inter-cell energy exchange.
static void sheetHeat(double sourceSalt,double targetSalt,bool reverse) {
    using namespace tl::phys;
    H h; h.reset();
    h.terrain.assign(h.count,5.0);
    const int a=10*h.nx+10;
    const int source=a+int(reverse), target=a+int(!reverse);
    h.terrain[source]=4;
    h.terrain[target]=3;
    h.cells[source].water=10;
    h.cells[source].salt=sourceSalt;
    h.cells[target].water=0.25;
    h.cells[target].salt=targetSalt;
    h.columns[source]={30,30,0};
    h.columns[target]={12,12,0};
    auto energy=[&](int i) {
        return columnEnergyJm2(h.columns[i],h.substrate[i],h.cells[i]);
    };
    const double donor=energy(source), receiver=energy(target);
    H::Forcing f;
    f.thermodynamic=true;
    f.boundary.atmosphere=false;
    f.salinity=f.infiltration=f.drainage=0;
    h.advance(H::interval,f);
    const double kg=10-h.cells[source].water;
    const double grams=sourceSalt-h.cells[source].salt;
    assert(kg>0 && std::abs(grams-kg*std::min(360.,sourceSalt/10))<1e-10);
    assert(std::abs(h.cells[target].water-0.25-kg)<1e-12);
    assert(std::abs(h.cells[target].salt-targetSalt-grams)<1e-10);
    const double moved=(w3d::Cl*kg+0.86*grams)*30+(3900./58.44277)*grams;
    assert(std::abs(donor-energy(source)-moved)<1e-6);
    assert(std::abs(energy(target)-receiver-moved)<1e-6);
    assert(std::abs(h.columns[source].surfaceC-30)<1e-10);
    assert(h.budget.externalJ==0 && h.budget.exportedJ==0);
}

int main() {
    {
        // A long frame consumes each dose exactly once. Marine cells
        // receive no film salt, and a missing dose uses the base forcing.
        H a,b;
        a.reset();
        a.terrain.assign(H::count,3.);
        a.terrain[0]=-2;
        b=a;
        H::Forcing air;
        air.coupled=true;
        air.salinity=0;
        air.thermodynamic=true;
        std::array<H::Fallout,3> sequence{{{0,0,.08},{.005,0,.02},{0,.004,.045}}};
        assert(a.advance(.4,air,sequence));
        for(auto& dose:sequence) assert(b.advance(.1,air,{&dose,1}));
        assert(b.advance(.1,air));
        assert(a.budget.marineSalt==b.budget.marineSalt);
        assert(a.budget.precipitation==b.budget.precipitation);
        assert(std::abs(a.budget.marineSalt-.0145*H::dx*H::dx*(H::count-1))<1e-9);
        assert(a.cells[0].salt==0 && a.cells[1].salt==b.cells[1].salt);
        assert(a.columns[1].surfaceC==b.columns[1].surfaceC);
        balance(a);
    }
    sheetHeat(350,0,false);   // warm brine carrying dissolved salt
    sheetHeat(4000,0,true);   // crust stays behind, opposite flow direction
    sheetHeat(0,2000,false);  // fresh runoff dissolves a receiver's crust
    H h; h.reset();
    for(int i=0;i<H::count;++i) h.terrain[i]=(i%H::nx)*0.1-0.05;
    H::Forcing f;
    f.tempC=-5; f.snow=0.008;
    for(int i=0;i<500;++i) h.advance(0.02,f);
    assert(std::abs(h.cells[1].snow-0.08)<1e-10 && h.cells[0].snow==0);
    assert(h.image[1].crust>0);
    balance(h);
    f.snow=0; f.rain=0.008; f.tempC=22;
    for(int i=0;i<500;++i) h.advance(0.1,f);
    assert(h.cells[1].snow==0 && h.cells[1].water>0 && h.image[1].crust==0);
    assert(h.cells[1].brine>0 && h.budget.exportedSalt>0 && h.budget.leachedSalt>0);
    assert(h.hasRunoff());
    h.advance(0.01,f);
    assert(!h.hasRunoff());
    balance(h);
    h.reset();
    h.terrain.assign(H::count,2.0);
    h.terrain[0]=3.0;
    h.cells[0].salt=4000; h.cells[0].water=10;
    h.refresh();
    assert(h.image[0].crust==400);
    f={}; f.salinity=0; f.infiltration=0;
    h.advance(0.1,f);
    assert(h.cells[1].water>0 && std::abs(h.cells[1].salt/h.cells[1].water-360)<1e-8);
    balance(h,40,16000);
    std::puts("PASS snow, thaw, runoff, infiltration, salt transport, dissolution, mass budgets");
}
