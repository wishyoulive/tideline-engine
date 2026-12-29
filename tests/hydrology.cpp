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

int main() {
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
