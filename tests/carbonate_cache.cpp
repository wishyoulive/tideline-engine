#include "physics/engine/hydrology.h"
#include <cassert>
#include <cstdio>

using namespace tl::phys;

static void compare(const Hydrology& a,const Hydrology& b){
    const auto& x=a.carbonate.state;
    const auto& y=b.carbonate.state;
    assert(x.phase==y.phase);
    for(int i=0;i<Hydrology::count;++i){
        const auto& p=x.cells[i];
        const auto& q=y.cells[i];
        assert(p.wetTicks==q.wetTicks && p.pH==q.pH && p.omega==q.omega);
        assert(p.film.calcite==q.film.calcite && p.film.dic==q.film.dic);
        assert(p.film.alkalinity==q.film.alkalinity && p.film.calcium==q.film.calcium);
        assert(a.columns[i].surfaceC==b.columns[i].surfaceC);
        assert(a.columns[i].deepC==b.columns[i].deepC);
    }
    const auto& u=x.budget;
    const auto& v=y.budget;
    assert(u.sea.carbon==v.sea.carbon && u.sea.calcium==v.sea.calcium &&
           u.sea.alkalinity==v.sea.alkalinity);
    assert(u.air==v.air && u.dissolved==v.dissolved && u.reactionJ==v.reactionJ);
    assert(u.sensibleJ==v.sensibleJ && u.bathJ==v.bathJ);
    assert(a.budget.externalJ==b.budget.externalJ);
}

int main(){
    Hydrology cached;
    cached.reset();
    // Each reaction group contains full baths, shallow films, bare rock
    // and sand first wetted partway through the group cycle.
    for(int i=0;i<Hydrology::count;++i){
        cached.terrain[i]=i%5==0 ? 0.001 : i%7==0 ? -0.00004 : -0.3;
        if(i%3==0) cached.substrate[i]=ColumnMaterial::Rock;
    }
    assert(cached.enableCarbonate());
    cached.refresh();
    auto reference=cached;
    for(int t=0;t<3*int(CarbonateField::groups);++t){
        Hydrology::Forcing f;
        f.thermodynamic=t%5!=0;
        f.tide=t>=6 && t<34 ? 0.002 : 0;
        f.salinity=t%2 ? 35 : 29;
        f.boundary.seaC=15+t%7;
        for(auto* h:{&cached,&reference}){
            auto& s=h->carbonate.state;
            s.co2Pa=37+t%3;
            s.grainDiameterM=t<22 ? 0.00025 : 0.00017;
            f.reuse=h==&cached;
            assert(h->advance(t%9 ? 0.1 : 0.2,f));
        }
        compare(cached,reference);
    }
    assert(cached.carbonate.state.budget.dissolved!=0);
    assert(CarbonateField::valid(cached.carbonate.state));
    std::puts("PASS marine carbonate reuse matches independent reactions and budgets exactly");
}
