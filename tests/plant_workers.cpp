#include "physics/engine/plant_archive.h"
#include "physics/engine/range_workers.h"
#include <cassert>
#include <cstdio>
#include <cstring>
#include <stdexcept>

using namespace tl;
using namespace tl::phys::fol;

int main(){
    // Threads may finish in any order. Each output must be visited once.
    phys::RangeWorkers pool(4);
    for(int n:{0,1,2,3,8,39,201}){
        std::vector<int> hits(n);
        pool.chunks(n,[&](int i){ ++hits[i]; });
        for(int c:hits) assert(c==1);
    }
    bool failed=false;
    try{ pool.parallelFor(32,[](int,int b){ if(b==32) throw std::runtime_error("test"); }); }
    catch(const std::runtime_error&){ failed=true; }
    assert(failed);
    FoliageWeather env;
    std::vector<PlantPlacement> group;
    for(unsigned i=0;i<47;++i){
        group.push_back({Species(i%4),double(5+i),1.5,double(3+i%5),0,2403+i});
    }
    FoliageSystem a;
    a.initialize(group,env);
    auto b=a;
    std::vector<FoliageLocalEnv> roots(group.size());
    detail::View view;
    view.enabled=true;
    view.project({0,2,0},{0,0,-1},1600,900,56);
    int deferred=0;
    for(int tick=0;tick<44;++tick){
        env.time=tick*0.05;
        env.windSpeed=tick>=32 ? 43. : 3.7;
        env.rainRate=tick>=20 ? .006 : 0;
        for(unsigned i=0;i<roots.size();++i){
            roots[i].soilMoisture=.26+.01*i;
            roots[i].availableWaterKg=(i%5)*1.e-5;
        }
        a.stepPlants(.05,env,1,&roots,&view);
        b.stepPlants(.05,env,1,&roots,&view,&pool);
        deferred+=b.deferredPlants;
        assert(a.advancedPlants==b.advancedPlants && a.deferredPlants==b.deferredPlants);
        assert(a.branches.size()==b.branches.size() && a.detached.size()==b.detached.size());
        if(tick%10==0 || tick==43){
            auto first=encodePlants(a);
            assert(!first.empty() && first==encodePlants(b));
            a.updateSnapshot();
            b.updateSnapshot();
            assert(a.snapshot.nodes.size()==b.snapshot.nodes.size());
            assert(!std::memcmp(a.snapshot.nodes.data(),b.snapshot.nodes.data(),
                                a.snapshot.nodes.size()*sizeof(FoliageGpuNode)));
        }
    }
    assert(deferred>0);
    std::printf("Serial and parallel plant archives match for %zu plants, %d deferred steps, %zu branches and %zu organs\n",
                group.size(),deferred,a.branches.size(),a.detached.size());
}
