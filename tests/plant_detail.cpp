#include "physics/engine/foliage.h"
#include <cassert>
#include <cstdio>
#include <cmath>

using namespace tl;
using namespace tl::phys::fol;

int main(){
    FoliageWeather env;
    env.windSpeed=3.2;
    env.airTempC=18;
    FoliageSystem reference;
    std::vector<PlantPlacement> group;
    for(unsigned i=0;i<28;i++){
        PlantPlacement p;
        p.x=i ? 32+i : 1;
        p.y=1.5;
        p.z=i ? 8 : -3;
        p.seed=i+1301;
        p.species=Species(i%4);
        group.push_back(p);
    }
    reference.initialize(group,env);
    // The GPU receives per-leaf values with one UNORM8 rounding step.
    auto& first=reference.plants[0].leaves[0];
    first.senescence=0.3;
    first.damage=0.18;
    first.wetness=0.05;
    reference.updateSnapshot();
    const auto& node=reference.snapshot.nodes[reference.snapshot.plantNodeBase[0]+first.node];
    assert(node.sizeM[0]==float(first.length) && node.sizeM[1]==float(first.width));
    double fields[]={first.chlorophyll,first.senescence,first.wetness,first.saltBurn,
                     first.health,first.turgor,first.damage,first.droop};
    for(int i=0;i<8;i++){
        const int b=(node.optics[i/4]>>(8*(i%4)))&255;
        assert(std::abs(fields[i]-b/255.)<=0.5/255.+1e-15);
    }
    auto reduced=reference;
    detail::View view;
    view.enabled=true;
    view.project({0,1.6f,0},{0,0,-1},1920,1080,60);
    int deferred=0;
    for(int i=0;i<200;++i){
        env.time=i*0.05;
        env.rainRate=(i>80 && i<=100) ? 0.005 : 0;
        env.windSpeed=i==120 ? 16 : 3.2;
        env.playerPush=i>=198 ? 1:0;
        env.playerX=33;
        env.playerZ=8;
        env.playerRadius=0.45;
        reference.stepPlants(0.05,env,1,nullptr);
        reduced.stepPlants(0.05,env,1,nullptr,&view);
        deferred+=reduced.deferredPlants;
        assert(reduced.work.front().clock.pending==0);
        if(i>=198) assert(reduced.work[1].clock.pending==0);
        if(i==120) assert(reduced.deferredPlants==0);
    }
    assert(deferred>2000);
    // Turning detail off or approaching an object flushes every pending interval.
    view.enabled=false;
    reference.stepPlants(0.05,env,1,nullptr);
    reduced.stepPlants(0.05,env,1,nullptr,&view);
    double worst=0;
    for(size_t i=0;i<reference.plants.size();++i){
        auto& a=reference.plants[i];
        auto& b=reduced.plants[i];
        assert(reduced.work[i].clock.pending==0);
        assert(std::abs(a.ageS-b.ageS)<1e-5 && a.dead==b.dead);
        assert(std::abs(a.saltLoad-b.saltLoad)<1e-6);
        const double error=std::abs(a.waterKg-b.waterKg)/std::max(1e-7,a.waterCapKg);
        assert(std::isfinite(error));
        worst=std::max(worst,error);
        if(!i){
            assert(a.waterKg==b.waterKg && a.carbonFixedKg==b.carbonFixedKg);
            for(size_t k=0;k<a.nodes.size();++k) for(int j=0;j<3;++j)
                assert(a.nodes[k].worldPos[j]==b.nodes[k].worldPos[j]);
        }
    }
    std::printf("Coalesced %d plant updates, peak water error %.8g of capacity\n",deferred,worst);
    assert(worst<0.001);
}
