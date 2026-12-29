#include "physics/engine/foliage.h"
#include <cassert>
#include <cmath>
#include <cstdio>
using namespace tl::phys;
using namespace tl::phys::fol;

static FoliageSystem seed(uint32_t key) {
    FoliageSystem system;
    FoliageWeather env;
    env.groundAt=[](void*,double,double){return 0.1;};
    std::vector<PlantPlacement> sites;
    for (int k=0;k<5;++k){
        PlantPlacement p;
        p.seed=13+k;
        p.x=k*5.0;
        p.y=0.1;
        sites.push_back(p);
    }
    system.initialize(sites,env);
    system.seedWildlife(key,env);
    assert(system.crabs.size()==5 && system.plants.size()==10);
    return system;
}

int main(){
    FoliageWeather env;
    env.groundAt=[](void*,double,double){return 0.1;};
    auto a=seed(9), b=seed(9), other=seed(21);
    assert(a.crabs[0].trait!=other.crabs[0].trait);
    for(int i=0;i<120;++i) {
        a.stepWildlife(0.05,env);
        b.stepWildlife(0.05,env);
    }
    for(size_t i=0;i<a.crabs.size();++i){
        const auto& c=a.crabs[i];
        assert(c.x==b.crabs[i].x && c.z==b.crabs[i].z && c.reserveKg==b.crabs[i].reserveKg);
        assert(c.alive ? c.gait>0 : c.reserveKg==0);
        assert(a.plants[c.rig].nodes.size()==32);
        for(auto& n:a.plants[c.rig].nodes) {
            double q=0;
            for(auto v:n.worldQuat) q+=v*v;
            assert(std::abs(q-1)<1e-10);
        }
    }
    a.restoreWildlife({});
    assert(a.crabs.size()==5 && a.crabs[0].x==b.crabs[0].x);
    auto& c=a.crabs[0];
    const double x=c.x;
    env.playerX=c.x-0.3;
    env.playerZ=c.z;
    env.playerRadius=0.65;
    for(int i=0;i<10;++i) a.stepWildlife(0.05,env);
    assert(c.x>x+0.2);
    env.playerRadius=0;
    a.restoreWildlife(b.crabs);
    assert(a.crabs[0].x==b.crabs[0].x && a.crabs[0].gait==b.crabs[0].gait);
    DetachedPart& meal=a.detached.emplace_back();
    meal.pos[0]=c.x; meal.pos[1]=0.15; meal.pos[2]=c.z;
    meal.dryFoodKg=0.01; meal.massKg=0.02;
    meal.stowed=true;
    a.stepWildlife(0.05,env);
    assert(meal.dryFoodKg==0.01);
    meal.stowed=false;
    auto budget=[&](){
        double total=meal.massKg;
        for(auto& q:a.crabs) total+=q.reserveKg+q.wasteKg;
        return total;
    };
    double before=budget();
    a.stepWildlife(0.05,env);
    assert(meal.dryFoodKg<0.01 && std::abs(budget()-before)<1e-13);
    a.crabs[2].reserveKg=0.0018;
    a.crabs[2].age=201;
    before=budget();
    assert(!a.crabs[3].alive);
    a.stepWildlife(0.05,env);
    assert(a.crabs[3].alive && a.crabs[3].generation==1);
    assert(std::abs(budget()-before)<1e-13);
    a.crabs[2].reserveKg=1e-14;
    a.stepWildlife(0.05,env);
    a.updateSnapshot();
    assert(!a.crabs[2].alive && a.snapshot.nodes[a.snapshot.plantNodeBase[a.crabs[2].rig]].scale==0);
    auto dry=seed(9), rain=seed(9);
    dry.stepWildlife(0.05,env);
    env.rainRate=0.02;
    rain.stepWildlife(0.05,env);
    auto speed=[](const auto& q){return std::hypot(q.vx,q.vz);};
    assert(speed(rain.crabs[0])<speed(dry.crabs[0]));
    auto tide=seed(9);
    FoliageWeather flood;
    flood.surface=[](void*,double x,double) {
        Surface s;
        s.bed=0.1*x;
        s.normal=rd::normalized(rd::Vec3{-0.1,1,0});
        s.depth=std::max(0.0,0.10-s.bed);
        return s;
    };
    tide.stepWildlife(0.05,flood);
    assert(tide.crabs[0].x>0);
    double last=tide.crabs[0].x;
    flood.overlap=[](void*,rd::Vec3,double,Obstacle&){return true;};
    tide.stepWildlife(0.05,flood);
    assert(tide.crabs[0].x==last && tide.crabs[0].vx==0);
    auto leaves=seed(9);
    auto& grazer=leaves.crabs[0];
    grazer.reserveKg=0.0003;
    leaves.plants[0].sugarKg=0.003;
    leaves.stepWildlife(0.05,env);
    assert(leaves.plants[0].sugarKg<0.003);
    std::puts("PASS wildlife replay, pose, avoidance, restoration, mass, reproduction, starvation, rain, flooding, obstacles, grazing");
}
