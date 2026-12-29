#include "physics/engine/plant_archive.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>

using namespace tl;
using namespace tl::phys::fol;

namespace {
phys::Surface flat(void*,double,double){
    phys::Surface s;
    s.bed=0.38;
    s.normal={0,0.96,0.28};
    return s;
}

template<class T>
bool equal(const std::vector<T>& a,const std::vector<T>& b){
    return a.size()==b.size() && (a.empty() || !std::memcmp(a.data(),b.data(),a.size()*sizeof(T)));
}

void compare(const FoliageSystem& a,const FoliageSystem& b){
    auto memory=encodePlants(a);
    assert(!memory.empty() && memory==encodePlants(b));
    assert(a.structureVersion==b.structureVersion && a.plantTick==b.plantTick);
    assert(a.snapshot.plantNodeBase==b.snapshot.plantNodeBase);
    assert(a.snapshot.nodePlant==b.snapshot.nodePlant);
    assert(equal(a.snapshot.nodes,b.snapshot.nodes) && equal(a.snapshot.plants,b.snapshot.plants));
    assert(a.detached.size()==b.detached.size() && a.crabs.size()==b.crabs.size());
    for(size_t i=0;i<a.crabs.size();++i){
        const auto& c=a.crabs[i];
        const auto& d=b.crabs[i];
        assert(c.homeX==d.homeX && c.homeZ==d.homeZ && c.rig==d.rig);
        assert(c.alive==d.alive && c.reserveKg==d.reserveKg && c.wasteKg==d.wasteKg);
        assert(c.x==d.x && c.z==d.z && c.vx==d.vx && c.vz==d.vz && c.gait==d.gait);
    }
}

template<class T>
void put(std::vector<uint8_t>& v,size_t offset,T value){
    assert(offset+sizeof(value)<=v.size());
    std::memcpy(v.data()+offset,&value,sizeof(value));
}

void checkCorruption(){
    FoliageSystem f;
    f.initialize({{Species::BeachShrub,3,1,5,0,1234}},{});
    const auto saved=encodePlants(f);
    assert(saved.size()>256);
    int failures=0;
    auto reject=[&](std::vector<uint8_t> broken,bool repair=true){
        if(repair && broken.size()>=4)
            put(broken,broken.size()-4,plant_archive::checksum(std::span(broken).first(broken.size()-4)));
        assert(!decodePlants(f,broken));
        ++failures;
    };
    auto mutate=[&](size_t offset,auto value){
        auto broken=saved;
        put(broken,offset,value);
        reject(std::move(broken));
    };
    // Exercise framing and semantic checks independently of the checksum.
    reject({});
    for(size_t n:{size_t(5),size_t(40),saved.size()/2,saved.size()-1})
        reject({saved.begin(),saved.begin()+n});
    auto trailing=saved;
    trailing.push_back(0);
    reject(trailing);
    for(size_t i=0;i<saved.size();i+=std::max<size_t>(1,saved.size()/17)){
        auto b=saved;
        b[i]^=0x20;
        reject(std::move(b),false);
    }
    mutate(0,uint32_t(0));            // signature
    mutate(4,UINT32_MAX);             // plant count
    mutate(8,uint32_t(8));            // clocks exceed plants
    mutate(12,uint64_t(0));           // invalid structure version
    mutate(28,uint32_t(2));           // too many active plants
    mutate(43,uint8_t(0xff));         // unknown mask bits
    mutate(44,uint8_t(19));           // species index
    mutate(49,std::numeric_limits<double>::infinity()); // site x
    plant_archive::Stream<true> peek;
    peek.input=saved;
    peek.cursor=36;
    Plant p;
    peek.summary(p);
    assert(peek.good && p.x==3 && p.seed==1234);
    size_t lists=peek.cursor;
    mutate(lists,uint16_t(65535));
    mutate(lists+6,uint16_t(1));      // incomplete tissue graph
    mutate(lists+8,uint8_t(30));      // node kind
    mutate(lists+17,int32_t(4));      // parent points forward
    assert(encodePlants(f)==saved);
    auto invalid=[&](auto damage){
        FoliageSystem copy=f;
        damage(copy.plants[0]);
        assert(encodePlants(copy).empty());
        ++failures;
    };
    invalid([](Plant& p){ p.nodes.back().parent=int(p.nodes.size()-1); });
    invalid([](Plant& p){ p.nodes[0].worldQuat[1]=42; });
    invalid([](Plant& p){ p.nodes[0].firstCell=UINT32_MAX; });
    invalid([](Plant& p){ p.leaves.front().node=-1; });
    invalid([](Plant& p){ p.leaves.front().temperatureC=std::numeric_limits<double>::quiet_NaN(); });
    invalid([](Plant& p){ p.cells.back().type=CellType::Meristem; });
    invalid([](Plant& p){ p.cells[0].node=UINT32_MAX; });
    invalid([](Plant& p){ p.cells[2].water=-0.1; });
    invalid([](Plant& p){ p.tissues[3].waterCapKg=0; });
    invalid([](Plant& p){ p.tissues.pop_back(); });
    invalid([](Plant& p){ p.cells.resize(7200); });
    invalid([](Plant& p){ p.animal=true; });
    std::printf("Rejected %d corrupted, truncated or inconsistent botanical states\n",failures);
}
}

int main(){
    checkCorruption();
    FoliageSystem a,b;
    const auto vacant=encodePlants(a);
    assert(!vacant.empty() && decodePlants(b,vacant) && encodePlants(b)==vacant);
    FoliageWeather env;
    env.windSpeed=2.7;
    env.seaLevel=-0.1;
    env.airTempC=22;
    env.sunElevationRad=1;
    env.soilMoisture=0.85;
    env.surface=flat;
    env.user=&a;
    env.groundUser=&b;
    env.walkerFeet={3,4,5};
    env.walkerVelocity={1.5,0,0.3};
    env.walkerHeight=1.75;
    std::vector<PlantPlacement> sites;
    for(unsigned i=0;i<16;++i)
        sites.push_back({Species(i%4),10.*i,0.38,15.,0.31*i,1335+i,i<8?-1.:14.});
    a.initialize(sites,env);
    a.seedWildlife(9,env);
    assert(a.crabs.size()>=5);
    assert(a.harvestNearest(20,15,0,0)==int(LeafShape::CoconutCluster));
    auto& camp=a.plants.emplace_back();
    camp.construction=true;
    camp.ember=0.213f;
    camp.nodes.emplace_back();
    computeTransforms(camp);
    ++a.structureVersion;
    auto incoming=a.detached;
    incoming.push_back(incoming[0]);
    incoming.back().transported=true;
    incoming.back().plant=UINT32_MAX;
    incoming.back().pos[0]+=128;
    assert(bindPlantActors(a,a.crabs,incoming));
    assert(a.plants.back().looseOrgan);
    size_t count=a.plants.size();
    // Leaving and returning with the object must reuse the unoccupied rig.
    assert(bindPlantActors(a,a.crabs,std::span(incoming).first(1)));
    assert(bindPlantActors(a,a.crabs,incoming) && a.plants.size()==count);
    auto leaves=a.totalLeaves();
    for(int i=0;i<24;++i){
        env.time=60*i;
        a.stepPlants(60,env,500,nullptr);
    }
    assert(a.totalLeaves()>leaves);
    auto& tree=a.plants[1];
    tree.fallAngle=1.53;
    tree.fallYaw=0.23;
    tree.dead=true;
    computeTransforms(tree);
    detail::View view;
    view.enabled=true;
    view.project({0,1.6f,0},{0,0,-1},1920,1080,60);
    std::vector<FoliageLocalEnv> locals(a.plants.size());
    for(size_t i=0;i<locals.size();++i){
        locals[i].availableWaterKg=0.0001*(1+i);
        locals[i].burialDelta=0.002;
        locals[i].saltMul=0.89;
    }
    for(int i=0;i<17;++i){
        env.time+=0.05;
        a.stepPlants(0.05,env,1,&locals,&view);
    }
    a.updateSnapshot();
    assert(a.deferredPlants>0);
    auto saved=encodePlants(a);
    assert(!saved.empty() && validPlantArchive(saved));
    auto wildlife=a.crabs;
    for(auto& c:wildlife){ c.rig=0; c.homeX=c.homeZ=0; }
    assert(validPlantArchive(saved,wildlife,a.detached));
    auto wrong=a.detached;
    wrong[0].node=UINT32_MAX;
    assert(!validPlantArchive(saved,wildlife,wrong));
    wrong=a.detached;
    wrong.push_back(wrong[0]);
    assert(!validPlantArchive(saved,wildlife,wrong));
    assert(!validPlantArchive(saved,std::span(wildlife).first(1),a.detached));

    // No scene pointer belongs to the wire format, even in pending work.
    for(auto& w:a.work){
        w.mean.user=&b;
        w.mean.groundUser=&a;
        w.mean.surface=nullptr;
    }
    assert(saved==encodePlants(a));
    assert(decodePlants(b,saved));
    assert(b.crabs.empty() && b.detached.empty());
    for(auto& w:b.work){
        assert(!w.mean.user && !w.mean.groundUser && !w.mean.surface && !w.mean.overlap && !w.mean.groundAt);
    }
    assert(saved==encodePlants(b));
    assert(bindPlantActors(b,wildlife,a.detached));
    assert(!bindPlantActors(b,wildlife,wrong));
    compare(a,b);
    for(int tick=0;tick<160;++tick){
        env.time+=0.05;
        env.windSpeed=tick==66?35:2.7;
        env.rainRate=tick>=45 && tick<75?0.013:0;
        env.sunAzimuthRad=std::sin(0.05*tick);
        env.humidity=0.73+0.04*std::cos(tick*0.16);
        view.enabled=tick!=159;
        for(auto f:{&a,&b}){
            f->stepPlants(0.05,env,1,&locals,&view);
            f->updateSnapshot();
        }
        if(tick%11==0 || tick==159) compare(a,b);
    }
    std::printf("PASS exact plant continuation for 160 ticks, %zu archived bytes, %u nodes, "
                "%u cells, %zu animal rigs and %zu loose bodies\n",
                saved.size(),a.totalNodes(),a.totalCells(),a.crabs.size(),a.detached.size());
}
