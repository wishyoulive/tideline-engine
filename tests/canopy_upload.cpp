#include "render/canopy_upload.h"
#include "physics/engine/plant_archive.h"
#include "physics/engine/player.h"
#include <cassert>
#include <cstdio>
#include <cstring>

using namespace tl::phys;
using namespace tl::phys::fol;

// Replay the writes into two persistent buffers and compare to rebuilding
// both from scratch. Count bytes, including the held object's private slot.
struct Device {
    tl::canopy::Upload upload;
    std::vector<FoliageGpuNode> nodes;
    std::vector<FoliageGpuPlant> plants;
    size_t bytes=0,full=0;
    unsigned frames=0,writes=0;
    void frame(FoliageSystem& f,bool expectFull,bool replace=false,bool restoring=false){
        if(!restoring && (!f.branches.empty() || !f.detached.empty())) upload.updateMotion(f);
        const auto& s=f.snapshot;
        if(replace){
            upload.invalidate();
            nodes.clear();
            plants.clear();
        }
        if(nodes.size()!=s.nodes.size()+1 || plants.size()!=s.plants.size())
            assert(expectFull);
        nodes.resize(s.nodes.size()+1);
        plants.resize(s.plants.size());
        uint32_t source=UINT32_MAX;
        if(auto* pick=Player::held(f.detached)) source=s.plantNodeBase[pick->plant]+pick->node;
        auto reference=s.nodes;
        if(source<s.nodes.size()){
            reference.push_back(s.nodes[source]);
            reference[source].scale=0;
        }
        size_t transferred=0;
        unsigned calls=0;
        bool allPlants=false;
        upload.publish(s,source,[&](const auto* data,size_t n,size_t at){
            assert(at+n<=nodes.size());
            std::copy_n(data,n,nodes.data()+at);
            transferred+=n*sizeof(*data);
            ++calls;
        },[&](const auto* data,size_t n){
            assert(n==plants.size());
            std::copy_n(data,n,plants.data());
            transferred+=n*sizeof(*data);
            allPlants=true;
        });
        assert(calls<=34 && allPlants==expectFull);
        assert(!std::memcmp(nodes.data(),reference.data(),reference.size()*sizeof(nodes[0])));
        assert(!std::memcmp(plants.data(),s.plants.data(),plants.size()*sizeof(plants[0])));
        if(!expectFull){
            ++frames;
            writes+=calls;
            bytes+=transferred;
            full+=reference.size()*sizeof(nodes[0])+plants.size()*sizeof(plants[0]);
        }
    }
};

static void resumeAndScatter(const FoliageWeather& env){
    FoliageSystem forest;
    std::vector<PlantPlacement> grove;
    for(int i=0;i<40;++i)
        grove.push_back({Species::CoconutPalm,double(i)*5,0,0,0,1337});
    forest.initialize(grove,env);
    Device gpu;
    gpu.frame(forest,true);
    assert(forest.harvestNearest(0,0,0,0)==int(LeafShape::CoconutCluster));
    Player::grip(forest.detached.front(),1,2,3);
    gpu.frame(forest,true);
    auto saved=encodePlants(forest);
    const auto items=forest.detached;
    assert(!saved.empty());
    Player::release(forest.detached.front(),0,0);
    gpu.frame(forest,false);
    // A restored chart can have exactly the same counters and dimensions
    // as the old one. A direct publish always refreshes both buffers.
    assert(decodePlants(forest,saved) && bindPlantActors(forest,{},items));
    gpu.frame(forest,true,false,true);
    Player::release(forest.detached.front(),1,2);
    gpu.frame(forest,false);
    for(int i=39;i>0;--i)
        assert(forest.harvestNearest(i*5,0,0,0)==int(LeafShape::CoconutCluster));
    gpu.frame(forest,true);
    // Many non-adjacent touched ranges fall back to the bounded full path.
    forest.stepDetached(1./60,env);
    gpu.frame(forest,true);
}

int main(){
    FoliageWeather env;
    env.windSpeed=0;
    env.seaLevel=-1;
    env.groundAt=[](void*,double,double){return 0.;};
    resumeAndScatter(env);
    FoliageSystem f;
    std::vector<PlantPlacement> sites{
        {Species::CoconutPalm,0,0,0,0,1337},
        {Species::BeachShrub,8,2.5,-1,0,1337}};
    for(unsigned i=2;i<768;++i)
        sites.push_back({Species(i%4),10.+(i%32)*3,1,10.+(i/32)*3,0,1337+i});
    f.initialize(sites,env);
    assert(f.plants.size()==sites.size() && f.totalNodes()>20000);
    Device gpu;
    gpu.frame(f,true);
    assert(f.harvestNearest(0,0,0,0)==int(LeafShape::CoconutCluster));
    gpu.frame(f,true); // changed aggregate optics, unchanged topology
    auto& part=f.detached.front();
    Player::grip(part,1.5,1,2);
    gpu.frame(f,false);
    Player player;
    assert(player.eat(part)==Player::Bite::Ate);
    gpu.frame(f,false);
    part.stowed=true;
    part.held=false;
    gpu.frame(f,false);
    part.stowed=false;
    Player::grip(part,1.3,1.2,2);
    gpu.frame(f,true,true);
    Player::release(part,0.6,0);
    gpu.frame(f,false);

    const auto& list=f.plants[1].nodes;
    auto n=std::find_if(list.begin(),list.end(),[](auto& p){return p.kind==NodeKind::Branch;});
    assert(n!=list.end());
    rd::Quat q{n->worldQuat[3],n->worldQuat[0],n->worldQuat[1],n->worldQuat[2]};
    rd::Vec3 pos{n->worldPos[0],n->worldPos[1],n->worldPos[2]};
    double arm=n->length*0.9,dt=0.0005;
    assert(f.strikeBranch(1,uint32_t(n-list.begin()),pos+q.rotate({0,arm,0}),
                          q.rotate({1.2*n->maxStress*dt/arm,0,0}),dt));
    gpu.frame(f,true);
    env.rainRate=0.008;
    for(int i=1;i<60;++i){
        f.stepDetached(1./120,env);
        if(i%6==0){
            env.time=i/120.;
            f.stepPlants(0.05,env,1,nullptr);
            f.updateSnapshot();
        }
        gpu.frame(f,i%6==0);
    }
    assert(gpu.bytes*100<gpu.full);
    std::printf("PASS %zu plants, %u nodes, %u motion frames, %u writes, %zu / %zu bytes\n",
                f.plants.size(),f.totalNodes(),gpu.frames,gpu.writes,gpu.bytes,gpu.full);
}
