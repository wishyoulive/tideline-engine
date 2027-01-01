// Exercise the actual forest batches, the transition to cellular stems and
// a felled tree across a saved regional round trip.
#include "core/params.h"
#include "render/renderer.h"
#include "physics/engine/plant_archive.h"
#include "sim/checkpoint.h"
#include "sim/state_block.h"
#include <cassert>
#include <cstdio>
#include <set>

using namespace tl;
using namespace tl::phys::fol;

static FoliageSystem unpack(const Checkpoint& s){
    std::vector<uint8_t> raw;
    FoliageSystem f;
    assert(unpackState(s.canopy,raw,plant_archive::maxBytes) && decodePlants(f,raw));
    return f;
}

int main(){
    auto& p=Params::I();
    p.define("physics.gpu",1,"1","",0,1);
    p.define("shadow.size",512,"px","",512,32768);
    p.define("foliage.density",.45,"1","",0,3);
    p.define("foliage.groundRange",26,"m","",0,42);
    p.define("foliage.groundCover",1,"1","",0,1);
    p.define("render.culling",1,"1","",0,1);
    p.define("foliage.forestRange",500,"m","",0,500);
    p.define("ecology.treeRadius",24,"m","",0,50);
    p.define("ecology.enabled",0,"1","",0,1);
    p.define("ecology.succession",0,"1","",0,1);
    p.define("sun.elevation",26,"deg","",0,90);
    Gpu gpu;
    assert(gpu.init(false,nullptr,"",true));
    World world;
    assert(world.generateSurface(1337,45,-30));
    const auto home=world.planetSector;
    Renderer r;
    assert(r.init(gpu,world,480,270,"",true));
    r.initSwash("beach",0);
    double time=0;
    CameraState cam{{-7.91358f,246.40651f,-24.20288f},51.31125f,-6,63};
    auto render=[&](){
        time+=1./60;
        assert(r.renderFrame(cam,time,1.f/60,true));
    };
    auto& stand=r.forestView();
    const auto sites=stand.sites.size();
    assert(sites>2000);
    Checkpoint session;
    assert(r.captureSession(session,cam,time));
    std::set<uint32_t> initial;
    for(const auto& tree:unpack(session).plants) initial.insert(tree.seed);
    render();
    const auto first=stand.sites.active();
    assert(stand.triangles>10000 && stand.counts.back()>100 && first>0);
    const auto& grass=r.groundCover();
    assert(grass.litterView() && grass.count()>600 && grass.visible>200);
    const size_t resident=grass.count();
    auto visible=grass.visible;
    assert(visible<resident && grass.triangles>6*visible);
    p.set("render.culling",0);
    render();
    assert(grass.visible==resident && grass.count()==resident);
    p.set("render.culling",1);
    p.set("foliage.groundRange",0);
    render();
    assert(!grass.visible && !grass.count() && !grass.triangles);
    p.set("foliage.groundRange",26);
    p.set("foliage.groundCover",.35);
    render();
    assert(grass.count()>resident*.2 && grass.count()<resident*.6);
    p.set("foliage.groundCover",1);
    render();
    assert(grass.visible==visible && grass.count()==resident);
    assert(r.captureSession(session,cam,time));
    auto live=unpack(session);
    assert(live.plants.size()==initial.size()+first);
    const auto it=std::find_if(live.plants.begin(),live.plants.end(),[&](const auto& tree){
        return !initial.contains(tree.seed) && tree.species==Species::CoastalPine;
    });
    assert(it!=live.plants.end() && !it->cells.empty());
    auto seed=it->seed;
    auto trunk=[&](const Plant& tree){
        auto scene=r.sceneQuery();
        int checks=0;
        for(const auto& n:tree.nodes){
            if(n.kind!=NodeKind::Stem || n.radiusBase<.04 || n.separated()) continue;
            auto* q=n.worldQuat;
            auto centre=phys::rd::Vec3{n.worldPos[0],n.worldPos[1],n.worldPos[2]}+
                phys::rd::Quat(q[3],q[0],q[1],q[2]).rotate({0,.5*n.length,0});
            phys::Obstacle hit;
            if(scene.overlap(scene.user,centre,.025,hit) && hit.material==phys::Obstacle::timber)
                ++checks;
        }
        assert(checks>0);
    };
    trunk(*it);
    CameraState cutter{{float(it->x),float(it->y+1.5),float(it->z+1.6)},0,0,63};
    session.survival=false;
    r.useTool(session,cutter,'H');
    assert(session.work.cuts.contains(seed) && session.work.cuts.at(seed).fraction==1);
    for(int i=0;i<80;++i) r.updateFieldwork(session,.05);
    render();
    assert(stand.sites.active()==first);
    p.set("foliage.forestRange",0);
    render();
    assert(!stand.triangles && stand.sites.active()==first);
    p.set("foliage.forestRange",500);
    auto origin=cam.pos;
    cam.pos.x+=83;
    cam.pos.y=world.heightAt(cam.pos.x,cam.pos.z)+1.65f;
    render();
    const auto visited=stand.sites.active();
    assert(visited>first && stand.triangles>0);
    cam.pos=origin;
    render();
    assert(stand.sites.active()==visited);
    assert(r.travelTo(cam,session,0,179.99999));
    render();
    assert(world.planetSector!=home && !stand.sites.size() && !stand.triangles);
    assert(r.travelTo(cam,session,45,-30));
    assert(world.planetSector==home && stand.sites.size()==sites);
    assert(stand.sites.active()==visited);
    cam.pos=origin;
    render();
    assert(grass.litterView() && grass.count()==resident && grass.visible==visible);
    assert(stand.sites.active()==visited);
    assert(r.captureSession(session,cam,time));
    const auto restored=unpack(session);
    unsigned felled=0;
    for(const auto& tree:restored.plants) if(tree.seed==seed){
        assert(tree.dead && tree.fallAngle>=1.52);
        trunk(tree);
        ++felled;
    }
    assert(felled==1 && restored.plants.size()==initial.size()+visited);
    r.shutdown();
    gpu.shutdown();
    std::printf("PASS %zu tree sites, %u activated, %u after moving, cut and travel replay\n",
                sites,first,visited);
}
