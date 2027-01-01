// Playable actions, real timber colliders, render buffers and restart.
#include "core/params.h"
#include "physics/engine/plant_archive.h"
#include "render/renderer.h"
#include "sim/checkpoint.h"
#include "sim/state_block.h"
#include <cassert>
#include <cstdio>
#include <string_view>

using namespace tl;
using namespace tl::phys;
int main(){
    std::setvbuf(stdout,nullptr,_IONBF,0);
    auto& p=Params::I();
    p.define("physics.gpu",1,"1","",0,1);
    p.define("shadow.size",512,"px","",512,32768);
    p.define("sun.elevation",38,"deg","",0,90);
    p.define("ocean.salinity",34,"ppt","",0,60);
    Gpu g;
    assert(g.init(false,nullptr,"",true));
    World world;
    world.generate(1337);
    Renderer r;
    assert(r.init(g,world,576,324,"",true));
    r.initSwash("beach",0);
    Checkpoint s;
    s.survival=true;
    s.work.timber=24;
    const float x=2.5f,z=world.shoreZ(x)+7,bed=world.heightAt(x,z);
    CameraState cam{{x,bed+1.65f,z+1.6f},0,-14,63};
    auto use=[&](int action){
        std::string_view result=r.useProvision(s,cam,action);
        std::printf("%d %s\n",action,result.data());
        return result;
    };
    std::printf("Building at %.3f %.3f %.3f\n",x,bed,z);
    assert(std::string_view(r.useTool(s,cam,'J'))=="Shelter built");
    cam.pos.z=z;
    assert(r.campAccess(s,cam).shelter==0);
    auto& roof=s.work.camps[0];
    for(int i=0;i<6;++i) use(6);
    assert(!s.work.timber && roof.fuel==12);
    assert(r.renderFrame(cam,0,0,true));
    auto& cloth=roof.membrane;
    for(auto& n:cloth.nodes) n.water=.24;
    double before=cloth.massKg();
    use(1);
    assert(s.player.vessel.level==1 && roof.fuel<12);
    use(8);
    auto& q=s.player.vessel.contents;
    assert(q.waterKg>.1 && q.untreated==0);
    assert(std::abs(before-cloth.massKg()-q.waterKg)<1e-9);
    use(3);
    assert(s.player.stomachWaterKg>.1);
    use(1);
    assert(s.player.vessel.level==2 && std::abs(roof.fuel-11.05)<1e-10);
    use(7);
    assert(s.work.timber==2);
    s.work.edge=.2;
    assert(std::string_view(r.useTool(s,cam,'R'))=="Tool repaired"); // V maps to repair
    use(6);
    assert(!s.work.timber && std::abs(roof.fuel-10.8)<1.e-10);
    assert(r.renderFrame(cam,0,0,true));
    auto timber=[&](){
        auto scene=r.sceneQuery();
        Obstacle hit;
        assert(scene.overlap(scene.user,{x,bed+.038,z+.79},.02,hit));
        assert(hit.material==Obstacle::timber && hit.penetration>.01);
    };
    timber();
    // A small amount drawn from the store changes the radius of the
    // last log, even if the number of timber sections stays the same.
    auto pile=[&](double kg){
        assert(r.captureSession(s,cam,0));
        fol::FoliageSystem f;
        std::vector<uint8_t> bytes;
        assert(unpackState(s.canopy,bytes,fol::plant_archive::maxBytes) && fol::decodePlants(f,bytes));
        auto i=std::find_if(f.plants.begin(),f.plants.end(),[](auto& p){return p.construction;});
        assert(i!=f.plants.end() && !i->ember && i->nodes.size()==8+size_t(std::ceil(kg/2)));
        double volume=0;
        for(size_t j=8;j<i->nodes.size();++j){
            auto& n=i->nodes[j];
            volume+=n.length*rd::kPi*(n.radiusBase*n.radiusBase+n.radiusBase*n.radiusTip+n.radiusTip*n.radiusTip)/3.;
        }
        assert(std::abs(volume*CampFrame::density-kg)<1e-9);
    };
    pile(10.8);
    cam.pos.z=z-.35f;
    assert(std::string_view(r.useTool(s,cam,'K'))=="Fire lit");
    assert(r.renderFrame(cam,0,0,true));
    pile(10.15);
    cam.pos.z=z-1;
    use(4);
    assert(s.player.vessel.heating);
    PlayerEnvironment env;
    const double old=q.tempC;
    r.advanceCamp(s,cam,2,env,bed+.85);
    assert(s.player.vessel.heating && q.tempC>old);
    r.updateFieldwork(s,.025);
    assert(r.renderFrame(cam,.025,.025f,true));
    assert(r.captureSession(s,cam,.025));
    assert(s.save("build/provisions.sav"));
    const double heat=s.player.vessel.heatJ();
    Checkpoint restored;
    assert(restored.load("build/provisions.sav"));
    assert(!std::remove("build/provisions.sav"));
    assert(r.restoreSession(restored));
    timber();
    assert(restored.player.vessel.heatJ()==heat && restored.player.vessel.heating);
    assert(r.renderFrame(cam,.025,0,false));
    // Move beyond the roof. Tipping into a puddle credits its finite
    // catchment cell. A second scoop cannot duplicate the first.
    cam.pos={x,bed+1.65f,z+5.2f};
    assert(std::string_view(r.useProvision(restored,cam,5))=="Poured onto the ground");
    const double transfer=-r.hydrologyState().budget.carriedKg;
    assert(transfer>.05);
    assert(std::string_view(r.useProvision(restored,cam,2))=="Scooped untreated surface water");
    assert(std::abs(restored.player.vessel.contents.waterKg-transfer)<1e-9);
    assert(std::string_view(r.useProvision(restored,cam,2))=="No pooled water in reach");
    assert(r.renderFrame(cam,.05,.025f,true));
    r.shutdown();
    g.shutdown();
    std::puts("PASS live pack, roof, rain, fire, pile geometry and contacts, travel inventory, puddle transfer and reload");
}
