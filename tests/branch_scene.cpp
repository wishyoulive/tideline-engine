// A real tool strike, free motion and a compressed regional save. Link
// against the Linux headless build objects with tests/run_water_contact.py.
#include "render/renderer.h"
#include "physics/engine/branch_tool.h"
#include "physics/engine/plant_archive.h"
#include "sim/state_block.h"
#include "sim/checkpoint.h"
#include "core/params.h"
#include <cassert>
#include <cstdio>
#include <cstring>
#include <filesystem>

using namespace tl;
using namespace tl::phys;
using namespace tl::phys::fol;
static FoliageSystem decode(const Checkpoint& s){
    FoliageSystem f;
    std::vector<uint8_t> b;
    assert(unpackState(s.canopy,b,plant_archive::maxBytes) && decodePlants(f,b));
    return f;
}

int main(int argc,char** argv){
    const bool cpu=argc>1 && std::strcmp(argv[1],"cpu")==0;
    const std::string save=cpu?"build/branch-cpu.sav":"build/branch-gpu.sav";
    auto& p=Params::I();
    p.define("physics.gpu",cpu?0:1,"1","",0,1);
    p.define("wind.speed",0,"m/s","",0,80);
    p.define("sun.elevation",37,"deg","",0,90);
    p.define("sun.azimuth",130,"deg","",-180,180);
    p.define("sun.intensity",6,"1","",0,10);
    Gpu gpu;
    assert(gpu.init(false,nullptr,"",true));
    World world;
    world.generate(1337);
    Renderer r;
    assert(r.init(gpu,world,argc>2?1280:320,argc>2?720:180,"",true));
    r.initSwash("beach",0);
    Checkpoint session;
    CameraState cam;
    assert(r.renderFrame(cam,0,0,false));
    assert(r.captureSession(session,cam,0));
    session.survival=true;
    auto canopy=decode(session);
    assert(canopy.branches.empty());
    bool fell=false;
    for(auto& plant:canopy.plants){
        if(plant.species!=Species::BeachShrub || std::abs(plant.x)>90 || plant.z>70) continue;
        for(auto& n:plant.nodes){
            if(n.kind!=NodeKind::Branch) continue;
            const auto* q=n.worldQuat;
            auto t=rd::Vec3{n.worldPos[0],n.worldPos[1],n.worldPos[2]}+
                   rd::Quat(q[3],q[0],q[1],q[2]).rotate({0,0.85*n.length,0});
            cam.yawDeg=10;
            cam.pitchDeg=-21;
            V3 dir,right,up;
            World::cameraBasis(cam.yawDeg,cam.pitchDeg,dir,right,up);
            cam.pos=V3{float(t.x),float(t.y),float(t.z)}-dir*1.5f;
            auto hit=aimBranch(canopy,{cam.pos.x,cam.pos.y,cam.pos.z},{dir.x,dir.y,dir.z},2.35);
            if(!hit || hit->trunk) continue;
            if(argc>2){
                assert(r.renderFrame(cam,0,0,false));
                assert(r.saveLdrPng(std::string(argv[2])+"-before.png"));
            }
            const auto result=r.useTool(session,cam,'L');
            if(std::strcmp(result,"Branch broke free")==0){ fell=true; break; }
        }
        if(fell) break;
    }
    assert(fell && session.work.edge<1);
    printf("Branch view --camera %.8g %.8g %.8g %.8g %.8g\n",cam.pos.x,cam.pos.y,cam.pos.z,
           cam.yawDeg,cam.pitchDeg);
    assert(r.renderFrame(cam,1./60,1.f/60,true));
    assert(r.captureSession(session,cam,1./60));
    auto first=decode(session);
    assert(first.branches.size()==1);
    auto& branch=first.branches.front();
    assert(branch.ageS>0 && branch.waterKg>0);
    assert(session.save(save));
    Checkpoint loaded;
    assert(loaded.load(save));
    std::filesystem::remove(save);
    assert(r.restoreSession(loaded));
    assert(r.captureSession(loaded,cam,1./60));
    assert(loaded.canopy==session.canopy);
    const int frames=argc>2?60:6;
    for(int i=2;i<=frames;++i) assert(r.renderFrame(cam,i/60.,1.f/60,true));
    if(argc>2) assert(r.saveLdrPng(std::string(argv[2])+"-after.png"));
    assert(r.captureSession(loaded,cam,frames/60.));
    const auto end=decode(loaded);
    assert(end.branches.size()==1 && end.branches.front().ageS>branch.ageS);
    double d=0;
    for(int axis=0;axis<3;++axis) d+=std::pow(end.branches.front().pos[axis]-branch.pos[axis],2);
    assert(d>1e-8);
    printf("PASS %s branch of %zu segments, %.6f kg, %.5f m after exact reload\n",
           cpu?"cpu":"gpu",branch.pieces.size(),branch.massKg,std::sqrt(d));
    r.shutdown();
    gpu.shutdown();
}
