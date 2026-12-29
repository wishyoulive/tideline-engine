// Link with the Linux build objects except src_main.cpp.o. See docs/PLANET_STREAM.md.
#include "render/renderer.h"
#include "sim/checkpoint.h"
#include "core/params.h"
#include <cassert>
#include <cmath>
#include <cstdio>

int main(int argc,char** argv) {
    using namespace tl;
    const bool cpu=argc>2;
    Params::I().define("physics.gpu",cpu ? 0 : 1,"1","test backend",0,1);
    Gpu gpu;
    if (!gpu.init(false,nullptr,"",true)) return 2;
    World world;
    if (!world.generatePlanet(1337,19.5,-154.9)) return 3;
    Renderer renderer;
    if (!renderer.init(gpu,world,320,180,"",true)) return 4;
    renderer.initSwash("beach",0);
    CameraState cam;
    Checkpoint session;
    bool excavated=false;
    for (int x=-8;x<=8 && !excavated;++x) {
        const float z=world.shoreZ(float(x))+4.0f;
        cam.pos={float(x),world.heightAt(float(x),z)+1.7f,z};
        renderer.useTool(session,cam,'Q');
        excavated=!session.work.elevation.empty();
    }
    assert(excavated);
    auto edit=*session.work.elevation.begin();
    assert(world.heights[edit.first]==edit.second);
    for(char action:{'N','J'}) renderer.useTool(session,cam,action);
    assert(session.work.planted.size()==1 && session.work.camps.size()==1);
    cam.pos.z+=4;
    renderer.useTool(session,cam,'K');
    assert(session.work.camps.size()==2);
    renderer.updateFieldwork(session,1.0/60);
    const auto roof=session.work.camps[0].membrane.snapshot();
    assert(!roof.empty() && session.work.camps[0].membrane.ticks==2);
    assert(renderer.renderFrame(cam,0,1.0f/60,true));
    assert(renderer.stampFootprint(0,5,0,1,0.7));
    // Strike an exposed rock from above, then verify the changed mesh survives
    // eviction. Try several rocks because some are buried by the terrain.
    cam.pitchDeg=-90;
    for(const auto& r:world.rocks){
        cam.pos={r.centerRad.x,r.centerRad.y+r.radiiRot.y+1.1f,r.centerRad.z};
        renderer.strikeRock(session,cam);
        if(!session.strikes.empty()) break;
    }
    assert(session.strikes.size()==1 && world.clasts.size()==5);
    auto initial=world.clasts.front();
    assert(renderer.movingClasts().size()==5);
    double energy=0;
    for(const auto& b:renderer.movingClasts()){
        for(int k=0;k<3;++k) energy+=b.massKg*(0.5*b.vel[k]*b.vel[k]+0.2*b.radius*b.radius*b.angVel[k]*b.angVel[k]);
    }
    assert(energy>0 && energy<=session.strikes.front().energy*0.06001);
    int picked=-1;
    for(int z=0;z<85 && picked<0;z+=3)
        for(int x=-85;x<85 && picked<0;x+=3)
            picked=renderer.harvestNear(float(x),float(z),0,0);
    assert(picked>=0);
    auto& parts=renderer.harvestedParts();
    parts.back().stowed=true;
    const double carried=parts.back().massKg;
    cam.pitchDeg=-7.5;
    cam.pos = {97,3,12};
    const float previous = world.heightAt(cam.pos.x,cam.pos.z);
    assert(renderer.renderFrame(cam,0,1.0f/60,true));
    const auto debris=world.clasts.front();
    assert(length(initial.center-debris.center)>0.0001);
    auto previousBody=renderer.movingClasts().front();
    assert(previousBody.ageS>0);
    assert(renderer.streamPlanet(cam,&session));
    assert(renderer.movingClasts().empty());
    assert(session.work.elevation.empty() && session.sectors.at(0).work.camps.size()==2);
    assert(!session.sectors.at(0).canopy.empty() && session.sectors.at(0).plantTime>0);
    const auto oldTicks=session.sectors.at(0).contactTicks;
    assert(session.sectors.at(0).removed.size()==1 && session.sectors.at(0).items.empty());
    assert(parts.size()==1 && parts[0].transported && parts[0].stowed && parts[0].massKg==carried);
    assert(world.clasts.empty());
    assert(cam.pos.x==-31 && world.planetSector==1);
    assert(previous==world.heightAt(cam.pos.x,cam.pos.z));
    assert(!renderer.streamPlanet(cam,&session));
    assert(renderer.renderFrame(cam,1.0/60,1.0f/60,true));
    assert(std::isfinite(renderer.surfaceAt(cam.pos.x,cam.pos.z).bed));
    cam.pos.x=-97;
    assert(renderer.streamPlanet(cam,&session));
    assert(session.work.camps.size()==2 && renderer.footprintStampCount()>0);
    assert(session.work.camps[0].membrane.snapshot()==roof);
    assert(world.heights[edit.first]==edit.second);
    assert(parts.size()==1 && parts[0].transported && parts[0].stowed && parts[0].massKg==carried);
    assert(session.removed.size()==1 && world.clasts.size()==5);
    assert(length(world.clasts[0].center-debris.center)<0.001);
    const auto& restoredBody=renderer.movingClasts().front();
    for(int i=0;i<3;++i){
        assert(restoredBody.vel[i]==previousBody.vel[i] && restoredBody.pos[i]==previousBody.pos[i]);
        assert(restoredBody.angVel[i]==previousBody.angVel[i]);
    }
    assert(restoredBody.massKg==previousBody.massKg);
    assert(renderer.captureSession(session,cam,1));
    assert(session.contactTicks==oldTicks && session.plantTime>0);
    const char* path=argc>1 ? argv[1] : "build/planet-test.sav";
    assert(session.save(path));
    Checkpoint resume;
    assert(resume.load(path));
    assert(resume.canopy==session.canopy && resume.plantTime==session.plantTime);
    assert(resume.contactTime==session.contactTime && resume.contactTicks==session.contactTicks);
    assert(resume.sectors.at(1).canopy==session.sectors.at(1).canopy);
    resume.canopy.at(resume.canopy.size()/2)^=1;
    assert(!resume.save(path) && resume.load(path) && resume.canopy==session.canopy);
    assert(resume.items[0].stowed && resume.items[0].massKg==carried && resume.strikes.size()==1);
    assert(resume.fragments.size()==5 && resume.fragments[0].vel[1]==previousBody.vel[1]);
    assert(resume.pores.size()==renderer.rockPores().size() && !resume.pores.empty());
    assert(resume.pores[0].cells==renderer.rockPores()[0].gas.snapshot());
    assert(resume.columns.size()==phys::Hydrology::count);
    assert(resume.groundwater.cells.size()==phys::Hydrology::count);
    assert(resume.groundwater.cells[81].heat==session.groundwater.cells[81].heat);
    assert(resume.groundwater.elapsed==session.groundwater.elapsed);
    assert(resume.work.camps[0].membrane.snapshot()==roof);
    std::remove(path);
    assert(world.planetSector==0 && cam.pos.x==31);
    assert(renderer.renderFrame(cam,2.0/60,1.0f/60,true));
    renderer.shutdown();
    gpu.shutdown();
    std::printf("PASS %s planet window crossing and return\n",cpu ? "CPU" : "GPU");
}
