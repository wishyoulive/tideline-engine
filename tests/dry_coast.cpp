// Inland surface charts can skip the ocean grid only while it really is
// empty on both sides. Soil water, rain and footprints still need to evolve.
#include "core/params.h"
#include "render/renderer.h"
#include "sim/checkpoint.h"
#include "sim/coast_archive.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstring>

using namespace tl;

int main(){
    auto& p=Params::I();
    p.define("physics.gpu",1,"1","",0,1);
    p.define("lod.dryCoast",1,"1","",0,1);
    p.define("ocean.tide",0,"m","",0,30);
    p.define("wind.speed",12,"m/s","",0,30);
    p.define("weather.precipitation",0,"1","",0,1);
    p.define("weather.airTempC",24,"C","",-80,60);
    p.define("shadow.size",512,"px","",512,32768);
    p.define("foliage.density",0,"1","",0,1);
    Gpu gpu;
    assert(gpu.init(false,nullptr,"",true));
    World world;
    assert(world.generateSurface(1337,27.51422482502,-27.49544837798));
    Renderer r;
    assert(r.init(gpu,world,160,90,"",true));
    CameraState cam{{-15.437f,23.557f,20.084f},-32.462f,-9,64};
    r.initSwash("beach",0);
    Checkpoint initial,dry,after;
    constexpr float dt=1.f/60;
    assert(r.captureSession(initial,cam,0) && initial.coast.backend==1);
    assert(r.swashSubstepsFor(dt)==1 && r.swashInitialVolume()==0);
    p.set("weather.precipitation",1);
    // Place the sole on a 25 cm coastal grid sample.
    assert(r.stampFootprint(1.125f,3.125f,0,1,.8f));
    for(int f=1;f<=8;++f){
        assert(r.renderFrame(cam,f*dt,dt,true));
        assert(r.waveTimestep().substeps==0);
    }
    assert(r.captureSession(dry,cam,8*dt));
    assert(dry.hydroBudget.precipitation>0 && !dry.footprints.empty());
    for(int i=0;i<4;++i) assert(dry.coast.planes[i]==initial.coast.planes[i]);
    assert(dry.coast.planes[4]!=initial.coast.planes[4]);
    std::vector<uint8_t> raw;
    assert(unpackPlane(dry.coast.planes[4],4,raw));
    float maxComp=0,minWet=1;
    for(size_t i=0;i<raw.size();i+=sizeof(F4)){
        F4 s;
        std::memcpy(&s,raw.data()+i,sizeof(s));
        minWet=std::min(minWet,s.x);
        maxComp=std::max(maxComp,s.z);
    }
    assert(maxComp>.4f && minWet>0);
    // A rising tide can reach a previously dry boundary. The first wet
    // step must run the Riemann solver, even when the last frame skipped.
    p.set("ocean.tide",26);
    assert(r.swashSubstepsFor(dt)>1);
    assert(r.renderFrame(cam,9*dt,dt,true));
    assert(r.captureSession(after,cam,9*dt));
    assert(after.coast.planes[0]!=dry.coast.planes[0]);
    p.set("ocean.tide",0);
    assert(r.swashSubstepsFor(dt)>1);
    // Restoring a dry save over a wet frame must invalidate the spare
    // ping-pong buffers, or old water will reappear after the next step.
    assert(r.restoreSession(dry));
    for(int f=9;f<=10;++f){
        assert(r.swashSubstepsFor(dt)==1);
        assert(r.renderFrame(cam,f*dt,dt,true));
        assert(r.captureSession(after,cam,f*dt));
        for(int i=0;i<4;++i) assert(after.coast.planes[i]==initial.coast.planes[i]);
    }
    // A delivered pulse enters the water grid on the *last* substep,
    // even when the preceding flux solve was empty.
    auto& catchment=r.hydrologyState();
    catchment.terrain[0]=-1;
    catchment.cells[0].water=40;
    for(int f=11;f<=17 && r.swashSubstepsFor(dt)==1;++f)
        assert(r.renderFrame(cam,f*dt,dt,true));
    assert(catchment.hasRunoff() && r.swashSubstepsFor(dt)>1);
    assert(r.captureSession(after,cam,17*dt));
    assert(after.coast.planes[0]!=dry.coast.planes[0]);
    assert(r.restoreSession(after) && r.swashSubstepsFor(dt)>1);
    assert(r.restoreSession(dry) && r.swashSubstepsFor(dt)==1);
    p.set("lod.dryCoast",0);
    assert(r.swashSubstepsFor(dt)>1);
    r.shutdown();
    gpu.shutdown();
    std::printf("PASS dry ocean suspension, rain %.6f, footprint %.4f, tidal and runoff wake, save parity\n",
                minWet,maxComp);
}
