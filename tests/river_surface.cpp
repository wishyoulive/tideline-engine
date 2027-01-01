// A real generated channel must give buoyancy, current, camera submersion
// and waypoint clearance in both CPU and GPU coastal modes.
#include "core/params.h"
#include "render/renderer.h"
#include "sim/checkpoint.h"
#include "world/surface_river.h"
#include <cassert>
#include <cmath>
#include <cstdio>

using namespace tl;

int main(int argc,char**){
    const bool cpu=argc>1;
    auto& p=Params::I();
    p.define("physics.gpu",cpu?0:1,"1","",0,1);
    p.define("ocean.tide",0,"m","",-5,5);
    p.define("ocean.salinity",35,"ppt","",0,40);
    p.define("shadow.size",512,"px","",512,32768);
    p.define("foliage.density",0,"1","",0,1);
    p.define("sun.elevation",32,"degrees","",0,90);
    Gpu gpu;
    assert(gpu.init(false,nullptr,"",true));
    World world;
    constexpr double lat=27.51422482502,lon=-27.49544837798;
    assert(world.generateSurface(1337,lat,lon));
    const int64_t home=world.planetSector;
    Renderer r;
    assert(r.init(gpu,world,320,180,"",true));
    r.initSwash("beach",0);
    CameraState cam{{-15.437f,23.557f,20.084f},-32.462f,-9,64};
    assert(r.renderFrame(cam,0.0,1.f/60,true));
    assert(!r.cameraUnderwater() && r.cameraUnderDepth()==0);
    assert(r.surfaceAt(cam.pos.x,cam.pos.z).depth==0);
    float x=0,z=0;
    double near=1e6;
    assert(world.rivers());
    for(const auto& strip:world.rivers()->strips()){
        for(const auto& a:strip.points){
            const double d=std::hypot(a.x,a.z);
            if(d<near && a.depthM>0.5){
                x=float(a.x); z=float(a.z); near=d;
            }
        }
    }
    assert(near<60);
    auto check=[&](){
        auto s=r.surfaceAt(x,z);
        auto section=world.rivers()->sample(x,z);
        assert(section.cell==197 && s.depth>0.5 && s.wetness==1);
        assert(std::abs(s.bed+s.depth-section.stageM)<1e-5 && s.salinity==0);
        assert(s.conductivitySm>=0 && std::isfinite(s.surfaceC));
        assert(section.velocityMps>0);
        assert(std::abs(s.current.x-section.velocityMps*section.dirX)<1.e-6);
        assert(std::abs(s.current.z-section.velocityMps*section.dirZ)<1.e-6);
        return section.stageM;
    };
    const float stage=float(check());
    cam.pos={x,stage-0.35f,z};
    cam.pitchDeg=10;
    assert(r.renderFrame(cam,1,1.f/60,true));
    assert(r.cameraUnderwater() && std::abs(r.cameraUnderDepth()-.35f)<1.e-4);
    p.set("ocean.tide",2);
    assert(float(check())==stage);
    p.set("ocean.tide",0);
    cam.pos.y=stage+1.65f;
    assert(r.renderFrame(cam,2,1.f/60,true) && !r.cameraUnderwater());
    SurfaceFrame frame,target;
    assert(world.chartFrame(frame) && surfaceMove(frame,{x,z},target));
    Checkpoint session;
    assert(session.work.craft(session.player.vessel,true,20));
    auto fill=cam;
    fill.pos.z+=.85f;
    assert(std::string_view(r.useProvision(session,fill,2))=="Collected river water");
    auto& contents=session.player.vessel.contents;
    assert(contents.waterKg==.5 && contents.saltKg==0);
    assert(r.travelTo(cam,session,0,179.99999));
    assert(world.planetSector!=home && r.surfaceAt(cam.pos.x,cam.pos.z).depth>1000);
    assert(r.renderFrame(cam,3,1.f/60,true));
    assert(std::abs(cam.pos.y-1.65)<0.01);
    assert(contents.waterKg==.5 && contents.saltKg==0);
    assert(std::string_view(r.useProvision(session,cam,5))=="Emptied into open water");
    assert(std::string_view(r.useProvision(session,cam,2))=="Collected salt water");
    assert(std::abs(contents.salinity()-35)<1e-9);
    assert(r.travelTo(cam,session,target.origin.latDeg,target.origin.lonDeg));
    assert(world.planetSector==home && float(check())==stage);
    assert(std::abs(contents.salinity()-35)<1e-9);
    assert(std::abs(cam.pos.y-stage-1.65)<0.01);
    assert(r.renderFrame(cam,4,1.f/60,true) && !r.cameraUnderwater());
    r.shutdown();
    gpu.shutdown();
    std::printf("PASS %s river flow, immersion, tidal separation and round trip at stage %.4f m\n",
                cpu?"CPU":"GPU",stage);
}
