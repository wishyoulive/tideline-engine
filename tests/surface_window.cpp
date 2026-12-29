// Resident world and GPU integration. Run after a Linux build with run_water_contact.py.
#include "render/renderer.h"
#include "sim/checkpoint.h"
#include "core/params.h"
#include "world/surface_chart.h"
#include <cassert>
#include <cmath>
#include <cstdio>

using namespace tl;

int main(int argc,char**) {
    const bool cpu=argc>1;
    Params::I().define("physics.gpu",cpu?0:1,"1","test backend",0,1);
    Params::I().define("weather.live",1,"1","exercise regional atmosphere storage",-1,1);
    Gpu gpu;
    if(!gpu.init(false,nullptr,"",true)) return 2;
    constexpr double longitude=-173.728953645914;
    World world;
    assert(world.generateSurface(1337,0,longitude));
    const int64_t home=world.planetSector;
    Renderer renderer;
    if(!renderer.init(gpu,world,320,180,"",true)) return 3;
    renderer.initSwash("beach",0);
    const auto p=world.presets.front();
    CameraState cam{{p.x,world.heightAt(p.x,p.z)+p.eyeHeight,p.z},p.yawDeg,p.pitchDeg,p.fovDeg};
    const auto origin=cam;
    Checkpoint session;
    assert(!renderer.travelTo(cam,session,90.01,0));
    assert(world.planetSector==home && !renderer.streamPlanet(cam,&session));
    assert(renderer.swashSubstepsFor(1.f/30)>0);
    assert(renderer.renderFrame(cam,0.25,1.f/60,true));
    assert(renderer.stampFootprint(0,5,0,1,0.7));
    assert(renderer.captureSession(session,cam,0.25));
    assert(session.coast.backend==(cpu?0:1) && !session.coast.particles.empty());
    assert(!session.canopy.empty() && !session.atmosphere.empty());
    const auto coast=session.coast;
    const auto sky=session.atmosphere;
    const auto stand=session.canopy;
    // A round trip includes a real load from disk. A half-turn of the chart
    // basis must preserve the arrival heading and the ocean depth estimate.
    assert(renderer.travelTo(cam,session,0,179.99999));
    assert(world.planetSector!=home && session.sectors.count(home));
    assert(renderer.swashSubstepsFor(1.f/30)==0);
    auto sea=[&](double t){
        renderer.stepSwash(t,1.f/30);
        auto s=renderer.surfaceAt(cam.pos.x,cam.pos.z);
        assert(s.bed<-5000 && s.depth>5000 && s.wetness>=0.99);
        assert(std::isfinite(s.depth) && std::abs(s.bed+s.depth)<6);
        return s.depth;
    };
    const auto a=sea(1), b=sea(3);
    assert(std::abs(a-b)>1.e-5);
    assert(renderer.captureSession(session,cam,3.0));
    assert(session.sectors.at(home).coast.planes==coast.planes);
    const char* path=cpu?"build/surface-cpu.sav":"build/surface-gpu.sav";
    assert(session.save(path));
    Checkpoint resumed;
    assert(resumed.load(path));
    std::remove(path);
    assert(resumed.sectors.at(home).coast.cpu==coast.cpu);
    assert(renderer.travelTo(cam,resumed,0,longitude));
    assert(world.planetSector==home && std::abs(cam.yawDeg-origin.yawDeg)<0.001);
    assert(length(cam.pos-origin.pos)<0.001 && renderer.footprintStampCount()>0);
    assert(renderer.captureSession(resumed,cam,3.0));
    assert(resumed.coast.frame==coast.frame && resumed.coast.cpu==coast.cpu);
    assert(resumed.coast.planes==coast.planes && resumed.coast.particles==coast.particles);
    assert(resumed.atmosphere==sky && resumed.canopy==stand);
    assert(renderer.travelTo(cam,resumed,45,-30));
    assert(world.heightAt(cam.pos.x,cam.pos.z)>200 && cam.pos.y>200);
    SurfaceFrame frame,eye,other;
    assert(world.chartFrame(frame));
    cam.pos={-15,world.heightAt(-15,-94)+1.7f,-94};
    assert(surfaceMove(frame,{cam.pos.x,cam.pos.z},eye));
    assert(renderer.streamPlanet(cam,&resumed));
    assert(!renderer.streamPlanet(cam,&resumed));
    assert(world.chartFrame(frame) && surfaceMove(frame,{cam.pos.x,cam.pos.z},other));
    SurfaceLeg leg;
    assert(surfaceLeg(eye.origin,other.origin,leg) && leg.distanceM<0.001);
    assert(renderer.renderFrame(cam,3.25,1.f/60,true));
    renderer.shutdown();
    gpu.shutdown();
    std::printf("PASS %s surface windows, deep waves %.4f m, relocation %.6f m and exact coast resume\n",
                cpu?"CPU":"GPU",b-a,leg.distanceM);
}
