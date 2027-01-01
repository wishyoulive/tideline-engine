// Check the emitted droplets themselves. Rendering and post-exposure
// should not affect an air/water source or hide a bad launch.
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

int main() {
    auto& p=Params::I();
    auto define=[&](const char* name,double value){ p.define(name,value,"1","",0,1000); };
    define("physics.gpu",1);
    define("shadow.size",512);
    define("ocean.tide",.65);
    define("swash.foam.initFt",.003);
    for(auto name:{"wind.speed","ocean.swell","foliage.density","swash.friction",
                   "swash.infiltration","swash.evaporation","swash.foamGen","swash.foam.kThick0"})
        define(name,0);

    Gpu gpu;
    assert(gpu.init(false,nullptr,"",true));
    World world;
    world.generate(1337);
    world.boulders.clear();
    std::fill(world.heights.begin(),world.heights.end(),.50f);
    buildRockSpecs(world);
    buildMaterialTexture(world,world.matTex);
    Renderer r;
    assert(r.init(gpu,world,160,90,"",true));

    CameraState cam;
    cam.pos={62,1,-32}; // outside the default warmup window
    struct Drop { F4 pos, velocity; };
    constexpr float dt=1.f/60;
    double t=0;
    auto sample=[&](){
        t+=dt;
        r.stepSwash(t,dt);
        r.simParticles(cam,t,dt);
        Checkpoint s;
        assert(r.captureSession(s,cam,t) && s.coast.backend==1);
        std::vector<uint8_t> bytes;
        assert(unpackParticles(s.coast.particles,bytes));
        assert(bytes.size() >= (DUST_COUNT+SAND_COUNT+SPRAY_COUNT)*sizeof(Drop));
        std::vector<Drop> result(SPRAY_COUNT);
        std::memcpy(result.data(),bytes.data()+(DUST_COUNT+SAND_COUNT)*sizeof(Drop),
                    SPRAY_COUNT*sizeof(Drop));
        return result;
    };

    // Static foam and clear flow are each insufficient to eject spume.
    r.initSwash("bowl",.65f);
    for(auto d:sample()) assert(d.pos.y<-90);
    p.set("ocean.tide",0);
    p.set("swash.foam.initFt",0);
    r.initSwash("channel",0);
    for(auto d:sample()) assert(d.pos.y<-90);

    // A uniform, 5 cm deep channel moving at 0.9 m/s is supercritical.
    p.set("swash.foam.initFt",.003);
    r.initSwash("channel",0);
    auto launch=sample(), next=sample();
    int live=0;
    double size=0;
    for(int j=0;j<SPRAY_COUNT;++j){
        auto [x,v]=launch[j];
        if (x.y < -90) continue;
        ++live;
        size+=x.w;
        assert(v.w==2 && x.w>=.0005 && x.w<=.007);
        assert(std::abs(x.x-cam.pos.x)<=17 && std::abs(x.z-cam.pos.z)<=17);
        assert(std::abs(x.y-(.55f+.5f*x.w))<1e-4);
        assert(v.y>0 && v.z>0 && v.x*v.x+v.y*v.y+v.z*v.z<.9*.9);
        assert(next[j].pos.y>x.y && next[j].velocity.y<v.y);
    }
    std::printf("Moving aerated bore emitted %d drops with mean diameter %.3f mm\n",
                live,1000*size/std::max(live,1));
    assert(live>300 && live<1800 && size/live>.0015 && size/live<.0035);
    r.shutdown();
    gpu.shutdown();
}
