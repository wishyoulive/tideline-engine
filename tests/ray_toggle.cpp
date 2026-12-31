// Exercise a single renderer lifetime. The separate image test also checks
// that the shader changes illumination, not just the resource counters.
#include "render/renderer.h"
#include "core/params.h"
#include "sim/checkpoint.h"
#include <cassert>
#include <cstdio>
#include <cstring>

using namespace tl;
int main(){
    auto& p=Params::I();
    p.define("render.rayTracing",0,"1","",0,1);
    p.define("render.rayMiB",64,"MiB","",0,256);
    p.define("ocean.tide",-2,"m","",-5,5);
    p.define("sun.elevation",37,"deg","",0,90);
    p.define("sun.azimuth",-142,"deg","",-180,180);
    p.define("sun.intensity",6,"1","",0,12);
    p.define("shadow.size",512,"px","",512,32768);
    for(auto name:{"foliage.enabled","wind.speed","ocean.swell","sky.clouds","refl.enabled",
                   "post.bloom","swash.enabled","debug.surface"})
        p.define(name,0,"1","",0,1);

    Gpu gpu;
    assert(gpu.init(false,nullptr,"",true,true));
    World world;
    world.generate(1337);
    std::fill(world.heights.begin(),world.heights.end(),0.f);
    world.boulders={{.5f,.5f,.38f,.22f,.34f,.45f,321u,3}};
    buildRockSpecs(world);
    buildMaterialTexture(world,world.matTex);
    CameraState cam{{.5f,1.6f,2.1f},0,-40,60};
    Renderer r;
    assert(r.init(gpu,world,160,90,"",true));
    r.initSwash("beach",-2);
    auto draw=[&](unsigned builds,bool active,bool resident){
        assert(r.renderFrame(cam,0,0,false));
        assert(r.rayBuilds()==(gpu.hasRayQuery ? builds : 0));
        assert(r.rayLightingActive()==(gpu.hasRayQuery && active));
        assert((r.rayBytes()!=0)==(gpu.hasRayQuery && resident));
    };
    draw(0,false,false);
    p.exec("set render.rayTracing 1");
    draw(1,true,true);
    cam.pos.x+=3;
    draw(1,true,true);
    cam.pos.x+=4;
    draw(2,true,true);
    p.set("debug.surface",1);
    draw(2,false,true);
    p.set("debug.surface",0);
    cam.pos.x=.5f;
    draw(3,true,true);
    Checkpoint session;
    assert(std::strstr(r.useTool(session,cam,'Q'),"excavated"));
    draw(4,true,true);
    p.set("render.rayMiB",0);
    draw(4,false,false);
    draw(4,false,false);
    p.set("render.rayMiB",64);
    draw(5,true,true);
    p.exec("set render.rayTracing 0");
    draw(5,false,false);
    p.exec("set render.rayTracing 1");
    draw(6,true,true);
    r.shutdown();
    assert(!r.rayBytes());
    gpu.shutdown();
    std::puts("PASS runtime ray toggle, caching, recenter, terrain edit, budget and teardown");
}
