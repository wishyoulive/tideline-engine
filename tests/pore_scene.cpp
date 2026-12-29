// A breached, flooded cavity as the only bubble source. Verify transfer
// into the actual offshore sound/render population on both water backends.
#include "render/renderer.h"
#include "sim/checkpoint.h"
#include "core/params.h"
#include <cassert>
#include <cstdio>

using namespace tl;
int main(int argc,char**){
    const bool cpu=argc>1;
    auto& params=Params::I();
    params.define("physics.gpu",cpu ? 0 : 1,"1","",0,1);
    params.define("ocean.tide",1.5,"m","",-5,5);
    params.define("rock.pores",1,"1","",0,1);
    for(auto name:{"wind.speed","ocean.swell","swash.foam.C_brk","swash.foam.C_tke",
                   "swash.foam.C_wind","swash.foam.C_rock","foliage.enabled"})
        params.define(name,0,"1","",0,1);
    Gpu gpu;
    if(!gpu.init(false,nullptr,"",true)) return 2;
    World world;
    world.generate(1337);
    std::fill(world.heights.begin(),world.heights.end(),0);
    world.boulders.clear();
    world.boulders.push_back({0,0,0.58f,0.46f,0.32f,0.3f,123,4});
    buildRockSpecs(world);
    world.rocks.at(0).cavity=mk4(0,0.4f,0,0.12f);
    world.rocks.at(0).cavity2={};
    buildMaterialTexture(world,world.matTex);
    Renderer renderer;
    if(!renderer.init(gpu,world,320,180,"",true)) return 3;
    renderer.headlessAudio=true;
    Checkpoint s;
    renderer.initSwash("beach",1.5f);
    for(int i=0;i<4 && !world.rocks[0].pad[0].w;++i){
        CameraState view;
        view.pos={0,2,0};
        view.pitchDeg=-90;
        renderer.strikeRock(s,view);
    }
    assert(world.rocks.size()==1 && int(world.rocks[0].pad[0].w)==1);
    double peak=0,volume=0;
    for(int i=0;i<18;++i){
        assert(renderer.renderFrame(CameraState{},i/60.,1.f/60,true));
        auto sample=renderer.surfWaterAt(0,0);
        if(sample.valid()){
            peak=std::max(peak,double(sample.submergedPerM2));
            volume=std::max(volume,double(sample.gasDepthM));
        }
    }
    auto& flux=renderer.rockPores()[0].flux;
    printf("%s, %zu cuts, bubbles %.8g g, injected %.8g L, %g bubbles/m², gas layer %.9g m\n",
           cpu?"CPU":"GPU",s.strikes.size(),flux.bubbleKg*1000,flux.emittedM3*1000,peak,volume);
    fflush(stdout);
    assert(flux.bubbleKg>0 && flux.emittedM3>0 && !flux.pendingKg);
    assert(peak>0 && volume>0);
    // The vent straddles four 8 m tiles. Their equally weighted mean
    // cannot contain more gas than left the rock, even at the peak.
    double inferred=volume*4*8*8;
    assert(inferred>0.45*flux.emittedM3 && inferred<1.02*flux.emittedM3);
    assert(renderer.captureSession(s,CameraState{},0.3));
    assert(s.pores.size()==1 && s.pores[0].flux.bubbleKg==flux.bubbleKg);
    renderer.shutdown();
    gpu.shutdown();
}
