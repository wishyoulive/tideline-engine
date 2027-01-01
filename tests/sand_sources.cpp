// Probe one patch under two local lithologies, and the same grains at
// two permeabilities. Only change the selected physical property.
#include "core/params.h"
#include "render/renderer.h"
#include "sim/checkpoint.h"
#include "sim/coast_archive.h"
#include <cstring>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <string>
using namespace tl;

int main(int argc,char** argv){
    assert(argc==2);
    auto& p=Params::I();
    auto def=[&](const char* name,double value){ p.define(name,value,"1","",-1.e4,1.e4); };
    def("physics.gpu",1); def("shadow.size",512);
    def("sun.elevation",34); def("sun.azimuth",-65); def("sun.intensity",6);
    def("sand.wetness",1);
    def("swash.wind.drag",.0012); def("shore.canonical",1);
    def("particles.dustDensity",1);
    for(auto name:{"wind.speed","ocean.swell","foliage.enabled","foliage.density",
                   "sky.clouds","post.grain","post.flare","post.godrays","post.bloom",
                   "post.vignette","debug.view","sand.ripples"}) def(name,0);
    Gpu gpu;
    assert(gpu.init(false,nullptr,"",true));
    World w;
    w.generate(1337);w.boulders.clear();
    std::fill(w.heights.begin(),w.heights.end(),.043f);
    buildRockSpecs(w);
    buildMaterialTexture(w,w.matTex);
    const auto original=w.matTex;
    auto image=[&](Renderer& r,float eye,float pitch,int view,double wet,std::string name){
        CameraState cam;
        cam.pos={.125f,eye,19.125f};
        cam.yawDeg=0;
        cam.pitchDeg=pitch;
        cam.fovDeg=38;
        p.set("debug.view",view);
        p.set("sand.wetness",wet);
        assert(r.renderFrame(cam,0,0,false));
        assert(r.saveLdrPng(std::string(argv[1])+"-"+name+".png"));
    };
    for(int i=0;i<2;++i){
        auto source=i ? MAT_BASALT : MAT_GRANITE;
        w.matTex=original;
        const int cx=512, cz=364;
        for(int z=cz-3;z<=cz+3;z++) for(int x=cx-3;x<=cx+3;x++){
            bool centre=z==cz && x==cx;
            auto mat=centre ? MAT_GRAVEL : source;
            size_t k=4*(z*SHORE_NX+x);
            w.matTex[k]=uint8_t(mat);
            w.matTex[k+1]=uint8_t(centre ? MF_GRAVEL|MF_ERODIBLE : MF_ROCK);
            // Same grain class for the two host types. Their mineral mix
            // is the only source of a change on the central gravel patch.
            w.matTex[k+2]=uint8_t(std::lround(std::log2(0.018/5e-5)/11*255));
        }
        Renderer r;
        assert(r.init(gpu,w,640,360,"",true));
        r.initSwash("beach",0);
        image(r,.219f,-88,0,0,i?"basalt":"granite");
        r.shutdown();
    }
    w.matTex=original;
    for(int i=0;i<2;++i){
        w.materials[MAT_SAND].p[1].x=i ? 1.e-8f : 1.e-11f;
        Renderer r;
        assert(r.init(gpu,w,640,360,"",true));
        r.initSwash("beach",0);
        image(r,.403f,-29,0,0,i?"drained-dry":"fine-dry");
        image(r,.403f,-29,0,1,i?"drained-wet":"fine-wet");
        image(r,.403f,-29,1,1,i?"drained-film":"fine-film");
        r.shutdown();
    }
    // Keep a strip of dry mobile sand between a saturated bank and a
    // basalt apron. The grain slots and camera window are both real.
    for(int z=0;z<World::HM;z++) for(int x=0;x<World::HM;x++)
        w.heights[z*World::HM+x]=x<World::HM/2 ? .02f : .40f;
    w.matTex=original;
    for(int z=0;z<SHORE_NZ;z++) for(int x=SHORE_NX/2+16;x<SHORE_NX;x++){
        size_t k=4*(z*SHORE_NX+x);
        w.matTex[k]=MAT_BASALT;
        w.matTex[k+1]=MF_ROCK|MF_OBSTACLE;
    }
    Renderer r;
    assert(r.init(gpu,w,160,90,"",true));
    r.initSwash("beach",0);
    CameraState cam;
    cam.pos={2,1,19};
    struct Particle {F4 x,v;};
    double t=0;
    auto launches=[&](float speed, float drag){
        p.set("wind.speed",speed);
        p.set("swash.wind.drag",drag);
        t+=1./30;
        r.simParticles(cam,t,1.f/30);
        Checkpoint s;
        assert(r.captureSession(s,cam,t));
        std::vector<uint8_t> bytes;
        assert(unpackParticles(s.coast.particles,bytes));
        std::vector<Particle> slots(DUST_COUNT+SAND_COUNT);
        assert(bytes.size()>=slots.size()*sizeof(Particle));
        std::memcpy(slots.data(),bytes.data(),slots.size()*sizeof(Particle));
        int live=0;
        for(auto [x,v]:slots) if(x.y>-90){
            ++live;
            assert(x.x>-.51f && x.x<4.f);
            assert(x.w>=.00006f && x.w<.0006f && v.y>0);
            assert(std::abs(x.x-cam.pos.x)+std::abs(x.z-cam.pos.z)>.0001f);
        }
        return live;
    };
    assert(launches(10,0)==0);
    int active=launches(10,.0012f);
    std::printf("Dry strip emitted %d grains\n",active);
    assert(active>50 && active<350);
    assert(launches(0,.0012f)==0);
    p.set("particles.dustDensity",0);
    assert(launches(10,.0012f)==0);
    // Only canonical pore saturation changes. An emitter reading the
    // older bed plane would still launch grains throughout the strip.
    p.set("particles.dustDensity",1);
    Checkpoint rain;
    assert(r.captureSession(rain,cam,t));
    std::vector<uint8_t> shore;
    assert(unpackPlane(rain.coast.planes[4],4,shore));
    constexpr float saturation=0.55f;
    for(size_t i=0; i<shore.size(); i+=sizeof(F4))
        std::memcpy(shore.data()+i,&saturation,sizeof(float));
    rain.coast.planes[4]=packState(shore);
    assert(r.restoreSession(rain));
    assert(launches(10,.0012f)==0);
    r.shutdown();
    gpu.shutdown();
}
