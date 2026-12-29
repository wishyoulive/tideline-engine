// Excavate the accessible edge of a small boulder, save it in flight,
// reload the same sector and compare the live coast and collision surfaces.
#include "render/renderer.h"
#include "sim/checkpoint.h"
#include "core/params.h"
#include <cassert>
#include <cstdio>
#include <cstring>
#include <string>

using namespace tl;

static World island() {
    World w;
    w.generate(1337);
    std::fill(w.heights.begin(),w.heights.end(),0.f);
    w.boulders={{.5f,.5f,.38f,.22f,.34f,.45f,321u,3}};
    buildRockSpecs(w);
    buildMaterialTexture(w,w.matTex);
    return w;
}
static float top(Renderer& renderer) {
    RockMesh::Hit h;
    assert(renderer.rockAudioMesh.intersect({.5f,2,.5f},{0,-1,0},6,h) && h.rock==0);
    return 2-h.t;
}
int main(int argc,char** argv) {
    bool cpu=argc>1 && std::strcmp(argv[1],"cpu")==0;
    auto& p=Params::I();
    p.define("physics.gpu",!cpu,"1","",0,1);
    p.define("ocean.tide",-2,"m","",-5,5);
    p.define("sun.elevation",37,"deg","",0,90);
    p.define("sun.azimuth",-142,"deg","",-180,180);
    p.define("sun.intensity",6,"1","",0,12);
    for(auto name:{"foliage.enabled","wind.speed","ocean.swell","sky.clouds"})
        p.define(name,0,"1","",0,1);
    Gpu gpu;
    assert(gpu.init(false,nullptr,"",true));
    CameraState view{{.5f,.63f,1.56f},0,-29,56};
    CameraState shovel{{.5f,1.6f,2.1f},0,-40,60};
    Checkpoint s,fall,resting;
    World w=island();
    double time=0;
    auto frame=[&](Renderer& r,float dt,const char* name) {
        time+=dt;
        assert(r.renderFrame(view,time,dt,dt>0));
        if(argc>2 && name) assert(r.saveLdrPng(std::string(argv[2])+"-"+name+".png"));
    };
    auto init=[&](Renderer& r) {
        assert(r.init(gpu,w,argc>2?640:320,argc>2?360:180,"",true));
    };
    double drop=0;
    {
        Renderer r;
        init(r);
        r.initSwash("beach",-2);
        frame(r,0,"initial");
        const float start=top(r);
        auto* blocked=r.useTool(s,shovel,'B');
        assert(std::strstr(blocked,"Rock blocks") && s.work.elevation.empty());
        for(int k=0;k<4;++k) {
            auto* result=r.useTool(s,shovel,'Q');
            if(!std::strstr(result,"excavated")) std::fprintf(stderr,"tool response %s\n",result);
            assert(std::strstr(result,"excavated"));
        }
        assert(s.work.elevation.size()==1 && r.rockMotion().awake);
        auto support=RockSupportSolver{}.evaluate(w,0);
        assert(support.dropM>0.1);
        frame(r,0,"exposed");
        assert(top(r)==start && r.rockMotion().rocks.empty());
        frame(r,0.075f,"flight");
        assert(r.rockMotion().depth(0)>0 && r.rockMotion().depth(0)<support.dropM);
        // Tools own the edit history in the session. Snapshot that same
        // record along with the live fields, just as the interactive loop does.
        assert(r.captureSession(s,view,time));
        fall=s;
        assert(fall.rockMotion.rocks.at(0).speed>0);
        for(int i=0;i<10 && r.rockMotion().awake;++i) frame(r,.05f,nullptr);
        drop=r.rockMotion().depth(0);
        assert(!r.rockMotion().awake && r.rockMotion().rocks.at(0).speed==0);
        assert(std::abs(drop-support.dropM)<1e-5 && std::abs(start-top(r)-drop)<1e-5);
        assert(!RockSupportSolver{}.evaluate(w,0).dropM);
        frame(r,0,"landed");
        assert(r.captureSession(s,view,time));
        resting=s;
        assert(fall.save("build/in-flight.sav") && resting.save("build/landed.sav"));
        r.shutdown();
    }
    {
        w=island();
        Renderer r;
        init(r);
        Checkpoint loaded;
        assert(loaded.load("build/in-flight.sav"));
        assert(loaded.work.elevation==s.work.elevation && !loaded.work.elevation.empty());
        r.restoreTerrain(loaded);
        r.initSwash("beach",-2);
        assert(r.restoreSession(loaded));
        assert(r.rockMotion().rocks.at(0).speed==fall.rockMotion.rocks.at(0).speed);
        time=fall.time;
        frame(r,0,"reloaded");
        for(int i=0;i<10 && r.rockMotion().awake;++i) frame(r,.05f,nullptr);
        assert(r.rockMotion().depth(0)==drop);
        frame(r,0,"replayed");
        assert(loaded.load("build/landed.sav") && r.restoreSession(loaded));
        assert(r.rockMotion().depth(0)==drop && !r.rockMotion().awake);
        // A cut in a non-pristine pose must replay at that same height.
        CameraState strike{{.5f,1,.5f},0,-90,56};
        r.strikeRock(loaded,strike);
        assert(loaded.strikes.size()==1 && loaded.strikes[0].depth==drop);
        assert(r.captureSession(loaded,view,time));
        auto hit=w.rocks[0];
        assert(r.restoreSession(loaded));
        assert(std::memcmp(&w.rocks[0],&hit,sizeof(hit))==0 && r.movingClasts().size()==5);
        r.shutdown();
    }
    std::remove("build/in-flight.sav");
    std::remove("build/landed.sav");
    gpu.shutdown();
    std::printf("PASS %s supported excavation, %.4f m drop, BVH, pause, flight restart, settled strike and replay\n",
                cpu?"cpu":"gpu",drop);
}
