// Repeat a spatially uniform, supercritical source on the actual GPU
// coast. Interior cells have no advection gradient or other number sinks.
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
    auto define=[&](const char* key,double value){ p.define(key,value,"1","",0,1e13); };
    define("physics.gpu",1);
    define("shadow.size",512);
    for (auto key:{"wind.speed","ocean.swell","foliage.density","swash.friction",
                  "swash.infiltration","swash.evaporation","swash.drainage","swash.foamStrand",
                  "swash.foam.kThick0","swash.foam.kRaft","swash.foam.K_ep","swash.foam.C_cs",
                  "swash.foam.C_ct","swash.foam.C_kb","swash.foam.C_brksurf","swash.foam.C_tke"})
        define(key,0);
    define("swash.foam.C_brk",5.0);
    define("swash.foam.FtMax",.0003);
    define("swash.foam.GbMax",.0002);
    define("swash.foam.NsMax",1e12);
    define("swash.foam.aInjSurf",.0005);
    define("swash.foam.aInjSub",.00015);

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

    auto verify=[&](double ft,double gb) {
        // h=0.05 m, speed=0.9 m/s. First step fills both reservoirs.
        r.initSwash("channel",0);
        constexpr float dt=1.f/60;
        for (int i=1;i<=12;++i) r.stepSwash(i*dt,dt);
        Checkpoint s;
        assert(r.captureSession(s,CameraState{},12*dt) && s.coast.backend==1);
        auto sample=[&](int plane) {
            std::vector<uint8_t> raw;
            assert(unpackPlane(s.coast.planes[plane],plane,raw));
            F4 value;
            std::memcpy(&value,raw.data()+((SWASH_NZ/2)*SWASH_NX+SWASH_NX/2)*sizeof(F4),sizeof(F4));
            return value;
        };
        auto gas=sample(2), material=sample(3);
        auto close=[](double a,double b){ return std::abs(a-b)<1e-4*b; };
        std::printf("GPU surface %.9g m, submerged %.9g m, counts %.9g %.9g /m², age %.6g s\n",
                    gas.x,gas.z,material.z,gas.w,material.w);
        std::fflush(stdout);
        assert(close(gas.x,ft) && gas.y==0 && close(gas.z,gb));
        assert(close(material.z*4.18879020478639*std::pow(.0005,3),ft));
        assert(close(gas.w*4.18879020478639*std::pow(.00015,3),gb));
        assert(close(material.w,12*dt));
    };
    verify(.0003,.0002);
    p.set("swash.foam.FtMax",.003);
    p.set("swash.foam.NsMax",1e6);
    verify(1e6*4.18879020478639*std::pow(.0005,3),1e6*4.18879020478639*std::pow(.00015,3));
    r.shutdown();
    gpu.shutdown();
}
