// Integration test for the actual Vulkan and CPU coast backends. Run with
// python3 tests/run_water_contact.py after a Linux headless build.
#include "render/renderer.h"
#include "core/params.h"
#include <cassert>
#include <cstdio>
#include <cmath>

using namespace tl;

int main(int argc, char**) {
    const bool cpu = argc>1;
    Params::I().define("physics.gpu",cpu ? 0 : 1,"1","test backend",0,1);
    Gpu gpu;
    if(!gpu.init(false,nullptr,"",true)) return 2;
    World world;
    world.generate(1337);
    Renderer renderer;
    if(!renderer.init(gpu,world,320,180,"",true)) return 3;
    auto sample = [&](double speed){
        renderer.initSwash("beach",0);
        auto& parts = renderer.harvestedParts();
        parts.clear();
        auto& body = parts.emplace_back();
        body.plant = UINT32_MAX; // test object has no plant skin
        body.pos[0]=0.125;
        body.pos[1]=-0.45;
        body.pos[2]=-39.875;
        body.massKg=4.0;
        body.radius=0.15;
        body.vel[0]=speed;
        for(int i=0;i<2;++i) {
            if(!renderer.renderFrame(CameraState{},i/60.0,1.0f/60,true)) std::abort();
        }
        const auto s = renderer.surfaceAt(0.125,-39.875);
        std::printf("speed=%+.1f, depth=%.3f, water vx=%+.7f, body vx=%+.3f, probes=%zu\n",
                    speed,s.depth,s.current.x,body.vel[0],renderer.waterProbeCount());
        assert(s.depth>0.6 && std::abs(body.vel[0])<std::abs(speed));
        assert(cpu || renderer.waterProbeCount()>0);
        return s.current.x;
    };
    const double right = sample(4), left = sample(-4);
    assert(right>left+0.0001);
    auto shower = [&](double speed){
        renderer.initSwash("beach",0);
        auto& parts=renderer.harvestedParts();
        parts.clear();
        for(int i=0;i<16;i++){
            auto& part=parts.emplace_back();
            part.plant=UINT32_MAX;
            part.pos[0]=3*i-24+0.125;
            part.pos[1]=-0.45;
            part.pos[2]=-39.875;
            part.vel[0]=speed;
            part.radius=0.15;
            part.massKg=4;
        }
        for(int i=0;i<2;i++)
            if(!renderer.renderFrame(CameraState{},i/60.0,1.0f/60,true)) std::abort();
        std::vector<double> field;
        for(int i=0;i<16;i++){
            const auto s=renderer.surfaceAt(3*i-24+0.125,-39.875);
            assert(s.depth>0.6);
            field.push_back(s.current.x);
        }
        return field;
    };
    const auto east=shower(4),west=shower(-4);
    for(int i=0;i<16;i++) {
        std::printf("site=%d  delta vx=%g\n",i,east[i]-west[i]);
        assert(east[i]>west[i]+1e-4);
    }
    Params::I().define("swash.foam.initFt",0.0005,"m","surface gas",0,1);
    Params::I().define("swash.foam.initGb",0.0001,"m","submerged gas",0,1);
    renderer.harvestedParts().clear();
    renderer.headlessAudio = true;
    renderer.initSwash("beach",0);
    for(int i=0;i<4;++i)
        if(!renderer.renderFrame(CameraState{},i/60.0,1.0f/60,true)) std::abort();
    const auto water = renderer.surfWaterAt(0.125,-39.875);
    std::printf("surface=%.0f submerged=%.0f depth=%.3f radius=%g TKE=%g\n",
                water.surfacePerM2,water.submergedPerM2,water.depthM,water.radiusM(),water.tkeM2S2);
    assert(water.valid() && water.coverage>0.9f && water.depthM>1);
    assert(water.surfacePerM2>0 && water.submergedPerM2>0 && water.radiusM()>0);
    assert(!renderer.surfWaterAt(999,0).valid());
    renderer.shutdown();
    gpu.shutdown();
    std::printf("PASS %s water responds to reversed body momentum\n",cpu ? "CPU" : "GPU");
}
