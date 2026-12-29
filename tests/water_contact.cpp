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
    renderer.shutdown();
    gpu.shutdown();
    std::printf("PASS %s water responds to reversed body momentum\n",cpu ? "CPU" : "GPU");
}
