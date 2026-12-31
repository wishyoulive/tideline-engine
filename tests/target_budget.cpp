#include "render/target_budget.h"
#include <cassert>
#include <cstdio>
#include <limits>

int main(){
    using namespace tl;
    auto native = planTargets(3840, 2160, 1, 0.5, 0.5, 2048, 1024 * textureMiB);
    assert(native.vw == 3840 && native.vh == 2160);
    assert(!native.staged);
    assert(native.rw == 1920 && native.bh == 1080 && native.shadow == 2048);
    auto cheap = planTargets(3840, 2160, 1, 0.25, 0.25, 2048, 1024 * textureMiB);
    assert(native.total(3840,2160) - cheap.total(3840,2160) == 28ull * (1920 * 1080 - 960 * 540));
    auto off = planTargets(1919, 1079, 1, 0, 0, 2048, 512 * textureMiB);
    assert(off.vw == 1919 && off.rw == 2 && off.rh == 2 && off.bw == 1 && off.bh == 1);
    auto pressure = planTargets(3840, 2160, 1, 0.5, 0.5, 32768, 256 * textureMiB);
    assert(pressure.total(3840,2160) <= 256 * textureMiB);
    assert(pressure.vw < 3840 && pressure.vw >= 960 && pressure.shadow == 512);
    auto min = planTargets(3840, 2160, 1, 0.5, 0.5, 32768, 0);
    assert(min.vw == 960 && min.vh == 540 && min.shadow == 512);
    auto large = planTargets(3840, 2160, 1, 0.5, 0.5, 32768, 8192 * textureMiB);
    assert(large.shadow == 32768 && large.total(3840, 2160) > 4096 * textureMiB);
    auto staged = planTargets(7680,4320,0.25,0.5,0.5,2048,2048*textureMiB);
    auto reference = planTargets(7680,4320,0.25,0.5,0.5,2048,2048*textureMiB,0);
    auto cli = planTargets(7680,4320,0.25,0.5,0.5,2048,2048*textureMiB,2,false);
    assert(staged.staged && cli.staged && !reference.staged);
    assert(staged.bytes() == reference.bytes() + 8ull * 1920 * 1080);
    assert(staged.total(7680,4320)-cli.total(7680,4320) == 4ull*(7680*4320-1));
    auto layered=planTargets(7680,4320,0.25,0.5,0.5,2048,2048*textureMiB,3,true,.25,.5);
    assert(layered.clouds.w==960 && layered.clouds.h==540 && layered.clouds.rw==480 && layered.clouds.rh==270);
    assert(layered.bytes()-staged.bytes()==8*(960*540+480*270));
    auto fallback=planTargets(7680,4320,.25,.5,.5,2048,staged.total(7680,4320),3,true,.25,.5);
    assert(fallback.clouds.w==0 && fallback.staged && fallback.bytes()==staged.bytes());
    auto odd=planTargets(639,359,1,0,.5,2048,512*textureMiB,3,true,.25,.5);
    assert(odd.clouds.w==320 && odd.clouds.h==180 && !odd.clouds.rw);
    auto tight = planTargets(7680,4320,0.25,0.5,0.5,2048,reference.total(7680,4320));
    assert(!tight.staged && tight.vw==reference.vw && tight.vh==reference.vh);
    assert(!planTargets(1920,1080,0.81,0,0,512,512*textureMiB).staged);
    assert(planTargets(1920,1080,0.80,0,0,512,512*textureMiB).staged);
    AdaptiveScale adaptive;
    assert(adaptive.configure(3840,2160,60,1));
    assert(!adaptive.configure(3840,2160,60,1));
    assert(adaptive.limit==1./3);
    for(int i=0;i<AdaptiveScale::window-1;++i) adaptive.sample(27,6,1./3);
    adaptive.sample(std::numeric_limits<double>::quiet_NaN(),6,1./3);
    assert(adaptive.limit==1./3);
    adaptive.sample(27,6,1./3);
    double reduced = adaptive.limit;
    assert(reduced>=.2 && reduced<.25);
    for(int i=0;i<70;++i) adaptive.sample(i%7==0?500:15,6,reduced);
    assert(adaptive.limit==reduced);
    for(int i=0;i<42;++i) adaptive.sample(9,6,reduced);
    assert(adaptive.limit > reduced && adaptive.limit <= 1);
    adaptive.configure(3840,2160,0,1);
    assert(adaptive.limit == 1 && adaptive.frames == 0);
    adaptive.configure(1280,720,60,.7);
    for(int i=0;i<140;++i) adaptive.sample(4,2,.7);
    assert(adaptive.limit==.7);
    adaptive.configure(7680,4320,60,1);
    for(int i=0;i<7;++i) adaptive.sample(200,3,adaptive.limit);
    auto minimum=planTargets(7680,4320,adaptive.limit,.25,.25,2048,1024*textureMiB,3,true,adaptive.floor);
    assert(minimum.vw==960 && minimum.vh==540);
    adaptive.configure(1280,720,60,1);
    assert(adaptive.limit==1);
    // A budget-limited allocation cannot recover above the configured cap.
    for(int i=0;i<50;++i) adaptive.sample(4,2,.5);
    assert(adaptive.limit==1 && adaptive.headroom==0);
    std::puts("Texture budgets, 4K scene scaling and GPU time feedback passed.");
}
