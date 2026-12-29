#include "render/target_budget.h"
#include <cassert>
#include <cstdio>
#include <limits>

int main(){
    using namespace tl;
    auto native = planTargets(3840, 2160, 1, 0.5, 0.5, 2048, 1024 * textureMiB);
    assert(native.vw == 3840 && native.vh == 2160);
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
    AdaptiveScale adaptive;
    for(int i = 0; i < 44; ++i) adaptive.sample(60, 33, 1);
    assert(adaptive.limit == 1);
    adaptive.sample(60, std::numeric_limits<double>::quiet_NaN(), 1);
    assert(adaptive.limit == 1);
    adaptive.sample(60, 33, 1);
    double reduced = adaptive.limit;
    assert(reduced >= .25 && reduced < 1);
    for(int i = 0; i < 45; ++i) adaptive.sample(60, 9, reduced);
    assert(adaptive.limit > reduced && adaptive.limit <= 1);
    adaptive.sample(0, 33, 1);
    assert(adaptive.limit == 1 && adaptive.frames == 0);
    std::puts("Texture budgets, 4K scene scaling and GPU time feedback passed.");
}
