// c++ -std=c++20 -O2 -I src tests/scene_seed.cpp src/world/*.cpp -o build/test-scenes
#include "world/world.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstring>

int main(){
    tl::World reference, a, b;
    reference.generate(1337);
    assert(reference.rocks.size() == 17);
    for(uint32_t seed : {0u, 7u, 1729u, 0xffffffffu}){
        a.generate(seed);
        b.generate(seed);
        assert(!a.rocks.empty() && a.rocks.size() <= 64);
        assert(a.rocks.size() == a.boulders.size() && a.rocks.size() == b.rocks.size());
        assert(a.heights != reference.heights && a.matTex != reference.matTex);
        assert(a.heights == b.heights && a.matTex == b.matTex);
        assert(!std::memcmp(a.rocks.data(), b.rocks.data(), a.rocks.size()*sizeof(tl::RockRec)));
        assert(std::all_of(a.heights.begin(), a.heights.end(), [](float h){ return std::isfinite(h); }));
        for(const auto& c : a.presets){
            float y = a.heightAt(c.x, c.z) + c.eyeHeight;
            assert(y > 0 && a.rockTopAt(c.x, c.z) < y);
        }
        std::printf("[world] seed %u regenerated %zu rocks, %zu terrain samples, four unobstructed cameras\n",
                    seed, a.rocks.size(), a.heights.size());
    }
    a.generate(1337);
    assert(a.heights == reference.heights && a.matTex == reference.matTex);
}
