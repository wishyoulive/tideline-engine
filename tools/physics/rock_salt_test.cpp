// g++ -std=c++17 -O2 tools/physics/rock_salt_test.cpp -o rock_salt_test
#include "../../shaders/rock_salt.slangh"
#include <cstdio>
#include <cstdlib>

static void check(bool condition, const char* name){
    if(!condition){
        std::fprintf(stderr, "FAIL %s\n", name);
        std::exit(1);
    }
}

int main(){
    using tl::rockBrineLoad;
    using tl::rockHaliteMass;
    // Values from the world material table.
    const float granite = rockBrineLoad(0.015f, 1e-15f, 1.0f);
    const float basalt = rockBrineLoad(0.08f, 1e-14f, 1.0f);
    const float sandstone = rockBrineLoad(0.18f, 5e-13f, 1.0f);
    check(granite > 0 && basalt > granite && sandstone > basalt, "pore retention");
    check(rockBrineLoad(0.18f, 5e-13f, 0.0f) == 0, "no marine source inland");

    for(float load : {granite, basalt, sandstone}){
        const float dry = rockHaliteMass(load, 35, 0, 1, 0);
        check(std::abs(dry - 0.035f * load) < 1e-8f, "dry salt inventory");
        check(rockHaliteMass(load, 0, 0, 1, 0) == 0, "fresh water cannot leave salt");
        check(rockHaliteMass(load, 35, 1, 1, 0) == 0, "immersed salt dissolves");
        check(rockHaliteMass(load, 35, 0, 1, 1) == 0, "rain redissolves a dry coating");
        check(rockHaliteMass(load, 35, 0.2f, 1, 0) > rockHaliteMass(load, 35, 0.2f, 0, 0),
              "greater evaporation advances nucleation");
        for(float salinity : {0.0f, 5.0f, 35.0f, 120.0f, 250.0f}){
            float previous = 0;
            for(int step = 0; step <= 100; ++step){
                float wet = 1.0f - step / 100.0f;
                float solid = rockHaliteMass(load, salinity, wet, 0.45f, 0.0f);
                check(std::isfinite(solid) && solid >= previous, "monotone drying");
                check(solid <= load * salinity * 0.001f + 1e-7f, "solid cannot exceed input salt");
                previous = solid;
            }
        }
    }
    std::puts("Rock salt equilibrium checks passed");
}
