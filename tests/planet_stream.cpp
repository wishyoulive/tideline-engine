#include "world/world.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>

int main(){
    using tl::World;
    World world;
    assert(!world.generatePlanet(1,91,30));
    assert(world.generatePlanet(1337,19.5,-154.9));
    assert(world.isPlanet && !world.site.biome.empty() && !world.site.soil.empty());
    assert(world.site.gravity>9.7 && world.site.gravity<9.9);
    assert(!world.rocks.empty() && !world.matTex.empty());
    for(auto h : world.heights) assert(std::isfinite(h));
    for(int x=-120;x<=120;x++) {
        assert(world.heightAt(x,-30)<0);
        assert(world.heightAt(x,45)>0);
    }
    auto heights = world.heights;
    auto shore = world.shoreSamples;
    auto materials = world.matTex;
    assert(world.loadSector(1));
    assert(world.planetSector==1);
    constexpr int span = World::sectorWidth;
    for(int j=0;j<World::HM;++j)
        for(int i=0;i<World::HM-span;++i)
            assert(heights[j*World::HM+i+span]==world.heights[j*World::HM+i]);
    for(int i=0;i<=World::HM-span;++i) assert(shore[i+span]==world.shoreSamples[i]);
    assert(world.loadSector(-1));
    assert(world.loadSector(0));
    assert(heights==world.heights && materials==world.matTex);
    assert(world.generatePlanet(1337,19.5,-154.9,0));
    assert(heights==world.heights);
    assert(world.generatePlanet(1729,19.5,-154.9,0));
    assert(heights!=world.heights);
    world.generate(1337);
    assert(!world.isPlanet && !world.planetStream && world.shoreSamples.empty());
    std::puts("PASS geodetic selection, finite relief, exact overlapping columns, deterministic revisits, reseeding, beach reset");
}
