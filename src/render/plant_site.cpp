#include "render/renderer.h"
#include "core/params.h"
#include "world/surface_plants.h"
#include <algorithm>
#include <cmath>

namespace tl {
void Renderer::seedCanopy(){
    const auto& P=Params::I();
    double density = std::max(0.0, (double)P.getf("foliage.density", 1.0f));
    int nGrass = (int)std::lround(110.0 * density);
    int nShrub = (int)std::lround(26.0 * density);
    int nPalm  = (int)std::lround(12.0 * density);
    int nPine  = (int)std::lround(16.0 * density);
    uint64_t rng = 0x9E3779B97F4A7C15ull ^ world->variation();
    if(world->isPlanet){
        const auto& c = world->site;
        foliageWeather.airTempC = c.annualTempC;
        foliageWeather.soilMoisture = std::clamp(c.annualRainM/(c.annualRainM+0.6),0.06,0.98);
        double growth = std::clamp(c.annualRainM+0.12,0.10,1.4) *
                        std::clamp((c.annualTempC+10.0)/19.0,0.0,1.0);
        nGrass = int(std::lround(nGrass*growth));
        nShrub = int(std::lround(nShrub*growth));
        nPalm = int(std::lround(nPalm*growth*std::clamp((c.annualTempC-15)/8,0.0,1.0)));
        nPine = int(std::lround(nPine*growth*std::clamp((25-c.annualTempC)/10,0.0,1.0)));
        rng ^= uint64_t(world->planetSector)*0xD37A11E5EED12345ull;
    }
    SurfaceFrame frame;
    if(world->chartFrame(frame)){
        auto season=foliageWeather;
        const auto limit=uint32_t(std::clamp(P.get("ecology.plantLimit",384),0.,4096.));
        // Establish the canopy during the growing season. The next live
        // tick uses the actual weather, including winter dormancy.
        auto plants=surfacePlants(*world,*world->planet(),frame,density,limit,&season,world->rivers());
        auto stand=forestStand(*world,*world->planet(),frame,plants,density,500,
                               season.cloudCover,world->rivers());
        forest.sites.reset(std::move(stand),season);
        forest.prepare(*gpu,mainRP,shadowRP,scenePipeLayout);
        foliage.initialize(plants,season);
        return;
    }
    auto rnd = [&]() -> double {
        rng ^= rng >> 12; rng ^= rng << 25; rng ^= rng >> 27;
        return (double)((rng * 2685821657736338717ull) >> 32 & 0xFFFFFFu) / 16777216.0;
    };
    auto clearOfRocks = [&](float x, float z) -> bool {
        for(const auto& r : world->rocks){
            float dx = x - r.centerRad.x, dz = z - r.centerRad.z;
            float rx = std::max(0.5f, r.radiiRot.x) * 1.18f, rz = std::max(0.5f, r.radiiRot.z) * 1.18f;
            float d = (dx*dx)/(rx*rx) + (dz*dz)/(rz*rz);
            if(d < 1.0f) return false;
        }
        return true;
    };
    std::vector<phys::fol::PlantPlacement> placements;
    auto clearOfCameras = [&](float x, float z, float rad) -> bool {
        for(const auto& pre : world->presets){
            float dx = x - pre.x, dz = z - pre.z;
            if(dx*dx + dz*dz < rad*rad) return false;
        }
        return true;
    };
    auto sparse = [&](float x, float z, phys::fol::Species sp, float minDist) -> bool {
        for(const auto& pl : placements){
            if(pl.species != sp) continue;
            float dx = (float)pl.x - x, dz = (float)pl.z - z;
            if(dx*dx + dz*dz < minDist*minDist) return false;
        }
        return true;
    };
    auto tryPlace = [&](phys::fol::Species sp, int target, float sMin, float sMax, float hMin, float hMax, float slopeMax, float minDist, uint32_t seedBase){
        int placed = 0, tries = 0;
        while(placed < target && tries++ < target * 80){
            float x = -88.0f + 176.0f * (float)rnd();
            float s = sMin + (sMax - sMin) * (float)rnd();
            float z = world->shoreZ(x) + s;
            float h = world->heightAt(x, z);
            if(h < hMin || h > hMax) continue;
            if(world->slope(x, z) > slopeMax) continue;
            if(!clearOfRocks(x, z)) continue;
            float camRad = (sp == phys::fol::Species::CoconutPalm) ? 2.2f : (sp == phys::fol::Species::DuneGrass ? 0.8f : 1.5f);
            if(!clearOfCameras(x, z, camRad)) continue;
            if(!sparse(x, z, sp, minDist)) continue;
            phys::fol::PlantPlacement pl;
            pl.species = sp; pl.x = x; pl.y = h + 0.03f; pl.z = z;
            pl.yaw = (float)(rnd() * 6.2831853);
            pl.seed = seedBase + (uint32_t)(rnd() * 100000.0) + (uint32_t)placed * 17u;
            placements.push_back(pl);
            placed++;
        }
    };
    // dune-grass clumps (amphitropical tussocks): clustered distribution + scattered outliers
    {
        struct Cl { float x, s; };
        std::vector<Cl> clumps;
        int nClumps = std::max(4, nGrass / 6);
        for(int ci = 0; ci < nClumps; ++ci){
            for(int a = 0; a < 24; ++a){
                float x = -80.0f + 160.0f * (float)rnd();
                // two bands: incipient foredune (2..10 m) and main dune (12..38 m)
                float b = rnd();
                float s0 = (b < 0.42) ? (2.0f + 8.0f * (float)rnd()) : (12.0f + 26.0f * (float)rnd());
                float z0 = world->shoreZ(x) + s0;
                if(world->heightAt(x, z0) > 0.09f && clearOfRocks(x, z0) && clearOfCameras(x, z0, 0.8f)){ clumps.push_back({x, s0}); break; }
            }
        }
        int placed = 0, tries = 0;
        while(placed < nGrass && tries++ < nGrass * 100){
            float x, s;
            if(!clumps.empty() && (placed % 5 != 0)){
                const auto& c = clumps[(size_t)(rnd() * (double)clumps.size()) % clumps.size()];
                float ang = (float)(rnd() * 6.2831853);
                float rad = (float)(0.15 + 2.4 * std::pow(rnd(), 0.7));
                x = c.x + std::cos(ang) * rad;
                s = c.s + std::sin(ang) * rad * 0.7f;
            } else {
                x = -84.0f + 168.0f * (float)rnd();
                s = 2.0f + 32.0f * (float)rnd();
            }
            float z = world->shoreZ(x) + s;
            float h = world->heightAt(x, z);
            if(h < 0.09f || h > 4.2f || world->slope(x, z) > 0.38f) continue;
            if(!clearOfRocks(x, z)) continue;
            if(!clearOfCameras(x, z, 0.8f)) continue;
            if(!sparse(x, z, phys::fol::Species::DuneGrass, 0.34f)) continue;
            phys::fol::PlantPlacement pl;
            pl.species = phys::fol::Species::DuneGrass; pl.x = x; pl.y = h + 0.025f; pl.z = z;
            pl.yaw = (float)(rnd() * 6.2831853);
            pl.seed = 1001u + (uint32_t)(rnd() * 100000.0) + (uint32_t)placed * 17u;
            placements.push_back(pl); placed++;
        }
    }
    // sparse young pioneer clumps along the upper-beach / drift line (wrack line sea oats)
    {
        int placed = 0;
        for(float px = -82.0f; px <= 82.0f; px += 2.35f){
            if(placed > 74 || density < 0.2) break;
            float x = px + (float)(rnd() - 0.5) * 1.4f;
            float s = 1.9f + (float)rnd() * 3.6f;
            float z = world->shoreZ(x) + s;
            float h = world->heightAt(x, z);
            if(h < 0.075f || h > 2.0f || world->slope(x, z) > 0.30f) continue;
            if(!clearOfRocks(x, z)) continue;
            if(!clearOfCameras(x, z, 0.6f)) continue;
            if(rnd() > 0.72) continue;
            phys::fol::PlantPlacement pl;
            pl.species = phys::fol::Species::DuneGrass; pl.x = x; pl.y = h + 0.025f; pl.z = z;
            pl.yaw = (float)(rnd() * 6.2831853);
            pl.seed = 7001u + (uint32_t)(rnd() * 100000.0);
            pl.ageDays = 55.0 + rnd() * 38.0;
            placements.push_back(pl); placed++;
        }
    }
    tryPlace(phys::fol::Species::BeachShrub, nShrub, 4.0f, 44.0f, 0.20f, 6.0f, 0.34f, 1.3f, 2301u);
    tryPlace(phys::fol::Species::CoconutPalm, nPalm, 3.2f, 27.0f, 0.22f, 4.2f, 0.28f, 4.8f, 3701u);
    tryPlace(phys::fol::Species::CoastalPine, nPine, 8.0f, 95.0f, 0.8f, 24.0f, 0.78f, 3.6f, 5101u);
    foliage.initialize(placements, foliageWeather);
}
} // namespace tl
