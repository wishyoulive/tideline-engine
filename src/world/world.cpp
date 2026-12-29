#include "world/world.h"
#include <cmath>
#include <algorithm>

namespace tl {

float World::shoreZ(float x) const {
    if (isPlanet && !shoreSamples.empty()) {
        const float u = clampf(x-HM_MIN,0,HM_SPAN);
        const int i = std::min(HM-1,int(u));
        return mixf(shoreSamples[i],shoreSamples[i+1],u-i);
    }
    float base = 5.0f + 3.2f*std::sin(x*0.021f + 0.4f) + 1.1f*std::sin(x*0.053f + 1.7f) + 0.45f*std::sin(x*0.11f + 0.2f);
    float bay = 3.5f * std::sin(x * 0.0085f + 2.1f);
    // rocky headlands protruding into the sea on both sides of the central bay
    float hL = std::exp(-((x + 52.0f) * (x + 52.0f)) / (13.0f * 13.0f));
    float hR = std::exp(-((x - 58.0f) * (x - 58.0f)) / (16.0f * 16.0f));
    float h2 = std::exp(-((x - 152.0f) * (x - 152.0f)) / (22.0f * 22.0f));
    if(variation()){
        // Low-frequency embayments plus smaller cusps, evaluated consistently
        // by geometry placement and the simulation's heightfield.
        bay += 12.0f * (fbm2(x * 0.013f, 3.41f, 3, variation()) - 0.5f)
             +  1.7f * (fbm2(x * 0.099f, 0.24f, 2, variation() ^ 32u) - 0.5f);
    }
    return base + bay - 17.0f * hL - 13.0f * hR - 9.0f * h2;
}

static inline float wp_terrace(float s, float x, float z){
    // tilted bedding-plane terrace coordinate used by the headland outcrops
    return s * 0.55f + x * 0.031f + z * 0.017f + 1.4f * fbm2(x * 0.06f, z * 0.06f, 2, 39u);
}

float World::heightAtRaw(float x, float z) const {
    if (isPlanet && !heights.empty()) return heightAt(x,z);
    float sz = shoreZ(x);
    float s = z - sz;
    float h;
    float hL = std::exp(-((x + 52.0f) * (x + 52.0f)) / (13.0f * 13.0f));
    float hR = std::exp(-((x - 58.0f) * (x - 58.0f)) / (16.0f * 16.0f));
    float headMask = std::max(hL, hR);
    if(s >= 0.0f){
        h = 0.043f*s + 0.00030f*s*s;
        // berm and dunes rising inland
        float duneMask = smoothstep(14.0f, 52.0f, s);
        float dune = 0.5f + 1.8f*fbm2(x*0.017f + 3.1f, z*0.017f - 1.2f, 4, 11u ^ variation())
                   + 0.65f*std::sin(x*0.041f + z*0.033f + 1.4f);
        h += duneMask * std::max(0.0f, dune) * 1.55f;
        // rolling vegetated hills / cliffs inland: dramatic skyline instead of endless beach
        float hillMask = smoothstep(24.0f, 78.0f, s);
        float hills = 2.5f + 10.5f*fbm2(x*0.012f + 1.7f, z*0.012f - 0.8f, 4, 31u ^ variation())
                    + 4.0f*fbm2(x*0.034f + 7.0f, z*0.034f + 2.0f, 3, 32u ^ variation());
        h += hillMask * std::max(0.0f, hills) * (0.35f + 0.65f*smoothstep(36.0f, 125.0f, s));
        // rocky headland plateaus and cliff faces
        float cliffRise = smoothstep(0.0f, 7.0f, s) * (4.5f + 3.2f*fbm2(x*0.055f + 4.0f, z*0.055f, 3, 33u ^ variation()));
        float cliffRough = 1.3f * (fbm2(x*0.17f, z*0.15f, 2, 34u ^ variation()) - 0.5f);
        h += headMask * (cliffRise + cliffRough * smoothstep(1.0f, 8.0f, s));
        // dry beach undulation
        h += 0.055f * (fbm2(x*0.075f + 9.0f, z*0.075f - 4.0f, 3, 17u ^ variation()) - 0.5f) * smoothstep(0.0f, 9.0f, s);
        // berm crest + runnel swale: real beaches have a raised storm berm and a trough landward
        float berm = std::exp(-((s - 15.0f)*(s - 15.0f)) / 34.0f) - 0.55f * std::exp(-((s - 8.5f)*(s - 8.5f)) / 11.0f);
        h += 0.16f * berm * smoothstep(0.0f, 3.0f, s) * (0.75f + 0.5f * fbm2(x*0.021f, z*0.021f, 2, 36u ^ variation()));
        // meso-scale dune hummocks / storm wrack ridges (resolved by the 1 m heightfield)
        float meso = fbm2(x*0.058f + 2.3f, z*0.058f - 6.1f, 3, 37u ^ variation()) - 0.5f;
        h += 0.20f * meso * smoothstep(2.0f, 18.0f, s) * (1.0f - 0.35f * smoothstep(40.0f, 80.0f, s));
        // beach cusps / runnel micro relief near waterline
        float cusp = std::sin(x*0.31f + 2.4f*fbm2(x*0.045f, z*0.045f, 2, 3u ^ variation()));
        h += 0.035f * cusp * std::exp(-(s*s)/(18.0f*18.0f)) * smoothstep(0.5f, 4.0f, s);
        // micro wind ripples (kept above the 1 m heightfield Nyquist so shading normals stay smooth)
        h += 0.012f * (fbm2(x*0.21f, z*0.15f, 2, 29u ^ variation()) - 0.5f) * smoothstep(1.0f, 6.0f, s);
        // erosional drainage gullies carved into the vegetated hillside
        float gullyN = ridged2(x*0.042f + 1.7f, z*0.042f - 2.6f, 3, 38u ^ variation());
        float gully = std::pow(std::max(0.0f, gullyN - 0.42f) / 0.58f, 2.0f);
        h -= 0.25f * gully * hillMask * smoothstep(34.0f, 96.0f, s);
        // rocky strata / outcrop ledges on the headlands
        float ledge = std::sin(wp_terrace(s, x, z));
        h += headMask * 0.16f * ledge * smoothstep(2.0f, 10.0f, s) * smoothstep(0.0f, 0.35f, hillMask);
    } else {
        // underwater bed: gentle shelf, sand bars, then drop-off
        h = 0.070f*s - 0.00025f*s*s;
        // shallow rock shelf around the headlands
        h += headMask * 2.2f * smoothstep(-34.0f, -4.0f, s) * (0.55f + 0.45f*fbm2(x*0.12f + 3.0f, z*0.12f + 1.0f, 3, 35u ^ variation()));
        float shelf = std::exp(-(s*s)/(70.0f*70.0f));
        float bar = std::sin(s*0.16f + 0.8f*std::sin(x*0.035f + 1.0f) + x*0.02f);
        h += 0.16f * bar * shelf * smoothstep(0.0f, -9.0f, s) * (1.0f-smoothstep(-6.0f,-1.0f,s));
        h += 0.035f * (fbm2(x*0.09f + 2.0f, z*0.09f + 6.0f, 2, 23u ^ variation()) - 0.5f) * smoothstep(0.0f, -6.0f, s);
        // small trough right at shore for a clean waterline
        h -= 0.03f * std::exp(-((s+2.0f)*(s+2.0f))/(6.0f));
    }
    return h;
}

void World::generate(uint32_t s){
    isPlanet = false;
    planetSector = 0;
    latitude = longitude = 0;
    site = {};
    planetStream.reset();
    shoreSamples.clear();
    seed = s;
    heights.resize(HM*HM);
    for(int j=0;j<HM;j++){
        float z = HM_MIN + (j + 0.5f) * (HM_SPAN / HM);
        for(int i=0;i<HM;i++){
            float x = HM_MIN + (i + 0.5f) * (HM_SPAN / HM);
            heights[j*HM + i] = heightAtRaw(x, z);
        }
    }
    // Boulder layout: deliberate composition like a real rocky shore, embedded in the sand.
    boulders = {
        // big foreground-left boulder pair (like reference frame 1)
        { -5.8f,  4.6f, 2.15f, 1.55f, 1.65f, 0.35f, 101u, 5 },
        { -9.3f,  2.6f, 1.35f, 1.05f, 1.25f, 1.20f, 202u, 4 },
        // mid/right scattered shoreline rocks
        {  1.25f, 3.85f, 0.52f, 0.40f, 0.48f, 0.30f, 303u, 4 },
        {  4.75f, 4.75f, 0.78f, 0.56f, 0.66f, 2.10f, 404u, 4 },
        {  3.45f, 2.10f, 1.15f, 0.82f, 0.95f, 0.72f, 505u, 4 },
        // wet foreground stones on the sand
        { -2.7f,  9.6f, 0.30f, 0.20f, 0.26f, 0.20f, 606u, 3 },
        {  1.95f,10.35f,0.36f, 0.22f, 0.31f, 1.00f, 707u, 3 },
        { -6.9f,  9.0f, 0.42f, 0.28f, 0.36f, 2.60f, 808u, 3 },
        // distant rocks in the surf / along the coast
        { -16.5f,-1.8f, 1.85f, 1.35f, 1.65f, 2.40f, 909u, 4 },
        {  12.0f,-5.5f, 1.45f, 0.95f, 1.25f, 0.25f, 1010u, 4 },
        {  21.0f, 1.0f, 0.95f, 0.65f, 0.85f, 1.70f, 1111u, 4 },
        { -24.0f, 3.5f, 1.20f, 0.85f, 1.05f, 0.90f, 1212u, 4 },
        // low intertidal stones / outer surf outcrops
        {  -11.5f, 6.4f, 0.55f, 0.34f, 0.48f, 0.80f, 1313u, 3 },
        {   8.2f, 5.9f, 0.62f, 0.40f, 0.55f, 1.90f, 1414u, 3 },
        {  15.5f,-1.2f, 0.80f, 0.52f, 0.72f, 0.40f, 1515u, 4 },
        { -19.8f,-4.6f, 1.10f, 0.70f, 0.95f, 2.75f, 1616u, 4 },
        {  27.5f,-3.0f, 1.55f, 1.00f, 1.35f, 1.15f, 1717u, 4 },
    };
    // Sample outcrops along the generated shore. Fragments are concentrated
    // near their parent ledges, with smaller pieces farther down the beach.
    // The same records drive collision, materials, acoustics and GPU geometry.
    if(variation()){
        boulders.clear();
        RNG rocks(0xBA43D53C67819F29ull ^ variation());
        for(int group = 0; group < 12; ++group){
            float x = rocks.range(-62.0f, 62.0f);
            float z = shoreZ(x) + rocks.range(-9.0f, 2.2f);
            float parent = rocks.range(0.65f, 2.3f);
            int count = 2 + (int)(rocks.u32() % 4);
            for(int k = 0; k < count; ++k){
                float angle = rocks.range(-3.14159f, 3.14159f);
                float offset = k == 0 ? 0.0f : rocks.range(0.85f, 2.6f) * parent;
                float cx = x + std::cos(angle) * offset;
                float cz = z + std::sin(angle) * offset;
                float radius = k == 0 ? parent : parent * rocks.range(0.19f, 0.62f) / (1.0f + 0.22f * offset);
                float top = heightAt(cx, cz);
                if(top < -1.65f * radius || slope(cx, cz) > 1.2f) continue;
                boulders.push_back({cx, cz, radius, radius * rocks.range(0.45f, 0.88f),
                    radius * rocks.range(0.59f, 1.05f), angle, rocks.u32() & 0xFFFFFFu, radius > 0.9f ? 4 : 3});
            }
        }
    }
    finishTerrain();
}

void World::finishTerrain(){
    presets = {
        // sun elevation in degrees: keep preset 1 as golden hour (sun above horizon enough for
        // readable water colour/translucency) and give presets 2-4 real daylight sea states.
        { "Golden shore",   -1.2f, 15.2f, 1.72f,   -3.0f, -7.5f, 56.0f, 7.5, -22.0, 10.0 },
        { "Wet sand",        4.3f,  8.4f, 1.55f,  -62.0f, -8.0f, 58.0f, 24.0, -38.0, 15.0 },
        { "Swash close",    -2.0f, 10.6f, 1.58f,   10.0f,-11.5f, 50.0f, 32.0, -42.0, 12.0 },
        { "Dune overlook",  -9.0f, 39.0f, 1.75f,   14.0f, -8.5f, 55.0f, 18.0, -28.0, 10.0 },
    };
    if(!surfaceMode() && (variation() || isPlanet)){
        // Preserve each camera's elevation relative to the beach and avoid
        // placing the player inside a generated outcrop.
        for(auto& c : presets){
            c.z += shoreZ(c.x) - World{}.shoreZ(c.x);
            for(const auto& b : boulders){
                if(std::fabs(c.x-b.x) < 1.4f*b.rx+0.6f)
                    c.z = std::max(c.z, b.z + b.rz * 1.5f + 1.0f);
            }
        }
    }
    // Canonical multi-phase material/rock state shared by rendering, solver, swash init and audio.
    buildMaterialTable(materials);
    buildRockSpecs(*this);
    buildMaterialTexture(*this, matTex);
}

float World::heightAt(float x, float z) const {
    if(heights.empty()) return heightAtRaw(x, z);
    float fx = (x - HM_MIN) / HM_SPAN * HM - 0.5f;
    float fz = (z - HM_MIN) / HM_SPAN * HM - 0.5f;
    int ix = (int)std::floor(fx), iz = (int)std::floor(fz);
    float tx = fx - ix, tz = fz - iz;
    tx = clampf(tx,0,1); tz = clampf(tz,0,1);
    auto H = [&](int i,int j)->float{
        i = std::max(0, std::min(HM-1, i)); j = std::max(0, std::min(HM-1, j));
        return heights[j*HM + i];
    };
    float a = H(ix,iz), b = H(ix+1,iz), c = H(ix,iz+1), d = H(ix+1,iz+1);
    return mixf(mixf(a,b,tx), mixf(c,d,tx), tz);
}

V3 World::normalAt(float x, float z) const {
    float e = 0.35f;
    float hl = heightAt(x-e,z), hr = heightAt(x+e,z), hd = heightAt(x,z-e), hu = heightAt(x,z+e);
    return normalize(V3{ -(hr-hl), 2.0f*e, -(hu-hd) });
}
float World::slope(float x, float z) const {
    float e=0.5f; float dx=(heightAt(x+e,z)-heightAt(x-e,z))/(2*e); float dz=(heightAt(x,z+e)-heightAt(x,z-e))/(2*e);
    return std::sqrt(dx*dx+dz*dz);
}

V3 World::sunDirection(double elDeg, double azDeg){
    double el = radians((float)elDeg), az = radians((float)azDeg);
    return normalize(V3{ (float)(std::sin(az)*std::cos(el)), (float)std::sin(el), (float)(-std::cos(az)*std::cos(el)) });
}

void World::cameraBasis(float yawDeg, float pitchDeg, V3& fwd, V3& right, V3& up){
    float yaw = radians(yawDeg), pitch = radians(pitchDeg);
    fwd = normalize(V3{ std::sin(yaw)*std::cos(pitch), std::sin(pitch), -std::cos(yaw)*std::cos(pitch) });
    right = normalize(cross(fwd, V3{0,1,0}));
    up = cross(right, fwd);
}


int World::materialIndexAt(float x, float z) const {
    if(matTex.empty()) return MAT_SAND;
    const float cell = SHORE_CELL;
    const float x0 = SHORE_X0, z0 = SHORE_Z0;
    float fx = (x - x0) / cell - 0.5f;
    float fz = (z - z0) / cell - 0.5f;
    if(fx < -0.5f || fx > SHORE_NX - 0.5f || fz < -0.5f || fz > SHORE_NZ - 0.5f){
        return slope(x, z) > 0.22f ? MAT_CLIFF : MAT_SAND;
    }
    int i = (int)std::floor(clampf(fx + 0.5f, 0.0f, (float)(SHORE_NX - 1)));
    int j = (int)std::floor(clampf(fz + 0.5f, 0.0f, (float)(SHORE_NZ - 1)));
    return (int)matTex[((size_t)j * SHORE_NX + i) * 4u + 0u];
}

const MaterialRec& World::materialRec(int idx) const {
    static MaterialRec fallback{};
    if(materials.empty()) return fallback;
    if(idx < 0 || idx >= (int)materials.size()) return materials[0];
    return materials[(size_t)idx];
}

float World::rockTopAt(float x, float z) const {
    float best = -1.0e30f;
    for(const auto& r : rocks){
        float dx = x - r.centerRad.x, dz = z - r.centerRad.z;
        // A rotated long axis may project onto either world axis.
        float reach = 1.60f * std::max(r.radiiRot.x,r.radiiRot.z);
        if(std::fabs(dx)>reach || std::fabs(dz)>reach) continue;
        float top = rockTopAtWorld(r, x, z);
        if(top > best) best = top;
    }
    return best;
}

} // namespace tl
