// Deterministic multi-phase rock aggregate generator + canonical material table/texture.
// One solid (joint-clipped radial body, mineral grains, vesicles and cavities) drives:
//   - the visual ico mesh (48 B vertex: pos, nrm, localQ, AO, rockId, flags)
//   - the swash obstacle elevation (vertical column top of the same solid)
//   - mass / bulk density / porosity / acoustic material records
//   - matTex per-cell lithology + flags used by solver/shore_step/terrain/audio
#include "world/world.h"
#include "world/rock_aggregate.h"
#include "world/surface_river.h"
#include <array>
#include <bit>
#include <cmath>
#include <algorithm>
#include <cstring>
#include <map>

namespace tl {
namespace {

float hashF(uint32_t seed, uint32_t k){
    uint32_t h = seed * 747796405u + k * 2891336453u + 12345u;
    return (float)(hash32(h) & 0xFFFFFFu) / 16777216.0f;
}

struct IcoCache { std::vector<V3> verts; std::vector<uint32_t> faces; };
std::map<int, IcoCache> gIco;
const IcoCache& getIco(int subdiv){
    auto it = gIco.find(subdiv); if(it != gIco.end()) return it->second;
    IcoCache c;
    const float t = (1.0f + std::sqrt(5.0f)) * 0.5f;
    V3 v[12] = {
        normalize(V3{-1,t,0}), normalize(V3{1,t,0}), normalize(V3{-1,-t,0}), normalize(V3{1,-t,0}),
        normalize(V3{0,-1,t}), normalize(V3{0,1,t}), normalize(V3{0,-1,-t}), normalize(V3{0,1,-t}),
        normalize(V3{t,0,-1}), normalize(V3{t,0,1}), normalize(V3{-t,0,-1}), normalize(V3{-t,0,1})
    };
    for(auto& p : v) c.verts.push_back(p);
    uint32_t f[20][3] = {
        {0,11,5},{0,5,1},{0,1,7},{0,7,10},{0,10,11},{1,5,9},{5,11,4},{11,10,2},{10,7,6},{7,1,8},
        {3,9,4},{3,4,2},{3,2,6},{3,6,8},{3,8,9},{4,9,5},{2,4,11},{6,2,10},{8,6,7},{9,8,1}
    };
    for(auto& t3 : f){ c.faces.push_back(t3[0]); c.faces.push_back(t3[1]); c.faces.push_back(t3[2]); }
    for(int s = 0; s < subdiv; s++){
        std::map<uint64_t,uint32_t> mid;
        auto midpoint = [&](uint32_t a, uint32_t b)->uint32_t{
            uint64_t key = a < b ? ((uint64_t)a << 32) | b : ((uint64_t)b << 32) | a;
            auto it2 = mid.find(key); if(it2 != mid.end()) return it2->second;
            V3 m = normalize((c.verts[a] + c.verts[b]) * 0.5f);
            uint32_t idx = (uint32_t)c.verts.size(); c.verts.push_back(m); mid[key] = idx; return idx;
        };
        std::vector<uint32_t> nf; nf.reserve(c.faces.size() * 4);
        for(size_t i = 0; i < c.faces.size(); i += 3){
            uint32_t a = c.faces[i], b = c.faces[i+1], d = c.faces[i+2];
            uint32_t ab = midpoint(a,b), bc = midpoint(b,d), ca = midpoint(d,a);
            nf.insert(nf.end(), {a,ab,ca, b,bc,ab, d,ca,bc, ab,bc,ca});
        }
        c.faces.swap(nf);
    }
    return gIco.emplace(subdiv, std::move(c)).first->second;
}

uint32_t matFlags(const MaterialRec& m){ return (uint32_t)std::lround(m.p[5].x); }

float encodeD50Class(float d50){
    d50 = clampf(d50, 5e-5f, 0.1024f);
    float t = std::log2(d50 / 5e-5f) / 11.0f;
    return clampf(t, 0.0f, 1.0f) * 255.0f;
}

void setMaterial(MaterialRec& m, float rho, float E, float nu, float poro,
                 float perm, float d50, float mann, float coh,
                 V3 albedo, float wetDark, V3 minerals,
                 float cement, float matrix, float sigmaPhi, float grainRho,
                 uint32_t flags, float erod, float rough, float flowRes,
                 float strataFreq, float strataContrast, float albedoVar){
    m.p[0] = mk4(rho, E, nu, poro);
    m.p[1] = mk4(perm, d50, mann, coh);
    m.p[2] = mk4(albedo.x, albedo.y, albedo.z, wetDark);
    m.p[3] = mk4(minerals.x, minerals.y, minerals.z,
                 clampf(1.0f - minerals.x - minerals.y - minerals.z, 0.0f, 1.0f));
    m.p[4] = mk4(cement, matrix, sigmaPhi, grainRho);
    m.p[5] = mk4((float)flags, erod, rough, flowRes);
    m.p[6] = mk4(strataFreq, strataContrast, albedoVar, 0.0f);
    m.p[7] = mk4(0.0f, 0.0f, 0.0f, 0.0f);
}

} // namespace

void buildMaterialTable(std::vector<MaterialRec>& mats){
    mats.assign(32, MaterialRec{});
    // 0 quartz beach sand
    setMaterial(mats[MAT_SAND], 1643.0f, 0.03e9f, 0.30f, 0.40f,
                1.0e-10f, 2.5e-4f, 0.023f, 0.0f,
                V3{0.60f, 0.50f, 0.385f}, 0.45f, V3{0.82f, 0.10f, 0.05f},
                0.0f, 0.0f, 0.55f, 2650.0f,
                MF_ERODIBLE | MF_COHESIVE, 1.0f, 0.80f, 8000.0f, 0.0f, 0.0f, 0.35f);
    // 1 gravel / cobble lag
    setMaterial(mats[MAT_GRAVEL], 1800.0f, 0.06e9f, 0.28f, 0.32f,
                1.0e-8f, 0.018f, 0.030f, 0.0f,
                V3{0.45f, 0.42f, 0.38f}, 0.35f, V3{0.55f, 0.15f, 0.10f},
                0.05f, 0.15f, 1.20f, 2650.0f,
                MF_ERODIBLE | MF_GRAVEL, 0.65f, 0.90f, 1200.0f, 0.0f, 0.0f, 0.55f);
    // 2 dune / inland fine sand
    setMaterial(mats[MAT_DUNE_SAND], 1700.0f, 0.025e9f, 0.30f, 0.42f,
                2.0e-10f, 1.8e-4f, 0.024f, 0.0f,
                V3{0.68f, 0.58f, 0.45f}, 0.40f, V3{0.86f, 0.08f, 0.04f},
                0.0f, 0.0f, 0.50f, 2650.0f,
                MF_ERODIBLE | MF_COHESIVE, 0.90f, 0.78f, 9000.0f, 0.0f, 0.0f, 0.30f);
    // 3 sandstone (bedded clastic)
    setMaterial(mats[MAT_SANDSTONE], 2173.0f, 25.0e9f, 0.25f, 0.18f,
                5.0e-13f, 3.5e-4f, 0.035f, 4.0e6f,
                V3{0.55f, 0.42f, 0.30f}, 0.30f, V3{0.62f, 0.18f, 0.07f},
                0.30f, 0.28f, 0.90f, 2650.0f,
                MF_ROCK, 0.05f, 0.86f, 250000.0f, 8.0f, 0.55f, 0.55f);
    // 4 granite (crystalline)
    setMaterial(mats[MAT_GRANITE], 2640.0f, 50.0e9f, 0.27f, 0.015f,
                1.0e-15f, 0.0025f, 0.040f, 12.0e6f,
                V3{0.42f, 0.40f, 0.37f}, 0.22f, V3{0.30f, 0.45f, 0.15f},
                0.03f, 0.02f, 0.70f, 2670.0f,
                MF_ROCK, 0.01f, 0.74f, 1200000.0f, 3.1f, 0.16f, 0.40f);
    // 5 basalt (mafic, vesicular)
    setMaterial(mats[MAT_BASALT], 2668.0f, 60.0e9f, 0.29f, 0.08f,
                1.0e-14f, 6.0e-4f, 0.042f, 15.0e6f,
                V3{0.18f, 0.18f, 0.20f}, 0.18f, V3{0.05f, 0.15f, 0.10f},
                0.08f, 0.62f, 1.00f, 2900.0f,
                MF_ROCK, 0.02f, 0.80f, 700000.0f, 2.2f, 0.30f, 0.35f);
    // 6 gneiss (foliated metamorphic)
    setMaterial(mats[MAT_GNEISS], 2695.0f, 45.0e9f, 0.28f, 0.02f,
                1.0e-15f, 0.0014f, 0.040f, 10.0e6f,
                V3{0.36f, 0.36f, 0.35f}, 0.24f, V3{0.25f, 0.35f, 0.28f},
                0.03f, 0.08f, 1.10f, 2750.0f,
                MF_ROCK, 0.02f, 0.78f, 900000.0f, 6.0f, 0.70f, 0.45f);
    // 7 cliff / headland weathered bedrock
    setMaterial(mats[MAT_CLIFF], 2500.0f, 30.0e9f, 0.27f, 0.05f,
                1.0e-13f, 0.0020f, 0.045f, 8.0e6f,
                V3{0.33f, 0.31f, 0.28f}, 0.25f, V3{0.35f, 0.30f, 0.15f},
                0.05f, 0.20f, 1.00f, 2650.0f,
                MF_ROCK | MF_CLIFF, 0.02f, 0.85f, 350000.0f, 4.0f, 0.45f, 0.50f);
    for(int i = MAT_ACTIVE_COUNT; i < 32; i++) mats[i] = mats[MAT_CLIFF];
}

static void integrateAggregate(RockRec& r);

void buildRockSpecs(World& w){
    w.rocks.clear();
    w.clasts.clear();
    if(w.materials.empty()) buildMaterialTable(w.materials);
    for(size_t bi = 0; bi < w.boulders.size() && w.rocks.size() < 64; bi++){
        const Boulder& b = w.boulders[bi];
        RockRec r{};
        uint32_t seed = b.seed <= 0xffffffu ? b.seed : hash32(b.seed) & 0xffffffu;
        float base = w.heightAt(b.x, b.z);
        V3 center{ b.x, base + b.ry * 0.26f, b.z };
        r.centerRad = mk4(center.x, center.y, center.z, 0.0f);
        r.radiiRot = mk4(b.rx, b.ry, b.rz, b.rot);
        float lithSel = hashF(seed, 901u);
        int matId = MAT_GRANITE;
        if(lithSel < 0.24f) matId = MAT_SANDSTONE;
        else if(lithSel < 0.42f) matId = MAT_BASALT;
        else if(lithSel < 0.58f) matId = MAT_GNEISS;
        else matId = MAT_GRANITE;
        const MaterialRec& M = w.materials[matId];
        float poro = M.p[0].w * (0.75f + 0.5f * hashF(seed, 902u));
        float grainRho = M.p[4].w;
        float rhoBulk = grainRho * (1.0f - poro);
        r.ident = mk4((float)seed, (float)matId, 0.0f, (float)b.subdiv);
        r.mass = mk4(0.0f, 0.0f, rhoBulk, poro);
        // joint / fracture planes (same deterministic set as the sculpted mesh)
        for(int k = 0; k < 5; k++){
            float az = hashF(seed, 100u + (uint32_t)k * 17u) * 6.2831853f;
            float el = (hashF(seed, 200u + (uint32_t)k * 19u) - 0.30f) * 1.5f;
            float ce = std::cos(el);
            V3 n{ ce * std::cos(az), std::sin(el), ce * std::sin(az) };
            float nl = std::max(1e-4f, std::sqrt(n.x*n.x + n.y*n.y + n.z*n.z));
            float pd = 0.78f + 0.20f * hashF(seed, 300u + (uint32_t)k * 23u);
            r.joints[k] = mk4(n.x/nl, n.y/nl, n.z/nl, pd);
        }
        // strata bedding
        float tiltX = 0.10f * (hashF(seed, 401u) - 0.5f);
        float tiltZ = 0.10f * (hashF(seed, 402u) - 0.5f);
        float freq = M.p[6].x; if(freq < 1.0f) freq = 3.1f;
        freq *= 0.85f + 0.30f * hashF(seed, 403u);
        float phase = hashF(seed, 404u) * 6.2831853f;
        r.strata = mk4(tiltX, tiltZ, freq, phase);
        V3 colA{0.42f,0.40f,0.37f}, colB{0.52f,0.48f,0.44f};
        float contrast = M.p[6].y;
        float lamina = 8.0f;
        if(matId == MAT_SANDSTONE){
            float warm = hashF(seed, 405u);
            colA = V3{0.52f + 0.06f*warm, 0.38f + 0.04f*warm, 0.24f};
            colB = V3{0.70f, 0.57f, 0.40f - 0.05f*warm};
            contrast = 0.45f + 0.22f*hashF(seed, 406u);
            lamina = 10.0f + 5.0f * hashF(seed, 407u);
        } else if(matId == MAT_BASALT){
            colA = V3{0.12f, 0.125f, 0.145f};
            colB = V3{0.23f, 0.22f, 0.23f};
            contrast = 0.25f + 0.15f * hashF(seed, 406u);
            lamina = 3.0f + 2.0f * hashF(seed, 407u);
        } else if(matId == MAT_GNEISS){
            colA = V3{0.17f, 0.17f, 0.20f};
            colB = V3{0.52f, 0.50f, 0.46f};
            contrast = 0.55f + 0.22f * hashF(seed, 406u);
            lamina = 7.0f + 3.0f * hashF(seed, 407u);
        } else {
            float warm = hashF(seed, 405u);
            colA = V3{0.36f + 0.06f*warm, 0.345f + 0.05f*warm, 0.32f};
            colB = V3{0.53f, 0.49f, 0.44f};
            contrast = 0.12f + 0.10f * hashF(seed, 406u);
            lamina = 2.0f + 1.5f * hashF(seed, 407u);
        }
        r.strataColA = mk4(colA.x, colA.y, colA.z, contrast);
        r.strataColB = mk4(colB.x, colB.y, colB.z, lamina);
        V3 mix{ M.p[3].x, M.p[3].y, M.p[3].z };
        float jitter = 0.12f;
        mix.x = clampf(mix.x + jitter * (hashF(seed, 410u) - 0.5f) * 0.5f, 0.02f, 0.9f);
        mix.y = clampf(mix.y + jitter * (hashF(seed, 411u) - 0.5f) * 0.5f, 0.02f, 0.9f);
        mix.z = clampf(mix.z + jitter * (hashF(seed, 412u) - 0.5f) * 0.4f, 0.01f, 0.7f);
        r.mineralMix = mk4(mix.x, mix.y, mix.z, std::max(0.0f, 1.0f - mix.x - mix.y - mix.z));
        float d50 = M.p[1].y * (0.75f + 0.5f * hashF(seed, 420u));
        float sigmaPhi = M.p[4].z * (0.85f + 0.30f * hashF(seed, 421u));
        float matrixFrac = M.p[4].y * (0.8f + 0.4f * hashF(seed, 422u));
        float cementFrac = M.p[4].x * (0.8f + 0.4f * hashF(seed, 423u));
        r.clast = mk4(d50, sigmaPhi, clampf(matrixFrac, 0.0f, 0.85f), clampf(cementFrac, 0.0f, 0.7f));
        auto cavityFor = [&](uint32_t k)->F4{
            float az = hashF(seed, 600u + k) * 6.2831853f;
            float el = (hashF(seed, 620u + k) - 0.5f) * 1.8f;
            // Keep the radial mesh origin in competent rock. More porous
            // lithologies can host larger isolated cavities.
            float radCenter = 0.22f + 0.18f * hashF(seed, 640u + k);
            float size = 0.32f + 0.68f*std::min(1.f,poro/0.08f);
            float cr = size * (0.065f + 0.095f * hashF(seed, 660u + k));
            float ce = std::cos(el);
            return mk4(ce * std::cos(az) * radCenter, std::sin(el) * radCenter * 0.8f,
                       ce * std::sin(az) * radCenter, cr);
        };
        r.cavity = cavityFor(0u);
        r.cavity2 = cavityFor(1u);
        if(hashF(seed, 680u) < 0.35f) r.cavity2.w = 0.0f;
        integrateAggregate(r);
        r.pad[0] = mk4(base, center.y + b.ry, 0.0f, 0.0f);
        w.rocks.push_back(r);
    }
}

static float uncutRadius(const RockRec& r, V3 d){
    uint32_t seed = uint32_t(r.ident.x);
    // Keep fractional FBM coordinates even for the largest 24-bit seeds.
    // The full seed still selects the noise stream.
    float shift = float(seed & 2047u);
    V3 off{ shift * 0.137f, shift * 0.271f, shift * 0.071f };
    float n1 = fbm3(d.x*1.45f + off.x, d.y*1.45f + off.y, d.z*1.45f + off.z, 4, seed);
    float n2 = fbm3(d.x*3.7f - off.x, d.y*3.7f - off.y, d.z*3.7f - off.z, 3, seed + 7);
    float rr = 1.0f + 0.40f * (n1 - 0.5f) + 0.15f * (n2 - 0.5f);
    float ridge = 1.0f - std::fabs(2.0f * n2 - 1.0f);
    rr += 0.095f * (ridge - 0.30f);
    for(int k = 0; k < 5; k++){
        V3 n{ r.joints[k].x, r.joints[k].y, r.joints[k].z };
        float dn = d.x*n.x + d.y*n.y + d.z*n.z;
        if(dn > 0.08f) rr = std::min(rr, r.joints[k].w / dn);
    }
    rr += 0.012f * (vnoise3(d.x*11 + off.z, d.y*11 + off.x, d.z*11 + off.y, seed + 13) - 0.5f);
    if(d.y < -0.42f) rr *= 1.0f - 0.42f * (-d.y - 0.42f);
    // Erode the exposed laminae of the clipped body. Exposed joints keep
    // an angular silhouette while closely spaced weak beds form ledges.
    auto bed = rock::rockBed(r,d*rr);
    float exposure = (1.f-d.y*d.y) * r.strataColA.w;
    return rr + exposure * (0.069f * (bed.tint - 0.5f) - 0.075f * bed.seam);
}

namespace {
V3 xyz(F4 p) { return {p.x,p.y,p.z}; }

// Intersect a ray from the rock centre with the two trapped air pockets.
// Subtract voids before counting chip mass; overlapping pockets count once.
struct Pockets {
    V2 span[2]{};
    Pockets(const RockRec& r,V3 d) {
        int k=0;
        for(F4 c:{r.cavity,r.cavity2}) {
            const float t=dot(d,xyz(c));
            const float h=t*t+c.w*c.w-dot(xyz(c),xyz(c));
            if(h>0 && c.w>0) span[k]={std::max(0.f,t-std::sqrt(h)),std::max(0.f,t+std::sqrt(h))};
            ++k;
        }
    }
    float exposed(float radius) const {
        for(int pass=0;pass<2;++pass) for(auto p:span)
            if(radius>p.x && radius<p.y) radius=p.x;
        return radius;
    }
    // A cone has volume per steradian (hi^3 - lo^3)/3. Remove the
    // union of air spans in that coordinate, then map a uniform quantile
    // back onto the remaining rock to sample its local density.
    float sample(float lo, float hi, float u, float& radius, int& vents) const {
        auto cube = [](float t) { return t*t*t; };
        V2 air[2]{};
        for (int i=0; i<2; ++i) {
            air[i] = {cube(clampf(span[i].x,lo,hi)),cube(clampf(span[i].y,lo,hi))};
            if (air[i].y > air[i].x) vents |= 1<<i;
        }
        if (air[0].x > air[1].x) std::swap(air[0],air[1]);
        air[1].x = std::max(air[0].y,air[1].x);
        float a = air[0].y-air[0].x, b = std::max(0.f,air[1].y-air[1].x);
        float solid = std::max(0.f,cube(hi)-cube(lo)-a-b);
        float pos = cube(lo) + solid*u;
        if (pos >= air[0].x) pos += a;
        if (pos >= air[1].x) pos += b;
        radius = std::cbrt(pos);
        return solid / 3.f;
    }
};

// Move to the back of an opened pore. Taking the intersection along the
// transformed ray accounts for flattened vesicles in strongly bedded rock.
float exposedRadius(const RockRec& r, V3 d, float radius) {
    V3 dir = rock::rockFabric(r,d) / rock::rockClusterPitch(r);
    Pockets cavities(r,d);
    for (int i=0; i<3; ++i) {
        radius = cavities.exposed(radius);
        auto pore = rock::pore(r,dir*radius);
        if (!pore.contains()) break;
        float a = dot(dir,dir), b = dot(dir,pore.delta);
        float c = dot(pore.delta,pore.delta)-pore.radius*pore.radius;
        radius = std::max(0.f,radius - (b+std::sqrt(std::max(0.f,b*b-a*c))) / a - 1e-6f);
    }
    return radius;
}

// The same impact law runs during integration and all later geometry
// queries. A fracture follows weaker interfaces at the advancing front.
float applyCut(const RockRec& r, V3 d, float radius, F4 cut) {
    float width = 1.65f * cut.w;
    V3 v = xyz(cut)-d;
    float distance2 = dot(v,v);
    if (distance2 >= width*width) return radius;
    // Crack growth is easier along a bed than across its cemented
    // laminations. In the tangent plane this forms an elliptical chip
    // whose aspect depends on the orientation and contrast of the bed.
    float across = v.x*r.strata.x + v.y + v.z*r.strata.y;
    distance2 += 2.8f*r.strataColA.w*across*across;
    float radial = distance2/(width*width);
    if (radial >= 1.f) return radius;
    float start = exposedRadius(r,d,radius);
    float drive = cut.w * (1.f-radial) * (1.f+0.75f*radial);
    float front = std::max(0.035f,start-drive);
    float strength = rock::sample(r,d*front).strength;
    float penetration = drive * clampf(1.15f-0.15f*strength,0.90f,1.15f);
    return std::max(0.f,std::min(start,std::max(0.035f,start-penetration)));
}

float damagedRadius(const RockRec& r,V3 d,float radius) {
    for (int i=1; i<=int(r.pad[0].z); ++i) radius = applyCut(r,d,radius,r.pad[i]);
    return radius;
}
} // namespace

// Equal solid angles replace an occupancy count on a 20^3 box. Each
// direction needs one evaluation of the outer shape. The density includes
// resolved vesicles and minerals as well as unresolved intergranular pores.
static void integrateAggregate(RockRec& r) {
    constexpr int count = 1536;
    double mass = 0, volume = 0;
    int ignored = 0;
    for (int i=0; i<count; ++i) {
        float z = 1.f-2.f*(i+0.5f)/count, angle = i*2.39996323f;
        float xy = std::sqrt(std::max(0.f,1.f-z*z));
        V3 d{xy*std::cos(angle),z,xy*std::sin(angle)};
        float radius;
        float dv = Pockets(r,d).sample(0,uncutRadius(r,d),hashF(uint32_t(r.ident.x),i+1700u),radius,ignored);
        float rho = rock::sample(r,d*radius).density;
        if (rho > 0) { volume += dv; mass += dv*rho; }
    }
    if (volume > 0) {
        auto a = r.radiiRot;
        r.mass.x = float(volume*(4*PI/count)*a.x*a.y*a.z);
        r.mass.z = float(mass/volume);
        r.mass.y = r.mass.x*r.mass.z;
    }
}

float rockSurfaceRadius(const RockRec& r,V3 d) {
    return exposedRadius(r,d,damagedRadius(r,d,uncutRadius(r,d)));
}

FractureResult fractureRock(World& w,uint32_t id,V3 point,float joules) {
    if(id>=w.rocks.size() || !(joules>=1 && joules<=1000)) return {};
    RockRec& r=w.rocks[id];
    if(r.pad[0].z>=15 || !(r.mass.x>0 && r.mass.z>0)) return {};
    const auto a=r.radiiRot;
    const V3 offset=point-xyz(r.centerRad);
    V3 q=rock::localPoint(r,point);
    float distance=length(q);
    if(!(distance>=0.035f && distance<1.65f)) return {};
    V3 axis=q/distance;
    if(std::fabs(rockSurfaceRadius(r,axis)-distance)>0.20f) return {};

    // Approximate cutting work by cohesive stress times inelastic strain
    // times removed volume. Pre-existing joint faces lower the resistance.
    float gap=1;
    for(F4 j:r.joints) gap=std::min(gap,std::fabs(dot(q,xyz(j))-j.w));
    float resistance=w.materialRec(int(r.ident.y)).p[1].w*0.009f*(0.55f+0.45f*smoothstep(0,0.12f,gap));
    resistance *= clampf(rock::sample(r,q).strength,0.28f,1.6f);
    const float scale=a.x*a.y*a.z;
    float depth=std::min(0.35f,std::cbrt(joules/(4.28f*scale*std::max(1.f,resistance))));
    if(depth<0.02f) return {};
    F4 cut=mk4(axis.x,axis.y,axis.z,depth);
    V3 u=normalize(cross(axis,std::fabs(axis.y)<0.9f ? V3{0,1,0}:V3{1,0,0}));
    V3 v=cross(axis,u);
    // Equal-solid-angle quadrature only across the impacted cap.
    constexpr int samples=256;
    const float cap=0.5f*(1.65f*depth)*(1.65f*depth);
    int vents=0;
    double solid=0, mass=0;
    constexpr int pieces=5;
    V3 sources[pieces]{};
    int captured=0;
    V3 last{};
    for(int k=0;k<samples;++k) {
        float z=1-cap*(k+0.5f)/samples, angle=k*2.39996323f;
        V3 d=axis*z+(u*std::cos(angle)+v*std::sin(angle))*std::sqrt(1-z*z);
        float before=damagedRadius(r,d,uncutRadius(r,d));
        float after=applyCut(r,d,before,cut);
        float radius;
        float dv=Pockets(r,d).sample(after,before,hashF(uint32_t(r.ident.x),k+3400u),radius,vents);
        if (dv<=0) continue;
        V3 source=d*radius;
        float rho=rock::sample(r,source).density;
        if (rho<=0) continue;
        solid+=dv;
        mass+=dv*rho;
        last=source;
        if (captured<pieces && 2*pieces*k >= samples*(2*captured+1)) sources[captured++]=source;
    }
    float weight=TAU*cap*scale/samples;
    float volume=float(solid*weight);
    if (!(volume>1e-8f && volume<r.mass.x && mass*weight<r.mass.y)) return {};
    while (captured<pieces) sources[captured++]=last;
    FractureResult result;
    float remaining=r.mass.x-volume;
    float density=(r.mass.y-float(mass*weight))/remaining;
    result.massKg=r.mass.y-remaining*density;
    if(!(result.massKg>0)) return {};
    r.mass.x=remaining;
    r.mass.z=density;
    r.mass.y=remaining*density;
    r.pad[0].z+=1;
    r.pad[int(r.pad[0].z)]=cut;
    // Air at the reference density escapes only on first breach. Connected
    // pockets share a vent and displace the volume of their union.
    float separation=length(xyz(r.cavity)-xyz(r.cavity2));
    float x=r.cavity.w, y=r.cavity2.w;
    float airVolume=0;
    if(vents && x>0 && y>0 && separation<x+y) {
        vents=3;
        if(!r.pad[0].w) {
            float small=std::min(x,y);
            float overlap=4*PI/3*small*small*small;
            if(separation>std::fabs(x-y)) {
                float h=x+y-separation;
                overlap=PI*h*h*(separation*separation+2*separation*(x+y)-3*(x-y)*(x-y))/(12*separation);
            }
            airVolume-=overlap;
        }
    }
    int opened=vents&~int(r.pad[0].w);
    if(opened&1) airVolume+=4*PI/3*x*x*x;
    if(opened&2) airVolume+=4*PI/3*y*y*y;
    r.pad[0].w=float(int(r.pad[0].w)|vents);
    result.ventedAirKg=1.225f*airVolume*scale;

    // Store the settled coarse fragments. Solve flight to the terrain with
    // 6% of the tool work allocated to ejection; keep parent lithology.
    uint32_t seed=uint32_t(r.ident.x)^uint32_t(r.pad[0].z)*0x85ebca6bu;
    const float yaw=std::atan2(offset.z,offset.x);
    float speed=std::min(6.f,std::sqrt(0.12f*joules/std::max(0.001f,result.massKg)));
    float gravity=w.isPlanet ? std::max(0.1f,float(w.site.gravity)) : 9.81f;
    for(int i=0;i<pieces;++i) {
        float fraction=(pieces-i)/15.f;
        float size=std::cbrt(3*volume*fraction/(4*PI));
        float angle=yaw+2.6f*(hashF(seed,i)-0.5f);
        float elevation=0.25f+0.8f*hashF(seed,10+i);
        V3 dir{std::cos(angle),0,std::sin(angle)};
        float vy=speed*std::sin(elevation), vx=speed*std::cos(elevation);
        V3 p=point;
        for(int step=0;step<5;++step) {
            float h=std::max(0.f,point.y-w.heightAt(p.x,p.z));
            float t=(vy+std::sqrt(vy*vy+2*gravity*h))/gravity;
            p=point+dir*(size+vx*t);
        }
        p.y=std::max(w.heightAt(p.x,p.z),w.rockTopAt(p.x,p.z))+0.58f*size;
        w.clasts.push_back({p,size,result.massKg*fraction,id,sources[i]});
    }
    return result;
}

bool rockSolidLocal(const RockRec& r, V3 q) {
    float len2 = dot(q,q);
    if (!(len2 <= 1.4f*1.4f)) return false;
    if (len2 > 0.45f*0.45f || (r.pad[0].z && len2 > 1e-10f)) {
        float len = std::sqrt(len2);
        V3 d = q/len;
        if (len > damagedRadius(r,d,uncutRadius(r,d))) return false;
    }
    return !rock::emptyAt(r,q);
}

float rockTopAtWorld(const RockRec& r, float wx, float wz){
    float cx = r.centerRad.x, cy = r.centerRad.y, cz = r.centerRad.z;
    float rx = r.radiiRot.x, ry = r.radiiRot.y, rz = r.radiiRot.z, rot = r.radiiRot.w;
    float dx = wx - cx, dz = wz - cz;
    float cyaw = std::cos(rot), syaw = std::sin(rot);
    float lx = dx * cyaw - dz * syaw;
    float lz = dx * syaw + dz * cyaw;
    float qx = lx / rx, qz = lz / rz;
    // Cull empty air before the vertical walk. The procedural radial
    // envelope is below 1.4. Joint offsets allow 0.05 for relief.
    float reach=1.4f*1.4f-qx*qx-qz*qz;
    if (!(reach>0)) return -1.0e30f;
    float qyTop=std::sqrt(reach), qyBottom=-qyTop;
    for (F4 j:r.joints) {
        float limit=j.w+0.05f-qx*j.x-qz*j.z;
        if (j.y>0.001f) qyTop=std::min(qyTop,limit/j.y);
        if (j.y<-0.001f) qyBottom=std::max(qyBottom,limit/j.y);
    }
    if (qyBottom>=qyTop) return -1.0e30f;
    const int N=std::max(1,int(std::ceil((qyTop-qyBottom)*(56.f/2.4f))));
    auto solidAt = [&](float qy)->bool{
        return rockSolidLocal(r, V3{ qx, qy, qz });
    };
    float prevQ = qyTop;
    bool prevSolid = solidAt(prevQ);
    float foundSolid = prevSolid ? qyTop : 1e9f;
    float foundAir = qyTop;
    if(!prevSolid){
        for(int k = 1; k <= N; k++){
            float q = qyTop + (qyBottom - qyTop) * ((float)k / (float)N);
            bool s = solidAt(q);
            if(s){
                foundSolid = q;
                foundAir = prevQ;
                break;
            }
            prevQ = q;
        }
    }
    if(foundSolid > 1e8f) return -1.0e30f;
    float lo = foundSolid, hi = foundAir;
    for(int it = 0; it < 8; it++){
        float mid = 0.5f * (lo + hi);
        if(solidAt(mid)) lo = mid; else hi = mid;
    }
    return cy + hi * ry;
}

// Refine only the impact neighbourhood. A split decision depends on a
// shared edge and the cut list alone, so adjacent faces cannot disagree
// about a midpoint. The transition triangles keep collision watertight.
static void refineImpacts(IcoCache& ico,const RockRec& r) {
    for (int pass=0; pass<4; ++pass) {
        std::map<uint64_t,uint32_t> mids;
        auto split = [&](uint32_t i,uint32_t j) {
            V3 a=ico.verts[i], b=ico.verts[j], mid=(a+b)*0.5f;
            float chord=length(b-a);
            for (int k=1; k<=int(r.pad[0].z); ++k) {
                F4 cut=r.pad[k];
                float pitch=clampf(cut.w*0.14f,0.014f,0.033f);
                if (chord<=pitch) continue;
                float reach=1.65f*cut.w+0.55f*chord;
                V3 diff=mid-xyz(cut);
                if (dot(diff,diff)>reach*reach) continue;
                auto key=(uint64_t(std::min(i,j))<<32) | std::max(i,j);
                auto [it,inserted]=mids.emplace(key,uint32_t(ico.verts.size()));
                if (inserted) ico.verts.push_back(normalize(mid));
                return it->second;
            }
            return UINT32_MAX;
        };
        std::vector<uint32_t> next;
        next.reserve(ico.faces.size());
        auto face=[&](uint32_t i,uint32_t j,uint32_t k) {
            next.push_back(i); next.push_back(j); next.push_back(k);
        };
        for (size_t i=0; i<ico.faces.size(); i+=3) {
            uint32_t a=ico.faces[i], b=ico.faces[i+1], c=ico.faces[i+2];
            uint32_t ab=split(a,b), bc=split(b,c), ca=split(c,a);
            int n=(ab!=UINT32_MAX)+(bc!=UINT32_MAX)+(ca!=UINT32_MAX);
            if (!n) { face(a,b,c); continue; }
            if (n==3) {
                face(a,ab,ca); face(b,bc,ab); face(c,ca,bc); face(ab,bc,ca);
                continue;
            }
            // Rotate so the first edge is split and the last is intact.
            while (ab==UINT32_MAX || ca!=UINT32_MAX) {
                std::swap(a,b); std::swap(b,c);
                std::swap(ab,bc); std::swap(bc,ca);
            }
            face(a,ab,c);
            if (n==1) face(ab,b,c);
            else { face(ab,b,bc); face(ab,bc,c); }
        }
        if (mids.empty()) break;
        ico.faces.swap(next);
    }
}

static const IcoCache& aggregateFaces(const RockRec& r,int subdiv,IcoCache& edited) {
    const IcoCache& base=getIco(subdiv);
    if(!r.pad[0].z) return base;
    edited=base;
    refineImpacts(edited,r);
    return edited;
}

static V3 aggregateOffset(const RockRec& r,V3 q,float cy,float sy) {
    V3 lp=vmul(q,xyz(r.radiiRot));
    return {lp.x*cy+lp.z*sy,lp.y,-lp.x*sy+lp.z*cy};
}

static bool validContactGeometry(const RockRec& r) {
    // Validate before any float-to-index conversion in the shared
    // aggregate sampler or refinement of an externally loaded record.
    for(float v:std::bit_cast<std::array<float,128>>(r))
        if(!std::isfinite(v)) return false;
    auto index=[](float x,float high) { return x>=0 && x<=high && x==std::floor(x); };
    auto a=r.radiiRot;
    if(!index(r.ident.x,0xffffff) || !index(r.ident.y,31) ||
       !index(r.ident.w,6) || !index(r.pad[0].z,15) ||
       a.x<=0 || a.y<=0 || a.z<=0 || std::max({a.x,a.y,a.z})>World::HM_SPAN ||
       r.strataColA.w<0 || r.strataColA.w>1 || r.clast.x<0 || r.clast.y<0) return false;
    for(auto j:r.joints) if(j.w<0) return false;
    for(int i=1;i<=int(r.pad[0].z);++i)
        if(r.pad[i].w<=0 || r.pad[i].w>1) return false;
    // The unit radial shell fits inside 1.5 radii. Bound both the bed
    // number and the stretched lattice cell index within signed int.
    double tilt=1.5*(1.+std::abs(r.strata.x)+std::abs(r.strata.y));
    double extent=std::max(1.5*(a.x+a.z),2.7*tilt*a.y);
    double pitch=std::clamp(double(r.clast.x),1e-6,1e-4);
    return tilt*std::abs(r.strata.z)+std::abs(r.strata.w)<2.e9 && extent/pitch<2.e9;
}

void rockContactMesh(const RockRec& r,std::vector<V3>& offsets,std::vector<uint32_t>& triangles) {
    if(!validContactGeometry(r)) {
        offsets.clear();
        triangles.clear();
        return;
    }
    IcoCache edited;
    const auto& ico=aggregateFaces(r,int(r.ident.w),edited);
    float cy=std::cos(r.radiiRot.w),sy=std::sin(r.radiiRot.w);
    offsets.resize(ico.verts.size());
    for(size_t i=0;i<offsets.size();++i) {
        V3 d=ico.verts[i];
        offsets[i]=aggregateOffset(r,d*rockSurfaceRadius(r,d),cy,sy);
    }
    triangles=ico.faces;
}

// Shared by the baked rock mesh and rigid debris draws. The geometry is
// centred on the clast, while mineral coordinates stay in the parent rock.
static void appendRockClast(const World& w,const RockClast& clast,V3 center,
                            std::vector<float>& v,std::vector<uint32_t>& idx) {
    if (clast.parent>=w.rocks.size()) return;
    const auto& fragment=getIco(0);
    const auto& r=w.rocks[clast.parent];
    auto a=r.radiiRot;
    auto host=rock::rockCell(rock::rockFabric(r,clast.sourceQ)/rock::rockClusterPitch(r),rock::rockClusterSeed(r));
    // Elongated flakes break preferentially along the local grain contact.
    // Opposite vertices remain paired around the rigid body's centre.
    auto position=[&](int k) {
        V3 d=fragment.verts[fragment.faces[k]];
        float shape=0.12f + 0.19f*r.strataColA.w;
        d=d-host.contact*(dot(d,host.contact)*shape);
        return vmul(d,{1.25f,0.72f,1.11f})*clast.radius;
    };
    for (int i=0; i<int(fragment.faces.size()); i+=3) {
        V3 p0=position(i);
        V3 n=normalize(cross(position(i+1)-p0,position(i+2)-p0));
        for (int k=0; k<3; ++k) {
            V3 offset=position(i+k), p=center+offset;
            V3 q=clast.sourceQ+V3{offset.x/a.x,offset.y/a.y,offset.z/a.z};
            idx.push_back(uint32_t(v.size()/12));
            v.insert(v.end(),{p.x,p.y,p.z,n.x,n.y,n.z,q.x,q.y,q.z,0.9f,float(clast.parent),-2.f});
        }
    }
}

void generateRockClastMeshData(const World& w,const RockClast& clast,
                               std::vector<float>& v,std::vector<uint32_t>& idx) {
    v.clear(); idx.clear();
    appendRockClast(w,clast,{},v,idx);
}

void generateRockMeshData(const World& w,std::vector<float>& v,std::vector<uint32_t>& idx,
                          bool includeClasts,GravelGeometry* gravel,std::span<const RockRec> bodies) {
    v.clear(); idx.clear();
    if(bodies.empty()) bodies=w.rocks;
    for(size_t ri = 0; ri < w.boulders.size() && ri < bodies.size(); ri++){
        const Boulder& b = w.boulders[ri];
        const RockRec& r = bodies[ri];
        IcoCache edited;
        const auto& ico = aggregateFaces(r,b.subdiv,edited);
        V3 center = xyz(r.centerRad);
        float cy = std::cos(r.radiiRot.w), sy = std::sin(r.radiiRot.w);
        uint32_t first = uint32_t(v.size()/12);
        std::vector<V3> pos(ico.verts.size()), nrm(ico.verts.size());
        for(size_t i = 0; i < ico.verts.size(); ++i) {
            V3 d = ico.verts[i];
            float outer = uncutRadius(r,d);
            float cut = damagedRadius(r,d,outer);
            float exposed = exposedRadius(r,d,cut);
            V3 q = d*exposed;
            V3 p = center + aggregateOffset(r,q,cy,sy);
            pos[i] = p;
            float plane = 10, cavity = 10;
            for (F4 j:r.joints) plane = std::min(plane,std::fabs(dot(q,xyz(j))-j.w));
            for (F4 c:{r.cavity,r.cavity2}) if (c.w>0)
                cavity = std::min(cavity,std::fabs(length(q-xyz(c))-c.w));
            float ao = 1.f - 0.58f*std::min(outer-exposed,1.f);
            ao *= 0.84f + 0.16f * clampf(plane/0.08f,0.f,1.f);
            ao *= 0.58f + 0.42f * clampf(cavity/0.22f,0.f,1.f);
            float fresh = smoothstep(0.f,0.018f,outer-cut);
            v.insert(v.end(),{p.x,p.y,p.z, 0,0,0, q.x,q.y,q.z, clampf(ao,0.25f,1.f),float(ri),fresh});
        }
        for(size_t i = 0; i < ico.faces.size(); i+=3) {
            uint32_t a = ico.faces[i], b = ico.faces[i+1], c = ico.faces[i+2];
            V3 fn = cross(pos[b]-pos[a],pos[c]-pos[a]);
            nrm[a] += fn; nrm[b] += fn; nrm[c] += fn;
            idx.insert(idx.end(),{first+a,first+b,first+c});
        }
        for(size_t i = 0; i < pos.size(); ++i) {
            V3 n = normalize(nrm[i]);
            size_t j = 12*(first+i);
            v[j+3]=n.x; v[j+4]=n.y; v[j+5]=n.z;
        }
    }

    if (includeClasts)
        for (const auto& clast:w.clasts) appendRockClast(w,clast,clast.center,v,idx);

    // Loose pebbles share the ray and contact mesh. The individual
    // stones are below the hydraulic grid's obstacle scale.
    const size_t indexStart=idx.size();
    if(gravel) {
        gravel->base=uint32_t(v.size()/12);
        if(!gravel->pieces.empty()) {
            v.insert(v.end(),gravel->vertices.begin(),gravel->vertices.end());
            for(auto& piece:gravel->pieces) {
                piece.baked=piece.offset=w.heightAt(piece.x,piece.z)-piece.bed;
                for(uint32_t k=0;k<piece.count;++k)
                    v[12*(gravel->base+piece.first+k)+1]+=piece.offset;
            }
            for(auto vertex:gravel->indices) idx.push_back(gravel->base+vertex);
            return;
        }
    }
    if(!w.rocks.empty() && !w.boulders.empty()){
        const IcoCache& ico0 = getIco(0);
        const IcoCache& ico1 = getIco(1);
        auto rnd=[&](uint32_t seed, uint32_t k){ return hashF(seed, k); };
        int placed = 0;
        for(uint32_t k = 0; k < 4200 && placed < 680; k++){
            uint32_t seed = 0x9E3779B9u * (k + 17u) + 0x51ED270Bu + w.variation();
            float x = -78.0f + 156.0f * rnd(seed, 1u);
            float sh = w.shoreZ(x);
            float sOff = -5.0f + 31.0f * std::pow(rnd(seed, 2u), 1.25f);
            float z = sh + sOff;
            float h = w.heightAt(x, z);
            if(h < -0.12f || h > 2.6f) continue;
            if(w.slope(x, z) > 0.36f) continue;
            // patchy density + boulder fringes
            float patch = 0.5f + 0.5f * std::sin(x * 0.19f + 1.3f) * std::sin(z * 0.23f - 0.7f);
            // wrack / coarse-lag lines near the swash limit and berm base
            float wrackA = std::exp(-((sOff - 1.8f) * (sOff - 1.8f)) / 2.6f);
            float wrackB = std::exp(-((sOff - 8.5f) * (sOff - 8.5f)) / 5.5f);
            float band = std::max(wrackA, 0.65f * wrackB);
            int nearId = -1;
            float nearD = 1e9f;
            for(size_t ri2 = 0; ri2 < w.rocks.size(); ri2++){
                const RockRec& R = w.rocks[ri2];
                float cx = R.centerRad.x, cz = R.centerRad.z;
                float rx = std::max(0.6f, R.radiiRot.x), rz = std::max(0.6f, R.radiiRot.z);
                float ddx = (x - cx) / rx, ddz = (z - cz) / rz;
                float dn = std::sqrt(ddx * ddx + ddz * ddz);
                float absd = std::abs(dn - 1.0f);
                if(dn < 0.35f) { nearD = -1.0f; break; } // inside the boulder footprint
                if(absd < nearD){ nearD = absd; nearId = (int)ri2; }
            }
            if(nearD < 0.0f) continue;
            bool fringe = nearD < 0.85f;
            if(!fringe && rnd(seed, 3u) > 0.20f + 0.38f * patch + 0.62f * band) continue;
            float rr = rnd(seed, 4u);
            float baseR = (rr < 0.58f) ? (0.014f + 0.024f * rnd(seed, 5u))
                        : (rr < 0.88f) ? (0.038f + 0.032f * rnd(seed, 5u))
                        : (rr < 0.97f) ? (0.070f + 0.035f * rnd(seed, 5u))
                        : (0.105f + 0.035f * rnd(seed, 5u));
            if(fringe) baseR *= 1.18f;
            if(wrackA > 0.45f) baseR *= 1.12f;
            float rx = baseR * (0.85f + 0.50f * rnd(seed, 6u));
            float rz = baseR * (0.72f + 0.42f * rnd(seed, 7u));
            float ry = baseR * (0.48f + 0.26f * rnd(seed, 8u));
            float yaw = (rnd(seed, 9u) - 0.5f) * 6.2831853f;
            float cyw = std::cos(yaw), syw = std::sin(yaw);
            V3 nrmW = w.normalAt(x, z);
            // partially buried in the sand slope
            V3 center{ x + nrmW.x * ry * 0.25f, h + ry * (0.30f + 0.30f * rnd(seed, 10u)), z + nrmW.z * ry * 0.25f };
            int subdiv = (baseR > 0.044f) ? 1 : 0;
            const IcoCache& ico = (subdiv == 1) ? ico1 : ico0;
            float ph[4] = { rnd(seed, 11u) * 6.2831853f, rnd(seed, 12u) * 6.2831853f,
                            rnd(seed, 13u) * 6.2831853f, rnd(seed, 14u) * 6.2831853f };
            int rid = (nearId >= 0) ? nearId : int(rnd(seed,16u) * w.rocks.size());
            rid = std::min(rid,int(w.rocks.size())-1);
            auto radii = w.rocks[rid].radiiRot;
            V3 origin{rnd(seed,17u)-0.5f,rnd(seed,18u)-0.5f,rnd(seed,19u)-0.5f};
            std::vector<V3> pos(ico.verts.size()), lq(ico.verts.size());
            for(size_t vi = 0; vi < ico.verts.size(); vi++){
                V3 d = ico.verts[vi];
                float lump = 1.0f + 0.13f * std::sin(d.x * 3.1f + ph[0]) + 0.10f * std::sin(d.y * 4.3f + ph[1])
                                  + 0.09f * std::sin(d.z * 3.7f + ph[2]) + 0.07f * std::sin((d.x + d.z) * 5.1f + ph[3]);
                V3 q{ d.x * rx * lump, d.y * ry * lump, d.z * rz * lump };
                lq[vi] = origin+V3{q.x/radii.x,q.y/radii.y,q.z/radii.z};
                V3 rp{ q.x * cyw + q.z * syw, q.y, -q.x * syw + q.z * cyw };
                pos[vi] = center + rp;
            }
            std::vector<V3> vnrm(pos.size(), V3{0,0,0});
            for(size_t fi = 0; fi < ico.faces.size(); fi += 3){
                uint32_t a = ico.faces[fi], b = ico.faces[fi+1], c = ico.faces[fi+2];
                V3 fn = cross(pos[b] - pos[a], pos[c] - pos[a]);
                vnrm[a] += fn; vnrm[b] += fn; vnrm[c] += fn;
            }
            float aoV = 0.82f + 0.18f * rnd(seed, 15u);
            uint32_t first = uint32_t(v.size()/12);
            if(gravel) gravel->pieces.push_back({first-gravel->base,uint32_t(pos.size()),x,z,h});
            for(size_t i=0; i<pos.size(); ++i) {
                V3 p=pos[i], n=normalize(vnrm[i]), q=lq[i];
                v.insert(v.end(),{p.x,p.y,p.z, n.x,n.y,n.z, q.x,q.y,q.z, aoV,float(rid),-1.f});
            }
            for (uint32_t i:ico.faces) idx.push_back(first+i);
            placed++;
        }
    }
    if(gravel) {
        gravel->vertices.assign(v.begin()+gravel->base*12,v.end());
        gravel->indices.assign(idx.begin()+indexStart,idx.end());
        for(auto& id:gravel->indices) id-=gravel->base;
    }
}

void buildMaterialTexture(const World& w, std::vector<uint8_t>& out,const RockRec* patch){
    if(!patch) return buildMaterialPatch(w,out,0,0,-1);
    buildMaterialPatch(w,out,patch->centerRad.x,patch->centerRad.z,
                       1.6f*std::max(patch->radiiRot.x,patch->radiiRot.z));
}

void buildMaterialPatch(const World& w,std::vector<uint8_t>& out,float x,float z,float reach){
    int i0=0,j0=0,i1=SHORE_NX,j1=SHORE_NZ;
    if(reach>=0 && out.size()==size_t(SHORE_NX)*SHORE_NZ*4){
        int n=int(std::ceil(reach/SHORE_CELL))+1;
        int ix=int((x-SHORE_X0)/SHORE_CELL);
        int iz=int((z-SHORE_Z0)/SHORE_CELL);
        i0=std::max(0,ix-n); i1=std::min(i1,ix+n+1);
        j0=std::max(0,iz-n); j1=std::min(j1,iz+n+1);
    } else out.assign(size_t(SHORE_NX)*SHORE_NZ*4,0);
    // Material packing and coastline samples are independent of the row.
    // Keep the same packed values in full and regional bakes.
    uint8_t palette[32][4];
    for (int matId=0; matId<32; ++matId) {
        const MaterialRec& m=w.materialRec(matId);
        palette[matId][0]=uint8_t(matId);
        palette[matId][1]=uint8_t(matFlags(m));
        palette[matId][2]=uint8_t(std::lround(encodeD50Class(m.p[1].y)));
        float mann=clampf(m.p[1].z/0.025f,0.f,2.5f);
        palette[matId][3]=uint8_t(std::lround(mann/2.5f*255.f));
    }
    float shoreline[SHORE_NX];
    for (int i=i0; i<i1; ++i) shoreline[i]=w.shoreZ(SHORE_X0+(float(i)+0.5f)*SHORE_CELL);
    struct Candidate {
        const RockRec* r;
        float dz, reach, cyaw, syaw;
    };
    std::vector<Candidate> row;
    row.reserve(w.rocks.size());
    for(int j = j0; j < j1; j++){
        float z = SHORE_Z0 + ((float)j + 0.5f) * SHORE_CELL;
        row.clear();
        for (const auto& r:w.rocks) {
            float dz=z-r.centerRad.z, reach=1.6f*std::max(r.radiiRot.x,r.radiiRot.z);
            if (std::fabs(dz)<=reach)
                row.push_back({&r,dz,reach,std::cos(r.radiiRot.w),std::sin(r.radiiRot.w)});
        }
        for(int i = i0; i < i1; i++){
            float x = SHORE_X0 + ((float)i + 0.5f) * SHORE_CELL;
            uint8_t* px = &out[((size_t)j * SHORE_NX + i) * 4];
            float h = w.heightAt(x, z);
            int rockMaterial=-1;
            float rockTop=h+0.003f;
            bool fringe=false;
            for (const auto& b:row) {
                const auto& r=*b.r;
                float dx=x-r.centerRad.x;
                if (std::fabs(dx)>b.reach) continue;
                float qx=(dx*b.cyaw-b.dz*b.syaw)/r.radiiRot.x;
                float qz=(dx*b.syaw+b.dz*b.cyaw)/r.radiiRot.z;
                float radius2=qx*qx+qz*qz;
                if (radius2>1.4f*1.4f) continue;
                fringe |= radius2 < 1.32f*1.32f;
                float top=rockTopAtWorld(r,x,z);
                if (top>rockTop) { rockTop=top; rockMaterial=int(r.ident.y); }
            }
            if (rockMaterial>=0 && rockMaterial<32) {
                std::memcpy(px,palette[rockMaterial],4);
                px[1]|=MF_ROCK|MF_OBSTACLE;
                continue;
            }
            // Coarse lag fringes boulders and the steeper submerged shelf.
            // Most sand cells need neither a slope nor a patch evaluation.
            // Keep material variation fixed on the planet when the local
            // terrain origin moves. Rock and elevation queries remain local.
            const bool globe=w.surfaceMode();
            const auto& site=w.site;
            const float chartX=globe ? site.offset.z+site.basis.x*x+site.basis.y*z :
                               w.isPlanet ? float(w.planetSector*double(World::sectorWidth)+x) : x;
            const float chartZ=globe ? site.offset.w+site.basis.z*x+site.basis.w*z : z;
            int matId=MAT_SAND;
            if (fringe) matId=MAT_GRAVEL;
            else if (h<-0.4f && h>-4.5f && w.slope(x,z)>0.17f) {
                float patch=0.5f+0.5f*std::sin(chartX*0.071f+chartZ*0.053f+1.7f)*std::sin(chartX*0.113f-chartZ*0.087f);
                if (patch>0.35f) matId=MAT_GRAVEL;
            } else if (h>0.6f) {
                float slope=w.slope(x,z), s=z-shoreline[i];
                if (slope>0.26f || (slope>0.17f && h>3.5f) ||
                    (h>1.4f && s>16.f && slope>0.12f && (chartX<-34.f || chartX>42.f)))
                    matId=MAT_CLIFF;
                else if (h>1.2f && s>20.f) matId=MAT_DUNE_SAND;
                // A graded alluvial bank can exceed the dry upland rock
                // threshold. Retain boulders, steep cuts and marine beds.
                if(matId==MAT_CLIFF && slope<.25f && w.rivers()){
                    auto r=w.rivers()->sample(x,z);
                    if(r.cell>=0 && r.oceanBlend<.15 && r.bankM>=-2 && r.bankM<=4 &&
                       std::abs(h-r.stageM)<.50) matId=MAT_SAND;
                }
            }
            std::memcpy(px,palette[matId],4);
        }
    }
}

} // namespace tl
