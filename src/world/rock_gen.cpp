// Deterministic multi-phase rock aggregate generator + canonical material table/texture.
// Single solid representation (radial fracture-clipped SDF + internal cavities) drives:
//   - the visual ico mesh (48 B vertex: pos, nrm, localQ, AO, rockId, flags)
//   - the swash obstacle elevation (vertical column top of the same solid)
//   - mass / bulk density / porosity / acoustic material records
//   - matTex per-cell lithology + flags used by solver/shore_step/terrain/audio
#include "world/world.h"
#include <cmath>
#include <algorithm>
#include <cstring>
#include <map>

namespace tl {
namespace {

inline uint32_t fullHash(uint32_t h){
    h ^= h >> 16; h *= 0x7feb352du; h ^= h >> 15; h *= 0x846ca68bu; h ^= h >> 16;
    return h;
}
float hashF(uint32_t seed, uint32_t k){
    uint32_t h = seed * 747796405u + k * 2891336453u + 12345u;
    return (float)(fullHash(h) & 0xFFFFFFu) / 16777216.0f;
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

void buildRockSpecs(World& w){
    w.rocks.clear();
    w.clasts.clear();
    if(w.materials.empty()) buildMaterialTable(w.materials);
    for(size_t bi = 0; bi < w.boulders.size() && w.rocks.size() < 64; bi++){
        const Boulder& b = w.boulders[bi];
        RockRec r{};
        uint32_t seed = b.seed;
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
            float radCenter = 0.12f + 0.20f * hashF(seed, 640u + k);
            float cr = 0.10f + 0.14f * hashF(seed, 660u + k);
            float ce = std::cos(el);
            return mk4(ce * std::cos(az) * radCenter, std::sin(el) * radCenter * 0.8f,
                       ce * std::sin(az) * radCenter, cr);
        };
        r.cavity = cavityFor(0u);
        r.cavity2 = cavityFor(1u);
        if(hashF(seed, 680u) < 0.35f) r.cavity2.w = 0.0f;
        {
            const int N = 20;
            int solidCount = 0;
            for(int kz = 0; kz < N; kz++) for(int ky = 0; ky < N; ky++) for(int kx = 0; kx < N; kx++){
                V3 q{ -1.5f + 3.0f * ((float)kx + 0.5f) / N,
                      -1.5f + 3.0f * ((float)ky + 0.5f) / N,
                      -1.5f + 3.0f * ((float)kz + 0.5f) / N };
                if(rockSolidLocal(r, q)) solidCount++;
            }
            float frac = (float)solidCount / (float)(N * N * N);
            float vol = frac * (3.0f * b.rx) * (3.0f * b.ry) * (3.0f * b.rz);
            r.mass.x = vol;
            r.mass.y = vol * rhoBulk;
        }
        r.pad[0] = mk4(base, center.y + b.ry, 0.0f, 0.0f);
        w.rocks.push_back(r);
    }
}

static float uncutRadius(const RockRec& r, V3 d){
    uint32_t seed = (uint32_t)std::lround(r.ident.x);
    V3 off{ seed * 0.137f, seed * 0.271f, seed * 0.071f };
    float n1 = fbm3(d.x*1.45f + off.x, d.y*1.45f + off.y, d.z*1.45f + off.z, 4, seed);
    float n2 = fbm3(d.x*3.7f - off.x, d.y*3.7f - off.y, d.z*3.7f - off.z, 3, seed + 7);
    float n3 = fbm3(d.x*9.0f + off.z, d.y*9.0f + off.x, d.z*9.0f + off.y, 2, seed + 13);
    float rr = 1.0f + 0.40f * (n1 - 0.5f) + 0.15f * (n2 - 0.5f);
    float ridge = 1.0f - std::fabs(2.0f * n2 - 1.0f);
    rr += 0.095f * (ridge - 0.30f);
    float freq = std::max(r.strata.z, 1.0f);
    float sy2 = d.y * freq + 0.38f * (n1 - 0.5f) + 0.18f * (d.x * r.strata.x + d.z * r.strata.y);
    float terr = sy2 - std::floor(sy2);
    rr += 0.060f * (terr - 0.5f) + 0.035f * (std::floor(sy2) / freq - d.y);
    for(int k = 0; k < 5; k++){
        V3 n{ r.joints[k].x, r.joints[k].y, r.joints[k].z };
        float dn = d.x*n.x + d.y*n.y + d.z*n.z;
        if(dn > 0.08f) rr = std::min(rr, r.joints[k].w / dn);
    }
    rr += 0.022f * (n3 - 0.5f);
    if(d.y < -0.42f) rr *= 1.0f - 0.42f * (-d.y - 0.42f);
    return rr;
}

namespace {
V3 xyz(F4 p) { return {p.x,p.y,p.z}; }

// Each strike takes a paraboloidal chip out of the radial surface. The
// footprint is measured on the unit sphere, independent of mesh subdivision.
float cutDepth(F4 cut, V3 d) {
    const float width=1.65f*cut.w;
    V3 v=xyz(cut)-d;
    return cut.w*std::max(0.f, 1.f-dot(v,v)/(width*width));
}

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
    float chipVolume(float lo,float hi,int& vents) const {
        auto integral=[&](float x,float y) {
            x=std::max(x,lo); y=std::min(y,hi);
            return std::max(0.f,(y*y*y-x*x*x)/3.f);
        };
        float volume=integral(lo,hi);
        for(int i=0;i<2;++i) {
            const float air=integral(span[i].x,span[i].y);
            if(air>0) vents|=1<<i;
            volume-=air;
        }
        return std::max(0.f,volume+integral(std::max(span[0].x,span[1].x),std::min(span[0].y,span[1].y)));
    }
};

float damagedRadius(const RockRec& r,V3 d,float radius) {
    for(int i=1;i<=int(r.pad[0].z);++i) radius-=cutDepth(r.pad[i],d);
    return std::max(0.035f,radius);
}
} // namespace

float rockSurfaceRadius(const RockRec& r,V3 d) {
    float radius=uncutRadius(r,d);
    if(!r.pad[0].z) return radius;
    return Pockets(r,d).exposed(damagedRadius(r,d,radius));
}

FractureResult fractureRock(World& w,uint32_t id,V3 point,float joules) {
    if(id>=w.rocks.size() || !(joules>=1 && joules<=1000)) return {};
    RockRec& r=w.rocks[id];
    if(r.pad[0].z>=15 || !(r.mass.x>0 && r.mass.z>0)) return {};
    const auto a=r.radiiRot;
    const float c=std::cos(a.w), s=std::sin(a.w);
    const V3 offset=point-xyz(r.centerRad);
    V3 q{(c*offset.x-s*offset.z)/a.x, offset.y/a.y, (s*offset.x+c*offset.z)/a.z};
    float distance=length(q);
    if(!(distance>=0.035f && distance<1.65f)) return {};
    V3 axis=q/distance;
    if(std::fabs(rockSurfaceRadius(r,axis)-distance)>0.20f) return {};

    // Approximate cutting work by cohesive stress times inelastic strain
    // times removed volume. Pre-existing joint faces lower the resistance.
    float gap=1;
    for(F4 j:r.joints) gap=std::min(gap,std::fabs(dot(q,xyz(j))-j.w));
    float resistance=w.materialRec(int(r.ident.y)).p[1].w*0.009f*(0.55f+0.45f*smoothstep(0,0.12f,gap));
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
    float volume=0;
    for(int k=0;k<samples;++k) {
        float z=1-cap*(k+0.5f)/samples, angle=k*2.39996323f;
        V3 d=axis*z+(u*std::cos(angle)+v*std::sin(angle))*std::sqrt(1-z*z);
        float before=damagedRadius(r,d,uncutRadius(r,d));
        float after=std::max(0.035f,before-cutDepth(cut,d));
        volume+=Pockets(r,d).chipVolume(after,before,vents);
    }
    volume=std::min(r.mass.x,volume*TAU*cap*scale/samples);
    if(!(volume>1e-8f)) return {};
    FractureResult result;
    float remaining=r.mass.x-volume;
    result.massKg=r.mass.y-remaining*r.mass.z;
    if(!(result.massKg>0)) return {};
    r.mass.x=remaining;
    r.mass.y=remaining*r.mass.z;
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
    constexpr int pieces=5;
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
        w.clasts.push_back({p,size,result.massKg*fraction,id});
    }
    return result;
}

bool rockSolidLocal(const RockRec& r, V3 q){
    float len = std::sqrt(q.x*q.x + q.y*q.y + q.z*q.z);
    if(len >= 1e-5f && len > rockSurfaceRadius(r, q/len)) return false;
    auto insideCavity = [&](const F4& c)->bool{
        if(c.w <= 0.001f) return false;
        float dx = q.x - c.x, dy = q.y - c.y, dz = q.z - c.z;
        return (dx*dx + dy*dy + dz*dz) < c.w * c.w;
    };
    if(insideCavity(r.cavity)) return false;
    if(insideCavity(r.cavity2)) return false;
    return true;
}

float rockTopAtWorld(const RockRec& r, float wx, float wz){
    float cx = r.centerRad.x, cy = r.centerRad.y, cz = r.centerRad.z;
    float rx = r.radiiRot.x, ry = r.radiiRot.y, rz = r.radiiRot.z, rot = r.radiiRot.w;
    float dx = wx - cx, dz = wz - cz;
    float cyaw = std::cos(rot), syaw = std::sin(rot);
    float lx = dx * cyaw - dz * syaw;
    float lz = dx * syaw + dz * cyaw;
    float qx = lx / rx, qz = lz / rz;
    if(std::fabs(qx) > 1.55f || std::fabs(qz) > 1.55f) return -1.0e30f;
    const float qyTop = 1.50f, qyBottom = -0.90f;
    const int N = 56;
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

void generateRockMeshData(const World& w, std::vector<float>& v, std::vector<uint32_t>& idx){
    v.clear(); idx.clear();
    for(size_t ri = 0; ri < w.boulders.size() && ri < w.rocks.size(); ri++){
        const Boulder& b = w.boulders[ri];
        const RockRec& R = w.rocks[ri];
        const IcoCache& ico = getIco(R.pad[0].z ? std::max(4,b.subdiv) : b.subdiv);
        V3 center{ R.centerRad.x, R.centerRad.y, R.centerRad.z };
        std::vector<V3> pos(ico.verts.size());
        std::vector<V3> lq(ico.verts.size());
        for(size_t i = 0; i < ico.verts.size(); i++){
            V3 d = ico.verts[i];
            float rr = rockSurfaceRadius(R, d);
            V3 q{ d.x * rr, d.y * rr, d.z * rr };
            lq[i] = q;
            V3 lp{ q.x * b.rx, q.y * b.ry, q.z * b.rz };
            float cy = std::cos(b.rot), sy = std::sin(b.rot);
            V3 rp{ lp.x * cy + lp.z * sy, lp.y, -lp.x * sy + lp.z * cy };
            pos[i] = center + rp;
        }
        std::vector<V3> nrm(pos.size(), V3{0,0,0});
        for(size_t i = 0; i < ico.faces.size(); i += 3){
            uint32_t a = ico.faces[i], c = ico.faces[i+1], d = ico.faces[i+2];
            V3 fn = cross(pos[c] - pos[a], pos[d] - pos[a]);
            nrm[a] += fn; nrm[c] += fn; nrm[d] += fn;
        }
        for(size_t i = 0; i < pos.size(); i++) nrm[i] = normalize(nrm[i]);

        std::vector<float> ao(pos.size(), 1.0f);
        std::vector<float> flags(pos.size(), 0.0f);
        for(size_t i = 0; i < pos.size(); i++){
            V3 q = lq[i];
            // Samples farther along this same radius are always in air.
            // Use the chip depth for concavity darkening instead.
            float occ=0;
            for(int k=1;k<=int(R.pad[0].z);++k)
                occ+=cutDepth(R.pad[k],ico.verts[i]);
            float planeMin = 10.0f;
            float fresh = occ>0 ? 1.f : 0.f;
            for(int k = 0; k < 5; k++){
                float sd = q.x*R.joints[k].x + q.y*R.joints[k].y + q.z*R.joints[k].z - R.joints[k].w;
                float a = std::fabs(sd);
                planeMin = std::min(planeMin, a);
                if(a < 0.018f) fresh = 1.0f;
            }
            auto cavDist = [&](const F4& c){
                if(c.w <= 0.001f) return 10.0f;
                float dx = q.x - c.x, dy = q.y - c.y, dz = q.z - c.z;
                return std::fabs(std::sqrt(dx*dx + dy*dy + dz*dz) - c.w);
            };
            float cavMin = std::min(cavDist(R.cavity), cavDist(R.cavity2));
            float aoV = 1.0f - 0.55f * std::min(occ, 1.0f);
            aoV *= 0.72f + 0.28f * clampf(planeMin / 0.08f, 0.0f, 1.0f);
            aoV *= 0.58f + 0.42f * clampf(cavMin / 0.22f, 0.0f, 1.0f);
            ao[i] = clampf(aoV, 0.25f, 1.0f);
            flags[i] = fresh;
        }

        uint32_t base = (uint32_t)(v.size() / 12);
        for(size_t i = 0; i < ico.faces.size(); i += 3){
            uint32_t tri[3] = { ico.faces[i], ico.faces[i+1], ico.faces[i+2] };
            V3 fn = normalize(cross(pos[tri[1]] - pos[tri[0]], pos[tri[2]] - pos[tri[0]]));
            for(int t = 0; t < 3; t++){
                uint32_t vi = tri[t];
                V3 nn = normalize(fn * 0.72f + nrm[vi] * 0.28f);
                v.push_back(pos[vi].x); v.push_back(pos[vi].y); v.push_back(pos[vi].z);
                v.push_back(nn.x); v.push_back(nn.y); v.push_back(nn.z);
                v.push_back(lq[vi].x); v.push_back(lq[vi].y); v.push_back(lq[vi].z);
                v.push_back(ao[vi]);
                v.push_back((float)ri);
                v.push_back(flags[vi]);
                idx.push_back(base + (uint32_t)t);
            }
            base += 3;
        }
    }

    // Fragments use their parent's material. Negative flags identify loose
    // stones to the ray picker and saturate to zero in the rock shader.
    const auto& fragment=getIco(0);
    for(const RockClast& clast:w.clasts) {
        auto position=[&](V3 d) {
            return clast.center+vmul(d,{1.25f,0.72f,1.11f})*clast.radius;
        };
        for(size_t i=0;i<fragment.faces.size();i+=3) {
            auto q=[&](int k){return fragment.verts[fragment.faces[i+k]];};
            V3 n=normalize(cross(position(q(1))-position(q(0)),position(q(2))-position(q(0))));
            for(int k=0;k<3;++k) {
                V3 d=q(k),p=position(d);
                idx.push_back(uint32_t(v.size()/12));
                v.insert(v.end(),{p.x,p.y,p.z,n.x,n.y,n.z,d.x,d.y,d.z,0.9f,float(clast.parent),-1.f});
            }
        }
    }

    // ---- loose pebbles / gravel scatter on the beach and around boulders (visual only; not swash obstacles) ----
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
                float cx = R.centerRad.x, cy = R.centerRad.y, cz = R.centerRad.z;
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
            std::vector<V3> pos(ico.verts.size()), lq(ico.verts.size());
            for(size_t vi = 0; vi < ico.verts.size(); vi++){
                V3 d = ico.verts[vi];
                float lump = 1.0f + 0.13f * std::sin(d.x * 3.1f + ph[0]) + 0.10f * std::sin(d.y * 4.3f + ph[1])
                                  + 0.09f * std::sin(d.z * 3.7f + ph[2]) + 0.07f * std::sin((d.x + d.z) * 5.1f + ph[3]);
                V3 q{ d.x * rx * lump, d.y * ry * lump, d.z * rz * lump };
                lq[vi] = V3{ d.x * 0.55f, d.y * 0.55f, d.z * 0.55f };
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
            int rid = (nearId >= 0) ? nearId : ((int)(rnd(seed, 16u) * 1000.0f) % (int)w.rocks.size());
            if(rid >= (int)w.rocks.size()) rid = (int)w.rocks.size() - 1;
            float base = (float)(v.size() / 12);
            for(size_t fi = 0; fi < ico.faces.size(); fi += 3){
                uint32_t tri[3] = { ico.faces[fi], ico.faces[fi+1], ico.faces[fi+2] };
                V3 fn = normalize(cross(pos[tri[1]] - pos[tri[0]], pos[tri[2]] - pos[tri[0]]));
                for(int t = 0; t < 3; t++){
                    uint32_t vi = tri[t];
                    V3 nn = normalize(fn * 0.82f + normalize(vnrm[vi]) * 0.18f);
                    v.push_back(pos[vi].x); v.push_back(pos[vi].y); v.push_back(pos[vi].z);
                    v.push_back(nn.x); v.push_back(nn.y); v.push_back(nn.z);
                    v.push_back(lq[vi].x); v.push_back(lq[vi].y); v.push_back(lq[vi].z);
                    v.push_back(aoV);
                    v.push_back((float)rid);
                    v.push_back(-1.0f); // gravel cannot receive a boulder strike
                    idx.push_back((uint32_t)base + (uint32_t)t);
                }
                base += 3.0f;
            }
            placed++;
        }
    }
}

void buildMaterialTexture(const World& w, std::vector<uint8_t>& out,const RockRec* patch){
    int i0=0,j0=0,i1=SHORE_NX,j1=SHORE_NZ;
    if(patch && out.size()==size_t(SHORE_NX)*SHORE_NZ*4){
        float reach=1.6f*std::max(patch->radiiRot.x,patch->radiiRot.z);
        int n=int(std::ceil(reach/SHORE_CELL))+1;
        int ix=int((patch->centerRad.x-SHORE_X0)/SHORE_CELL);
        int iz=int((patch->centerRad.z-SHORE_Z0)/SHORE_CELL);
        i0=std::max(0,ix-n); i1=std::min(i1,ix+n+1);
        j0=std::max(0,iz-n); j1=std::min(j1,iz+n+1);
    } else out.assign(size_t(SHORE_NX)*SHORE_NZ*4,0);
    auto encodeMat = [&](int matId, uint32_t flagsExtra, uint8_t* px){
        const MaterialRec& M = w.materialRec(matId);
        float d50 = M.p[1].y;
        float mann = M.p[1].z;
        uint32_t flags = matFlags(M) | flagsExtra;
        float nMul = clampf(mann / 0.025f, 0.0f, 2.5f);
        px[0] = (uint8_t)std::min(255, std::max(0, matId));
        px[1] = (uint8_t)std::min(255, std::max(0, (int)flags));
        px[2] = (uint8_t)std::lround(encodeD50Class(d50));
        px[3] = (uint8_t)std::lround(nMul / 2.5f * 255.0f);
    };
    for(int j = j0; j < j1; j++){
        float z = SHORE_Z0 + ((float)j + 0.5f) * SHORE_CELL;
        for(int i = i0; i < i1; i++){
            float x = SHORE_X0 + ((float)i + 0.5f) * SHORE_CELL;
            uint8_t* px = &out[((size_t)j * SHORE_NX + i) * 4];
            float h = w.heightAt(x, z);
            int rockIdx = -1;
            float rockTop = -1.0e30f;
            float nearRock = 1.0e9f;
            for(size_t ri = 0; ri < w.rocks.size(); ri++){
                const RockRec& r = w.rocks[ri];
                float dx = x - r.centerRad.x, dz = z - r.centerRad.z;
                float rx = r.radiiRot.x, rz = r.radiiRot.z;
                float bx = std::fabs(dx) / (rx * 1.6f), bz = std::fabs(dz) / (rz * 1.6f);
                if(bx > 1.0f || bz > 1.0f) continue;
                float dNorm = std::sqrt(dx*dx/(rx*rx) + dz*dz/(rz*rz));
                nearRock = std::min(nearRock, dNorm);
                float top = rockTopAtWorld(r, x, z);
                if(top > rockTop){ rockTop = top; rockIdx = (int)ri; }
            }
            if(rockIdx >= 0 && rockTop > h + 0.003f){
                const RockRec& r = w.rocks[(size_t)rockIdx];
                int matId = (int)std::lround(r.ident.y);
                encodeMat(matId, MF_ROCK | MF_OBSTACLE, px);
                continue;
            }
            float slope = w.slope(x, z);
            float s = z - w.shoreZ(x);
            int matId = MAT_SAND;
            uint32_t extra = 0;
            // Coarse lag (cobbles/gravel) fringes boulders and the steeper submerged shelf;
            // the open seabed and beach face stay mobile sand so Exner transport is active.
            float lagPatch = 0.5f + 0.5f * std::sin(x * 0.071f + z * 0.053f + 1.7f) * std::sin(x * 0.113f - z * 0.087f);
            if(nearRock < 1.32f || (h < -0.4f && h > -4.5f && slope > 0.17f && lagPatch > 0.35f)){
                matId = MAT_GRAVEL;
            } else if((slope > 0.26f && h > 0.6f) || (slope > 0.17f && h > 3.5f) ||
                      (h > 1.4f && s > 16.0f && slope > 0.12f && (x < -34.0f || x > 42.0f))){
                matId = MAT_CLIFF;
                extra = MF_CLIFF;
            } else if(h > 1.2f && s > 20.0f){
                matId = MAT_DUNE_SAND;
            }
            encodeMat(matId, extra, px);
        }
    }
}

} // namespace tl
