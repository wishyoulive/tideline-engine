// Tideline Engine — shared shader math, noise, sky mapping, ocean & shore functions.
// All patterns are procedural: no textures from disk anywhere.
#include "surface.slang"

static const float PI = 3.14159265358979;
static const float TAU = 6.28318530717959;
static const float GRAV = 9.81;
float gravAccel() { return (u.p12.w > 0.1 && u.p12.w < 1e5) ? u.p12.w : 9.81; }

// Must match src/render/renderer.cpp (Ubo builder) exactly. All members are float4.
struct FrameUB {
    float4 clipR0;
    float4 clipR1;
    float4 clipR2;
    float4 clipR3;
    float4 camPosTime;   // xyz = camera world pos, w = time
    float4 camRight;     // xyz = right, w = tanHalfFovY
    float4 camUp;        // xyz = up, w = aspect
    float4 camFwd;       // xyz = forward, w = passMode
    float4 sunDir;       // xyz = direction toward sun, w = sun intensity
    float4 sunColor;     // rgb = sun color, w = unused
    float4 sunVP_R0;
    float4 sunVP_R1;
    float4 sunVP_R2;
    float4 sunVP_R3;
    float4 p0;           // x=width, y=height, z=1/width, w=1/height
    float4 p1;           // x=time, y=dt, z=seaLevel, w=windSpeed
    float4 p2;           // x=swell, y=choppiness, z=foamAmount, w=roughness
    float4 p3;           // x=wetness, y=rippleScale, z=skyHaze, w=cloudCover
    float4 p4;           // x=exposure, y=bloom, z=grain, w=vignette
    float4 p5;           // x=passMode, y=time, z=shore.capillary [m], w=shadowStrength
    float4 p6;           // x=near, y=far, z=?, w=?
    float4 p7;           // x=shadowBias, y=shadowTexel, z=?, w=?
    float4 p8;           // x=particles.dust, y=particles.spray, z=?, w=?
    float4 p9;           // x=sunEl, y=sunAz, z=mirrorY, w=?
    float4 p10;          // xyz=player feet world pos, w=player speed m/s
    float4 p11;          // xyz=player velocity, w=footstep impulse 0..1
    float4 p12;          // x,y=wind direction xz, z=shore.canonical flag (0/1), w=gravity
};

struct Particle {
    float4 posSize;      // xyz = world pos, w = world size (m)
    float4 velType;      // xyz = velocity, w = type (0 dust, 1 sand grain, 2 spray)
};

[[vk::binding(0, 0)]] ConstantBuffer<FrameUB> u;

// ---------------------------------------------------------------- noise
uint hashU(uint x) { x ^= x >> 16; x *= 0x7feb352dU; x ^= x >> 15; x *= 0x846ca68bU; x ^= x >> 16; return x; }
float hashUf(uint x) { return float(hashU(x) & 0xFFFFFFu) * (1.0 / 16777216.0); }
float hash21(float2 p, uint seed) {
    uint h = hashU(uint(int(floor(p.x))) * 0x9E3779B1u ^ uint(int(floor(p.y))) * 0x85EBCA77u ^ seed * 0xC2B2AE3Du);
    return float(h & 0xFFFFFFu) * (1.0 / 16777216.0);
}
float hash31(float3 p, uint seed) {
    uint h = hashU(uint(int(floor(p.x))) * 0x9E3779B1u ^ uint(int(floor(p.y))) * 0x85EBCA77u ^ uint(int(floor(p.z))) * 0xC2B2AE3Du ^ seed * 0x27D4EB2Fu);
    return float(h & 0xFFFFFFu) * (1.0 / 16777216.0);
}
float hash11(float n, uint seed) {
    uint h = hashU(uint(int(floor(n))) * 0x9E3779B1u ^ seed * 0x27D4EB2Fu);
    return float(h & 0xFFFFFFu) * (1.0 / 16777216.0);
}
float vnoise2(float2 p, uint seed) {
    float2 ip = floor(p); float2 f = p - ip;
    float2 w = f * f * (3.0 - 2.0 * f);
    float a = hash21(ip, seed);
    float b = hash21(ip + float2(1, 0), seed);
    float c = hash21(ip + float2(0, 1), seed);
    float d = hash21(ip + float2(1, 1), seed);
    return lerp(lerp(a, b, w.x), lerp(c, d, w.x), w.y);
}
float vnoise3(float3 p, uint seed) {
    float3 ip = floor(p); float3 f = p - ip;
    float3 w = f * f * (3.0 - 2.0 * f);
    float n000 = hash31(ip + float3(0,0,0), seed), n100 = hash31(ip + float3(1,0,0), seed);
    float n010 = hash31(ip + float3(0,1,0), seed), n110 = hash31(ip + float3(1,1,0), seed);
    float n001 = hash31(ip + float3(0,0,1), seed), n101 = hash31(ip + float3(1,0,1), seed);
    float n011 = hash31(ip + float3(0,1,1), seed), n111 = hash31(ip + float3(1,1,1), seed);
    float x00 = lerp(n000, n100, w.x), x10 = lerp(n010, n110, w.x);
    float x01 = lerp(n001, n101, w.x), x11 = lerp(n011, n111, w.x);
    return lerp(lerp(x00, x10, w.y), lerp(x01, x11, w.y), w.z);
}
float fbm2(float2 p, int oct, uint seed) {
    float a = 0.5; float s = 0.0; float n = 0.0;
    for (int i = 0; i < oct; i++) {
        s += a * vnoise2(p, seed + uint(i) * 101u); n += a;
        p = p * 2.03 + float2(13.7, -7.3); a *= 0.5;
    }
    return s / max(n, 1e-5);
}
float fbm2s(float2 p, int oct, uint seed) { // signed [-1,1]
    return fbm2(p, oct, seed) * 2.0 - 1.0;
}
float fbm3(float3 p, int oct, uint seed) {
    float a = 0.5; float s = 0.0; float n = 0.0;
    for (int i = 0; i < oct; i++) {
        s += a * vnoise3(p, seed + uint(i) * 131u); n += a;
        p = p * 2.03 + float3(11.3, -7.9, 4.1); a *= 0.5;
    }
    return s / max(n, 1e-5);
}
float ridged2(float2 p, int oct, uint seed) {
    float a = 0.5; float s = 0.0; float n = 0.0;
    for (int i = 0; i < oct; i++) {
        float v = 1.0 - abs(vnoise2(p, seed + uint(i) * 137u) * 2.0 - 1.0);
        s += a * v * v; n += a; p = p * 2.07 + float2(5.1, -3.7); a *= 0.5;
    }
    return s / max(n, 1e-5);
}
// Cellular bubbles / grain cells (F1 distance, ~0..1)
float worley2(float2 p, uint seed) {
    float2 ip = floor(p); float2 f = p - ip;
    float d1 = 8.0;
    for (int y = -1; y <= 1; y++) for (int x = -1; x <= 1; x++) {
        float2 g = float2(float(x), float(y));
        float2 o = float2(hash21(ip + g, seed), hash21(ip + g, seed + 7919u));
        float2 r = g + o - f;
        d1 = min(d1, dot(r, r));
    }
    return sqrt(d1);
}
float noiseGrad2(float2 p, uint seed, out float2 g) {
    float e = 0.05;
    float c = vnoise2(p, seed);
    g = float2(vnoise2(p + float2(e,0), seed) - c, vnoise2(p + float2(0,e), seed) - c) / e;
    return c;
}

// ---------------------------------------------------------------- sky mapping
float2 dirToEquirect(float3 d) {
    float u = atan2(d.x, -d.z) / TAU + 0.5;
    float v = acos(clamp(d.y, -1.0, 1.0)) / PI;
    return float2(u, v);
}
float3 equirectToDir(float2 uv) {
    float lon = (uv.x - 0.5) * TAU;
    float lat = (0.5 - uv.y) * PI;
    return float3(cos(lat) * sin(lon), sin(lat), -cos(lat) * cos(lon));
}
float3 sampleSky(Texture2D<float4> skyTex, SamplerState smp, float3 dir) {
    float2 uv = dirToEquirect(dir);
    return skyTex.SampleLevel(smp, float2(frac(uv.x), clamp(uv.y, 0.0015, 0.9985)), 0.0).rgb;
}
float sampleSkyCloudT(Texture2D<float4> skyTex, SamplerState smp, float3 dir) {
    float2 uv = dirToEquirect(dir);
    return skyTex.SampleLevel(smp, float2(frac(uv.x), clamp(uv.y, 0.0015, 0.9985)), 0.0).a;
}
// Physically transmitted direct sunlight at the surface. U_P8.yzw carries the RGB atmospheric
// transmittance for the current sun direction (computed in Renderer::setCommon); u.sunColor is
// the top-of-atmosphere solar spectrum (default white), so sunset warming is real extinction.
float3 sunLightRadiance() {
    return u.sunColor.rgb * u.sunDir.w * u.p8.yzw;
}
float3 skyRayFromUV(float2 uv) {
    float2 ndc = float2(uv.x * 2.0 - 1.0, uv.y * 2.0 - 1.0);
    float tanH = u.camRight.w;
    float aspect = u.camUp.w;
    float3 d = u.camFwd.xyz + u.camRight.xyz * (ndc.x * aspect * tanH) + u.camUp.xyz * (-ndc.y * tanH);
    return normalize(d);
}
float4 worldToClip(float3 p) {
    float4 q = float4(p, 1.0);
    float4 r;
    r.x = dot(u.clipR0, q); r.y = dot(u.clipR1, q); r.z = dot(u.clipR2, q); r.w = dot(u.clipR3, q);
    return r;
}
float4 sunWorldToClip(float3 p) {
    float4 q = float4(p, 1.0);
    float4 r;
    r.x = dot(u.sunVP_R0, q); r.y = dot(u.sunVP_R1, q); r.z = dot(u.sunVP_R2, q); r.w = dot(u.sunVP_R3, q);
    return r;
}

// ---------------------------------------------------------------- swash simulation state
// Shared grid contract (must match src/sim/swash.h and shaders/swash_sim.slang).
// World rect x in [-128, 128], z in [-72, 88]; 1024 x 640 cells of 0.25 m; j = 0 seaward.
static const float SWASH_X0   = -128.0;
static const float SWASH_Z0   =  -72.0;
static const float SWASH_CELL =    0.25;
static const int   SWASH_NX   = 1024;
static const int   SWASH_NZ   = 640;
static const float SWASH_X1   = SWASH_X0 + float(SWASH_NX) * SWASH_CELL; // 128
static const float SWASH_Z1   = SWASH_Z0 + float(SWASH_NZ) * SWASH_CELL; // 88
// Rendering dry tolerance (matches swash.minDepth default; state at or below is dry for visuals).
static const float SWASH_DRY_EPS = 1e-4;
// Ocean surface handoff: simulated depth band over which the ocean mesh/normal/foam blends from
// the simulated surface (h <= SWASH_SIM_D0) to the analytic swell (h >= SWASH_SIM_D1).
static const float SWASH_SIM_D0 = 0.8;
static const float SWASH_SIM_D1 = 2.0;
// Water optical absorption coefficient [1/m] shared by the terrain thin sheet and the ocean mesh
// so the sim-to-ocean handoff is colour-continuous.
static const float3 WATER_SIGMA = float3(0.42, 0.070, 0.048);
// Foam concentration F (state.a, 0..1) -> visual coverage. Bubbles/lace modulate brightness only;
// placement and amount come from the simulated concentration.
float simFoamOpacity(float F) {
    // concentrate diffuse solver foam into dense whitewater cores with lacy edges
    return smoothstep(0.10, 0.36, F);
}
float swashInside(float2 xz) {
    float2 s0 = step(float2(SWASH_X0, SWASH_Z0), xz);
    float2 s1 = step(xz, float2(SWASH_X1, SWASH_Z1));
    return s0.x * s0.y * s1.x * s1.y;
}
// 1 well inside the sim rect, fading to 0 across `band` metres at the boundary; 0 outside.
float swashDomainWeight(float2 xz, float band) {
    float2 d0 = (xz - float2(SWASH_X0, SWASH_Z0)) / max(band, 1e-3);
    float2 d1 = (float2(SWASH_X1, SWASH_Z1) - xz) / max(band, 1e-3);
    float2 d = min(d0, d1);
    return saturate(min(d.x, d.y));
}
// Manual bilinear fetch of a swash RGBA32F state/bed texture (no sampler; RGBA32F linear
// filtering is not guaranteed). Cell centre = integer texel. `inside` = 1 only within rect.
float4 swashSample(Texture2D<float4> tex, float2 xz, out float inside) {
    inside = swashInside(xz);
    if (inside < 0.5) return float4(0.0, 0.0, 0.0, 0.0);
    float2 f = (xz - float2(SWASH_X0, SWASH_Z0)) / SWASH_CELL - 0.5;
    float2 fl = floor(f);
    float2 t = saturate(f - fl);
    int2 i = int2(fl);
    int2 mx = int2(SWASH_NX - 1, SWASH_NZ - 1);
    int2 a = clamp(i, int2(0, 0), mx);
    int2 b = clamp(i + int2(1, 0), int2(0, 0), mx);
    int2 c = clamp(i + int2(0, 1), int2(0, 0), mx);
    int2 d = clamp(i + int2(1, 1), int2(0, 0), mx);
    float4 v00 = tex.Load(int3(a.x, a.y, 0));
    float4 v10 = tex.Load(int3(b.x, b.y, 0));
    float4 v01 = tex.Load(int3(c.x, c.y, 0));
    float4 v11 = tex.Load(int3(d.x, d.y, 0));
    return lerp(lerp(v00, v10, t.x), lerp(v01, v11, t.x), t.y);
}
// Depth h sample only (r channel) with a manual gradient over half-width e metres.
float swashDepthAt(Texture2D<float4> tex, float2 xz) {
    float inr; float4 v = swashSample(tex, xz, inr);
    return max(v.r, 0.0);
}

// Canonical shoreTex RGBA32F sample (r=wetness, g=dz [m], b=compaction, a=armouring), same grid contract.
float4 shoreSample(Texture2D<float4> tex, float2 xz, out float inside) {
    inside = swashInside(xz);
    if (inside < 0.5) return float4(0.0, 0.0, 0.0, 0.0);
    float2 f = (xz - float2(SWASH_X0, SWASH_Z0)) / SWASH_CELL - 0.5;
    float2 fl = floor(f);
    float2 t = saturate(f - fl);
    int2 i = int2(fl);
    int2 mx = int2(SWASH_NX - 1, SWASH_NZ - 1);
    int2 a = clamp(i, int2(0, 0), mx);
    int2 b = clamp(i + int2(1, 0), int2(0, 0), mx);
    int2 c = clamp(i + int2(0, 1), int2(0, 0), mx);
    int2 d = clamp(i + int2(1, 1), int2(0, 0), mx);
    float4 v00 = tex.Load(int3(a.x, a.y, 0));
    float4 v10 = tex.Load(int3(b.x, b.y, 0));
    float4 v01 = tex.Load(int3(c.x, c.y, 0));
    float4 v11 = tex.Load(int3(d.x, d.y, 0));
    return lerp(lerp(v00, v10, t.x), lerp(v01, v11, t.x), t.y);
}
// Player footprint/deformation map manual bilinear sample (world rect -80..80 x -24..136).
float4 footprintSample(Texture2D<float4> tex, float2 xz, out float inside) {
    float2 uv = (xz - float2(-80.0, -24.0)) / 160.0;
    inside = (uv.x > 0.0 && uv.x < 1.0 && uv.y > 0.0 && uv.y < 1.0) ? 1.0 : 0.0;
    if (inside < 0.5) return float4(0.0, 0.0, 0.0, 0.0);
    float2 f = uv * 2048.0 - 0.5;
    float2 fl = floor(f);
    float2 t = saturate(f - fl);
    int2 i = int2(fl);
    int2 mx = int2(2047, 2047);
    int2 a = clamp(i, int2(0, 0), mx);
    int2 b = clamp(i + int2(1, 0), int2(0, 0), mx);
    int2 c = clamp(i + int2(0, 1), int2(0, 0), mx);
    int2 d = clamp(i + int2(1, 1), int2(0, 0), mx);
    float4 v00 = tex.Load(int3(a.x, a.y, 0));
    float4 v10 = tex.Load(int3(b.x, b.y, 0));
    float4 v01 = tex.Load(int3(c.x, c.y, 0));
    float4 v11 = tex.Load(int3(d.x, d.y, 0));
    return lerp(lerp(v00, v10, t.x), lerp(v01, v11, t.x), t.y);
}
float2 swashHeightGrad(Texture2D<float4> tex, float2 xz, float e) {
    float hx = swashDepthAt(tex, xz + float2(e, 0.0)) - swashDepthAt(tex, xz - float2(e, 0.0));
    float hz = swashDepthAt(tex, xz + float2(0.0, e)) - swashDepthAt(tex, xz - float2(0.0, e));
    return float2(hx, hz) / (2.0 * e);
}
// Debug views 10-14 from raw simulation state (shared by terrain and ocean):
//   10 swash depth h (0..2 m), 11 flow speed |q|/h (0..5 m/s),
//   12 foam channels (r = simulated foam F, g = stranded foam bed.b, b = sediment bed.g),
//   13 bed (r = wetness bed.r, g = suspended sediment), 14 sim coverage + surface elevation.
float4 swashDebugView(float view, float4 sw, float4 bd, float inside, float bedZ, float seaLevel) {
    float h = inside > 0.5 ? max(sw.r, 0.0) : 0.0;
    float qx = inside > 0.5 ? sw.g : 0.0;
    float qy = inside > 0.5 ? sw.b : 0.0;
    float F = inside > 0.5 ? max(sw.a, 0.0) : 0.0;
    float wet = inside > 0.5 ? clamp(bd.r, 0.0, 1.0) : 0.0;
    float sed = inside > 0.5 ? max(bd.g, 0.0) : 0.0;
    float str = inside > 0.5 ? clamp(bd.b, 0.0, 1.0) : 0.0;
    float eta = bedZ + h;
    float spd = h > 1e-4 ? sqrt(qx * qx + qy * qy) / h : 0.0;
    if (view < 10.5) return float4(saturate(h / 2.0).xxx, 1.0);
    if (view < 11.5) return float4(saturate(spd / 5.0).xxx, 1.0);
    if (view < 12.5) return float4(saturate(F), saturate(str), saturate(sed * 5.0), 1.0);
    if (view < 13.5) return float4(wet, saturate(sed * 5.0), 0.0, 1.0);
    return float4(saturate(h / 0.004), inside, saturate((eta - seaLevel + 4.0) / 8.0), 1.0);
}

// Legacy shoreline helper retained ONLY for particles_sim surf-spray respawn (out of rendering
// scope; not used by terrain/ocean/water shading or the solver).
float shoreZ(float x) {
    return 5.0 + 3.2 * sin(x * 0.021 + 0.4) + 1.1 * sin(x * 0.053 + 1.7) + 0.45 * sin(x * 0.11 + 0.2);
}

// ---------------------------------------------------------------- terrain height
float2 heightUV(float2 xz) {
    return (xz - float2(-512.0, -512.0)) / 1024.0;
}
float heightSample(Texture2D<float> hmap, SamplerState smp, float2 xz) {
    // manual bilinear fetch: avoids relying on R32F hardware linear filtering (works everywhere)
    float2 f = (xz + float2(512.0, 512.0)) - float2(0.5, 0.5);
    float2 fl = floor(f);
    float2 t = f - fl;
    int2 i = int2(fl);
    int2 mx = int2(1023, 1023);
    int2 a = clamp(i, int2(0, 0), mx);
    int2 b = clamp(i + int2(1, 0), int2(0, 0), mx);
    int2 c = clamp(i + int2(0, 1), int2(0, 0), mx);
    int2 d = clamp(i + int2(1, 1), int2(0, 0), mx);
    float h00 = hmap.Load(int3(a.x, a.y, 0));
    float h10 = hmap.Load(int3(b.x, b.y, 0));
    float h01 = hmap.Load(int3(c.x, c.y, 0));
    float h11 = hmap.Load(int3(d.x, d.y, 0));
    return lerp(lerp(h00, h10, t.x), lerp(h01, h11, t.x), t.y);
}
float2 heightGrad(Texture2D<float> hmap, SamplerState smp, float2 xz) {
    float e = 0.5;
    float hx = heightSample(hmap, smp, xz + float2(e, 0)) - heightSample(hmap, smp, xz - float2(e, 0));
    float hz = heightSample(hmap, smp, xz + float2(0, e)) - heightSample(hmap, smp, xz - float2(0, e));
    return float2(hx, hz) / (2.0 * e);
}

// ---------------------------------------------------------------- ocean waves
struct WaveComp { float2 dir; float len; float amp; float phase; };

// Directional spectral swell field shared with the swash solver boundary forcing.
// Wave components MUST MATCH shaders/swash_sim.slang boundarySwellEta() (L, A, dx, dy, phi).
// Phase convention: ph = w*t - k*d.x*p.x - k*d.y*(p.y - Z0) + phi, with boundary plane Z0 = -72.
static const float WAVE_Z0 = -72.0;
float oceanWaveHeight(float2 p, float t, float swell, float depth,
                      Texture2D<float> hmap, SamplerState smp,
                      out float2 grad, out float crest, out float foamBreak) {
    float shoal = clamp(sqrt(2.1 / (max(depth, 0.03) + 0.50)), 0.55, 2.0);
    float fade = smoothstep(0.0, 0.55, depth) * smoothstep(-0.02, 0.22, depth);
    float scale = swell * shoal * fade;
    float2 g = float2(0, 0);
    float h = 0.0;
    float cr = 0.0;
    for (int j = 0; j < 6; j++) {
        float2 d; float k; float w; float A;
        float L = (j == 0) ? 27.0 : (j == 1) ? 17.5 : (j == 2) ? 11.0 : (j == 3) ? 7.3 : (j == 4) ? 4.8 : 3.1;
        float dx = (j == 0) ? 0.1800 : (j == 1) ? -0.3600 : (j == 2) ? 0.5000 : (j == 3) ? -0.6200 : (j == 4) ? 0.7200 : -0.8200;
        float dy = (j == 0) ? 0.9837 : (j == 1) ? 0.9330 : (j == 2) ? 0.8660 : (j == 3) ? 0.7846 : (j == 4) ? 0.6940 : 0.5724;
        float phi = (j == 0) ? 0.0 : (j == 1) ? 1.4 : (j == 2) ? 3.0 : (j == 3) ? 4.6 : (j == 4) ? 2.2 : 5.1;
        float Aj = (j == 0) ? 0.235 : (j == 1) ? 0.135 : (j == 2) ? 0.085 : (j == 3) ? 0.050 : (j == 4) ? 0.032 : 0.020;
        k = TAU / L; w = sqrt(gravAccel() * k); d = float2(dx, dy);
        float ph = w * t - k * (dx * p.x + dy * (p.y - WAVE_Z0)) + phi;
        float s = sin(ph), c = cos(ph);
        float amp = Aj * scale;
        if (j < 2) {
            float sharp = 1.0 + 0.32 * c;
            h += amp * s * sharp;
            g += amp * k * d * (c * sharp - 0.32 * s * s);
            cr += amp * (0.5 + 0.5 * s);
        } else {
            h += amp * s;
            g += amp * k * d * c;
            cr += amp * (0.5 + 0.5 * s) * 0.5;
        }
    }
    grad = g;
    crest = cr;
    // Free-surface steepness S = |grad eta| (includes shoaling); depth-limited breaking gate.
    float steep = length(g);
    float depthGate = (1.0 - smoothstep(0.35, 3.2, depth)) * smoothstep(0.015, 0.25, depth);
    foamBreak = smoothstep(0.055, 0.22, steep) * depthGate;
    return h;
}

// ---------------------------------------------------------------- shadow map
float shadowFactor(float3 wp, float ndl, Texture2D<float> shadowTex, SamplerState smp) {
    float4 sp = sunWorldToClip(wp);
    float3 ndc = sp.xyz / sp.w;
    float2 uv = ndc.xy * 0.5 + 0.5;
    if (uv.x <= 0.002 || uv.x >= 0.998 || uv.y <= 0.002 || uv.y >= 0.998 || ndc.z <= 0.0 || ndc.z >= 1.0) return 1.0;
    float bias = u.p7.x + u.p7.z * (1.0 - saturate(ndl));
    float texel = u.p7.y;
    float z = ndc.z - bias;
    float lit = (z <= shadowTex.SampleLevel(smp, uv, 0.0).x) ? 1.0 : 0.0;
    // 5-tap rotated PCF kernel
    float2 tx = texel * 1.45;
    lit += (z <= shadowTex.SampleLevel(smp, uv + float2(tx.x, tx.y), 0.0).x) ? 1.0 : 0.0;
    lit += (z <= shadowTex.SampleLevel(smp, uv + float2(-tx.x, tx.y), 0.0).x) ? 1.0 : 0.0;
    lit += (z <= shadowTex.SampleLevel(smp, uv + float2(tx.x, -tx.y), 0.0).x) ? 1.0 : 0.0;
    lit += (z <= shadowTex.SampleLevel(smp, uv + float2(-tx.x, -tx.y), 0.0).x) ? 1.0 : 0.0;
    lit /= 5.0;
    return lerp(1.0, lit, u.p5.w);
}

// ---------------------------------------------------------------- misc shading
float3 acesFilm(float3 x) {
    const float a = 2.51; const float b = 0.03; const float c = 2.43; const float d = 0.59; const float e = 0.14;
    return clamp((x * (a * x + b)) / (x * (c * x + d) + e), 0.0, 1.0);
}
float FresnelSchlick(float cosT, float F0) {
    float f = pow(clamp(1.0 - cosT, 0.0, 1.0), 5.0);
    return F0 + (1.0 - F0) * f;
}
float ggxSpec(float3 N, float3 L, float3 V, float rough) {
    float3 H = normalize(L + V);
    float nh = saturate(dot(N, H));
    float a = max(rough * rough, 0.0005);
    float a2 = a * a;
    float d = nh * nh * (a2 - 1.0) + 1.0;
    float D = a2 / (PI * d * d + 1e-7);
    float nl = saturate(dot(N, L)); float nv = saturate(dot(N, V));
    float k = a * 0.5;
    float G = (nl / (nl * (1.0 - k) + k + 1e-5)) * (nv / (nv * (1.0 - k) + k + 1e-5));
    return D * G / (4.0 * max(nl * nv, 0.001));
}
float3 sandBaseColor(float2 p, float wet) {
    // Natural quartz/feldspar sand with large-scale mineral variation; wetting darkens and
    // slightly warms the albedo smoothly (porous water saturation, no abrupt switch).
    float n1 = fbm2(p * 0.075, 3, 41u);
    float n2 = fbm2(p * 0.65 + float2(3.0, 1.0), 2, 77u);
    float3 dry = lerp(float3(0.60, 0.50, 0.385), float3(0.74, 0.62, 0.47), n1);
    dry *= 0.93 + 0.14 * n2;
    float3 wetC = dry * float3(0.56, 0.54, 0.52);
    float w = saturate(wet);
    w = w * w * (3.0 - 2.0 * w);
    return lerp(dry, wetC, w);
}

// ---------------------------------------------------------------- water surface / underwater
// Asymptotic upwelling radiance per unit downwelling irradiance (single-scatter albedo-like
// blue-green ocean colour, Jerlov coastal water).
static const float3 WATER_INF_ALBEDO = float3(0.024, 0.150, 0.820);

// Free-surface elevation at world xz: analytic spectral swell outside the swash solver domain,
// simulated free surface (bed + h) inside it. Both share boundary forcing at z=-72 so the
// fields join continuously at the domain edge.
float waterSurfaceElevation(float2 xz, float t, float sea, float swell,
                            Texture2D<float> hmap, SamplerState smp, Texture2D<float4> swTex,
                            Texture2D<float> elevTex, Texture2D<float4> shoreTex,
                            Texture2D<float4> footprintTex) {
    float bed = heightSample(hmap, smp, xz);
    float depth = sea - bed;
    float2 gr; float cr; float fb;
    float wh = oceanWaveHeight(xz, t, swell, depth, hmap, smp, gr, cr, fb);
    float eta = sea + wh;
    float inside; float4 sw = swashSample(swTex, xz, inside);
    if (inside > 0.5) {
        float simH = max(sw.r, 0.0);
        float rectW = swashDomainWeight(xz, 18.0);
        float simBed = bed;
        if (u.p12.z > 0.5) {
            // canonical bed includes rock obstacle top, Exner dz and footprint deformation
            int2 ci = clamp(int2(floor((xz - float2(SWASH_X0, SWASH_Z0)) / SWASH_CELL)),
                            int2(0, 0), int2(SWASH_NX - 1, SWASH_NZ - 1));
            simBed = elevTex.Load(int3(ci, 0));
            float inSh; float4 shs = shoreSample(shoreTex, xz, inSh);
            if (inSh > 0.5) simBed += shs.g;
            float inFp; float4 fps = footprintSample(footprintTex, xz, inFp);
            if (inFp > 0.5) simBed += -0.026 * fps.r + 0.007 * fps.a;
        }
        eta = lerp(eta, simBed + simH, rectW);
    }
    return eta;
}

// In-water scattered radiance (single-scatter source function). dir = propagation/view
// direction through the water column (up = +Y). Same function feeds underwater fog, the sky
// background below water and the underside of the ocean surface so the horizon has no seam.
float3 waterBodyRadiance(float3 dir, float3 sunRad, float3 skyAmb) {
    float up = saturate(dir.y * 0.5 + 0.5);
    float3 Ed = sunRad * (1.30 + 0.90 * up) + skyAmb * (4.50 + 1.50 * up);
    float3 c = Ed * WATER_INF_ALBEDO;
    c *= 0.90 + 1.35 * up * up;
    // sun/skylight glow transmitting through the surface overhead
    c += sunRad * float3(0.10, 0.22, 0.24) * pow(saturate(dir.y), 3.0) * 0.90;
    c += skyAmb * float3(0.15, 0.32, 0.40) * pow(saturate(dir.y), 2.0) * 0.55;
    return c;
}
float3 skyAmbientUp(Texture2D<float4> skyTex, SamplerState smp) {
    return sampleSky(skyTex, smp, float3(0.0, 1.0, 0.0)) * 0.55;
}
// Exact unpolarized dielectric Fresnel reflectance; returns 1 under total internal reflection.
float fresnelDielectric(float cosI, float n1, float n2) {
    float sinT2 = (n1 * n1) / (n2 * n2) * (1.0 - cosI * cosI);
    if (sinT2 >= 1.0) return 1.0;
    float cosT = sqrt(max(1.0 - sinT2, 0.0));
    float rs = (n1 * cosI - n2 * cosT) / (n1 * cosI + n2 * cosT);
    float rp = (n2 * cosI - n1 * cosT) / (n2 * cosI + n1 * cosT);
    return 0.5 * (rs * rs + rp * rp);
}
float3 underwaterAmbient(float3 dir, float3 sunRad, float3 skyAmb) {
    return waterBodyRadiance(dir, sunRad, skyAmb);
}
float3 applyUnderwaterFog(float3 col, float3 cam, float3 wp, float3 sunRad, float3 skyAmb) {
    float d = length(wp - cam);
    float3 dir = (wp - cam) / max(d, 1e-4);
    float3 tr = exp(-WATER_SIGMA * d);
    return col * tr + waterBodyRadiance(dir, sunRad, skyAmb) * (1.0 - tr);
}

// UV-ish lookup of the water column: caustic network projected from the wavy surface.
float3 uwCausticLight(float2 p, float t) {
    float c1 = worley2(p * float2(0.85, 1.05) + float2(0.12 * t, -0.08 * t), 731u);
    float c2 = worley2(p * float2(1.45, 1.80) + float2(-0.09 * t, 0.14 * t), 732u);
    float c3 = worley2(p * float2(2.60, 2.35) + float2(0.06 * t, 0.11 * t), 733u);
    float c = pow(saturate(1.0 - (c1 * 0.55 + c2 * 0.45 + c3 * 0.20) * 0.80), 3.0) * 2.6;
    return float3(0.62, 0.95, 0.88) * (0.55 + 0.95 * c);
}

// Shared physically-based water-surface shading used by BOTH the beach thin-film sheet
// (terrain.slang) and the ocean/swash surface (ocean.slang), so the film -> shallow swash ->
// spectral ocean layers share identical Fresnel reflection, spectral absorption, volume
// in-scatter, sun glint and bubble-foam shading (no visible layer seams).
//   bedLit       : radiance of the substrate seen through the water column (already lit)
//   depth        : water depth along vertical [m]
//   flow         : depth-averaged horizontal velocity [m/s] (sim state or drift)
//   foamCoverage : [0..1] foam/bubble coverage from simulated concentration or wave breaking
float3 shadeWaterSurface(float2 p, float3 wp, float3 N, float3 V, float dist, float depth,
                         float2 flow, float foamCoverage, float sedTint, float time,
                         float3 bedLit, float3 sunRad, float3 skyAmb, float3 L, float sh,
                         float planarStrength, float2 uvS,
                         Texture2D<float4> skyTex, SamplerState sampSky,
                         Texture2D<float4> reflTex, SamplerState sampClamp) {
    float3 Nflat = float3(0.0, 1.0, 0.0);
    float cosT = saturate(dot(N, V));
    float F = fresnelDielectric(cosT, 1.0, 1.333);

    // ---- refraction path to the bed + spectral absorption/scattering of the water column
    float depthPath = depth / max(saturate(V.y), 0.22);
    float3 trans = exp(-WATER_SIGMA * depthPath);
    // in-water radiance toward the viewer (same body radiance as underwater fog)
    // Surface water-column in-scatter: blue-green dominated, less saturated than the boosted
    // underwater scattering function (which is normalized for readability below).
    float upSc = saturate(0.5 - 0.5 * V.y);
    float3 EdSc = sunRad * (0.754 + 0.522 * upSc) + skyAmb * (6.075 + 2.025 * upSc);
    float3 L_inf = EdSc * float3(0.022, 0.078, 0.235);
    L_inf *= (0.90 + 1.35 * upSc * upSc) * 0.95;
    float3 underwater = bedLit * trans + L_inf * (1.0 - trans);
    // translucent sunlit crests / shallow volume scatter
    float crest = saturate(length(float2(N.x, N.z)) * 2.0) * saturate(0.4 + 0.6 * depth);
    underwater += sunRad * float3(0.020, 0.040, 0.045) * crest * (0.35 + 0.65 * sh) * 0.20;

    // ---- reflection: physical sky + roughness-blurred planar mirror (rocks, shore, sky)
    float3 R = reflect(-V, N);
    R.y = max(R.y, 0.012);
    R = normalize(R);
    float3 skyRefl = sampleSky(skyTex, sampSky, R);
    // Planar reflection lookup: project the wave-perturbed reflected direction relative to the
    // flat-mirror direction into the mirror camera's screen space (perspective-correct angular shift).
    float3 Rflat = reflect(-V, Nflat);
    float3 dR = R - Rflat;
    float denom = max(abs(dot(Rflat, u.camFwd.xyz)), 0.07);
    float focal = 1.0 / max(u.camRight.w, 0.05);
    float2 offUv;
    offUv.x = dot(dR, u.camRight.xyz) / (denom * focal * max(u.camUp.w, 0.1)) * 0.5;
    offUv.y = -dot(dR, u.camUp.xyz) / (denom * focal) * 0.5;
    float2 base = uvS + offUv * 1.10;
    base = clamp(base, float2(0.003, 0.003), float2(0.997, 0.997));
    float blur = (0.0008 + 0.005 * saturate(dist / 70.0)) * (0.55 + 0.75 * (1.0 - saturate(V.y)));
    float2 tx = float2(blur, blur) * 0.65;
    float3 pl = reflTex.SampleLevel(sampClamp, base, 0.0).rgb * 0.40;
    pl += reflTex.SampleLevel(sampClamp, clamp(base + float2(tx.x, 0.0), float2(0.003,0.003), float2(0.997,0.997)), 0.0).rgb * 0.15;
    pl += reflTex.SampleLevel(sampClamp, clamp(base - float2(tx.x, 0.0), float2(0.003,0.003), float2(0.997,0.997)), 0.0).rgb * 0.15;
    pl += reflTex.SampleLevel(sampClamp, clamp(base + float2(0.0, tx.y), float2(0.003,0.003), float2(0.997,0.997)), 0.0).rgb * 0.15;
    pl += reflTex.SampleLevel(sampClamp, clamp(base - float2(0.0, tx.y), float2(0.003,0.003), float2(0.997,0.997)), 0.0).rgb * 0.15;
    float wPl = planarStrength * (1.0 - 0.22 * (1.0 - exp(-dist * 0.003)));
    float3 refl = lerp(skyRefl, pl, saturate(wPl));
    float3 col = lerp(underwater, refl, F);

    // ---- direct sun glint: microfacet GGX + resolved sparkle
    float roughW = clamp(0.145 + 0.10 * (1.0 - exp(-depth * 0.9)) + 0.055 * saturate(length(flow)), 0.13, 0.34);
    float ndl = saturate(dot(N, L));
    float spec = ggxSpec(N, L, V, roughW);
    col += sunRad * spec * ndl * sh * (0.25 + 0.75 * F) * 5.5;
    // broad-angle sun path: wave facets scattering low sunlight toward the viewer
    float sunMatch = saturate(dot(R, L));
    float path = pow(sunMatch, 240.0) * 0.5 + pow(sunMatch, 1800.0) * 1.3;
    col += sunRad * path * sh * (0.30 + 0.70 * F) * (0.7 + 0.3 * saturate(depth * 1.5));
    float3 H = normalize(L + V);
    float glintN = hash21(p * 37.0 + flow * time * 0.7, 601u);
    float glint = pow(saturate(dot(N, H)), 180.0) * pow(glintN, 3.0) * 3.0;
    col += sunRad * glint * sh * (0.4 + 0.6 * F) * 0.3;

    // ---- foam / bubble lace driven by conserved concentration or breaking coverage
    if (foamCoverage > 0.001) {
        float2 fq = p * 1.65 + flow * time * 0.72;
        float2 warp = float2(fbm2(fq * 0.85 + float2(11.3, 3.7), 2, 624u),
                             fbm2(fq * 0.85 - float2(5.1, 17.2), 2, 625u)) * 1.35;
        float l1 = fbm2(fq * 1.25 + warp, 3, 621u);
        float l2 = fbm2(fq * 3.60 - warp * 0.55 - float2(time * 0.07, 0.0), 3, 622u);
        float cells = worley2(fq * 5.60 + warp * 0.7, 623u);
        float bubbles = smoothstep(0.02, 0.36, cells);
        float lace = smoothstep(0.30, 0.68, l1 * 0.56 + l2 * 0.44);
        float str = saturate(lace * 0.54 + bubbles * 0.46);
        float cov = saturate(foamCoverage);
        float dens = smoothstep(0.42 - 0.20 * cov, 0.86 - 0.20 * cov, cov * (0.14 + 1.00 * str));
        dens *= saturate(cov * 1.7);
        dens = saturate(dens * 1.02) * 0.92;
        float3 foamCol = float3(0.92, 0.94, 0.95) * (float3(0.20, 0.24, 0.30) + sunRad * (0.09 + 0.16 * ndl) * lerp(0.5, 1.0, sh) + skyAmb * 0.62);
        foamCol += sunRad * pow(hash21(p * 95.0 + flow * time, 451u), 18.0) * ndl * 0.35;
        foamCol = lerp(foamCol, foamCol * float3(0.92, 0.84, 0.72), sedTint * 0.35);
        col = lerp(col, foamCol, dens);
    }
    return col;
}

// Underwater sky background (when the camera is below the free surface). Must equal the
// far-field limit of applyUnderwaterFog() for the same view direction to avoid horizon bands.
float3 underwaterBackground(float3 dir, float3 sunRad, float3 skyAmb) {
    return waterBodyRadiance(dir, sunRad, skyAmb);
}
