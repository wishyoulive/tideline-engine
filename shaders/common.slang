// Tideline Engine — shared shader math, noise, sky mapping, ocean & shore functions.
// All patterns are procedural: no textures from disk anywhere.
#include "surface.slang"

static const float PI = 3.14159265358979;
static const float TAU = 6.28318530717959;
static const float GRAV = 9.81;
float gravAccel() { return (u.p12.w > 0.1 && u.p12.w < 1e5) ? u.p12.w : 9.81; }

// Shared wave state produced by Renderer::refreshWaveField() and consumed identically by
// ocean.slang, swash_sim.slang (binding 8) and the CPU camera-surface mirror.
struct WaveUB {
    float4 hdr[3];     // 0: (nComps, U10, sigmaSlopeTotal, whitecapFrac)
                       // 1: (uStar, fetchEff, Hs, sigmaUnresolved)
                       // 2: (windDirX, windDirZ, sumA_deep, choppiness)
    float4 compA[10];  // (dirX, dirZ, k_deep, amp_deep)
    float4 compB[10];  // (omega, phase, wavelengthDeep, flags)
};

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
    float4 sunColor;     // rgb = sun color, w = lightning flash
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
    float4 p9;           // scene xy=strike XZ, z=mirrorY; post and compute reuse this slot
    float4 p10;          // xyz=player feet world pos, w=player speed m/s
    float4 p11;          // xyz=player velocity, w=footstep impulse 0..1
    float4 p12;          // x,y=wind direction xz, z=shore.canonical flag (0/1), w=gravity
    float4 p13;          // W5: x=render quality 0..2, y=cloud ray steps, z=cloud scale, w=cloud shadow steps
    float4 p14;          // W5: x=flare strength, y=godray strength, z=bloom threshold, w=bloom knee
    float4 p15;          // W5: x=cloud base alt, y=cloud top alt, z,w=cloud wind xz [m/s]
    float4 p16;          // W5: x=cloud extinction sigma [1/m], y=cloud phase g, z=post saturation, w=cloud ambient
    float4 p17;          // W5: x=renderScale, y=surface energy, z=surface diagnostic, w=upscale sharpness
    float4 reflVP_R0;    // W1: reflection camera view-projection rows (mirrored about sea level)
    float4 reflVP_R1;
    float4 reflVP_R2;
    float4 reflVP_R3;
    WaveUB wave;         // W1: shared WaveUB (23 float4 = 368 B)
    float4 p18;          // x=water clarity, y=planar reflections, z=precipitation, w=snow fraction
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
// Analytic band-limit for a procedural feature of frequency `freq` [cycles/m] given pixel
// footprint `pix` [m]: ~1 when resolved, smoothly 0 when sub-pixel (kills aerial speckle/shimmer).
float noiseAA(float pix, float freq) {
    float t = pix * freq * 1.7;
    return exp(-t * t);
}
void noiseGrad2(float2 p, uint seed, out float2 g) {
    float2 ip = floor(p), f = p - ip;
    float2 w = f*f*(3.0-2.0*f);
    float a = hash21(ip, seed), b = hash21(ip + float2(1,0), seed);
    float c = hash21(ip + float2(0,1), seed), d = hash21(ip + float2(1,1), seed);
    g = 6.0*f*(1.0-f) * float2(lerp(b-a,d-c,w.y), lerp(c-a,d-b,w.x));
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
    // Diffuse sheet lightning also lights materials and reflections. Keep
    // transient radiance out of the cached atmospheric scattering LUT.
    float3 sky = skyTex.SampleLevel(smp, float2(frac(uv.x), clamp(uv.y, 0.0015, 0.9985)), 0.0).rgb;
    return sky + float3(0.11, 0.14, 0.20) * u.sunColor.w;
}
float sampleSkyCloudT(Texture2D<float4> skyTex, SamplerState smp, float3 dir) {
    float2 uv = dirToEquirect(dir);
    return skyTex.SampleLevel(smp, float2(frac(uv.x), clamp(uv.y, 0.0015, 0.9985)), 0.0).a;
}
// Shared aerial haze: terrain, ocean and horizon sky use the same extinction curve and
// horizon direction so the land/sea seam disappears into one coherent horizon.
float hazeFadeFactor(float dist) {
    // Keep the beach layer intact. Above it, average the exponentially
    // thinning marine aerosol over the slant path from sea to camera.
    float height = u.camPosTime.y - u.p1.z - 25.0;
    float beta = 0.00055;
    if (height > 0.0) {
        float z = max(height / 240.0, 0.001);
        float freeAir = 0.000012 + 0.000021 * u.p3.z;
        beta = lerp(freeAir, beta, (1.0 - exp(-z)) / z);
    }
    // The finite ocean mesh ends 20 km offshore.
    return 1.0 - exp(-max(dist, 0.0) * beta) * (1.0 - smoothstep(13500.0, 20000.0, dist));
}
float3 hazeColor(Texture2D<float4> skyTex, SamplerState smp, float3 vdir) {
    float3 hd = normalize(float3(vdir.x, 0.014 + saturate(vdir.y) * 0.55, vdir.z));
    return sampleSky(skyTex, smp, hd);
}
// Physically transmitted direct sunlight at the surface. U_P8.yzw carries the RGB atmospheric
// transmittance for the current sun direction (computed in Renderer::setCommon); u.sunColor is
// the top-of-atmosphere solar spectrum (default white), so sunset warming is real extinction.
float3 sunLightRadiance() {
    return u.sunColor.rgb * u.sunDir.w * max(u.p8.yzw, float3(0.0, 0.0, 0.0));
}
// 5-tap sky irradiance estimator (energy integral of L*cos(theta) dOmega, ~pi*mean radiance).
// One zenith tap + four taps on a 27.5-degree elevation ring rotated 15 degrees away from the
// solar azimuth (avoids sampling the sharp Mie forward-scatter aureole when the sun sits near
// the ring elevation). Coefficients fitted against high-resolution hemisphere integration of
// the 10-band sky model at 1.5..70 deg solar elevation: ~4% RMS, max ~7% error.
float3 skyIrradiance(Texture2D<float4> skyTex, SamplerState smp, float3 sunDir) {
    float3 up = sampleSky(skyTex, smp, float3(0.0, 1.0, 0.0));
    float2 sh = sunDir.xz;
    float sl = length(sh);
    if (sl < 1e-4) sh = float2(0.0, 1.0); else sh /= sl;
    float2 sp = float2(-sh.y, sh.x);
    const float y = 0.4617486;   // sin(27.5 deg)
    const float h = 0.8870108;   // cos(27.5 deg)
    const float ca = 0.9659258;  // cos(15 deg)
    const float sa = 0.2588190;  // sin(15 deg)
    float2 r0 = sh * ca + sp * sa;
    float2 r1 = sp * ca - sh * sa;
    float3 d0 = float3( r0.x * h, y,  r0.y * h);
    float3 d1 = float3( r1.x * h, y,  r1.y * h);
    float3 d2 = float3(-r0.x * h, y, -r0.y * h);
    float3 d3 = float3(-r1.x * h, y, -r1.y * h);
    float3 sum4 = sampleSky(skyTex, smp, d0) + sampleSky(skyTex, smp, d1)
                + sampleSky(skyTex, smp, d2) + sampleSky(skyTex, smp, d3);
    return max(1.1715 * up + 0.4900 * sum4, float3(0.0, 0.0, 0.0));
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
float4 reflWorldToClip(float3 p) {
    float4 q = float4(p, 1.0);
    float4 r;
    r.x = dot(u.reflVP_R0, q); r.y = dot(u.reflVP_R1, q); r.z = dot(u.reflVP_R2, q); r.w = dot(u.reflVP_R3, q);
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
// Water optics (Morel & Prieur two-stream coastal water, clarity ~0.35):
//   absorption a = a_w + a_p*(550/lam), backscatter bb = bb_w + b_p*(550/lam)^0.5
//   RGB effective wavelengths 650/550/450 nm. Kd = a + 3.5*bb, beam c = a + bb.
//   asymptotic reflectance L_inf/Ed = (f/Q)*bb/(a+bb), f/Q = 0.11.
// Shared by terrain/rock fog and the ocean/swash surface so the sim->ocean handoff matches.
static const float3 WATER_ABS = float3(0.3772306, 0.1040000, 0.0682777);
static const float3 WATER_BB  = float3(0.0045474, 0.0058000, 0.0076644);
static const float3 WATER_OPT_C = float3(0.3817780, 0.1098000, 0.0759421);
static const float3 WATER_KD  = float3(0.3931466, 0.1243000, 0.0951030);
static const float3 WATER_RRS = float3(0.0013102, 0.0058106, 0.0111016);
static const float WATER_FQ = 0.11;
static const float3 WATER_SIGMA = float3(0.3817780, 0.1098000, 0.0759421);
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
// Advect fine ripples over a short time interval. A continuous crossfade
// between two phases bounds stretching where the flow changes direction.
float2 flowRipples(float2 p, float2 velocity, float time, float depth, float footprint) {
    float speed = saturate(length(velocity) * 0.5);
    float t0 = frac(time * 0.5), t1 = frac(t0 + 0.5);
    float2 g0, g1;
    noiseGrad2((p - velocity * (2.0*t0-1.0)) * 3.1, 611u, g0);
    noiseGrad2((p - velocity * (2.0*t1-1.0)) * 3.1, 611u, g1);
    float fade = 1.0 - smoothstep(0.04, 0.24, footprint);
    return lerp(g0, g1, abs(2.0*t0-1.0)) * (0.012 + 0.05*speed) * fade * saturate(depth/0.04);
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
    if (view < 11.5) {
        // Expand slow currents without losing the 5 m/s upper limit. The
        // exported speed map stays linear for quantitative analysis.
        float v = sqrt(saturate(spd / 5.0));
        return float4(v * v, v, 4.0 * v * (1.0 - v), 1.0);
    }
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
// Local wavenumber + shoaling coefficient. Deep-water fast path (k0*h >= 4.5 => k=k0, Ks=1)
// and a single-tanh dispersion approximation (max error 0.56% vs exact k*tanh(kh)=k0) with the
// shoaling factor evaluated by the exact identity sinh(2kh)=2t/(1-t^2) (no sinh/pow):
//   Ks = (1 + 2kh/sinh(2kh))^-0.5 * tanh(kh)^-0.25
//      = (1 + kh*(1/t - t))^-0.5 * t^-0.25, t = tanh(kh), clamped 0.45..4.0.
// MUST MATCH shaders/swash_sim.slang swWaveDispersionShoal() and Renderer::waveDispersionShoalCpu().
float waveDispersionShoal(float k0, float depth, out float ks) {
    float h = max(depth, 0.02);
    float y = k0 * h;
    if (y >= 4.5) { ks = 1.0; return k0; }
    float t0 = tanh(max(y, 1e-4));
    float corr = 1.0 + t0 * (1.0 - t0) * (0.14227804 + 0.13773981 * t0);
    float kl = k0 * corr / sqrt(max(t0, 1e-5));
    float kh = kl * h;
    if (kh >= 4.5) { ks = 1.0; return kl; }
    float tk = max(tanh(kh), 1e-4);
    float base = max(1.0 + kh * (1.0 / tk - tk), 0.01);
    ks = clamp((1.0 / sqrt(base)) * (1.0 / sqrt(sqrt(tk))), 0.45, 4.0);
    return kl;
}
// Shared spectral wave field evaluator (WaveUB). Returns free-surface elevation [m] and writes
// true horizontal gradient (dEta/dx, dEta/dz), crest proxy and depth-limited breaking gate.
// pixFoot > 0 applies per-component footprint anti-aliasing for fragment normals.
// MUST MATCH shaders/swash_sim.slang loadCell() ghost boundary and Renderer::evalWaveHeightCpu().
float oceanWaveField(float2 p, float t, float depth, float pixFoot,
                     out float2 grad, out float crest, out float foamBreak) {
    int n = int(u.wave.hdr[0].x + 0.5);
    float chopA = 0.55 * clamp(u.wave.hdr[2].w, 0.0, 2.0);
    float fade = smoothstep(0.0, 0.55, max(depth, 0.0)) * smoothstep(-0.02, 0.22, depth);
    float depthEff = max(depth, 0.02);
    float2 gDisp = float2(0.0, 0.0);
    float2 gShort = float2(0.0, 0.0);
    float h = 0.0;
    float cr = 0.0;
    float sumA = 0.0;
    for (int i = 0; i < 10; i++) {
        if (i >= n) break;
        float4 A = u.wave.compA[i];
        float amp = A.w;
        if (amp <= 1e-4) continue;
        float4 B = u.wave.compB[i];
        bool displaced = (B.w < 3.5);
        float Ldeep = B.z;
        if (pixFoot > 0.0 && pixFoot > Ldeep * 1.2) continue;
        float ks;
        float kl = waveDispersionShoal(A.z, depthEff, ks);
        float aEff = amp * ks * fade;
        float ph = B.x * t - kl * (A.x * p.x + A.y * (p.y - WAVE_Z0)) + B.y;
        float s = sin(ph), c = cos(ph);
        float aa = 1.0;
        if (pixFoot > 0.0) {
            float Ll = TAU / max(kl, 1e-4);
            aa = exp(-pow(pixFoot / max(Ll, 1e-4), 1.6) * 1.2);
            if (aa < 1e-4) continue;
        }
        float2 gComp = -aEff * kl * float2(A.x, A.y) * (c + chopA * cos(2.0 * ph)) * aa;
        if (displaced) {
            sumA += aEff;
            h += aEff * s * (1.0 + chopA * c);
            gDisp += gComp;
            cr += aEff * (0.5 + 0.5 * s) * aa;
        } else {
            gShort += gComp;
        }
    }
    float lim = 0.78 * max(depth, 0.05);
    float cap = (sumA > lim) ? lim / max(sumA, 1e-4) : 1.0;
    h *= cap; gDisp *= cap; cr *= cap;
    float2 g = gDisp + gShort;
    grad = g;
    crest = cr;
    float steep = length(g);
    float depthGate = (1.0 - smoothstep(0.35, 3.2, depth)) * smoothstep(0.015, 0.25, depth);
    foamBreak = smoothstep(0.055, 0.22, steep) * depthGate;
    return h;
}
float oceanWaveHeight(float2 p, float t, float swell, float depth,
                      Texture2D<float> hmap, SamplerState smp,
                      out float2 grad, out float crest, out float foamBreak) {
    return oceanWaveField(p, t, depth, 0.0, grad, crest, foamBreak);
}

// ---------------------------------------------------------------- shadow map
[[vk::binding(30, 0)]] SamplerComparisonState shadowSampler;

float shadowFactor(float3 wp, float ndl, Texture2D<float> shadowTex) {
    float4 sp = sunWorldToClip(wp);
    float3 ndc = sp.xyz / sp.w;
    float2 uv = ndc.xy * 0.5 + 0.5;
    float2 edge = min(uv, 1.0 - uv);
    float strength = u.p5.w * smoothstep(0.0, 0.04, min(edge.x, edge.y));
    if (strength <= 0.0 || ndc.z <= 0.0 || ndc.z >= 1.0) return 1.0;
    // At grazing angles one texel on a receiver spans several texels
    // in light-space depth. Bound tan(theta) at silhouettes.
    float cosine = saturate(ndl);
    float slope = sqrt(max(0.0, 1.0 - cosine * cosine)) / max(cosine, 0.10);
    float z = ndc.z - u.p7.x - u.p7.z * slope;
    // Four bilinear comparison taps. Compare depths before filtering for
    // smooth sub-texel coverage at silhouettes, including shallow sun angles.
    float2 d = float2(0.75, 0.75) * u.p7.y;
    float lit = shadowTex.SampleCmpLevelZero(shadowSampler, uv + d, z);
    lit += shadowTex.SampleCmpLevelZero(shadowSampler, uv - d, z);
    d.x = -d.x;
    lit += shadowTex.SampleCmpLevelZero(shadowSampler, uv + d, z);
    lit += shadowTex.SampleCmpLevelZero(shadowSampler, uv - d, z);
    return lerp(1.0, 0.25 * lit, strength);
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
// Standard GGX microfacet specular BRDF with slope width alpha directly (alpha = sqrt(mss)).
float ggxSpecAlpha(float3 N, float3 L, float3 V, float alpha) {
    float3 H = normalize(L + V);
    float nh = saturate(dot(N, H));
    float a = max(alpha, 0.01);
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
    float3 dry = lerp(float3(0.60, 0.54, 0.45), float3(0.74, 0.66, 0.55), n1);
    dry *= 0.93 + 0.14 * n2;
    float3 wetC = dry * float3(0.57, 0.56, 0.54);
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

// In-water scattered radiance (two-stream asymptotic upwelling, with a separate underwater
// readability gain so the water column stays legible without inflating the surface scatter).
// dir = propagation/view direction through the water column (up = +Y). skyAmb is average sky
// radiance (E_sky / pi).
// Snell's law for the downwelling solar beam at a locally flat interface.
// Returns the direction *towards* the apparent sun in the water.
float3 waterSunDir(float3 L) {
    float2 horizontal = L.xz / 1.333;
    return float3(horizontal.x, sqrt(saturate(1.0 - dot(horizontal,horizontal))), horizontal.y);
}

static const float UW_READ_GAIN = 8.0;
float3 waterBodyRadiance(float3 dir, float3 sunRad, float3 skyAmb) {
    float3 E_sky = max(skyAmb, float3(0.0)) * PI;
    float up = saturate(dir.y * 0.5 + 0.5);
    // Reserve a share of the solar scatter for the forward lobe. Normalized
    // Henyey-Greenstein relative to isotropic, g matches waterMediumOptics().
    float3 beam = waterSunDir(u.sunDir.xyz);
    const float g = 0.75;
    float d = max(1.0 + g*g - 2.0*g * dot(dir, beam), (1.0-g)*(1.0-g));
    float phase = (1.0-g*g) * rsqrt(d) / d;
    float cloud = saturate(u.p18.z) * smoothstep(0.32, 0.95, u.p3.w);
    float3 Ed = sunRad * saturate(u.sunDir.y) * exp(-cloud * (1.8 + 1.3 * saturate(u.sunDir.y)));
    float3 L = (Ed * lerp(1.0,phase,0.10) + E_sky * 0.92) * WATER_RRS;
    // Depth of the eye controls ambient illumination of the whole volume.
    // Every background and surface must approach this same directional limit.
    float eyeDepth = max(0.0, u.p1.z - u.camPosTime.y);
    return L * (UW_READ_GAIN * (0.45 + 1.15 * up * up)) * exp(-WATER_KD * eyeDepth);
}
float3 skyAmbientUp(Texture2D<float4> skyTex, SamplerState smp) {
    return skyIrradiance(skyTex, smp, u.sunDir.xyz) / PI;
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

// Approximate focusing by a refracting surface. Two crossed short waves
// modulate the ray bundle's area through the principal curvatures. A finite
// source width, limited gain near folds and footprint filtering keep it stable.
// Project along the in-water sun vector, so the pattern slides with depth.
float causticGain(float2 p, float t, float depth, float footprint) {
    float3 beam = waterSunDir(u.sunDir.xyz);
    float path = depth / beam.y;
    float2 q = p + path * beam.xz;
    float2 wind = u.p12.xy;
    float2 uv = float2(dot(q,wind), dot(q,float2(-wind.y,wind.x)));
    float2 k = float2(6.6, 9.2);
    float2 phase = float2(uv.x + 0.27*uv.y, uv.y - 0.27*uv.x)*k - t*sqrt(gravAccel()*k);
    phase += 1.7 * sin(uv.yx * float2(2.6, 3.9) + t * float2(5.05, -6.19));
    float activity = saturate(sqrt(max(u.p1.w, 0.0) * 0.125) * u.p2.y * 1.8);
    float2 focus = min(path * float2(0.31, 0.40), float2(1.45)) * sin(phase) * activity;
    float area = abs((1.0 - focus.x) * (1.0 - focus.y));
    float softness = 0.12 + 0.055 * path;
    float gain = rsqrt(area*area + softness*softness);
    float visibility = noiseAA(footprint, 3.0) * (1.0 - smoothstep(6.0, 14.0, path));
    return lerp(1.0, clamp(gain, 0.28, 3.2), visibility * activity * 0.72);
}

#include "foam.slang"

// Shared physically-based water-surface shading used by BOTH the beach thin-film sheet
// (terrain.slang) and the ocean/swash surface (ocean.slang), so the film -> shallow swash ->
// spectral ocean layers share identical Fresnel reflection, spectral absorption, volume
// in-scatter, sun glint and bubble-foam shading (no visible layer seams).
//   bedLit       : radiance of the substrate seen through the water column (already lit)
//   depth        : water depth along vertical [m]
//   flow         : depth-averaged horizontal velocity [m/s] (sim state or drift)
//   foamCoverage : [0..1] foam/bubble coverage from simulated concentration or wave breaking
float3 shadeWaterSurfaceCore(float2 p, float3 wp, float3 N, float3 V, float dist, float depth,
                             float2 flow, float foamCoverage, float sedTint, float time,
                             float3 bedLit, float3 sunRad, float3 skyAmb, float3 L, float sh,
                             float planarStrength, float2 uvS,
                             Texture2D<float4> skyTex, SamplerState sampSky,
                             Texture2D<float4> reflTex, SamplerState sampClamp,
                             FoamSample foamState, float2 bubbles, float populationOn, float pixFoot) {
    float3 Nflat = float3(0.0, 1.0, 0.0);
    float cosT = saturate(dot(N, V));
    float F = fresnelDielectric(cosT, 1.0, 1.333);
    float3 E_sky = max(skyAmb, float3(0.0, 0.0, 0.0)) * PI;

    // ---- Snell-refracted path to the bed + two-stream spectral optics
    float3 Vw = refract(-V, N, 1.0 / 1.333);
    float vwy = max(-Vw.y, 0.20);
    float dep = max(depth, 0.0);
    float pathLen = dep / vwy;
    float3 trans = exp(-(WATER_KD * dep + WATER_OPT_C * pathLen));
    float3 Ed = sunRad * max(L.y, 0.0) * sh + E_sky * 0.92;
    // Clear coastal water: spectral RRS plus a small depth-dependent volume-scatter term
    // (Rayleigh/particulate) so shallow water reads turquoise/blue instead of a flat tinted bed.
    float3 R_inf = WATER_RRS * float3(1.10, 1.16, 1.24) + float3(0.004, 0.026, 0.046);
    float3 L_inf = Ed * R_inf * float3(0.88, 1.02, 1.16);
    float3 underwater = bedLit * trans + L_inf * (1.0 - trans);
    underwater += Ed * float3(0.004, 0.043, 0.060) * (1.0 - exp(-dep * 1.35)) * (0.45 + 0.55 * saturate(N.y));
    // w3 submerged bubble column: extinction + scattering changes the water-column term;
    // exact identity when bubbles.x == 0.
    if (bubbles.x > 1e-12 && bubbles.y > 1e-6) {
        underwater = applyBubbleColumn(underwater, bedLit, trans, L_inf, depth, V.y, bubbles);
    }
    // translucent sunlit crests / shallow volume scatter
    float crest = saturate(length(float2(N.x, N.z)) * 2.0) * saturate(0.4 + 0.6 * depth);
    underwater += sunRad * float3(0.020, 0.085, 0.095) * crest * (0.35 + 0.65 * sh) * 0.32;
    // Backlit translucent wave crests (subsurface scattering through thin water lips).
    float backLit = pow(saturate(dot(V, -L) * 0.5 + 0.5), 3.0) * saturate(N.y * 0.4 + 0.4);
    underwater += sunRad * float3(0.035, 0.13, 0.12) * crest * backLit * 0.25 * sh;

    // ---- reflection: physical sky + wave-plane projective planar reflection (6-tap disk)
    float3 R = reflect(-V, N);
    R.y = max(R.y, 0.012);
    R = normalize(R);
    float3 skyRefl = sampleSky(skyTex, sampSky, R);
    float tPlane = (u.p1.z - wp.y) / max(R.y, 0.02);
    // Displace the reflected ray even at mean sea level. Intersecting the
    // tide plane alone yields t=0 there, leaving perfectly flat reflections.
    float3 flatR = float3(-V.x, V.y, -V.z);
    float3 hit = wp + R * clamp(tPlane, -0.2 * dist, 0.2 * dist)
                    + (R - flatR) * min(0.36 * dist, 4.0);
    float4 cq = reflWorldToClip(hit);
    float3 pl = skyRefl;
    if (cq.w > 1e-4 && u.p18.y > 0.0) {
        float2 ndc = cq.xy / cq.w;
        float2 base = ndc * 0.5 + 0.5;
        if (base.x > 0.003 && base.x < 0.997 && base.y > 0.003 && base.y < 0.997) {
            float sig = max(u.wave.hdr[1].w, 0.02);
            float roughMul = clamp(u.p2.w / 0.09, 0.3, 4.0);
            float blur = clamp(0.0009 + 0.0065 * sig * roughMul + dist * 0.000025, 0.0008, 0.018);
            float2 bsc = float2(blur / max(u.camUp.w, 0.1), blur);
            float2 uvC = clamp(base, float2(0.003, 0.003), float2(0.997, 0.997));
            pl = reflTex.SampleLevel(sampClamp, uvC, 0.0).rgb * 0.36;
            for (int k = 0; k < 5; k++) {
                float ang = (float(k) + 0.5) * (TAU / 5.0);
                float2 off = float2(cos(ang), sin(ang)) * bsc;
                float2 uvs = clamp(base + off, float2(0.003, 0.003), float2(0.997, 0.997));
                pl += reflTex.SampleLevel(sampClamp, uvs, 0.0).rgb * 0.128;
            }
        }
    }
    // Planar reflection fades to physical sky reflection near screen edges (avoids clamped
    // edge smear / vertical strip seams in the planar mirror target).
    float2 baseEdge = cq.w > 1e-4 ? (cq.xy / cq.w) * 0.5 + 0.5 : float2(-1.0, -1.0);
    float reflEdge = smoothstep(0.0, 0.08, baseEdge.x) * smoothstep(0.0, 0.08, 1.0 - baseEdge.x)
                   * smoothstep(0.0, 0.08, baseEdge.y) * smoothstep(0.0, 0.08, 1.0 - baseEdge.y);
    float wPl = planarStrength * clamp(u.p18.y, 0.0, 1.0) * (1.0 - 0.22 * (1.0 - exp(-dist * 0.003))) * reflEdge;
    float3 refl = lerp(skyRefl, pl, saturate(wPl));
    float3 col = lerp(underwater, refl, F);

    // ---- direct sun glint: single GGX with Cox-Munk unresolved slope width + fine sparkle
    float ndl = saturate(dot(N, L));
    float roughMulG = clamp(u.p2.w / 0.09, 0.3, 4.0);
    float alphaG = clamp(u.wave.hdr[1].w * roughMulG, 0.02, 0.65);
    float spec = ggxSpecAlpha(N, L, V, alphaG);
    col += sunRad * spec * ndl * sh * F;
    // sparkling facets: tiny sun-aligned glints riding the resolved wave slope; band-limited by
    // the water pixel footprint so far field stays clean (no shimmering noise carpet).
    {
        float3 Hh = normalize(L + V);
        float ndh = saturate(dot(N, Hh));
        float glintFade = exp(-pixFoot * pixFoot * 18.0 * 18.0 * 2.2);
        if (glintFade > 0.02) {
            float2 gp = floor(p * 34.0 + float2(0.6, -0.4) * time);
            float gh = hash21(gp, 671u);
            float gh2 = hash21(gp + float2(7.3, 2.1), 672u);
            float gl = pow(ndh, 120.0) * smoothstep(0.55, 0.95, gh) * (0.35 + 0.65 * gh2);
            col += sunRad * gl * ndl * sh * (0.35 + 0.65 * F) * glintFade * 0.85;
        }
    }

    // ---- foam: layered population optics (default) or legacy scalar lace (A/B) ----
    if (populationOn > 0.5) {
        if (foamState.Ft + foamState.Fr > 1e-7) {
            float covOut;
            col = applyFoamPopulation(col, foamState, p, wp, N, V, L, sh, sunRad, skyAmb,
                                      pixFoot, sedTint, covOut);
        }
    } else if (foamCoverage > 0.001) {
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

// Legacy-compatible wrapper: keeps the original shadeWaterSurface signature/contract for
// callers that do not have foam population state (A/B legacy path and future w1 merges).
float3 shadeWaterSurface(float2 p, float3 wp, float3 N, float3 V, float dist, float depth,
                         float2 flow, float foamCoverage, float sedTint, float time,
                         float3 bedLit, float3 sunRad, float3 skyAmb, float3 L, float sh,
                         float planarStrength, float2 uvS,
                         Texture2D<float4> skyTex, SamplerState sampSky,
                         Texture2D<float4> reflTex, SamplerState sampClamp) {
    FoamSample z = zeroFoamSample();
    return shadeWaterSurfaceCore(p, wp, N, V, dist, depth, flow, foamCoverage, sedTint, time,
                                 bedLit, sunRad, skyAmb, L, sh, planarStrength, uvS,
                                 skyTex, sampSky, reflTex, sampClamp, z, float2(0.0, 0.0), 0.0, 0.05);
}

// Underwater sky background (when the camera is below the free surface). Must equal the
// far-field limit of applyUnderwaterFog() for the same view direction to avoid horizon bands.
float3 underwaterBackground(float3 dir, float3 sunRad, float3 skyAmb) {
    return waterBodyRadiance(dir, sunRad, skyAmb);
}
