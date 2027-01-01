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
    float4 p5;           // x=passMode, y=open ocean, z=shore.capillary [m], w=shadowStrength
    float4 p6;           // x=near, y=channel stage at eye or tide, z=debug view, w=submerged
    float4 p7;           // x=shadowBias, y=inverse atlas width, z=sun page pitch or zero, w=foam population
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
    float4 p18;          // x=short-wave slope variance, y=planar reflections, z=precipitation, w=snow fraction
    float4 p19;          // wind response, near texel (m), depth range (m), tan(solar radius)
    float4 shadowTile[3]; // offset xy, relative scale, texel pitch (m)
    float4 weather;       // grid blend, model time, mean extinction, fractional model time
    // xyz Planck bands. Spare w channels store [0] salt extinction in 1/m,
    // [1] litter density, [2] diffuse light sweeps, [3] droplet radius in µm.
    // [6] diffuse quality and [7:8] size of the reduced lighting buffer.
    float4 skyWeight[10];
    float4 waterBeam;     // beam loss per metre, red index
    float4 waterDiffuse;  // diffuse loss per metre, green index
    float4 waterReturn;   // asymptotic reflectance per sr, blue index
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
    float beta = 0.00055 + u.skyWeight[0].w;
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
float3 clearSkyIrradiance(Texture2D<float4> skyTex, SamplerState smp, float3 sunDir) {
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
// Alpha in the opaque HDR target carries the part of radiance to leave
// alone during local diffuse exchange. With source-over blending, adding
// a water layer or spray of opacity A reduces the receiver by (1-A).
float protectedLight(float3 indirect, float3 total) {
    if (u.skyWeight[6].w <= 0.0) return 1.0;
    const float3 y = float3(0.2126,0.7152,0.0722);
    return 1.0 - saturate(dot(indirect,y)/max(dot(total,y),1e-4));
}

// Downward diffuse flux through an unresolved cloud deck. Treat the
// projected cover as a mixture of clear and cloudy columns. A triangular
// condensate profile occupies a larger fraction of the slab as gaps close.
// This hemispheric estimate needs no extra sky or weather texture reads.
float3 skyIrradiance(Texture2D<float4> skyTex, SamplerState smp, float3 sunDir) {
    float3 clear = clearSkyIrradiance(skyTex,smp,sunDir);
    float cover = saturate(u.p3.w);
    float depth = u.p15.y-u.p15.x;
    if (cover < 0.002 || depth <= 10.0) return clear;
    // The live atmosphere already divides its area-mean optical depth
    // by slab depth and cloud fraction. Its mean extinction needs no
    // additional fill factor. Use the solver's liquid asymmetry in that
    // limit and the first moment of the two HG lobes for manual clouds.
    float live = saturate(u.weather.x);
    float tau = lerp(0.5*cover*depth*max(u.p16.x,0.0),depth*max(u.weather.z,0.0),live);
    float g = lerp(0.72*clamp(u.p16.y,0.0,0.95)-0.28*0.22,0.85,live);
    // Conservative two-stream limit b=(1-g)/2 and T_diffuse=1/(1+b*tau).
    float bt = 0.5*(1.0-g)*tau;
    float mu = saturate(sunDir.y);
    float beam = exp(-tau/max(mu,1e-4));
    // Integrate the direct beam's first collision over depth. The
    // unscattered beam belongs to the local shadowed sun term.
    float source = max(0.0,0.5*(1.0+mu)*(1.0-beam)-bt*beam);
    float3 diffuse = (clear + sunLightRadiance()*(mu*source))/(1.0+bt);
    return lerp(clear,diffuse,cover);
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
// The CPU integrates the source spectrum, complex water absorption,
// scattering and seawater indices once per medium change.
#define WATER_SIGMA (u.waterBeam.rgb)
#define WATER_OPT_C (u.waterBeam.rgb)
#define WATER_KD (u.waterDiffuse.rgb)
#define WATER_RRS (u.waterReturn.rgb)
#define WATER_IOR (u.waterDiffuse.w)
// Foam concentration F (state.a, 0..1) -> visual coverage. Bubbles/lace modulate brightness only;
// placement and amount come from the simulated concentration.
float simFoamOpacity(float F) {
    // concentrate diffuse solver foam into dense whitewater cores with lacy edges
    return smoothstep(0.10, 0.36, F);
}
float swashInside(float2 xz) {
    if (u.p5.y > 0.5) return 0.0;
    float2 s0 = step(float2(SWASH_X0, SWASH_Z0), xz);
    float2 s1 = step(xz, float2(SWASH_X1, SWASH_Z1));
    return s0.x * s0.y * s1.x * s1.y;
}
// 1 well inside the sim rect, fading to 0 across `band` metres at the boundary; 0 outside.
float swashDomainWeight(float2 xz, float band) {
    if (u.p5.y > 0.5) return 0.0;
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
                     out float2 grad, out float crest, out float foamBreak,
                     float3 footprint, out float4 breaking) {
    // First two vertical acceleration moments and their quadrature,
    // weighted by the same bands as the surface. An unresolved band
    // contributes no breaking location at the current footprint.
    float4 moment = 0.0;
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
        if (pixFoot > 0.0 && footprint.z > Ldeep*1.2) continue;
        float ks;
        float kl = waveDispersionShoal(A.z, depthEff, ks);
        float aEff = amp * ks * fade;
        float ph = B.x * t - kl * (A.x * p.x + A.y * (p.y - WAVE_Z0)) + B.y;
        float aa = 1.0;
        if (pixFoot > 0.0) {
            // Gaussian approximation to the pixel box. Integrate each
            // component along its own direction at grazing angles.
            float projected = dot(footprint.xy,A.xy);
            float variance = footprint.z*footprint.z + projected*projected;
            aa = exp(-variance*kl*kl*(1.0/24.0));
            if (aa < 1e-4) continue;
        }
        float s = sin(ph), c = cos(ph);
        float harmonic = chopA * aa*aa*aa;
        float2 gComp = -aEff * kl * A.xy * (c + harmonic*(2.0*c*c-1.0)) * aa;
        // For eta = a(sin(ph) + b/2 sin(2ph)), -eta''/g measures
        // unloading of the crest. The last component is its phase rate.
        float force = aa*aEff*A.z;
        moment += float4(force*s*(1.0+4.0*harmonic*c), force*(c+2.0*harmonic*(2.0*c*c-1.0)),
            0.5*force*force*(1.0+4.0*harmonic*harmonic),
            force*force*B.x*(1.0+8.0*harmonic*harmonic));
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
    breaking = moment * float4(cap,cap,cap*cap,cap*cap);
    return h;
}
// Keep the original entry point. Vertex, camera and collision callers
// require no moment or footprint calculations for an unfiltered point.
float oceanWaveField(float2 p, float t, float depth, float pixFoot,
                     out float2 grad, out float crest, out float foamBreak) {
    float4 unused;
    return oceanWaveField(p,t,depth,pixFoot,grad,crest,foamBreak,
                          float3(0,0,pixFoot),unused);
}

float oceanWaveHeight(float2 p, float t, float swell, float depth,
                      Texture2D<float> hmap, SamplerState smp,
                      out float2 grad, out float crest, out float foamBreak) {
    return oceanWaveField(p, t, depth, 0.0, grad, crest, foamBreak);
}

// ---------------------------------------------------------------- shadow map
[[vk::binding(30, 0)]] SamplerComparisonState shadowSampler;
[[vk::binding(33, 0)]] Texture2D<float> sunPageDepth;
[[vk::binding(34, 0)]] ByteAddressBuffer sunPageTable;

// Map a point in the finest projection into a tile. The offset accounts for
// independent texel-snapped focus positions in each clipmap.
float4 sunTile(int k) {
    if (k==0) return float4(0,0,1,u.p19.y);
    if (k==1) return u.shadowTile[0];
    if (k==2) return u.shadowTile[1];
    return u.shadowTile[2];
}

float filterSunDepth(float2 uv, float texel, float dist, float pitch,
                     float2 slope, Texture2D<float> shadowTex) {
    float zStep=pitch/u.p19.z;
    // A local estimate of the blocker distance sets the cone of the solar
    // disk. A contact stays sharp. Empty texels do not widen the filter.
    float occluder=shadowTex.Load(int3(int2(uv/texel),0));
    float separation=max(0.0,dist-occluder)*u.p19.z;
    float r=clamp(0.55*separation*u.p19.w/pitch,0.48,3.0);
    // Bilinear depth comparisons need up to one more texel of slope bias
    // after shifting the comparison plane to each tap. The blend starts
    // well inside the tile so these taps never reach a neighbouring tile.
    float z=dist-u.p7.x-zStep*(0.22+0.96*length(slope));
    float2 d=float2(r,r);
    float2 dz=float2(dot(slope,d),dot(slope,float2(-r,r)))*zStep;
    float lit=shadowTex.SampleCmpLevelZero(shadowSampler,uv+texel*d,z+dz.x);
    lit+=shadowTex.SampleCmpLevelZero(shadowSampler,uv-texel*d,z-dz.x);
    d.x=-d.x;
    lit+=shadowTex.SampleCmpLevelZero(shadowSampler,uv+texel*d,z+dz.y);
    lit+=shadowTex.SampleCmpLevelZero(shadowSampler,uv-texel*d,z-dz.y);
    return lit*0.25;
}

float sampleSunTile(int k, float2 xy, float dist, float pitch, float2 slope,
                    Texture2D<float> shadowTex) {
    float2 center=float2(0.25+0.5*(k&1),0.25+0.5*(k>>1));
    return filterSunDepth(center+xy*0.25,u.p7.y,dist,pitch,slope,shadowTex);
}

// Match SunPages::Table. Keep the texel centres of each view fixed in
// light space. Four guard texels cover every bilinear search footprint.
float sampleSunPage(float3 ndc, float2 slope, out float weight) {
    weight = 0.0;
    float4 base = asfloat(sunPageTable.Load4(0));
    float2 coord = (ndc.xy*base.x+base.yz)/248.0;
    if (any(coord<0) || any(coord>=136)) return 0;
    uint id = uint(coord.y)*136u + uint(coord.x);
    uint entry = (sunPageTable.Load(16u+4u*(id>>2))>>((id&3u)*8u))&255u;
    if (entry==0u) return 0;
    uint slot = entry-1u;
    float2 p = frac(coord)*248.0;
    float2 border = min(p,248.0-p);
    weight = smoothstep(0.0,6.0,min(border.x,border.y));
    float2 uv = (float2(slot&7u,slot>>3)*256.0+4.0+p)/2048.0;
    return filterSunDepth(uv,1.0/2048.0,ndc.z,base.w,slope,sunPageDepth);
}

float sunVisibility(float3 wp, float2 slope, Texture2D<float> shadowTex) {
    if (u.p5.w<=0.0 || u.sunDir.y<=0.0) return 1.0;
    float3 ndc=sunWorldToClip(wp).xyz;
    if (ndc.z<=0.0 || ndc.z>=1.0) return 1.0;
    // Coarsest extent is 224 m. A four-texel guard band at the minimum
    // supported tile size (256 px) prevents atlas leakage for wide filters.
    float2 outer=ndc.xy*u.shadowTile[2].z+u.shadowTile[2].xy;
    if (max(abs(outer.x),abs(outer.y))>=0.96) return 1.0;
    float fine=0, coverage=0;
    if (u.p7.z>0.0) {
        fine=sampleSunPage(ndc,slope,coverage);
        if (coverage>=1.0) return lerp(1.0,fine,u.p5.w);
    }
    int k=0;
    float2 xy=ndc.xy;
    if (max(abs(xy.x),abs(xy.y))>=0.96) {
        xy=ndc.xy*u.shadowTile[0].z+u.shadowTile[0].xy;
        k=1;
        if (max(abs(xy.x),abs(xy.y))>=0.96) {
            xy=ndc.xy*u.shadowTile[1].z+u.shadowTile[1].xy;
            k=2;
            if (max(abs(xy.x),abs(xy.y))>=0.96) {
                xy=outer;
                k=3;
            }
        }
    }
    float lit=sampleSunTile(k,xy,ndc.z,sunTile(k).w,slope,shadowTex);
    float edge=max(abs(xy.x),abs(xy.y));
    if (edge>0.78) {
        float next=1.0;
        if (k<3) {
            float4 tile=sunTile(k+1);
            next=sampleSunTile(k+1,ndc.xy*tile.z+tile.xy,ndc.z,tile.w,slope,shadowTex);
        }
        lit=lerp(lit,next,smoothstep(0.78,0.96,edge));
    }
    return lerp(1.0,lerp(lit,fine,coverage),u.p5.w);
}

float shadowOnPlane(float3 wp,float3 N,Texture2D<float> shadowTex) {
    float c=dot(u.sunDir.xyz,N);
    float2 slope=float2(dot(N,u.sunVP_R0.xyz),dot(N,u.sunVP_R1.xyz));
    float invScale=u.p19.y*(0.25/u.p7.y);
    slope*=invScale*sign(c)/max(0.075,abs(c));
    return sunVisibility(wp,slope,shadowTex);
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
    float2 horizontal = L.xz / WATER_IOR;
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
    float eyeDepth = max(0.0, u.p6.y - u.camPosTime.y);
    return L * (UW_READ_GAIN * (0.45 + 1.15 * up * up)) * exp(-WATER_KD * eyeDepth);
}
// Clouds receive light from the clear atmosphere above them. Their
// own returned flux is used only below the slab.
float3 clearSkyAmbientUp(Texture2D<float4> skyTex, SamplerState smp) {
    return clearSkyIrradiance(skyTex,smp,u.sunDir.xyz) / PI;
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
                             FoamSample foamState, float2 bubbles, float populationOn, float pixFoot,
                             bool resolvedPackets = false, float2 slopeVariance = 0) {
    float dep = max(depth,0.0);
    float roughMultiplier = clamp(u.p2.w / 0.09,0.30,4.0);
    // The ocean projects each packet into crosswind and along-wind slope
    // variances. The thin terrain sheet has no packet spectrum.
    float2 widths2 = 0;
    float alpha;
    if (resolvedPackets) {
        widths2 = clamp(2.0*slopeVariance*(roughMultiplier*roughMultiplier),0.021*0.021,0.36);
        alpha = sqrt(0.5*(widths2.x+widths2.y));
    } else {
        float packetStrength = saturate(u.p2.y*1.33)*smoothstep(0.006,0.27,dep);
        float residual = u.wave.hdr[1].w*sqrt(max(0.18,1.0-0.89*packetStrength*packetStrength));
        alpha = clamp(roughMultiplier*lerp(residual,u.wave.hdr[0].z,
                    smoothstep(0.015,0.85,pixFoot)),0.021,0.60);
    }
    float nv = saturate(dot(N,V));
    float cosT = sqrt(nv*nv + alpha*alpha*0.35*(1.0-nv*nv));
    float F = fresnelDielectric(cosT,1.0,WATER_IOR);

    // Spectral round trip to the substrate. Turbid mineral suspension
    // preferentially scatters warmer light and reduces bed visibility.
    float3 Vw = refract(-V,N,1.0/WATER_IOR);
    float pathLen = dep/max(-Vw.y,0.2);
    float3 mineral = saturate(sedTint)*float3(0.38,0.49,0.61);
    float3 trans = exp(-(WATER_KD*dep + WATER_OPT_C*pathLen
                         + mineral*(dep+pathLen)));
    float3 Ed = sunRad*(saturate(L.y)*sh) + skyAmb*(0.92*PI);
    float3 Rinf = lerp(WATER_RRS*float3(1.6,2.2,1.9),
                       float3(0.061,0.054,0.038),saturate(sedTint));
    float3 L_inf = Ed*Rinf;
    float3 underwater = lerp(L_inf,bedLit,trans);
    // Sunlight through the wave face on the side opposite the observer.
    float against = saturate(-dot(V,L));
    float slope = saturate(1.0-N.y);
    float pathScatter = 1.0-exp(-dep*1.9);
    float through = against*against*(0.12+3.0*sqrt(slope))*pathScatter;
    underwater += sunRad*float3(0.003,0.025,0.021)*through*sh;
    if (populationOn > 0.5 && bubbles.x > 1e-9) {
        // Concentrate submerged air in the turbulent wake. Mixing limits
        // its residence time relative to the older surface raft. Filter
        // back to the measured column as the pixel footprint grows.
        float contrast = noiseAA(pixFoot,8.0)*smoothstep(0.0,0.00008,bubbles.x)
                       * smoothstep(0.04,0.60,dot(flow,flow));
        if (contrast>0.001) {
            float2 label = p+0.52*float2(foamState.dx,foamState.dz);
            float2 jet = float2(0.8*label.x-0.6*label.y,0.6*label.x+0.8*label.y);
            float plume = vnoise2(jet*8.0,0xF2138u);
            // Mean square of smooth value noise with uniform taps:
            // 1/4 + (26/35)^2/12.
            bubbles.x *= lerp(1.0,plume*plume*3.378,contrast);
        }
        underwater = applyBubbleColumn(underwater,trans,Ed,dep,-Vw.y,bubbles);
    }

    // Reflection from a perturbed interface. Intersect the ray with the
    // mean sea plane and add its angular displacement. A ray caught by
    // the next wave sees diffuse water rather than a stretched sky stripe.
    float3 R = reflect(-V,N);
    float skyVisible = smoothstep(-alpha,alpha,R.y);
    R.y = max(R.y,0.004);
    R = normalize(R);
    float3 skyRefl = sampleSky(skyTex,sampSky,R);
    float3 refl = skyRefl;
    if (u.p18.y>0.0 && planarStrength>0.0) {
        float tPlane = (u.p9.z-wp.y)/max(R.y,0.03);
        float3 flatR = float3(-V.x,V.y,-V.z);
        float offset = dist * lerp(0.36,0.94,smoothstep(7.0,85.0,dist));
        float3 hit = wp + R*clamp(tPlane,-0.16*dist,0.16*dist) + (R-flatR)*offset;
        float4 cq = reflWorldToClip(hit);
        float2 base = cq.xy/max(cq.w,1e-4)*0.5+0.5;
        float2 edges = min(base,1.0-base);
        float edge = smoothstep(0.006,0.09,min(edges.x,edges.y));
        if (cq.w>1e-4 && edge>0.0) {
            float blur = clamp(0.00065 + alpha*0.088 + dist*0.000024,0.0008,0.038);
            float2 kernel = float2(blur/max(u.camUp.w,0.1),blur);
            float2 x = kernel*float2(0.85,0.36);
            float2 y = kernel*float2(-0.36,0.85);
            float3 planar = reflTex.SampleLevel(sampClamp,base+x,0.0).rgb
                          + reflTex.SampleLevel(sampClamp,base-x,0.0).rgb
                          + reflTex.SampleLevel(sampClamp,base+y,0.0).rgb
                          + reflTex.SampleLevel(sampClamp,base-y,0.0).rgb;
            float weight = planarStrength*u.p18.y*edge*(1.0-0.24*smoothstep(15.0,200.0,dist));
            weight *= 1.0 - 0.52*smoothstep(0.07,0.25,alpha);
            refl = lerp(skyRefl,0.25*planar,saturate(weight));
        }
    }
    refl = lerp(lerp(underwater,skyRefl,0.28),refl,skyVisible);
    float3 col = lerp(underwater,refl,F);

    // The direct solar beam and the environment integrate different angles.
    // Solar Fresnel uses incidence at the reflecting facet, V dot H. Use
    // slope-space density and geometric masking for the finite glint width.
    float ndl = saturate(dot(N,L));
    float3 hSum = L+V;
    float3 H = hSum * rsqrt(max(dot(hSum,hSum),1e-8));
    float cosH = saturate(dot(N,H));
    float cos2 = max(cosH*cosH,1e-4);
    float a2 = alpha*alpha;
    float D;
    if (resolvedPackets) {
        // Anisotropic Beckmann density on the resolved tangent plane.
        // Each squared width is twice the corresponding slope variance.
        float3 crosswind = cross(N,float3(u.wave.hdr[2].x,0,u.wave.hdr[2].y));
        float x = dot(crosswind,H);
        float x2 = x*x/max(1e-8,dot(crosswind,crosswind));
        float y2 = max(0.0,1.0-cos2-x2);
        D = exp(-(x2/widths2.x+y2/widths2.y)/cos2)
            /(PI*sqrt(widths2.x*widths2.y)*cos2*cos2);
    } else {
        D = exp((cos2-1.0)/(a2*cos2))/(PI*a2*cos2*cos2);
    }
    float facetF = fresnelDielectric(saturate(dot(H,V)),1.0,WATER_IOR);
    float mask = 2.0*ndl/max(ndl+sqrt(a2+(1.0-a2)*ndl*ndl),1e-6);
    float visibility = mask/(2.0*max(nv+sqrt(a2+(1.0-a2)*nv*nv),1e-6));
    col += sunRad*(D*facetF*visibility*sh*smoothstep(0.0,0.025,nv));

    // Both simulation modes use the same optical response. The scalar
    // tracer has no measured gas volume, so invert the area closure for
    // a single fresh population and use a short back-trace of its flow.
    if (populationOn < 0.5) {
        foamState = zeroFoamSample();
        foamState.Ft = -0.0028*log(max(0.01,1.0-foamCoverage));
        foamState.dx = -flow.x*0.20;
        foamState.dz = -flow.y*0.20;
    }
    if (foamState.Ft + foamState.Fr > 1e-7)
        col = applyFoamPopulation(col,foamState,p,N,L,sh,sunRad,skyAmb,pixFoot,sedTint,H,facetF,nv);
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
