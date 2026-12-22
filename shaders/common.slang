// Tideline Engine — shared shader math, noise, sky mapping, ocean & shore functions.
// All patterns are procedural: no textures from disk anywhere.

static const float PI = 3.14159265358979;
static const float TAU = 6.28318530717959;
static const float GRAV = 9.81;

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
    float4 p5;           // x=passMode, y=time, z=orthoScale, w=shadowStrength
    float4 p6;           // x=near, y=far, z=?, w=?
    float4 p7;           // x=shadowBias, y=shadowTexel, z=?, w=?
    float4 p8;           // x=particles.dust, y=particles.spray, z=?, w=?
    float4 p9;           // x=sunEl, y=sunAz, z=mirrorY, w=?
    float4 p10;          // xyz=player feet world pos, w=player speed m/s
    float4 p11;          // xyz=player velocity, w=footstep impulse 0..1
    float4 p12;          // x,y=wind direction xz, z=wading flag (0/1), w=unused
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
static const float3 WATER_SIGMA = float3(0.92, 0.22, 0.13);
// Foam concentration F (state.a, 0..1) -> visual coverage. Bubbles/lace modulate brightness only;
// placement and amount come from the simulated concentration.
float simFoamOpacity(float F) {
    return saturate(F * 4.0);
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

float oceanWaveHeight(float2 p, float t, float swell, float depth,
                      Texture2D<float> hmap, SamplerState smp,
                      out float2 grad, out float crest, out float foamBreak) {
    float shoal = clamp(sqrt(2.1 / (max(depth, 0.03) + 0.50)), 0.55, 2.0);
    float fade = smoothstep(0.0, 0.55, depth) * smoothstep(-0.02, 0.22, depth);
    float2 g = float2(0, 0);
    float h = 0.0;
    float cr = 0.0;
    // Primary swell (long, mostly shore-normal)
    {
        float L = 27.0; float A = 0.60 * swell; float k = TAU / L; float w = sqrt(GRAV * k);
        float2 d = normalize(float2(0.06, 1.0));
        float ph = k * dot(d, p) - w * t + 0.35;
        float s = sin(ph); float c = cos(ph);
        // sharpen crests a little (trochoid-like)
        float sharp = 1.0 + 0.35 * c;
        h += A * shoal * fade * s * sharp;
        g += A * shoal * fade * k * d * (c * sharp - 0.35 * s * s);
        cr += A * shoal * fade * (0.5 + 0.5 * s);
    }
    // Secondary waves
    {
        float L = 16.5; float A = 0.30 * swell; float k = TAU / L; float w = sqrt(GRAV * k);
        float2 d = normalize(float2(-0.24, 1.0));
        float ph = k * dot(d, p) - w * t + 1.7;
        float s = sin(ph), c = cos(ph);
        h += A * shoal * fade * s; g += A * shoal * fade * k * d * c; cr += A * shoal * fade * (0.5 + 0.5 * s);
    }
    {
        float L = 9.7; float A = 0.135 * swell; float k = TAU / L; float w = sqrt(GRAV * k);
        float2 d = normalize(float2(0.38, 1.0));
        float ph = k * dot(d, p) - w * t + 0.2;
        float s = sin(ph), c = cos(ph);
        h += A * shoal * fade * s; g += A * shoal * fade * k * d * c; cr += A * shoal * fade * (0.5 + 0.5 * s);
    }
    {
        float L = 6.1; float A = 0.060 * swell; float k = TAU / L; float w = sqrt(GRAV * k);
        float2 d = normalize(float2(-0.5, 1.0));
        float ph = k * dot(d, p) - w * t + 2.9;
        float s = sin(ph), c = cos(ph);
        h += A * shoal * fade * s; g += A * shoal * fade * k * d * c;
    }
    grad = g;
    crest = cr;
    // Free-surface steepness S = |grad eta|. `g` above already includes the depth-shoaling
    // factor and the wetting fade, so no second shoal multiplication is applied. Waves break
    // when S exceeds the depth-limited steepness range (Miche/Stokes ~0.055..0.22 slope) in
    // finite/shoaling depth; `depth` gate is written ascending (portable smoothstep).
    float steep = length(g);
    float depthGate = (1.0 - smoothstep(0.35, 3.2, depth)) * smoothstep(0.015, 0.25, depth);
    float breaking = smoothstep(0.055, 0.22, steep) * depthGate;
    foamBreak = breaking;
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
    float lit = 0.0;
    // 9-tap PCF
    for (int yy = -1; yy <= 1; yy++) for (int xx = -1; xx <= 1; xx++) {
        float2 o = float2(float(xx), float(yy)) * texel * 1.35;
        float d = shadowTex.SampleLevel(smp, uv + o, 0.0).x;
        lit += (z <= d) ? 1.0 : 0.0;
    }
    lit /= 9.0;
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
    float3 dry = lerp(float3(0.50, 0.43, 0.35), float3(0.63, 0.54, 0.43), n1);
    dry *= 0.93 + 0.14 * n2;
    float3 wetC = dry * float3(0.48, 0.47, 0.46);
    float w = saturate(wet);
    w = w * w * (3.0 - 2.0 * w);
    return lerp(dry, wetC, w);
}

// ---------------------------------------------------------------- water surface / underwater
// Spectral absorption and scattering of coastal seawater for in-water view paths [1/m].
static const float3 UW_SIGMA = float3(0.32, 0.080, 0.052);
static const float3 UW_SCATTER = float3(0.020, 0.085, 0.105);

// Free-surface elevation at world xz: analytic swell outside, blended to the simulated swash
// free surface where the solver owns the shallow water.
float waterSurfaceElevation(float2 xz, float t, float sea, float swell,
                            Texture2D<float> hmap, SamplerState smp, Texture2D<float4> swTex) {
    float bed = heightSample(hmap, smp, xz);
    float depth = sea - bed;
    float2 gr; float cr; float fb;
    float wh = oceanWaveHeight(xz, t, swell, depth, hmap, smp, gr, cr, fb);
    float eta = sea + wh;
    float inside; float4 sw = swashSample(swTex, xz, inside);
    if (inside > 0.5) {
        float simH = max(sw.r, 0.0);
        float rectW = swashDomainWeight(xz, 3.0);
        float simW = rectW * (1.0 - smoothstep(SWASH_SIM_D0, SWASH_SIM_D1, simH));
        eta = lerp(eta, bed + simH, simW);
    }
    return eta;
}

float3 underwaterAmbient(float3 dir, float3 sunRad, float3 skyAmb) {
    // Downwelling daylight from the surface, deep teal horizontally, dark toward the bed.
    float up = saturate(dir.y * 0.5 + 0.5);
    float3 base = lerp(float3(0.006, 0.024, 0.036), float3(0.026, 0.105, 0.125), up * up);
    float light = 0.35 * dot(sunRad, float3(0.33, 0.5, 0.17)) + 0.55 * dot(skyAmb, float3(0.33, 0.5, 0.17)) + 0.12;
    return base * light * 2.2;
}

float3 applyUnderwaterFog(float3 col, float3 cam, float3 wp, float3 sunRad, float3 skyAmb) {
    float d = length(wp - cam);
    float3 dir = (wp - cam) / max(d, 1e-4);
    float3 tr = exp(-UW_SIGMA * d);
    return col * tr + underwaterAmbient(dir, sunRad, skyAmb) * (1.0 - tr);
}

// UV-ish lookup of the water column: caustic network projected from the wavy surface.
float3 uwCausticLight(float2 p, float t) {
    float c1 = worley2(p * float2(0.85, 1.05) + float2(0.12 * t, -0.08 * t), 731u);
    float c2 = worley2(p * float2(1.45, 1.80) + float2(-0.09 * t, 0.14 * t), 732u);
    float c3 = worley2(p * float2(2.60, 2.35) + float2(0.06 * t, 0.11 * t), 733u);
    float c = pow(saturate(1.0 - (c1 * 0.55 + c2 * 0.45 + c3 * 0.20) * 0.80), 3.0) * 2.6;
    return float3(0.62, 0.95, 0.88) * (0.55 + 0.95 * c);
}

// Underwater sky background (when the camera is below the free surface).
float3 underwaterBackground(float3 dir, float3 sunRad, float3 skyAmb) {
    float3 c = underwaterAmbient(dir, sunRad, skyAmb);
    // faint sun glow through the surface overhead
    float up = saturate(dir.y);
    c += sunRad * float3(0.06, 0.16, 0.15) * pow(up, 6.0) * 0.5;
    return c;
}
