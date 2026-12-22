// Sky equirectangular HDR LUT generator: physically-inspired single-scattering atmosphere + clouds.
#include "common.slang"

[[vk::binding(1, 0)]] RWTexture2D<float4> skyOut;

static const float R_PLANET = 6371000.0;
static const float H_ATMO = 90000.0;
static const float H_R = 8000.0;
static const float H_M = 1400.0;
static const float3 BETA_R = float3(5.8e-6, 13.5e-6, 33.1e-6);
static const float3 BETA_M = float3(9.0e-6, 9.0e-6, 9.0e-6);
static const float BETA_ME = 11.0e-6;

float3 lightOpticalDepth(float3 pos, float3 sd) {
    float b = dot(pos, sd);
    float c = dot(pos, pos) - (R_PLANET + H_ATMO) * (R_PLANET + H_ATMO);
    float disc = b * b - c;
    float tmax = max(-b + sqrt(max(disc, 0.0)), 0.0);
    float3 acc = float3(0, 0, 0);
    const int N = 5;
    float dt = tmax / float(N);
    for (int i = 0; i < N; i++) {
        float3 q = pos + sd * (dt * (float(i) + 0.5));
        float h = max(length(q) - R_PLANET, 0.0);
        acc.x += exp(-h / H_R) * dt;
        acc.y += exp(-h / H_M) * dt;
    }
    return acc; // x: rayleigh depth, y: mie depth
}

float phaseRayleigh(float c) { return (3.0 / (16.0 * PI)) * (1.0 + c * c); }
float phaseMie(float c, float g) {
    float g2 = g * g;
    return (1.0 - g2) / (4.0 * PI * pow(max(1.0 + g2 - 2.0 * g * c, 1e-4), 1.5));
}

float3 cloudLayer(float3 dir, float3 sunDir, float3 sunColor, float sunI, float cover) {
    if (dir.y < 0.003) return float3(0, 0, 0);
    // soft high cloud deck projected onto a plane; wind-stretched broad layers, no hard blocks
    float H = 4600.0;
    float tt = H / max(dir.y, 0.022);
    float2 q = dir.xz * tt / 5200.0;
    float2 p = q * float2(1.0, 1.55) + float2(3.1, 0.7);
    float warp = fbm2(p * 0.45 + float2(1.0, 0.3), 3, 51u);
    float2 pp = p + float2(warp, fbm2(p * 0.45 + 9.0, 3, 52u)) * 1.15;
    float base = fbm2(float2(pp.x * 0.80, pp.y * 1.7), 5, 61u);
    float detail = fbm2(pp * 2.4 + 4.0, 4, 63u);
    float d = base * 0.80 + detail * 0.20;
    float coverT = 0.705 - 0.16 * cover;
    float dens = smoothstep(coverT, coverT + 0.20, d);
    dens *= smoothstep(0.008, 0.16, dir.y) * (1.0 - 0.5 * smoothstep(0.4, 0.98, dir.y));
    float2 toSun = normalize(sunDir.xz + float2(1e-4, 0.0));
    float sunBase = fbm2(float2((pp.x + toSun.x * 0.24) * 0.80, (pp.y + toSun.y * 0.24) * 1.7), 4, 61u);
    float shade = saturate(0.50 + 1.7 * (base - sunBase));
    float cosS = saturate(dot(dir, sunDir));
    float sunAmt = pow(cosS, 2.2);
    float3 warm = sunColor * sunI * (0.50 + 1.25 * pow(cosS, 4.0));
    float3 cool = float3(0.20, 0.25, 0.35) * sunI * 0.62 + float3(0.02, 0.03, 0.055);
    float3 ccol = lerp(cool, warm, saturate(shade * 0.78 + 0.20 * sunAmt));
    ccol += sunColor * sunI * 0.18 * sunAmt * (1.0 - 0.5 * dens);
    return ccol * dens * 0.34;
}

float3 atmosphere(float3 dir, float3 sunDir, float sunI, float3 sunColor, float cloudCover, float hazeMul) {
    float3 ro = float3(0.0, 4.0, 0.0);
    float3 roc = float3(0.0, R_PLANET + ro.y, 0.0);
    float b = dot(roc, dir);
    // outer atmosphere
    float cA = dot(roc, roc) - (R_PLANET + H_ATMO) * (R_PLANET + H_ATMO);
    float discA = b * b - cA;
    float tmax = 1e7;
    if (discA > 0.0) tmax = min(tmax, -b + sqrt(discA));
    bool hitGround = false;
    float cG = dot(roc, roc) - R_PLANET * R_PLANET;
    float discG = b * b - cG;
    if (dir.y < 0.0 && discG > 0.0) {
        float tg = -b - sqrt(discG);
        if (tg > 0.0) { tmax = min(tmax, tg); hitGround = true; }
    }
    const int STEPS = 24;
    float ds = tmax / float(STEPS);
    float3 sumR = float3(0, 0, 0);
    float3 sumM = float3(0, 0, 0);
    float3 trans = float3(1, 1, 1);
    float cosS = dot(dir, sunDir);
    float pR = phaseRayleigh(cosS);
    float pM = phaseMie(cosS, 0.78);
    for (int i = 0; i < STEPS; i++) {
        float3 p = roc + dir * (ds * (float(i) + 0.5));
        float h = max(length(p) - R_PLANET, 0.0);
        float dR = exp(-h / H_R);
        float dM = exp(-h / H_M);
        float3 od = lightOpticalDepth(p, sunDir);
        float3 tl = exp(-(BETA_R * od.x + BETA_ME * od.y));
        sumR += trans * tl * dR * pR * ds;
        sumM += trans * tl * dM * pM * ds;
        trans *= exp(-(BETA_R * dR + BETA_ME * dM) * ds);
    }
    float3 sunRad = sunI * sunColor;
    float3 col = sunRad * (sumR * BETA_R + sumM * BETA_M * 0.92);
    // golden-hour palette: muted blue-teal zenith, warm amber horizon near sun, cool grey away
    float up = saturate(dir.y);
    float2 dxz = normalize(dir.xz + float2(1e-5, 0.0));
    float2 sxz = normalize(sunDir.xz + float2(1e-5, 0.0));
    float sunSide = saturate(dot(dxz, sxz) * 0.5 + 0.5);
    float3 zenith = float3(0.045, 0.095, 0.175) * sunI * 0.80;
    float3 midSky = float3(0.140, 0.215, 0.270) * sunI * 0.62;
    float3 horizonCool = float3(0.310, 0.330, 0.355) * sunI * 0.36;
    float3 horizonWarm = float3(1.12, 0.48, 0.22) * sunI * 0.42;
    float3 horizon = lerp(horizonCool, horizonWarm, smoothstep(0.20, 0.90, sunSide));
    // warm glow lobe hugging the sun azimuth, fading upward
    float glow = pow(sunSide, 5.0) * exp(-up * 5.0);
    horizon += float3(1.12, 0.44, 0.15) * sunI * 0.30 * glow;
    float3 art = lerp(horizon, midSky, smoothstep(0.0, 0.22, up));
    art = lerp(art, zenith, smoothstep(0.16, 0.78, up));
    col = lerp(art, col, 0.16);
    // tight + broad solar aureole, modulated by haze
    col += sunColor * sunI * (0.050 * pow(cosS, 380.0) + 0.010 * pow(cosS, 42.0) + 0.0025 * pow(cosS, 9.0)) * hazeMul;
    // ground/horizon under-color for below-horizon rays (mostly hidden by ocean/terrain)
    if (hitGround || dir.y < 0.0) {
        float3 hz = sunColor * sunI * (0.06 + 0.20 * pow(saturate(cosS), 6.0));
        float3 grd = float3(0.045, 0.040, 0.036) * (0.4 + 0.6 * sunI * 0.05) + hz * 0.55;
        col = lerp(col, grd, smoothstep(0.0, -0.04, dir.y));
    }
    // high clouds (sun-lit warm / dark cool)
    float3 cl = cloudLayer(dir, sunDir, sunColor, sunI, cloudCover);
    col = col + cl * (0.55 + 0.45 * exp(-max(col.r,0.0) * 0.03)) ;
    // clamp to half-float range
    return clamp(col, float3(0.0, 0.0, 0.0), float3(30000.0, 30000.0, 30000.0));
}

[shader("compute")]
[numthreads(8, 8, 1)]
void sky_gen_main(uint3 id : SV_DispatchThreadID) {
    uint W = uint(u.p9.x);
    uint H = uint(u.p9.y);
    if (id.x >= W || id.y >= H) return;
    float2 uv = (float2(id.xy) + 0.5) / float2(float(W), float(H));
    float3 dir = equirectToDir(uv);
    float3 col = atmosphere(dir, u.sunDir.xyz, u.sunDir.w, u.sunColor.rgb, u.p3.w, u.p3.z);
    skyOut[id.xy] = float4(col, 1.0);
}
