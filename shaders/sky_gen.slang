// Sky equirectangular HDR LUT generator.
// Layered, spectral atmosphere: 10 wavelength bands (400..760 nm) converted to linear sRGB
// through CIE 1931 colour matching weights.  Altitude-resolved gas/aerosol populations:
//   - N2/O2 molecular Rayleigh scattering (lambda^-4, scale height 8 km)
//   - marine/continental aerosol particles (boundary layer 1.2 km with hygroscopic water-vapour
//     growth, free-troposphere 5 km tail, stratospheric Junge layer at 20 km; Mie lambda^-1.3)
//   - ozone Chappuis absorption layer (tent profile 10..36 km, peak 23 km)
//   - multiple scattering approximation (second-order Rayleigh-weighted ambient)
// The cached LUT contains atmosphere only. Animated clouds and their solar
// transmittance are evaluated at native resolution in sky.slang.
#include "common.slang"

[[vk::binding(1, 0)]] RWTexture2D<float4> skyOut;

static const float R_PLANET = 6371000.0;
static const float H_ATMO = 100000.0;
static const float SKY_SCALE = 1.0;

// 10 spectral bands (400..760 nm) integrated from CIE 1931 2-deg CMFs into linear sRGB,
// energy-normalised per channel (constant spectrum -> white). Wavelengths [nm] at band centres.
static const float LAM_NM[10] = { 415.0, 445.0, 475.0, 505.0, 535.0, 565.0, 597.5, 635.0, 680.0, 732.5 };
// Rayleigh beta_R = beta550*(550/lambda)^4, beta550 = 1.355e-5 1/m
static const float SR_B[10] = { 4.180206e-5, 3.161914e-5, 2.435654e-5, 1.906446e-5, 1.513474e-5,
                                1.216736e-5, 9.728333e-6, 7.625971e-6, 5.799017e-6, 4.306848e-6 };
// Aerosol/marine Mie beta_M = betaM550*(550/lambda)^1.3; tau_M550 = 0.04 at sky.haze = 0.55
static const float SM_B[10] = { 3.057348e-5, 2.792154e-5, 2.565108e-5, 2.368801e-5, 2.197594e-5,
                                2.047125e-5, 1.903567e-5, 1.758739e-5, 1.608962e-5, 1.460688e-5 };
// Ozone Chappuis absorption (tent profile 10..36 km, peak 23 km)
static const float SO3_B[10] = { 1.0e-8, 2.5e-8, 9.0e-8, 3.5e-7, 9.5e-7, 1.6e-6, 1.8e-6, 5.5e-7, 9.0e-8, 1.5e-8 };
// sRGB colour-matching weights (CIE-1931 CMF integrated per band, channel sums = 1)
static const float WR_B[10] = { 0.020181, 0.038361, -0.053305, -0.168314, -0.148329, 0.170405, 0.606253, 0.458763, 0.073457, 0.002528 };
static const float WG_B[10] = { -0.022681, -0.054238, 0.037033, 0.234411, 0.426296, 0.338223, 0.090659, -0.039849, -0.009513, -0.000341 };
static const float WB_B[10] = { 0.174862, 0.556901, 0.342244, 0.050127, -0.040782, -0.047968, -0.027760, -0.006905, -0.000697, -0.000022 };

// (i/16)^2.4 height-quadrature fractions for the 16-step view ray (constant table avoids pow).
static const float SKY_S24[17] = { 0.0000000, 0.0012886, 0.0068012, 0.0179971, 0.0358968,
    0.0613254, 0.0949894, 0.1375141, 0.1894646, 0.2513588, 0.3236772, 0.4068689,
    0.5013569, 0.6075417, 0.7258039, 0.8565073, 1.0000000 };

float phaseRayleigh(float c) { return (3.0 / (16.0 * PI)) * (1.0 + c * c); }
float phaseMie(float c, float g) {
    float g2 = g * g;
    return (1.0 - g2) / (4.0 * PI * pow(max(1.0 + g2 - 2.0 * g * c, 1e-4), 1.5));
}
// Ozone Chappuis layer: tent profile 10..36 km, peak at 23 km.
float ozoneDensity(float h) {
    return max(0.0, 1.0 - abs(h - 23000.0) / 13000.0);
}
// Aerosol particle density: humid marine boundary layer (hygroscopic growth near surface) +
// free troposphere + stratospheric Junge layer.
float aerosolDensity(float h) {
    float bl = exp(-h / 1200.0) * (1.0 + 0.65 * exp(-h / 2500.0));
    float ft = 0.22 * exp(-h / 5000.0);
    float dz = (h - 20000.0) / 6500.0;
    float st = 0.035 * exp(-dz * dz);
    return bl + ft + st;
}

// Geometry-only optical depth integrals along a ray through the layered atmosphere:
// x = Rayleigh column, y = aerosol column, z = ozone column (water-vapour column unused).
float4 lightColumns(float3 pos, float3 sd) {
    float b = dot(pos, sd);
    float c = dot(pos, pos) - (R_PLANET + H_ATMO) * (R_PLANET + H_ATMO);
    float disc = b * b - c;
    float tmax = max(-b + sqrt(max(disc, 0.0)), 0.0);
    float3 acc = float3(0, 0, 0);
    const int N = 8;
    float s0 = 0.0;
    for (int i = 0; i < N; i++) {
        float u1 = float(i + 1) / float(N);
        // u^3.5 = u^3 * sqrt(u) (avoids 128 pow() per pixel)
        float s1 = tmax * (u1 * u1 * u1 * sqrt(u1));
        float ds = s1 - s0;
        float3 q = pos + sd * (0.5 * (s0 + s1));
        float h = max(length(q) - R_PLANET, 0.0);
        acc.x += exp(-h / 8000.0) * ds;
        acc.y += aerosolDensity(h) * ds;
        acc.z += ozoneDensity(h) * ds;
        s0 = s1;
    }
    return float4(acc, 0.0);
}

float3 spectralToRgb10(float l[10]) {
    float3 rgb = float3(0.0, 0.0, 0.0);
    for (int b = 0; b < 10; b++) {
        rgb.x += l[b] * WR_B[b];
        rgb.y += l[b] * WG_B[b];
        rgb.z += l[b] * WB_B[b];
    }
    return rgb;
}

float3 atmosphere(float3 dir, float3 sunDir, float3 sunColorTop, float sunI, float hazeMul) {
    float3 ro = float3(0.0, 4.0, 0.0);
    float3 roc = float3(0.0, R_PLANET + ro.y, 0.0);
    float3 sd = sunDir;
    float up = dir.y;

    float b = dot(roc, dir);
    float cA = dot(roc, roc) - (R_PLANET + H_ATMO) * (R_PLANET + H_ATMO);
    float discA = b * b - cA;
    float tmax = 4.0e6;
    if (discA > 0.0) tmax = min(tmax, -b + sqrt(discA));

    const int STEPS = 16;
    float sumR[10]; float sumM[10]; float sumIso[10]; float trans[10];
    for (int b6 = 0; b6 < 10; b6++) { sumR[b6] = 0.0; sumM[b6] = 0.0; sumIso[b6] = 0.0; trans[b6] = 1.0; }

    float cosS = dot(dir, sd);
    float pR = phaseRayleigh(cosS);
    // droplet/aerosol Mie phase: tight forward lobe + broad scattering skirt
    float pM = 0.68 * phaseMie(cosS, 0.76) + 0.32 * phaseMie(cosS, 0.28);
    float haze = hazeMul;

    float s0 = 0.0;
    for (int i = 0; i < STEPS; i++) {
        float s1 = tmax * SKY_S24[i + 1];
        float ds = s1 - s0;
        float3 p = roc + dir * (0.5 * (s0 + s1));
        float h = max(length(p) - R_PLANET, 0.0);
        float dR = exp(-h / 8000.0);
        float dM = aerosolDensity(h);
        float dO = ozoneDensity(h);
        float4 col = lightColumns(p, sd);
        float iR = col.x, iM = col.y * haze, iO = col.z;
        // second-order (diffuse) source uses softened optical depths
        float iR2 = col.x * 0.62, iM2 = col.y * haze * 0.72, iO2 = col.z * 0.75;
        for (int b6 = 0; b6 < 10; b6++) {
            float tl = exp(-(SR_B[b6] * iR + SM_B[b6] * iM * 1.06 + SO3_B[b6] * iO));
            float tl2 = exp(-(SR_B[b6] * iR2 + SM_B[b6] * iM2 * 1.06 + SO3_B[b6] * iO2));
            sumR[b6] += trans[b6] * tl * dR * ds;
            sumM[b6] += trans[b6] * tl * dM * ds;
            sumIso[b6] += trans[b6] * tl2 * (dR * 0.72 + dM * 0.28) * ds;
            float ext = SR_B[b6] * dR + SM_B[b6] * haze * 1.06 * dM + SO3_B[b6] * dO;
            trans[b6] *= exp(-ext * ds);
        }
        s0 = s1;
    }

    // Spectral radiance per band: single scattering (Rayleigh + Mie aerosol particles) plus
    // multiple scattering calibrated to E_diff/E_dir(G) ~ 0.16 at 45 deg sun.
    float Lb[10];
    for (int b6 = 0; b6 < 10; b6++) {
        float single = sumR[b6] * SR_B[b6] * pR + sumM[b6] * SM_B[b6] * haze * pM;
        float rB = SR_B[b6] / 1.355e-5;
        // Multiple scattering: warm at horizon (power 1, avoids green-yellow sunset band) and
        // Rayleigh-blue overhead (power 2), calibrated against hemisphere integration to
        // E_diff/E_dir(G) = 0.17 at 45 deg solar elevation (scale 0.33 of the original trial).
        float fH = smoothstep(0.03, 0.28, up);
        float msK = lerp(rB * 1.65e-7, rB * rB * 8.943e-7, fH)
                  + SM_B[b6] * haze * lerp(0.0099, 0.02475, fH);
        float ms = sumIso[b6] * msK;
        Lb[b6] = sunI * SKY_SCALE * (single + ms);
    }
    float3 rgb = spectralToRgb10(Lb);
    return max(rgb * sunColorTop, float3(0.0, 0.0, 0.0));
}

[shader("compute")]
[numthreads(8, 8, 1)]
void sky_gen_main(uint3 id : SV_DispatchThreadID) {
    uint W = uint(u.p9.x);
    uint H = uint(u.p9.y);
    // The lower hemisphere is an attenuated horizon fallback. Evaluate its
    // spectrum once per longitude, keeping a fixed elevation even near nadir.
    uint firstLower = (H + 1u) / 2u;
    if (id.x >= W || id.y >= H || id.y > firstLower) return;
    float2 uv = (float2(id.xy) + 0.5) / float2(float(W), float(H));
    bool lower = id.y == firstLower;
    if (lower) uv.y = 0.5 - 0.0015 / PI;
    float3 dir = equirectToDir(uv);
    float3 col = atmosphere(dir, u.sunDir.xyz, u.sunColor.rgb, u.sunDir.w, u.p3.z);
    if (lower) {
        float4 horizon = float4(min(col * 0.82, 30000.0), 1.0);
        for (uint y = firstLower; y < H; ++y) skyOut[uint2(id.x, y)] = horizon;
    } else {
        skyOut[id.xy] = float4(min(col, 30000.0), 1.0);
    }
}
