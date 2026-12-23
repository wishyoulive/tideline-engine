// Sky equirectangular HDR LUT generator.
// Layered, spectral atmosphere: 6 wavelength bands (440..690 nm) converted to linear sRGB
// through CIE 1931 colour matching weights.  Altitude-resolved gas/aerosol populations:
//   - N2/O2 molecular Rayleigh scattering (lambda^-4, scale height 8 km)
//   - marine/continental aerosol particles (boundary layer 1.2 km with hygroscopic water-vapour
//     growth, free-troposphere 5 km tail, stratospheric Junge layer at 20 km; Mie lambda^-1.3)
//   - ozone Chappuis absorption layer (tent profile 10..36 km, peak 23 km)
//   - multiple scattering approximation (second-order Rayleigh-weighted ambient)
// Clouds: ray-marched liquid-water droplet deck (Beer-Lambert self-shadowing, droplet HG phase
// with forward silver lining, multi-scatter ambient, spectral sun transmission) + high ice
// cirrus veil.  LUT alpha = cloud transmittance for occluding the analytic solar disc.
#include "common.slang"

[[vk::binding(1, 0)]] RWTexture2D<float4> skyOut;

static const float R_PLANET = 6371000.0;
static const float H_ATMO = 100000.0;
static const float SKY_SCALE = 1.0;

// 6 spectral bands: 440, 480, 530, 580, 640, 690 nm
static const float LAM_NM[6] = { 440.0, 480.0, 530.0, 580.0, 640.0, 690.0 };
static const float SR_B[6] = { 3.310e-5, 2.337e-5, 1.572e-5, 1.096e-5, 7.395e-6, 5.473e-6 };
static const float SM_B[6] = { 4.421e-6, 4.240e-6, 4.062e-6, 3.929e-6, 3.783e-6, 3.660e-6 };
static const float SO3_B[6] = { 0.020e-6, 0.100e-6, 0.900e-6, 1.881e-6, 0.650e-6, 0.060e-6 };
static const float WR_B[6] = { 0.071378, 0.0, 0.0, 0.523882, 0.379741, 0.024999 };
static const float WG_B[6] = { 0.0, 0.086361, 0.595227, 0.318412, 0.0, 0.0 };
static const float WB_B[6] = { 0.689992, 0.310008, 0.0, 0.0, 0.0, 0.0 };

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
// x = Rayleigh column (kg-normalised), y = aerosol column, z = ozone column, w = water-vapour
// boundary-layer column.
float4 lightColumns(float3 pos, float3 sd) {
    float b = dot(pos, sd);
    float c = dot(pos, pos) - (R_PLANET + H_ATMO) * (R_PLANET + H_ATMO);
    float disc = b * b - c;
    float tmax = max(-b + sqrt(max(disc, 0.0)), 0.0);
    float4 acc = float4(0, 0, 0, 0);
    const int N = 8;
    for (int i = 0; i < N; i++) {
        float u0 = float(i) / float(N);
        float u1 = float(i + 1) / float(N);
        float s0 = tmax * pow(u0, 3.5);
        float s1 = tmax * pow(u1, 3.5);
        float ds = s1 - s0;
        float3 q = pos + sd * (0.5 * (s0 + s1));
        float h = max(length(q) - R_PLANET, 0.0);
        acc.x += exp(-h / 8000.0) * ds;
        acc.y += aerosolDensity(h) * ds;
        acc.z += ozoneDensity(h) * ds;
        acc.w += exp(-h / 2500.0) * ds;
    }
    return acc;
}

// Smooth 2D-projected volumetric cloud density field (feature scale ~1 unit = 1800 m).
float cloudField2D(float2 q, float cover) {
    float w1 = fbm2(q * 0.42 + float2(1.7, 4.2), 3, 921u);
    float w2 = fbm2(q * 0.42 + float2(8.3, 2.1), 3, 922u);
    float2 qw = q + float2(w1 - 0.5, w2 - 0.5) * 0.62;
    float base = fbm2(qw * 0.56 + float2(0.3, 1.1), 4, 901u);
    float det = fbm2(qw * 2.05 + float2(4.0, 7.0), 3, 902u);
    float bill = base * 0.68 + det * 0.32;
    float thresh = 0.615 - 0.285 * cover;
    return smoothstep(thresh, thresh + 0.115, bill);
}

float3 spectralToRgb(float l0, float l1, float l2, float l3, float l4, float l5) {
    float l[6] = { l0, l1, l2, l3, l4, l5 };
    float3 rgb = float3(0, 0, 0);
    for (int b = 0; b < 6; b++) {
        rgb.x += l[b] * WR_B[b];
        rgb.y += l[b] * WG_B[b];
        rgb.z += l[b] * WB_B[b];
    }
    return rgb;
}

float4 atmosphere(float3 dirIn, float3 sunDir, float3 sunColorTop, float sunI, float cloudCover, float hazeMul) {
    float3 dir = dirIn;
    bool belowHorizon = dir.y < 0.0;
    if (belowHorizon) dir = normalize(float3(dir.x, 0.0015, dir.z));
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
    float sumR[6]; float sumM[6]; float sumIso[6]; float trans[6];
    for (int b6 = 0; b6 < 6; b6++) { sumR[b6] = 0.0; sumM[b6] = 0.0; sumIso[b6] = 0.0; trans[b6] = 1.0; }

    float cosS = dot(dir, sd);
    float pR = phaseRayleigh(cosS);
    // droplet/aerosol Mie phase: tight forward lobe + broad scattering skirt
    float pM = 0.68 * phaseMie(cosS, 0.76) + 0.32 * phaseMie(cosS, 0.28);
    float haze = hazeMul;

    for (int i = 0; i < STEPS; i++) {
        float v0 = float(i) / float(STEPS);
        float v1 = float(i + 1) / float(STEPS);
        float s0 = tmax * pow(v0, 2.4);
        float s1 = tmax * pow(v1, 2.4);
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
        for (int b6 = 0; b6 < 6; b6++) {
            float tl = exp(-(SR_B[b6] * iR + SM_B[b6] * iM * 1.06 + SO3_B[b6] * iO));
            float tl2 = exp(-(SR_B[b6] * iR2 + SM_B[b6] * iM2 * 1.06 + SO3_B[b6] * iO2));
            sumR[b6] += trans[b6] * tl * dR * ds;
            sumM[b6] += trans[b6] * tl * dM * ds;
            sumIso[b6] += trans[b6] * tl2 * (dR * 0.72 + dM * 0.28) * ds;
            float ext = SR_B[b6] * dR + SM_B[b6] * haze * 1.06 * dM + SO3_B[b6] * dO;
            trans[b6] *= exp(-ext * ds);
        }
    }

    // Spectral radiance per band: single scattering (Rayleigh + Mie aerosol particles) plus
    // multiple scattering (second-order Rayleigh-weighted diffuse skylight).
    float Lb[6];
    for (int b6 = 0; b6 < 6; b6++) {
        float single = sumR[b6] * SR_B[b6] * pR + sumM[b6] * SM_B[b6] * haze * pM;
        float msK = SR_B[b6] * SR_B[b6] / 13.558e-6 * 0.024 + SM_B[b6] * haze * 0.009;
        float ms = sumIso[b6] * msK;
        Lb[b6] = sunI * SKY_SCALE * (single + ms);
    }
    float3 rgb = spectralToRgb(Lb[0], Lb[1], Lb[2], Lb[3], Lb[4], Lb[5]);
    float3 col = rgb * sunColorTop;

    if (belowHorizon) {
        col *= 0.82;
        return float4(clamp(col, float3(0.0, 0.0, 0.0), float3(30000.0, 30000.0, 30000.0)), 1.0);
    }

    float cloudT = 1.0;
    if (up > 0.004) {
        float3 sunCloud = sunColorTop * sunI * pow(max(u.p8.yzw, float3(0.001, 0.001, 0.001)), 0.80) * 1.05;
        float3 skyAmbC = sunColorTop * sunI * SKY_SCALE * float3(0.050, 0.085, 0.160) * (0.45 + 0.55 * saturate(sunDir.y * 3.0 + 0.25));
        float2 sunProj = normalize(sunDir.xz + float2(1e-4, 0.0));
        float cosS = dot(dir, sunDir);

        // ---- cumulus deck: multi-layer projected density with gradient-derived puff normals,
        // directional shadow rays toward the low sun, cool self-shadowed undersides and sunlit tops.
        if (cloudCover > 0.002 && up > 0.018) {
            float H = 1700.0;
            float tB = (H - 4.0) / max(up, 0.020);
            if (tB < 40000.0) {
                float2 q = dir.xz * tB * (1.0 / 2350.0);
                float f0 = cloudField2D(q, cloudCover);
                float f1 = cloudField2D(q * 1.24 + float2(0.11, 0.05), cloudCover);
                float f2 = cloudField2D(q * 1.56 + float2(0.22, 0.11), cloudCover);
                float dens = saturate(f0 * 0.46 + f1 * 0.33 + f2 * 0.21);
                if (dens > 0.002) {
                    // puff dome normal from the horizontal density gradient
                    float e = 0.085;
                    float gx = cloudField2D(q + float2(e, 0.0), cloudCover) - cloudField2D(q - float2(e, 0.0), cloudCover);
                    float gz = cloudField2D(q + float2(0.0, e), cloudCover) - cloudField2D(q - float2(0.0, e), cloudCover);
                    float3 nC = normalize(float3(-gx * 2.6, 0.42, -gz * 2.6));
                    float ndlC = saturate(dot(nC, sunDir) * 0.5 + 0.5);
                    // upwind shadow samples: sunlight blocked by neighbouring towers
                    float sh1 = cloudField2D(q + sunProj * 0.16, cloudCover);
                    float sh2 = cloudField2D(q + sunProj * 0.38, cloudCover);
                    float sh3 = cloudField2D(q + sunProj * 0.78, cloudCover);
                    float sh = sh1 * 0.46 + sh2 * 0.34 + sh3 * 0.20;
                    float tauS = sh * (2.8 + 6.0 * dens) + dens * (1.6 + 1.2 * (1.0 - ndlC));
                    float sunT = exp(-tauS);
                    float phase = 0.30 + 0.70 * phaseMie(cosS, 0.72);
                    float silver = pow(saturate(cosS), 12.0) * (1.0 - dens * 0.5) * 1.5;
                    float3 lit = sunCloud * (sunT * (0.06 + 1.35 * ndlC * ndlC) + 0.015 + silver * 0.5) * phase;
                    float3 ambC = skyAmbC * (0.35 + 0.85 * nC.y) * (0.50 + 0.50 * (1.0 - dens * 0.6));
                    float3 ccol = lit * 0.62 + ambC * 0.38;
                    // deep shadowed base: cool blue-gray, never pure black
                    float shadowed = saturate((1.0 - sunT) * 0.75 + (1.0 - ndlC) * 0.35);
                    float3 cool = sunCloud * float3(0.030, 0.048, 0.080) * 0.35 + skyAmbC * float3(0.42, 0.56, 0.85);
                    ccol = lerp(ccol, cool, shadowed * 0.62);
                    // core self-occlusion at low ndlC / high density
                    ccol *= 0.72 + 0.34 * ndlC;
                    float alpha = (1.0 - exp(-dens * (2.30 + 1.10 * cloudCover))) * smoothstep(0.040, 0.125, up) * smoothstep(40000.0, 23000.0, tB);
                    col = lerp(col, ccol, saturate(alpha) * 0.97);
                    cloudT *= 1.0 - saturate(alpha) * 0.97;
                }
            }
        }

        // ---- high ice-crystal cirrus veil (wind-stretched wisps)
        if (cloudCover > 0.002 && up > 0.020) {
            float tc = 8200.0 / max(up, 0.020);
            float2 qc = dir.xz * tc * (1.0 / 15000.0);
            float2 qw = qc * float2(0.42, 2.35) + float2(0.8, 2.3);
            float w1 = fbm2(qw * 1.6 + float2(3.1, 0.2), 5, 911u);
            float w2 = fbm2(qw * 6.2 + float2(0.4, 5.2), 3, 912u);
            float circ = smoothstep(0.54, 0.80, w1 * 0.70 + w2 * 0.30);
            circ *= smoothstep(0.025, 0.11, up) * (1.0 - 0.55 * smoothstep(0.45, 0.95, up));
            float aC = saturate(circ * (0.035 + 0.26 * cloudCover) * 0.30);
            float3 sunC = sunColorTop * sunI * u.p8.yzw * 1.05;
            float3 ccol = sunC * (0.07 + 0.26 * phaseMie(cosS, 0.55)) * 1.35
                        + sunColorTop * sunI * SKY_SCALE * float3(0.040, 0.062, 0.10);
            col = col * (1.0 - aC) + ccol * aC;
            cloudT *= (1.0 - aC);
        }
    }

    return float4(clamp(col, float3(0.0, 0.0, 0.0), float3(30000.0, 30000.0, 30000.0)), saturate(cloudT));
}

[shader("compute")]
[numthreads(8, 8, 1)]
void sky_gen_main(uint3 id : SV_DispatchThreadID) {
    uint W = uint(u.p9.x);
    uint H = uint(u.p9.y);
    if (id.x >= W || id.y >= H) return;
    float2 uv = (float2(id.xy) + 0.5) / float2(float(W), float(H));
    float3 dir = equirectToDir(uv);
    float4 col = atmosphere(dir, u.sunDir.xyz, u.sunColor.rgb, u.sunDir.w, u.p3.w, u.p3.z);
    skyOut[id.xy] = col;
}
