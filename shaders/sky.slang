// Sky background: fullscreen sample of the baked HDR skylight LUT + analytic sun disc and glare.
#include "common.slang"

[[vk::binding(1, 0)]] SamplerState sampClamp;
[[vk::binding(2, 0)]] Texture2D<float4> skyTex;
[[vk::binding(5, 0)]] Texture2D<float> heightTex;
[[vk::binding(7, 0)]] SamplerState sampSky;
[[vk::binding(8, 0)]] Texture2D<float4> swashTex;
[[vk::binding(13, 0)]] Texture2D<float4> cloudNoiseTex;

struct SkyVSOut {
    float4 pos : SV_Position;
    [[vk::location(0)]] float2 uv : TEXCOORD0;
};

[shader("vertex")]
SkyVSOut sky_vs_main(uint vid : SV_VertexID) {
    SkyVSOut o;
    float2 p = float2((vid == 1u) ? 3.0 : -1.0, (vid == 2u) ? 3.0 : -1.0);
    o.pos = float4(p, 1.0, 1.0);
    o.uv = float2(p.x * 0.5 + 0.5, p.y * 0.5 + 0.5);
    return o;
}

[shader("fragment")]
float phaseMie(float cosT, float g) {
    float g2 = g * g;
    return (1.0 - g2) / (4.0 * PI * pow(max(1.0 + g2 - 2.0 * g * cosT, 1e-4), 1.5));
}
float cloudFieldPerPixel(float2 uv, Texture2D<float4> tex, SamplerState smp) {
    // four tap multiscale cloud field: large fbm shape, mid fbm break-up, worley billows,
    // and high-frequency erosion so edges stay crisp and puffs look sculpted rather than blurry.
    float2 w = uv + float2(0.010 * sin(uv.y * 7.0), 0.0);
    float4 a = tex.SampleLevel(smp, frac(w), 0.0);
    float4 b = tex.SampleLevel(smp, frac(w * 2.35 + float2(0.37, 0.19)), 0.0);
    float4 c = tex.SampleLevel(smp, frac(w * 5.10 + float2(0.71, 0.43)), 0.0);
    float base = a.r * 0.58 + a.g * 0.42;
    float billow = a.b * 0.52 + b.b * 0.30 + c.b * 0.18;
    float detail = b.g * 0.55 + c.a * 0.45;
    return base * 0.60 + billow * 0.24 + detail * 0.16;
}

[shader("fragment")]
float4 sky_fs_main(SkyVSOut i) : SV_Target {
    float3 dir = skyRayFromUV(i.uv);
    if (u.camFwd.w > 0.5) dir.y = -dir.y; // planar reflection pass: mirrored ray
    float3 sunRad = sunLightRadiance();
    // Camera below the free surface: background is the water column, not the sky.
    if (u.camFwd.w < 0.5 && u.p6.w > 0.5) {
        float3 skyAmb = skyAmbientUp(skyTex, sampSky);
        return float4(underwaterBackground(dir, sunRad, skyAmb), 1.0);
    }
    float3 col = sampleSky(skyTex, sampSky, dir);
    float3 sd = normalize(u.sunDir.xyz);
    float cloudCover = saturate(u.p3.w);
    float time = u.p1.x;
    float up = dir.y;
    float cosS = dot(dir, sd);
    float cloudT = 1.0;

    // ---- per-pixel clouds (crisp native-resolution edges, gradient-lit puffs, self-shadow)
    if (cloudCover > 0.002 && up > 0.015) {
        float3 skyZen = sampleSky(skyTex, sampSky, float3(0.0, 1.0, 0.0));
        float3 sunCloud = sunRad * 1.05;
        float3 skyAmbC = skyZen * 1.25 + sunRad * float3(0.012, 0.022, 0.040);
        float2 sunH = normalize(sd.xz + float2(1e-4, 0.0));

        // high ice-crystal cirrus veil (stretched noise at ~8 km)
        {
            float2 qc = dir.xz * (8200.0 / max(up, 0.02)) * (1.0 / 15000.0);
            float2 uvc = qc * float2(0.42, 2.35) * 2.10 + float2(0.8, 2.3) + float2(0.010, 0.004) * time;
            float w1 = cloudNoiseTex.SampleLevel(sampClamp, frac(uvc), 0.0).g;
            float w2 = cloudNoiseTex.SampleLevel(sampClamp, frac(uvc * 3.3 + float2(0.2, 1.1)), 0.0).a;
            float circ = smoothstep(0.46, 0.74, w1 * 0.70 + w2 * 0.30);
            circ *= smoothstep(0.020, 0.11, up) * (1.0 - 0.55 * smoothstep(0.45, 0.95, up));
            float aC = saturate(circ * (0.020 + 0.16 * cloudCover) * 0.20);
            float3 cC = sunCloud * (0.085 + 0.30 * phaseMie(cosS, 0.55)) * 1.30
                      + sunRad * float3(0.040, 0.062, 0.100) * 0.85;
            col = lerp(col, cC, aC);
            cloudT *= (1.0 - aC);
        }

        // cumulus / stratocumulus deck (~1.7 km) with parallax-shifted upper puffs
        {
            float tC = 1700.0 / max(up, 0.02);
            if (tC < 42000.0) {
                float2 q = dir.xz * tC * (1.0 / 2350.0);
                float2 wind = float2(0.0040, 0.0014) * time; // subtle drift
                float2 uv0 = q * 0.205 + wind;
                float thresh = 0.585 - 0.300 * cloudCover;
                float f0 = (cloudFieldPerPixel(uv0, cloudNoiseTex, sampClamp) - 0.5) * 1.95 + 0.5;
                float fTop = (cloudFieldPerPixel(uv0 * 1.34 + float2(0.21, 0.13) + wind * 0.35, cloudNoiseTex, sampClamp) - 0.5) * 1.95 + 0.5;
                float densBase = smoothstep(thresh, thresh + 0.090, f0);
                float densTop = smoothstep(thresh + 0.050, thresh + 0.135, fTop);
                float dens = saturate(densBase * 0.78 + densTop * 0.50);
                if (dens > 0.003) {
                    float e = 0.014;
                    float gx = cloudFieldPerPixel(uv0 + float2(e, 0.0), cloudNoiseTex, sampClamp)
                             - cloudFieldPerPixel(uv0 - float2(e, 0.0), cloudNoiseTex, sampClamp);
                    float gz = cloudFieldPerPixel(uv0 + float2(0.0, e), cloudNoiseTex, sampClamp)
                             - cloudFieldPerPixel(uv0 - float2(0.0, e), cloudNoiseTex, sampClamp);
                    float3 nC = normalize(float3(-gx * 7.5, 0.42 + 0.45 * (1.0 - dens), -gz * 7.5));
                    float ndlC = saturate(dot(nC, sd) * 0.5 + 0.5);
                    float sh1 = cloudFieldPerPixel(uv0 + sunH * 0.050, cloudNoiseTex, sampClamp);
                    float sh2 = cloudFieldPerPixel(uv0 + sunH * 0.130, cloudNoiseTex, sampClamp);
                    float sh = smoothstep(thresh - 0.02, thresh + 0.14, sh1) * 0.55
                             + smoothstep(thresh - 0.02, thresh + 0.14, sh2) * 0.45;
                    float tauS = sh * (3.0 + 6.0 * dens) + dens * 1.25;
                    float sunT = exp(-tauS);
                    float phase = 0.30 + 0.70 * phaseMie(cosS, 0.72);
                    float silver = pow(saturate(cosS), 12.0) * (1.0 - dens * 0.5) * 1.7;
                    float3 lit = sunCloud * (sunT * (0.05 + 1.45 * ndlC * ndlC) + 0.015 + silver * 0.55) * phase;
                    float3 ambC = skyAmbC * (0.30 + 0.90 * nC.y) * (0.45 + 0.55 * (1.0 - dens * 0.55));
                    float3 ccol = lit * 0.58 + ambC * 0.42;
                    float shadowed = saturate((1.0 - sunT) * 0.85 + (1.0 - ndlC) * 0.45 + dens * 0.30);
                    float3 cool = skyAmbC * float3(0.34, 0.46, 0.72) * 0.95 + sunCloud * float3(0.024, 0.040, 0.070) * 0.22;
                    ccol = lerp(ccol, cool, shadowed * 0.78);
                    ccol *= 0.58 + 0.42 * ndlC;
                    float alpha = (1.0 - exp(-dens * (2.1 + 0.9 * cloudCover)))
                                * smoothstep(0.020, 0.095, up) * smoothstep(42000.0, 27000.0, tC);
                    alpha = saturate(alpha) * 0.91;
                    col = lerp(col, ccol, alpha);
                    cloudT *= (1.0 - alpha);
                }
            }
        }
    }

    // Physical solar disc: angular radius 0.2665 deg, limb darkening, transmitted sunlight
    // (atmospheric extinction has already reddened sunRad); clouds occlude it via cloudT.
    const float SUN_R = 0.00465047;
    float cosA = dot(dir, sd);
    float ang = acos(clamp(cosA, -1.0, 1.0));
    float r = ang / SUN_R;
    float disc = 0.0;
    if (r < 1.0) {
        float mu = sqrt(max(1.0 - r * r, 0.0));
        disc = 0.30 + 0.70 * pow(max(mu, 0.0), 0.60);
    }
    // Reflection pass captures the sky/environment only; the direct sun is NOT mirrored as a
    // raw HDR disc (its reflection is synthesized by roughness-aware specular glitter in water).
    if (u.camFwd.w < 0.5) {
        col += sunRad * (disc * 11.0 * cloudT);
        // Physically layered glare: tight aureole + forward-scatter Mie veil + broad warm halo.
        // Sunlight is reddened by extinction already; outer halo gets a slightly warmer tint.
        float tight = pow(saturate(cosA), 4200.0) * 2.4 + pow(saturate(cosA), 620.0) * 0.55;
        float wide = pow(saturate(cosA), 110.0) * 0.14 + pow(saturate(cosA), 22.0) * 0.038 + pow(saturate(cosA), 6.0) * 0.010;
        col += sunRad * tight * cloudT;
        col += sunRad * float3(1.0, 0.80, 0.58) * wide * cloudT;
    } else {
        float haloR = pow(saturate(cosA), 36.0) * 0.020 + pow(saturate(cosA), 8.0) * 0.008;
        col += sunRad * haloR * cloudT * 0.35;
    }
    return float4(col, 1.0);
}
