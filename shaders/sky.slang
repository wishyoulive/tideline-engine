// Sky background: fullscreen sample of the baked HDR skylight LUT, true 3D volumetric cloud
// layer (tileable 64^3 shape/detail volume, Beer-Powder lighting, self-shadow light march,
// height-based flat base / domed tops, erosion, cirrus, horizon fade), physical sun disc with
// limb darkening and layered aureole. The same cloud layer is marched in the planar reflection
// pass (mirrored ray) so reflections contain coherent clouds.
#include "common.slang"

[[vk::binding(1, 0)]] SamplerState sampClamp;
[[vk::binding(2, 0)]] Texture2D<float4> skyTex;
[[vk::binding(5, 0)]] Texture2D<float> heightTex;
[[vk::binding(7, 0)]] SamplerState sampSky;
[[vk::binding(8, 0)]] Texture2D<float4> swashTex;
[[vk::binding(13, 0)]] Texture2D<float4> cloudNoiseTex;   // 512^2 weather/cirrus noise
[[vk::binding(17, 0)]] Texture3D<float4> cloudShapeTex;   // 64^3 tileable shape/billow/detail volume
[[vk::binding(18, 0)]] SamplerState sampNoise;            // repeat/linear 3D sampler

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

float phaseMie(float cosT, float g) {
    float g2 = g * g;
    return (1.0 - g2) / (4.0 * PI * pow(max(1.0 + g2 - 2.0 * g * cosT, 1e-4), 1.5));
}
float phaseHG(float cosT, float g) {
    float g2 = g * g;
    float d = max(1.0 + g2 - 2.0 * g * cosT, 1e-4);
    return (1.0 - g2) / (4.0 * PI * d * sqrt(d));
}

float3 cloudCoord(float3 pos, float scale) {
    float invScale = 1.0 / (10500.0 * max(scale, 0.05));
    return float3(pos.x, pos.y * 2.5, pos.z) * invScale - float3(u.p15.z, 0.0, u.p15.w) * u.p1.x * invScale;
}

// Cheap coarse cloud density: single 3D shape tap (used by the light/shadow march).
float cloudCore(float3 pos, float hNorm, float coverEff, float weather, float scale, out float baseField) {
    float3 q = cloudCoord(pos, scale);
    float4 s3 = cloudShapeTex.SampleLevel(sampNoise, q, 0.0);
    float4 s4 = cloudShapeTex.SampleLevel(sampNoise, q * 2.35 + float3(0.13, 0.57, 0.29), 0.0);
    float base = s3.r * 0.50 + s3.g * 0.24 + s3.b * 0.15 + s4.g * 0.11;
    // sub-voxel procedural perturbation breaks the 64^3 voxel silhouette into ragged wisps
    base += (vnoise3(pos * 0.0068 + float3(0.0, 0.7, 0.3), 977u) - 0.5) * 0.085;
    base += (vnoise3(pos * 0.019 + float3(4.1, 1.3, 2.7), 978u) - 0.5) * 0.028;
    baseField = base;
    // coverage forms large cloud banks via the weather map; strong columns rise into towers
    float thresh = 0.690 - 0.24 * coverEff + (weather - 0.5) * 0.28;
    float core = smoothstep(thresh, thresh + 0.070, base);
    float rel = max(base - thresh, 0.0);
    // vertical shape: soft flat condensation base + dome tops varying with column strength
    float topH = clamp(0.28 + rel * 3.0, 0.22, 0.94);
    float prof = smoothstep(0.0, 0.085, hNorm) * (1.0 - smoothstep(topH * 0.42, topH + 0.22, hNorm));
    return core * prof;
}

// Full density with high-frequency erosion detail (2 taps max, early out on empty space).
float cloudDensity(float3 pos, float hNorm, float coverEff, float weather, float scale) {
    float baseField;
    float core = cloudCore(pos, hNorm, coverEff, weather, scale, baseField);
    if (core <= 0.004) return 0.0;
    float3 qd = cloudCoord(pos, scale) * 1.75 + float3(0.17, 0.31, 0.53);
    float det = cloudShapeTex.SampleLevel(sampNoise, qd, 0.0).a;
    float det2 = cloudShapeTex.SampleLevel(sampNoise, qd * 3.1 + float3(0.61, 0.23, 0.47), 0.0).a;
    float det3 = cloudShapeTex.SampleLevel(sampNoise, qd * 6.7 + float3(0.37, 0.83, 0.19), 0.0).a;
    float wisp = vnoise3(pos * 0.013 + float3(0.006 * u.p1.x, 0.0, 0.004 * u.p1.x), 991u);
    float ero = det * 0.44 + det2 * 0.28 + det3 * 0.22 + wisp * 0.10;
    float d = saturate(core * 1.15 - (1.0 - core) * ero * 1.05 - 0.055 * (1.0 - det3));
    return saturate(d * (0.66 + 0.55 * det + 0.26 * det2 + 0.18 * det3));
}

// Raymarched finite cloud slab: flat base at u.p15.x, dome tops toward u.p15.y.
// Returns premultiplied cloud radiance rgb + opacity a; T passed out for sun occlusion.
float4 marchVolumetricClouds(float3 dir, float3 sd, float3 sunRad, float3 skyZen,
                             float cover, float time, float jitter, int maxSteps, int shadowSteps,
                             out float cloudTrans) {
    cloudTrans = 1.0;
    float up = dir.y;
    float baseY = u.p15.x;
    float topY = u.p15.y;
    if (cover < 0.002 || topY <= baseY + 10.0) return float4(0.0, 0.0, 0.0, 0.0);
    float3 camPos = u.camPosTime.xyz;
    float camY = camPos.y;
    float maxT = 72000.0;
    // Ray / finite cloud slab intersection from the actual world camera (allows flying above,
    // below or directly through the cloud layer; works for descending and horizontal rays too).
    float t0 = 0.0, t1 = 0.0;
    if (abs(up) < 1e-4) {
        if (camY < baseY || camY > topY) return float4(0.0, 0.0, 0.0, 0.0);
        t0 = 0.0; t1 = maxT;
    } else {
        float ta = (baseY - camY) / up;
        float tb = (topY - camY) / up;
        t0 = max(min(ta, tb), 0.0);
        t1 = max(ta, tb);
        if (t1 <= t0 + 1.0 || t0 > maxT) return float4(0.0, 0.0, 0.0, 0.0);
    }
    t1 = min(t1, maxT);
    // Cap grazing path length so horizon clouds fade into haze instead of stacking into a wall
    t1 = min(t1, t0 + 7500.0 * max(0.35, abs(up) + 0.25));
    if (t1 <= t0 + 1.0) return float4(0.0, 0.0, 0.0, 0.0);
    bool camInsideSlab = (camY > baseY && camY < topY);
    float horizonFade = camInsideSlab ? 1.0 : smoothstep(0.008, 0.120, abs(up));

    // Weather map evaluated at the ray's mid-slab world position (world-anchored clouds that
    // stay put as the camera moves / flies through them).
    float midY = 0.5 * (baseY + topY);
    float tW = (abs(up) > 1e-3) ? clamp((midY - camY) / up, 40.0, 60000.0) : 2500.0;
    float2 wpos = camPos.xz + dir.xz * tW;
    float2 wuv = wpos * 0.00024 + float2(-u.p15.z, -u.p15.w) * time * 0.00035;
    float weather = cloudNoiseTex.SampleLevel(sampClamp, frac(wuv), 0.0).g;
    float coverEff = saturate(cover * (0.72 + 0.62 * weather) + 0.030 * (weather - 0.5));
    if (coverEff < 0.004) return float4(0.0, 0.0, 0.0, 0.0);

    float scale = max(u.p13.z, 0.05);
    float sigma = max(u.p16.x, 0.0005);
    float phaseG = clamp(u.p16.y, 0.0, 0.95);
    float cosS = dot(dir, sd);
    float ph = 0.62 * (0.32 + 0.80 * phaseHG(cosS, phaseG)) + 0.38 * (0.30 + 0.70 * phaseHG(cosS, 0.25));
    ph *= 1.35; // bounded forward phase; avoids fireball silver lining blowout

    float3 skyAmb = skyZen + sunRad * float3(0.030, 0.050, 0.090) * 0.30;
    float3 sunCol = sunRad * 0.86;
    // Adaptive step count: shallow/grazing rays traverse more slab and need finer steps to
    // avoid terrace banding; zenith rays use the base count.
    float pathLen = t1 - t0;
    int steps = clamp(int(pathLen / (115.0 * scale)) + 6, 8, max(8, maxSteps));
    float stepLen = pathLen / float(steps);
    float lstep = max(170.0 * scale, 80.0);
    float t = t0 + stepLen * saturate(jitter);
    float3 accum = float3(0.0, 0.0, 0.0);
    float T = 1.0;

    for (int i = 0; i < steps; i++) {
        float3 pos = camPos + dir * t;
        float hNorm = saturate((pos.y - baseY) / (topY - baseY));
        float dens = cloudDensity(pos, hNorm, coverEff, weather, scale);
        if (dens > 0.002) {
            // Self-shadow light march toward the sun (coarse shape only -> 1 tap/step).
            float lightTau = 0.0;
            for (int j = 0; j < shadowSteps; j++) {
                float ldist = lstep * (float(j) + 0.55);
                float3 lp = pos + sd * ldist;
                float lh = saturate((lp.y - baseY) / (topY - baseY));
                float lb;
                float ld = cloudCore(lp, lh, coverEff, weather, scale, lb);
                lightTau += ld * lstep * sigma * 0.95;
            }
            float transL = exp(-lightTau);
            // Beer-Powder: hollowness darkening on thin sunlit edges + multiple-scatter lift.
            float powder = 1.0 - exp(-dens * 3.2);
            float3 sunScatter = sunCol * transL * (0.48 + 0.52 * powder) * ph;
            float ms = 0.06 + 0.12 * exp(-lightTau * 0.35);
            float3 ambScatter = skyAmb * (0.48 + 0.52 * hNorm) * 1.20 + sunCol * ms * float3(0.52, 0.68, 0.95);
            float3 sampleCol = sunScatter + ambScatter;
            float a = 1.0 - exp(-dens * sigma * stepLen * 1.25);
            accum += T * a * sampleCol;
            T *= (1.0 - a);
            if (T < 0.015) break;
        }
        t += stepLen;
    }
    // horizon/visibility fade: grazing rays lose contrast in haze and extreme distances fade out
    float visFade = horizonFade * exp(-t0 * 0.000055);
    float alpha = (1.0 - T) * visFade;
    cloudTrans = 1.0 - alpha;
    return float4(accum * visFade, alpha);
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

    if (cloudCover > 0.002) {
        float3 skyZen = sampleSky(skyTex, sampSky, float3(0.0, 1.0, 0.0));
        // hemisphere ambient: zenith + anti-solar horizon bounce, gives cool cloud shadows
            float3 skyAmbient = (skyZen * 2.6 + sampleSky(skyTex, sampSky, normalize(float3(-sd.x, 0.22, -sd.z))) * 0.95) * u.p16.w;
        float3 sunCloud = sunRad * 1.05;

        // ---- high ice-crystal cirrus veil (stretched noise ~8 km, subtle alpha)
        {
            float2 qc = dir.xz * (8200.0 / max(up, 0.02)) * (1.0 / 15000.0);
            float2 uvc = qc * float2(0.42, 2.35) * 2.10 + float2(0.8, 2.3) + float2(0.010, 0.004) * time;
            float w1 = cloudNoiseTex.SampleLevel(sampClamp, frac(uvc), 0.0).g;
            float w2 = cloudNoiseTex.SampleLevel(sampClamp, frac(uvc * 3.3 + float2(0.2, 1.1)), 0.0).a;
            float circ = smoothstep(0.46, 0.74, w1 * 0.70 + w2 * 0.30);
            circ *= smoothstep(0.018, 0.11, up) * (1.0 - 0.55 * smoothstep(0.45, 0.95, up));
            float aC = saturate(circ * (0.020 + 0.16 * cloudCover) * 0.20);
            float3 cC = sunCloud * (0.075 + 0.26 * phaseMie(cosS, 0.55)) * 1.25
                      + sunRad * float3(0.040, 0.062, 0.100) * 0.80;
            col = lerp(col, cC, aC);
            cloudT *= (1.0 - aC);
        }

        // ---- true 3D volumetric cumulus / stratocumulus slab (raymarched)
        if (up > 0.008) {
            int steps = max(8, int(u.p13.y + 0.5) * 2);
            int ssteps = max(1, int(u.p13.w + 0.5));
            // reflection pass marches the same cloud layer (coherent sky mirror) at 2/3 budget
            if (u.camFwd.w > 0.5) steps = max(8, (steps * 2) / 3);
            // half-step ray start offset: smooth integration with minimal dither noise
            float jitter = 0.5;
            float cloudTv;
            float4 cl = marchVolumetricClouds(dir, sd, sunRad, skyAmbient, cloudCover, time, jitter, steps, ssteps, cloudTv);
            col = col * (1.0 - cl.a) + cl.rgb;
            cloudT *= (1.0 - cl.a);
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
        col += sunRad * (disc * 6.0 * cloudT);
        // Physical aureole: tight limb halo + reduced forward-scatter Mie veil; no blown sheet.
        float tight = pow(saturate(cosA), 4200.0) * 1.10 + pow(saturate(cosA), 620.0) * 0.22;
        float wide = pow(saturate(cosA), 110.0) * 0.040 + pow(saturate(cosA), 22.0) * 0.010 + pow(saturate(cosA), 6.0) * 0.0025;
        col += sunRad * tight * cloudT;
        col += sunRad * float3(1.0, 0.82, 0.60) * wide * cloudT;
    } else {
        float haloR = pow(saturate(cosA), 36.0) * 0.008 + pow(saturate(cosA), 8.0) * 0.003;
        col += sunRad * haloR * cloudT * 0.35;
    }
    return float4(col, 1.0);
}
