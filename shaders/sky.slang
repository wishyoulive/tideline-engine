// Sky background: fullscreen sample of the baked HDR skylight LUT, true 3D volumetric cloud
// layer (tileable 64^3 shape/detail volume, Beer-Powder lighting, three scattering orders,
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

float phaseHG(float cosT, float g) {
    float g2 = g * g;
    float d = max(1.0 + g2 - 2.0 * g * cosT, 1e-4);
    return (1.0 - g2) / (4.0 * PI * d * sqrt(d));
}

float3 cloudCoord(float3 pos, float scale) {
    float invScale = 1.0 / (10500.0 * max(scale, 0.05));
    return float3(pos.x, pos.y * 2.5, pos.z) * invScale - float3(u.p15.z, 0.0, u.p15.w) * u.p1.x * invScale;
}

// The main ray shares its weather and silhouette with cloud_shadow.slang. Light
// steps span many detail voxels, so use the two filtered shape taps alone there.
float cloudCore(float3 pos, float3 q, float hNorm, float thresh, bool fine) {
    float4 s3 = cloudShapeTex.SampleLevel(sampNoise, q, 0.0);
    float4 s4 = cloudShapeTex.SampleLevel(sampNoise, q * 2.35 + float3(0.13, 0.57, 0.29), 0.0);
    float base = s3.r * 0.50 + s3.g * 0.24 + s3.b * 0.15 + s4.g * 0.11;
    if (fine) {
        // Both value noises lie in [0,1]. Skip their 16 hashes when even
        // the maximum perturbation cannot bring this sample above threshold.
        if (base + 0.5 * (0.085 + 0.028) <= thresh) return 0.0;
        base += (vnoise3(pos * 0.0068 + float3(0.0, 0.7, 0.3), 977u) - 0.5) * 0.085;
        base += (vnoise3(pos * 0.019 + float3(4.1, 1.3, 2.7), 978u) - 0.5) * 0.028;
    }
    float core = smoothstep(thresh, thresh + 0.070, base);
    float rel = max(base - thresh, 0.0);
    // vertical shape: soft flat condensation base + dome tops varying with column strength
    float topH = clamp(0.28 + rel * 3.0, 0.22, 0.94);
    float prof = smoothstep(0.0, 0.085, hNorm) * (1.0 - smoothstep(topH * 0.42, topH + 0.22, hNorm));
    return core * prof;
}

// Erode the visible volume only where the shape is occupied.
float cloudDensity(float3 pos, float hNorm, float thresh, float scale) {
    float3 q = cloudCoord(pos, scale);
    float core = cloudCore(pos, q, hNorm, thresh, true);
    if (core <= 0.004) return 0.0;
    float3 qd = q * 1.75 + float3(0.17, 0.31, 0.53);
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

    float thresh = 0.690 - 0.24 * coverEff + (weather - 0.5) * 0.28;
    float invHeight = 1.0 / (topY - baseY);
    float scale = max(u.p13.z, 0.05);
    float sigma = max(u.p16.x, 0.0005);
    float phaseG = clamp(u.p16.y, 0.0, 0.95);
    float cosS = dot(dir, sd);
    float ph = 0.62 * (0.32 + 0.80 * phaseHG(cosS, phaseG)) + 0.38 * (0.30 + 0.70 * phaseHG(cosS, 0.25));
    ph *= 1.35;
    // Legendre moments of an HG lobe are g^l. A second and third angular
    // convolution broaden it to HG(g^2) and HG(g^3). Evaluate once per ray.
    float g2 = phaseG*phaseG;
    float ph2 = 0.62*phaseHG(cosS,g2) + 0.38*phaseHG(cosS,0.25*0.25);
    float ph3 = 0.62*phaseHG(cosS,g2*phaseG) + 0.38*phaseHG(cosS,0.25*0.25*0.25);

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
        float hNorm = saturate((pos.y - baseY) * invHeight);
        float dens = cloudDensity(pos, hNorm, thresh, scale);
        if (dens > 0.002) {
            // Once the sun ray leaves the slab it cannot intersect more cloud.
            float lightTau = 0.0;
            for (int j = 0; j < shadowSteps; j++) {
                float ldist = lstep * (float(j) + 0.55);
                float3 lp = pos + sd * ldist;
                float lh = (lp.y - baseY) * invHeight;
                if (lh <= 0.0 || lh >= 1.0) break;
                float ld = cloudCore(lp, cloudCoord(lp, scale), lh, thresh, false);
                lightTau += ld * lstep * sigma * 0.95;
            }
            float transL = exp(-lightTau);
            // Beer-Powder direct lighting plus two diffuse orders. Approximate
            // their shorter escape paths by halving optical depth each order.
            // Adjacent transmittance differences partition the scattered
            // weight, so clear rays get no extra indirect solar radiance.
            float powder = 1.0 - exp(-dens * 3.2);
            float t2 = sqrt(transL), t3 = sqrt(t2);
            float direct = transL * (0.48 + 0.52 * powder) * ph;
            float indirect = (t2-transL)*ph2 + (t3-t2)*ph3;
            float3 ambScatter = skyAmb * (0.48 + 0.52 * hNorm) * 1.20;
            float3 sampleCol = sunCol*(direct + indirect) + ambScatter;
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

// A jagged, world-anchored discharge projected onto a vertical plane through
// the ground strike. The mirrored camera sees the same channel and cloud glow.
float channelNoise(float t, uint seed) {
    return lerp(hash11(t, seed), hash11(t + 1.0, seed), frac(t)) - 0.5;
}
float3 lightningRadiance(float3 dir, float cloudT) {
    float2 delta = u.p9.xy - u.camPosTime.xz;
    float range = max(length(delta), 1.0);
    float2 front = delta / range;
    float facing = dot(dir.xz, front);
    if (facing <= 0.01) return 0;
    float rayLen = range / facing;
    float base = max(u.p15.x - u.p1.z, 1.0);
    float h = (u.camPosTime.y + dir.y * rayLen - u.p1.z) / base;
    float x = dot(dir.xz, float2(-front.y, front.x)) * rayLen / base;
    float glow = exp(-5.5 * (x * x + (h - 1.0) * (h - 1.0))) * (0.5 + 2.8 * (1.0 - cloudT));
    float line = 0.0;
    if (h >= 0.0 && h <= 1.16 && abs(x) < 0.5) {
        uint seed = asuint(u.p9.y);
        float bend = 0.135 * channelNoise(h * 6.0, seed)
                   + 0.046 * channelNoise(h * 23.0, seed + 1u)
                   + 0.014 * channelNoise(h * 92.0, seed + 2u);
        float dx = x - bend * smoothstep(0.0, 0.1, h);
        float pixel = max(0.0006, rayLen * u.p0.w * u.camRight.w / base);
        float fork = saturate((0.63 - h) * 3.0);
        float branch = dx + fork * (0.22 + 0.07 * channelNoise(h * 37.0, seed + 3u));
        line = 9.0 * exp(-abs(dx) / pixel) + 1.1 * exp(-abs(dx) * 96.0);
        line += 2.5 * exp(-abs(branch) / pixel) * (1.0 - fork) * step(h, 0.63);
        line *= 1.0 - smoothstep(0.92, 1.16, h);
    }
    return float3(0.70, 0.81, 1.0) * u.sunColor.w * (glow + line);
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

    if (cloudCover > 0.002 && (up > 0.008 || u.camPosTime.y >= u.p15.x)) {
        // High ice crystals drift with the wind in world space. At low
        // elevations the veil fades out before the horizon.
        if (up > 0.018) {
            float2 qc = (u.camPosTime.xz + dir.xz * (8200.0 / up) - u.p15.zw * time) / 15000.0;
            float2 uvc = qc * float2(0.42, 2.35) * 2.10 + float2(0.8, 2.3);
            float w1 = cloudNoiseTex.SampleLevel(sampClamp, frac(uvc), 0.0).g;
            float w2 = cloudNoiseTex.SampleLevel(sampClamp, frac(uvc * 3.3 + float2(0.2, 1.1)), 0.0).a;
            float circ = smoothstep(0.46, 0.74, w1 * 0.70 + w2 * 0.30);
            circ *= smoothstep(0.018, 0.11, up) * (1.0 - 0.55 * smoothstep(0.45, 0.95, up));
            float aC = saturate(circ * (0.020 + 0.16 * cloudCover) * 0.20);
            float3 cC = sunRad * 1.05 * (0.075 + 0.26 * phaseHG(cosS, 0.55)) * 1.25
                      + sunRad * float3(0.040, 0.062, 0.100) * 0.80;
            col = lerp(col, cC, aC);
            cloudT *= (1.0 - aC);
        }

        // ---- true 3D volumetric cumulus / stratocumulus slab (raymarched)
        {
            float3 skyZen = sampleSky(skyTex, sampSky, float3(0.0, 1.0, 0.0));
            // Hemisphere ambient: zenith + anti-solar horizon bounce.
            float3 skyAmbient = (skyZen * 2.6 + sampleSky(skyTex, sampSky, normalize(float3(-sd.x, 0.22, -sd.z))) * 0.95) * u.p16.w;
            int steps = max(8, int(u.p13.y + 0.5) * 2);
            int ssteps = max(1, int(u.p13.w + 0.5));
            // reflection pass marches the same cloud layer (coherent sky mirror) at 2/3 budget
            if (u.camFwd.w > 0.5) steps = max(8, (steps * 2) / 3);
            // half-step ray start offset: smooth integration with minimal dither noise
            float jitter = 0.5;
            float cloudTv;
            float4 cl = marchVolumetricClouds(dir, sd, sunRad, skyAmbient, cloudCover, time, jitter, steps, ssteps, cloudTv);
            col = col * cloudTv + cl.rgb;
            cloudT *= cloudTv;
        }
    }

    // Optical depth of the unresolved stratus between precipitation and
    // cloud base. The same extinction applies to the direct solar disc and
    // mirrored sky. A clear deck still allows a passing sun shower.
    float overcast = saturate(u.p18.z) * smoothstep(0.32, 0.95, cloudCover);
    if (overcast > 0.0) {
        float tr = exp(-overcast * (1.8 + 1.3 * saturate(up)));
        float3 diffuse = sampleSky(skyTex, sampSky, float3(0,1,0));
        float zenith = dot(diffuse, float3(0.213,0.715,0.072));
        float grey = dot(col, float3(0.213,0.715,0.072));
        float3 deck = float3(0.82,0.90,1.0) * (zenith * 0.78 + min(grey, zenith * 1.5) * 0.45);
        col = lerp(deck, col, tr);
        cloudT *= tr;
    }

    // Physical solar disc: angular radius 0.2665 deg, limb darkening, transmitted sunlight
    // (atmospheric extinction has already reddened sunRad); clouds occlude it via cloudT.
    const float SUN_R = 0.00465047;
    // Chord length is well-conditioned near alignment and agrees with the
    // angular radius to better than 1 ppm at the solar limb.
    float cosA = cosS;
    float ang = length(dir - sd);
    float halfPixel = u.camRight.w * u.p0.w;
    float disc = 0.0;
    if (ang < SUN_R + halfPixel) {
        float r = ang / SUN_R;
        float mu = sqrt(saturate(1.0 - r * r));
        float coverage = 1.0 - smoothstep(SUN_R - halfPixel, SUN_R + halfPixel, ang);
        disc = (0.30 + 0.70 * pow(mu, 0.60)) * coverage;
    }
    // Water synthesizes the direct reflection via roughness-aware glitter.
    // Keep the aureole narrow: the atmosphere LUT already contains the broad Mie lobe.
    if (u.camFwd.w < 0.5) {
        col += sunRad * (disc * 7.0 * cloudT);
        float tight = exp(-ang * ang * 4800.0) * 0.32;
        float wide = exp(-ang * ang * 180.0) * 0.042;
        col += sunRad * (tight + float3(1.0, 0.88, 0.72) * wide) * cloudT;
    } else {
        float haloR = pow(saturate(cosA), 36.0) * 0.008 + pow(saturate(cosA), 8.0) * 0.003;
        col += sunRad * haloR * cloudT * 0.35;
    }
    if (u.sunColor.w > 0.0) col += lightningRadiance(dir, cloudT);
    return float4(col, 1.0);
}
