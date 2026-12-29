// Final composite: exposure, ACES filmic tonemap, subtle lens flare + sun shafts, colour grade,
// bloom, vignette, grain, dither, sRGB encode, and our own UI overlay texture (diegetic/console).
#include "common.slang"

[[vk::binding(1, 0)]] SamplerState sampClamp;
[[vk::binding(2, 0)]] Texture2D<float4> hdrTex;
[[vk::binding(3, 0)]] Texture2D<float4> bloomTex;
[[vk::binding(4, 0)]] Texture2D<float4> uiTex;
[[vk::binding(5, 0)]] Texture2D<float4> cloudNoiseTex;
[[vk::binding(6, 0)]] Texture3D<float4> cloudShapeTex;
[[vk::binding(7, 0)]] SamplerState sampNoise;
[[vk::binding(8, 0)]] Texture2D<float4> skyTex;

struct PostVSOut {
    float4 pos : SV_Position;
    [[vk::location(0)]] float2 uv : TEXCOORD0;
};

[shader("vertex")]
PostVSOut post_vs_main(uint vid : SV_VertexID) {
    PostVSOut o;
    float2 p = float2((vid == 1u) ? 3.0 : -1.0, (vid == 2u) ? 3.0 : -1.0);
    o.pos = float4(p, 1.0, 1.0);
    o.uv = float2(p.x * 0.5 + 0.5, p.y * 0.5 + 0.5);
    return o;
}

float3 linearToSrgb(float3 c) {
    float3 lo = c * 12.92;
    float3 hi = 1.055 * pow(max(c, float3(1e-6, 1e-6, 1e-6)), float3(1.0 / 2.4, 1.0 / 2.4, 1.0 / 2.4)) - 0.055;
    return lerp(hi, lo, step(c, float3(0.0031308, 0.0031308, 0.0031308)));
}

float2 sunScreenUV(float3 sd, out bool front) {
    float fwd = dot(sd, u.camFwd.xyz);
    front = fwd > 0.0005;
    float tanH = max(u.camRight.w, 1e-4);
    float aspect = max(u.camUp.w, 1e-4);
    float safeFwd = max(abs(fwd), 1e-4);
    float nx = dot(sd, u.camRight.xyz) / (safeFwd * tanH * aspect);
    float ny = -dot(sd, u.camUp.xyz) / (safeFwd * tanH);
    return float2(nx * 0.5 + 0.5, ny * 0.5 + 0.5);
}

// Soft aperture ghost disc used by the subtle lens flare.
float3 lensGhost(float2 uv, float2 gp, float aspect, float radius, float thickness, float3 tint) {
    float2 d = (uv - gp) * float2(aspect, 1.0);
    float r = length(d);
    float body = 1.0 - smoothstep(radius * 0.25, radius, r);
    float ringOffset = (r - radius * 0.82) / (radius * 0.18);
    float ring = exp(-ringOffset * ringOffset);
    return tint * (body * body * 0.55 + ring * thickness * 0.35);
}

float profPost(float h, float topH) {
    return smoothstep(0.0, 0.085, h) * (1.0 - smoothstep(topH * 0.42, topH + 0.22, h));
}

float postCloudDensity(float3 p, float invS) {
    float3 q = float3(p.x, p.y * 2.5, p.z) * invS - float3(u.p15.z, 0.0, u.p15.w) * u.p1.x * invS;
    float4 s3 = cloudShapeTex.SampleLevel(sampNoise, q, 0.0);
    float4 s4 = cloudShapeTex.SampleLevel(sampNoise, q * 2.35 + float3(0.13, 0.57, 0.29), 0.0);
    float b = s3.r * 0.50 + s3.g * 0.24 + s3.b * 0.15 + s4.g * 0.11;
    b += (vnoise3(p * 0.0068 + float3(0.0, 0.7, 0.3), 977u) - 0.5) * 0.085;
    b += (vnoise3(p * 0.019 + float3(4.1, 1.3, 2.7), 978u) - 0.5) * 0.028;
    float2 wuv = p.xz * 0.00024 + float2(-u.p15.z, -u.p15.w) * u.p1.x * 0.00035;
    float weather = cloudNoiseTex.SampleLevel(sampClamp, frac(wuv), 0.0).g;
    float coverEff = saturate(u.p3.w * (0.72 + 0.62 * weather) + 0.030 * (weather - 0.5));
    float thresh = 0.690 - 0.24 * coverEff + (weather - 0.5) * 0.28;
    float core = smoothstep(thresh + 0.025, thresh + 0.115, b);
    if (core <= 0.003) return 0.0;
    float3 qd = q * 1.75 + float3(0.17, 0.31, 0.53);
    float det = cloudShapeTex.SampleLevel(sampNoise, qd, 0.0).a;
    float det2 = cloudShapeTex.SampleLevel(sampNoise, qd * 3.1 + float3(0.61, 0.23, 0.47), 0.0).a;
    float det3 = cloudShapeTex.SampleLevel(sampNoise, qd * 6.7 + float3(0.37, 0.83, 0.19), 0.0).a;
    float wisp = vnoise3(p * 0.013 + float3(0.006 * u.p1.x, 0.0, 0.004 * u.p1.x), 991u);
    float ero = det * 0.44 + det2 * 0.28 + det3 * 0.22 + wisp * 0.10;
    float dens = saturate(core * 1.15 - (1.0 - core) * ero * 1.05 - 0.055 * (1.0 - det3));
    return saturate(dens * (0.66 + 0.55 * det + 0.26 * det2 + 0.18 * det3));
}

[shader("fragment")]
float4 post_fs_main(PostVSOut i) : SV_Target {
    float2 uv = i.uv;
    float3 hdr = hdrTex.SampleLevel(sampClamp, uv, 0.0).rgb;
    // Recover local contrast lost to bilinear upscaling. Limit the high pass
    // by local range and radiance so HDR sun glints cannot create dark rings.
    if (u.p6.z < 0.5 && (u.p17.x >= 0.999 || u.p17.w > 0.0)) {
        float2 stepUV = u.p0.zw / max(u.p17.x, 0.25);
        float3 a = hdrTex.SampleLevel(sampClamp, uv + float2(stepUV.x, 0), 0).rgb;
        float3 b = hdrTex.SampleLevel(sampClamp, uv - float2(stepUV.x, 0), 0).rgb;
        float3 c = hdrTex.SampleLevel(sampClamp, uv + float2(0, stepUV.y), 0).rgb;
        float3 d = hdrTex.SampleLevel(sampClamp, uv - float2(0, stepUV.y), 0).rgb;
        float3 lo = min(min(a,b), min(c,d)), hi = max(max(a,b), max(c,d));
        float3 mean = 0.25 * (a + b + c + d);
        if (u.p17.x < 0.999) {
            float3 limit = min(hdr * 0.32, (hi - lo) * 0.25);
            hdr += clamp(hdr - mean, -limit, limit) * saturate(u.p17.w);
        } else {
            // Suppress isolated subpixel glints in native-resolution HDR.
            // Connected highlights, the sun and resolved edges stay bright.
            float3 bounded = clamp(hdr, lo * 0.9, hi * 1.1 + 0.012);
            float3 filtered = lerp(bounded, min(mean, bounded * 2.0 + 0.015), 0.38);
            float contrast = abs(dot(mean - bounded, float3(0.213,0.715,0.072)));
            hdr = lerp(bounded, filtered, smoothstep(0.01, 0.15, contrast));
        }
    }
    float3 bloom = bloomTex.SampleLevel(sampClamp, uv, 0.0).rgb;
    float3 col = hdr + bloom * u.p4.y * 0.46;

    // ---- 3D cloud deck interception for cameras inside/above the cloud slab: ray-march the
    // shared cloud density along the view ray and composite it in front of terrain/water, so
    // free-fly can pass through clouds / look down onto a real cloud layer. Ground cameras skip
    // this (sky shader draws clouds above the horizon).
    if (u.p3.w > 0.002) {
        float baseY = u.p15.x, topY = u.p15.y;
        float3 cp = u.camPosTime.xyz;
        float camY = cp.y;
        if (topY > baseY + 10.0 && camY > baseY - 80.0) {
            float3 fwd = skyRayFromUV(uv);
            float up = fwd.y;
            float maxT = 32000.0;
            float t0 = 0.0, t1 = 0.0;
            bool hit = true;
            if (abs(up) < 1e-4) {
                if (camY < baseY || camY > topY) hit = false;
                else { t0 = 0.0; t1 = 6000.0; }
            } else {
                float ta = (baseY - camY) / up;
                float tb = (topY - camY) / up;
                t0 = max(min(ta, tb), 0.0);
                t1 = min(max(ta, tb), maxT);
                if (t1 <= t0 + 1.0) hit = false;
            }
            if (hit) {
                float stepT = (t1 - t0) / 6.0;
                float sc = max(u.p13.z, 0.05);
                float invS = 1.0 / (10500.0 * sc);
                float sigma = max(u.p16.x, 0.0005);
                float tau = 0.0;
                float densSum = 0.0;
                float hSum = 0.0;
                for (int k = 0; k < 6; k++) {
                    float dist = t0 + (float(k) + 0.5) * stepT;
                    float3 p = cp + fwd * dist;
                    float h = saturate((p.y - baseY) / (topY - baseY));
                    float dens = postCloudDensity(p, invS);
                    float prof = smoothstep(0.0, 0.08, h) * (1.0 - smoothstep(0.55, 1.0, h));
                    dens *= prof;
                    tau += dens * sigma * stepT;
                    densSum += dens;
                    hSum += dens * h;
                }
                float alpha = 1.0 - exp(-tau * 0.42);
                // inside the slab, dense local cloud directly around the camera gives whiteout
                if (camY > baseY && camY < topY) {
                    float sc2 = max(u.p13.z, 0.05);
                    float dCam = postCloudDensity(cp, 1.0 / (10500.0 * sc2));
                    float hC = saturate((camY - baseY) / (topY - baseY));
                    dCam *= smoothstep(0.0, 0.08, hC) * (1.0 - smoothstep(0.55, 1.0, hC));
                    alpha = saturate(alpha + dCam * 0.95);
                }
                if (alpha > 0.002) {
                    float shade = saturate(densSum * 3.0);
                    float3 sunL = sunLightRadiance();
                    float3 skyUpC = sampleSky(skyTex, sampClamp, float3(0.0, 1.0, 0.0));
                    float3 neutral = float3(0.50, 0.53, 0.58);
                    float3 cloudCol = sunL * (0.032 + 0.080 * shade)
                                    + lerp(skyUpC, neutral, 0.42) * 1.45
                                    + neutral * 0.16 * shade;
                    cloudCol = lerp(cloudCol * float3(0.86, 0.90, 1.00), cloudCol, shade);
                    col = lerp(col, cloudCol, saturate(alpha));
                }
            }
        }
    }

    // ---- subtle physical lens flare + screen-space crepuscular shafts from the sun, gated by
    // the actual HDR sun visibility (clouds / terrain occlusion) so no flare appears at night
    // or behind occluders. The air-space projection is invalid underwater,
    // where the surface already renders a refracted, shadowed solar image.
    if (u.p6.w < 0.5 && u.p6.z < 0.5 && (u.p14.x > 0.0 || u.p14.y > 0.0)) {
        float3 sunLin = sunLightRadiance();
        float sunLum = dot(sunLin, float3(0.2126, 0.7152, 0.0722));
        bool front = false;
        float2 sunUV = sunScreenUV(normalize(u.sunDir.xyz), front);
        float2 ndcS = abs(sunUV * 2.0 - 1.0);
        float off = max(ndcS.x, ndcS.y);
        float active = (front && sunLum > 0.01) ? (1.0 - smoothstep(0.98, 1.0, off)) : 0.0;
        if (active > 0.001) {
            float3 sunSample = hdrTex.SampleLevel(sampClamp, clamp(sunUV, float2(0.002, 0.002), float2(0.998, 0.998)), 0.0).rgb;
            float lumSun = dot(sunSample, float3(0.2126, 0.7152, 0.0722));
            float vis = saturate((lumSun - 1.05 * sunLum) / max(2.0 * sunLum, 0.05));
            active *= vis * vis;
            float3 sunTint = sunLin / max(sunLum, 0.05);
            float aspect = max(u.camUp.w, 1e-4);
            float2 cUV = sunUV - 0.5;
            float2 asp = float2(aspect, 1.0);
            float2 d2 = (uv - sunUV) * asp;

            // 1) compact anamorphic-ish streak through the sun
            float streak = exp(-abs(d2.y) * 130.0) * exp(-abs(d2.x) * 2.6);
            // 2) aperture ghosts on the line through the screen centre (opposite the sun)
            float3 flare = float3(0.0, 0.0, 0.0);
            flare += lensGhost(uv, 0.5 - cUV * 0.42, aspect, 0.050, 0.5, float3(1.00, 0.62, 0.32)) * 0.26;
            flare += lensGhost(uv, 0.5 - cUV * 0.78, aspect, 0.026, 0.6, float3(0.42, 0.74, 1.00)) * 0.20;
            flare += lensGhost(uv, 0.5 - cUV * 1.18, aspect, 0.065, 0.4, float3(0.85, 0.74, 0.46)) * 0.12;
            flare += lensGhost(uv, 0.5 - cUV * 1.55, aspect, 0.034, 0.6, float3(0.52, 0.64, 1.00)) * 0.13;
            // 3) very faint iris halo ring centred between sun and centre
            float2 hp = (uv - (0.5 - cUV * 0.55)) * asp;
            float hr = length(hp);
            float2 offsets = (hr - float2(0.17,0.11)) / float2(0.010,0.03);
            float halo = dot(exp(-offsets * offsets), float2(0.035,0.020));
            flare += float3(0.70, 0.82, 1.00) * halo;
            flare += sunTint * streak * 0.45;
            float3 sunCol = sunTint * (flare * u.p14.x * active * 0.070);
            // clamp flare energy so it can never become a blown white shape
            float fmax = max(sunCol.r, max(sunCol.g, sunCol.b));
            sunCol *= min(1.0, 0.14 / max(fmax, 1e-4));
            col += sunCol;

            // 4) subtle screen-space god rays (radial bright-source accumulation toward sun)
            float gStr = u.p14.y * active;
            if (gStr > 0.001) {
                int nTaps = (u.p13.x <= 0.5) ? 4 : ((u.p13.x < 1.5) ? 6 : 8);
                float2 delta = (sunUV - uv) / float(nTaps);
                // Integrate the diffuse glow at bin centres. A jittered
                // endpoint intermittently hit the HDR disc itself, projecting
                // bright orange speckles onto objects below the sun.
                float2 suv = uv - delta * 0.5;
                float3 shaft = float3(0.0, 0.0, 0.0);
                float wsum = 0.0;
                for (int k = 0; k < nTaps; k++) {
                    suv += delta;
                    // Reuse the prefiltered bright pass when present.
                    // Limit each sample by luminance, preserving its hue.
                    float3 s = u.p4.y > 0.0 ? bloomTex.SampleLevel(sampClamp, suv, 0.0).rgb
                                            : hdrTex.SampleLevel(sampClamp, suv, 0.0).rgb;
                    float sl = dot(s, float3(0.2126, 0.7152, 0.0722));
                    float m = saturate((sl - 0.12) / 0.88) / (1.0 + 0.7 * sl);
                    float w = 1.0 - float(k) / float(nTaps);
                    shaft += s * m * w;
                    wsum += w;
                }
                shaft /= max(wsum, 1e-4);
                float nearSun = exp(-length((uv - sunUV) * asp) * 1.35);
                col += sunTint * shaft * (gStr * nearSun * 0.022);
            }
        }
    }

    // Mild chromatic adaptation to low-angle sunlight. Keep the warm source
    // and its reflection while recovering cooler shadow detail on the beach.
    float golden = 1.0 - smoothstep(0.04, 0.48, u.sunDir.y);
    col *= lerp(float3(1.0, 1.0, 1.0), float3(0.83, 0.95, 1.23), golden);
    col *= u.p4.x * 0.72;

    // ACES filmic (Narkowicz fit) - neutral, no artificial colour grading: sky, sunlight and
    // water colours come from the physical scattering/absorption models.
    col = acesFilm(col);
    // Photographic display response: mild saturation lift (tunable, bounded to avoid ACES
    // highlight blowout) and gentle midtone contrast.
    float lum = dot(col, float3(0.2126, 0.7152, 0.0722));
    float sat = clamp(u.p16.z, 0.5, 1.5);
    col = max(lerp(float3(lum, lum, lum), col, sat), 0.0);
    col = pow(col, float3(1.035, 1.035, 1.035));
    col = max(col, float3(0.0, 0.0, 0.0));

    // subtle vignette
    float2 q = uv * 2.0 - 1.0;
    float vig = 1.0 - dot(q, q) * 0.085 * u.p4.w;
    col *= clamp(vig, 0.0, 1.0);

    // filmic grain (stronger in shadows, tiny in highlights)
    float gseed = uint(floor(u.p1.x * 24.0));
    float grain = hash21(uv * u.p0.xy, gseed + 5u) - 0.5;
    col += grain * u.p4.z * (0.30 + 0.70 * (1.0 - saturate(lum)));

    col = saturate(col);
    // encode to sRGB in-shader only when the target is a UNORM surface (u.p9.w = 1);
    // an *_SRGB swapchain does the conversion in the hardware.
    if (u.p9.w > 0.5) col = linearToSrgb(col);

    // UI overlay (our own stroke-font texture; straight alpha over display-space color)
    float4 ui = uiTex.SampleLevel(sampClamp, uv, 0.0);
    col = lerp(col, ui.rgb, saturate(ui.a));

    // dither to 8-bit
    float d = (hash21(uv * u.p0.xy, 99u) - 0.5) / 255.0;
    col = saturate(col + float3(d, d, d));
    return float4(col, 1.0);
}
