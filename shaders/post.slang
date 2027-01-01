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
[[vk::binding(9, 0)]] Texture2D<float> sceneDepth;
[[vk::binding(10, 0)]] Texture2D<float4> indirectTex;

struct PostVSOut {
    float4 pos : SV_Position;
    [[vk::location(0)]] float2 uv : TEXCOORD0;
    [[vk::location(1)]] nointerpolation float3 invSky : TEXCOORD1;
};

[shader("vertex")]
PostVSOut post_vs_main(uint vid : SV_VertexID) {
    PostVSOut o;
    float2 p = float2((vid == 1u) ? 3.0 : -1.0, (vid == 2u) ? 3.0 : -1.0);
    o.pos = float4(p, 1.0, 1.0);
    o.uv = float2(p.x * 0.5 + 0.5, p.y * 0.5 + 0.5);
    // The whole scene uses the same diffuse sky irradiance. Do this once
    // per full-screen triangle vertex rather than in every receiver.
    o.invSky = 0.0;
    if (u.skyWeight[6].w > 0.0)
        o.invSky = PI / max(0.003,skyIrradiance(skyTex,sampClamp,u.sunDir.xyz));
    return o;
}

// present() saturates before conversion, and only the linear branch is
// used near black.
float3 linearToSrgb(float3 c) {
    float3 lo = c * 12.92;
    float3 hi = 1.055 * pow(c, float3(1.0 / 2.4, 1.0 / 2.4, 1.0 / 2.4)) - 0.055;
    return select(c <= 0.0031308, lo, hi);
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
    float d2 = dot(d, d);
    // At 3 radii the body is zero and the ring falls below exp(-146),
    // smaller than even a subnormal float. Skip its sqrt and exponential.
    if (d2 >= 9.0 * radius * radius) return 0.0;
    float r = sqrt(d2);
    float body = 1.0 - smoothstep(radius * 0.25, radius, r);
    float ringOffset = (r - radius * 0.82) / (radius * 0.18);
    float ring = exp(-ringOffset * ringOffset);
    return tint * (body * body * 0.55 + ring * thickness * 0.35);
}

float3 lensFlare(float2 uv, float2 sunUV, float aspect, float3 sunTint, float active) {
    if (u.p14.x <= 0.0 || active <= 0.0) return 0.0;
    float2 cUV = sunUV - 0.5;
    float2 asp = float2(aspect, 1.0);
    float2 d2 = (uv - sunUV) * asp;

    // Horizontal streak through the sun.
    float streak = exp(-abs(d2.y) * 130.0) * exp(-abs(d2.x) * 2.6);
    // Aperture ghosts opposite the sun, along the line through the centre.
    float3 flare = float3(0.0, 0.0, 0.0);
    flare += lensGhost(uv, 0.5 - cUV * 0.42, aspect, 0.050, 0.5, float3(1.00, 0.62, 0.32)) * 0.26;
    flare += lensGhost(uv, 0.5 - cUV * 0.78, aspect, 0.026, 0.6, float3(0.42, 0.74, 1.00)) * 0.20;
    flare += lensGhost(uv, 0.5 - cUV * 1.18, aspect, 0.065, 0.4, float3(0.85, 0.74, 0.46)) * 0.12;
    flare += lensGhost(uv, 0.5 - cUV * 1.55, aspect, 0.034, 0.6, float3(0.52, 0.64, 1.00)) * 0.13;
    // Outside this radius both halo Gaussians underflow (offsets > 11).
    float2 hp = (uv - (0.5 - cUV * 0.55)) * asp;
    float r2 = dot(hp, hp);
    if (r2 < 0.45 * 0.45) {
        float hr = sqrt(r2);
        float2 offsets = (hr - float2(0.17,0.11)) / float2(0.010,0.03);
        float halo = dot(exp(-offsets * offsets), float2(0.035,0.020));
        flare += float3(0.70, 0.82, 1.00) * halo;
    }
    flare += sunTint * streak * 0.45;
    float3 sunCol = sunTint * (flare * u.p14.x * active * 0.070);
    // Cap flare energy at bright sources.
    float fmax = max(sunCol.r, max(sunCol.g, sunCol.b));
    return sunCol * min(1.0, 0.14 / max(fmax, 1e-4));
}

// Each quality tier passes a fixed count. Unroll the taps to let the GPU
// overlap texture reads, preserving the sample positions and blend order.
float3 integrateShafts(Texture2D<float4> source, float2 uv, float2 sunUV, int nTaps) {
    float2 delta = (sunUV - uv) / float(nTaps);
    // Integrate the diffuse glow at bin centres. A jittered
    // endpoint intermittently hit the HDR disc itself, projecting
    // bright orange speckles onto objects below the sun.
    float2 suv = uv - delta * 0.5;
    float3 shaft = float3(0.0, 0.0, 0.0);
    float wsum = 0.0;
    [unroll] for (int k = 0; k < nTaps; k++) {
        suv += delta;
        // Limit each sample by luminance, preserving its hue.
        float3 s = source.SampleLevel(sampClamp, suv, 0.0).rgb;
        float sl = dot(s, float3(0.2126, 0.7152, 0.0722));
        float m = saturate((sl - 0.12) / 0.88) / (1.0 + 0.7 * sl);
        float w = 1.0 - float(k) / float(nTaps);
        shaft += s * m * w;
        wsum += w;
    }
    return shaft / max(wsum, 1e-4);
}

float3 sunShafts(float2 uv, float2 sunUV, int nTaps) {
    // Choose the prefiltered bright pass, when present, once per ray.
    if (u.p4.y > 0.0) return integrateShafts(bloomTex, uv, sunUV, nTaps);
    return integrateShafts(hdrTex, uv, sunUV, nTaps);
}

#include "cloud_transport.slang"

struct Presentation {
    uint srgbAttachment;
    uint hasUI;
};
[[vk::push_constant]] ConstantBuffer<Presentation> presentation;

#include "local_light.slang"

// Below cloud base the foreground volume march in develop() is inactive.
// Sky pixels are still integrated in the sky pass.
[[vk::constant_id(0)]] const uint BELOW_CLOUD_BASE = 0;

[shader("fragment")]
float4 post_bounce_main(PostVSOut i) : SV_Target {
    int2 p=int2(i.uv*u.p9.xy);
    if (hdrTex.Load(int3(p,0)).a>=0.995) return 0.0;
    float z=viewDistance(p);
    return float4(localDiffuse(p,z,i.invSky),min(z,27.0));
}

float4 develop(PostVSOut i) {
    float2 uv=i.uv;
    float4 surface=hdrTex.SampleLevel(sampClamp,uv,0.0);
    float3 hdr = surface.rgb;
    // Recover local contrast lost to bilinear upscaling. Limit the high pass
    // by local range and radiance so HDR sun glints cannot create dark rings.
    if (u.p6.z < 0.5 && (u.p17.x >= 0.999 || u.p17.w > 0.0)) {
        float2 stepUV = 1.0 / u.p9.xy;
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
    if (u.skyWeight[6].w>0.0 && surface.a<0.995) {
        int2 p=min(int2(uv*u.p9.xy),int2(u.p9.xy)-1);
        float z=viewDistance(p);
        float3 response=u.skyWeight[7].w>0.0 ?
            filterDiffuse(uv,z) : localDiffuse(p,z,i.invSky);
        hdr *= 1.0+saturate(1.0-surface.a)*response;
    }
    float3 bloom = bloomTex.SampleLevel(sampClamp, uv, 0.0).rgb;
    float3 col = hdr + bloom * u.p4.y * 0.46;

    // At altitude an entire cloud bank can be behind a nearby rock or
    // stream. End the ray at the visible surface. Only the upward sky
    // background was integrated already. Use scene pixels before upscale.
    if (BELOW_CLOUD_BASE == 0 && u.p3.w >= 0.002 && u.camPosTime.y > u.p15.x &&
        u.p6.w < 0.5 && u.p6.z < 0.5) {
        float3 dir = skyRayFromUV(uv);
        int2 ip = min(int2(uv*u.p9.xy),int2(u.p9.xy)-1);
        float depth = sceneDepth.Load(int3(ip,0));
        if (dir.y <= 0.0 || depth < 1.0) {
            // Vulkan perspective, depth in [0,1]. Invert to forward
            // distance, then convert to distance along the unit ray.
            float nearZ = u.p6.x;
            float forward = nearZ / ((1.0-depth) + depth*nearZ/u.p9.w);
            float limit = depth < 1.0 ? forward / max(dot(dir,u.camFwd.xyz),1e-5) : 1e8;
            float3 sd = normalize(u.sunDir.xyz);
            float3 ambient = clearSkyAmbientUp(skyTex, sampClamp) * u.p16.w;
            float cloudT;
            float4 cl = marchVolumetricClouds(dir, sd, ambient, cloudT, limit);
            float4 ice = highIceClouds(dir, sd, sunLightRadiance(), saturate(u.p3.w), limit);
            float4 front = dir.y <= 0.0 ? ice : cl;
            float4 back = dir.y <= 0.0 ? cl : ice;
            col = (col * (1.0 - back.a) + back.rgb) * (1.0 - front.a) + front.rgb;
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
            col += lensFlare(uv, sunUV, aspect, sunTint, active);

            // Screen-space shafts integrate bright sources towards the sun.
            float gStr = u.p14.y * active;
            if (gStr > 0.001) {
                float3 shaft;
                if (u.p13.x <= 0.5) shaft = sunShafts(uv, sunUV, 4);
                else if (u.p13.x < 1.5) shaft = sunShafts(uv, sunUV, 6);
                else shaft = sunShafts(uv, sunUV, 8);
                float2 asp = float2(aspect, 1.0);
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

    return float4(col, lum);
}

float4 present(float4 developed, PostVSOut i) {
    // Anchor grain and dither to physical pixels across render scales.
    // Use the nonnegative physical pixel directly for the UI fetch and
    // share the coordinate portion of hash21 between grain and dither.
    uint2 px = uint2(i.pos.xy);
    uint key = px.x * 0x9E3779B1u ^ px.y * 0x85EBCA77u;
    float3 col = developed.rgb;
    if (u.p4.z > 0.0) {
        uint gseed = uint(floor(u.p1.x * 24.0));
        float grain = hashUf(key ^ ((gseed + 5u) * 0xC2B2AE3Du)) - 0.5;
        col += grain * u.p4.z * (1.0 - 0.70 * saturate(developed.a));
    }
    // The screenshot and swapchain can have different transfer functions.
    // Blend straight-alpha UI in its own (display) space before the final
    // 8-bit quantisation, at one UI texel per physical output pixel.
    col = linearToSrgb(saturate(col));
    if (presentation.hasUI != 0u) {
        float4 ui = uiTex.Load(int3(px, 0));
        col = lerp(col, ui.rgb, saturate(ui.a));
    }

    // Dither before 8-bit quantisation.
    float d = (hashUf(key ^ (99u * 0xC2B2AE3Du)) - 0.5) / 255.0;
    col = saturate(col + float3(d, d, d));
    if (presentation.srgbAttachment != 0u) {
        col = select(col <= 0.04045, col * (1.0 / 12.92), pow((col + 0.055) * (1.0 / 1.055), 2.4));
    }
    return float4(col, 1.0);
}

[shader("fragment")]
float4 post_fs_main(PostVSOut i) : SV_Target {
    return present(develop(i), i);
}

[shader("fragment")]
float4 post_scene_main(PostVSOut i) : SV_Target {
    return develop(i);
}

// Five bilinear reads approximate separable Catmull-Rom. Fold the two
// positive weights into the texture unit, omit the four tiny corner terms
// and renormalise so a constant patch stays constant at every subpixel.
float4 reconstruct(float2 uv) {
    float2 dim = u.p9.xy;
    float2 pixel = uv * dim - 0.5;
    float2 base = floor(pixel) + 0.5;
    float2 f = frac(pixel);

    // At exact 2x and 4x sizes each output pixel belongs to one of
    // two or four cubic phases per axis. Use the same analytic weights
    // evaluated at those phases. The CPU selects the phase count from
    // the actual dimensions, including rounded adaptive target sizes.
    float2 offset, weight;
    if (u.p9.z == 2.0) {
        // The negative lobes are -outer*(1-f) and -outer*f. Fold the
        // central weights and renormalise the five-tap cross once.
        float2 outer = 0.5 * f * (1.0 - f);
        float2 mid = 1.0 + outer;
        float2 w2 = f * (0.5 + f * (2.0 - 1.5 * f));
        offset = w2 / mid;
        weight = outer * mid.yx / (1.0 - outer.x * outer.y);
    } else if (u.p9.z == 3.0) {
        // f = 1/4 or 3/4 on both axes, so the outer weight is 3/32.
        offset = 0.5 + (f - 0.5) * (41.0/35.0);
        weight = 3.0/29.0;
    } else {
        // For f = {1,3,5,7}/8 the outer weights are 7/128 or 15/128.
        // For outer weight o the central offset from 1/2 is
        // (f-1/2)*(1+3o)/(1+o). Evaluate the same cross weights as above
        // for each of the four horizontal/vertical pairings.
        bool2 edge = abs(f - 0.5) > 0.25;
        offset = 0.5 + (f - 0.5) * select(edge, 149.0/135.0, 173.0/143.0);
        weight = select(edge, select(edge.yx, 7.0/121.0, 1001.0/16279.0),
                              select(edge.yx, 2025.0/16279.0, 15.0/113.0));
    }
    float2 invDim = rcp(dim);
    float2 c = (base + offset) * invDim;
    float2 l = (base - 1.0) * invDim, h = (base + 2.0) * invDim;
    float2 wr = weight * f, wl = weight - wr;
    float4 centre = hdrTex.SampleLevel(sampClamp, c, 0);
    float4 detail = centre * (weight.x + weight.y)
                  - wl.x * hdrTex.SampleLevel(sampClamp, float2(l.x, c.y), 0)
                  - wr.x * hdrTex.SampleLevel(sampClamp, float2(h.x, c.y), 0)
                  - wl.y * hdrTex.SampleLevel(sampClamp, float2(c.x, l.y), 0)
                  - wr.y * hdrTex.SampleLevel(sampClamp, float2(c.x, h.y), 0);
    // Bound overshoot at white foam, leaf edges and glints.
    float4 limit = min(0.04, centre * 0.30);
    return centre + clamp(detail, -limit, limit);
}

[shader("fragment")]
float4 post_resolve_main(PostVSOut i) : SV_Target {
    float4 c;
    if (u.p9.z <= 1.5) {
        c = hdrTex.SampleLevel(sampClamp, i.uv, 0);
    } else if (u.p4.z <= 0.0) {
        // Film grain alone consumes luminance. This branch is uniform
        // across the frame and lets the filter read and blend RGB only.
        c = float4(reconstruct(i.uv).rgb, 0.0);
    } else {
        c = reconstruct(i.uv);
    }
    return present(c, i);
}
