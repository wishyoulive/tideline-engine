// Final composite: exposure, ACES filmic tonemap, subtle lens flare + sun shafts, colour grade,
// bloom, vignette, grain, dither, sRGB encode, and our own UI overlay texture (diegetic/console).
#include "common.slang"

[[vk::binding(1, 0)]] SamplerState sampClamp;
[[vk::binding(2, 0)]] Texture2D<float4> hdrTex;
[[vk::binding(3, 0)]] Texture2D<float4> bloomTex;
[[vk::binding(4, 0)]] Texture2D<float4> uiTex;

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
    float body = smoothstep(radius, radius * 0.25, r);
    float ring = exp(-pow((r - radius * 0.82) / (radius * 0.18), 2.0));
    return tint * (body * body * 0.55 + ring * thickness * 0.35);
}

[shader("fragment")]
float4 post_fs_main(PostVSOut i) : SV_Target {
    float2 uv = i.uv;
    float3 hdr = hdrTex.SampleLevel(sampClamp, uv, 0.0).rgb;
    float3 bloom = bloomTex.SampleLevel(sampClamp, uv, 0.0).rgb;
    float3 col = hdr + bloom * u.p4.y * 0.46;

    // ---- subtle physical lens flare + screen-space crepuscular shafts from the sun, gated by
    // the actual HDR sun visibility (clouds / terrain occlusion) so no flare appears at night
    // or behind occluders. All contributions are bounded well below highlight clipping.
    {
        float3 sunLin = sunLightRadiance();
        float sunLum = dot(sunLin, float3(0.2126, 0.7152, 0.0722));
        bool front = false;
        float2 sunUV = sunScreenUV(normalize(u.sunDir.xyz), front);
        float2 ndcS = abs(sunUV * 2.0 - 1.0);
        float off = max(ndcS.x, ndcS.y);
        float active = (front && sunLum > 0.01) ? (1.0 - smoothstep(1.05, 1.45, off)) : 0.0;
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
            float halo = exp(-pow((hr - 0.17) / 0.010, 2.0)) * 0.035 + exp(-pow((hr - 0.11) / 0.03, 2.0)) * 0.020;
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
                float2 suv = uv + delta * (hash21(uv * u.p0.xy, 7u) - 0.5);
                float3 shaft = float3(0.0, 0.0, 0.0);
                float wsum = 0.0;
                for (int k = 0; k < nTaps; k++) {
                    suv += delta;
                    float3 s = hdrTex.SampleLevel(sampClamp, clamp(suv, float2(0.002, 0.002), float2(0.998, 0.998)), 0.0).rgb;
                    float sl = dot(s, float3(0.2126, 0.7152, 0.0722));
                    float m = saturate((sl - 0.75) / 1.8);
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

    col *= u.p4.x; // exposure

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
