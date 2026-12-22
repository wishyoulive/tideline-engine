// Final composite: exposure, ACES filmic tonemap, colour grade, bloom, vignette, grain,
// dither, sRGB encode, and our own UI overlay texture (diegetic/console), output to LDR.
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

[shader("fragment")]
float4 post_fs_main(PostVSOut i) : SV_Target {
    float2 uv = i.uv;
    float3 hdr = hdrTex.SampleLevel(sampClamp, uv, 0.0).rgb;
    float3 bloom = bloomTex.SampleLevel(sampClamp, uv, 0.0).rgb;
    float3 col = hdr + bloom * u.p4.y * 0.55;
    col *= u.p4.x; // exposure

    // ACES filmic (Narkowicz fit)
    col = acesFilm(col);

    // --- colour grade: gentle sunset warmth, deeper blues, filmic contrast
    float lum = dot(col, float3(0.2126, 0.7152, 0.0722));
    col = lerp(float3(lum, lum, lum), col, 1.10);                 // saturation
    col = (col - 0.5) * 1.07 + 0.5;                                // contrast
    float3 shadowsTint = float3(0.90, 0.98, 1.10);
    float3 highsTint = float3(1.06, 0.99, 0.90);
    float sh = 1.0 - smoothstep(0.0, 0.42, lum);
    float hi = smoothstep(0.45, 1.0, lum);
    col *= lerp(float3(1, 1, 1), shadowsTint, sh * 0.55);
    col *= lerp(float3(1, 1, 1), highsTint, hi * 0.55);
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
