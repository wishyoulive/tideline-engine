// HDR bloom chain: bright-pass prefilter + separable 13-tap gaussian (horizontal / vertical).
#include "common.slang"

[[vk::binding(1, 0)]] SamplerState sampClamp;
[[vk::binding(2, 0)]] Texture2D<float4> srcTex;
[[vk::binding(3, 0)]] RWTexture2D<float4> dstImg;

[shader("compute")]
[numthreads(8, 8, 1)]
void bloom_pre_main(uint3 id : SV_DispatchThreadID) {
    uint W = uint(u.p9.x); uint H = uint(u.p9.y);
    if (id.x >= W || id.y >= H) return;
    float2 uv = (float2(id.xy) + 0.5) / float2(float(W), float(H));
    float3 c = srcTex.SampleLevel(sampClamp, uv, 0.0).rgb;
    // Energy-aware soft-knee bright extraction (threshold/knee from quality params): only true
    // HDR highlights (sun, glints, lit foam) feed the bloom chain; sky/cloud midtones stay out.
    float threshold = max(u.p14.z, 0.05);
    float knee = max(u.p14.w, 0.01);
    float br = max(c.r, max(c.g, c.b));
    float soft = clamp(br - threshold + knee, 0.0, 2.0 * knee);
    soft = soft * soft / (4.0 * knee + 1e-4);
    float contrib = max(soft, br - threshold) / max(br, 1e-4);
    c *= max(contrib, 0.0);
    // Highlight energy roll-off: compress ultra-bright sun/glint cores before blurring so the
    // bloom is a compact glow rather than a giant white sheet (energy-aware, not a hard clip).
    float lum = dot(c, float3(0.2126, 0.7152, 0.0722));
    c *= 1.0 / (1.0 + lum * 0.055);
    float maxC = max(c.r, max(c.g, c.b));
    c *= min(1.0, 9.0 / max(maxC, 1e-4));
    dstImg[id.xy] = float4(c, 1.0);
}

float3 blurH(uint2 xy, uint W, uint H) {
    const float w[7] = { 0.1964825501511404, 0.2969069646728344, 0.09447039785044732, 0.010381362401148057, 0.0, 0.0, 0.0 };
    // Use 13-tap gaussian approximated by 7 symmetric weights; spacing 1.55 texels
    float3 sum = float3(0, 0, 0);
    float wsum = 0.0;
    const float ws[7] = { 0.2072, 0.1710, 0.1120, 0.0580, 0.0290, 0.0122, 0.0040 };
    for (int i = -6; i <= 6; i++) {
        int ai = abs(i);
        float3 s = srcTex.SampleLevel(sampClamp, (float2(xy) + 0.5 + float2(float(i) * 1.55, 0.0)) / float2(float(W), float(H)), 0.0).rgb;
        sum += s * ws[ai]; wsum += ws[ai];
    }
    return sum / wsum;
}
float3 blurV(uint2 xy, uint W, uint H) {
    float3 sum = float3(0, 0, 0);
    float wsum = 0.0;
    const float ws[7] = { 0.2072, 0.1710, 0.1120, 0.0580, 0.0290, 0.0122, 0.0040 };
    for (int i = -6; i <= 6; i++) {
        int ai = abs(i);
        float3 s = srcTex.SampleLevel(sampClamp, (float2(xy) + 0.5 + float2(0.0, float(i) * 1.55)) / float2(float(W), float(H)), 0.0).rgb;
        sum += s * ws[ai]; wsum += ws[ai];
    }
    return sum / wsum;
}

[shader("compute")]
[numthreads(8, 8, 1)]
void bloom_h_main(uint3 id : SV_DispatchThreadID) {
    uint W = uint(u.p9.x); uint H = uint(u.p9.y);
    if (id.x >= W || id.y >= H) return;
    dstImg[id.xy] = float4(blurH(id.xy, W, H), 1.0);
}
[shader("compute")]
[numthreads(8, 8, 1)]
void bloom_v_main(uint3 id : SV_DispatchThreadID) {
    uint W = uint(u.p9.x); uint H = uint(u.p9.y);
    if (id.x >= W || id.y >= H) return;
    dstImg[id.xy] = float4(blurV(id.xy, W, H), 1.0);
}
