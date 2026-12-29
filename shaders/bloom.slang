// HDR bloom chain: bright-pass prefilter + separable 9-fetch Gaussian (horizontal / vertical).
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

// Fold neighbouring taps of a normalized 17-point Gaussian (sigma = 3)
// into one bilinear read at their weighted centre on each side.
float3 blur(uint2 xy, uint W, uint H, float2 axis) {
    float2 size = float2(W, H);
    float2 uv = (float2(xy) + 0.5) / size;
    float2 stepUV = axis / size;
    float3 sum = srcTex.SampleLevel(sampClamp, uv, 0.0).rgb * 0.133571220;
    sum += (srcTex.SampleLevel(sampClamp, uv + stepUV * 1.4584295, 0.0).rgb
          + srcTex.SampleLevel(sampClamp, uv - stepUV * 1.4584295, 0.0).rgb) * 0.233308433;
    sum += (srcTex.SampleLevel(sampClamp, uv + stepUV * 3.4039848, 0.0).rgb
          + srcTex.SampleLevel(sampClamp, uv - stepUV * 3.4039848, 0.0).rgb) * 0.135927811;
    sum += (srcTex.SampleLevel(sampClamp, uv + stepUV * 5.3518058, 0.0).rgb
          + srcTex.SampleLevel(sampClamp, uv - stepUV * 5.3518058, 0.0).rgb) * 0.051383178;
    sum += (srcTex.SampleLevel(sampClamp, uv + stepUV * 7.3029407, 0.0).rgb
          + srcTex.SampleLevel(sampClamp, uv - stepUV * 7.3029407, 0.0).rgb) * 0.012594969;
    return sum;
}

[shader("compute")]
[numthreads(8, 8, 1)]
void bloom_h_main(uint3 id : SV_DispatchThreadID) {
    uint W = uint(u.p9.x); uint H = uint(u.p9.y);
    if (id.x >= W || id.y >= H) return;
    dstImg[id.xy] = float4(blur(id.xy, W, H, float2(1,0)), 1.0);
}
[shader("compute")]
[numthreads(8, 8, 1)]
void bloom_v_main(uint3 id : SV_DispatchThreadID) {
    uint W = uint(u.p9.x); uint H = uint(u.p9.y);
    if (id.x >= W || id.y >= H) return;
    dstImg[id.xy] = float4(blur(id.xy, W, H, float2(0,1)), 1.0);
}
