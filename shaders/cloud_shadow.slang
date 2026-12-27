// Cloud shadow projection onto terrain/ocean/rocks from the same cloud slab/weather state
// used by the sky raymarcher. Sample the cloud field at the sun-ray intersection with the
// cloud slab mid-plane and return visible-sun transmittance (1 = full sun, <1 = cloud shadow).

float cloudShadowTrans(float3 wp, float3 sunDir) {
    float cover = u.p3.w;
    if (cover < 0.004 || sunDir.y <= 0.005) return 1.0;
    float baseY = u.p15.x;
    float topY = u.p15.y;
    if (topY <= baseY + 10.0) return 1.0;
    float sunFade = smoothstep(0.015, 0.14, sunDir.y);
    if (sunFade <= 0.01) return 1.0;
    float hMid = 0.5 * (baseY + topY);
    float t = clamp((hMid - wp.y) / max(sunDir.y, 0.025), 0.0, 18000.0);
    float2 wpos = wp.xz + sunDir.xz * t;
    float time = u.p1.x;
    float2 wuv = wpos * 0.00024 + float2(-u.p15.z, -u.p15.w) * time * 0.00035;
    float weather = cloudNoiseTex.SampleLevel(sampClamp, frac(wuv), 0.0).g;
    float coverEff = saturate(cover * (0.72 + 0.62 * weather) + 0.030 * (weather - 0.5));
    if (coverEff < 0.004) return 1.0;
    float scale = max(u.p13.z, 0.05);
    float invScale = 1.0 / (10500.0 * scale);
    float3 pos = float3(wpos.x, hMid, wpos.y);
    float3 q = float3(pos.x, pos.y * 2.5, pos.z) * invScale
             - float3(u.p15.z, 0.0, u.p15.w) * time * invScale;
    float4 s3 = cloudShapeTex.SampleLevel(sampNoise, q, 0.0);
    float4 s4 = cloudShapeTex.SampleLevel(sampNoise, q * 2.35 + float3(0.13, 0.57, 0.29), 0.0);
    float base = s3.r * 0.50 + s3.g * 0.24 + s3.b * 0.15 + s4.g * 0.11;
    base += (vnoise3(pos * 0.0068 + float3(0.0, 0.7, 0.3), 977u) - 0.5) * 0.085;
    base += (vnoise3(pos * 0.019 + float3(4.1, 1.3, 2.7), 978u) - 0.5) * 0.028;
    float thresh = 0.690 - 0.24 * coverEff + (weather - 0.5) * 0.28;
    float core = smoothstep(thresh, thresh + 0.070, base);
    // cloud optical thickness proxy: denser cores and higher coverage cast deeper shadows
    float optical = core * (0.55 + 0.95 * coverEff) * (0.65 + 0.70 * weather);
    float trans = exp(-1.25 * optical * max(u.p16.x, 0.004) * 120.0);
    // Cloud shadow edge softness (penumbra): one offset sample perpendicular-ish to sun azimuth
    float2 perp = normalize(float2(-sunDir.z, sunDir.x) + float2(1e-4, 0.0));
    float2 wuv2 = wuv + perp * 0.0018;
    float w2 = cloudNoiseTex.SampleLevel(sampClamp, frac(wuv2), 0.0).g;
    float ce2 = saturate(cover * (0.72 + 0.62 * w2) + 0.030 * (w2 - 0.5));
    float3 q2 = q + float3(perp.x, 0.0, perp.y) * 0.018;
    float4 t3 = cloudShapeTex.SampleLevel(sampNoise, q2, 0.0);
    float b2 = t3.r * 0.50 + t3.g * 0.24 + t3.b * 0.15;
    float th2 = 0.690 - 0.24 * ce2 + (w2 - 0.5) * 0.28;
    float core2 = smoothstep(th2, th2 + 0.070, b2);
    trans = min(trans, 1.0 - 0.70 * core2 * (0.55 + 0.95 * ce2));
    return clamp(lerp(1.0, trans, sunFade), 0.08, 1.0);
}
