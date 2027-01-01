// Conservative depth-only coverage for the opaque part of the displaced ocean.
// The vertex stage is identical to the colour pass. Require both depth
// estimates to be fully opaque throughout the blend zone, leaving the
// shallow band and crossing pixels for normal terrain and water compositing.
#include "common.slang"

[[vk::binding(1, 0)]] SamplerState sampClamp;
[[vk::binding(5, 0)]] Texture2D<float> heightTex;
[[vk::binding(8, 0)]] Texture2D<float4> swashTex;

[[vk::binding(25, 0)]] Texture2D<float4> foamTex;

struct CoverIn {
    [[vk::location(0)]] float3 wp : TEXCOORD0;
    [[vk::location(1)]] float4 simSlope : TEXCOORD1;
};

[shader("fragment")]
void ocean_cover_fs_main(CoverIn i) {
    float2 p = i.wp.xz;
    float weight = swashDomainWeight(p,18.0);
    if(weight > 0.0) {
        float inDomain;
        float4 sw = swashSample(swashTex,p,inDomain);
        // A drawdown larger than the remaining water depth can expose
        // the back of a bore behind a translucent foreground tongue.
        // Leave these crossings for normal terrain/water compositing.
        if(inDomain < 0.5 || !(i.wp.y + sw.x >= u.p1.z)) discard;
        if (!(sw.x >= 0.35)) {
            // The raised drape in ocean.slang is completely opaque once
            // both parallax and coverage saturate. The cheap state test
            // rejects most pixels. Confirm air against the actual gas
            // texture so old saves or a tracer toggle remain safe.
            if (weight<1.0 || u.p7.w<=0.5 || sw.x<0.032 || sw.w<0.25) discard;
            float3 v = u.camPosTime.xyz-i.wp;
            float p2 = sw.x*sw.x*dot(v.xz,v.xz);
            if (p2 < 0.125*0.125*max(v.y*v.y,0.035*0.035*max(dot(v,v),1e-8))) discard;
            float2 gas = swashSample(foamTex,p,inDomain).xy;
            // 0.8 mm covers at least 24.8% even if all gas is thick.
            if (!(gas.x+gas.y >= 0.0008)) discard;
        }
    }
    if(weight < 1.0 && !(u.p1.z - heightSample(heightTex,sampClamp,p) >= 0.35)) discard;
    if(any(isnan(i.simSlope))) discard;
}
