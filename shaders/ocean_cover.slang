// Conservative depth-only coverage for the opaque part of the displaced ocean.
// The vertex stage is identical to the colour pass. Require both depth
// estimates to be fully opaque throughout the blend zone, leaving the
// shallow band and crossing pixels for normal terrain and water compositing.
#include "common.slang"

[[vk::binding(1, 0)]] SamplerState sampClamp;
[[vk::binding(5, 0)]] Texture2D<float> heightTex;
[[vk::binding(8, 0)]] Texture2D<float4> swashTex;

struct CoverIn {
    [[vk::location(0)]] float3 wp : TEXCOORD0;
    [[vk::location(1)]] float2 simSlope : TEXCOORD1;
};

[shader("fragment")]
void ocean_cover_fs_main(CoverIn i) {
    float2 p = i.wp.xz;
    float weight = swashDomainWeight(p,18.0);
    if(weight > 0.0) {
        float inDomain;
        float depth = swashSample(swashTex,p,inDomain).x;
        if(inDomain < 0.5 || !(depth >= 0.35)) discard;
    }
    if(weight < 1.0 && !(u.p1.z - heightSample(heightTex,sampClamp,p) >= 0.35)) discard;
    if(any(isnan(i.simSlope))) discard;
}
