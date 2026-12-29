// Reduce each 32x32-cell patch in one cooperative group. At 20 Hz the CPU
// receives three 32x20 RGBA32F planes (30 KiB total) from the completed frame.
// tileOut left: speed sum, foam sum, peak speed, wet count (negative on error)
// tileOut right: surface count, submerged count, submerged gas depth, TKE sums
// tileShoreOut: shore wetness, bed dz, wetness+foam, water depth sums
[[vk::binding(0, 0)]] Texture2D<float4> swashState;
[[vk::binding(1, 0)]] RWTexture2D<float4> tileOut;
[[vk::binding(2, 0)]] Texture2D<float4> shoreState;
[[vk::binding(3, 0)]] RWTexture2D<float4> tileShoreOut;
[[vk::binding(4, 0)]] Texture2D<float4> foam;
[[vk::binding(5, 0)]] Texture2D<float4> foamAux;
[[vk::binding(6, 0)]] Texture2D<float4> bed;

groupshared float4 flowSum[64];
groupshared float4 shoreSum[64];
groupshared float4 bubbleSum[64];

[shader("compute")]
[numthreads(8, 8, 1)]
void coast_tiles_main(uint3 tile : SV_GroupID, uint lane : SV_GroupIndex) {
    float4 flow = 0, shore = 0, bubbles = 0;
    for (uint k = lane; k < 1024; k += 64) {
        int3 p = int3(tile.xy * 32 + uint2(k % 32, k / 32), 0);
        float4 s = swashState.Load(p);
        float2 sh = shoreState.Load(p).xy;
        if (!all(isfinite(s)) || s.x < -1e-6 || s.x > 1e4) {
            flow.w = -1e6;
            continue;
        }
        float wetness = isfinite(sh.x) ? saturate(sh.x) : 0;
        shore.x += wetness;
        shore.y += abs(sh.y) < 100 ? sh.y : 0;
        if (s.x <= 0.01) continue;
        float speed = length(s.yz) / s.x;
        if (!isfinite(speed)) { flow.w = -1e6; continue; }
        flow.x += min(speed, 20.0);
        flow.y += saturate(s.w);
        flow.z = max(flow.z, speed);
        flow.w += 1;
        shore.z += saturate(s.w) + wetness * 0.25;
        shore.w += s.x;
        float4 gas = foam.Load(p);
        float4 sample = float4(foamAux.Load(p).z, gas.w, gas.z, bed.Load(p).w);
        if (all(isfinite(sample))) bubbles += max(sample,0.0);
    }
    flowSum[lane] = flow;
    shoreSum[lane] = shore;
    bubbleSum[lane] = bubbles;
    GroupMemoryBarrierWithGroupSync();
    [unroll] for (uint offset = 32; offset > 0; offset >>= 1) {
        if (lane < offset) {
            float4 b = flowSum[lane + offset];
            float4 a = flowSum[lane];
            flowSum[lane] = float4(a.xy+b.xy,max(a.z,b.z),a.w+b.w);
            shoreSum[lane] += shoreSum[lane + offset];
            bubbleSum[lane] += bubbleSum[lane + offset];
        }
        GroupMemoryBarrierWithGroupSync();
    }
    if (lane == 0) {
        tileOut[tile.xy] = flowSum[0];
        tileOut[tile.xy+uint2(32,0)] = bubbleSum[0];
        tileShoreOut[tile.xy] = shoreSum[0];
    }
}
