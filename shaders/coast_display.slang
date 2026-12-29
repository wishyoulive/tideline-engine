// Display-only conservative transfer. One workgroup spans one common
// 2 m square, with 3x3 CPU cells and 8x8 display cells. The CPU solver
// retains its native state. See coast_remap.h for the double-precision map.
struct Cell {
    float4 state;  // h, qx, qz, legacy foam coverage
    float4 bed;    // wetness, sediment, stranded foam, specific TKE
    float4 foam;   // thick, raft, submerged gas, submerged bubble number
    float4 aux;    // dx, dz, surface bubble number, age
    float4 shore;  // wetness, elevation change, compaction, armour
};

[[vk::binding(0, 0)]] StructuredBuffer<Cell> source;
[[vk::binding(1, 0)]] [[vk::image_format("rgba32f")]] RWTexture2D<float4> stateOut;
[[vk::binding(2, 0)]] [[vk::image_format("rgba32f")]] RWTexture2D<float4> bedOut;
[[vk::binding(3, 0)]] [[vk::image_format("rgba32f")]] RWTexture2D<float4> foamOut;
[[vk::binding(4, 0)]] [[vk::image_format("rgba32f")]] RWTexture2D<float4> auxOut;
[[vk::binding(5, 0)]] [[vk::image_format("rgba32f")]] RWTexture2D<float4> shoreOut;

groupshared Cell tile[9];

float4 overlap(float4 a, float4 b, float4 c, float4 d, float4 w) {
    return (a*w.x + b*w.y) + (c*w.z + d*w.w);
}

[shader("compute")]
[numthreads(8, 8, 1)]
void coast_display_main(uint3 group : SV_GroupID, uint3 local : SV_GroupThreadID,
                        uint lane : SV_GroupIndex) {
    if (group.x >= 128 || group.y >= 80 || group.z != 0) return;
    if (lane < 9) {
        uint2 p = group.xy * 3 + uint2(lane % 3, lane / 3);
        Cell donor = source[p.y * 384 + p.x];
        // Transfer moments so a dry neighbour cannot dilute the energy of
        // moving water, or clear water change the age of an adjacent raft.
        donor.bed.w *= donor.state.x;
        donor.aux.xyw *= donor.foam.x + donor.foam.y;
        tile[lane] = donor;
    }
    GroupMemoryBarrierWithGroupSync();

    // Each destination spans three units on a 24x24 lattice. At most two
    // donors per axis intersect it. Index the final included unit (+2),
    // never the far edge (+3), to keep the last lane inside its own tile.
    uint2 start = local.xy * 3;
    uint2 first = start >> 3;
    uint2 last = (start + 2) >> 3;
    float2 lo = float2(min((first + 1) * 8 - start, uint2(3, 3)));
    float2 hi = 3.0 - lo;
    float4 w = float4(lo.x*lo.y, hi.x*lo.y, lo.x*hi.y, hi.x*hi.y);
    Cell a = tile[first.y*3 + first.x], b = tile[first.y*3 + last.x];
    Cell c = tile[last.y*3 + first.x], d = tile[last.y*3 + last.x];
    float4 state = overlap(a.state, b.state, c.state, d.state, w);
    float4 bed   = overlap(a.bed,   b.bed,   c.bed,   d.bed,   w);
    float4 foam  = overlap(a.foam,  b.foam,  c.foam,  d.foam,  w);
    float4 aux   = overlap(a.aux,   b.aux,   c.aux,   d.aux,   w);
    float4 shore = overlap(a.shore, b.shore, c.shore, d.shore, w);

    // Weights sum to 9 per destination and 64 per source. The physical
    // area factor includes the rounded CPU spacing from coast_contract.h.
    const float area = (0.6666667 * 0.6666667) / (64.0 * 0.25 * 0.25);
    const float mean = 1.0 / 9.0;
    float surface = foam.x + foam.y;
    bed.w = state.x > 0.0 ? bed.w / state.x : 0.0;
    aux.xyw = surface > 0.0 ? aux.xyw / surface : float3(0.0);
    uint2 pixel = group.xy * 8 + local.xy;
    stateOut[pixel] = float4(state.xyz * area, state.w * mean);
    bedOut[pixel] = float4(saturate(bed.x * mean), bed.yz * area, bed.w);
    foamOut[pixel] = foam * area;
    aux.z *= area;
    auxOut[pixel] = aux;
    shore.xzw = saturate(shore.xzw * mean);
    shore.y *= area;
    shoreOut[pixel] = shore;
}
