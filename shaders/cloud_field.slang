// The weather map, volume and high-frequency billows are sampled in the same
// wind frame. q.y is height above the condensation base in units of slab depth.
// The other components are horizontal position in units of one volume period.
static const float CLOUD_PERIOD = 7600.0;
static const float CLOUD_CUTOFF = 50000.0;

float cloudTraversal(float depth, float scale) {
    return max(5360.0*scale, 2.1*depth);
}

float cloudHorizonFade(float range) {
    return 1.0 - smoothstep(21000.0, CLOUD_CUTOFF, range);
}

float3 cloudCoord(float3 pos, float invPeriod, float invDepth) {
    float2 advected = (pos.xz - u.p15.zw * u.p1.x) * invPeriod;
    return float3(advected.x, (pos.y - u.p15.x) * invDepth, advected.y);
}

float3 cloudDelta(float3 dir, float invPeriod, float invDepth) {
    return dir * float3(invPeriod, invDepth, invPeriod);
}

float cloudThreshold(float cover) {
    // Inverse fit to the distribution of column condensate. Sparse cover
    // selects isolated updrafts. At high cover the gaps close into a deck.
    float d = cover - 0.45;
    return 0.502 - d * (0.195 + 0.55 * d*d) + 0.12 * (1.0 - smoothstep(0.0, 0.12, cover));
}

// Signed condensation excess. Even the coarsest light and surface queries
// evaluate the weather at the sample position, never at a ray midpoint.
float cloudCore(float3 q, float threshold) {
    float2 uv = q.xz * (CLOUD_PERIOD / 18000.0) + float2(0.09, 0.21);
    float4 weather = cloudNoiseTex.SampleLevel(sampNoise, uv, 0);
    float3 p = float3(0.8*q.x + 0.6*q.z, 0.215*q.y, 0.8*q.z - 0.6*q.x);
    // Slow turnover of the large cells, with faster rising billows in
    // the detail field. The condensation floor itself stays at the base.
    p.y -= u.p1.x * 0.000040;
    float4 cells = cloudShapeTex.SampleLevel(sampNoise, p + float3(0.32, 0.81, 0.46), 0);
    float water = dot(weather.rgb, float3(0.14, 0.08, 0.05))
                + dot(cells, float4(0.26, 0.17, 0.26, 0.04));
    // The base rises steeply through saturation. Only moist, strong cores
    // survive dilution as entrainment increases toward the inversion.
    float base = saturate(1.0 - q.y / 0.14);
    return water - threshold - 0.10*base*base - (0.31 - 0.17*weather.r)*q.y*q.y;
}

float cloudProfile(float h) {
    return smoothstep(0.0, 0.075, h) * smoothstep(0.0, 0.12, 1.0-h);
}

float cloudBulkDensity(float3 q, float threshold) {
    // Filter the narrow condensation front over unresolved eddies.
    return smoothstep(-0.022, 0.165, cloudCore(q, threshold)) * cloudProfile(q.y);
}
