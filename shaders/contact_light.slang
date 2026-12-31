[[vk::binding(0, 1)]] RaytracingAccelerationStructure nearScene;

float localVisibility(float3 start, float3 direction, float reach) {
    RayDesc ray;
    ray.Origin = start;
    ray.Direction = direction;
    ray.TMin = 0.0015;
    ray.TMax = reach;
    RayQuery<RAY_FLAG_FORCE_OPAQUE> query;
    query.TraceRayInline(nearScene, RAY_FLAG_NONE, 0xff, ray);
    while (query.Proceed()) {}
    if (query.CommittedStatus() != COMMITTED_TRIANGLE_HIT) return 1.0;
    // Feather hits ending at the trace boundary to avoid a visible ring
    // when an obstacle crosses the light's finite support.
    return smoothstep(0.66 * reach, reach, query.CommittedRayT());
}

void contactLighting(float3 wp, float baseY, float3 normal, float3 sun, inout float sh, inout float3 ambient) {
    // The 24 m scene is recentred after 5 m of travel. A receiver within
    // 14 m and a 5 m ray then always have a complete triangle neighbourhood.
    float fade = saturate(u.p5.w) * (1.0 - smoothstep(10.0, 14.0, length(wp-u.camPosTime.xyz)));
    if (fade <= 0.0) return;
    float3 eye = wp;
    // Rays use the base terrain mesh. Erosion and footprints can move the
    // drawn surface up or down, so start above both interpolated heights.
    eye.y = max(wp.y, baseY) + max(0.002, abs(baseY)*2.e-6);
    if (sh > 0.001 && sun.y > 0.0 && dot(normal,sun) > 0.0) {
        float blocked = 1.0 - localVisibility(eye,sun,5.0);
        // Combine opaque coverage once even where clipmaps also see the rock.
        sh = min(sh, 1.0 - fade*blocked);
    }
    // Four cosine-weighted directions on a ring around the receiver normal.
    // Short traces resolve the loss of skylight under ledges and gravel.
    float3 tx = normalize(float3(normal.y, -normal.x, 0));
    float3 tz = cross(normal, tx);
    float3 a = (tx*0.92718 + tz*0.37461)*0.70710678;
    float3 b = cross(normal, a);
    float3 n = normal*0.70710678;
    float openness = 0.25 * (localVisibility(eye,n+a,0.85) + localVisibility(eye,n-a,0.85)
                           + localVisibility(eye,n+b,0.85) + localVisibility(eye,n-b,0.85));
    ambient *= 1.0 - fade*0.68*(1.0-openness);
}
