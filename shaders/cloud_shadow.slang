// Project the same advected condensate along the solar ray onto terrain and water.
#include "cloud_field.slang"

float cloudShadowTrans(float3 wp, float3 sunDir) {
    float cover = saturate(u.p3.w);
    float depth = u.p15.y - u.p15.x;
    if (cover < 0.002 || depth <= 10.0 || wp.y >= u.p15.y || sunDir.y <= 0.005) return 1.0;
    float invPeriod = 1.0 / (CLOUD_PERIOD * max(0.05, u.p13.z));
    float t0 = max(u.p15.x - wp.y, 0.0) / sunDir.y;
    if (t0 >= CLOUD_CUTOFF) return 1.0;
    float t1 = min((u.p15.y - wp.y) / sunDir.y, t0 + cloudTraversal(depth, u.p13.z));
    float threshold = cloudThreshold(cover);
    // Keep the projection fixed when the view quality changes. Switching
    // quadrature nodes can otherwise turn a point on the beach from full
    // shade into direct sunlight while the camera stands still.
    float ds = (t1 - t0) * 0.25;
    float3 q = cloudCoord(wp + sunDir * (t0 + 0.5*ds), invPeriod, 1.0 / depth);
    float3 dq = cloudDelta(sunDir, invPeriod, 1.0 / depth) * ds;
    float sum = 0.0;
    if (u.weather.x > 0.0) {
        float3 uvw = climateCoord(wp + sunDir * (t0 + 0.5*ds));
        float3 delta = climateDelta(sunDir) * ds;
        [loop] for (int j = 0; j < 4; ++j) {
            sum += climateExtinction(q, uvw, threshold, 0.0, false).x;
            q += dq;
            uvw += delta;
        }
        return lerp(1.0, exp(-sum*ds), cloudHorizonFade(t0));
    }
    [unroll] for (int j = 0; j < 4; ++j) {
        sum += cloudBulkDensity(q, threshold);
        q += dq;
    }
    float visibility = exp(-sum * ds * u.p16.x);
    return lerp(1.0, visibility, cloudHorizonFade(t0));
}
