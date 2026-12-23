// Particle rendering: saltating sand grains (types 0/1) and water spray/splash droplets (types 2/3).
// Sub-pixel energy conservation for grains; small lit droplets for spray (no floating soft puffs).
#include "common.slang"

[[vk::binding(2, 0)]] Texture2D<float4> skyTex;
[[vk::binding(7, 0)]] SamplerState sampSky;
[[vk::binding(10, 0)]] StructuredBuffer<Particle> parts;

struct PSOut {
    float4 pos : SV_Position;
    [[vk::location(0)]] float2 uv : TEXCOORD0;
    [[vk::location(1)]] float4 col : COLOR0;
    [[vk::location(2)]] float2 misc : TEXCOORD1; // x type, y energy
};

[shader("vertex")]
PSOut particles_vs_main(uint vid : SV_VertexID) {
    PSOut o;
    uint pi = vid / 6u;
    uint corner = vid % 6u;
    float2 c = float2((corner == 1u || corner == 3u || corner == 4u) ? 1.0 : -1.0,
                      (corner == 2u || corner == 4u || corner == 5u) ? 1.0 : -1.0);
    Particle p = parts[pi];
    float3 wp = p.posSize.xyz;
    float type = p.velType.w;
    float worldSize = p.posSize.w;
    float3 cam = u.camPosTime.xyz;
    float3 toP = wp - cam;
    float dist = max(length(toP), 0.05);
    float3 V = toP / dist;
    float resY = max(u.p0.y, 1.0);
    float tanH = max(u.camRight.w, 0.05);
    // projected radius in pixels of the true particle radius
    float pxRadius = worldSize * 0.5 / (dist * tanH) * resY * 0.5;
    float minPx = (type > 1.5) ? 1.0 : 0.85;
    float renderPx = max(pxRadius, minPx);
    float energy = clamp((pxRadius * pxRadius) / (renderPx * renderPx), 0.01, 1.0);
    energy *= exp(-dist * 0.045);
    float halfW = renderPx * dist * tanH * 2.0 / resY;
    float3 wpv = wp + (u.camRight.xyz * c.x + u.camUp.xyz * c.y) * halfW;
    o.pos = worldToClip(wpv);
    o.uv = c;

    float3 L = u.sunDir.xyz;
    float cosViewSun = saturate(dot(-V, L));   // forward scattering toward the sun
    float3 sunRad = sunLightRadiance();
    float phase = pow(cosViewSun, 8.0);
    float seed = hashUf(pi * 2654435761u + 17u);
    float glint = pow(hashUf(pi * 747796405u + 7u), 8.0);
    float3 skyAmb = sampleSky(skyTex, sampSky, float3(0.0, 1.0, 0.0));
    float3 col;
    if (type < 1.5) {
        // Solid sand grains: warm diffuse-lit specks with occasional quartz glints.
        col = sunRad * (0.0035 + 0.10 * phase) * float3(1.0, 0.80, 0.58) * (0.5 + 0.7 * seed)
            + skyAmb * 0.028 * float3(1.0, 0.86, 0.70);
        col += sunRad * glint * 0.25 * step(0.86, seed);
    } else {
        // Water droplets: white-ish forward-scattered glints, small; not self-lit smoke.
        float3 dropCol = float3(0.90, 0.95, 1.0);
        col = sunRad * dropCol * (0.012 + 0.42 * phase + 0.16 * glint * (0.4 + 0.6 * cosViewSun))
            + skyAmb * dropCol * 0.16;
        // underwater view: droplets mostly dissolve into the water tint
        col *= 0.8 + 0.2 * seed;
    }
    o.col = float4(col, 1.0);
    o.misc = float2(type, energy);
    return o;
}

[shader("fragment")]
float4 particles_fs_main(PSOut i) : SV_Target {
    float r2 = dot(i.uv, i.uv);
    if (r2 > 1.0) discard;
    float type = i.misc.x;
    float energy = i.misc.y;
    float mask;
    if (type > 1.5) {
        // crisp droplet disc with a soft anti-aliased rim
        mask = smoothstep(1.0, 0.45, r2) * 0.62;
        // tiny specular highlight in upper-left of the droplet
        float hl = smoothstep(0.22, 0.0, dot(i.uv - float2(-0.28, 0.32), i.uv - float2(-0.28, 0.32)));
        mask += hl * 0.35;
    } else {
        mask = smoothstep(1.0, 0.30, r2) * 0.85;
    }
    float3 col = i.col.rgb * mask * energy;
    return float4(col, saturate(mask * energy));
}
