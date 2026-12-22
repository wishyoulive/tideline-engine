// Particle rendering: sub-pixel energy-conserving dust specks, saltating sand, sunlit surf mist.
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
    float minPx = (type > 1.5) ? 1.4 : 1.15;
    float renderPx = max(pxRadius, minPx);
    // energy conservation for sub-pixel motes: spread energy over at least min pixel footprint
    float energy = clamp((pxRadius * pxRadius) / (renderPx * renderPx), 0.02, 1.0);
    // billboard world half-size so the quad covers renderPx pixels
    float halfW = renderPx * dist * tanH * 2.0 / resY;
    float3 wpv = wp + (u.camRight.xyz * c.x + u.camUp.xyz * c.y) * halfW;
    o.pos = worldToClip(wpv);
    o.uv = c;
    // lighting: forward-scattered sunlight (dust glowing toward the sun) + cool sky ambient
    float3 L = u.sunDir.xyz;
    float cosViewSun = saturate(dot(V, L));
    float3 sunRad = u.sunColor.rgb * u.sunDir.w;
    float phase = pow(cosViewSun, 5.0);
    float seed = hashUf(pi * 2654435761u);
    float glint = pow(hashUf(pi * 747796405u + 7u), 6.0);
    float3 skyAmb = sampleSky(skyTex, sampSky, float3(0.0, 1.0, 0.0));
    float3 col;
    if (type < 0.5) {
        // dust / salt: strongly forward scattering, warm glints when backlit
        float ph2 = pow(cosViewSun, 12.0);
        col = sunRad * (0.0015 + 0.85 * ph2 * (0.20 + 0.9 * glint)) + skyAmb * 0.025;
        col *= 0.45 + 1.2 * seed;
    } else if (type < 1.5) {
        // saltating sand grains: warm lit specks, less forward scattering
        col = sunRad * (0.004 + 0.16 * phase) * float3(1.0, 0.82, 0.62) + skyAmb * 0.025;
    } else {
        // surf mist/spray: bright white droplets, forward lit
        col = sunRad * (0.06 + 0.55 * phase) * float3(0.95, 0.97, 1.0) + skyAmb * 0.20;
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
        // soft mist puff with noisy breakup
        float n = vnoise2(i.uv * 2.3 + float2(float(i.pos.x) * 0.013, float(i.pos.y) * 0.017), 901u);
        mask = smoothstep(1.0, 0.15, r2) * (0.45 + 0.65 * n);
        mask *= 0.30;
    } else {
        // hard little grain with soft edge (anti-aliased dot)
        mask = smoothstep(1.0, 0.35, r2);
        mask *= (type < 0.5) ? 0.22 : 0.20;
    }
    float3 col = i.col.rgb * mask * energy;
    return float4(col, mask * energy);
}
