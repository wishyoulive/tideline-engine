// Procedural foliage renderer: trunks/branches (bark) and leaves/fronds/blades/needles.
// Geometry is built once from the engine's cellular plant architecture; per-frame node
// transforms + plant tissue state come from the botany engine snapshot SSBOs.
#include "common.slang"

[[vk::binding(1, 0)]] SamplerState sampClamp;
[[vk::binding(2, 0)]] Texture2D<float4> skyTex;
[[vk::binding(3, 0)]] Texture2D<float> shadowTex;
[[vk::binding(7, 0)]] SamplerState sampSky;
[[vk::binding(13, 0)]] Texture2D<float4> cloudNoiseTex;
[[vk::binding(17, 0)]] Texture3D<float4> cloudShapeTex;
[[vk::binding(18, 0)]] SamplerState sampNoise;

struct FoliageNode { float4 posScale; float4 quat; };
struct FoliagePlantState { float4 a; float4 b; };

[[vk::binding(28, 0)]] StructuredBuffer<FoliageNode> fNodes;
[[vk::binding(29, 0)]] StructuredBuffer<FoliagePlantState> fPlants;

#include "cloud_shadow.slang"

struct VSIn {
    [[vk::location(0)]] float3 pos : POSITION;
    [[vk::location(1)]] float3 nrm : NORMAL;
    [[vk::location(2)]] float2 uv : TEXCOORD0;
    [[vk::location(3)]] float4 extra : TEXCOORD1; // x=nodeIndex, y=plantIndex, z=tissue, w=ao
};

struct VSOut {
    float4 pos : SV_Position;
    [[vk::location(0)]] float3 wp : TEXCOORD0;
    [[vk::location(1)]] float3 nrm : TEXCOORD1;
    [[vk::location(2)]] float2 uv : TEXCOORD2;
    [[vk::location(3)]] float4 extra : TEXCOORD3;
    [[vk::location(4)]] float plantIdx : TEXCOORD4;
};

float3 qrotF(float4 q, float3 v) {
    float3 u = q.xyz;
    float3 t = cross(u, v) * 2.0;
    return v + t * q.w + cross(u, t);
}

[shader("vertex")]
VSOut foliage_vs_main(VSIn i) {
    VSOut o;
    int ni = clamp((int)(i.extra.x + 0.5), 0, max(0, 16384 - 1));
    FoliageNode nd = fNodes[ni];
    float3 lpos = i.pos;
    float tissue = i.extra.z;
    // Fine flutter of grass blades / leaf tips in wind (structural sway is in node transform)
    if (tissue > 0.5 && nd.posScale.w > 0.5) {
        float w = saturate(u.p1.w / 10.0);
        float ph = u.p1.x * (1.8 + 1.3 * frac(nd.posScale.x * 0.37 + nd.posScale.z * 0.21))
                 + i.extra.y * 1.7 + ni * 0.31;
        float amp = (tissue < 2.5 ? 0.055 : (tissue < 3.5 ? 0.045 : 0.030)) * (0.25 + 0.75 * w);
        float fl = sin(ph + i.uv.y * 4.0) * amp * i.uv.y * i.uv.y;
        lpos.z += fl;
        lpos.x += fl * 0.45 * sin(ph * 1.7 + 0.6);
    }
    float4 q = normalize(nd.quat);
    float sc = nd.posScale.w;
    float3 localScaled = lpos * sc;
    float3 wp = nd.posScale.xyz + qrotF(q, localScaled);
    o.pos = worldToClip(wp);
    o.wp = wp;
    o.nrm = qrotF(q, i.nrm);
    o.uv = i.uv;
    o.extra = i.extra;
    o.plantIdx = i.extra.y;
    return o;
}

[shader("fragment")]
float4 foliage_depth_fs_main(VSOut i) : SV_Target {
    return float4(0.0, 0.0, 0.0, 1.0);
}

float3 foliageBarkColor(float3 wp, float3 N, float2 uv, float wet, float ao, float plantIdx) {
    float grain = fbm2(float2(uv.x * 7.0, wp.y * 5.0 + wp.x * 0.8), 3, 811u);
    float fissure = fbm2(float2(uv.x * 18.0 + plantIdx, wp.y * 17.0 - wp.z * 0.5), 2, 812u);
    float ridge = smoothstep(0.28, 0.72, grain * 0.6 + fissure * 0.4);
    float3 bark = lerp(float3(0.145, 0.095, 0.058), float3(0.36, 0.275, 0.18), ridge);
    if (plantIdx > 2.5 && plantIdx < 3.5) bark = lerp(bark, float3(0.26, 0.23, 0.13), 0.4); // grass sheaths
    // lichen / algae up the shaded wet side
    float lichen = smoothstep(0.62, 0.84, fbm2(wp.xz * 1.6 + wp.y * 0.7, 2, 813u)) * ao;
    bark = lerp(bark, float3(0.23, 0.29, 0.15), lichen * 0.35);
    bark *= 1.0 - 0.42 * wet;
    return bark;
}

float3 foliageLeafColor(float3 tintGreen, float chlorophyll, float senescence, float saltBurn,
                        float damage, float wet, float2 uv, float3 wp, float tissue, float plantTint) {
    float3 necrotic = float3(0.28, 0.19, 0.085);
    float3 autumn = float3(0.52, 0.34, 0.075);
    float3 saltCol = float3(0.42, 0.37, 0.24);
    float3 live = tintGreen * (0.62 + 0.48 * chlorophyll);
    // cell mosaic / mesophyll mottling and vein pattern
    float cells = vnoise2(wp.xz * 38.0 + wp.y * 21.0, 821u) * 0.55 + vnoise2(wp.xz * 85.0, 822u) * 0.45;
    live *= 0.86 + 0.26 * cells;
    float midrib = exp(-pow(abs(uv.x - 0.5) * 18.0, 1.4));
    float veins = exp(-pow(abs(sin(uv.y * 22.0 + abs(uv.x - 0.5) * 8.0)) * 5.0, 1.3)) * 0.5;
    float veinMask = saturate(midrib * 0.6 + veins * 0.32);
    live = lerp(live, live * 1.22 + float3(0.018, 0.025, 0.008), veinMask * 0.45);
    float3 c = lerp(live, autumn, senescence * 0.85);
    c = lerp(c, saltCol, saltBurn * 0.75);
    c = lerp(c, necrotic, saturate(damage * 0.8));
    if (tissue > 3.5) c *= 0.82;                 // pine needles waxy/dark
    if (tissue > 2.5 && tissue < 3.5) c *= 1.06; // grass blades slightly lighter
    c *= 1.0 - 0.38 * wet;
    return c;
}

[shader("fragment")]
float4 foliage_fs_main(VSOut i) : SV_Target {
    if (u.p6.z > 0.5) discard; // hide in debug views
    float3 wp = i.wp;
    float3 V = normalize(u.camPosTime.xyz - wp);
    float dist = length(u.camPosTime.xyz - wp);
    float tissue = i.extra.z;
    float plantIdx = i.extra.y;
    int pi = clamp((int)(i.extra.y + 0.5), 0, max(0, 256 - 1));
    FoliagePlantState ps = fPlants[pi];
    float3 L = normalize(u.sunDir.xyz);
    float3 sunRad = sunLightRadiance();
    float3 E_sky = skyIrradiance(skyTex, sampSky, L);
    float3 amb = E_sky * 0.30;

    float3 N = normalize(i.nrm);
    float3 Nf = N;
    if (dot(Nf, V) < 0.0) Nf = -Nf;
    float ndl = saturate(dot(Nf, L));
    float sh = shadowFactor(wp + Nf * 0.11, ndl, shadowTex, sampClamp) * cloudShadowTrans(wp, L);
    float ao = i.extra.w;
    float3 col;

    if (tissue < 0.5) {
        // bark / woody stem / root
        float wet = saturate(ps.a.z * 0.8 + 0.14);
        float3 alb = foliageBarkColor(wp, Nf, i.uv, wet, ao, plantIdx);
        float3 light = sunRad * ndl * sh * 1.15 + amb * (0.85 + 0.45 * ao) * 1.9 + sunRad * 0.035 * (0.5 + 0.5 * ao);
        col = alb * light;
        float rough = lerp(0.82, 0.38, wet);
        float spec = ggxSpec(Nf, L, V, rough);
        col += sunRad * spec * ndl * sh * (0.06 + 0.22 * wet);
    } else {
        // photosynthetic tissue (leaf / blade / palm frond / needle cluster)
        float3 green;
        float tintId = ps.b.w;
        if (tintId > 0.5 && tintId < 1.5) green = float3(0.155, 0.30, 0.075);    // coconut palm
        else if (tintId > 1.5 && tintId < 2.5) green = float3(0.060, 0.145, 0.058); // coastal pine
        else if (tintId > 2.5 && tintId < 3.5) green = float3(0.205, 0.30, 0.085); // dune grass
        else green = float3(0.115, 0.245, 0.070);                                  // beach shrub
        // slight per-plant variation
        green *= 0.88 + 0.28 * frac(plantIdx * 0.371 + 0.19);
        float wet = saturate(ps.a.z);
        float3 alb = foliageLeafColor(green, ps.a.x, ps.a.y, ps.a.w, 1.0 - ps.b.x, wet,
                                      i.uv, wp, tissue, tintId);
        float3 light = sunRad * ndl * sh * 0.95 + amb * (0.65 + 0.45 * ao) * 1.75;
        col = alb * light;
        // backlit transmission through thin leaf/frond tissue
        float back = pow(saturate(dot(V, -L)), 2.2);
        float trans = (0.22 + 0.55 * saturate(ps.a.x)) * (0.35 + 0.65 * ps.b.z) * saturate(0.4 + 0.6 * ao);
        col += sunRad * green * float3(0.82, 1.0, 0.55) * back * trans * sh * 0.55;
        // wet cuticle specular + sparkle
        float rough = lerp(0.58, 0.16, wet);
        float spec = ggxSpec(Nf, L, V, rough);
        col += sunRad * spec * ndl * sh * (0.10 + 0.55 * wet);
        if (wet > 0.2) {
            float glint = pow(saturate(dot(Nf, normalize(L + V))), 90.0) * (0.3 + 0.7 * wet);
            col += sunRad * glint * sh * 0.25;
        }
    }

    // atmospheric / underwater fog
    float3 vdir = normalize(wp - u.camPosTime.xyz);
    if (u.camFwd.w < 0.5 && u.p6.w > 0.5) {
        col = applyUnderwaterFog(col, u.camPosTime.xyz, wp, sunRad, skyAmbientUp(skyTex, sampSky));
    } else {
        float fog = hazeFadeFactor(dist);
        col = lerp(col, hazeColor(skyTex, sampSky, vdir) * 0.98, fog);
    }
    return float4(col, 1.0);
}
