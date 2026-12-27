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
        float amp = (tissue < 2.5 ? 0.085 : (tissue < 3.5 ? 0.070 : 0.085)) * (0.18 + 0.82 * w);
        float fl = (sin(ph + i.uv.y * 4.5) * 0.72 + sin(ph * 2.37 + i.uv.x * 3.0 + 0.7) * 0.28)
                 * amp * pow(i.uv.y, 1.35);
        lpos.z += fl;
        lpos.x += fl * 0.65 * sin(ph * 1.7 + 0.6);
        lpos.y -= abs(fl) * 0.24;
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
    float3 bark = lerp(float3(0.135, 0.092, 0.058), float3(0.31, 0.235, 0.155), ridge);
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
    float cells2 = vnoise2(wp.xz * 160.0 + uv * 17.0, 823u);
    live *= 0.76 + 0.32 * cells + 0.20 * cells2;
    // leaf-specific variation + serrated/edge darkening + vein hierarchy
    float leafHash = hash21(float2(wp.x * 5.3 + uv.y * 13.0, floor(wp.z * 4.0 + wp.y * 2.0)), 824u);
    live *= 0.84 + 0.32 * leafHash;
    float midrib = exp(-pow(abs(uv.x - 0.5) * 20.0, 1.35));
    float veins = exp(-pow(abs(sin(uv.y * 26.0 + abs(uv.x - 0.5) * 9.0)) * 5.2, 1.3)) * 0.55;
    float veinFine = pow(saturate(1.0 - abs(uv.x - 0.5) * 2.0), 0.5) * 0.18;
    float veinMask = saturate(midrib * 0.62 + veins * 0.32 + veinFine);
    float edge = smoothstep(0.44, 0.50, abs(uv.x - 0.5));
    live = lerp(live, live * 1.28 + float3(0.022, 0.030, 0.008), veinMask * 0.48);
    live *= 1.0 - 0.24 * edge * (0.6 + 0.4 * cells2);
    // scattered chlorotic/sun-bleached cell flecks
    float fleck = smoothstep(0.78, 0.94, cells2) * 0.28;
    live = lerp(live, live * float3(1.32, 1.18, 0.72) + float3(0.020, 0.022, 0.0), fleck);
    // base-to-tip light gradient (younger tip tissue lighter/warmer) and central rib shadow
    live *= lerp(0.78, 1.13, smoothstep(0.0, 1.0, uv.y));
    live *= 1.0 - 0.18 * exp(-pow(abs(uv.x - 0.5) * 36.0, 1.2));
    live = lerp(live, live * float3(1.10, 1.06, 0.88), 0.35);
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
    // procedural micro-normal: cell/vein crinkle for leaves, bark ridges for wood
    float2 ng = float2(0.0, 0.0);
    float3 Nf = N;
    if (tissue > 0.5) {
        float2 nuv = i.uv * float2(7.0, 18.0) + float2(plantIdx * 2.3, i.extra.x * 0.37);
        noiseGrad2(nuv, 831u, ng);
        float2 nuv2 = wp.xz * 31.0 + wp.y * 17.0;
        float2 ng2 = float2(0.0, 0.0);
        noiseGrad2(nuv2, 832u, ng2);
        Nf = normalize(N + float3(ng.x * 0.34 + ng2.x * 0.16, ng.y * 0.20 + ng2.y * 0.10, 0.0));
    } else {
        float2 bng = float2(0.0, 0.0);
        noiseGrad2(float2(wp.y * 8.0 + wp.x * 0.7, i.uv.x * 10.0 + plantIdx), 833u, bng);
        Nf = normalize(N + float3(bng.x * 0.42, bng.y * 0.30, bng.x * 0.22));
    }
    if (dot(Nf, V) < 0.0) Nf = -Nf;
    float ndl = saturate(dot(Nf, L));
    float sh = shadowFactor(wp + Nf * 0.11, ndl, shadowTex, sampClamp) * cloudShadowTrans(wp, L);
    float ao = i.extra.w;
    float3 col;

    if (tissue < 0.5) {
        // bark / woody stem / root
        float wet = saturate(ps.a.z * 0.8 + 0.14);
        float3 alb = foliageBarkColor(wp, Nf, i.uv, wet, ao, plantIdx);
        float3 light = sunRad * ndl * sh * 1.15 + amb * (0.85 + 0.45 * ao) * 1.9
                    + sunRad * 0.035 * (0.5 + 0.5 * ao) + float3(0.34, 0.26, 0.17) * 0.16 * ao * (0.4 + 0.6 * saturate(i.nrm.y * 0.5 + 0.5));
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
        float3 light = sunRad * ndl * sh * 1.02 + amb * (0.62 + 0.46 * ao) * 1.75;
        col = alb * light;
        // backlit transmission through thin leaf/frond tissue
        float back = pow(saturate(dot(V, -L)), 2.0);
        float trans = (0.25 + 0.60 * saturate(ps.a.x)) * (0.35 + 0.65 * ps.b.z) * saturate(0.4 + 0.6 * ao);
        col += sunRad * green * float3(0.80, 1.0, 0.50) * back * trans * sh * 0.78;
        // rim sheen from sky on waxy leaves
        float rim = pow(1.0 - saturate(dot(Nf, V)), 3.0);
        col += amb * green * rim * 0.35 * ao;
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
