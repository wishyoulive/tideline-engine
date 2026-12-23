// Procedural granite boulders: world-space sculpted meshes with mineral speckle, veins,
// wet/algae waterline, contact darkening, sun shadows, planar wet reflections, depth-only pass.
#include "common.slang"

[[vk::binding(1, 0)]] SamplerState sampClamp;
[[vk::binding(2, 0)]] Texture2D<float4> skyTex;
[[vk::binding(3, 0)]] Texture2D<float> shadowTex;
[[vk::binding(4, 0)]] Texture2D<float4> reflTex;
[[vk::binding(5, 0)]] Texture2D<float> heightTex;
[[vk::binding(7, 0)]] SamplerState sampSky;
[[vk::binding(8, 0)]] Texture2D<float4> swashTex;
[[vk::binding(9, 0)]] Texture2D<float4> bedTex;

struct VSIn {
    [[vk::location(0)]] float3 pos : POSITION;
    [[vk::location(1)]] float3 nrm : NORMAL;
};
struct VSOut {
    float4 pos : SV_Position;
    [[vk::location(0)]] float3 wp : TEXCOORD0;
    [[vk::location(1)]] float3 wn : TEXCOORD1;
};

[shader("vertex")]
VSOut rock_vs_main(VSIn i) {
    VSOut o;
    o.wp = i.pos;
    o.wn = i.nrm;
    o.pos = worldToClip(i.pos);
    return o;
}

[shader("vertex")]
float4 depth_vs_main(VSIn i) : SV_Position {
    return worldToClip(i.pos);
}

[shader("fragment")]
float4 depth_fs_main() : SV_Target {
    return float4(0.0, 0.0, 0.0, 1.0);
}

[shader("fragment")]
float4 rock_fs_main(VSOut i) : SV_Target {
    float3 wp = i.wp;
    float passMode = u.p5.x;
    float sea = u.p1.z;
    if (passMode > 0.5 && wp.y < sea - 0.015) discard;

    float2 p = wp.xz;
    float t = u.p1.x;
    float3 N = normalize(i.wn);
    // ---------- procedural granite structure (3D world space)
    float3 q = wp;
    float macro = fbm3(q * 0.55, 4, 701u);
    float med = fbm3(q * 1.9 + float3(3.1, 0.4, -1.2), 4, 702u);
    float fine = fbm3(q * 7.5, 3, 703u);
    // mineral grains: pale feldspar, grey quartz, dark mica/amphibole
    float grain1 = vnoise3(q * 19.0, 711u);
    float grain2 = hash31(q * 46.0, 712u);
    float3 colGrey = float3(0.34, 0.32, 0.295);
    float3 feldspar = float3(0.55, 0.51, 0.45);
    float3 quartz = float3(0.42, 0.41, 0.385);
    float3 mica = float3(0.075, 0.075, 0.085);
    float fMask = smoothstep(0.56, 0.72, grain1 * 0.65 + med * 0.55);
    float qMask = smoothstep(0.48, 0.62, vnoise3(q * 11.0 + 5.0, 713u)) * 0.5;
    float mMask = smoothstep(0.83, 0.95, grain1) * 0.65 + smoothstep(0.90, 0.985, grain2) * 0.55;
    float3 alb = colGrey;
    alb = lerp(alb, feldspar, saturate(fMask * 0.65));
    alb = lerp(alb, quartz, saturate(qMask * 0.55));
    alb = lerp(alb, mica, saturate(mMask * 0.7));
    // large scale weathering colour banding (warm lichen / iron staining)
    alb *= 0.82 + 0.38 * macro;
    alb = lerp(alb, alb * float3(1.10, 1.01, 0.86), smoothstep(0.55, 0.85, med) * 0.35);
    // fine mineral grains (anti-aliased against the pixel footprint; resolves at 4K close-ups)
    {
        float pixR = max(0.5 * (length(ddx(q)) + length(ddy(q))), 1e-5);
        float crumb1 = hash31(q * 170.0, 716u);
        float crumb2 = hash31(q * 360.0, 717u);
        float aaR1 = exp(-pixR * pixR * 170.0 * 170.0 * 2.2);
        float aaR2 = exp(-pixR * pixR * 360.0 * 360.0 * 2.2);
        alb *= 1.0 + (crumb1 - 0.5) * 0.32 * aaR1 + (crumb2 - 0.5) * 0.26 * aaR2;
        alb = lerp(alb, alb * float3(0.52, 0.52, 0.56), smoothstep(0.86, 0.98, crumb1) * aaR1 * 0.55);
        alb = lerp(alb, alb * float3(1.24, 1.22, 1.17), smoothstep(0.88, 0.98, crumb2) * aaR2 * 0.45);
    }
    // lichen crusts (upper faces only) and iron-stained runoff streaks
    float lichenN = fbm3(q * 0.85 + float3(2.2, 0.3, 5.1), 3, 705u);
    float lichen = smoothstep(0.53, 0.72, lichenN) * smoothstep(0.10, 0.65, N.y);
    float3 lichenCol = lerp(float3(0.30, 0.34, 0.20), float3(0.52, 0.47, 0.28), fbm3(q * 3.1, 2, 706u));
    alb = lerp(alb, lichenCol, lichen * 0.42);
    float stain = smoothstep(0.55, 0.85, fbm3(q * float3(0.9, 0.35, 0.9) + 4.0, 3, 707u));
    alb = lerp(alb, alb * float3(1.16, 0.95, 0.72), stain * 0.30);
    // fracture veins & crevices (dark lines, also perturb normal)
    float veinN = fbm3(q * float3(0.65, 1.4, 0.65) + float3(0.0, 1.7, 0.0), 4, 721u);
    float vein = pow(saturate(1.0 - abs(veinN * 2.0 - 1.0)), 7.0);
    float crack2 = pow(saturate(1.0 - abs(fbm3(q * 2.3 + 7.0, 3, 722u) * 2.0 - 1.0)), 10.0);
    float crack = saturate(vein * 0.8 + crack2 * 0.55);
    alb = lerp(alb, float3(0.045, 0.042, 0.040), crack * 0.72);

    // ---------- normal perturbation (crystals, cracks, pits) using triplanar-ish gradients
    float e = 0.035;
    float hC = fine * 0.5 + crack * 1.2;
    float hX = fbm3((q + float3(e,0,0)) * 7.5, 2, 703u) * 0.5;
    float hY = fbm3((q + float3(0,e,0)) * 7.5, 2, 703u) * 0.5;
    float hZ = fbm3((q + float3(0,0,e)) * 7.5, 2, 703u) * 0.5;
    float3 bump = float3(hX - fine * 0.5, hY - fine * 0.5, hZ - fine * 0.5) * 3.1;
    float e2 = 0.010;
    float m0 = fbm3(q * 26.0, 2, 751u);
    float mx = fbm3((q + float3(e2, 0.0, 0.0)) * 26.0, 2, 751u) - m0;
    float my = fbm3((q + float3(0.0, e2, 0.0)) * 26.0, 2, 751u) - m0;
    float mz = fbm3((q + float3(0.0, 0.0, e2)) * 26.0, 2, 751u) - m0;
    float3 microBump = float3(mx, my, mz) * 7.0;
    // fine crystal facets (single-cell bursts) add sparkle/roughness at close range
    float cris = hash31(floor(q * 55.0), 753u) - 0.5;
    microBump += float3(cris, -cris * 0.7, cris * 0.5) * 0.35;
    N = normalize(N + bump + microBump + float3(veinN - 0.5, 0.0, veinN - 0.5) * 0.13);

    // ---------- wet / algae waterline from the actual water surface + bed wetness (no painted wave)
    float bed = heightSample(heightTex, sampClamp, p);
    float surfHere = waterSurfaceElevation(p, t, sea, u.p2.x, heightTex, sampClamp, swashTex);
    float waterline = surfHere;
    float inside; float4 swR = swashSample(swashTex, p, inside); float4 bdR = swashSample(bedTex, p, inside);
    float wetMap = inside > 0.5 ? clamp(bdR.r, 0.0, 1.0) : 0.0;
    float wet = smoothstep(waterline + 0.35, waterline - 0.08, wp.y);
    wet = max(wet, wetMap * smoothstep(waterline + 0.75, waterline - 0.02, wp.y) * 0.90);
    wet = max(wet, smoothstep(sea + 0.75, sea + 0.05, wp.y) * 0.20);
    // algae / barnacle band just above the wet line
    float band = exp(-pow((wp.y - waterline - 0.16) / 0.24, 2.0));
    float algaeN = fbm2(p * 9.0 + wp.y * 4.0, 3, 731u);
    float algae = saturate(band * (0.35 + 0.9 * algaeN) + wet * 0.25 * algaeN);
    alb = lerp(alb, float3(0.070, 0.080, 0.042), algae * 0.48);
    // barnacle flecks
    float fleck = smoothstep(0.90, 0.975, hash21(p * 38.0 + wp.y * 22.0, 741u)) * band;
    alb = lerp(alb, float3(0.58, 0.56, 0.50), fleck * 0.55);
    // wet darkening
    alb *= lerp(1.0, 0.55, wet);
    alb *= lerp(1.0, 0.72, smoothstep(0.25, 0.0, wp.y - bed)); // sand contact/hidden base
    float ao = lerp(0.55, 1.0, smoothstep(-0.05, 0.55, wp.y - bed)) * (1.0 - 0.45 * crack);

    // ---------- lighting
    float3 V = normalize(u.camPosTime.xyz - wp);
    float3 L = u.sunDir.xyz;
    float3 sunRadFull = sunLightRadiance();
    float3 sunRad = sunRadFull * 1.80;
    bool camUnder = (passMode < 0.5) && (u.p6.w > 0.5);
    float3 skyUp = sampleSky(skyTex, sampSky, float3(0.0, 1.0, 0.0));
    float3 skyHor = sampleSky(skyTex, sampSky, normalize(float3(L.x, 0.08, L.z)));
    float3 skyN = sampleSky(skyTex, sampSky, normalize(N + float3(0.0, 0.35, 0.0)));
    float3 amb = (skyUp * 0.30 + skyHor * 0.22 + skyN * 0.42) * 1.85;
    if (camUnder) {
        float wDepth = max(surfHere - wp.y, 0.0);
        float3 depthT = exp(-WATER_SIGMA * (0.35 + 1.25 * wDepth));
        if (wp.y < surfHere - 0.005) sunRad *= uwCausticLight(p, t) * depthT * 1.15;
        // Rock keeps its mineral albedo: blue-green water light arrives but is absorbed on the
        // return path by underwater fog; avoid the flat cyan wash from excessive scatter light.
        float3 wamb = waterBodyRadiance(float3(0.0, 1.0, 0.0), sunRadFull, skyAmbientUp(skyTex, sampSky));
        amb = skyAmbientUp(skyTex, sampSky) * 0.45 + wamb * 1.05;
        alb *= float3(0.92, 0.96, 1.0);
    }
    float ndl = saturate(dot(N, L));
    float sh = shadowFactor(wp + N * 0.09, ndl, shadowTex, sampClamp);
    // warm sand bounce onto lower rock faces
    float bounce = saturate(1.0 - wp.y * 0.35 + 0.2) * 0.30 * smoothstep(1.0, -0.2, N.y);
    float3 col = alb * (sunRad * ndl * sh + amb * ao + sunRad * bounce * ao * float3(1.05, 0.86, 0.62));

    // ---------- specular / wet sheen
    float rough = lerp(0.82, 0.22, wet) * (0.85 + 0.3 * fine) - 0.20 * fMask;
    rough = clamp(rough, 0.12, 0.95);
    float spec = ggxSpec(N, L, V, rough);
    col += sunRad * spec * ndl * sh * (0.25 + 0.55 * wet + 0.12 * fMask);
    if (wet > 0.02) {
        float cosT = saturate(dot(N, V));
        float F = FresnelSchlick(cosT, 0.025);
        float3 skyRefl = sampleSky(skyTex, sampSky, reflect(-V, N));
        float3 refl = skyRefl;
        if (passMode < 0.5) {
            float2 uvS = i.pos.xy * u.p0.zw;
            float2 ruv = clamp(uvS + float2(N.x, -N.z) * 0.05, float2(0.002, 0.002), float2(0.998, 0.998));
            refl = lerp(skyRefl, reflTex.SampleLevel(sampClamp, ruv, 0.0).rgb, 0.75);
        }
        col = lerp(col, refl, saturate(F * wet * 0.85));
    }

    // ---------- haze / underwater fog
    float dist = length(u.camPosTime.xyz - wp);
    float3 vdir = normalize(wp - u.camPosTime.xyz);
    if (camUnder) {
        col = applyUnderwaterFog(col, u.camPosTime.xyz, wp, sunRadFull, skyAmbientUp(skyTex, sampSky));
    } else {
        float3 hazeCol = sampleSky(skyTex, sampSky, normalize(float3(vdir.x, 0.03, vdir.z)));
        float fog = 1.0 - exp(-dist * 0.0022);
        col = lerp(col, hazeCol * 0.95, fog * 0.85);
    }
    return float4(col, 1.0);
}
