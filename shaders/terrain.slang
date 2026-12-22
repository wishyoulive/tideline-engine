// Procedural terrain: heightfield geometry + composition-driven sand, simulation-driven thin
// swash sheet (Beer-Lambert optics, Fresnel planar/sky reflection, sun glint), simulated foam,
// wet sand and stranded foam from the swash/bed state textures, wind bedform ripples, haze.
#include "common.slang"

[[vk::binding(1, 0)]] SamplerState sampClamp;
[[vk::binding(2, 0)]] Texture2D<float4> skyTex;
[[vk::binding(3, 0)]] Texture2D<float> shadowTex;
[[vk::binding(4, 0)]] Texture2D<float4> reflTex;
[[vk::binding(5, 0)]] Texture2D<float> heightTex;
[[vk::binding(7, 0)]] SamplerState sampSky;
[[vk::binding(8, 0)]] Texture2D<float4> swashTex;   // r=h, g=qx, b=qy, a=foam F
[[vk::binding(9, 0)]] Texture2D<float4> bedTex;     // r=wetness, g=suspended sediment, b=stranded foam, a=TKE
[[vk::binding(11, 0)]] Texture2D<float4> footprintTex; // stateful sand deformation: r=depression, g=compaction, b=wet imprint, a=rim

struct VSIn {
    [[vk::location(0)]] float2 xz : POSITION;
};
struct VSOut {
    float4 pos : SV_Position;
    [[vk::location(0)]] float3 wp : TEXCOORD0;
};

[shader("vertex")]
VSOut terrain_vs_main(VSIn i) {
    VSOut o;
    float h = heightSample(heightTex, sampClamp, i.xz);
    float3 wp = float3(i.xz.x, h, i.xz.y);
    o.wp = wp;
    o.pos = worldToClip(wp);
    return o;
}

[shader("fragment")]
float4 terrain_fs_main(VSOut i) : SV_Target {
    float3 wp = i.wp;
    float2 p = wp.xz;
    float t = u.p1.x;
    float sea = u.p1.z;
    float dbg = u.p6.z;
    float3 cam = u.camPosTime.xyz;
    float3 toCam = cam - wp;
    float dist = length(toCam);
    float3 V = toCam / max(dist, 1e-4);
    float2 uvS = i.pos.xy * u.p0.zw;
    float camSurf = waterSurfaceElevation(cam.xz, t, sea, u.p2.x, heightTex, sampClamp, swashTex);
    bool camUnder = (u.camFwd.w < 0.5) && (cam.y < camSurf - 0.003);

    // ---------------- simulation state (manual bilinear .Load, no sampler dependence)
    float inDom;
    float4 sw = swashSample(swashTex, p, inDom);
    float4 bd = swashSample(bedTex, p, inDom);
    float h = max(sw.r, 0.0);
    float qx = sw.g, qy = sw.b;
    float foamF = max(sw.a, 0.0);
    float wetRaw = clamp(bd.r, 0.0, 1.0);
    float sed = max(bd.g, 0.0);
    float strand = clamp(bd.b, 0.0, 1.0);
    // fade simulation-driven substrate state smoothly across the sim-domain boundary
    float domBlend = swashDomainWeight(p, 2.0) * inDom;
    h *= domBlend; foamF *= domBlend; wetRaw *= domBlend; sed *= domBlend; strand *= domBlend;
    // stateful player footprint / sand compaction map (world x -80..80, z -24..136)
    float2 fpUV = (p - float2(-80.0, -24.0)) / 160.0;
    bool fpIn = fpUV.x > 0.0 && fpUV.x < 1.0 && fpUV.y > 0.0 && fpUV.y < 1.0;
    float4 fp = fpIn ? footprintTex.SampleLevel(sampClamp, fpUV, 0.0) : float4(0.0, 0.0, 0.0, 0.0);
    float fpDep = fp.r, fpComp = fp.g, fpWet = fp.b, fpRim = fp.a;

    if (dbg > 9.5 && dbg < 14.5) return swashDebugView(dbg, sw, bd, inDom, wp.y, sea);

    // ---------------- substrate wetness (bed.r) and suspended sediment tint
    float wetParam = clamp(u.p3.x, 0.0, 1.5);
    float patchN = fbm2(p * 0.16 + float2(4.0, 2.0), 3, 402u);
    float wet = saturate(wetRaw * (0.86 + 0.14 * patchN) * wetParam);
    wet = max(wet, smoothstep(0.0, 0.018, h));     // submerged bed wets smoothly, no hard step
    wet = max(wet, fpWet * 0.85);                  // wet sand pressed up by footprints
    float sedTint = saturate(sed * 20.0);          // bed.g [kg/m^2], cap 0.2
    float sheetCover = smoothstep(SWASH_DRY_EPS, 0.004, h);

    // ---------------- bed geometry normal + wind bedform micro relief
    float2 g = heightGrad(heightTex, sampClamp, p);
    float3 Ns = normalize(float3(-g.x, 1.0, -g.y));
    float ripWarp = 3.0 * fbm2(p * 0.085 + float2(2.0, 7.0), 3, 411u) + 1.5 * fbm2(p * 0.36 + float2(5.0, 1.0), 2, 412u);
    float ripPatch = smoothstep(0.30, 0.72, fbm2(p * 0.17 + float2(8.1, 3.3), 3, 413u));
    float ripPhase = p.x * 9.5 + p.y * 3.8 + ripWarp + 0.5 * fbm2(p * 1.9, 2, 414u);
    float ripDeep = 1.0 - saturate(h / 0.12);      // submerged bedforms suppressed by the sheet
    float ripAmp = (0.30 + 0.70 * ripPatch) * (1.0 - 0.55 * wet) * ripDeep * u.p3.y;
    float2 ripGrad = float2(9.5, 3.8) * cos(ripPhase) * 0.0048 * ripAmp;
    float ripPhase2 = p.x * 3.1 - p.y * 5.6 + ripWarp * 1.7 + 0.4 * fbm2(p * 0.9 + float2(1.0, 4.0), 2, 415u);
    ripGrad += float2(3.1, -5.6) * cos(ripPhase2) * 0.0022 * ripAmp * (0.4 + 0.6 * (1.0 - wet));
    float2 ng1; noiseGrad2(p * 3.9, 421u, ng1);
    float2 ng2; noiseGrad2(p * 17.0, 422u, ng2);
    float2 ng3; noiseGrad2(p * 64.0, 423u, ng3);
    float roughMicro = lerp(0.045, 0.020, saturate(wet + 0.5 * saturate(h / 0.2))) * (1.0 + 0.5 * wet);
    float2 microG = (ng1 * 0.10 + ng2 * 0.17 + ng3 * 0.14) * roughMicro;
    Ns = normalize(Ns + float3(-(ripGrad.x + microG.x), 0.0, -(ripGrad.y + microG.y)));
    // footprint relief: depressed sole + raised rim from the deformation map gradient
    if (fpIn && (fpDep > 0.002 || fpRim > 0.002)) {
        float eUV = 0.10 / 160.0;
        float4 fx1 = footprintTex.SampleLevel(sampClamp, fpUV + float2(eUV, 0.0), 0.0);
        float4 fx0 = footprintTex.SampleLevel(sampClamp, fpUV - float2(eUV, 0.0), 0.0);
        float4 fz1 = footprintTex.SampleLevel(sampClamp, fpUV + float2(0.0, eUV), 0.0);
        float4 fz0 = footprintTex.SampleLevel(sampClamp, fpUV - float2(0.0, eUV), 0.0);
        float hL = -0.026 * fx0.r + 0.007 * fx0.a, hR = -0.026 * fx1.r + 0.007 * fx1.a;
        float hD = -0.026 * fz0.r + 0.007 * fz0.a, hU = -0.026 * fz1.r + 0.007 * fz1.a;
        float2 fg = float2(hR - hL, hU - hD) / 0.20;
        Ns = normalize(Ns + float3(-fg.x * 0.9, 0.0, -fg.y * 0.9));
    }

    // ---------------- sand albedo: multi-scale mineral grains (anti-aliased by pixel footprint)
    float2 dpx = ddx(p); float2 dpy = ddy(p);
    float pix = max(0.5 * (length(dpx) + length(dpy)), 1e-5);
    float aaM = exp(-pix * pix * 70.0 * 70.0 * 2.2);
    float aa2 = exp(-pix * pix * 180.0 * 180.0 * 2.2);
    float aa3 = exp(-pix * pix * 420.0 * 420.0 * 2.2);
    float aa4 = exp(-pix * pix * 900.0 * 900.0 * 2.2);
    float vCoarse = vnoise2(p * 13.0, 430u);
    float vMott = vnoise2(p * 70.0, 431u);
    float vGrain = vnoise2(p * 180.0 + float2(3.1, 7.7), 432u);
    float vFine = vnoise2(p * 420.0 + float2(11.3, 2.4), 433u);
    float vMicro = vnoise2(p * 900.0 + float2(5.7, 9.1), 434u);
    float vMid = vnoise2(p * 34.0 + float2(1.7, 4.2), 436u);
    float3 sand = sandBaseColor(p, wet * 0.92);
    float microVar = (vCoarse - 0.5) * 0.18 + (vMott - 0.5) * 0.28 * aaM
                   + (vGrain - 0.5) * 0.34 * aa2 + (vFine - 0.5) * 0.38 * aa3 + (vMicro - 0.5) * 0.30 * aa4;
    sand *= 1.0 + microVar;
    // dark heavy-mineral grains and pale shell/quartz fragments, resolved only where pixels can hold them
    float darkSpeck = smoothstep(0.64, 0.84, vMid) * 0.20 + smoothstep(0.74, 0.90, vGrain) * aa2 * 0.30
                    + smoothstep(0.72, 0.88, vFine) * aa3 * 0.42;
    sand *= 1.0 - darkSpeck * (0.85 - 0.35 * wet);
    float shellSpeck = smoothstep(0.78, 0.92, vMott) * 0.26 + smoothstep(0.82, 0.95, vMicro) * aa4 * 0.55
                     + smoothstep(0.88, 0.97, vFine) * aa3 * 0.32;
    sand = lerp(sand, float3(0.84, 0.80, 0.72) * (0.70 + 0.30 * (1.0 - wet)), shellSpeck * 0.60);
    // suspended sediment tints damp substrate slightly ochre
    sand = lerp(sand, sand * float3(0.84, 0.76, 0.64) + float3(0.020, 0.016, 0.010), sedTint * 0.35);
    // footprint compaction darkens damp sand; displaced rim sand is slightly paler and loose
    sand *= 1.0 - 0.20 * fpComp * (1.0 - 0.30 * wet);
    sand = lerp(sand, sand * 1.10 + float3(0.012, 0.010, 0.008), fpRim * 0.22);
    sand *= 0.92 + 0.16 * fbm2(p * 0.045, 3, 435u);

    // ---------------- lighting
    float3 L = u.sunDir.xyz;
    float3 sunRad = u.sunColor.rgb * u.sunDir.w * 0.62;
    float3 sunRadFull = sunRad;
    if (camUnder) {
        float wpSurf = waterSurfaceElevation(p, t, sea, u.p2.x, heightTex, sampClamp, swashTex);
        if (wp.y < wpSurf - 0.005) sunRad *= uwCausticLight(p, t);
        sunRad *= 0.72;
    }
    float ndl = saturate(dot(Ns, L));
    float sh = shadowFactor(wp + Ns * 0.06, ndl, shadowTex, sampClamp);
    float3 skyUp = sampleSky(skyTex, sampSky, float3(0.0, 1.0, 0.0));
    float3 skyHor = sampleSky(skyTex, sampSky, normalize(float3(L.x, 0.08, L.z)));
    float3 skyAmb = skyUp * 0.42 + skyHor * 0.20;
    float3 amb = lerp(skyAmb, skyAmb * float3(1.05, 0.95, 0.82) + float3(0.035, 0.026, 0.016), 0.35);
    float3 litSand = sand * (sunRad * ndl * sh * 1.25 + amb * 1.05);
    // cavity occlusion near boulders
    float hl = heightSample(heightTex, sampClamp, p + float2(1.2, 0.0));
    float hr = heightSample(heightTex, sampClamp, p - float2(1.2, 0.0));
    float hd = heightSample(heightTex, sampClamp, p + float2(0.0, 1.2));
    float hu = heightSample(heightTex, sampClamp, p - float2(0.0, 1.2));
    float conc = saturate((hl + hr + hd + hu - 4.0 * wp.y) * 0.55);
    litSand *= 1.0 - 0.25 * conc;

    // ---------------- wet sand sheen (Fresnel + planar/sky reflection + GGX + sparkle)
    float hazeFade = 1.0 - exp(-dist * 0.004);
    float cosT = saturate(dot(Ns, V));
    float Fs = FresnelSchlick(cosT, 0.02);
    float2 refUVs = uvS + float2(Ns.x, -Ns.z) * 0.022 + float2(ripGrad.x, -ripGrad.y) * 0.085;
    refUVs = clamp(refUVs, float2(0.002, 0.002), float2(0.998, 0.998));
    float3 reflPlanarS = reflTex.SampleLevel(sampClamp, refUVs, 0.0).rgb;
    float3 skyReflS = sampleSky(skyTex, sampSky, reflect(-V, Ns));
    if (u.p5.x > 0.5) reflPlanarS = skyReflS;
    float wetIndent = fpDep * fpWet;
    float planarMixS = saturate(0.08 + 0.55 * wet) * (1.0 - 0.65 * hazeFade);
    float3 reflS = lerp(skyReflS, reflPlanarS, planarMixS);
    float reflWeight = min(saturate(Fs * (0.10 + 0.60 * wet + 0.35 * wetIndent) + 0.015 * wet), 0.38);
    float3 sandCol = lerp(litSand, reflS, reflWeight);
    float roughSand = lerp(0.46, 0.16, saturate(wet + 0.35 * wetIndent));
    float specS = ggxSpec(Ns, L, V, roughSand);
    sandCol += sunRad * specS * saturate(dot(Ns, L)) * sh * wet * 1.4;
    float sparkle = pow(hash21(p * 180.0, 441u), 28.0) * wet * ndl;
    sandCol += sunRad * sparkle * 1.6 * sh;

    // ---------------- simulated thin water sheet (h > minDepth) over the bed
    float3 col = sandCol;
    if (sheetCover > 0.0005 || h > SWASH_DRY_EPS) {
        // Free-surface normal: eta = bed + h, so grad(eta) = grad(bed) + grad(h) (at rest
        // grad(h) = -grad(bed) => flat water normal). Clamp slope, add flow micro-ripples.
        float2 hg = clamp(g + swashHeightGrad(swashTex, p, 0.5), -0.45, 0.45);
        float2 vel = h > 1e-3 ? clamp(float2(qx, qy) / h, -3.0, 3.0) : float2(0.0, 0.0);
        float spd = length(vel);
        float2 w1; noiseGrad2(p * 3.1 + vel * t * 1.4, 611u, w1);
        float2 w2; noiseGrad2(p * 7.3 - vel * t * 1.9 + float2(2.7, 1.3), 612u, w2);
        float microAmp = (0.018 + 0.045 * saturate(spd / 2.0)) * saturate(h / 0.03);
        float2 waterMicro = (w1 * 0.6 + w2 * 0.4) * microAmp;
        float3 Nw = normalize(float3(-(hg.x + waterMicro.x), 1.0, -(hg.y + waterMicro.y)));

        // Beer-Lambert optical depth through the sheet, bottom seen through absorption
        float depthPath = h / max(saturate(V.y), 0.25);
        float3 trans = exp(-WATER_SIGMA * depthPath);
        float3 scatterCol = lerp(float3(0.045, 0.17, 0.21), float3(0.018, 0.085, 0.13), saturate(h / 4.0));
        scatterCol *= (skyAmb * 2.0 + sunRad * 0.45);
        scatterCol = lerp(scatterCol, float3(0.20, 0.14, 0.08) * (skyAmb * 1.4 + sunRad * 0.6), sedTint * 0.45);
        float3 underwater = litSand * trans + scatterCol * (1.0 - trans);

        // Fresnel reflection: planar mirror + sky fallback
        float Fw = FresnelSchlick(saturate(dot(Nw, V)), 0.02);
        float2 rUV = uvS + float2(Nw.x, -Nw.z) * (0.035 + 0.055 * saturate(h * 4.0));
        rUV = clamp(rUV, float2(0.002, 0.002), float2(0.998, 0.998));
        float3 reflW = reflTex.SampleLevel(sampClamp, rUV, 0.0).rgb;
        float3 skyW = sampleSky(skyTex, sampSky, reflect(-V, Nw));
        if (u.p5.x > 0.5) reflW = skyW;
        float planarMixW = saturate(0.20 + 0.30 * saturate(h * 4.0)) * (1.0 - 0.65 * hazeFade);
        reflW = lerp(skyW, reflW, planarMixW);
        float3 waterCol = lerp(underwater, reflW, saturate(Fw) * (0.88 + 0.10 * planarMixW));
        float roughW = lerp(0.11, 0.045, saturate(h / 0.25));
        float specW = ggxSpec(Nw, L, V, roughW);
        waterCol += sunRad * specW * saturate(dot(Nw, L)) * sh * 3.0;
        col = lerp(col, waterCol, sheetCover);
    }

    // ---------------- whitewater from simulated foam concentration F (state.a)
    float foamCover = simFoamOpacity(foamF);
    if (foamCover > 0.001) {
        float2 velF = h > 1e-3 ? clamp(float2(qx, qy) / h, -3.0, 3.0) : float2(0.0, 0.0);
        float2 fq = p * 1.7 + velF * t * 0.8;
        float l1 = fbm2(fq * 1.25 + float2(0.0, t * 0.12), 3, 621u);
        float l2 = fbm2(fq * 3.1 - float2(t * 0.10, 0.0), 2, 622u);
        float cells = worley2(fq * 2.6, 623u);
        float bubbles = smoothstep(0.15, 0.60, cells);
        float lace = smoothstep(0.36, 0.66, l1 * 0.62 + l2 * 0.38);
        float tex = 0.62 + 0.24 * lace + 0.14 * bubbles;
        float dens = saturate(foamCover * tex) * 0.90;
        float3 foamCol = (float3(0.86, 0.90, 0.93) * 0.72) * (sunRad * (0.35 + 0.65 * ndl) * lerp(0.4, 1.0, sh) + skyAmb * 1.45);
        foamCol += sunRad * pow(hash21(p * 95.0 + float2(t * 0.4, 0.0), 451u), 16.0) * ndl * 1.5;
        foamCol = lerp(foamCol, foamCol * float3(0.92, 0.84, 0.72), sedTint * 0.35);
        col = lerp(col, foamCol, dens * step(SWASH_DRY_EPS, h));
    }

    // ---------------- stranded foam residue from bed.b (bubble scum on receded bed)
    float residue = saturate(strand * 2.0);
    if (residue > 0.002) {
        float2 rq = p * 2.3 + float2(3.7, 1.9);
        float rc = worley2(rq * 1.8, 631u);
        float rl = fbm2(rq, 3, 632u);
        float scum = smoothstep(0.20, 0.62, rc) * 0.6 + smoothstep(0.35, 0.70, rl) * 0.4;
        float rd = saturate(residue * (0.45 + 0.55 * scum)) * 0.75;
        float3 scumCol = float3(0.80, 0.82, 0.79) * (skyAmb * 1.25 + sunRad * (0.35 + 0.50 * ndl) * lerp(0.4, 1.0, sh));
        col = lerp(col, scumCol, rd * (1.0 - 0.35 * sheetCover));
    }

    // ---------------- aerial haze / distance fog toward horizon sky (or underwater fog)
    float3 vdir = normalize(wp - cam);
    if (camUnder) {
        col = applyUnderwaterFog(col, cam, wp, sunRadFull * 0.72, skyAmb);
    } else {
        float3 hazeCol = sampleSky(skyTex, sampSky, normalize(float3(vdir.x, 0.03 + max(vdir.y, -0.02), vdir.z)));
        float fog = 1.0 - exp(-dist * 0.0022);
        col = lerp(col, hazeCol * 0.95, fog * 0.85);
    }

    if (dbg > 0.5) {
        if (dbg < 1.5) return float4(sheetCover, wet, reflWeight, 1.0);
        if (dbg < 2.5) return float4(Ns * 0.5 + 0.5, 1.0);
        if (dbg > 4.5 && dbg < 5.5) return float4(reflPlanarS, 1.0);
    }
    return float4(col, 1.0);
}
