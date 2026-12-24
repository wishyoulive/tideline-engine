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
[[vk::binding(14, 0)]] Texture2D<float4> matTex;       // canonical material map (RGBA8, 1024x640)
[[vk::binding(15, 0)]] Texture2D<float4> shoreTex;     // canonical shore state (RGBA32F): r=wet,g=dz,b=comp,a=armour
[[vk::binding(12, 0)]] Texture2D<float> swashElevTex;  // solver bed incl. rock obstacles (R32F)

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
    if (u.p12.z > 0.5) {
        float inSh;
        float4 sh = shoreSample(shoreTex, i.xz, inSh);
        if (inSh > 0.5) {
            float domB = swashDomainWeight(i.xz, 2.0);
            float dH = sh.g;
            float inFp;
            float4 fp = footprintSample(footprintTex, i.xz, inFp);
            if (inFp > 0.5) dH += -0.026 * fp.r + 0.007 * fp.a;
            h += dH * domB;
        }
    }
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
    bool camUnder = (u.camFwd.w < 0.5) && (u.p6.w > 0.5);

    // ---------------- simulation state (manual bilinear .Load, no sampler dependence)
    float inDom;
    float4 sw = swashSample(swashTex, p, inDom);
    float4 bd = swashSample(bedTex, p, inDom);
    float inShore;
    float4 shState = shoreSample(shoreTex, p, inShore);
    int2 matCellI = int2(clamp(floor((p - float2(-128.0, -72.0)) / 0.25), float2(0.0, 0.0), float2(1023.0, 639.0)));
    float4 matCell = matTex.Load(int3(matCellI, 0));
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
    if (dbg > 19.5 && dbg < 20.5) return float4(saturate(shState.r), saturate(0.5 + shState.g * 250.0), saturate(shState.a), 1.0); // 20: canonical shore (wet, 0.5+dz*250, armour)
    if (dbg > 20.5 && dbg < 21.5) return float4(matCell.r, saturate(matCell.g * 4.0), matCell.b, 1.0); // 21: material map

    // ---------------- canonical substrate wetness (shoreTex.r) and suspended sediment tint
    float wetParam = clamp(u.p3.x, 0.0, 1.5);
    float patchN = fbm2(p * 0.16 + float2(4.0, 2.0), 3, 402u);
    float canonicalOn = step(0.5, u.p12.z);
    float wet;
    if (canonicalOn > 0.5) {
        // Single source of wetness: canonical shoreTex.r inside the swash domain; outside use the
        // shared sea-level capillary equilibrium formula (no per-material heuristics).
        float capLen = max(u.p5.z, 1e-4);
        float fallbackWet = max(canonicalCapillaryWetness(wp.y, sea, capLen), smoothstep(0.0, 0.018, h));
        fallbackWet = max(fallbackWet, saturate((sea - wp.y) * 2.5));
        fallbackWet = max(fallbackWet, fpWet * 0.85);
        float swWet = clamp(shState.r, 0.0, 1.0);
        float wMix = (inShore > 0.5) ? saturate(domBlend) : 0.0;
        wet = lerp(fallbackWet, swWet, wMix);
        wet = saturate(wet * wetParam);
    } else {
        wet = saturate(wetRaw * (0.86 + 0.14 * patchN) * wetParam);
        wet = max(wet, smoothstep(0.0, 0.018, h));
        wet = max(wet, saturate((sea - wp.y) * 2.5));
        wet = max(wet, fpWet * 0.85);
    }
    float sedTint = saturate(sed * 20.0);          // bed.g [kg/m^2], cap 0.2
    float sheetCover = smoothstep(SWASH_DRY_EPS, 0.004, h);

    // ---------------- bed geometry normal + wind bedform micro relief
    float2 g = heightGrad(heightTex, sampClamp, p);
    float3 Ns = normalize(float3(-g.x, 1.0, -g.y));
    float ripWarp = 3.0 * fbm2(p * 0.085 + float2(2.0, 7.0), 3, 411u) + 1.5 * fbm2(p * 0.36 + float2(5.0, 1.0), 2, 412u);
    float ripPatch = smoothstep(0.30, 0.72, fbm2(p * 0.17 + float2(8.1, 3.3), 3, 413u));
    float ripPhase = p.x * 9.5 + p.y * 3.8 + ripWarp + 0.5 * fbm2(p * 1.9, 2, 414u);
    float ripDeep = 1.0 - saturate(h / 0.12);      // submerged bedforms suppressed by the sheet
    float windRatio = saturate(u.p1.w / 8.0);
    float gustAmp = 0.72 + 0.42 * windRatio;   // stronger wind builds sharper ripples; calm air relaxes them
    float ripAmp = (0.30 + 0.70 * ripPatch) * (1.0 - 0.25 * wet) * ripDeep * u.p3.y * gustAmp;
    float2 ripGrad = float2(9.5, 3.8) * cos(ripPhase) * 0.0095 * ripAmp;
    float ripPhase2 = p.x * 3.1 - p.y * 5.6 + ripWarp * 1.7 + 0.4 * fbm2(p * 0.9 + float2(1.0, 4.0), 2, 415u);
    ripGrad += float2(3.1, -5.6) * cos(ripPhase2) * 0.0045 * ripAmp * (0.5 + 0.5 * (1.0 - wet));
    float2 ng1; noiseGrad2(p * 3.9, 421u, ng1);
    float2 ng2; noiseGrad2(p * 17.0, 422u, ng2);
    float2 ng3; noiseGrad2(p * 64.0, 423u, ng3);
    float roughMicro = lerp(0.070, 0.035, saturate(wet + 0.5 * saturate(h / 0.2))) * (1.0 + 0.6 * wet);
    float2 microG = (ng1 * 0.12 + ng2 * 0.20 + ng3 * 0.16) * roughMicro;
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
    float3 sunRadFull = sunLightRadiance();
    float3 sunRad = sunRadFull * 3.10;
    float3 skyUp = sampleSky(skyTex, sampSky, float3(0.0, 1.0, 0.0));
    float3 skyHor = sampleSky(skyTex, sampSky, normalize(float3(L.x, 0.08, L.z)));
    float3 skyAmb = skyUp * 0.30 + skyHor * 0.16;
    float3 amb = lerp(skyAmb, skyAmb * float3(1.05, 0.95, 0.82) + float3(0.018, 0.013, 0.008), 0.35) * 1.45;
    if (camUnder) {
        float wpSurf = waterSurfaceElevation(p, t, sea, u.p2.x, heightTex, sampClamp, swashTex, swashElevTex, shoreTex, footprintTex);
        float wDepth = max(wpSurf - wp.y, 0.0);
        // downwelling daylight filtered through the water column above the bed (red absorbed first)
        float3 depthT = exp(-WATER_SIGMA * (0.35 + 1.25 * wDepth));
        if (wp.y < wpSurf - 0.005) sunRad *= uwCausticLight(p, t) * depthT * 1.15;
        // scattered water-column light arriving at the seabed (diffuse, turquoise)
        float3 wamb = waterBodyRadiance(float3(0.0, 1.0, 0.0), sunRadFull, skyAmbientUp(skyTex, sampSky));
        amb = skyAmbientUp(skyTex, sampSky) * 0.75 + wamb * 0.85;
    }
    float ndl = saturate(dot(Ns, L));
    float sh = shadowFactor(wp + Ns * 0.06, ndl, shadowTex, sampClamp);
    float3 litSand = sand * (sunRad * ndl * sh * 1.50 + amb * 1.85);

    // ---------------- biome substrate: dune grass / coastal scrub and exposed rock cliffs
    // Universal slope/elevation/moisture-driven material blend (no beach-only assumptions):
    // sand survives near the waterline and in swash; stable dunes grow grass; steep or high
    // headlands expose rock.
    float slopeG = length(g);
    float elevAbove = wp.y - sea;
    float grassMask = 0.0;
    float rockMask = 0.0;
    float3 grassLit = float3(0.0, 0.0, 0.0);
    float3 rockLit = float3(0.0, 0.0, 0.0);
    // Only pixels above the wet foreshore or on steep headland slopes can be grass/rock:
    // this branch skips ~15 noise octaves across the beach, swash and waterline.
    if (elevAbove > 0.25 || slopeG > 0.18) {
        float nBio1 = fbm2(p * 0.0115 + float2(1.3, 4.7), 3, 403u);
        float nBio2 = fbm2(p * 0.047 + float2(8.1, 2.2), 3, 404u);
        float nBio3 = fbm2(p * 0.19 + float2(3.4, 9.1), 3, 405u);
        float grassZone = smoothstep(0.55, 1.75, elevAbove + 1.25 * (nBio1 - 0.5))
                        * (1.0 - smoothstep(0.42, 0.85, slopeG));
        grassMask = smoothstep(0.31, 0.57, nBio1 * 0.52 + nBio2 * 0.48) * grassZone;
        float rockSlope = smoothstep(0.34, 0.78, slopeG + 0.26 * (nBio2 - 0.5));
        float rockHigh = smoothstep(8.0, 16.0, elevAbove + 3.0 * (nBio2 - 0.5)) * smoothstep(0.16, 0.42, slopeG + 0.22 * nBio2);
        rockMask = max(rockSlope * smoothstep(0.35, 1.3, elevAbove), rockHigh);
        float dryInland = smoothstep(0.65, 1.6, elevAbove) * smoothstep(0.22, 0.60, nBio1 + nBio2 * 0.5 - 0.35);
        grassMask = saturate(grassMask + 0.55 * dryInland * (1.0 - rockMask));
        float3 grassA = lerp(float3(0.080, 0.125, 0.038), float3(0.200, 0.240, 0.085), nBio2);
        float3 thatch = float3(0.285, 0.240, 0.125);
        float3 grassC = lerp(grassA, thatch, smoothstep(0.48, 0.78, nBio3) * 0.45);
        float bladeN = vnoise2(p * 9.0 + float2(0.7, 2.1), 407u);
        grassC *= 0.62 + 0.62 * nBio3 + 0.34 * bladeN;
        grassC *= 0.86 + 0.24 * vnoise2(p * 23.0, 408u);
        float3 rockA = lerp(float3(0.115, 0.108, 0.098), float3(0.310, 0.285, 0.250), fbm2(p * 0.58 + wp.y * 0.27, 3, 409u));
        float strata = 0.84 + 0.16 * sin(wp.y * 2.6 + 5.0 * fbm2(p * 0.30, 2, 410u));
        rockA *= strata * (0.78 + 0.45 * fbm2(p * 2.4, 2, 411u) * aa2);
        float ndlG = saturate(dot(normalize(Ns + float3((vnoise2(p*7.0,412u)-0.5)*0.35, 0.0, (vnoise2(p*7.0+3.7,413u)-0.5)*0.35)), L));
        float ndlR = saturate(dot(Ns, L));
        grassLit = grassC * (sunRad * ndlG * sh * 1.45 + amb * 3.20);
        rockLit = rockA * (sunRad * ndlR * sh * 1.25 + amb * 2.40) * 1.15;
    }
    // subtle macro cavity shading from the already-computed height gradient (no extra fetches)
    float conc = saturate((g.x * g.x + g.y * g.y) * 1.5) * 0.18;
    litSand *= 1.0 - conc;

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
    float planarMixS = saturate(0.12 + 0.80 * wet) * (1.0 - 0.50 * hazeFade);
    float3 reflS = lerp(skyReflS, reflPlanarS, planarMixS);
    float reflWeight = min(saturate(Fs * (0.28 + 1.25 * wet + 0.55 * wetIndent) + 0.025 * wet), 0.58);
    float3 sandCol = lerp(litSand, reflS, reflWeight);
    sandCol = lerp(sandCol, grassLit, grassMask);
    sandCol = lerp(sandCol, rockLit, rockMask * (1.0 - 0.45 * grassMask));
    wet *= 1.0 - saturate(grassMask + rockMask * 0.85);
    float roughSand = lerp(0.42, 0.075, saturate(wet + 0.35 * wetIndent));
    float specS = ggxSpec(Ns, L, V, roughSand);
    sandCol += sunRad * specS * saturate(dot(Ns, L)) * sh * wet * 1.4;
    float aaSpark = exp(-pix * pix * 180.0 * 180.0 * 2.2);
    float sparkle = pow(hash21(p * 180.0, 441u), 40.0) * wet * ndl * aaSpark;
    sandCol += sunRad * sparkle * 0.16 * sh;

    // ---------------- simulated thin water sheet (h > minDepth) over the bed
    float3 col = sandCol;
    if ((sheetCover > 0.0005 || h > SWASH_DRY_EPS) && u.p5.x < 0.5 && !camUnder) {
        // Free-surface normal: eta = bed + h, so grad(eta) = grad(bed) + grad(h) (at rest
        // grad(h) = -grad(bed) => flat water normal). Clamp slope, add flow micro-ripples.
        float2 hg = clamp(g + swashHeightGrad(swashTex, p, 0.5), -0.45, 0.45);
        float2 vel = h > 1e-3 ? clamp(float2(qx, qy) / h, -3.0, 3.0) : float2(0.0, 0.0);
        float spd = length(vel);
        float2 w1; noiseGrad2(p * 3.1 + vel * t * 1.4, 611u, w1);
        float2 w2; noiseGrad2(p * 7.3 - vel * t * 1.9 + float2(2.7, 1.3), 612u, w2);
        float pixFoot = dist * (2.0 * u.camRight.w / max(u.p0.y, 1.0)) / max(V.y, 0.07);
        float aaW1 = exp(-pow(pixFoot / 0.32, 1.6) * 1.2);
        float aaW2 = exp(-pow(pixFoot / 0.14, 1.6) * 1.2);
        float microAmp = (0.018 + 0.045 * saturate(spd / 2.0)) * saturate(h / 0.03);
        float2 waterMicro = (w1 * 0.6 * aaW1 + w2 * 0.4 * aaW2) * microAmp;
        float3 Nw = normalize(float3(-(hg.x + waterMicro.x), 1.0, -(hg.y + waterMicro.y)));
        float3 waterCol = shadeWaterSurface(p, wp, Nw, V, dist, h, vel, simFoamOpacity(foamF), sedTint, t,
                                            litSand, sunRad, skyAmb, L, sh, 0.78, uvS,
                                            skyTex, sampSky, reflTex, sampClamp);
        col = lerp(col, waterCol, sheetCover);
    }

    // ---------------- stranded foam residue from bed.b (bubble scum on receded bed)
    float residue = smoothstep(0.030, 0.075, strand);
    if (residue > 0.002) {
        float2 rq = p * 1.9 + float2(3.7, 1.9);
        float rc = worley2(rq * 2.6, 631u);
        float rl = fbm2(rq * float2(1.7, 1.1), 3, 632u);
        float scum = smoothstep(0.34, 0.72, rc * 0.45 + rl * 0.55);
        float rd = saturate(residue * (0.12 + 0.88 * scum)) * 0.55;
        float3 scumCol = float3(0.84, 0.86, 0.84) * (float3(0.16, 0.19, 0.24) + skyAmb * 1.15 + sunRad * (0.16 + 0.28 * ndl) * lerp(0.4, 1.0, sh));
        col = lerp(col, scumCol, rd * (1.0 - 0.55 * sheetCover));
    }

    // ---------------- aerial haze / distance fog toward horizon sky (or underwater fog)
    float3 vdir = normalize(wp - cam);
    if (camUnder) {
        col = applyUnderwaterFog(col, cam, wp, sunRadFull, skyAmbientUp(skyTex, sampSky));
    } else {
        float3 hazeCol = sampleSky(skyTex, sampSky, normalize(float3(vdir.x, 0.03 + max(vdir.y, -0.02), vdir.z)));
        float fog = 1.0 - exp(-dist * 0.0022);
        col = lerp(col, hazeCol * 0.95, fog * 0.85);
    }

    if (dbg > 0.5) {
        if (dbg < 1.5) return float4(sheetCover, wet, reflWeight, 1.0);
        if (dbg < 2.5) return float4(Ns * 0.5 + 0.5, 1.0);
        if (dbg > 4.5 && dbg < 5.5) return float4(reflPlanarS, 1.0);
        if (dbg > 22.5 && dbg < 24.5) {
            float wsurf = waterSurfaceElevation(p, t, sea, u.p2.x, heightTex, sampClamp, swashTex, swashElevTex, shoreTex, footprintTex);
            float wdepth = max(wsurf - wp.y, 0.0);
            float3 depthT = exp(-WATER_SIGMA * (0.35 + 1.25 * wdepth));
            float3 caustic = (wp.y < wsurf - 0.005) ? uwCausticLight(p, t) : float3(1.0, 1.0, 1.0);
            return float4(saturate(depthT * caustic), 1.0);
        }
    }
    return float4(col, 1.0);
}
