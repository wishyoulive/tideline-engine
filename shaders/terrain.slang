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
[[vk::binding(25, 0)]] Texture2D<float4> foamTex;      // w3 foam population: Ft,Fr,Gb,Nb
[[vk::binding(26, 0)]] Texture2D<float4> foamAuxTex;   // w3 aux: dx,dz,Ns,age
[[vk::binding(27, 0)]] Texture2D<float4> oceanFoamTex; // w3 reserved placeholder
[[vk::binding(20, 0)]] Texture2D<float4> surfaceTex; // skin temperature, salinity, conductivity, potential
[[vk::binding(19, 0)]] Texture2D<float4> catchmentTex; // snow, film, salt crust, runoff
[[vk::binding(13, 0)]] Texture2D<float4> cloudNoiseTex;
[[vk::binding(17, 0)]] Texture3D<float4> cloudShapeTex;
[[vk::binding(18, 0)]] SamplerState sampNoise;
#include "cloud_shadow.slang"

struct VSIn {
    [[vk::location(0)]] float2 xz : POSITION;
};
struct VSOut {
    float4 pos : SV_Position;
    [[vk::location(0)]] float3 wp : TEXCOORD0;
};


// Nearest resolved sand grain / grit pebble in a 2x2 jittered cell neighbourhood.
// Returns coverage, spherical height, contact ring and radial direction for micro-normal tilt.
struct GrainTap { float mask; float height; float ring; float2 dir; float id; float dn; };
GrainTap sandGrainTap(float2 p, float gs, float2 seedOff, float presence, float fade) {
    GrainTap g;
    g.mask = 0.0; g.height = 0.0; g.ring = 0.0; g.dir = float2(0.0, 0.0); g.id = 0.5; g.dn = 9.0;
    float2 q = p * gs;
    float2 base = floor(q - 0.5);
    float best = 9.0; float2 bdv = float2(0.0, 0.0); float brad = 0.2; float bid = 0.5;
    for (int oy = 0; oy < 2; oy++) {
        for (int ox = 0; ox < 2; ox++) {
            float2 c = base + float2((float)ox, (float)oy);
            float h1 = hash21(c + seedOff, 461u);
            float h2 = hash21(c + seedOff + float2(17.3, 5.1), 462u);
            float h3 = hash21(c + seedOff + float2(3.7, 11.9), 463u);
            if (h3 < presence) continue;
            float2 cen = c + float2(0.5, 0.5) + (float2(h1, h2) - 0.5) * 0.58;
            float rad = 0.22 + 0.24 * frac(h3 * 7.31);
            float2 dv = q - cen;
            float dn = length(dv) / max(rad, 1e-3);
            if (dn < best) { best = dn; bdv = dv; brad = rad; bid = h1; }
        }
    }
    g.dn = best; g.id = bid;
    if (best < 1.6) {
        g.mask = smoothstep(1.0, 0.76, best) * fade;
        g.height = sqrt(max(0.0, 1.0 - min(best, 1.0) * min(best, 1.0))) * fade;
        g.ring = smoothstep(1.55, 1.02, best) * (1.0 - smoothstep(0.96, 0.80, best)) * fade;
        g.dir = (bdv / max(brad, 1e-3)) * fade;
    }
    return g;
}
float3 sandGrainTint(float id, float wet) {
    float k = frac(id * 7.13 + 0.17);
    float3 c;
    if (k < 0.34) c = float3(0.78, 0.73, 0.64);       // quartz
    else if (k < 0.58) c = float3(0.68, 0.60, 0.48);  // feldspar / ochre
    else if (k < 0.74) c = float3(0.42, 0.40, 0.36);  // grey lithic
    else if (k < 0.84) c = float3(0.20, 0.18, 0.16);  // dark heavy mineral
    else if (k < 0.92) c = float3(0.85, 0.82, 0.74);  // shell fragment
    else if (k < 0.97) c = float3(0.48, 0.32, 0.22);  // iron-stained grain
    else c = float3(0.62, 0.59, 0.53);                // pale pebble
    return c * lerp(1.0, 0.42, wet);
}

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
    // The oblique clip matrix only rejects the deep bed. The mirror camera
    // sits below sea level, so even a centimetre of retained sand can mask
    // almost the entire sky at grazing angles.
    if (u.p5.x > 0.5 && wp.y < sea - 0.015) discard;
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
    // pixel footprint in world metres (used for analytic AA of all procedural detail)
    float2 dpx = ddx(p); float2 dpy = ddy(p);
    float pix = max(0.5 * (length(dpx) + length(dpy)), 1e-5);

    // The opaque water surface shades its refracted bed independently.
    // Keep a cheap background under deep water for silhouette coverage.
    // Shallows, underwater cameras and debug modes retain the full material.
    if (sw.r > 0.48 && inDom > 0.5 && !camUnder && dbg < 0.5 && u.p5.x < 0.5) {
        float3 direct = sunLightRadiance() * saturate(u.sunDir.y) / PI;
        float3 bedLit = sandBaseColor(p, 1.0) * (direct + skyAmbientUp(skyTex, sampSky));
        return float4(bedLit * exp(-WATER_SIGMA * sw.r), 1.0);
    }
    float4 bd = swashSample(bedTex, p, inDom);
    float inShore;
    float4 shState = shoreSample(shoreTex, p, inShore);
    int2 matCellI = int2(clamp(floor((p - float2(SWASH_X0, SWASH_Z0)) / SWASH_CELL), float2(0.0, 0.0), float2(float(SWASH_NX - 1), float(SWASH_NZ - 1))));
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
    float foamIn;
    FoamSample foamRawState = sampleFoamPopulation(foamTex, foamAuxTex, p, foamIn);
    FoamSample foamState = (domBlend < 0.999) ? blendFoamSamples(zeroFoamSample(), foamRawState, domBlend) : foamRawState;
    // stateful player footprint / sand compaction map (world x -80..80, z -24..136)
    float2 fpUV = (p - float2(-80.0, -24.0)) / 160.0;
    bool fpIn = fpUV.x > 0.0 && fpUV.x < 1.0 && fpUV.y > 0.0 && fpUV.y < 1.0;
    float4 fp = fpIn ? footprintTex.SampleLevel(sampClamp, fpUV, 0.0) : float4(0.0, 0.0, 0.0, 0.0);
    float fpDep = fp.r, fpComp = fp.g, fpWet = fp.b, fpRim = fp.a;

    if (dbg > 9.5 && dbg < 14.5) return swashDebugView(dbg, sw, bd, inDom, wp.y, sea);
    if (dbg > 19.5 && dbg < 20.5) return float4(saturate(shState.r), saturate(0.5 + shState.g * 250.0), saturate(shState.a), 1.0); // 20: canonical shore (wet, 0.5+dz*250, armour)
    if (dbg > 20.5 && dbg < 21.5) return float4(matCell.r, saturate(matCell.g * 4.0), matCell.b, 1.0); // 21: material map
    if (dbg > 24.5 && dbg < 27.5) return foamDebugView(dbg, foamState.Ft, foamState.Fr, foamState.Gb, foamState.age, foamState.dx, foamState.dz, foamState.a_s, foamState.a_b, h, max(V.y, 0.25));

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
    // Liquid droplets leave a thin, immediate film over the slower substrate.
    float rainFilm = saturate(u.p18.z * (1.0 - u.p18.w));
    wet = max(wet, saturate(rainFilm * wetParam * (0.68 + 0.24 * patchN)));
    // The catchment and swash grids cover the same footprint at different resolutions.
    float2 catchUV = (p-float2(SWASH_X0,SWASH_Z0))/float2(SWASH_X1-SWASH_X0,SWASH_Z1-SWASH_Z0);
    float3 stores = catchmentTex.SampleLevel(sampClamp,catchUV,0).xyz * domBlend;
    float4 ground = surfaceTex.SampleLevel(sampClamp,catchUV,0);
    if (u.p17.z>0.5 && u.p5.x<0.5) {
        float a = u.p17.z<1.5 ? saturate((ground.x+15.0)/65.0) :
                  u.p17.z<2.5 ? saturate(ground.y/70.0) :
                  u.p17.z<3.5 ? saturate((log2(max(ground.z,1.0e-12))*0.30103+12.0)/13.0) :
                  0.5+0.5*sign(ground.w)*saturate(log2(1.0+abs(ground.w))/12.0);
        float3 cold = lerp(float3(0.01,0.02,0.28),float3(0.02,0.95,0.83),saturate(a*2.0));
        float3 thermal = lerp(cold,float3(1.65,0.13,0.01),saturate(2.0*a-1.0));
        return float4(thermal*domBlend,1.0);
    }
    wet = max(wet,saturate(stores.y*3.0)*saturate(wetParam));
    float sedTint = saturate(sed * 20.0);          // bed.g [kg/m^2], cap 0.2
    float sheetCover = smoothstep(SWASH_DRY_EPS, 0.004, h);

    // ---------------- bed geometry normal + meso relief + wind bedform micro relief
    float2 g = heightGrad(heightTex, sampClamp, p);
    float3 Ns = normalize(float3(-g.x, 1.0, -g.y));
    float2 mg1; noiseGrad2(p * 0.55 + float2(1.7, 5.3), 425u, mg1);
    float2 mesoG = mg1 * (0.060 * noiseAA(pix, 0.55)) * (1.0 - 0.45 * wet);
    Ns = normalize(Ns + float3(-mesoG.x, 0.0, -mesoG.y));
    float ripWarp = 3.0 * fbm2(p * 0.085 + float2(2.0, 7.0), 3, 411u) + 1.5 * fbm2(p * 0.36 + float2(5.0, 1.0), 2, 412u);
    float ripPatch = smoothstep(0.30, 0.72, fbm2(p * 0.17 + float2(8.1, 3.3), 3, 413u));
    float ripPhase = p.x * 9.5 + p.y * 3.8 + ripWarp + 0.5 * fbm2(p * 1.9, 2, 414u);
    float ripDeep = 1.0 - saturate(h / 0.12);      // submerged bedforms suppressed by the sheet
    float windRatio = saturate(u.p1.w / 8.0);
    float gustAmp = 0.72 + 0.42 * windRatio;   // stronger wind builds sharper ripples; calm air relaxes them
    float ripAmp = (0.12 + 0.55 * ripPatch) * (1.0 - 0.25 * wet) * ripDeep * u.p3.y * gustAmp;
    float2 ripGrad = float2(9.5, 3.8) * cos(ripPhase) * 0.008 * ripAmp;
    float ripPhase2 = p.x * 3.1 - p.y * 5.6 + ripWarp * 1.7 + 0.4 * fbm2(p * 0.9 + float2(1.0, 4.0), 2, 415u);
    ripGrad += float2(3.1, -5.6) * cos(ripPhase2) * 0.0060 * ripAmp * (0.5 + 0.5 * (1.0 - wet));
    float aaN1 = noiseAA(pix, 3.9);
    float aaN2 = noiseAA(pix, 17.0);
    float aaN3 = noiseAA(pix, 64.0);
    float2 ng1 = float2(0.0, 0.0);
    if (aaN1 > 0.02) noiseGrad2(p * 3.9, 421u, ng1);
    float2 ng2 = float2(0.0, 0.0);
    if (aaN2 > 0.02) noiseGrad2(p * 17.0, 422u, ng2);
    float2 ng3 = float2(0.0, 0.0);
    if (aaN3 > 0.02) noiseGrad2(p * 64.0, 423u, ng3);
    float roughMicro = lerp(0.070, 0.035, saturate(wet + 0.5 * saturate(h / 0.2))) * (1.0 + 0.6 * wet);
    // band-limit every micro-normal octave by pixel footprint -> no aerial speckle/shimmer
    float2 microG = (ng1 * 0.10 * aaN1 + ng2 * 0.15 * aaN2 + ng3 * 0.08 * aaN3) * roughMicro;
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
    float aaM = exp(-pix * pix * 70.0 * 70.0 * 2.2);
    float aa2 = exp(-pix * pix * 180.0 * 180.0 * 2.2);
    float aa3 = exp(-pix * pix * 420.0 * 420.0 * 2.2);
    float aa4 = exp(-pix * pix * 900.0 * 900.0 * 2.2);
    float aaMid = noiseAA(pix, 34.0);
    float aaCoarse = noiseAA(pix, 13.0);
    float aaMid2 = noiseAA(pix, 26.0);
    float aaFine = noiseAA(pix, 58.0);
    // Only evaluate octaves the pixel footprint can actually resolve (saves hash work on
    // distant pixels; at aerial footprints all sub-10 cm mineral octaves are band-limited out).
    float vCoarse = 0.5, vMott = 0.5, vGrain = 0.5, vFine = 0.5, vMicro = 0.5, vMid = 0.5, vGrainL = 0.5, vSil = 0.5;
    if (aaCoarse > 0.02) vCoarse = vnoise2(p * 13.0, 430u);
    if (aaM > 0.02) vMott = vnoise2(p * 70.0, 431u);
    if (aa2 > 0.02) vGrain = vnoise2(p * 180.0 + float2(3.1, 7.7), 432u);
    if (aa3 > 0.02) vFine = vnoise2(p * 420.0 + float2(11.3, 2.4), 433u);
    if (aa4 > 0.02) vMicro = vnoise2(p * 900.0 + float2(5.7, 9.1), 434u);
    if (aaMid > 0.02) vMid = vnoise2(p * 34.0 + float2(1.7, 4.2), 436u);
    if (aaMid2 > 0.02) vGrainL = vnoise2(p * 26.0 + float2(6.4, 1.1), 437u);
    if (aaFine > 0.02) vSil = vnoise2(p * 58.0 + float2(2.8, 8.2), 438u);
    float3 sand = sandBaseColor(p, wet * 0.92);
    float microVar = (vCoarse - 0.5) * 0.26 * aaCoarse + (vMid - 0.5) * 0.32 * aaMid
                   + (vGrainL - 0.5) * 0.38 * aaMid2 + (vSil - 0.5) * 0.34 * aaFine + (vMott - 0.5) * 0.36 * aaM
                   + (vGrain - 0.5) * 0.42 * aa2 + (vFine - 0.5) * 0.38 * aa3 + (vMicro - 0.5) * 0.28 * aa4;
    sand *= 1.0 + microVar;
    // distance-stable low-frequency mineral / shell-lag / dampness variation (never aliases)
    // reuse the already-computed wet patch noise + one low-frequency fbm (no extra taps)
    float broad = patchN;
    float broad2 = fbm2(p * 0.045 + float2(1.3, 5.0), 2, 435u);
    sand *= 0.88 + 0.20 * broad2 + 0.10 * broad;
    float shellLag = smoothstep(0.62, 0.86, broad2 * 0.68 + broad * 0.50);
    sand = lerp(sand, float3(0.82, 0.78, 0.70) * (0.74 + 0.26 * (1.0 - wet)), shellLag * 0.15 * (1.0 - 0.6 * wet));
    // dark heavy-mineral grains and pale shell/quartz fragments, resolved only where pixels can hold them
    float darkSpeck = smoothstep(0.62, 0.82, vMid) * 0.26 * aaMid + smoothstep(0.68, 0.86, vGrainL) * 0.24 * aaMid2
                    + smoothstep(0.72, 0.88, vSil) * 0.26 * aaFine
                    + smoothstep(0.72, 0.88, vGrain) * aa2 * 0.30 + smoothstep(0.70, 0.86, vFine) * aa3 * 0.34;
    sand *= 1.0 - darkSpeck * (0.85 - 0.35 * wet);
    float shellSpeck = smoothstep(0.76, 0.90, vMott) * 0.30 * aaM + smoothstep(0.80, 0.94, vGrainL) * 0.26 * aaMid2
                     + smoothstep(0.82, 0.95, vMicro) * aa4 * 0.44 + smoothstep(0.84, 0.95, vFine) * aa3 * 0.34
                     + smoothstep(0.80, 0.93, vSil) * 0.24 * aaFine;
    sand = lerp(sand, float3(0.84, 0.80, 0.72) * (0.70 + 0.30 * (1.0 - wet)), shellSpeck * 0.62);
    // suspended sediment tints damp substrate slightly ochre
    sand = lerp(sand, sand * float3(0.84, 0.76, 0.64) + float3(0.020, 0.016, 0.010), sedTint * 0.35);
    // footprint compaction darkens damp sand; displaced rim sand is slightly paler and loose
    sand *= 1.0 - 0.20 * fpComp * (1.0 - 0.30 * wet);
    sand = lerp(sand, sand * 1.10 + float3(0.012, 0.010, 0.008), fpRim * 0.22);
    sand *= 0.92 + 0.16 * broad2;

    // ---------------- granular particles: resolved sand grains + sparse small grit/pebbles
    // (adds real per-grain colour variation, spherical micro-relief and contact shading)
    float grainFade = exp(-pix * pix * 56.0 * 56.0 * 2.2);
    if (grainFade > 0.02) {
        float3 Lg = normalize(float3(u.sunDir.x, max(u.sunDir.y, 0.28), u.sunDir.z));
        // fine ~0.7 cm grains (closest pixels only)
        float fineGrainFade = exp(-pix * pix * 105.0 * 105.0 * 2.2);
        if (fineGrainFade > 0.02) {
            GrainTap gf = sandGrainTap(p, 165.0, float2(5.9, 9.3), 0.76, fineGrainFade);
            if (gf.mask > 0.001) {
                float3 fc = sandGrainTint(gf.id, wet);
                float fsh = 0.66 + 0.34 * saturate(dot(normalize(float3(gf.dir.x * 1.0, 1.0, gf.dir.y * 1.0)), Lg));
                sand = lerp(sand, fc * (0.80 + 0.18 * gf.height) * fsh, gf.mask * 0.62);
                Ns = normalize(Ns + float3(gf.dir.x * 0.42 * gf.mask, 0.0, gf.dir.y * 0.42 * gf.mask));
            }
        }
        // coarse ~1.4 cm grains (most of the visible sand matrix)
        GrainTap gr = sandGrainTap(p, 104.0, float2(1.3, 4.7), 0.80, grainFade);
        float grainGap = 0.0;
        if (gr.mask > 0.001) {
            float3 gc = sandGrainTint(gr.id, wet);
            float gsh = 0.62 + 0.38 * saturate(dot(normalize(float3(gr.dir.x * 1.1, 1.0, gr.dir.y * 1.1)), Lg));
            sand = lerp(sand, gc * (0.80 + 0.20 * gr.height) * gsh, gr.mask * 0.68);
            Ns = normalize(Ns + float3(gr.dir.x * 0.85 * gr.mask, 0.0, gr.dir.y * 0.85 * gr.mask));
        } else {
            grainGap = 1.0;
        }
        float gritFade = exp(-pix * pix * 21.0 * 21.0 * 2.2);
        if (gritFade > 0.02) {
            GrainTap gr2 = sandGrainTap(p, 28.0, float2(8.1, 2.3), 0.86, gritFade);
            if (gr2.mask > 0.001 || gr2.ring > 0.001) {
                float3 pc = sandGrainTint(gr2.id, wet);
                // slightly larger embedded grit / micro-pebbles: rounded cap, soft contact occlusion
                float cap = sqrt(max(0.0, 1.0 - min(gr2.dn, 1.0) * min(gr2.dn, 1.0)));
                float psh = 0.68 + 0.32 * saturate(dot(normalize(float3(gr2.dir.x * 1.2, 1.0, gr2.dir.y * 1.2)), Lg));
                sand = lerp(sand, pc * (0.78 + 0.26 * cap) * psh, gr2.mask * 0.78);
                sand *= 1.0 - 0.20 * gr2.ring;
                Ns = normalize(Ns + float3(gr2.dir.x * 1.30 * gr2.mask, 0.0, gr2.dir.y * 1.30 * gr2.mask));
                grainGap *= (1.0 - gr2.mask);
            }
        }
        // interstitial micro-shadow between packed grains (no ring outline)
        sand *= 1.0 - 0.16 * grainGap * grainFade;
    }

    // ---------------- lighting
    float3 L = u.sunDir.xyz;
    float3 sunRadFull = sunLightRadiance();
    float3 sunRad = sunRadFull;
    // Match the refracted sand bed. The near-sun horizon is a poor estimate
    // of diffuse skylight, especially when the sun is close to the water.
    float3 skyAmb = skyIrradiance(skyTex, sampSky, L) / PI;
    float3 amb = skyAmb + sunRad * saturate(L.y) * float3(0.020, 0.014, 0.008);
    if (camUnder) {
        float wpSurf = waterSurfaceElevation(p, t, sea, u.p2.x, heightTex, sampClamp, swashTex, swashElevTex, shoreTex, footprintTex);
        float wDepth = max(wpSurf - wp.y, 0.0);
        // Account for the air-to-water cosine change in the beam. A low
        // sun has much less energy per square metre, even after refraction.
        float3 beam = waterSunDir(L);
        float gain = causticGain(p, t, wDepth, pix);
        sunRad *= exp(-WATER_SIGMA * (wDepth / beam.y)) * (gain * saturate(L.y) / beam.y);
        L = beam;
        amb = skyAmb * exp(-WATER_KD * wDepth) * 0.92;
    }
    float ndl = saturate(dot(Ns, L));
    float sh = shadowFactor(wp, dot(normalize(float3(-g.x, 1.0, -g.y)), u.sunDir.xyz), shadowTex) * cloudShadowTrans(wp, u.sunDir.xyz);
    // Physical 1/pi Lambert with the same sun + 5-tap sky irradiance as the ocean/shore, so the
    // dry beach and wet sand bed share one radiometric scale (no ad-hoc sun multipliers).
    float3 litSand = sand * (sunRad * ndl * sh / PI + amb);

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
        float grassZone = smoothstep(0.95, 2.35, elevAbove + 1.25 * (nBio1 - 0.5))
                        * (1.0 - smoothstep(0.46, 0.90, slopeG));
        grassMask = smoothstep(0.34, 0.60, nBio1 * 0.52 + nBio2 * 0.48) * grassZone;
        float rockSlope = smoothstep(0.40, 0.85, slopeG + 0.26 * (nBio2 - 0.5));
        float rockHigh = smoothstep(9.0, 17.0, elevAbove + 3.0 * (nBio2 - 0.5)) * smoothstep(0.18, 0.46, slopeG + 0.22 * nBio2);
        rockMask = max(rockSlope * smoothstep(0.45, 1.5, elevAbove), rockHigh);
        float dryInland = smoothstep(1.15, 2.4, elevAbove) * smoothstep(0.24, 0.62, nBio1 + nBio2 * 0.5 - 0.35);
        grassMask = saturate(grassMask + 0.55 * dryInland * (1.0 - rockMask));
        // Coastal dune sward substrate: clumped tussock greens, dry straw, exposed sand/soil gaps.
        float3 grassA = lerp(float3(0.038, 0.062, 0.020), float3(0.115, 0.145, 0.048), nBio2);
        float3 thatch = float3(0.235, 0.190, 0.095);
        float3 soil = float3(0.135, 0.105, 0.068);
        float grassClump = fbm2(p * 0.046 + float2(4.0, 7.0), 3, 414u);
        float clumpHi = fbm2(p * 0.52 + float2(2.3, 8.7), 3, 416u);
        float clumpLo = fbm2(p * 1.35 + float2(6.1, 1.4), 2, 417u);
        float3 grassC = lerp(grassA, thatch, smoothstep(0.52, 0.84, nBio3 + 0.28 * (grassClump - 0.5)) * 0.45);
        // anisotropic blade-streak texture at several scales (reads as dense grass at distance)
        float aaBlade = noiseAA(pix, 9.0);
        float aaBlade2 = noiseAA(pix, 23.0);
        float aaBlade3 = noiseAA(pix, 48.0);
        float bladeN = lerp(0.5, vnoise2(p * 9.0 + float2(0.7, 2.1), 407u), aaBlade);
        float fineBlade = lerp(0.5, vnoise2(p * 23.0, 408u), aaBlade2);
        float microBlade = lerp(0.5, vnoise2(float2(p.x * 31.0, p.y * 14.0) + float2(4.2, 1.7), 418u), aaBlade3);
        float bladeStreak = lerp(0.5, vnoise2(float2(p.x * 12.0, p.y * 41.0), 419u) * 0.6 + vnoise2(float2(p.x * 34.0, p.y * 9.0), 420u) * 0.4, noiseAA(pix, 30.0));
        grassC *= 0.62 + 0.42 * nBio3 + 0.30 * bladeN + 0.22 * (grassClump - 0.5);
        grassC *= 0.80 + 0.28 * fineBlade + 0.18 * microBlade;
        grassC *= 0.74 + 0.40 * bladeStreak;
        // deep gaps / soil-and-sand understory between tussocks
        float gap = smoothstep(0.50, 0.18, clumpHi * 0.62 + clumpLo * 0.38);
        grassC = lerp(grassC, soil * (0.68 + 0.42 * clumpLo), gap * 0.48 * smoothstep(0.5, 4.5, elevAbove));
        grassC *= 0.72 + 0.42 * clumpLo + 0.20 * (fbm2(p * 2.8 + float2(1.1, 4.3), 2, 421u) - 0.5);
        // low-frequency sward tonal patches (stable at aerial distance)
        grassC *= 0.88 + 0.24 * fbm2(p * 0.018 + float2(9.0, 3.0), 2, 415u);
        // break the grass/sand boundary organically
        float edgeBreak = smoothstep(0.32, 0.62, clumpLo * 0.55 + nBio2 * 0.45);
        grassMask *= lerp(0.55, 1.0, edgeBreak);
        float3 rockA = lerp(float3(0.115, 0.108, 0.098), float3(0.310, 0.285, 0.250), fbm2(p * 0.58 + wp.y * 0.27, 3, 409u));
        float strata = 0.84 + 0.16 * sin(wp.y * 2.6 + 5.0 * fbm2(p * 0.30, 2, 410u));
        rockA *= strata * (0.78 + 0.45 * fbm2(p * 2.4, 2, 411u) * aa2);
        // multi-scale grass tussock normal perturbation (clumps + blades)
        float aaG7 = noiseAA(pix, 7.0);
        float2 ngG1 = float2(0.0, 0.0); float2 ngG2 = float2(0.0, 0.0);
        if(noiseAA(pix, 3.2) > 0.02) noiseGrad2(p * 3.2 + float2(2.3, 5.1), 412u, ngG1);
        if(noiseAA(pix, 11.0) > 0.02) noiseGrad2(float2(p.x * 11.0, p.y * 4.5) + float2(7.5, 0.3), 413u, ngG2);
        float2 gg = (ngG1 * 0.24 * noiseAA(pix, 3.2) + ngG2 * 0.12 * noiseAA(pix, 11.0));
        float ndlG = saturate(dot(normalize(Ns + float3(gg.x, 0.0, gg.y)), L));
        float ndlR = saturate(dot(Ns, L));
        // grass clump ambient occlusion / depth darkening in gaps
        float grassAO = 0.58 + 0.42 * (1.0 - gap * 0.7) * (0.75 + 0.25 * clumpHi);
        grassLit = grassC * (sunRad * ndlG * sh / PI + amb) * grassAO;
        rockLit = rockA * (sunRad * ndlR * sh / PI + amb) * 1.1;
    }
    // subtle macro cavity shading from the already-computed height gradient (no extra fetches)
    float conc = saturate((g.x * g.x + g.y * g.y) * 1.5) * 0.18;
    litSand *= 1.0 - conc;

    // Immersed grains have no air/water film to mirror the sky or the
    // solar disc. Skip the planar texture, gloss and film shading entirely.
    if (camUnder && dbg < 0.5)
        return float4(applyUnderwaterFog(litSand, cam, wp, sunRadFull, skyAmb), 1.0);

    // ---------------- wet sand sheen (Fresnel + planar/sky reflection + GGX + sparkle)
    float hazeFade = 1.0 - exp(-dist * 0.004);
    float cosT = saturate(dot(Ns, V));
    float Fs = FresnelSchlick(cosT, 0.02);
    float2 refUVsRaw = uvS + float2(Ns.x, -Ns.z) * 0.022 + float2(ripGrad.x, -ripGrad.y) * 0.085;
    float2 refUVs = clamp(refUVsRaw, float2(0.002, 0.002), float2(0.998, 0.998));
    float reflEdgeS = smoothstep(0.0, 0.075, refUVsRaw.x) * smoothstep(0.0, 0.075, 1.0 - refUVsRaw.x)
                    * smoothstep(0.0, 0.075, refUVsRaw.y) * smoothstep(0.0, 0.075, 1.0 - refUVsRaw.y);
    float3 reflPlanarS = reflTex.SampleLevel(sampClamp, refUVs, 0.0).rgb;
    float3 skyReflS = sampleSky(skyTex, sampSky, reflect(-V, Ns));
    if (u.p5.x > 0.5) reflPlanarS = skyReflS;
    reflPlanarS = lerp(skyReflS, reflPlanarS, reflEdgeS);
    float wetIndent = fpDep * fpWet;
    float planarMixS = saturate(0.12 + 0.80 * wet) * (1.0 - 0.50 * hazeFade) * reflEdgeS * clamp(u.p18.y, 0.0, 1.0);
    float3 reflS = lerp(skyReflS, reflPlanarS, planarMixS);
    float reflWeight = min(saturate(Fs * (0.24 + 1.05 * wet + 0.50 * wetIndent) + 0.018 * wet), 0.46);
    float3 sandCol = lerp(litSand, reflS, reflWeight);
    sandCol = lerp(sandCol, grassLit, grassMask);
    sandCol = lerp(sandCol, rockLit, rockMask * (1.0 - 0.45 * grassMask));
    wet *= 1.0 - saturate(grassMask + rockMask * 0.85);
    // footprint-filtered wet-sand gloss: unresolved ripple slopes broaden the microfacet lobe
    // instead of sparkling into aliased dots at aerial/grazing distances.
    float roughSand = lerp(0.42, 0.075, saturate(wet + 0.35 * wetIndent));
    float roughDist = saturate(pix * 12.0);
    roughSand = lerp(roughSand, 0.42, roughDist);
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
        float pixFoot = dist * (2.0 * u.camRight.w / max(u.p0.y, 1.0)) / max(V.y, 0.07);
        float2 waterMicro = flowRipples(p, vel, t, h, pixFoot) * noiseAA(pixFoot, 3.1);
        float3 Nw = normalize(float3(-(hg.x + waterMicro.x), 1.0, -(hg.y + waterMicro.y)));
        float popOn = u.p7.w;
        float2 foamBubbles = float2(foamState.Gb, foamState.a_b);
        // Shallow-water caustics on the sandy bed seen through the swash sheet (moving light net)
        float3 bedCaustic = litSand;
        if (h > 0.01 && h < 1.4) {
            float cf1 = fbm2(p * float2(1.15, 1.40) + float2(0.12 * t, -0.09 * t), 3, 593u);
            float cf2 = fbm2(p * float2(2.30, 2.65) + float2(-0.10 * t, 0.13 * t), 2, 594u);
            float ridge = abs(cf1 * 1.55 + cf2 * 0.60 - 1.05);
            float caust = pow(saturate(1.0 - ridge), 3.0) * 2.1 * noiseAA(pixFoot, 1.3);
            float cFade = exp(-h * 1.7) * smoothstep(0.01, 0.08, h);
            bedCaustic += litSand * float3(0.70, 0.92, 1.0) * caust * cFade * 0.55 * (0.35 + 0.65 * sh);
        }
        float3 waterCol = shadeWaterSurfaceCore(p, wp, Nw, V, dist, h, vel, simFoamOpacity(foamF), sedTint, t,
                                                bedCaustic, sunRad, skyAmb, L, sh, 0.78, uvS,
                                                skyTex, sampSky, reflTex, sampClamp,
                                                foamState, foamBubbles, popOn, pixFoot);
        col = lerp(col, waterCol, sheetCover);
    }

    // ---------------- stranded dry foam crust from bed.b (population slab + cracks)
    if (strand > 0.0018 && u.p5.x < 0.5) {
        col = applyStrandedFoam(col, p, strand, foamState.dx, foamState.dz, foamState.age,
                                Ns, L, sh, sunRad, skyAmb, pix, sedTint, sheetCover);
    }

    // Snow cover follows accumulated water equivalent and retreats as it
    // thaws. Foot compression and grain-scale variation break up thin cover.
    if (stores.x>0.0 || stores.z>0.0) {
        float exposed = 1.0-sheetCover;
        float snow = smoothstep(0.01,0.28,stores.x*(0.5+patchN)) * exposed;
        float crust = smoothstep(0.08,1.4,stores.z)*(1.0-wet)*exposed;
        float3 irradiance = sunRad*sh*saturate(dot(Ns,L))/PI + amb;
        col = lerp(col, irradiance*float3(0.77,0.76,0.71),0.58*crust);
        // Partial melting exposes darker grains. Liquid salt suppresses
        // freezing in a thin surface film even when the air is below zero.
        float melt = u.p17.y * smoothstep(-1.4,0.8,ground.x+0.055*min(ground.y,70.0));
        float glaze = melt*saturate(stores.y*7.0+fpComp);
        float3 snowAlbedo=lerp(float3(0.81,0.86,0.92),float3(0.48,0.58,0.68),glaze);
        col = lerp(col,irradiance*snowAlbedo*(1.0-0.32*fpComp),snow);
    }

    // ---------------- aerial haze / distance fog toward horizon sky (shared with ocean)
    float3 vdir = normalize(wp - cam);
    if (camUnder) {
        col = applyUnderwaterFog(col, cam, wp, sunRadFull, skyAmbientUp(skyTex, sampSky));
    } else {
        float3 hazeCol = hazeColor(skyTex, sampSky, vdir);
        float fog = hazeFadeFactor(dist);
        col = lerp(col, hazeCol * 0.98, fog);
    }

    if (dbg > 0.5) {
        if (dbg < 1.5) return float4(sheetCover, wet, reflWeight, 1.0);
        if (dbg < 2.5) return float4(Ns * 0.5 + 0.5, 1.0);
        if (dbg > 4.5 && dbg < 5.5) return float4(reflPlanarS, 1.0);
        if (dbg > 22.5 && dbg < 24.5) {
            float wsurf = waterSurfaceElevation(p, t, sea, u.p2.x, heightTex, sampClamp, swashTex, swashElevTex, shoreTex, footprintTex);
            float wdepth = max(wsurf - wp.y, 0.0);
            float3 depthT = exp(-WATER_SIGMA * (wdepth / waterSunDir(u.sunDir.xyz).y));
            float caustic = causticGain(p, t, wdepth, pix);
            return float4(saturate(depthT * caustic), 1.0);
        }
    }
    return float4(col, 1.0);
}
