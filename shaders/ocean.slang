// Procedural ocean: swell/shallow-water wave field outside the swash simulation domain,
// steepness/shoaling breaking whitecaps, and near-shore surface/foam/depth sampled directly
// from the swash simulation state (bindings 8/9) inside the sim domain. Shared water optics
// (WATER_SIGMA, scatter) keep the sim-to-ocean seam continuous.
#include "common.slang"

[[vk::binding(1, 0)]] SamplerState sampClamp;
[[vk::binding(2, 0)]] Texture2D<float4> skyTex;
[[vk::binding(3, 0)]] Texture2D<float> shadowTex;
[[vk::binding(4, 0)]] Texture2D<float4> reflTex;
[[vk::binding(5, 0)]] Texture2D<float> heightTex;
[[vk::binding(7, 0)]] SamplerState sampSky;
[[vk::binding(8, 0)]] Texture2D<float4> swashTex;   // r=h, g=qx, b=qy, a=foam F
[[vk::binding(9, 0)]] Texture2D<float4> bedTex;     // r=wetness, g=suspended sediment, b=stranded foam, a=TKE
[[vk::binding(12, 0)]] Texture2D<float> swashElevTex; // solver bed incl. rock obstacles (grid-centre R32F)

struct VSIn { [[vk::location(0)]] float2 xz : POSITION; };
struct VSOut {
    float4 pos : SV_Position;
    [[vk::location(0)]] float3 wp : TEXCOORD0;
};

float swashBedAt(float2 p) {
    float2 g = (p - float2(-128.0, -72.0)) * 4.0;
    int2 ci = int2(floor(g));
    if (ci.x < 0 || ci.y < 0 || ci.x >= 1024 || ci.y >= 640) return -1000.0;
    return swashElevTex.Load(int3(ci, 0));
}

[shader("vertex")]
VSOut ocean_vs_main(VSIn i) {
    VSOut o;
    float2 p = i.xz;
    float bed = heightSample(heightTex, sampClamp, p);
    float tide = u.p1.z;
    float depth = tide - bed;
    float2 g; float crest; float fbreak;
    float h = oceanWaveHeight(p, u.p1.x, u.p2.x, depth, heightTex, sampClamp, g, crest, fbreak);
    float distCam = length(p - u.camPosTime.xz);
    float geoFade = exp(-max(distCam - 220.0, 0.0) * 0.0018);
    float3 wp = float3(p.x, tide + h * geoFade, p.y);
    // Inside the swash simulation rect the solver owns the free surface at every depth; it is
    // forced by the same spectral wave components as the analytic far field at the seaward
    // boundary, so the two surfaces coincide seamlessly at the domain edge.
    float simRect = swashDomainWeight(p, 18.0);
    if (simRect > 0.0) {
        float inr;
        float4 sw = swashSample(swashTex, p, inr);
        float simHv = max(sw.r, 0.0);
        float swBed = swashBedAt(p);
        if (swBed < -900.0) swBed = bed;
        float simSurf = swBed + simHv;
        // Only drapes onto the solver surface where there is actually water; dry rock/land
        // vertices keep the flat sea surface so no tall dry vertex stretches a triangle wall
        // across adjacent wet pixels (fragments on dry cells are discarded anyway).
        float wetW = smoothstep(0.0, 0.012, simHv);
        // Never drape the water mesh onto solid rock/land that rises above the sea: a wet
        // film cell on a raised rock obstacle would otherwise pull one ocean-grid vertex up
        // by metres and stretch giant triangle walls across the view.
        float submerged = smoothstep(tide + 0.10, tide - 0.04, swBed);
        wetW *= submerged;
        wp.y = lerp(wp.y, simSurf, simRect * wetW);
    }
    o.wp = wp;
    o.pos = worldToClip(wp);
    return o;
}

[shader("fragment")]
float4 ocean_fs_main(VSOut i) : SV_Target {
    float3 wp = i.wp;
    float2 p = wp.xz;
    float t = u.p1.x;
    float tide = u.p1.z;
    float swell = u.p2.x;
    float foamParam = u.p2.z;
    float roughParam = u.p2.w;
    float dbg = u.p6.z;
    float3 cam = u.camPosTime.xyz;
    float3 toCam = cam - wp;
    bool camUnder = (u.camFwd.w < 0.5) && (u.p6.w > 0.5);
    (void)toCam;
    float dist = length(toCam);
    float3 V = toCam / max(dist, 1e-4);
    float2 uvS = i.pos.xy * u.p0.zw;
    float pixFoot = dist * (2.0 * u.camRight.w / max(u.p0.y, 1.0)) / max(V.y, 0.07);

    // ---------------- simulation state inside the swash domain
    float inDom;
    float4 sw = swashSample(swashTex, p, inDom);
    float4 bd = swashSample(bedTex, p, inDom);
    // 18 m blend band inside the seaward/lateral domain edges: sim state hands off smoothly to
    // the analytic spectral field (which shares the solver's boundary forcing).
    float simRect = swashDomainWeight(p, 18.0);
    float simH = inDom > 0.5 ? max(sw.r, 0.0) : 0.0;
    float simF = inDom > 0.5 ? max(sw.a, 0.0) : 0.0;
    float sed = inDom > 0.5 ? max(bd.g, 0.0) : 0.0;
    float simW = simRect;

    float bed = heightSample(heightTex, sampClamp, p);
    if (dbg > 9.5 && dbg < 14.5) return swashDebugView(dbg, sw, bd, inDom, bed, tide);
    // Dry cells inside the sim domain are terrain/wet sand (terrain shader owns the thin film).
    if (simW > 0.98 && simH <= SWASH_DRY_EPS) discard;

    float wdepth = tide - bed;
    float windW = u.wave.hdr[0].w;
    bool windWhitecaps = windW > 0.003;
    float2 grad = float2(0.0, 0.0);
    float crest = 0.0;
    float foamBreak = 0.0;
    // Analytic wave slope is needed outside the sim domain, in the 18 m handoff band, and
    // wherever wind whitecaps are active (keeps the analytic whitecap field continuous across
    // the swash-domain boundary instead of cutting off at z=-72).
    if (simW < 0.999 || windWhitecaps) {
        float wh = oceanWaveField(p, t, wdepth, max(pixFoot, 0.0), grad, crest, foamBreak);
        (void)wh;
    }

    // ---- capillary / chop detail normal, anti-aliased by pixel footprint on the water plane
    float detailFade = 1.0 / (1.0 + dist * 0.024);
    float noiseFade = 1.0 / (1.0 + dist * 0.065);
    float2 dg = float2(0.0, 0.0);
    {
        float L; float A; float k; float w; float2 d; float ph; float aa;
        // Skip components whose pixel footprint anti-aliasing has faded them out (far ocean).
        L = 2.35; if (pixFoot < L * 4.5) { A = 0.042; k = TAU / L; w = sqrt(GRAV * k); d = normalize(float2(0.55, 1.0));
            aa = exp(-pow(pixFoot / L, 1.6) * 1.2); ph = k * dot(d, p) - w * t + 0.4; dg += A * aa * k * d * cos(ph); }
        L = 1.37; if (pixFoot < L * 4.5) { A = 0.026; k = TAU / L; w = sqrt(GRAV * k); d = normalize(float2(-0.7, 1.0));
            aa = exp(-pow(pixFoot / L, 1.6) * 1.2); ph = k * dot(d, p) - w * t + 2.1; dg += A * aa * k * d * cos(ph); }
        L = 0.82; if (pixFoot < L * 4.5) { A = 0.0150; k = TAU / L; w = sqrt(GRAV * k); d = normalize(float2(0.25, 1.0));
            aa = exp(-pow(pixFoot / L, 1.6) * 1.2); ph = k * dot(d, p) - w * t + 1.3; dg += A * aa * k * d * cos(ph); }
        L = 0.47; if (pixFoot < L * 4.5) { A = 0.0072; k = TAU / L; w = sqrt(GRAV * k); d = normalize(float2(-0.35, 1.0));
            aa = exp(-pow(pixFoot / L, 1.6) * 1.2); ph = k * dot(d, p) - w * t + 4.0; dg += A * aa * k * d * cos(ph); }
        L = 0.27; if (pixFoot < L * 4.5) { A = 0.0034; k = TAU / L; w = sqrt(GRAV * k); d = normalize(float2(0.8, 0.6));
            aa = exp(-pow(pixFoot / L, 1.6) * 1.2); ph = k * dot(d, p) - w * t + 0.9; dg += A * aa * k * d * cos(ph); }
    }
    {
        float aa1 = (pixFoot < 0.65 * 4.5) ? exp(-pow(pixFoot / 0.65, 1.6) * 1.2) : 0.0;
        float aa2 = (pixFoot < 0.28 * 4.5) ? exp(-pow(pixFoot / 0.28, 1.6) * 1.2) : 0.0;
        float2 nSum = float2(0.0, 0.0);
        if (aa1 > 1e-4) {
            float2 g1; noiseGrad2(p * float2(1.25, 1.9) + float2(0.35, -0.55) * t, 551u, g1);
            nSum += g1 * 0.085 * aa1;
        }
        if (aa2 > 1e-4) {
            float2 g2; noiseGrad2(p * float2(3.1, 4.4) + float2(-0.5, -1.1) * t, 552u, g2);
            nSum += g2 * 0.048 * aa2;
        }
        dg += nSum * noiseFade * (0.6 + 0.5 * swell);
    }

    // ---- surface slope: analytic swell outside the domain, simulated free surface inside.
    // Inside the sim the free surface is eta = bed + h, so its gradient is grad(bed)+grad(h)
    // (at rest grad(h) = -grad(bed) and the water normal goes flat, not bed-parallel).
    float2 hg = float2(0.0, 0.0);
    if (simW > 0.001) {
        float2 bedGrad = heightGrad(heightTex, sampClamp, p);
        hg = clamp(bedGrad + swashHeightGrad(swashTex, p, 0.5), -0.5, 0.5);
        float2 velS = simH > 1e-3 ? clamp(float2(sw.g, sw.b) / simH, -3.0, 3.0) : float2(0.0, 0.0);
        float2 w1; noiseGrad2(p * 3.1 + velS * t * 1.4, 611u, w1);
        float2 w2; noiseGrad2(p * 7.3 - velS * t * 1.9 + float2(2.7, 1.3), 612u, w2);
        hg += (w1 * 0.6 + w2 * 0.4) * (0.018 + 0.045 * saturate(length(velS) / 2.0)) * saturate(simH / 0.05);
    }
    float depthEff = lerp(wdepth, simH, simW);
    // ascending edges (portable smoothstep): 1 in shallow water, 0 in deep
    float shallowMix = 1.0 - smoothstep(0.25, 2.5, depthEff);
    // blend analytic swell slope (already shoal-scaled) with simulated free-surface slope
    dg = dg * (1.0 + 0.35 * shallowMix) + lerp(grad, hg, simW);
    float3 N = normalize(float3(-dg.x, 1.0, -dg.y));
    float3 Nflat = float3(0.0, 1.0, 0.0);

    // ---- foam: analytic whitecaps from wind-sea steepness / depth-limited breaking (physics-
    // based, computed over the whole ocean including the swash domain so there is no cutoff
    // line at the domain boundary) combined with simulated foam F inside the swash domain.
    float slopeMag = length(grad);
    float steepBreak = smoothstep(0.055, 0.22, slopeMag) * smoothstep(0.015, 0.25, wdepth);
    float breakSignal = saturate(max(steepBreak, foamBreak));
    float bubbleLace = 0.0;
    float whiteCap = 0.0;
    if (windWhitecaps) {
        float2 fq = float2(p.x * 0.50, p.y * 0.72 - t * 0.62);
        float n1 = fbm2(fq, 3, 561u);
        float n2 = fbm2(p * 2.1 + float2(0.35 * t, -0.85 * t), 2, 562u);
        float n3 = fbm2(float2(p.x * 1.6, p.y * 2.2 - t * 1.0), 2, 563u);
        float cells = worley2(float2(p.x * 1.15, p.y * 1.65 - t * 0.9), 571u);
        float bubbles = smoothstep(0.12, 0.55, cells);
        float laceFine = smoothstep(0.30, 0.62, fbm2(float2(p.x * 3.7, p.y * 4.3 - t * 1.3), 2, 564u));
        float field = n1 * 0.45 + n2 * 0.35 + n3 * 0.20;
        float laceTh = smoothstep(0.56, 0.74, field + 0.10 * bubbles);
        float farAA = exp(-dist * 0.020);
        bubbleLace = 0.35 + 0.40 * laceTh + (0.25 * bubbles + 0.20 * laceFine) * farAA;
        float wcThresh = 1.0 - saturate(windW * 2.2);
        float wc = smoothstep(wcThresh - 0.16, wcThresh + 0.10, bubbleLace)
                 * smoothstep(0.004, 0.020, windW)
                 * saturate(0.45 + 0.55 * foamParam)
                 * smoothstep(0.004, 0.030, wdepth)
                 * (0.55 + 0.45 * saturate(breakSignal * 1.4));
        whiteCap = saturate(wc) / (1.0 + dist * 0.012);
    }

    // ---- water optics: shared physical shading with the beach thin-film sheet
    float3 L = u.sunDir.xyz;
    float3 sunRadFull = sunLightRadiance();
    float3 sunRad = sunRadFull;
    float ndl = saturate(dot(N, L));
    float sh = shadowFactor(wp + float3(0.0, 0.08, 0.0), ndl, shadowTex, sampClamp);
    float3 E_sky = skyIrradiance(skyTex, sampSky, L);
    float3 skyAmb = E_sky / PI;
    float sedTint = saturate(sed * 20.0);
    float2 velS = (simW > 0.5 && simH > 1e-3) ? clamp(float2(sw.g, sw.b) / max(simH, 1e-3), -3.0, 3.0) : float2(0.0, 0.0);

    // Foam coverage [0..1]: analytic wind/breaking whitecaps persist across the whole sea
    // surface; simulated foam F blends in over the swash domain weight (max avoids the band
    // of missing foam that a lerp-to-zero produced at the seaward domain edge).
    float simFoam = simFoamOpacity(simF) * simW;
    float foamCoverage = max(whiteCap, simFoam);
    foamCoverage *= smoothstep(0.004, 0.030, depthEff);
    float foam = foamCoverage;
    float foamRaw = max(breakSignal * bubbleLace, simFoam);

    // Substrate radiance seen through the water column + wave-focused caustics (Lambert 1/pi)
    float3 sandAlb = sandBaseColor(p, 1.0);
    float3 sandBed = sandAlb * (sunRad * max(L.y, 0.0) * sh + E_sky * 0.92) / PI;
    if (depthEff > 0.03 && depthEff < 1.3 && foamCoverage < 0.05) {
        float ca1 = worley2(p * float2(1.65, 2.05) + float2(0.16 * t, -0.10 * t), 591u);
        float ca2 = worley2(p * float2(2.75, 3.35) + float2(-0.12 * t, 0.18 * t), 592u);
        float caust = pow(saturate(1.0 - (ca1 + ca2) * 0.75), 3.0) * 2.2;
        float caustFade = exp(-depthEff * 2.2) * smoothstep(0.03, 0.15, depthEff);
        sandBed += sandAlb * sunRad * caust * caustFade * 0.45 * (0.35 + 0.65 * sh) / PI;
    }

    float3 col = shadeWaterSurface(p, wp, N, V, dist, depthEff, velS, foamCoverage, sedTint, t,
                                   sandBed, sunRad, skyAmb, L, sh, 1.0, uvS,
                                   skyTex, sampSky, reflTex, sampClamp);
    // simulated shallow-water sediment plume tint (resuspended sand from the solver)
    col = lerp(col, col * float3(0.95, 0.88, 0.76), sedTint * 0.25 * (1.0 - exp(-depthEff * 0.8)));

    // ---- camera underwater: exact dielectric Fresnel (Snell window + total internal
    // reflection) with the same water-column in-scatter radiance as terrain/rock fog and the
    // underwater sky background, fades to that radiance with distance -> seamless horizon.
    if (camUnder) {
        // Millimetre-scale capillary ripples riding the free surface break up the smooth
        // underside (Snell/TIR) contour into shimmering glass (two moving noise gradients).
        float2 cap1, cap2;
        noiseGrad2(p * float2(5.3, 6.7) + float2(0.42, -0.31) * t, 641u, cap1);
        noiseGrad2(p * float2(13.0, 11.5) + float2(-0.55, 0.47) * t, 642u, cap2);
        float2 capG = (cap1 * 0.60 + cap2 * 0.40) * (0.045 + 0.035 * saturate(simW));
        float3 Nuw = normalize(N + float3(-capG.x, 0.0, -capG.y));
        float3 I = normalize(wp - cam);
        float cosI = saturate(dot(I, Nuw));
        float Fu = fresnelDielectric(cosI, 1.333, 1.0);
        float3 skyAmbU = skyAmbientUp(skyTex, sampSky);
        float3 uwFog = waterBodyRadiance(I, sunRadFull, skyAmbU);
        float3 underCol;
        if (Fu < 0.995) {
            float eta = 1.333;
            float sinT2 = eta * eta * (1.0 - cosI * cosI);
            float cosT = sqrt(max(1.0 - sinT2, 0.0));
            float3 T = normalize(eta * I + (cosT - eta * cosI) * Nuw);
            float3 skyRaw = sampleSky(skyTex, sampSky, T) * 1.05;
            // At sunset the horizon sky is blue-free (pure yellow-orange); seen through the
            // Snell window it became saturated yellow/lime patches under ACES saturation.
            // Blend toward a pale blue-tinted luminance (water-scattered veil) so the window
            // keeps warm sunset light without clipping to pure yellow.
            float lumSky = dot(skyRaw, float3(0.2126, 0.7152, 0.0722));
            float3 skyT = lerp(skyRaw, float3(lumSky * 0.45, lumSky * 0.85, lumSky * 1.35), 0.55);
            float cosSun = saturate(dot(T, L));
            // Physical solar disc (~0.27 deg radius) + tight water-scattered aureole; the old
            // 6x / pow160 terms made saturated yellow-green patches under ACES at sunset.
            float angS = acos(cosSun);
            float disc = 1.0 - smoothstep(0.0036, 0.0050, angS);
            float halo = pow(cosSun, 600.0) * 0.10 + pow(cosSun, 80.0) * 0.02;
            float3 sunUw = sunRadFull * (disc * 1.8 + halo);
            // Desaturate the refracted solar glint toward white + a touch of water-column blue:
            // sunset sunRad is nearly blue-free, which ACES turned into pure yellow blobs.
            float lumS = dot(sunUw, float3(0.2126, 0.7152, 0.0722));
            sunUw = lerp(sunUw, float3(lumS * 0.55, lumS * 0.88, lumS * 1.25), 0.70)
                  + uwFog * float3(0.70, 0.90, 1.0) * (disc * 0.5 + halo);
            skyT += sunUw;
            underCol = skyT * (1.0 - Fu) + uwFog * Fu;
        } else {
            // total internal reflection: mirror of the underwater column / wave-focused light
            float3 R = reflect(I, Nuw);
            float3 uwR = waterBodyRadiance(R, sunRadFull, skyAmbU);
            underCol = uwR * 1.10;
            float cc = dot(uwCausticLight(wp.xz + float2(N.x, N.z) * 0.6, t), float3(0.33, 0.34, 0.33));
            underCol *= 0.82 + 0.40 * cc;
            // Wave-focused glow uses the blue-teal water-column radiance (not raw sunset sun
            // tint, which produced saturated yellow-green rim blobs under ACES).
            underCol += uwR * float3(0.60, 0.88, 1.0) * pow(saturate(dot(R, float3(-L.x, abs(L.y), -L.z))), 8.0) * 0.55;
        }
        if (foam > 0.001) {
            float3 foamU = float3(0.78, 0.84, 0.86) * (sunRadFull * 0.30 + skyAmbU * 1.6);
            underCol = lerp(underCol, foamU, foam * 0.65);
        }
        float dCam = length(wp - cam);
        float3 trU = exp(-WATER_SIGMA * dCam);
        underCol = underCol * trU + uwFog * (1.0 - trU);
        underCol += uwFog * float3(0.60, 0.88, 1.0) * pow(saturate(dot(I, N)), 28.0) * 0.35;
        return float4(underCol, 1.0);
    }

    float3 vdir = normalize(wp - cam);
    float3 hazeCol = sampleSky(skyTex, sampSky, normalize(float3(vdir.x, 0.012 + max(vdir.y, 0.0) * 0.45, vdir.z)));
    float fog = 1.0 - exp(-dist * 0.00040);
    col = lerp(col, hazeCol, fog * 0.92);
    col += sunRad * 0.02 * fog * pow(saturate(dot(vdir, L)), 8.0);

    // Handoff to the high-detail terrain sheet: ocean mesh fades in smoothly over the shallow
    // depth band; both layers use the same shadeWaterSurface optics and normals.
    float alpha = max(smoothstep(0.045, 0.30, depthEff), foam * 0.95);
    if (dbg > 2.5 && dbg < 4.5) {
        if (dbg < 3.5) return float4(saturate(foam), saturate(foamRaw), saturate(whiteCap), 1.0);
        return float4(saturate(wdepth / 3.0), saturate(wdepth / 10.0), 0.0, 1.0);
    }
    return float4(col, saturate(alpha));
}
