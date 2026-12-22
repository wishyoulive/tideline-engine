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

struct VSIn { [[vk::location(0)]] float2 xz : POSITION; };
struct VSOut {
    float4 pos : SV_Position;
    [[vk::location(0)]] float3 wp : TEXCOORD0;
};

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
    float geoFade = exp(-distCam * 0.0012);
    float3 wp = float3(p.x, tide + h * geoFade, p.y);
    // Inside the swash simulation rect the solver owns the shallow/near-shore water surface
    // (surface elevation bed + h) and the thin landward sheet; deep water hands off to the
    // analytic swell with a smooth depth-weighted blend (SWASH_SIM_D0..D1), so there is no step
    // at the swash-domain boundary (which sits in ~7 m deep water) or at the waterline.
    float simRect = swashDomainWeight(p, 3.0);
    if (simRect > 0.0) {
        float inr;
        float4 sw = swashSample(swashTex, p, inr);
        float simHv = max(sw.r, 0.0);
        float useSim = simRect * (1.0 - smoothstep(SWASH_SIM_D0, SWASH_SIM_D1, simHv));
        float simSurf = bed + simHv;
        wp.y = lerp(wp.y, simSurf, useSim);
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
    float camSurf = waterSurfaceElevation(cam.xz, t, tide, u.p2.x, heightTex, sampClamp, swashTex);
    bool camUnder = (u.camFwd.w < 0.5) && (cam.y < camSurf - 0.003);
    (void)toCam;
    float dist = length(toCam);
    float3 V = toCam / max(dist, 1e-4);
    float2 uvS = i.pos.xy * u.p0.zw;

    // ---------------- simulation state inside the swash domain
    float inDom;
    float4 sw = swashSample(swashTex, p, inDom);
    float4 bd = swashSample(bedTex, p, inDom);
    float simRect = swashDomainWeight(p, 3.0);
    float simH = inDom > 0.5 ? max(sw.r, 0.0) : 0.0;
    float simF = inDom > 0.5 ? max(sw.a, 0.0) : 0.0;
    float sed = inDom > 0.5 ? max(bd.g, 0.0) : 0.0;
    // shallow/near-shore weight: 1 where sim depth < D0, 0 where > D1 (analytic swell)
    float simW = simRect * (1.0 - smoothstep(SWASH_SIM_D0, SWASH_SIM_D1, simH));

    float bed = heightSample(heightTex, sampClamp, p);
    if (dbg > 9.5 && dbg < 14.5) return swashDebugView(dbg, sw, bd, inDom, bed, tide);
    // Dry cells inside the sim domain are terrain/wet sand (terrain shader owns the thin film).
    if (simRect > 0.98 && simH <= SWASH_DRY_EPS) discard;

    float wdepth = tide - bed;
    float2 grad; float crest; float foamBreak;
    float wh = oceanWaveHeight(p, t, swell, wdepth, heightTex, sampClamp, grad, crest, foamBreak);

    // ---- capillary / chop detail normal (fades with distance)
    float detailFade = 1.0 / (1.0 + dist * 0.024);
    float noiseFade = 1.0 / (1.0 + dist * 0.065);
    float2 dg = float2(0.0, 0.0);
    {
        float L; float A; float k; float w; float2 d; float ph;
        L = 2.35; A = 0.034; k = TAU / L; w = sqrt(GRAV * k); d = normalize(float2(0.55, 1.0));
        ph = k * dot(d, p) - w * t + 0.4; A *= detailFade; dg += A * k * d * cos(ph);
        L = 1.37; A = 0.020; k = TAU / L; w = sqrt(GRAV * k); d = normalize(float2(-0.7, 1.0));
        ph = k * dot(d, p) - w * t + 2.1; A *= detailFade; dg += A * k * d * cos(ph);
        L = 0.82; A = 0.012; k = TAU / L; w = sqrt(GRAV * k); d = normalize(float2(0.25, 1.0));
        ph = k * dot(d, p) - w * t + 1.3; A *= detailFade; dg += A * k * d * cos(ph);
        L = 0.47; A = 0.0065; k = TAU / L; w = sqrt(GRAV * k); d = normalize(float2(-0.35, 1.0));
        ph = k * dot(d, p) - w * t + 4.0; A *= detailFade; dg += A * k * d * cos(ph);
        L = 0.27; A = 0.0032; k = TAU / L; w = sqrt(GRAV * k); d = normalize(float2(0.8, 0.6));
        ph = k * dot(d, p) - w * t + 0.9; A *= detailFade; dg += A * k * d * cos(ph);
    }
    {
        float2 q1 = p * float2(1.25, 1.9) + float2(0.35, -0.55) * t;
        float2 q2 = p * float2(3.1, 4.4) + float2(-0.5, -1.1) * t;
        float2 g1; noiseGrad2(q1, 551u, g1);
        float2 g2; noiseGrad2(q2, 552u, g2);
        dg += (g1 * 0.070 + g2 * 0.040) * noiseFade * (0.6 + 0.5 * swell);
    }

    // ---- surface slope: analytic swell outside the domain, simulated free surface inside.
    // Inside the sim the free surface is eta = bed + h, so its gradient is grad(bed)+grad(h)
    // (at rest grad(h) = -grad(bed) and the water normal goes flat, not bed-parallel).
    float2 hg = float2(0.0, 0.0);
    float2 hgSurf = float2(0.0, 0.0);
    if (simW > 0.001) {
        float2 bedGrad = heightGrad(heightTex, sampClamp, p);
        hg = clamp(bedGrad + swashHeightGrad(swashTex, p, 0.5), -0.5, 0.5);
        hgSurf = hg;
        float2 velS = simH > 1e-3 ? clamp(float2(sw.g, sw.b) / simH, -3.0, 3.0) : float2(0.0, 0.0);
        float2 w1; noiseGrad2(p * 3.1 + velS * t * 1.4, 611u, w1);
        float2 w2; noiseGrad2(p * 7.3 - velS * t * 1.9 + float2(2.7, 1.3), 612u, w2);
        hg += (w1 * 0.6 + w2 * 0.4) * (0.018 + 0.045 * saturate(length(velS) / 2.0)) * saturate(simH / 0.05);
    }
    float depthEff = lerp(wdepth, simH, simW);
    // ascending edges (portable smoothstep): 1 in shallow water, 0 in deep
    float shallowMix = 1.0 - smoothstep(0.25, 2.5, depthEff);
    // blend analytic swell slope (already shoal-scaled) with simulated free-surface slope
    dg = dg * (1.0 + 0.35 * shallowMix) + lerp(grad * 0.55, hg, simW);
    float3 N = normalize(float3(-dg.x, 1.0, -dg.y));
    float3 Nflat = float3(0.0, 1.0, 0.0);

    // ---- foam: analytic far-field whitecaps from wave steepness / depth-limited breaking
    // (physics-based; no painted shoreline band) blended with simulated foam F inside the domain
    float2 fq = float2(p.x * 0.50, p.y * 0.72 - t * 0.62);
    float n1 = fbm2(fq, 4, 561u);
    float n2 = fbm2(p * 2.1 + float2(0.35 * t, -0.85 * t), 3, 562u);
    float n3 = fbm2(float2(p.x * 1.6, p.y * 2.2 - t * 1.0), 3, 563u);
    float cells = worley2(float2(p.x * 1.15, p.y * 1.65 - t * 0.9), 571u);
    float bubbles = smoothstep(0.12, 0.55, cells);
    float laceFine = smoothstep(0.30, 0.62, fbm2(float2(p.x * 3.7, p.y * 4.3 - t * 1.3), 2, 564u));
    float field = n1 * 0.45 + n2 * 0.35 + n3 * 0.20;
    float laceTh = smoothstep(0.56, 0.74, field + 0.10 * bubbles);
    float streakTh = smoothstep(0.60, 0.80, n1 * 0.55 + n2 * 0.30 + n3 * 0.15);
    // Breaking criterion: surface steepness |grad eta| grows in shoaling water and on steep
    // wind-sea; oceanWaveHeight returns the depth-limited shoaling breaker fractional coverage.
    // Steepness S = |grad eta| (surface slope, shoaling already inside grad); same definition
    // as common.slang oceanWaveHeight foamBreak. Depth gate written ascending.
    float slopeMag = length(grad);
    float steepBreak = smoothstep(0.055, 0.22, slopeMag) * smoothstep(0.015, 0.25, wdepth);
    float breakSignal = saturate(max(steepBreak, foamBreak));
    float bubbleLace = 0.35 + 0.40 * laceTh + 0.25 * bubbles + 0.20 * laceFine;
    float whiteCap = smoothstep(0.34, 0.82, breakSignal * (0.50 + 0.58 * foamParam) * bubbleLace);
    whiteCap *= smoothstep(0.004, 0.030, wdepth);
    // Simulated foam: placement/amount from state.a concentration F, bubbles modulate brightness only.
    float simFoam = simFoamOpacity(simF) * (0.70 + 0.30 * (0.5 * laceTh + 0.5 * bubbles));
    float foam = lerp(whiteCap, simFoam, simW);
    foam *= smoothstep(0.004, 0.030, depthEff);
    float foamRaw = lerp(breakSignal * bubbleLace, simFoam, simW);

    // ---- water optics (shared absorption with the terrain sheet)
    float3 L = u.sunDir.xyz;
    float3 sunRad = u.sunColor.rgb * u.sunDir.w * 0.62;
    float ndl = saturate(dot(N, L));
    float sh = shadowFactor(wp + float3(0.0, 0.08, 0.0), ndl, shadowTex, sampClamp);
    float cosT = saturate(dot(N, V));
    float F = FresnelSchlick(cosT, 0.02);
    float reflDistort = (0.030 + 0.085 * (1.0 - cosT)) / (1.0 + depthEff * 0.3);
    float2 rUV = clamp(uvS + float2(N.x, -N.z) * reflDistort * 1.8, float2(0.002, 0.002), float2(0.998, 0.998));
    float3 reflPlanar = reflTex.SampleLevel(sampClamp, rUV, 0.0).rgb;
    float3 Nrefl = normalize(N + float3(0.0, 0.24 + 0.55 * (1.0 - detailFade), 0.0));
    float3 reflSky = sampleSky(skyTex, sampSky, reflect(-V, Nrefl));
    float planarUse = smoothstep(0.0, 0.12, cosT) * (1.0 - 0.30 * (1.0 - detailFade) * (1.0 - cosT));
    float3 reflCol = lerp(reflSky, reflPlanar, planarUse * 0.42);

    float3 skyUp = sampleSky(skyTex, sampSky, float3(0.0, 1.0, 0.0));
    float3 skyHor = sampleSky(skyTex, sampSky, normalize(float3(L.x, 0.06, L.z)));
    float3 skyAmb = skyUp * 0.42 + skyHor * 0.22;
    float3 sandBed = sandBaseColor(p, 1.0) * (sunRad * (0.45 + 0.55 * max(L.y, 0.0)) * (0.5 + 0.5 * sh) + skyAmb * 1.1);
    float ca1 = worley2(p * float2(0.75, 1.0) + float2(0.12 * t, -0.08 * t), 591u);
    float ca2 = worley2(p * float2(1.35, 1.8) + float2(-0.09 * t, 0.14 * t), 592u);
    float caust = pow(saturate(1.0 - (ca1 + ca2) * 0.72), 3.0) * 3.2;
    float caustFade = exp(-depthEff * 0.95) * smoothstep(0.02, 0.25, depthEff) * (1.0 - foam);
    sandBed += sunRad * caust * caustFade * 0.5 * (0.35 + 0.65 * sh);
    float depthPath = depthEff / max(dot(V, Nflat), 0.25);
    float3 sigma = WATER_SIGMA * (0.78 + 0.28 * foamParam);
    float3 trans = exp(-sigma * depthPath);
    float3 scatterCol = lerp(float3(0.045, 0.17, 0.21), float3(0.018, 0.085, 0.13), saturate(depthEff / 6.0));
    scatterCol *= (skyAmb * 2.0 + sunRad * 0.45);
    float sedTint = saturate(sed * 20.0);
    scatterCol = lerp(scatterCol, float3(0.20, 0.14, 0.08) * (skyAmb * 1.4 + sunRad * 0.6), sedTint * 0.40);
    float3 underwater = sandBed * trans + scatterCol * (1.0 - trans);
    // translucent backlit wave crests (analytic swell only; simulated crests use surface slope)
    float2 crestSlope = lerp(grad, hg, simW);
    float crestGlow = saturate(length(crestSlope) * 2.2) * smoothstep(0.05, 0.6, lerp(wh, simH, simW)) * smoothstep(0.05, 0.7, depthEff);
    underwater += sunRad * float3(0.04, 0.20, 0.15) * crestGlow * (0.4 + 0.6 * sh) * 0.55;

    float3 col = lerp(underwater, reflCol, saturate(F) * (0.88 + 0.10 * planarUse));
    float rough = clamp(roughParam * (0.72 + 0.28 * detailFade) + 0.06 * (1.0 - detailFade), 0.03, 0.5);
    float spec = ggxSpec(N, L, V, rough);
    col += sunRad * spec * ndl * sh * (1.0 - foam * 0.9);
    float3 H = normalize(L + V);
    float broad = pow(saturate(dot(N, H)), 42.0) * (0.25 + 0.35 * detailFade);
    col += sunRad * broad * ndl * sh * 0.35 * (1.0 - foam);
    float glintNoise = hash21(p * 37.0 + float2(floor(V.x * 3.0) * 0.13, floor(V.z * 3.0) * 0.17) + float2(t * 0.7, -t * 0.5), 601u);
    float glint = pow(saturate(dot(N, H)), 160.0) * pow(glintNoise, 3.0) * 3.2;
    col += sunRad * glint * detailFade * detailFade * (1.0 - foam);

    if (foam > 0.001) {
        float3 foamCol = float3(0.88, 0.92, 0.95) * (sunRad * (0.42 + 0.58 * ndl) * lerp(0.5, 1.0, sh) + skyAmb * 1.25);
        foamCol += sunRad * pow(bubbles, 4.0) * 0.14 * ndl;
        foamCol *= 0.92 + 0.12 * bubbles;
        foamCol = lerp(foamCol, foamCol * float3(0.92, 0.84, 0.72), sedTint * 0.35);
        col = lerp(col, foamCol, foam);
    }

    // ---- camera underwater: shade the water surface from below (Snell window + total internal reflection)
    if (camUnder) {
        float3 I = normalize(wp - cam);
        float cosI = saturate(dot(I, N));
        float eta = 1.333;
        float sin2 = eta * eta * (1.0 - cosI * cosI);
        float3 skyAmbU = sampleSky(skyTex, sampSky, float3(0.0, 1.0, 0.0));
        float3 uwFog = underwaterAmbient(I, sunRad, skyAmbU * 0.5);
        float3 underCol;
        if (sin2 < 1.0) {
            float cosT = sqrt(1.0 - sin2);
            float3 T = normalize(eta * I + (cosT - eta * cosI) * N);
            float3 skyT = sampleSky(skyTex, sampSky, T);
            float cosSun = saturate(dot(T, L));
            float disc = smoothstep(0.9988, 0.9997, cosSun);
            skyT += sunRad * (disc * 16.0 + pow(cosSun, 140.0) * 0.9) * 0.7;
            float Fu = FresnelSchlick(cosI, 0.02);
            underCol = skyT * (1.0 - Fu) + uwFog * Fu;
        } else {
            // total internal reflection: mirror of the underwater column / caustic glow
            float3 R = reflect(I, N);
            underCol = underwaterAmbient(R, sunRad, skyAmbU * 0.5) * 1.35;
            underCol += sunRad * float3(0.05, 0.15, 0.14) * pow(saturate(dot(R, -L)), 10.0) * 0.6;
            float cc = dot(uwCausticLight(wp.xz + float2(N.x, N.z) * 0.6, t), float3(0.33, 0.34, 0.33));
            underCol *= 0.85 + 0.35 * cc;
        }
        if (foam > 0.001) {
            float3 foamU = float3(0.52, 0.66, 0.67) * (sunRad * 0.20 + skyAmbU * 0.85);
            underCol = lerp(underCol, foamU, foam * 0.70);
        }
        float dCam = length(wp - cam);
        float3 trU = exp(-UW_SIGMA * dCam);
        underCol = underCol * trU + uwFog * (1.0 - trU);
        // rippled crest glints where the refracted cone points toward the sun
        underCol += sunRad * float3(0.10, 0.22, 0.20) * pow(saturate(dot(I, N)), 28.0) * 0.12;
        return float4(underCol, 1.0);
    }

    float3 vdir = normalize(wp - cam);
    float3 hazeCol = sampleSky(skyTex, sampSky, normalize(float3(vdir.x, 0.012 + max(vdir.y, 0.0) * 0.45, vdir.z)));
    float fog = 1.0 - exp(-dist * 0.00040);
    col = lerp(col, hazeCol, fog * 0.92);
    col += sunRad * 0.02 * fog * pow(saturate(dot(vdir, L)), 8.0);

    float alpha = max(smoothstep(0.004, 0.055, depthEff), foam * 0.96);
    alpha = max(alpha, smoothstep(0.06, 0.35, F) * smoothstep(0.002, 0.03, depthEff));
    if (dbg > 2.5 && dbg < 4.5) {
        if (dbg < 3.5) return float4(saturate(foam), saturate(foamRaw), saturate(whiteCap), 1.0);
        return float4(saturate(wdepth / 3.0), saturate(wdepth / 10.0), 0.0, 1.0);
    }
    return float4(col, saturate(alpha));
}
