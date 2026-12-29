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
[[vk::binding(11, 0)]] Texture2D<float4> footprintTex; // canonical footprint deformation (RGBA8)
[[vk::binding(15, 0)]] Texture2D<float4> shoreTex;     // canonical shore state (RGBA32F)
[[vk::binding(25, 0)]] Texture2D<float4> foamTex;      // w3 population: Ft,Fr,Gb,Nb
[[vk::binding(26, 0)]] Texture2D<float4> foamAuxTex;   // w3 population aux: dx,dz,Ns,age
[[vk::binding(27, 0)]] Texture2D<float4> oceanFoamTex; // w3 reserved ocean foam field (placeholder)
[[vk::binding(13, 0)]] Texture2D<float4> cloudNoiseTex;
[[vk::binding(17, 0)]] Texture3D<float4> cloudShapeTex;
[[vk::binding(18, 0)]] SamplerState sampNoise;
#include "cloud_shadow.slang"

struct VSIn { [[vk::location(0)]] float2 xz : POSITION; };
struct VSOut {
    float4 pos : SV_Position;
    [[vk::location(0)]] float3 wp : TEXCOORD0;
    [[vk::location(1)]] float2 simSlope : TEXCOORD1;
};

// Continuous bilinear sample of the obstacle-baked swash bed (cell centres at integer texels).
// Eliminates the 0.25 m nearest-texel stair-step in the ocean vertex drape.
float swashBedAt(float2 p, out float2 slope, out float waterDepth) {
    slope = 0; waterDepth = 0;
    float2 g = (p - float2(SWASH_X0, SWASH_Z0)) / SWASH_CELL - 0.5;
    if (g.x < -0.5 || g.y < -0.5 || g.x > float(SWASH_NX) - 0.5 || g.y > float(SWASH_NZ) - 0.5) return -1000.0;
    float2 fl = floor(g);
    float2 t = saturate(g - fl);
    int2 i = int2(fl);
    int2 mx = int2(SWASH_NX - 1, SWASH_NZ - 1);
    int2 a = clamp(i, int2(0, 0), mx);
    int2 b = clamp(i + int2(1, 0), int2(0, 0), mx);
    int2 c = clamp(i + int2(0, 1), int2(0, 0), mx);
    int2 d = clamp(i + int2(1, 1), int2(0, 0), mx);
    float v00 = swashElevTex.Load(int3(a, 0));
    float v10 = swashElevTex.Load(int3(b, 0));
    float v01 = swashElevTex.Load(int3(c, 0));
    float v11 = swashElevTex.Load(int3(d, 0));
    // Differentiate eta on the solver grid. A dry neighbour is a bank or
    // obstacle, so it must not pull the surface up towards its own elevation.
    float4 h = float4(swashTex.Load(int3(a,0)).r, swashTex.Load(int3(b,0)).r,
                      swashTex.Load(int3(c,0)).r, swashTex.Load(int3(d,0)).r);
    float4 weights = float4(1-t.x,t.x,1-t.x,t.x) * float4(1-t.y,1-t.y,t.y,t.y);
    float4 wet = step(SWASH_DRY_EPS, h);
    float4 eta = float4(v00,v10,v01,v11) + h;
    float e = lerp(lerp(v00, v10, t.x), lerp(v01, v11, t.x), t.y);
    waterDepth = dot(h, weights);
    float total = dot(wet, weights);
    if (total > 1e-5 && total < 0.99999) e = dot(eta, weights*wet) / total - waterDepth;
    if (u.p12.z > 0.5) {
        float4 dz = float4(shoreTex.Load(int3(a,0)).g, shoreTex.Load(int3(b,0)).g,
                           shoreTex.Load(int3(c,0)).g, shoreTex.Load(int3(d,0)).g);
        e += dot(dz, weights);
        eta += dz;
        float inFp; float4 fp = footprintSample(footprintTex, p, inFp);
        if (inFp > 0.5) e += -0.026 * fp.r + 0.007 * fp.a;
    }
    float2 gx = (eta.yw - eta.xz) * wet.yw * wet.xz;
    float2 gz = (eta.zw - eta.xy) * wet.zw * wet.xy;
    slope = clamp(float2(lerp(gx.x,gx.y,t.y), lerp(gz.x,gz.y,t.x)) / SWASH_CELL, -0.5, 0.5);
    return e;
}

// Vertex-stage wave height with per-component band limiting: each spectral component is
// attenuated when the mesh cell or screen pixel can no longer resolve its wavelength, and short
// waves fade faster with camera distance. This removes far-field geometric aliasing / log-ring
// silhouette jitter while keeping the shared analytic oceanWaveHeight() API for fragment shading.
float oceanVertexHeight(float2 p, float t, float swell, float depth, float distCam) {
    float shoal = clamp(sqrt(2.1 / (max(depth, 0.03) + 0.50)), 0.55, 2.0);
    float fade = smoothstep(0.0, 0.55, depth) * smoothstep(-0.02, 0.22, depth);
    float scale = swell * shoal * fade;
    float dxOut = max(abs(p.x) - 140.0, 0.0);
    float dzOut = max(-72.0 - p.y, 0.0);
    float cellEst = max(1.0, max(0.070 * dxOut, 0.075 * dzOut) + 0.70);
    float pixVS = distCam * (2.0 * u.camRight.w / max(u.p0.y, 1.0));
    float h = 0.0;
    for (int j = 0; j < 6; j++) {
        float L = (j == 0) ? 27.0 : (j == 1) ? 17.5 : (j == 2) ? 11.0 : (j == 3) ? 7.3 : (j == 4) ? 4.8 : 3.1;
        float dx = (j == 0) ? 0.1800 : (j == 1) ? -0.3600 : (j == 2) ? 0.5000 : (j == 3) ? -0.6200 : (j == 4) ? 0.7200 : -0.8200;
        float dy = (j == 0) ? 0.9837 : (j == 1) ? 0.9330 : (j == 2) ? 0.8660 : (j == 3) ? 0.7846 : (j == 4) ? 0.6940 : 0.5724;
        float phi = (j == 0) ? 0.0 : (j == 1) ? 1.4 : (j == 2) ? 3.0 : (j == 3) ? 4.6 : (j == 4) ? 2.2 : 5.1;
        float Aj = (j == 0) ? 0.235 : (j == 1) ? 0.135 : (j == 2) ? 0.085 : (j == 3) ? 0.050 : (j == 4) ? 0.032 : 0.020;
        float k = TAU / L;
        float w = sqrt(gravAccel() * k);
        float ph = w * t - k * (dx * p.x + dy * (p.y - WAVE_Z0)) + phi;
        float s = sin(ph), c = cos(ph);
        float attMesh = exp(-pow(cellEst / (L * 0.38), 2.0));
        float attPix = exp(-pow(pixVS / (L * 0.46), 1.8));
        float attDist = exp(-max(distCam - 260.0, 0.0) * (0.00026 + 0.055 / L));
        float amp = Aj * scale * attMesh * attPix * attDist;
        if (j < 2) h += amp * s * (1.0 + 0.32 * c);
        else h += amp * s;
    }
    return h;
}

[shader("vertex")]
VSOut ocean_vs_main(VSIn i) {
    VSOut o;
    float2 p = i.xz;
    float bed = heightSample(heightTex, sampClamp, p);
    float tide = u.p1.z;
    float depth = tide - bed;
    float distCam = length(p - u.camPosTime.xz);
    float3 wp = float3(p.x, tide, p.y);
    float weight = 0, simSurf = tide;
    o.simSlope = 0;
    // Inside the swash simulation rect the solver owns the free surface at every depth; it is
    // forced by the same spectral wave components as the analytic far field at the seaward
    // boundary, so the two surfaces coincide seamlessly at the domain edge.
    float simRect = swashDomainWeight(p, 18.0);
    if (simRect > 0.0) {
        float simHv;
        float swBed = swashBedAt(p, o.simSlope, simHv);
        simSurf = swBed + simHv;
        // Only drapes onto the solver surface where there is actually water; dry rock/land
        // vertices keep the flat sea surface so no tall dry vertex stretches a triangle wall
        // across adjacent wet pixels (fragments on dry cells are discarded anyway).
        float wetW = smoothstep(0.0, 0.012, simHv);
        // Never drape the water mesh onto solid rock/land that rises above the sea: a wet
        // film cell on a raised rock obstacle would otherwise pull one ocean-grid vertex up
        // by metres and stretch giant triangle walls across the view.
        float submerged = 1.0 - smoothstep(tide - 0.04, tide + 0.10, swBed);
        wetW *= submerged;
        weight = simRect * wetW;
    }
    if (weight < 1.0 && depth > 0.0)
        wp.y += oceanVertexHeight(p, u.p1.x, u.p2.x, depth, distCam);
    wp.y = lerp(wp.y, simSurf, weight);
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
    // At grazing incidence the along-crest footprint stays narrow. Use the
    // geometric mean for isotropic detail rather than erasing entire rows.
    float pixFoot = dist * (2.0 * u.camRight.w / max(u.p0.y, 1.0)) * rsqrt(max(abs(V.y), 0.04));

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
    (void)simW;

    float bed = heightSample(heightTex, sampClamp, p);
    if (dbg > 9.5 && dbg < 14.5) return swashDebugView(dbg, sw, bd, inDom, bed, tide);
    // w3 population textures are sampled at world xz with manual .Load bilinear (no sampler).
    float foamInside;
    FoamSample foamSim = sampleFoamPopulation(foamTex, foamAuxTex, p, foamInside);
    // Dry cells inside the sim domain are terrain/wet sand (terrain shader owns the thin film).
    if (simW > 0.98 && simH <= SWASH_DRY_EPS) discard;

    float wdepth = tide - bed;
    float2 grad = float2(0.0, 0.0);
    float crest = 0.0;
    float foamBreak = 0.0;
    // Solved cells use their own slopes and foam. Evaluate the ten-band
    // analytic field only in open water and the boundary blend.
    if (simW < 1.0)
        oceanWaveField(p, t, wdepth, max(pixFoot, 0.0), grad, crest, foamBreak);

    // ---- capillary / chop detail normal, anti-aliased by pixel footprint on the water plane
    float detailFade = 1.0 / (1.0 + dist * 0.024);
    float noiseFade = 1.0 / (1.0 + dist * 0.026);
    float2 wind = u.p12.xy;
    float2 across = float2(wind.y, -wind.x);
    float2 windP = float2(dot(p, across), dot(p, wind));
    float2 drift = windP - float2(0, 0.20 * u.p1.w * t);
    // Spatial variations in local wind bend the short wave fronts.
    float2 waveP = windP + float2(vnoise2(drift*0.38, 553u)-0.5, vnoise2(drift*0.46, 554u)-0.5);
    float2 dg = float2(0.0, 0.0);
    {
        float L; float A; float k; float w; float2 d; float ph; float aa;
        // Skip components whose pixel footprint anti-aliasing has faded them out (far ocean).
        L = 2.35; if (pixFoot < L * 4.5) { A = 0.042; k = TAU / L; w = sqrt(gravAccel() * k); d = normalize(float2(0.55, 1.0));
            aa = exp(-pow(pixFoot / L, 1.6) * 1.2); ph = k * dot(d, waveP) - w * t + 0.4; dg += A * aa * k * d * cos(ph); }
        L = 1.37; if (pixFoot < L * 4.5) { A = 0.026; k = TAU / L; w = sqrt(gravAccel() * k); d = normalize(float2(-0.7, 1.0));
            aa = exp(-pow(pixFoot / L, 1.6) * 1.2); ph = k * dot(d, waveP) - w * t + 2.1; dg += A * aa * k * d * cos(ph); }
        L = 0.82; if (pixFoot < L * 4.5) { A = 0.0150; k = TAU / L; w = sqrt(gravAccel() * k); d = normalize(float2(0.25, 1.0));
            aa = exp(-pow(pixFoot / L, 1.6) * 1.2); ph = k * dot(d, waveP) - w * t + 1.3; dg += A * aa * k * d * cos(ph); }
        L = 0.47; if (pixFoot < L * 4.5) { A = 0.0072; k = TAU / L; w = sqrt(gravAccel() * k); d = normalize(float2(-0.35, 1.0));
            aa = exp(-pow(pixFoot / L, 1.6) * 1.2); ph = k * dot(d, waveP) - w * t + 4.0; dg += A * aa * k * d * cos(ph); }
        L = 0.27; if (pixFoot < L * 4.5) { A = 0.0034; k = TAU / L; w = sqrt(gravAccel() * k); d = normalize(float2(0.8, 0.6));
            aa = exp(-pow(pixFoot / L, 1.6) * 1.2); ph = k * dot(d, waveP) - w * t + 0.9; dg += A * aa * k * d * cos(ph); }
        L = 0.16; if (pixFoot < L * 4.5) { A = 0.0019; k = TAU / L; w = sqrt(gravAccel() * k); d = normalize(float2(-0.62, 0.78));
            aa = exp(-pow(pixFoot / L, 1.6) * 1.2); ph = k * dot(d, waveP) - w * t + 2.7; dg += A * aa * k * d * cos(ph); }
        L = 0.095; if (pixFoot < L * 4.5) { A = 0.0011; k = TAU / L; w = sqrt(gravAccel() * k); d = normalize(float2(0.34, -0.94));
            aa = exp(-pow(pixFoot / L, 1.6) * 1.2); ph = k * dot(d, waveP) - w * t + 5.2; dg += A * aa * k * d * cos(ph); }
        L = 0.055; if (pixFoot < L * 4.5) { A = 0.00065; k = TAU / L; w = sqrt(gravAccel() * k); d = normalize(float2(0.92, 0.39));
            aa = exp(-pow(pixFoot / L, 1.6) * 1.2); ph = k * dot(d, waveP) - w * t + 1.4; dg += A * aa * k * d * cos(ph); }
        // Oblique / cross-shore wind-sea components (different headings & speeds): real sea
        // surfaces have a 2D directional spread, breaking coherent shore-parallel stripe crests.
        L = 5.8; if (pixFoot < L * 4.5) { A = 0.058; k = TAU / L; w = sqrt(gravAccel() * k) * 1.06; d = normalize(float2(0.88, 0.28));
            aa = exp(-pow(pixFoot / L, 1.6) * 1.2); ph = k * dot(d, waveP) - w * t + 2.9; dg += A * aa * k * d * cos(ph); }
        L = 3.4; if (pixFoot < L * 4.5) { A = 0.036; k = TAU / L; w = sqrt(gravAccel() * k) * 0.95; d = normalize(float2(-0.92, 0.36));
            aa = exp(-pow(pixFoot / L, 1.6) * 1.2); ph = k * dot(d, waveP) - w * t + 0.7; dg += A * aa * k * d * cos(ph); }
        L = 1.25; if (pixFoot < L * 4.5) { A = 0.012; k = TAU / L; w = sqrt(gravAccel() * k); d = normalize(float2(0.22, -0.97));
            aa = exp(-pow(pixFoot / L, 1.6) * 1.2); ph = k * dot(d, waveP) - w * t + 3.6; dg += A * aa * k * d * cos(ph); }
        L = 0.68; if (pixFoot < L * 4.5) { A = 0.0052; k = TAU / L; w = sqrt(gravAccel() * k); d = normalize(float2(-0.96, -0.27));
            aa = exp(-pow(pixFoot / L, 1.6) * 1.2); ph = k * dot(d, waveP) - w * t + 5.0; dg += A * aa * k * d * cos(ph); }
    }
    {
        // Multi-scale non-periodic wind chop (cross directions + slow advection): breaks up the
        // coherent spectral swell into irregular facets instead of parallel stripes.
        float2 q1 = windP * float2(1.25, 1.9) + float2(0.35, -0.55) * t + float2(1.7, 3.1);
        float2 q2 = windP * float2(3.1, 4.4) + float2(-0.5, -1.1) * t + float2(4.2, 0.8);
        float2 q3 = windP * float2(0.58, 0.74) + float2(0.18, 0.29) * t + float2(7.3, 1.4);
        float2 q4 = windP * float2(6.2, 5.1) + float2(1.3, -0.8) * t + float2(2.1, 6.6);
        float2 q5 = windP * float2(11.0, 8.5) + float2(-1.7, 2.2) * t + float2(0.6, 4.9);
        float aa1 = noiseAA(pixFoot, 1.4);
        float aa2 = noiseAA(pixFoot, 3.4);
        float aa3 = noiseAA(pixFoot, 0.7);
        float aa4 = noiseAA(pixFoot, 6.5);
        float aa5 = noiseAA(pixFoot, 10.5);
        float2 g1 = float2(0.0, 0.0); if (aa1 > 0.02) noiseGrad2(q1, 551u, g1);
        float2 g2 = float2(0.0, 0.0); if (aa2 > 0.02) noiseGrad2(q2, 552u, g2);
        float2 g3 = float2(0.0, 0.0); if (aa3 > 0.02) noiseGrad2(q3, 553u, g3);
        float2 g4 = float2(0.0, 0.0); if (aa4 > 0.02) noiseGrad2(q4, 554u, g4);
        float2 g5 = float2(0.0, 0.0); if (aa5 > 0.02) noiseGrad2(q5, 555u, g5);
        // wind patchiness: gust envelopes modulate chop energy spatially
        float gust = 0.72 + 0.56 * fbm2(p * 0.055 + float2(0.13, -0.07) * t, 2, 556u);
        dg += (g3 * 0.160 * aa3 + g1 * 0.175 * aa1 + g2 * 0.125 * aa2
             + g4 * 0.078 * aa4 + g5 * 0.042 * aa5) * noiseFade * gust * (0.55 + 0.50 * swell);
    }

    float2 hg = i.simSlope * (1.0 - smoothstep(0.25, 3.0, pixFoot));
    if (simW > 0.001 && pixFoot < 0.24 && simH > 0.001)
        hg += flowRipples(p, clamp(sw.gb / simH, -3.0, 3.0), t, simH, pixFoot);
    float depthEff = lerp(wdepth, simH, simW);
    // ascending edges (portable smoothstep): 1 in shallow water, 0 in deep
    float shallowMix = 1.0 - smoothstep(0.25, 2.5, depthEff);
    // blend analytic swell slope (already shoal-scaled) with simulated free-surface slope
    float chop = u.p2.y * sqrt(saturate(u.p1.w / 8.0)) * smoothstep(0.015, 0.36, depthEff);
    dg = (dg.x * across + dg.y * wind) * chop * (1.0 + 0.18 * shallowMix) + lerp(grad, hg, simW);
    float3 N = normalize(float3(-dg.x, 1.0, -dg.y));
    float3 Nflat = float3(0.0, 1.0, 0.0);

    // ---- foam: population optics blended across the 18 m sim-domain band, or legacy lattice
    float popOn = u.p7.w;
    float slopeMag = length(grad);
    float steepBreak = smoothstep(0.055, 0.22, slopeMag) * smoothstep(0.015, 0.25, wdepth);
    float breakSignal = saturate(max(steepBreak, foamBreak));
    float bubbleLace = 0.0;
    float whiteCap = 0.0;
    float foamRaw = 0.0;
    FoamSample foamBlend = zeroFoamSample();
    if (popOn > 0.5) {
        // far-field analytic population whitecaps (wind U10 + current swell field)
        // TODO(w1): drive from WaveUB/JONSWAP comps once w1 lands in this branch.
        float whiteCapFar = 0.0;
        float depthGate = smoothstep(0.004, 0.030, depthEff);
        FoamSample foamFar = zeroFoamSample();
        if (simW < 0.999) {
            foamFar = oceanWhitecapSample(p, t, swell, foamParam, breakSignal,
                                          u.p1.w, depthGate, whiteCapFar, pixFoot);
            foamDerive(foamFar);
        }
        // Prefer the simulated foam when it exists; otherwise allow analytic breaking-crest
        // foam from the same WaveUB field to show through inside the sim band as well.
        float foamSimStrength = saturate((foamSim.Ft + foamSim.Fr) / 0.0012);
        float wSimFoam = simW * saturate(0.40 + 0.60 * foamSimStrength);
        foamBlend = blendFoamSamples(foamFar, foamSim, wSimFoam);
        whiteCap = whiteCapFar * (1.0 - simW);
        foamRaw = saturate((foamBlend.Ft + foamBlend.Fr) / 0.015);
    } else if (simW < 0.98) {
        float2 fq = float2(p.x * 0.50, p.y * 0.72 - t * 0.62);
        float n1 = fbm2(fq, 3, 561u);
        float n2 = fbm2(p * 2.1 + float2(0.35 * t, -0.85 * t), 2, 562u);
        float n3 = fbm2(float2(p.x * 1.6, p.y * 2.2 - t * 1.0), 2, 563u);
        float cells = worley2(float2(p.x * 1.15, p.y * 1.65 - t * 0.9), 571u);
        float bubbles = smoothstep(0.12, 0.55, cells);
        float laceFine = smoothstep(0.30, 0.62, fbm2(float2(p.x * 3.7, p.y * 4.3 - t * 1.3), 2, 564u));
        float field = n1 * 0.45 + n2 * 0.35 + n3 * 0.20;
        float laceTh = smoothstep(0.56, 0.74, field + 0.10 * bubbles);
        bubbleLace = 0.35 + 0.40 * laceTh + 0.25 * bubbles + 0.20 * laceFine;
        whiteCap = smoothstep(0.34, 0.82, breakSignal * (0.50 + 0.58 * foamParam) * bubbleLace);
        whiteCap *= smoothstep(0.004, 0.030, wdepth);
        whiteCap *= 1.0 - swashDomainWeight(p, 14.0);
        foamRaw = breakSignal * bubbleLace;
    }

    // ---- water optics: shared physical shading with the beach thin-film sheet
    float3 L = u.sunDir.xyz;
    float3 sunRadFull = sunLightRadiance();
    float3 sunRad = sunRadFull;
    float ndl = saturate(dot(N, L));
    float sh = shadowFactor(wp, ndl, shadowTex) * cloudShadowTrans(wp, L);
    float3 E_sky = skyIrradiance(skyTex, sampSky, L);
    float3 skyAmb = E_sky / PI;
    float sedTint = saturate(sed * 20.0);
    float2 velS = (simW > 0.5 && simH > 1e-3) ? clamp(float2(sw.g, sw.b) / max(simH, 1e-3), -3.0, 3.0) : float2(0.0, 0.0);

    // Foam coverage [0..1]: population coverage from sampled layered state (sim + far blend)
    // or legacy simF gate when swash.foam.population=0.
    // Hybrid foam: physics comes from the new engine population state (legacyF in swashTex.a
    // derived from Ft/Fr by the solver), while the look uses the restored procedural bubble-lace
    // shading (never the archived population slab experiment).
    float simCoverage = simFoamOpacity(simF);
    float foamCoverage = lerp(whiteCap, simCoverage, simW);
    foamCoverage *= smoothstep(0.004, 0.030, depthEff);
    float foam = foamCoverage;
    foamRaw = lerp(breakSignal * bubbleLace, simCoverage, simW);
    if (dbg > 24.5 && dbg < 27.5) {
        return foamDebugView(dbg, foamBlend.Ft, foamBlend.Fr, foamBlend.Gb, foamBlend.age, foamBlend.dx, foamBlend.dz, foamBlend.a_s, foamBlend.a_b, depthEff, V.y);
    }

    // Substrate radiance seen through the water column + wave-focused caustics (Lambert 1/pi)
    float3 sandAlb = sandBaseColor(p, 1.0);
    // granular subaqueous bed: resolved mineral speckle / coarse grains seen through the column
    {
        float sandFade = exp(-pixFoot * pixFoot * 55.0 * 55.0 * 2.2);
        float gy = vnoise2(p * 68.0 + float2(3.3, 8.6), 446u);
        float gx = vnoise2(p * 29.0 + float2(7.1, 2.4), 447u);
        float gz = vnoise2(p * 120.0 + float2(1.9, 5.2), 448u);
        sandAlb *= 1.0 + (gy - 0.5) * 0.42 * sandFade + (gx - 0.5) * 0.30 + (gz - 0.5) * 0.30 * sandFade;
        float darkG = smoothstep(0.66, 0.85, gx) * 0.24 + smoothstep(0.72, 0.88, gy) * 0.26 * sandFade;
        sandAlb *= 1.0 - darkG;
        float shellG = smoothstep(0.80, 0.93, gx) * 0.20 + smoothstep(0.84, 0.95, gz) * 0.30 * sandFade;
        sandAlb = lerp(sandAlb, float3(0.76, 0.73, 0.66), shellG * 0.55);
    }
    float3 sandBed = sandAlb * (sunRad * max(L.y, 0.0) * sh + E_sky * 0.92) / PI;
    if (depthEff > 0.03 && depthEff < 1.3 && foamCoverage < 0.05) {
        // Winding ridged caustic network (lines, not isolated dots) with footprint AA so it
        // stays a coherent underwater light pattern at aerial/grazing views.
        float pixCaust = dist * (2.0 * u.camRight.w / max(u.p0.y, 1.0)) / max(abs(V.y), 0.12);
        float cf1 = fbm2(p * float2(1.15, 1.35) + float2(0.11 * t, -0.08 * t), 3, 591u);
        float cf2 = fbm2(p * float2(2.30, 2.60) + float2(-0.09 * t, 0.12 * t), 2, 592u);
        float ridge = abs(cf1 * 1.55 + cf2 * 0.60 - 1.05);
        float caust = pow(saturate(1.0 - ridge), 3.0) * 2.0 * noiseAA(pixCaust, 1.3);
        float caustFade = exp(-depthEff * 2.2) * smoothstep(0.03, 0.15, depthEff);
        sandBed += sandAlb * sunRad * caust * caustFade * 0.45 * (0.35 + 0.65 * sh) / PI;
    }

    float2 foamBubbles = float2(foamBlend.Gb, foamBlend.a_b);
    float3 col = shadeWaterSurfaceCore(p, wp, N, V, dist, depthEff, velS, foamCoverage, sedTint, t,
                                       sandBed, sunRad, skyAmb, L, sh, 1.0, uvS,
                                       skyTex, sampSky, reflTex, sampClamp,
                                       foamBlend, foamBubbles, 0.0, pixFoot);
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
            underCol = lerp(underCol, foamU, saturate(foam * 0.65));
        }
        float dCam = length(wp - cam);
        float3 trU = exp(-WATER_SIGMA * dCam);
        underCol = underCol * trU + uwFog * (1.0 - trU);
        underCol += uwFog * float3(0.60, 0.88, 1.0) * pow(saturate(dot(I, N)), 28.0) * 0.35;
        return float4(underCol, 1.0);
    }

    float3 vdir = normalize(wp - cam);
    float3 hazeCol = hazeColor(skyTex, sampSky, vdir);
    float fog = hazeFadeFactor(dist);
    col = lerp(col, hazeCol, fog);
    col += sunRad * 0.02 * fog * pow(saturate(dot(vdir, L)), 8.0);

    // Handoff to the high-detail terrain sheet: ocean mesh fades in smoothly over a wider
    // continuous depth band driven by the bilinear bed (softens the waterline seam beyond the
    // polygon resolution); both layers use the same shadeWaterSurface optics and normals.
    float alpha = max(smoothstep(0.02, 0.34, depthEff), foam * 0.95);
    if (dbg > 2.5 && dbg < 4.5) {
        if (dbg < 3.5) return float4(saturate(foam), saturate(foamRaw), saturate(whiteCap), 1.0);
        return float4(saturate(wdepth / 3.0), saturate(wdepth / 10.0), 0.0, 1.0);
    }
    return float4(col, saturate(alpha));
}
