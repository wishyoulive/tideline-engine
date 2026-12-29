// Multi-phase rock aggregate shading: per-boulder lithology / strata / log-normal clasts /
// mineral table / matrix-cement-pores / geometry-consistent joint planes / cavity AO /
// canonical capillary wet band (shoreTex.r) / underwater spectral absorption + caustics.
// Vertex layout 48 B: pos, nrm, localQ (normalized boulder frame), ao, rockId, fresh flags.
#include "common.slang"
#include "rock_salt.slangh"

[[vk::binding(1, 0)]] SamplerState sampClamp;
[[vk::binding(2, 0)]] Texture2D<float4> skyTex;
[[vk::binding(3, 0)]] Texture2D<float> shadowTex;
[[vk::binding(4, 0)]] Texture2D<float4> reflTex;
[[vk::binding(5, 0)]] Texture2D<float> heightTex;
[[vk::binding(7, 0)]] SamplerState sampSky;
[[vk::binding(8, 0)]] Texture2D<float4> swashTex;
[[vk::binding(9, 0)]] Texture2D<float4> bedTex;
[[vk::binding(11, 0)]] Texture2D<float4> footprintTex;
[[vk::binding(14, 0)]] Texture2D<float4> matTex;
[[vk::binding(15, 0)]] Texture2D<float4> shoreTex;
[[vk::binding(12, 0)]] Texture2D<float> swashElevTex;
[[vk::binding(16, 0)]] StructuredBuffer<WorldData> worldData;
[[vk::binding(13, 0)]] Texture2D<float4> cloudNoiseTex;
[[vk::binding(17, 0)]] Texture3D<float4> cloudShapeTex;
[[vk::binding(18, 0)]] SamplerState sampNoise;
#include "cloud_shadow.slang"

struct VSIn {
    [[vk::location(0)]] float3 pos : POSITION;
    [[vk::location(1)]] float3 nrm : NORMAL;
    [[vk::location(2)]] float3 localQ : TEXCOORD0;
    [[vk::location(3)]] float3 info : TEXCOORD1;
};
struct VSOut {
    float4 pos : SV_Position;
    [[vk::location(0)]] float3 wp : TEXCOORD0;
    [[vk::location(1)]] float3 wn : TEXCOORD1;
    [[vk::location(2)]] float3 localQ : TEXCOORD2;
    [[vk::location(3)]] float3 info : TEXCOORD3;
};

[shader("vertex")]
VSOut rock_vs_main(VSIn i) {
    VSOut o;
    o.wp = i.pos;
    o.wn = i.nrm;
    o.localQ = i.localQ;
    o.info = i.info;
    o.pos = worldToClip(i.pos);
    return o;
}

[shader("vertex")]
float4 depth_vs_main(VSIn i) : SV_Position {
    return worldToClip(i.pos);
}

[shader("fragment")]
void depth_fs_main() {
}

float3 mineralColor(float u, float v, float4 mix) {
    float3 quartz = float3(0.58, 0.57, 0.53);
    float3 feldspar = float3(0.72, 0.62, 0.52);
    float3 mica = float3(0.055, 0.055, 0.065);
    float3 mafic = float3(0.115, 0.135, 0.115);
    float t = u;
    if (t < mix.x) return quartz * (0.85 + 0.30 * v);
    t -= mix.x;
    if (t < mix.y) return feldspar * (0.85 + 0.30 * v);
    t -= mix.y;
    if (t < mix.z) return mica * (0.80 + 0.45 * v);
    return mafic * (0.80 + 0.45 * v);
}

void voronoi3(float3 p, uint seed, out float f1, out float f2, out float cid) {
    float3 ip = floor(p);
    float3 fp = p - ip;
    f1 = 8.0; f2 = 8.0; cid = 0.0;
    for (int z = -1; z <= 1; z++) for (int y = -1; y <= 1; y++) for (int x = -1; x <= 1; x++) {
        float3 g = float3(float(x), float(y), float(z));
        float3 cell = ip + g;
        float3 jit = float3(hash31(cell, seed), hash31(cell, seed + 711u), hash31(cell, seed + 1423u));
        float3 r = g + jit - fp;
        float d2 = dot(r, r);
        if (d2 < f1) { f2 = f1; f1 = d2; cid = hash31(cell, seed + 2711u); }
        else if (d2 < f2) { f2 = d2; }
    }
    f1 = sqrt(f1); f2 = sqrt(f2);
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
    float dbg = u.p6.z;

    int rid = clamp(int(i.info.x + 0.5), 0, 63);
    RockRec R = worldData[0].rock[rid];
    int matId = clamp(int(R.ident.y + 0.5), 0, 31);
    MaterialRec M = worldData[0].mat[matId];
    uint seed = uint(max(R.ident.x, 1.0) + 0.5);
    float3 lq = i.localQ;
    float pixQ = max(0.5 * (length(ddx(lq)) + length(ddy(lq))), 1e-5);

    // ---------------- lithology / strata layers (geometry-consistent with mesh terracing) ----------------
    float3 baseAlb = float3(M.p[2].x, M.p[2].y, M.p[2].z);
    float wetDark = M.p[2].w;
    float porosity = M.p[0].w;
    float cement = R.clast.w;
    float matrixFrac = R.clast.z;
    float sigmaPhi = R.clast.y;
    float4 mineralMix = R.mineralMix;

    float3 bedN = normalize(float3(R.strata.x, 1.0, R.strata.y));
    float lc = dot(lq, bedN) * R.strata.z + R.strata.w;
    float warp = (fbm3(lq * 2.1 + float3(1.7, -0.8, 3.1), 2, seed + 31u) - 0.5) * 0.55;
    float lcw = lc + warp;
    float layerId = floor(lcw);
    float layerRand = hash11(layerId, seed + 77u);
    float contrast = saturate(R.strataColA.w);
    float3 colA = float3(R.strataColA.x, R.strataColA.y, R.strataColA.z);
    float3 colB = float3(R.strataColB.x, R.strataColB.y, R.strataColB.z);
    float3 layerCol = lerp(colA, colB, layerRand);
    // fine laminae inside beds; AA against the pixel footprint
    float lamFreq = max(R.strataColB.w, 1.0);
    float lamPhase = lcw * lamFreq + layerRand * 6.28318;
    float lamAA = saturate(1.0 - pixQ * lamFreq * 1.3);
    float lamina = 0.5 + 0.5 * sin(lamPhase);
    float3 alb = lerp(baseAlb, layerCol, saturate(contrast * 0.72 + 0.18));
    alb *= 1.0 + contrast * 0.22 * (lamina - 0.5) * lamAA;

    // ---------------- clast / grain size distribution (log-normal) + mineral table ----------------
    // Fine mineral grains (quartz/feldspar/mica/mafic) with pixel-footprint AA.
    float aaFine = exp(-pixQ * pixQ * 55.0 * 55.0 * 2.2);
    float aaMicro = exp(-pixQ * pixQ * 140.0 * 140.0 * 2.2);
    float g1 = hash31(floor(lq * 55.0), seed + 911u);
    float g2 = hash31(floor(lq * 55.0 + 7.3), seed + 913u);
    float3 fineCol = mineralColor(g1, g2, mineralMix) * 1.12 + 0.03;
    alb = lerp(alb, fineCol * (0.86 + 0.28 * g2), saturate(0.70 * aaFine));
    float micro = hash31(floor(lq * 140.0 + 3.7), seed + 919u);
    alb *= 1.0 + (micro - 0.5) * 0.34 * aaMicro;

    // Pebble / cobble / crystal clasts: 3D Voronoi cells with log-normal size factor.
    float f1, f2, cid;
    float clastScale = (matId == MAT_SANDSTONE) ? 5.5 : ((matId == MAT_BASALT) ? 9.0 : 7.0);
    voronoi3(lq * clastScale + float3(0.37, 1.71, 0.93), seed + 1801u, f1, f2, cid);
    float lognSize = exp(clamp((cid * 2.0 - 1.0) * sigmaPhi, -2.0, 2.0));
    float cellRad = clamp(0.30 * lognSize, 0.12, 0.95);
    float clastMask = (1.0 - smoothstep(cellRad * 0.72, cellRad * 1.02, f1));
    // high matrix/cement fraction suppresses clast exposure; crystalline rocks are all clasts
    float clastVis = saturate(1.0 - matrixFrac * 0.95 + cement * 0.18);
    float clastEdge = smoothstep(0.0, 0.045, f2 - f1);
    clastMask *= clastVis * clastEdge;
    float cid2 = hash11(cid * 37.0, seed + 1807u);
    float3 clastCol = mineralColor(cid2, hash11(cid * 19.0, seed + 1811u), mineralMix);
    clastCol = lerp(clastCol, baseAlb * (0.85 + 0.35 * cid2), 0.25);
    alb = lerp(alb, clastCol, saturate(clastMask * 0.78));
    // matrix / cement / pores
    float matrixMask = saturate(1.0 - clastMask) * saturate(matrixFrac + 0.15);
    alb = lerp(alb, baseAlb * (0.78 + 0.20 * (1.0 - layerRand)), matrixMask * 0.45);
    alb = lerp(alb, alb * 1.10 + float3(0.025, 0.023, 0.020), saturate(cement) * 0.32);
    // porosity: pits / vesicles (basalt vesicles, sandstone pores) at grain scale
    float poreCell = hash31(floor(lq * 95.0 + cid * 3.1), seed + 1901u);
    float poreMask = smoothstep(0.80 - porosity * 0.55, 0.98, poreCell) * saturate(porosity * 3.2) * aaMicro;
    alb *= 1.0 - 0.62 * poreMask;

    // ---------------- geometry-consistent joint planes from RockRec ----------------
    float crack = 0.0;
    float vein = 0.0;
    float planeMin = 10.0;
    float3 jointPerturb = float3(0.0, 0.0, 0.0);
    for (int k = 0; k < 5; k++) {
        float3 nk = float3(R.joints[k].x, R.joints[k].y, R.joints[k].z);
        float sd = dot(lq, nk) - R.joints[k].w;
        float ad = abs(sd);
        planeMin = min(planeMin, ad);
        float crackW = max(0.0042, pixQ * 1.25);
        float c = 1.0 - smoothstep(0.0, crackW * 1.7, ad);
        // weathering breaks the joint trace into segments instead of a uniform black polygon
        float trace = fbm2(lq.xy * 6.5 + lq.z * 4.3 + float(k) * 3.1, 2, seed + 61u);
        float crackMask = 0.35 + 0.65 * smoothstep(0.20, 0.62, trace);
        c *= crackMask;
        float vW = max(0.0018, pixQ * 0.55);
        float v = 1.0 - smoothstep(0.0, vW * 1.8, ad);
        float veinPlane = step(0.64, hash11(float(k) + 0.5, seed + 57u));
        crack = max(crack, c);
        vein = max(vein, v * veinPlane * (0.45 + 0.55 * crackMask));
        float perturbAmt = exp(-ad * ad / max(crackW * crackW * 3.0, 1e-7)) * crackMask;
        float side = (hash31(floor(lq * 70.0), seed + 61u + uint(k)) - 0.5);
        jointPerturb += nk * side * perturbAmt * 0.45;
    }
    // dark crevice or calcite/quartz-mineral vein fill along the same clip planes as the mesh
    alb = lerp(alb, float3(0.060, 0.055, 0.050), saturate(crack * (1.0 - vein) * 0.62));
    float3 veinCol = lerp(float3(0.72, 0.70, 0.64), float3(0.56, 0.54, 0.51), hash11(layerId + 3.7, seed + 67u));
    alb = lerp(alb, veinCol, saturate(vein * 0.68));
    // weathering colour variation and iron staining
    float macro = fbm3(lq * 1.6 + float3(2.3, 0.7, -1.1), 3, seed + 71u);
    alb *= 0.76 + 0.46 * macro;
    float mott = fbm3(lq * 9.5 + float3(0.9, 3.1, 2.2), 2, seed + 713u);
    alb *= 0.72 + 0.56 * mott;
    alb = lerp(alb, alb * float3(1.14, 0.96, 0.78), smoothstep(0.58, 0.86, macro) * 0.30);
    // lichen crusts on upward faces + darker weathered runoff patches (close-range realism)
    float lichenN = fbm3(lq * 3.2 + float3(2.2, 0.3, 5.1), 3, seed + 705u);
    float lichen = smoothstep(0.45, 0.67, lichenN) * smoothstep(0.0, 0.42, N.y);
    float3 lichenCol = lerp(float3(0.24, 0.27, 0.17), float3(0.43, 0.39, 0.24), fbm3(lq * 8.1, 2, seed + 706u));
    alb = lerp(alb, lichenCol, lichen * 0.78);
    // sun-bleached / salt-weathering lighter crust on upward faces (reads as dry stone, not mud)
    float upFacing = smoothstep(0.12, 0.78, N.y);
    float bleach = upFacing * (0.45 + 0.55 * fbm3(lq * 4.6 + float3(2.0, 1.1, 0.4), 2, seed + 711u));
    alb = lerp(alb, alb * 1.34 + float3(0.045, 0.040, 0.034), bleach * 0.52);
    float wispy = fbm3(lq * 5.6 + float3(0.4, 2.7, 1.9), 2, seed + 707u);
    alb *= 0.86 + 0.30 * wispy;
    // 3D fracture lines / crevices (independent of the 5 joint planes)
    float veinN = fbm3(lq * float3(0.9, 1.9, 0.9) + float3(0.0, 1.7, 0.0), 3, seed + 721u);
    float vein3 = pow(saturate(1.0 - abs(veinN * 2.0 - 1.0)), 7.0);
    float crack3 = pow(saturate(1.0 - abs(fbm3(lq * 3.1 + 7.0, 2, seed + 722u) * 2.0 - 1.0)), 10.0);
    alb = lerp(alb, float3(0.050, 0.047, 0.044), saturate(vein3 * 0.55 + crack3 * 0.50) * 0.66);
    float mossy = smoothstep(0.62, 0.86, fbm3(lq * 2.4 + float3(1.1, 0.2, 4.4), 2, seed + 709u));
    alb = lerp(alb, float3(0.17, 0.20, 0.10), mossy * 0.30);

    // ---------------- normal perturbation: micro relief + joint plane geometry ----------------
    {
        float e1 = 0.055;
        float3 qb1 = lq * 13.0;
        float b0 = fbm3(qb1, 2, seed + 211u);
        float bx = fbm3(qb1 + float3(e1, 0.0, 0.0), 2, seed + 211u) - b0;
        float by = fbm3(qb1 + float3(0.0, e1, 0.0), 2, seed + 211u) - b0;
        float bz = fbm3(qb1 + float3(0.0, 0.0, e1), 2, seed + 211u) - b0;
        float3 qb = lq * 38.0;
        float e = 0.14;
        float n0 = vnoise3(qb, seed + 213u);
        float nx = vnoise3(qb + float3(e, 0.0, 0.0), seed + 213u) - n0;
        float ny = vnoise3(qb + float3(0.0, e, 0.0), seed + 213u) - n0;
        float nz = vnoise3(qb + float3(0.0, 0.0, e), seed + 213u) - n0;
        float microAmp = (0.55 + 0.45 * aaMicro) * (0.55 + 0.45 * saturate(1.0 - matrixFrac));
        float3 localBump = (float3(bx, by, bz) * 9.0 + float3(nx, ny, nz) * 5.0 * microAmp) + jointPerturb * 1.4;
        // convert local q-space bump to world space (rotation + per-axis radius scale)
        float3 scaled = localBump / max(R.radiiRot.xyz, 1e-4);
        float cr = cos(R.radiiRot.w), sr = sin(R.radiiRot.w);
        float3 worldBump = float3(scaled.x * cr + scaled.z * sr, scaled.y, -scaled.x * sr + scaled.z * cr);
        N = normalize(N + worldBump * 0.85);
    }

    // lift weathered stone albedo toward sun-bleached grey-tan so boulders don't read as dark mud
    float albLum = dot(alb, float3(0.2126, 0.7152, 0.0722));
    alb = lerp(alb, float3(albLum) * float3(1.16, 1.09, 0.96), 0.38) * 1.26;

    // ---------------- cavity AO / baked vertex AO ----------------
    float cavD = 10.0;
    if (R.cavity.w > 0.001) cavD = min(cavD, abs(length(lq - R.cavity.xyz) - R.cavity.w));
    if (R.cavity2.w > 0.001) cavD = min(cavD, abs(length(lq - R.cavity2.xyz) - R.cavity2.w));
    float cavProx = 1.0 - smoothstep(0.0, 0.22, cavD);
    float cavityAO = 1.0 - 0.55 * cavProx;
    float fresh = saturate(floor(i.info.z + 0.5));
    float ao = clamp(i.info.y, 0.25, 1.0) * (1.0 - 0.34 * crack) * cavityAO;
    ao *= 0.85 + 0.15 * saturate(planeMin / 0.06);
    alb = lerp(alb, alb * 1.08 + 0.015, fresh * 0.35);

    // ---------------- canonical wetness (shoreTex.r) + capillary wet band + algae ----------------
    float surfHere = waterSurfaceElevation(p, t, sea, u.p2.x, heightTex, sampClamp, swashTex, swashElevTex, shoreTex, footprintTex);
    // The solver bed includes the top of each rock. A dry obstacle has no
    // liquid surface at that height. Use the marine datum until water returns.
    float dryCell = 1.0 - smoothstep(SWASH_DRY_EPS, 0.005, swashDepthAt(swashTex, p));
    surfHere = lerp(surfHere, min(surfHere, sea), dryCell * swashDomainWeight(p, 2.0));
    float bed = heightSample(heightTex, sampClamp, p);
    float wet;
    float canonicalOn = step(0.5, u.p12.z);
    if (canonicalOn > 0.5) {
        float inShore;
        float4 shore = shoreSample(shoreTex, p, inShore);
        float sw = (inShore > 0.5) ? clamp(shore.r, 0.0, 1.0) : 0.0;
        float capLen = max(u.p5.z, 1e-4);
        float fallbackWet = max(canonicalCapillaryWetness(wp.y, sea, capLen), saturate((sea - wp.y) * 2.5));
        float wMix = (inShore > 0.5) ? saturate(swashDomainWeight(p, 2.0)) : 0.0;
        wet = lerp(fallbackWet, sw, wMix);
        // capillary rise band above the instantaneous water surface (run-up aware)
        float capBand = 1.0 - smoothstep(surfHere - 0.02, surfHere + capLen, wp.y);
        wet = max(wet, capBand * 0.86);
    } else {
        float inside; float4 bdR = swashSample(bedTex, p, inside);
        float wetMap = inside > 0.5 ? clamp(bdR.r, 0.0, 1.0) : 0.0;
        wet = 1.0 - smoothstep(surfHere - 0.08, surfHere + 0.35, wp.y);
        wet = max(wet, wetMap * (1.0 - smoothstep(surfHere - 0.02, surfHere + 0.75, wp.y)) * 0.90);
        wet = max(wet, (1.0 - smoothstep(sea + 0.05, sea + 0.75, wp.y)) * 0.20);
    }
    wet = max(wet, 1.0 - smoothstep(surfHere, surfHere + 0.02, wp.y));
    float wind = saturate(u.p1.w / 16.0);
    float sprayHeight = max(0.08, u.p5.z) + 0.12 + 0.28 * wind + 0.18 * saturate(u.p2.x);
    float marineReach = 1.0 - smoothstep(0.2, 2.0, (wp.y - max(sea, surfHere)) / sprayHeight);
    // algae / barnacle band from the canonical wet transition instead of a painted waterline
    float wetOffset = (wet - 0.56) / 0.26;
    float band = exp(-wetOffset * wetOffset) * (1.0 - 0.55 * fresh) * marineReach;
    float algaeN = fbm2(p * 9.0 + wp.y * 4.0, 3, 731u);
    float algae = saturate(band * (0.30 + 0.85 * algaeN) + wet * 0.22 * algaeN * marineReach) * (1.0 - 0.5 * fresh);
    alb = lerp(alb, float3(0.070, 0.080, 0.042), algae * 0.46);
    float fleck = smoothstep(0.90, 0.975, hash21(p * 38.0 + wp.y * 22.0, 741u)) * band * (1.0 - fresh * 0.5);
    alb = lerp(alb, float3(0.58, 0.56, 0.50), fleck * 0.55);
    // wet darkening (porosity + material wet darkening), sand contact darkening
    float rain = saturate(u.p18.z * (1.0 - u.p18.w));
    wet = saturate(max(wet, rain * (0.55 + 0.45 * upFacing)));
    alb *= lerp(1.0, 1.0 - wetDark, wet);
    float contact = 1.0 - smoothstep(0.0, 0.20, wp.y - bed);
    alb *= lerp(1.0, 0.72, contact);

    // ---------------- lighting ----------------
    float3 V = normalize(u.camPosTime.xyz - wp);
    float3 L = u.sunDir.xyz;
    float3 sunRadFull = sunLightRadiance();
    float3 sunRad = sunRadFull;
    // Match the refracted sand bed. The near-sun horizon is a poor estimate
    // of diffuse skylight, especially when the sun is close to the water.
    float3 skyAmb = skyIrradiance(skyTex, sampSky, L) / PI;
    float3 amb = skyAmb;
    bool camUnder = (passMode < 0.5) && (u.p6.w > 0.5);
    float wDepth = max(surfHere - wp.y, 0.0);
    float3 depthT = exp(-WATER_SIGMA * (0.35 + 1.25 * wDepth));
    float3 caustic = uwCausticLight(p, t);
    if (camUnder) {
        if (wp.y < surfHere - 0.005) sunRad *= caustic * depthT * 1.15;
        float3 wamb = waterBodyRadiance(float3(0.0, 1.0, 0.0), sunRadFull, skyAmbientUp(skyTex, sampSky));
        // preserve mineral albedo: spectral absorption lives in depthT; return path handled by
        // underwater fog. No flat cyan albedo multiplier.
        amb = skyAmbientUp(skyTex, sampSky) * 0.35 + wamb * 0.68;
    }

    if (dbg > 21.5 && dbg < 22.5) return float4(ao, cavityAO, porosity, 1.0);                 // 22 rock AO/cavity
    if (dbg > 22.5 && dbg < 23.5) return float4(layerRand, frac(lcw), (float)matId / 7.0, 1.0); // 23 strata/lithology
    if (dbg > 23.5 && dbg < 24.5) {                                                           // 24 absorption/caustics
        if (camUnder && wp.y < surfHere - 0.005) return float4(saturate(depthT * caustic), 1.0);
        return float4(1.0, 1.0, 1.0, 1.0);
    }

    float ndl = saturate(dot(N, L));
    float sh = shadowFactor(wp + N * 0.025, ndl, shadowTex) * cloudShadowTrans(wp, L);
    // Evaporating spray leaves a pale, rough halite bloom. Wetness carries
    // the shore's drying history. Rewetting redissolves the equilibrium solid.
    float sunFlux = saturate(dot(sunRadFull, float3(0.2126, 0.7152, 0.0722)) / 6.0);
    float exposure = saturate(0.28 * wind + 0.85 * sh * saturate(dot(normalize(i.wn), L)) * sunFlux);
    float brine = rockBrineLoad(porosity, M.p[1].x, marineReach);
    float solid = rockHaliteMass(brine, u.p9.w, wet, exposure, rain);
    // Prefer pore mouths, joints and grain boundaries. Reuse the material's
    // footprint-filtered detail so crystal flecks stay attached to the rock.
    float sites = saturate(0.45 + 1.7 * (mott - 0.5) + 0.45 * poreMask + 0.22 * crack
                         + 0.80 * (g2 - 0.5) * aaFine + 0.65 * (micro - 0.5) * aaMicro);
    // Optical half-coverage around 1.5 micrometres at 2165 kg/m^3.
    float crust = (solid / (solid + 0.00325)) * sites * (0.65 - 0.42 * fresh);
    alb = lerp(alb, float3(0.83, 0.82, 0.78), crust);
    float bounce = saturate(1.0 - wp.y * 0.35 + 0.2) * 0.30 * (1.0 - smoothstep(-0.2, 1.0, N.y));
    float3 col = alb * (sunRad * (ndl * sh + bounce * ao * saturate(L.y) * float3(1.05, 0.86, 0.62)) / PI + amb * ao);

    // ---------------- specular / wet sheen ----------------
    float roughBase = M.p[5].z;
    float rough = lerp(clamp(roughBase + 0.18 * (macro - 0.5), 0.45, 0.95), 0.20, wet);
    rough = clamp(rough * (0.90 + 0.22 * (1.0 - aaMicro)) - 0.15 * saturate(cement), 0.10, 0.95);
    rough = lerp(rough, 0.90, crust);
    float spec = ggxSpec(N, L, V, rough);
    col += sunRad * spec * ndl * sh * (0.25 + 0.55 * wet + 0.10 * fresh);
    if (wet > 0.02) {
        float cosT = saturate(dot(N, V));
        float F = FresnelSchlick(cosT, 0.025);
        float3 skyRefl = sampleSky(skyTex, sampSky, reflect(-V, N));
        float3 refl = skyRefl;
        if (passMode < 0.5) {
            float2 uvS = i.pos.xy * u.p0.zw;
            float2 ruv = clamp(uvS + float2(N.x, -N.z) * 0.05, float2(0.002, 0.002), float2(0.998, 0.998));
            refl = lerp(skyRefl, reflTex.SampleLevel(sampClamp, ruv, 0.0).rgb, 0.75);
            refl *= saturate(dot(depthT, float3(0.333, 0.333, 0.333)) + wet * 0.7);
        }
        col = lerp(col, refl, saturate(F * wet * 0.85));
    }

    // ---------------- haze / underwater fog ----------------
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
