// Multi-phase rock aggregate shading: per-boulder lithology / strata / volumetric grains /
// mineral table / matrix-cement-pores / geometry-consistent joint planes / cavity AO /
// canonical capillary wet band (shoreTex.r) / underwater spectral absorption + caustics.
// Vertex layout 48 B: pos, nrm, localQ (normalized boulder frame), ao, rockId, fresh flags.
#include "common.slang"
#include "rock_aggregate.slangh"
#include "rock_salt.slangh"
#include "rock_weathering.slangh"

[[vk::binding(1, 0)]] SamplerState sampClamp;
[[vk::binding(2, 0)]] Texture2D<float4> skyTex;
[[vk::binding(3, 0)]] Texture2D<float> shadowTex;
[[vk::binding(5, 0)]] Texture2D<float> heightTex;
[[vk::binding(7, 0)]] SamplerState sampSky;
[[vk::binding(8, 0)]] Texture2D<float4> swashTex;
[[vk::binding(9, 0)]] Texture2D<float4> bedTex;
[[vk::binding(11, 0)]] Texture2D<float4> footprintTex;
[[vk::binding(14, 0)]] Texture2D<float4> matTex;
[[vk::binding(15, 0)]] Texture2D<float4> shoreTex;
[[vk::binding(12, 0)]] Texture2D<float> swashElevTex;
struct GasRecords { float4 pore[64]; }; // saturation, Celsius, Pa, released air kg
[[vk::binding(31, 0)]] ConstantBuffer<GasRecords> gasRecords;
[[vk::binding(16, 0)]] StructuredBuffer<WorldData> worldData;
[[vk::binding(13, 0)]] Texture2D<float4> cloudNoiseTex;
[[vk::binding(17, 0)]] Texture3D<float4> cloudShapeTex;
[[vk::binding(18, 0)]] SamplerState sampNoise;
#include "cloud_shadow.slang"
#include "water_packets.slangh"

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

// Only the aggregate draw uses instance 1. Negative flags on the same
// stream identify beach gravel that is independent of the parent rock.
float3 aggregatePose(VSIn i, uint instance) {
    float3 p=i.pos;
    if(instance==1u && i.info.z>=0.0)
        p.y+=worldData[0].rock[uint(i.info.y)].centerRad.w;
    return p;
}

[shader("vertex")]
VSOut rock_vs_main(VSIn i, uint instance : SV_VulkanInstanceID) {
    VSOut o;
    o.wp = aggregatePose(i,instance);
    o.wn = i.nrm;
    o.localQ = i.localQ;
    o.info = i.info;
    o.pos = worldToClip(o.wp);
    return o;
}

[shader("vertex")]
float4 depth_vs_main(VSIn i, uint instance : SV_VulkanInstanceID) : SV_Position {
    return worldToClip(aggregatePose(i,instance));
}

[shader("fragment")]
void depth_fs_main() {
}

float3 mineralColor(uint phase) {
    if (phase == 0u) return float3(0.52, 0.51, 0.48);
    if (phase == 1u) return float3(0.55, 0.45, 0.37);
    if (phase == 2u) return float3(0.044, 0.043, 0.048);
    return float3(0.069, 0.081, 0.078);
}

// Reconstruct water height from the wet neighbours, before interpolation.
// Interpolating depth and adding one cell's boulder elevation would paint
// stair steps up a dry rock. The last component retains local wetting history.
float3 rockShoreTap(int2 cell) {
    cell = clamp(cell,int2(0,0),int2(SWASH_NX-1,SWASH_NZ-1));
    float h = swashTex.Load(int3(cell,0)).r;
    float2 shore = shoreTex.Load(int3(cell,0)).rg;
    float level = swashElevTex.Load(int3(cell,0)) + shore.y + h;
    float contact = smoothstep(SWASH_DRY_EPS, 0.006, h);
    return float3(level*contact, contact, shore.x);
}

float3 rockShore(float2 p) {
    float2 g = (p - float2(SWASH_X0,SWASH_Z0)) / SWASH_CELL - 0.5;
    int2 a = int2(floor(g));
    float2 f = frac(g);
    return lerp(lerp(rockShoreTap(a),rockShoreTap(a+int2(1,0)),f.x),
                lerp(rockShoreTap(a+int2(0,1)),rockShoreTap(a+int2(1,1)),f.x),f.y);
}

[shader("fragment")]
float4 rock_fs_main(VSOut i) : SV_Target {
    float3 wp = i.wp;
    float passMode = u.p5.x;
    float sea = u.p1.z;
    if (passMode > 0.5 && wp.y < sea) discard;

    float2 p = wp.xz;
    float t = u.p1.x;
    float3 N = normalize(i.wn);
    float dbg = u.p6.z;

    // Input order matches generateRockMeshData. IDs pick the material and
    // coordinate transform, while AO is a continuous quantity.
    int rid = clamp(int(i.info.y + 0.5), 0, 63);
    RockRec R = worldData[0].rock[rid];
    int matId = clamp(int(R.ident.y + 0.5), 0, 31);
    MaterialRec M = worldData[0].mat[matId];
    uint seed = uint(R.ident.x);
    float3 lq = i.localQ;
    bool loose = i.info.z < -0.5;
    float fresh = i.info.z < -1.5 ? 1.0 : smoothstep(0.15, 0.85, i.info.z);
    float3 dx = ddx(wp), dy = ddy(wp);
    float3 face = normalize(cross(dx, dy));
    if (dot(face, N) < 0.0) face = -face;
    N = normalize(lerp(N, face, loose ? 0.48 : 0.085 + 0.22*fresh));

    float3 fabric = rockFabric(R, lq);
    float pixQ = max(max(length(ddx(lq)), length(ddy(lq))), 1e-5);
    float pix = max(max(length(ddx(fabric)), length(ddy(fabric))), 1e-6);
    float pitch = rockClusterPitch(R);
    float aaCluster = 1.0 - smoothstep(0.24, 1.05, pix / pitch);
    float aaGrain = 1.0 - smoothstep(0.28, 1.15, pix / max(R.clast.x, 1e-6));
    float4 pore=gasRecords.pore[rid];
    if (dbg>27.5 && dbg<28.5) {
        return float4(saturate(float3((pore.y+15)/65,pore.x,(pore.z-75000)/75000)),1);
    }
    float wetDark = M.p[2].w + 0.12;
    float porosity = R.mass.w;
    float cement = R.clast.w;
    float3 baseAlb = M.p[2].rgb;

    // Beds, vesicles and grain contacts are sampled in the original three
    // dimensional body. Fresh chips retain this frame in their own mesh.
    RockBed bedding = rockBed(R, lq);
    float lcw = bedding.coordinate;
    float layerRand = bedding.tint;
    float contrast = R.strataColA.w;
    float layerAA = 1.0 - smoothstep(0.2, 1.0, pixQ * R.strata.z);
    float lamPhase = lcw * R.strataColB.w + layerRand * TAU;
    float lamAA = 1.0 - smoothstep(0.6, 3.1, pixQ * R.strata.z * R.strataColB.w);
    float lamina = sin(lamPhase) * lamAA;
    float3 layerCol = lerp(R.strataColA.rgb, R.strataColB.rgb, layerRand);
    float3 alb = lerp(baseAlb, layerCol, contrast * layerAA);
    alb *= 1.0 + contrast * (0.17*lamina - 0.36*bedding.seam*layerAA);

    // Patches of less resistant matrix weather across several clusters.
    // Keep their physical scale between the metre-sized body and grains,
    // including on a fragment that has separated from its parent.
    float4 wear = rockEtchBand(fabric, 2.4*pitch, pix, seed+129u, normalize(float3(2,-1,3)));
    float4 pit = rockEtchBand(fabric, 0.018, pix, seed+213u, normalize(float3(-3,2,1)));
    float4 dust = rockEtchBand(fabric, 0.004, pix, seed+559u, normalize(float3(1,3,2)));
    float etching = 0.72*wear.w + pit.w + 0.92*dust.w;
    float hollow = 1.0 - smoothstep(-0.37,-0.04,etching);
    float weathering = (1.0 - 0.58*fresh) * (1.0 - 0.64*cement);
    float softness = weathering * (0.76 + 0.52*porosity + 0.42*bedding.seam);
    float3 facetSlope = softness * (0.42*wear.xyz + 0.33*pit.xyz + 0.32*dust.xyz);
    float boundary = 0.0, poreMask = 0.0, grainRoughness = 0.0;
    float relief = 0.0;
    if (aaCluster > 0.0) {
        RockCell cluster = rockCell(fabric / pitch, rockClusterSeed(R));
        RockCell grain = cluster;
        if (aaGrain > 0.0) grain = rockCell(fabric / R.clast.x, seed);
        RockAggregate a = rockConstituents(R, bedding, cluster, grain);
        float width = max(0.014, pix / pitch);
        float edge = 1.0 - smoothstep(0.0, 0.04 + 0.35*width, cluster.gap);
        float erosion = smoothstep(0.18,0.82,0.5-etching);
        boundary = lerp(edge, a.boundary, aaGrain) * aaCluster * erosion;
        if (a.poreRadius > 0.0) {
            float dist = length(cluster.offset) - a.poreRadius;
            poreMask = (1.0 - smoothstep(-0.55*width, 0.55*width, dist)) * aaCluster;
        }
        float3 coarse = mineralColor(a.host);
        float3 crystal = lerp(coarse, mineralColor(a.mineral), aaGrain);
        float variation = lerp(rockUnit(cluster.id), rockUnit(grain.id), aaGrain);
        facetSlope += (cluster.contact * boundary + grain.contact * a.boundary * aaGrain)
                   * (0.04 + 0.09*fresh);
        crystal *= 0.84 + 0.32*variation;
        // The grain mix changes gradually across clusters of crystals.
        // Reserve sharp interfaces for the resolved individual grains.
        float core = smoothstep(0.0,0.24,cluster.gap);
        float visible = lerp(0.08 + 0.22*core,0.60,aaGrain) + 0.10*fresh + 0.45*a.inclusion;
        visible *= 0.57 + 0.78*erosion;
        visible *= (1.0 - a.matrix*0.82) * (1.0 - R.clast.z*0.75);
        alb = lerp(alb, crystal, saturate(visible) * aaCluster);
        alb *= 1.0 - (0.11 - 0.08*cement)*boundary;
        alb *= 1.0 - 0.78*poreMask;
        porosity = lerp(porosity, a.porosity, aaCluster);
        grainRoughness = a.roughness * aaCluster * (0.18 + 0.82*aaGrain);
        // Heights in metres. Cleaved faces have stronger differential
        // relief than weather-polished stone.
        relief = pitch * (0.009*a.inclusion - 0.002*boundary - 0.082*poreMask) * aaCluster;
        relief += R.clast.x * (0.16*variation - 0.05*a.boundary) * aaGrain;
    }

    // Trace the same five planes that clip the mesh. Some joints are mineral-filled.
    float macro = fbm3(lq * 2.0 + float3(2.3, 0.7, -1.1), 2, seed + 71u);
    float mott = fbm3(lq * 8.5 + float3(0.9, 3.1, 2.2), 2, seed + 713u);
    float crack = 0.0, vein = 0.0;
    if (!loose) {
        float trace = smoothstep(0.18, 0.71, mott);
        float width = max(0.0028, pixQ);
        for (int k=0; k<5; ++k) {
            float4 joint = R.joints[k];
            float dist = abs(dot(lq, joint.xyz) - joint.w);
            float line = (1.0 - smoothstep(0.0, width*1.65, dist)) * (0.0028/width) * trace;
            crack = max(crack, line);
            if (hash11(float(k), seed+57u)>0.66) vein = max(vein, line);
        }
    }
    alb *= 1.0 - 0.54 * crack;
    alb = lerp(alb, float3(0.57,0.53,0.47), 0.66*vein);
    float weathered = 1.0 - fresh;
    float upFacing = smoothstep(0.12, 0.78, N.y);
    float iron = smoothstep(0.60,0.84,macro) * (0.36 + 0.64*mott);
    alb *= lerp(float3(1.0),float3(1.15,0.84,0.61),iron*weathered);
    float lichen = smoothstep(0.58,0.77,mott*0.6 + macro*0.4 + 0.24*etching) * upFacing * weathered;
    alb = lerp(alb,float3(0.24,0.255,0.159),lichen*0.58);
    alb *= max(0.14,0.88 + 0.49*(macro-0.5) + 0.64*(mott-0.5) + 0.10*fresh + 0.68*etching);

    // Screen-space derivatives of the physical height field recover the
    // tangent gradient on chips, sloped faces and nonuniformly scaled rocks.
    relief -= 0.0014*crack;
    relief += (mott-0.5)*0.006 - 0.002*bedding.seam*layerAA;
    float3 tx = cross(dy,N), ty = cross(N,dx);
    float det = dot(dx,tx);
    float gx = ddx(relief) + dot(facetSlope,ddx(fabric));
    float gy = ddy(relief) + dot(facetSlope,ddy(fabric));
    float3 gradient = (tx*gx + ty*gy) * sign(det) / max(1e-12,abs(det));
    N = normalize(N - gradient*rsqrt(1.0 + 3.0*dot(gradient,gradient)));

    float cavD = 10.0;
    if (!loose && R.cavity.w > 0.001) cavD = min(cavD, abs(length(lq - R.cavity.xyz) - R.cavity.w));
    if (!loose && R.cavity2.w > 0.001) cavD = min(cavD, abs(length(lq - R.cavity2.xyz) - R.cavity2.w));
    float cavityAO = 1.0 - 0.55 * (1.0 - smoothstep(0.0, 0.22, cavD));
    float ao = clamp(i.info.x, 0.25, 1.0) * (1.0 - 0.34*crack - 0.32*poreMask) * cavityAO;
    ao *= 1.0 - 0.34*weathering*hollow;

    // ---------------- canonical wetness (shoreTex.r) + capillary wet band + algae ----------------
    float bed = heightSample(heightTex, sampClamp, p);
    float canonical = u.p12.z > 0.5 ? swashDomainWeight(p,18.0) : 0.0;
    float surfHere = sea;
    if (canonical < 1.0) {
        surfHere = waterSurfaceElevation(p,t,sea,u.p2.x,heightTex,sampClamp,swashTex,swashElevTex,shoreTex,footprintTex);
    }
    float wet;
    if (canonical > 0.0) {
        float3 shore = rockShore(p);
        float inFp;
        float4 fp = footprintSample(footprintTex,p,inFp);
        float level = shore.x/max(1e-5,shore.y) + (-0.026*fp.r + 0.007*fp.a)*inFp;
        level = lerp(sea,level,smoothstep(0.0,0.18,shore.y));
        surfHere = lerp(surfHere,level,canonical);
        float capLen = max(u.p5.z*(0.71 + 1.9*porosity),0.001);
        float fallback = canonicalCapillaryWetness(wp.y,sea,capLen);
        float capBand = 1.0 - smoothstep(surfHere - 0.02, surfHere + capLen, wp.y);
        float contact = 1.0 - smoothstep(0.0,0.45 + capLen,wp.y-surfHere);
        wet = lerp(fallback,max(capBand*0.90,shore.z*contact),canonical);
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
    float fleck = smoothstep(0.77, 0.94, 0.5 + pit.w + dust.w*0.5) * band * (1.0-fresh);
    alb = lerp(alb, float3(0.58, 0.56, 0.50), fleck * 0.55);
    // wet darkening (porosity + material wet darkening), sand contact darkening
    float rain = saturate(u.p18.z * (1.0 - u.p18.w));
    // Capillary drainage darkens exposed pore mouths even after the
    // moving water has left. Detached grains have left this reservoir.
    if(!loose) wet=max(wet,pore.x*saturate(0.23+0.48*bedding.seam+0.28*fresh));
    wet = saturate(max(wet, rain * (0.55 + 0.45 * upFacing)));
    alb *= lerp(1.0, 1.0 - wetDark, wet);
    float contact = 1.0 - smoothstep(0.0, 0.20, wp.y - bed);
    alb *= lerp(1.0, 0.63, contact);
    ao *= 1.0 - 0.38*(1.0-smoothstep(0.0,0.06,wp.y-bed));

    // ---------------- lighting ----------------
    float3 V = normalize(u.camPosTime.xyz - wp);
    float3 L = u.sunDir.xyz;
    float3 sunRadFull = sunLightRadiance();
    float3 sunRad = sunRadFull;
    // Match the refracted sand bed. The near-sun horizon is a poor estimate
    // of diffuse skylight, especially when the sun is close to the water.
    float3 skyAmb = skyIrradiance(skyTex, sampSky, L) / PI;
    float3 amb = skyAmb * (0.64 + 0.36*N.y);
    bool camUnder = (passMode < 0.5) && (u.p6.w > 0.5);
    float wDepth = max(surfHere - wp.y, 0.0);
    float3 depthT = exp(-WATER_SIGMA * (0.35 + 1.25 * wDepth));
    float caustic = 1.0;
    float pixBed = 0.5 * (length(ddx(p)) + length(ddy(p)));
    if (camUnder && wDepth > 0.005) {
        float3 beam = waterSunDir(L);
        caustic = solarEntry(L.y)*causticGain(p, t, wDepth, pixBed);
        depthT = exp(-WATER_SIGMA * (wDepth / beam.y));
        sunRad *= depthT * (caustic * saturate(L.y) / beam.y);
        amb = skyAmb * exp(-WATER_KD * wDepth) * 0.92;
        L = beam;
    }

    if (dbg > 21.5 && dbg < 22.5) return float4(ao, cavityAO, porosity, 1.0);                 // 22 rock AO/cavity
    if (dbg > 22.5 && dbg < 23.5) return float4(layerRand, frac(lcw), (float)matId / 7.0, 1.0); // 23 strata/lithology
    if (dbg > 23.5 && dbg < 24.5) {                                                           // 24 absorption/caustics
        if (camUnder && wp.y < surfHere - 0.005) return float4(saturate(depthT * caustic), 1.0);
        return float4(1.0, 1.0, 1.0, 1.0);
    }

    float ndl = saturate(dot(N, L));
    float sh = shadowOnPlane(wp, normalize(i.wn), shadowTex) * cloudShadowTrans(wp, u.sunDir.xyz);
    // Evaporating spray leaves a pale, rough halite bloom. Wetness carries
    // the shore's drying history. Rewetting redissolves the equilibrium solid.
    float sunFlux = saturate(dot(sunRadFull, float3(0.2126, 0.7152, 0.0722)) / 6.0);
    float exposure = saturate(0.28 * wind + 0.85 * sh * saturate(dot(normalize(i.wn), L)) * sunFlux);
    float brine = rockBrineLoad(porosity, M.p[1].x, marineReach);
    float solid = rockHaliteMass(brine, u.p9.w, wet, exposure, rain);
    // Prefer pore mouths, joints and grain boundaries. Reuse the material's
    // footprint-filtered detail so crystal flecks stay attached to the rock.
    float sites = saturate(0.17 + 0.8*(mott - 0.5) + 0.26*poreMask + 0.18*crack
                         + 0.14*boundary + 0.46*etching);
    // Optical half-coverage around 1.5 micrometres at 2165 kg/m^3.
    float crust = (solid / (solid + 0.00325)) * sites * (0.65 - 0.42 * fresh);
    alb = lerp(alb, float3(0.83, 0.82, 0.78), crust);
    float bounce = saturate(1.0 - wp.y * 0.35 + 0.2) * 0.30 * (1.0 - smoothstep(-0.2, 1.0, N.y));
    float3 col = alb * (sunRad * (ndl * sh + bounce * ao * saturate(L.y) * float3(1.05, 0.86, 0.62)) / PI + amb * ao);
    float3 diffuseSky = alb*amb*ao;

    // ---------------- specular / wet sheen ----------------
    float roughBase = M.p[5].z + grainRoughness + 0.14*(macro-0.5) - 0.1*cement;
    float rough = lerp(roughBase, 0.35 + 0.17*porosity + 0.025*boundary, wet);
    rough = lerp(clamp(rough,0.28,0.95),0.9,crust);
    // ggxSpec contains the distribution and masking terms. Supply the
    // dielectric Fresnel factor separately for mineral, water and air.
    float f0 = camUnder ? 0.006 : lerp(0.044,0.020,wet);
    float fresnel = FresnelSchlick(saturate(dot(V,normalize(L+V))),f0);
    float spec = ggxSpec(N, L, V, rough);
    col += sunRad * spec * fresnel * ndl * sh;
    if (!camUnder) {
        // A dry dielectric also reflects its environment. The broader
        // lobe averages more of the hemisphere and softens grazing light.
        float nv = saturate(dot(N, V));
        float F = lerp(f0, 1.0-rough, pow(1.0-nv,5.0));
        float3 reflected = reflect(-V,N);
        float3 skyRefl = sampleSky(skyTex,sampSky,reflected);
        float3 refl = lerp(amb,skyRefl,(1.0-rough*rough)*smoothstep(0.0,0.45,reflected.y));
        col = lerp(col, refl*ao, F);
        diffuseSky *= 1.0-F;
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
    return float4(col, protectedLight(diffuseSky,col));
}
