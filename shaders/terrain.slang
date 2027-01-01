// Procedural terrain: heightfield geometry + composition-driven sand, simulation-driven thin
// swash sheet (Beer-Lambert optics, Fresnel planar/sky reflection, sun glint), simulated foam,
// wet sand and stranded foam from the swash/bed state textures, wind bedform ripples, haze.
#include "common.slang"

[[vk::binding(1, 0)]] SamplerState sampClamp;
[[vk::binding(2, 0)]] Texture2D<float4> skyTex;
[[vk::binding(3, 0)]] Texture2D<float> shadowTex;
[[vk::binding(4, 0)]] Texture2D<float4> reflTex;
[[vk::binding(5, 0)]] Texture2D<float> heightTex;
[[vk::binding(6, 0)]] Texture2D<float4> litterTex;
[[vk::binding(7, 0)]] SamplerState sampSky;
[[vk::binding(8, 0)]] Texture2D<float4> swashTex;   // r=h, g=qx, b=qy, a=foam F
[[vk::binding(9, 0)]] Texture2D<float4> bedTex;     // r=wetness, g=suspended sediment, b=stranded foam, a=TKE
[[vk::binding(11, 0)]] Texture2D<float4> footprintTex; // stateful sand deformation: r=depression, g=compaction, b=wet imprint, a=rim
[[vk::binding(14, 0)]] Texture2D<float4> matTex;       // canonical material map (RGBA8, 1024x640)
[[vk::binding(15, 0)]] Texture2D<float4> shoreTex;     // canonical shore state (RGBA32F): r=wet,g=dz,b=comp,a=armour
[[vk::binding(12, 0)]] Texture2D<float> swashElevTex;  // solver bed incl. rock obstacles (R32F)
[[vk::binding(25, 0)]] Texture2D<float4> foamTex;      // w3 foam population: Ft,Fr,Gb,Nb
[[vk::binding(26, 0)]] Texture2D<float4> foamAuxTex;   // w3 aux: dx,dz,Ns,age
[[vk::binding(20, 0)]] Texture2D<float4> surfaceTex; // skin temperature, salinity, conductivity, potential
[[vk::binding(27, 0)]] Texture2D<float4> mineralTex; // projected area, wet pH, saturation, wet sample mask
[[vk::binding(19, 0)]] Texture2D<float4> catchmentTex; // snow, film, salt crust, runoff
[[vk::binding(13, 0)]] Texture2D<float4> cloudNoiseTex;
[[vk::binding(17, 0)]] Texture3D<float4> cloudShapeTex;
[[vk::binding(18, 0)]] SamplerState sampNoise;
#include "cloud_shadow.slang"
#include "water_packets.slangh"
// The ordinary camera and its planar reflection have fixed control flow.
// Specialize them from a single module so the driver can drop unused work
// and keep fewer intermediates live. Zero keeps the complete diagnostic
// and submerged path, including the original per-view clipping behaviour.
[[vk::constant_id(0)]] const uint TERRAIN_PASS = 0;
// The high bit selects two-dimensional planetary charts independently of the view.
uint terrainView() { return TERRAIN_PASS & 3u; }
bool surfaceChart() { return (TERRAIN_PASS & 4u) != 0u; }
#include "sand.slang"
#include "saltation.slangh"
#include "litter.slangh"
#ifdef TL_TERRAIN_RAYS
#include "contact_light.slang"
#endif

// Biome coordinates stay local to the chart. All four corners can
// share the same integer lattice arithmetic as the sediment samples.
float3 biomeField(float2 p, uint seed) {
    float2 ip = floor(p);
    return latticeField(p-ip,uint2(int2(ip)),seed*0xC2B2AE3Du);
}
float biomeNoise(float2 p, uint seed) {
    return biomeField(p,seed).x;
}
float biomeLayers(float2 p, int count, uint seed) {
    float a=0.5, s=0.0, n=0.0;
    for(int i=0;i<count;++i){
        s+=a*biomeNoise(p,seed+uint(i)*101u);
        n+=a;
        p=p*2.03+float2(13.7,-7.3);
        a*=0.5;
    }
    return s/max(n,1e-5);
}

struct VSIn {
    [[vk::location(0)]] float2 xz : POSITION;
};
struct VSOut {
    float4 pos : SV_Position;
    [[vk::location(0)]] float3 wp : TEXCOORD0;
    [[vk::location(2)]] nointerpolation float3 sky : TEXCOORD2;
#ifdef TL_TERRAIN_RAYS
    [[vk::location(1)]] float baseY : TEXCOORD1;
#endif
};

[shader("vertex")]
VSOut terrain_vs_main(VSIn i) {
    VSOut o;
    float h = heightSample(heightTex, sampClamp, i.xz);
#ifdef TL_TERRAIN_RAYS
    o.baseY = h;
#endif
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
    // The five irradiance directions depend only on the sun and sky LUT.
    // A flat varying shares their exact value across the full triangle.
    o.sky = skyAmbientUp(skyTex, sampSky);
    o.pos = worldToClip(wp);
    return o;
}

[shader("fragment")]
float4 terrain_fs_main(VSOut i) : SV_Target {
    float passMode = terrainView() == 0 ? u.p5.x : (terrainView() == 2 ? 1.0 : 0.0);
    float surfaceView = terrainView() == 0 ? u.p17.z : 0.0;
    float3 wp = i.wp;
    float2 p = wp.xz;
    // Measure derivatives before divergent clip and material branches.
    float2 dpx = ddx(p), dpy = ddy(p);
    float pix = max(0.5*(length(dpx)+length(dpy)),1e-5);
    // Resolve grain-scale coordinates relative to a 128 m cell. Large integer
    // offsets enter only in sedimentCell. Broader soil patches use a wider span.
    float2 mp = p, mdx = dpx, mdy = dpy, bioP = p;
    float4 b = float4(1,0,0,1);
    if (surfaceChart()) {
        b = sandWorld[0].materialBasis;
        float4 origin = sandWorld[0].materialOrigin;
        float2 projected = float2(dot(p,b.xy),dot(p,b.zw));
        mp = projected + origin.xy;
        bioP = projected + origin.zw;
        mdx = float2(dot(dpx,b.xy),dot(dpx,b.zw));
        mdy = float2(dot(dpy,b.xy),dot(dpy,b.zw));
    }
    float t = u.p1.x;
    float sea = u.p1.z;
    // Grazing rays from below the mirror plane first cross the underside
    // of the beach. Back-facing soil must not reflect sunlight over itself.
    if (passMode > 0.5) {
        float3 geom=cross(ddx(wp),ddy(wp));
        if (wp.y<sea || geom.y*dot(geom,u.camPosTime.xyz-wp)<=0.0) discard;
    }
    float dbg = terrainView() == 0 ? u.p6.z : 0.0;
    float3 cam = u.camPosTime.xyz;
    float3 toCam = cam - wp;
    float dist = length(toCam);
    float3 V = toCam / max(dist, 1e-4);
    float2 uvS = i.pos.xy * u.p0.zw;
    bool camUnder = terrainView() == 0 && (u.camFwd.w < 0.5) && (u.p6.w > 0.5);

    // ---------------- simulation state (manual bilinear .Load, no sampler dependence)
    float inDom;
    float4 sw = swashSample(swashTex, p, inDom);
    // The opaque water surface shades its refracted bed independently.
    // Keep a cheap background under deep water for silhouette coverage.
    // Shallows, underwater cameras and debug modes retain the full material.
    if (sw.r > 0.48 && inDom > 0.5 && !camUnder && dbg < 0.5 && surfaceView < 0.5 && passMode < 0.5) {
        float3 direct = sunLightRadiance() * saturate(u.sunDir.y) / PI;
        float3 bedLit = sandBaseColor(p, 1.0) * (direct + i.sky);
        return float4(bedLit * exp(-WATER_SIGMA * sw.r), 1.0);
    }
    float4 bd = swashSample(bedTex, p, inDom);
    float2 bedSlope;
    float4 shState = mobileBed(shoreTex,p,inDom,bedSlope);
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
    if (dbg > 20.5 && dbg < 21.5) {
        int2 matCellI = int2(clamp(floor((p-float2(SWASH_X0,SWASH_Z0))/SWASH_CELL),
                                  float2(0,0),float2(SWASH_NX-1,SWASH_NZ-1)));
        float4 matCell = matTex.Load(int3(matCellI,0));
        return float4(matCell.r,saturate(matCell.g*4.0),matCell.b,1.0);
    }
    if (dbg > 24.5 && dbg < 27.5) {
        float foamIn;
        FoamSample observed = sampleFoamPopulation(foamTex, foamAuxTex, p, foamIn);
        if (domBlend<0.999) observed = blendFoamSamples(zeroFoamSample(),observed,domBlend);
        return foamDebugView(dbg, observed.Ft, observed.Fr, observed.Gb, observed.age, observed.dx,
                             observed.dz, observed.a_s, observed.a_b, h, max(V.y,0.25));
    }

    // ---------------- canonical substrate wetness (shoreTex.r) and suspended sediment tint
    float wetParam = clamp(u.p3.x, 0.0, 2.0);
    float patchN = 0.5+sandRelief(mp,0.21,float2(1,0),402u).x;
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
        float wMix = saturate(domBlend);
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
    float4 mineralsAtSurface=mineralTex.SampleLevel(sampClamp,catchUV,0);
    float carbonateCover = (1.0-exp(-mineralsAtSurface.x))*domBlend;
    if ((surfaceView>4.5 || (dbg>28.5 && dbg<29.5)) && passMode<0.5) {
        // Filter wet samples separately so a dry cell cannot masquerade
        // as a strongly acidic film on a wet/dry boundary.
        float mask=mineralsAtSurface.w;
        float2 solution=mineralsAtSurface.yz/max(mask,1e-6);
        float pH=saturate((solution.x-5.0)*0.2);
        float saturation=solution.y/(1.0+solution.y);
        float grains=sqrt(carbonateCover);
        if(dbg>28.5) return float4(grains,pH*mask*domBlend,saturation*mask*domBlend,1);
        float measure=surfaceView<5.5?pH:saturation;
        float3 scale=lerp(float3(1.0,0.20,0.025),float3(0.015,0.11,0.18),saturate(2.0*measure));
        scale=lerp(scale,float3(0.03,0.78,0.68),saturate(2.0*measure-1.0));
        return float4(surfaceView>6.5 ? float3(grains) : scale*(mask*domBlend),1);
    }
    float4 ground = 0.0;
    if (stores.x>0.0 || surfaceView>0.5 || (u.p17.y>0.5 && wet>0.25)) ground = surfaceTex.SampleLevel(sampClamp,catchUV,0);
    if (surfaceView>0.5 && passMode<0.5) {
        float a = surfaceView<1.5 ? saturate((ground.x+15.0)/65.0) :
                  surfaceView<2.5 ? saturate(ground.y/70.0) :
                  surfaceView<3.5 ? saturate((log2(max(ground.z,1.0e-12))*0.30103+12.0)/13.0) :
                  0.5+0.5*sign(ground.w)*saturate(log2(1.0+abs(ground.w))/12.0);
        float3 cold = lerp(float3(0.01,0.02,0.28),float3(0.02,0.95,0.83),saturate(a*2.0));
        float3 thermal = lerp(cold,float3(1.65,0.13,0.01),saturate(2.0*a-1.0));
        return float4(thermal*domBlend,1.0);
    }
    wet = max(wet,saturate(stores.y*3.0)*saturate(wetParam));
    float sedTint = saturate(sed * 20.0);          // bed.g [kg/m^2], cap 0.2
    float sheetCover = smoothstep(SWASH_DRY_EPS, 0.004, h);

    // Sediment composition is continuous in median log diameter across cell
    // boundaries. The nearest unfiltered ID above stays exact for debug 21.
    float d50 = lerp(0.00025,matD50FromTex(matTex.SampleLevel(sampClamp,catchUV,0)),domBlend);
    float dune = 1.0-smoothstep(0.00018,0.000247,d50);
    float armour = saturate(shState.a)*domBlend;
    float gravel = max(smoothstep(0.00045,0.012,d50),armour*0.66);
    float pack = saturate(max(fpComp,shState.b*domBlend));
    float loose = 1.0-0.78*pack;
    float bedChange = shState.g*domBlend;
    float erosion = smoothstep(0.0,0.002,-bedChange);
    float burial = smoothstep(0.0,0.002,bedChange);

    // The same band-limited field drives the relief and local grain sorting.
    // Below a sample per feature we retain only the ensemble reflectance.
    float2 g = heightGrad(heightTex, sampClamp, p);
    g += bedSlope*(canonicalOn*domBlend*noiseAA(pix,0.5/SWASH_CELL));
    float a1 = noiseAA(pix, 3.9), a2 = noiseAA(pix, 17.0), a3 = noiseAA(pix, 64.0);
    float a4 = noiseAA(pix, 13.0);
    float3 mound = sandRelief(mp,0.65,float2(0.96,0.28),425u)*noiseAA(pix,0.65);
    float3 furrow = 0.0, clump = 0.0, grit = 0.0;
    if (a1>0.015) furrow = sandRelief(mp,3.9,float2(0.6,-0.8),421u)*a1;
    if (a2>0.015) clump = sandRelief(mp,17.0,float2(0.28,0.96),422u)*a2;
    if (a3>0.015) grit = sandRelief(mp,64.0,float2(0.8,0.6),423u)*a3;
    float2 ripGrad = 0.0;
    float crest = 0.0;
    if (pix < 0.32 && u.p3.y>0.0) {
        // Break long trains at drift margins. Each phase derivative
        // includes its physical spatial frequency, so its screen-space
        // filter follows the bent crest instead of a straight wave.
        float3 warp = float3(mound.x*11.0+furrow.x*2.8+clump.x*0.32,
                            mound.yz*7.15+furrow.yz*10.92+clump.yz*5.44);
        float3 beds = aeolianBed(mp,mdx,mdy,warp);
        // The saltation threshold follows the shore solver. A residue of
        // established relief remains in calm air. Packing flattens crests.
        float gust = smoothstep(1.0,1.85,saltationRatio(d50,wet));
        gust *= saturate(1.0-wet/0.18);
        float strength = (0.43+1.01*gust)*(1.0-0.88*wet)*(1.0-gravel)*loose*u.p3.y;
        strength *= (0.20+0.80*smoothstep(0.0,0.76,patchN+0.45*mound.x))*(1.0-smoothstep(0.15,0.32,pix));
        strength *= saturate(0.81+0.58*furrow.x+0.38*clump.x-0.46*erosion);
        ripGrad = beds.yz*(0.0057*strength);
        crest = strength*beds.x;
    }
    float2 microSlope = (furrow.yz*0.038 + clump.yz*0.042 + grit.yz*0.069) * loose*(1.0-0.69*wet);
    float2 fpSlope = 0.0;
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
        fpSlope = fg*0.9;
    }


    // Tidal sorting follows stationary relief contours, with stronger lag on
    // freshly scoured or armoured cells and burial beneath deposited fines.
    float seam = 0.0;
    if (a1>0.015) {
        // Sample a stochastic history of deposition levels along the coast.
        // Each run-up reaches a different height and breaks up laterally.
        float contour = wp.y*64.0 + 4.0*mound.x + 1.2*furrow.x;
        float band = sandRelief(float2(mp.x,contour + (surfaceChart() ? mp.y : 0.0)),0.1875,float2(1,0),426u).x;
        float fade = noiseAA(pix,12.0*length(g)+1.8);
        seam = smoothstep(-0.085,0.38,band)*fade;
    }
    float shellLag = saturate(0.28 + 0.38*mound.x + 0.64*furrow.x + 0.44*seam + 0.3*erosion + 0.25*clump.x + 0.14*crest
                              + 0.45*armour + strand*1.2 - 0.28*burial - 0.42*dune);
    float vein = 0.0;
    if (a4>0.015) vein = sandRelief(surfaceChart() ? mp : p*float2(1.0,13.0/7.0),7.0,float2(1,0),430u).x*a4;
    float dusty = saturate(0.42*mound.x + 0.43*seam + 0.41*vein + 0.24*clump.x + 0.18*crest);
    float4 bulk = sedimentBlend(2,dune,gravel);
    float3 dry = bulk.rgb * (0.95 + 0.12*patchN + 0.14*mound.x + 0.12*furrow.x);
    dry *= 1.0 - float3(0.20,0.24,0.27)*dusty;
    float growth = 1.0, humidity = 0.0, warm = 0.0;
    if (surfaceChart()) {
        // Water supply and evaporative demand bound plant cover. Litter
        // darkens humid soils, while drier iron-rich fines remain visible.
        float4 climate = sandWorld[0].habitat;
        warm = smoothstep(-8.0,16.0,climate.x);
        humidity = smoothstep(0.14,1.10,climate.z)*smoothstep(0.04,0.85,climate.y);
        growth = smoothstep(-16.0,6.0,climate.x)*smoothstep(0.045,0.64,climate.z);
        float3 substrate = lerp(float3(0.31,0.19,0.10),float3(0.14,0.137,0.117),1.0-warm);
        substrate = lerp(substrate,float3(0.073,0.050,0.029),humidity);
        float cover = smoothstep(0.65,4.5,wp.y-sea)*(1.0-0.78*climate.w);
        dry = lerp(dry,substrate*(0.78+0.34*patchN+0.23*mound.x+0.12*clump.x),cover);
    }
    // Fill pores first. Clear-water coverage is evaluated independently
    // below, so a damp patch need not look like a perfectly reflecting pool.
    float saturation = smoothstep(0.0,1.0,wet);
    float3 sand = dry * (1.0 - bulk.w*saturation*float3(0.95,1.0,1.04));
    sand *= 1.0 - 0.15*pack + 0.085*fpRim - 0.06*burial;
    sand *= 1.0 - sedTint*float3(0.03,0.06,0.10);
    float variation = 0.20*clump.x + 0.13*vein + 0.34*grit.x + 0.096*crest;
    // Sort each scale separately. Millimetre pockets cast relief in dry
    // sand but are largely flattened by water, shoe pressure and burial.
    float grainPix = max(0.72*max(length(dpx),length(dpy)),pix);
    float grainLight = loose*(1.0-0.67*wet);
    if (grainPix<0.037) {
        float3 fleck = sedimentBands(mp,grainPix,clamp(d50,0.00018,0.00054));
        fleck *= 1.0-smoothstep(0.018,0.037,grainPix);
        variation += 0.42*fleck.x;
        microSlope += fleck.yz*(0.45*grainLight);
    }
    sand *= clamp(1.0 + variation*(0.8+0.2*loose),0.18,1.52);
    float2 grains = microSlope;
    float polish = 0.0;
    // Use a fixed grid for the quartz matrix and vary coverage with grain
    // diameter. Large clasts and shell fragments have their own size bands.
    float sunMask = 1.0;
    if (grainPix<0.0011) {
        float diameter = clamp(d50,0.00018,0.00029);
        float sigma = min(sedimentBlend(4,dune,gravel).z,0.72);
        float4 composition = sedimentBlend(3,dune,gravel);
        float coarse = saturate(0.18+0.55*shellLag + 0.14*crest + 0.65*gravel);
        grainLayer(mp,grainPix,2780.0,diameter,sigma,1.0,composition,wet,loose,sand,grains,polish);
        grainLayer(mp,grainPix,700.0,diameter,sigma,coarse,composition,wet,loose,sand,grains,polish);
    }
    float3 carbonateTint=lerp(float3(0.83,0.795,0.715),float3(0.51,0.495,0.45),wet);
    sand=lerp(sand,carbonateTint,carbonateCover*(1.0-0.8*burial));
    float richness = saturate(0.90*shellLag*shellLag + gravel + 0.12*erosion);
    float shells = (0.11+0.48*shellLag)*(1.0-0.65*gravel);
    float2 look = float2(dot(V.xz,b.xy),dot(V.xz,b.zw))/max(0.15,abs(V.y));
    float2 sun = float2(dot(u.sunDir.xz,b.xy),dot(u.sunDir.xz,b.zw));
    lagFragments(mp,p,look,sun,microSlope,grainPix,130.0,0x45DB3E51u,
                 0.065+0.82*richness,shells,gravel,wet,pack,sand,grains,polish,sunMask);
    lagFragments(mp,p,look,sun,microSlope,grainPix,35.0,0xFAB92B83u,
                 0.025+0.30*richness+0.58*gravel,shells,gravel,wet,pack,sand,grains,polish,sunMask);
    // Both the diffuse grain bed and the wet film use the same
    // chart-to-world rotation. Only the fine slopes submerge.
    float2 drifts = mound.yz*(0.038*(1.0-0.65*wet)) + ripGrad;
    if (surfaceChart()) {
        drifts = drifts.x*b.xy + drifts.y*b.zw;
        grains = grains.x*b.xy + grains.y*b.zw;
    }
    float2 macroSlope = g + fpSlope + drifts;
    float2 slope = macroSlope + grains;
    float3 Ns = normalize(float3(-slope.x,1.0,-slope.y));

    // ---------------- lighting
    float3 L = u.sunDir.xyz;
    float3 sunRadFull = sunLightRadiance();
    float3 sunRad = sunRadFull;
    // Match the refracted sand bed. The near-sun horizon is a poor estimate
    // of diffuse skylight, especially when the sun is close to the water.
    float3 skyAmb = i.sky;
    float3 amb = skyAmb + sunRad * saturate(L.y) * float3(0.020, 0.014, 0.008);
    bool showBeam = dbg>22.5 && dbg<24.5;
    if (camUnder || showBeam) {
        float wDepth = h;
        if (domBlend<1.0) {
            float surf = waterSurfaceElevation(p,t,sea,u.p2.x,heightTex,sampClamp,
                                               swashTex,swashElevTex,shoreTex,footprintTex);
            wDepth = max(surf-wp.y,0.0);
        }
        // Account for the air-to-water cosine change in the beam. A low
        // sun has much less energy per square metre, even after refraction.
        float3 beam = waterSunDir(L);
        float2 tilt = clamp(g+swashHeightGrad(swashTex,p,0.5),-0.35,0.35)*domBlend;
        float gain = solarEntry(L.y)*focusedSunlight(p,t,wDepth,pix,packetStrength(p,wDepth),tilt);
        float3 illumination = exp(-WATER_SIGMA*(wDepth/beam.y))*gain;
        if (showBeam) return float4(saturate(illumination),1.0);
        sunRad *= illumination*(saturate(L.y)/beam.y);
        L = beam;
        amb = skyAmb * exp(-WATER_KD * wDepth) * 0.92;
    }
    float ndl = saturate(dot(Ns, L));
    float3 groundNormal = normalize(float3(-g.x, 1.0, -g.y));
    float sh = shadowOnPlane(wp, groundNormal, shadowTex);
#ifdef TL_TERRAIN_RAYS
    contactLighting(wp, i.baseY, groundNormal, L, sh, amb);
#endif
    // A fully blocked solar disc has no direct light left for clouds to attenuate.
    if (sh>0.0) sh *= cloudShadowTrans(wp, u.sunDir.xyz);
    // Physical 1/pi Lambert with the same sun + 5-tap sky irradiance as the ocean/shore, so the
    // dry beach and wet sand bed share one radiometric scale (no ad-hoc sun multipliers).
    float3 litSand = sand * (sunRad * ndl * sh * sunMask / PI + amb);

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
    // At nBio1 = 1 the first grass contribution starts at 0.95 - 0.625 m.
    // Compute the blend weights before the two expensive material paths.
    if (elevAbove > 0.325) {
        float nBio1 = biomeLayers(bioP * 0.0115 + float2(1.3, 4.7), 3, 403u);
        float nBio2 = biomeLayers(bioP * 0.047 + float2(8.1, 2.2), 3, 404u);
        float grassZone = smoothstep(0.95, 2.35, elevAbove + 1.25 * (nBio1 - 0.5))
                        * (1.0 - smoothstep(0.46, 0.90, slopeG));
        grassMask = smoothstep(0.34, 0.60, nBio1 * 0.52 + nBio2 * 0.48) * grassZone;
        float rockSlope = smoothstep(0.40, 0.85, slopeG + 0.26 * (nBio2 - 0.5));
        float rockHigh = smoothstep(9.0, 17.0, elevAbove + 3.0 * (nBio2 - 0.5)) * smoothstep(0.18, 0.46, slopeG + 0.22 * nBio2);
        rockMask = max(rockSlope * smoothstep(0.45, 1.5, elevAbove), rockHigh);
        float dryInland = smoothstep(1.15, 2.4, elevAbove) * smoothstep(0.24, 0.62, nBio1 + nBio2 * 0.5 - 0.35);
        grassMask = saturate(grassMask + 0.55 * dryInland * (1.0 - rockMask));
        grassMask *= growth;
        if (grassMask>0.0) {
            float nBio3 = biomeLayers(bioP * 0.19 + float2(3.4, 9.1), 3, 405u);
            // Coastal dune sward substrate: clumped tussock greens, dry straw, exposed sand/soil gaps.
            float3 grassA = lerp(float3(0.038, 0.062, 0.020), float3(0.115, 0.145, 0.048), nBio2);
            float3 thatch = float3(0.235, 0.190, 0.095);
            float3 soil = float3(0.135, 0.105, 0.068);
            if (surfaceChart()) {
                grassA = lerp(thatch*0.67,grassA,0.12+0.88*humidity);
                grassA *= lerp(float3(1.07,0.95,1.02),float3(0.68,1.09,0.80),warm*humidity);
                soil *= 1.0-0.52*humidity;
            }
            float grassClump = biomeLayers(bioP * 0.046 + float2(4.0, 7.0), 3, 414u);
            float clumpHi = biomeLayers(bioP * 0.52 + float2(2.3, 8.7), 3, 416u);
            float clumpLo = biomeLayers(bioP * 1.35 + float2(6.1, 1.4), 2, 417u);
            float3 grassC = lerp(grassA, thatch, smoothstep(0.52, 0.84, nBio3 + 0.28 * (grassClump - 0.5)) * 0.45);
            // anisotropic blade-streak texture at several scales (reads as dense grass at distance)
            float aaBlade = noiseAA(pix, 9.0);
            float aaBlade2 = noiseAA(pix, 23.0);
            float aaBlade3 = noiseAA(pix, 48.0);
            float bladeN = lerp(0.5, biomeNoise(bioP * 9.0 + float2(0.7, 2.1), 407u), aaBlade);
            float fineBlade = lerp(0.5, biomeNoise(bioP * 23.0, 408u), aaBlade2);
            float microBlade = lerp(0.5, biomeNoise(float2(bioP.x * 31.0, bioP.y * 14.0) + float2(4.2, 1.7), 418u), aaBlade3);
            float bladeStreak = lerp(0.5, biomeNoise(float2(bioP.x * 12.0, bioP.y * 41.0), 419u) * 0.6 + biomeNoise(float2(bioP.x * 34.0, bioP.y * 9.0), 420u) * 0.4, noiseAA(pix, 30.0));
            grassC *= 0.62 + 0.42 * nBio3 + 0.30 * bladeN + 0.22 * (grassClump - 0.5);
            grassC *= 0.80 + 0.28 * fineBlade + 0.18 * microBlade;
            grassC *= 0.74 + 0.40 * bladeStreak;
            // deep gaps / soil-and-sand understory between tussocks
            float gap = 1.0 - smoothstep(0.18, 0.50, clumpHi * 0.62 + clumpLo * 0.38);
            grassC = lerp(grassC, soil * (0.68 + 0.42 * clumpLo), gap * 0.48 * smoothstep(0.5, 4.5, elevAbove));
            grassC *= 0.72 + 0.42 * clumpLo + 0.20 * (biomeLayers(bioP * 2.8 + float2(1.1, 4.3), 2, 421u) - 0.5);
            // low-frequency sward tonal patches (stable at aerial distance)
            grassC *= 0.88 + 0.24 * biomeLayers(bioP * 0.018 + float2(9.0, 3.0), 2, 415u);
            // break the grass/sand boundary organically
            float edgeBreak = smoothstep(0.32, 0.62, clumpLo * 0.55 + nBio2 * 0.45);
            grassMask *= lerp(0.55, 1.0, edgeBreak);
            // multi-scale grass tussock normal perturbation (clumps + blades)
            float2 ngG1 = float2(0.0, 0.0); float2 ngG2 = float2(0.0, 0.0);
            if(noiseAA(pix, 3.2) > 0.02) ngG1 = biomeField(bioP * 3.2 + float2(2.3, 5.1), 412u).yz;
            if(noiseAA(pix, 11.0) > 0.02) ngG2 = biomeField(float2(bioP.x * 11.0, bioP.y * 4.5) + float2(7.5, 0.3), 413u).yz;
            float2 gg = (ngG1 * 0.24 * noiseAA(pix, 3.2) + ngG2 * 0.12 * noiseAA(pix, 11.0));
            if (surfaceChart()) gg = gg.x*b.xy+gg.y*b.zw;
            float ndlG = saturate(dot(normalize(Ns + float3(gg.x, 0.0, gg.y)), L));
            // grass clump ambient occlusion / depth darkening in gaps
            float grassAO = 0.58 + 0.42 * (1.0 - gap * 0.7) * (0.75 + 0.25 * clumpHi);
            grassLit = grassC * (sunRad * ndlG * sh / PI + amb) * grassAO;
        }
        if (rockMask>0.0) {
            float3 rockA = lerp(float3(0.115, 0.108, 0.098), float3(0.310, 0.285, 0.250), biomeLayers(bioP * 0.58 + wp.y * 0.27, 3, 409u));
            float strata = 0.84 + 0.16 * sin(wp.y * 2.6 + 5.0 * biomeLayers(bioP * 0.30, 2, 410u));
            rockA *= strata * (0.78 + 0.45 * biomeLayers(bioP * 2.4, 2, 411u) * noiseAA(pix,2.4));
            rockLit = rockA * (sunRad * ndl * sh / PI + amb) * 1.1;
        }
    }
    // subtle macro cavity shading from the already-computed height gradient (no extra fetches)
    float conc = saturate((g.x * g.x + g.y * g.y) * 1.5) * 0.18;
    litSand *= 1.0 - conc;

    // Immersed grains have no air/water film to mirror the sky or the
    // solar disc. Skip the planar texture, gloss and film shading entirely.
    if (camUnder && dbg < 0.5)
        return float4(applyUnderwaterFog(litSand, cam, wp, sunRadFull, skyAmb), 1.0);

    // A connected film fills most grain-scale relief. Use the same filtered
    // normal for the solar lobe and planar sky reflection. As the footprint
    // outgrows a ripple, its unresolved slopes widen the microfacet lobe.
    float wetIndent = fpDep * fpWet;
    // A saturated pore network darkens sand before it becomes a
    // continuous mirror. A receding sheet bridges rough grain tops.
    // The capillary bundle estimate r² = 8k / porosity gives a
    // characteristic pore throat. Compare its wetting pressure with
    // the head of the capillary fringe. Larger pores drain sooner.
    float porosity = sedimentBlend(0,dune,gravel).w;
    float permeability = sedimentBlend(1,dune,gravel).x;
    float throat = sqrt(8.0*permeability/max(porosity,0.05))*(1.0-0.48*pack);
    float drainage = 1000.0*gravAccel()*u.p5.z*throat/(2.0*0.072);
    float onset = lerp(0.39,0.74,drainage/(1.0+drainage));
    float poreFill = smoothstep(onset,1.0,wet+0.16*wetIndent);
    float connected = max(sheetCover,max(poreFill*wet,wetIndent));
    float film = saturate(connected)*(1.0-0.52*gravel);
    float2 glossSlope = macroSlope + grains*(1.0-0.82*film);
    float3 glossN = normalize(float3(-glossSlope.x,1.0,-glossSlope.y));
    float roughDist = saturate(1.0 - 0.65*a2 - 0.35*a3);
    float porousAlpha = lerp(0.48+0.05*gravel-0.13*wet,0.064,polish);
    float meniscus = (1.0-sheetCover)*(1.0-0.7*wetIndent);
    float alpha = lerp(porousAlpha,0.034 + 0.042*roughDist + 0.05*gravel + 0.085*meniscus,film);
    float cosT = saturate(dot(glossN,V));
    // Approximate visible index of a saline film, limited to dilute brines.
    float index = 1.333+0.00018*clamp(ground.y*domBlend*u.p17.y,0.0,70.0);
    float ratio = (index-1.0)/(index+1.0);
    float f0 = lerp(0.044,ratio*ratio,film);
    float Fs = FresnelSchlick(cosT,f0);
    float3 reflPlanarS = 0.0;
    float3 reflS = skyAmb;
    if ((film>0.005 && sheetCover<1.0) || (dbg>4.5 && dbg<5.5)) {
        float3 R = reflect(-V,glossN);
        float visible = smoothstep(-alpha,alpha,R.y);
        R.y = max(R.y,0.004);
        R = normalize(R);
        float3 skyReflS = sampleSky(skyTex,sampSky,R);
        reflPlanarS = skyReflS;
        if (passMode<0.5 && u.p18.y>0.0) {
            // Use the same mirrored camera as the water, including on
            // sloping banks above the reference plane.
            float tPlane = (u.p9.z-wp.y)/max(R.y,0.03);
            float3 flatR = float3(-V.x,V.y,-V.z);
            float3 hit = wp + R*clamp(tPlane,-0.16*dist,0.16*dist) + (R-flatR)*(0.36*dist);
            float4 clip = reflWorldToClip(hit);
            float2 uv = clip.xy/max(clip.w,1e-4)*0.5+0.5;
            float2 edges = min(uv,1.0-uv);
            float edge = smoothstep(0.006,0.09,min(edges.x,edges.y));
            if (clip.w>1e-4 && edge>0.0) {
                float2 radius = float2(0.62/max(u.camUp.w,0.1),0.78)*alpha*0.088;
                float3 planar = reflTex.SampleLevel(sampClamp,uv+radius,0).rgb
                              + reflTex.SampleLevel(sampClamp,uv-radius,0).rgb;
                reflPlanarS = lerp(skyReflS,planar*0.5,edge*u.p18.y);
            }
        }
        reflS = lerp(litSand,reflPlanarS,visible);
    }
    // Smith masking for a grazing view of the discontinuous film.
    float Gv = 2.0*cosT/max(cosT+sqrt(alpha*alpha+(1.0-alpha*alpha)*cosT*cosT),1e-5);
    float reflWeight = Fs*film*Gv;
    float3 sandCol = lerp(litSand,reflS,reflWeight);
    // GGX returns D*G/(4 N.L N.V). Include the dielectric Fresnel term
    // using the incidence on the half-vector, including on exposed quartz.
    if (sh>0.0 && dot(glossN,L)>0.0) {
        float Fh = FresnelSchlick(sqrt(saturate(0.5+0.5*dot(L,V))),f0);
        float masking = lerp(0.24+0.24*wet,1.0,max(film,polish));
        float specS = ggxSpecAlpha(glossN,L,V,alpha);
        sandCol += sunRad * (masking*Fh*specS*saturate(dot(glossN,L))*sh*sunMask);
    }
    sandCol = lerp(sandCol,grassLit,grassMask);
    sandCol = lerp(sandCol,rockLit,rockMask*(1.0-0.45*grassMask));
    if(u.skyWeight[1].w>0.0 && elevAbove>.26 && h<.015 && dbg<.5) {
        float deposition = litterTex.SampleLevel(sampClamp,.5+p/1024.0,0).r;
        float base = surfaceChart() ? growth * smoothstep(1.4,6.0,elevAbove) *
            (1.-sandWorld[0].habitat.w)*(.41+.44*humidity) : 0.;
        float cover = saturate(max(deposition*1.32,base)+.22*clump.x+.33*mound.x);
        float mask = u.skyWeight[1].w * smoothstep(.12,.66,cover)
                   * smoothstep(.26,1.35,elevAbove) * (1.-smoothstep(.29,.74,slopeG))
                   * (1.-rockMask) * (1.-smoothstep(.0,.015,h));
        if(mask>.001) {
            float a5 = noiseAA(pix, 34.0);
            float fine = a5>0.015 ? sandRelief(mp,34.0,float2(1,0),436u).x*a5 : 0.0;
            float2 smallSlope = mound.yz*.055+clump.yz*.036;
            float2 normalXZ = -g - fpSlope - smallSlope.x*b.xy - smallSlope.y*b.zw;
            float3 groundLit = forestFloor(mp,b,pix,normalXZ,L,sh,sunRad,amb,
                wet,humidity,grassMask,deposition,patchN,mound.x,clump.x,vein,fine);
            sandCol=lerp(sandCol,groundLit,mask);
        }
    }

    // Dry, unstranded sand needs neither the two foam grids nor bubble optics.
    FoamSample foamState = zeroFoamSample();
    if (h>SWASH_DRY_EPS || strand>0.0018) {
        float foamIn;
        foamState = sampleFoamPopulation(foamTex, foamAuxTex, p, foamIn);
        if (domBlend<0.999) foamState = blendFoamSamples(zeroFoamSample(),foamState,domBlend);
    }
    // ---------------- simulated thin water sheet (h > minDepth) over the bed
    float3 col = sandCol;
    if ((sheetCover > 0.0005 || h > SWASH_DRY_EPS) && passMode < 0.5 && !camUnder) {
        // Free-surface normal: eta = bed + h, so grad(eta) = grad(bed) + grad(h) (at rest
        // grad(h) = -grad(bed) => flat water normal). Clamp slope, add flow micro-ripples.
        float2 hg = clamp(g + swashHeightGrad(swashTex, p, 0.5), -0.45, 0.45);
        float2 vel = h > 1e-3 ? clamp(float2(qx, qy) / h, -3.0, 3.0) : float2(0.0, 0.0);
        float pixFoot = dist * (2.0 * u.camRight.w / max(u.p0.y, 1.0)) / max(V.y, 0.07);
        float2 waterMicro = flowRipples(p, vel, t, h, pixFoot) * noiseAA(pixFoot, 3.1);
        float3 Nw = normalize(float3(-(hg.x + waterMicro.x), 1.0, -(hg.y + waterMicro.y)));
        float popOn = u.p7.w;
        float2 foamBubbles = float2(foamState.Gb, foamState.a_b);
        // Focus the direct beam only. A shallow film inherits the
        // local wet sediment, with a vanishing footprint at its dry edge.
        float3 beam = waterSunDir(L);
        float focus = 1.0;
        if (sh>0.0 && h>0.012) {
            float3 T = refract(-V,Nw,1.0/WATER_IOR);
            float2 surface = p+V.xz*(h/max(0.15,V.y-dot(hg,V.xz)));
            float2 bottom = surface+T.xz*bedRayLength(h,-T.y,dot(T.xz,g));
            float gain = focusedSunlight(bottom,t,h,pixFoot,packetStrength(p,h),hg);
            focus = lerp(1.0,gain,1.0-simFoamOpacity(foamF));
        }
        float projected = saturate(dot(Ns,beam))*saturate(L.y)/beam.y;
        float3 bedSun = sand*sunRad*(sh*sunMask*solarEntry(L.y)*focus*projected/PI);
        float3 bedCaustic = sand*(0.92*amb)+bedSun;
        float3 waterCol = shadeWaterSurfaceCore(p, wp, Nw, V, dist, h, vel, simFoamOpacity(foamF), sedTint, t,
                                                bedCaustic, sunRad, skyAmb, L, sh, 0.78, uvS,
                                                skyTex, sampSky, reflTex, sampClamp,
                                                foamState, foamBubbles, popOn, pixFoot,false,0,bedSun,h);
        col = lerp(col, waterCol, sheetCover);
    }

    // ---------------- stranded dry foam crust from bed.b (population slab + cracks)
    if (strand > 0.0018 && passMode < 0.5) {
        col = applyStrandedFoam(col, p, strand, foamState.dx, foamState.dz, foamState.age,
                                Ns, L, sh, sunRad, skyAmb, pix, sedTint, sheetCover);
    }

    // Snow cover follows accumulated water equivalent and retreats as it
    // thaws. Foot compression and grain-scale variation break up thin cover.
    if (stores.x>0.0 || stores.z>0.0) {
        float exposed = 1.0-sheetCover;
        float snow = smoothstep(0.01,0.28,stores.x*(0.5+patchN)) * exposed;
        // Solid salt is in g/m². One micrometre of halite is ~2.16 g/m².
        // A mottled coat grows preferentially in pores, then saturates.
        float sites = clamp(1.0-1.6*variation+0.48*dusty-0.3*pack,0.2,2.0);
        float crust = (1.0-exp(-stores.z*sites/2.16))*(1.0-wet)*exposed;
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
        col = applyUnderwaterFog(col, cam, wp, sunRadFull, i.sky);
    } else {
        float3 hazeCol = hazeColor(skyTex, sampSky, vdir);
        float fog = hazeFadeFactor(dist);
        col = lerp(col, hazeCol * 0.98, fog);
    }

    if (dbg > 0.5) {
        if (dbg < 1.5) return float4(sheetCover, wet, reflWeight, 1.0);
        if (dbg < 2.5) return float4(Ns * 0.5 + 0.5, 1.0);
        if (dbg > 4.5 && dbg < 5.5) return float4(reflPlanarS, 1.0);
    }
    float uncovered = (1.0-sheetCover)*(1.0-saturate(reflWeight));
#ifdef TL_TERRAIN_RAYS
    // The ray pipeline already integrates blocked sky over the same area.
    uncovered *= 1.0 - saturate(u.p5.w)*(1.0-smoothstep(10.0,14.0,dist));
#endif
    float3 incoming = sunRad*(sh*ndl/PI) + amb;
    return float4(col,protectedLight(amb*uncovered,incoming));
}
