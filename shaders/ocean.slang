// Displaced spectral sea and shallow-water surface. The overlap uses the
// solver depth, slope, sediment, flow, gas and bubble moments. Both water
// meshes share the same optical response and atmospheric limit.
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
[[vk::binding(25, 0)]] Texture2D<float4> foamTex;      // surface air, submerged air and number
[[vk::binding(26, 0)]] Texture2D<float4> foamAuxTex;   // material displacement, number and age
[[vk::binding(13, 0)]] Texture2D<float4> cloudNoiseTex;
[[vk::binding(17, 0)]] Texture3D<float4> cloudShapeTex;
[[vk::binding(18, 0)]] SamplerState sampNoise;
#include "cloud_shadow.slang"

struct VSIn { [[vk::location(0)]] float2 xz : POSITION; };
struct VSOut {
    float4 pos : SV_Position;
    [[vk::location(0)]] float3 wp : TEXCOORD0;
    [[vk::location(1)]] float2 simSlope : TEXCOORD1;
    [[vk::location(2)]] nointerpolation float3 irradiance : TEXCOORD2;
};

// Continuous bilinear sample of the obstacle-baked swash bed (cell centres at integer texels).
// Eliminates the 0.25 m nearest-texel stair-step in the ocean vertex drape.
float swashBedAt(float2 p, out float2 slope, out float waterDepth, out float relief) {
    relief = 0.0;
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
    relief = max(max(v00,v10),max(v01,v11))-min(min(v00,v10),min(v01,v11));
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
float oceanVertexHeight(float2 p, float t, float depth, float distCam) {
    // Use the same displaced components, phases and breaking limit as the
    // camera probe, swash inlet and oceanWaveField(). Include only waves
    // resolved by the geometry in the outer logarithmic grid.
    float attDist = 1.0 - smoothstep(500.0, 2600.0, distCam);
    if (attDist<=0.0) return 0.0;
    float cell = max(1.0, max(1.0 + 0.070 * (abs(p.x) - 140.0), 0.70 + 0.075 * (-72.0 - p.y)));
    float pix = distCam * (2.0 * u.camRight.w * u.p0.w);
    float chop = 0.55 * clamp(u.wave.hdr[2].w, 0.0, 2.0);
    float fade = smoothstep(0.0, 0.55, depth) * smoothstep(-0.02, 0.22, depth);
    float sum = 0.0, h = 0.0;
    int n = min(10, int(u.wave.hdr[0].x + 0.5));
    for (int j = 0; j < n; j++) {
        float4 A = u.wave.compA[j], B = u.wave.compB[j];
        if (A.w <= 1e-4 || B.w >= 3.5) continue;
        float ks;
        float k = waveDispersionShoal(A.z, depth, ks);
        float a = A.w * ks * fade;
        sum += a;
        float attMesh = 1.0 - smoothstep(0.19, 0.50, cell * k / TAU);
        float attPix  = 1.0 - smoothstep(0.12, 0.46, pix * k / TAU);
        float ph = B.x * t - k * dot(A.xy, p - float2(0.0, WAVE_Z0)) + B.y;
        h += a * sin(ph) * (1.0 + chop * cos(ph)) * attMesh * attPix * attDist;
    }
    return h * min(1.0, 0.78 * max(depth, 0.05) / max(sum, 1e-4));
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
        float simHv, relief;
        float swBed = swashBedAt(p,o.simSlope,simHv,relief);
        simSurf = swBed + simHv;
        // Only drapes onto the solver surface where there is actually water; dry rock/land
        // vertices keep the flat sea surface so no tall dry vertex stretches a triangle wall
        // across adjacent wet pixels (fragments on dry cells are discarded anyway).
        float wetW = smoothstep(0.0, 0.012, simHv);
        // Run-up lifts the interface over gentle banks above the
        // tide. Keep the original guard where a raised obstacle or a
        // sharp step could otherwise pull up a whole triangle.
        float raised = smoothstep(tide-0.04,tide+0.10,swBed);
        float obstacle = smoothstep(0.035,0.12,max(relief,abs(swBed-bed)));
        wetW *= 1.0-raised*obstacle;
        weight = simRect * wetW;
    }
    if (weight < 1.0 && depth > 0.0)
        wp.y += oceanVertexHeight(p, u.p1.x, depth, distCam);
    wp.y = lerp(wp.y, simSurf, weight);
    o.wp = wp;
    // These five sky samples only depend on the current sun and sky LUT.
    // Keep the original irradiance for the bed and its diffuse 1/pi scale.
    o.irradiance = skyIrradiance(skyTex,sampSky,u.sunDir.xyz);
    o.pos = worldToClip(wp);
    return o;
}

struct PacketBudget {
    float2 pressure; // acceleration variance and frequency-weighted moment
    float2 slopes;   // resolved crosswind and along-wind slope variance
};

// Gravity-capillary packets fill the angular and frequency intervals below
// the geometry spacing. Their envelopes move at group speed d(omega)/dk,
// while each carrier travels at phase speed omega/k. A complex envelope
// gives each packet independent amplitude and phase without per-frame noise.
// xy is surface slope, zw is the vertical acceleration in g and quadrature.
float4 windPacket(float2 p, float3 footprint, float time, float wavelength,
                  float2 direction, float phase, float slope, inout PacketBudget stats) {
    float k = TAU / wavelength;
    float along = dot(direction,footprint.xy);
    // The finite-width packet spreads energy around its carrier. Include
    // the envelope bandwidth on a very elongated grazing footprint.
    float variance = along*along + footprint.z;
    // The pixel and finite packet envelope both broaden the footprint.
    // The residual budget receives all power removed by this filter.
    float filter = exp((-1.0/16.0)*k*k*variance);
    float tension = 0.000072*k*k;
    float g = gravAccel();
    float omega = sqrt((g+tension)*k);
    float cg = (g+3.0*tension)/(2.0*omega);
    float x = dot(direction,p);
    float y = dot(float2(-direction.y,direction.x),p);
    // Rotate the two low-frequency channels of the generated noise
    // lattice away from the travel direction, elongating the crests.
    float2 uv = float2(x-cg*time,y*0.92)/wavelength;
    uv = float2(dot(uv,float2(0.8,0.6)),dot(uv,float2(-0.6,0.8)));
    float4 texel = cloudNoiseTex.SampleLevel(sampNoise,uv*0.115+phase,0);
    // Centre each quadrature on the generated 512x512 tile, then
    // normalise to variance 1/2. A DC offset leaves parallel rows.
    float2 envelope = (texel.rg-float2(0.51385,0.49457))*float2(4.497,4.126);
    // Crests bend and disperse inside a packet. Advect this modulation
    // at group speed alongside the two quadratures.
    float ph = omega*time - x*k + phase;
    float twist = 1.9*(texel.b-0.429);
    envelope += float2(-envelope.y,envelope.x)*twist;
    float c = cos(ph), s = sin(ph);
    float2 z = float2(dot(envelope,float2(s,c)),dot(envelope,float2(c,-s)));
    // RMS of the twisted complex envelope is 1.112 on this tile.
    z *= (0.8994*slope)*filter;
    float v = 0.5*slope*slope*filter*filter;
    stats.pressure += v*float2(1.0,2.0*omega);
    stats.slopes += direction*direction*v;
    return float4(-direction*z.y,z);
}

float4 windPacket(float2 p, float3 footprint, float time, float wavelength,
                  float2 direction, float phase, float slope) {
    PacketBudget unused = {0,0};
    return windPacket(p,footprint,time,wavelength,direction,phase,slope,unused);
}

float2 windSlope(float2 p, float3 footprint, float t, float depth, float energy,
                 float fill, float pixFoot, inout float4 moment, out float2 residual, out float strength) {
    float speed = u.wave.hdr[0].y;
    float rms = u.wave.hdr[0].z, tail = u.wave.hdr[1].w;
    float budget = tail*tail+fill;
    float drive = min(u.p2.y*1.55,1.0)*sqrt(saturate(speed/1.5))*smoothstep(0.006,0.21,depth);
    float2 axes = float2(0.5,0.5)+float2(-0.1,0.1)*saturate(speed/1.5);
    // Long waves use a separate screen-space transition. Apply it
    // only to the part of the slope budget outside the short bands.
    float distant = max(0.0,rms*rms-budget)*smoothstep(0.10,2.7,pixFoot);
    residual = axes*(budget+distant);
    strength = 0;
    float blur2 = footprint.z*footprint.z+0.093*dot(footprint.xy,footprint.xy);
    if (blur2 > 48.0 || drive <= 0.0) return 0;
    float2 wind = u.wave.hdr[2].xy;
    float2 crossWind = float2(wind.y,-wind.x);
    float2 q = float2(dot(crossWind,p),dot(wind,p));
    float3 fp = float3(dot(footprint.xy,crossWind),dot(footprint.xy,wind),blur2);
    float2 drift = q - float2(0.0,t*min(0.18*speed,2.5));
    float4 gust = cloudNoiseTex.SampleLevel(sampNoise,drift*0.029,0);
    // The largest packets add to the pressure moment that locates breaking.
    // Capillary waves affect only the interface normal.
    PacketBudget stats = {0,0};
    float4 packet = windPacket(q,fp,t,4.87,normalize(float2( 0.92,0.39)),0.8,0.30,stats)
                  + windPacket(q,fp,t,3.45,normalize(float2(-0.23,0.97)),3.3,0.41,stats)
                  + windPacket(q,fp,t,2.23,normalize(float2(-0.81,0.53)),2.9,0.36,stats)
                  + windPacket(q,fp,t,1.45,normalize(float2( 0.34,0.94)),3.6,0.45,stats);
    float2 dg = packet.xy;
    float2 pressure = stats.pressure;
    // Cull adjacent pairs at twice the longer squared wavelength.
    // Even the best-aligned amplitude then falls below exp(-pi^2/2).
    if (blur2 < 1.48) {
        dg += windPacket(q,fp,t,0.86,normalize(float2(-0.85,0.52)),0.3,0.39,stats).xy
            + windPacket(q,fp,t,0.56,normalize(float2( 0.10,1.00)),2.9,0.40,stats).xy;
    }
    if (blur2 < 0.218) {
        dg += windPacket(q,fp,t,0.33,normalize(float2( 0.63,0.78)),1.1,0.37,stats).xy
            + windPacket(q,fp,t,0.23,normalize(float2(-0.32,0.91)),3.2,0.32,stats).xy;
    }
    if (blur2 < 0.036) {
        dg += windPacket(q,fp,t,0.134,normalize(float2(-0.65,0.76)),1.8,0.31,stats).xy
            + windPacket(q,fp,t,0.086,normalize(float2( 0.81,0.58)),5.9,0.28,stats).xy;
    }
    if (blur2 < 0.0041) {
        dg += windPacket(q,fp,t,0.045,normalize(float2(-0.22,0.87)),4.4,0.24,stats).xy
            + windPacket(q,fp,t,0.023,normalize(float2(-0.96,0.28)),0.6,0.19,stats).xy;
    }
    // Gust and breaker modulation vanish continuously with the drive
    // and before the final packet leaves the projected footprint.
    float turbulent = saturate(sqrt(max(energy,0.0))*1.25);
    float gustGain = 0.88*(gust.a-0.491)+0.38*turbulent;
    float modulation = 1.0+drive*gustGain*(1.0-smoothstep(0.8,8.0,blur2));
    float local = budget*modulation*modulation;
    float variance = local*drive*drive;
    strength = sqrt(variance);
    moment += float4(packet.zw*strength,pressure*variance);
    // Each packet contributes half of its squared amplitude, projected
    // along its own direction. Filtered and skipped power stays in the lobe.
    residual = axes*(local+distant)-stats.slopes*variance;
    return (crossWind*dg.x + wind*dg.y)*strength;
}

// The determinant of the refracted ray map controls the irradiance on
// the bed. Reuse the same travelling packets as the interface. The local
// curvature is -k times the pressure quadrature along the carrier direction.
float focusedSunlight(float2 bottom, float t, float depth, float pixCaust, float strength) {
    float3 beam = waterSunDir(u.sunDir.xyz);
    float path = depth / beam.y;
    // Once the beam loses contrast, the ray-map determinant cannot change the bed light.
    float contrast = noiseAA(pixCaust, 1.3) * (1.0-smoothstep(2.5,6.0,path));
    if (contrast<=0.0) return 1.0;
    float2 wind = u.wave.hdr[2].xy;
    float2 surface = bottom + path*beam.xz;
    float2 q = float2(dot(surface,float2(wind.y,-wind.x)),dot(surface,wind));
    float3 fp = float3(0,0,pixCaust*pixCaust);
    float2 d1 = normalize(float2(0.34,0.94));
    float2 d2 = normalize(float2(-0.85,0.52));
    float2 d3 = normalize(float2(0.10,1.00));
    float bend = path * (beam.y-saturate(u.sunDir.y)/WATER_IOR) * strength;
    float f1 = windPacket(q,fp,t,1.45,d1,3.6,0.45).z * (TAU/1.45);
    float f2 = windPacket(q,fp,t,0.86,d2,0.3,0.39).z * (TAU/0.86);
    float f3 = windPacket(q,fp,t,0.56,d3,2.9,0.40).z * (TAU/0.56);
    float cf1 = bend*(f1*d1.x*d1.x + f2*d2.x*d2.x + f3*d3.x*d3.x);
    float cf2 = bend*(f1*d1.y*d1.y + f2*d2.y*d2.y + f3*d3.y*d3.y);
    float off = bend*(f1*d1.x*d1.y + f2*d2.x*d2.y + f3*d3.x*d3.y);
    float ridge = abs((1.0-cf1)*(1.0-cf2)-off*off);
    // Finite beam spread and integrated pixel width bound the gain on a fold.
    float blur = 0.13 + 0.09*path + pixCaust;
    float gain = sqrt((1.0+blur*blur)/(ridge*ridge+blur*blur));
    return lerp(1.0,clamp(gain,0.36,2.8),contrast);
}

// Current-driven roughness, independent of wind. Two transported
// patches alternate to bound distortion in a shearing flow. The weights
// have unit squared sum to avoid a periodic dip in variance.
float2 currentSlope(float2 p, float2 velocity, float time, float h, float footprint, float energy) {
    float t0 = frac(time*0.5), t1 = frac(t0+0.5);
    float2 a = (p-velocity*(2.0*t0-1.0))*0.22;
    float2 b = (p-velocity*(2.0*t1-1.0))*0.22;
    float2 za = cloudNoiseTex.SampleLevel(sampNoise,a,0).ga-float2(0.495,0.491);
    float2 zb = cloudNoiseTex.SampleLevel(sampNoise,b,0).ga-float2(0.495,0.491);
    float w = abs(2.0*t0-1.0);
    float amp = rsqrt(w*w+(1-w)*(1-w));
    float speed2 = dot(velocity,velocity);
    float froude2 = speed2/(gravAccel()*max(h,0.01));
    float bore = smoothstep(0.16,1.2,froude2);
    float strength = 0.048*saturate(speed2)+0.039*bore+0.033*saturate(energy*3);
    float fade = (1.0-smoothstep(0.04,0.24,footprint))*saturate(h*25.0);
    return lerp(za,zb,w)*float2(4.13,3.43)*(amp*strength*fade);
}

[shader("fragment")]
float4 ocean_fs_main(VSOut i) : SV_Target {
    float3 wp = i.wp;
    float2 p = wp.xz;
    float t = u.p1.x;
    float tide = u.p1.z;
    float dbg = u.p6.z;
    float3 cam = u.camPosTime.xyz;
    float3 toCam = cam - wp;
    bool camUnder = (u.camFwd.w < 0.5) && (u.p6.w > 0.5);
    float dist = length(toCam);
    float3 V = toCam / max(dist, 1e-4);
    float2 uvS = i.pos.xy * u.p0.zw;
    // The horizontal footprint of a pixel lengthens rapidly at grazing
    // incidence. Keep cross-crest detail, but attenuate short slope bands as
    // the long axis expands. Use the analytic footprint to avoid discontinuous
    // derivatives on mesh silhouettes and at the solver boundary.
    float pixelWidth = dist * (2.0 * u.camRight.w * u.p0.w);
    float pixelLength = pixelWidth / max(abs(V.y), 0.012);
    float pixFoot = lerp(sqrt(pixelWidth * pixelLength), pixelLength, 0.24);
    float3 footprint = float3(V.xz*pixelLength,pixelWidth);

    // ---------------- simulation state inside the swash domain
    float inDom;
    float4 sw = swashSample(swashTex, p, inDom);
    float4 bd = swashSample(bedTex, p, inDom);
    // 18 m blend band inside the seaward/lateral domain edges: sim state hands off smoothly to
    // the analytic spectral field (which shares the solver's boundary forcing).
    float simW = swashDomainWeight(p, 18.0);
    float simH = max(sw.r, 0.0);
    float simF = max(sw.a, 0.0);
    float sed = simW*max(bd.g, 0.0);
    // Dry solver cells expose the wet terrain. Avoid computing either the
    // offshore spectrum or the population optics there.
    if (simW > 0.98 && simH <= SWASH_DRY_EPS && dbg < 0.5) discard;
    float bed = (simW<1.0 || dbg>0.5) ? heightSample(heightTex,sampClamp,p) : tide-simH;
    if (dbg > 9.5 && dbg < 14.5) return swashDebugView(dbg, sw, bd, inDom, bed, tide);
    if (simW > 0.98 && simH <= SWASH_DRY_EPS) discard;
    float wdepth = tide-bed;
    float depthEff = max(0.0, lerp(wdepth,simH,simW));
    // Below the foam gate both surface coverage and bed opacity are zero.
    float depthGate = smoothstep(0.004,0.030,depthEff);
    if (depthGate <= 0.0 && dbg < 0.5 && !camUnder) discard;
    if (dbg >= 3.5 && dbg < 4.5 && !camUnder)
        return float4(saturate(wdepth / 3.0), saturate(wdepth / 10.0), 0.0, 1.0);
    float2 grad = 0;
    float crest = 0, foamBreak = 0;
    float4 moment = 0;
    if (simW < 1.0 && wdepth > 0.0)
        oceanWaveField(p,t,wdepth,pixFoot,grad,crest,foamBreak,footprint,moment);
    float2 velS = simW * clamp(sw.gb / max(simH, 0.001), -3.0, 3.0);
    float2 hg = i.simSlope * (1.0 - smoothstep(0.25,3.0,pixFoot));
    if (simW > 0.001 && pixFoot < 0.24 && simH > 0.001 && (dot(velS,velS) > 0.0025 || bd.w > 0.002))
        hg += currentSlope(p,velS,t,simH,pixFoot,bd.w);
    float2 residual;
    float strength;
    // The solver omits the normal-only bands in u.p18.x. Independent
    // spectra add in power. The outside analytic amplitude
    // is multiplied by (1-simW), so replace 1-(1-simW)^2 of its variance.
    float blend = simW*(2-simW);
    float2 small = windSlope(p,footprint,t,depthEff,bd.w*simW,blend*u.p18.x,pixFoot,
                             moment,residual,strength);
    float2 slopes = lerp(grad,hg,simW)+small;
    float3 N = normalize(float3(-slopes.x,1.0,-slopes.y));

    float popOn = u.p7.w;
    float whiteCap = 0.0;
    FoamSample foamBlend = zeroFoamSample();
    if (simW > 0.0 && popOn > 0.5) {
        float foamInside;
        bool skipEmptyLabels = simW>=1.0 && dbg<0.5;
        foamBlend = sampleFoamPopulation(foamTex,foamAuxTex,p,foamInside,skipEmptyLabels);
    }
    if (simW < 1.0) {
        FoamSample offshore = oceanWhitecapSample(moment,foamBreak,depthGate,pixFoot);
        whiteCap = foamCoverageOf(offshore);
        if (simW>0.0) foamBlend = blendFoamSamples(offshore,foamBlend,simW);
        else foamBlend = offshore;
    }

    float foamRaw = popOn>0.5 ? foamCoverageOf(foamBlend) : lerp(whiteCap,simFoamOpacity(simF),simW);
    float foamCoverage = foamRaw*depthGate;
    float foam = foamCoverage;
    if (dbg > 24.5 && dbg < 27.5) {
        return foamDebugView(dbg, foamBlend.Ft, foamBlend.Fr, foamBlend.Gb, foamBlend.age, foamBlend.dx, foamBlend.dz, foamBlend.a_s, foamBlend.a_b, depthEff, V.y);
    }
    if (dbg > 2.5 && dbg < 3.5 && !camUnder)
        return float4(saturate(foam), saturate(foamRaw), saturate(whiteCap), 1.0);

    // ---- water optics: shared physical shading with the beach thin-film sheet
    float3 L = u.sunDir.xyz;
    float3 sunRadFull = sunLightRadiance();
    float3 sunRad = sunRadFull;
    float sh = shadowOnPlane(wp, float3(0,1,0), shadowTex);
    if (sh>0.0) sh *= cloudShadowTrans(wp,L);
    float3 E_sky = i.irradiance;
    float3 skyAmb = E_sky / PI;
    float sedTint = 1.0-exp(-sed*6.0/max(depthEff,0.08));

    // The submerged camera sees the underside of the interface. Skip the
    // above-water bed, planar reflection and glint calculation in this pass.
    if (camUnder) {
        float3 I = -V;
        float cosI = saturate(dot(I, N));
        // Each band has its own critical angle. All three must be reflected
        // independently at the edge of the submerged observer's sky window.
        float3 index = float3(u.waterBeam.w,WATER_IOR,u.waterReturn.w);
        float3 F = float3(fresnelDielectric(cosI,index.r,1.0),
                          fresnelDielectric(cosI,index.g,1.0),
                          fresnelDielectric(cosI,index.b,1.0));
        float3 R = reflect(I, N);
        float3 underCol = waterBodyRadiance(R, sunRadFull, skyAmb);

        // Approximate a single internal reflection on the local seabed plane.
        // Grazing rays return the same column limit as the underwater sky.
        float rDist = max(depthEff, 0.0) / max(-R.y, 0.002);
        if (R.y < 0.0 && rDist < 36.0 && F.b > 0.05) {
            float2 bedP = p + R.xz * rDist;
            float3 beam = waterSunDir(L);
            // A reflected ray fans out twice as fast as the surface normal.
            // Include the unresolved wave slope in the projected footprint.
            float radius = pixFoot + rDist * (pixelWidth / max(dist, 0.1)
                                                     + 2.0 * max(u.wave.hdr[1].w, 0.04));
            float gain = causticGain(bedP, t, depthEff, radius);
            float3 direct = sunRad * (saturate(L.y) * sh * gain / PI) * exp(-WATER_SIGMA * (depthEff / beam.y));
            float3 diffuse = skyAmb * 0.92 * exp(-WATER_KD * depthEff);
            float3 sand = lerp(float3(0.38,0.34,0.27), sandBaseColor(bedP, 1.0), noiseAA(radius, 0.65));
            float3 bottom = sand * (direct + diffuse);
            float3 w = exp(-WATER_SIGMA * rDist) * smoothstep(0.05, 0.35, F)
                     * (1.0-smoothstep(24.0, 36.0, rDist)) * smoothstep(0.0, 0.10, -R.y);
            underCol = lerp(underCol, bottom, w);
        }
        if (F.r < 1.0) {
            // Air-side radiance enters only inside Snell's window. The direct
            // beam is shadowed by clouds and geometry at its entry point.
            float cloud = saturate(u.p18.z) * smoothstep(0.32, 0.95, u.p3.w);
            float visibility = sh * exp(-cloud * (1.8 + 1.3 * saturate(L.y)));
            float3 skyT = 0;
            [unroll] for (int band=0;band<3;++band) {
                if (F[band] >= 1.0) continue;
                float3 T = refract(I,-N,index[band]);
                float angle = length(T-L);
                float halfWidth = min(0.012, index[band]*u.camRight.w*u.p0.w/max(dot(T,N),0.1));
                float disc = 1.0 - smoothstep(0.00465047 - halfWidth,0.00465047 + halfWidth,angle);
                float halo = 0.18*exp(-angle*angle*450.0) + 0.025*exp(-angle*angle*55.0);
                skyT[band] = sampleSky(skyTex,sampSky,T)[band] + sunRad[band]*((disc*1.8+halo)*visibility);
            }
            underCol = lerp(skyT, underCol, F);
        }
        if (foam > 0.001) {
            float3 foamLight = (sunRadFull * (sh * saturate(L.y) / PI) + skyAmb) * 0.8;
            underCol = lerp(underCol, foamLight, saturate(foam * 0.65));
        }
        return float4(applyUnderwaterFog(underCol, cam, wp, sunRadFull, skyAmb), 1.0);
    }

    // The apparent substrate moves with the refracted ray. Trace to a
    // locally planar bed, then band-limit detail over its projected image.
    float3 sandAlb = float3(0.382,0.336,0.270);
    float focus = 1.0;
    if (depthEff < 18.0 && pixFoot < 2.0) {
        float3 T = refract(-V,N,1.0/WATER_IOR);
        float2 bottom = p + T.xz * (depthEff / max(-T.y,0.20));
        float bedFoot = max(pixFoot,depthEff*0.054);
        float bedAA = noiseAA(bedFoot,0.64)*(1.0-smoothstep(9.0,18.0,depthEff));
        sandAlb = lerp(sandAlb,sandBaseColor(bottom,1.0),bedAA);
        if (bedFoot < 0.035) {
            float grain = vnoise2(bottom*31.0,447u);
            sandAlb *= 1.0+(grain-0.5)*0.38*noiseAA(bedFoot,29.0);
        }
        if (depthEff > 0.02 && depthEff < 6.0 && bedFoot<0.6 && L.y>0.0 && sh>0.0 && strength>0.0)
            focus = lerp(1.0,focusedSunlight(bottom,t,depthEff,bedFoot,strength),
                         (1.0-foamCoverage)*smoothstep(0.02,0.18,depthEff)*bedAA);
    }
    float3 sandBed = sandAlb * (sunRad * saturate(L.y) * sh * focus + E_sky * 0.92) / PI;
    float2 foamBubbles = float2(foamBlend.Gb, foamBlend.a_b);
    float3 col = shadeWaterSurfaceCore(p, wp, N, V, dist, depthEff, velS, foamCoverage, sedTint, t,
                                       sandBed, sunRad, skyAmb, L, sh, 1.0, uvS,
                                       skyTex, sampSky, reflTex, sampClamp,
                                       foamBlend, foamBubbles, popOn, pixFoot, true, residual);

    float3 vdir = -V;
    float3 hazeCol = hazeColor(skyTex, sampSky, vdir);
    float fog = hazeFadeFactor(dist);
    float3 horizon = hazeCol + sunRad * 0.02 * pow(saturate(dot(vdir, L)), 8.0);
    horizon = shadedHaze(horizon, skyAmb * u.p16.w, vdir.y);
    // At altitude the finite lateral bathymetry runs out before the ocean
    // grid. Extend the atmospheric limit of the sky through these unobserved
    // cells, tapering the support more gradually as the footprint grows.
    float altitude = max(cam.y-tide,0.0);
    float aerial = smoothstep(25.0,250.0,altitude);
    float side = smoothstep(185.0,505.0,abs(p.x));
    float span = clamp(0.56*altitude,140.0,5400.0);
    if (altitude>25.0) {
        // Looking down, light travels through only the air below the eye.
        // A horizon sample would include the full slant path to space,
        // including the circumsolar aureole even for a steep downward ray.
        // Integrate the same exponential density profiles as sky_gen along
        // a straight path from zero altitude to the observer.
        float4 scale = float4(8000.0,1200.0,810.8108,5000.0);
        float4 column = (1.0-exp(-altitude/scale))*scale*(dist/altitude);
        float3 ray = column.x*float3(6.93e-6,1.355e-5,3.024e-5);
        float3 mie = (column.y + 0.65*column.z + 0.22*column.w)
                     *float3(1.706e-5,2.12e-5,2.75e-5)*u.p3.z;
        float3 tau = ray+1.06*mie;
        float mu = dot(vdir,L);
        float pR = (3.0/(16.0*PI))*(1.0+mu*mu);
        float2 g = float2(0.76,0.28);
        float2 h = rsqrt(1.0+g*g-2.0*g*mu);
        float pM = dot(float2(0.68,0.32), (1.0-g*g)*h*h*h)/(4.0*PI);
        float3 source = (sunRad*(ray*pR+mie*pM)+skyAmb*0.5*(ray+mie))/max(tau,1e-5);
        float3 lit = lerp(source,col,exp(-tau));
        col = lerp(col,lit,aerial);
        fog = lerp(fog,smoothstep(13500.0,20000.0,dist),aerial);
    }
    fog = max(fog, aerial*side*smoothstep(-span,-10.0,p.y));
    col = lerp(col,horizon,fog);

    // Handoff to the high-detail terrain sheet: ocean mesh fades in smoothly over a wider
    // continuous depth band driven by the bilinear bed (softens the waterline seam beyond the
    // polygon resolution); both layers use the same shadeWaterSurface optics and normals.
    // At grazing angles a second copy of the same foam sheet projected
    // onto the bed can land several cells behind the free surface.
    // Keep just the actual interface as that separation becomes visible.
    float parallax = depthEff*length(V.xz)/max(abs(V.y),0.035);
    float drape = smoothstep(0.02,0.12,parallax)*smoothstep(0.025,0.24,foam);
    float alpha = max(smoothstep(0.02, 0.34, depthEff), max(foam*0.95,drape));
    // A transparent drape must leave depth untouched. The sky is drawn
    // after the water, including at dry vertices beyond the world heightmap.
    if (alpha <= 0.0) discard;
    // Beyond the finite terrain mesh the destination would be the black
    // clear value. A shallow fringe there sees the same sky as a dry ray.
    if (alpha < 1.0 && (abs(p.x) > 300.0 || p.y < -140.0 || p.y > 300.0)) {
        float3 background = lerp(sampleSky(skyTex,sampSky,vdir),horizon,aerial);
        col = lerp(background,col,alpha);
        alpha = 1.0;
    }
    return float4(col, saturate(alpha));
}
