#ifndef TIDELINE_CLOUD_FIELD_SLANG
#define TIDELINE_CLOUD_FIELD_SLANG

// The weather map, volume and high-frequency billows are sampled in the same
// wind frame. q.y is height above the condensation base in units of slab depth.
// The other components are horizontal position in units of one volume period.
static const float CLOUD_PERIOD = 7600.0;
static const float CLOUD_CUTOFF = 50000.0;

float cloudTraversal(float depth, float scale) {
    return max(5360.0*scale, 2.1*depth);
}

float cloudHorizonFade(float range) {
    return 1.0 - smoothstep(21000.0, CLOUD_CUTOFF, range);
}

// Keep advection on the solver clock even with the volume slider at zero.
// The headless/manual frame and a dry atmosphere have zero extinction.
float cloudTime() {
    return u.weather.z > 0.0 ? u.weather.y + u.weather.w : u.p1.x;
}

float3 cloudCoord(float3 pos, float invPeriod, float invDepth) {
    float2 advected = (pos.xz - u.p15.zw * cloudTime()) * invPeriod;
    return float3(advected.x, (pos.y - u.p15.x) * invDepth, advected.y);
}

float3 cloudDelta(float3 dir, float invPeriod, float invDepth) {
    return dir * float3(invPeriod, invDepth, invPeriod);
}

float cloudThreshold(float cover) {
    // Inverse fit to the distribution of column condensate. Sparse cover
    // selects isolated updrafts. At high cover the gaps close into a deck.
    float d = cover - 0.45;
    return 0.502 - d * (0.195 + 0.55 * d*d) + 0.12 * (1.0 - smoothstep(0.0, 0.12, cover));
}

// Signed condensation excess. Even the coarsest light and surface queries
// evaluate the weather at the sample position, never at a ray midpoint.
float cloudCore(float3 q, float threshold) {
    float2 uv = q.xz * (CLOUD_PERIOD / 18000.0) + float2(0.09, 0.21);
    float4 weather = cloudNoiseTex.SampleLevel(sampNoise, uv, 0);
    // The condensation floor travels with the low-level wind. A longer
    // ascent bends the upper part of a plume further downwind. Only the
    // direction affects the tilt, so the whole deck still translates as one.
    float2 wind = u.p15.zw * rsqrt(max(dot(u.p15.zw, u.p15.zw), 0.25));
    float h2 = q.y*q.y;
    float2 column = q.xz - wind*h2*(0.069 + 0.177*weather.g);
    float3 p = float3(0.8*column.x + 0.6*column.y, 0.168*q.y, 0.8*column.y - 0.6*column.x);
    p.y -= cloudTime() * 0.000040;
    p += (weather.rgb - 0.5) * float3(0.232, 0.098, 0.191);
    float4 cells = cloudShapeTex.SampleLevel(sampNoise, p + float3(0.32, 0.81, 0.46), 0);
    float water = dot(weather.rgb, float3(0.224, 0.146, 0.02))
                + dot(cells, float4(0.251, 0.173, 0.134, 0.052));
    // The base rises steeply through saturation. Only moist, strong cores
    // survive dilution as entrainment increases toward the inversion.
    float baseWidth = 0.035 + 0.224*weather.a;
    float base = saturate(1.0 - q.y / baseWidth);
    return water - threshold - 0.135*base*base - (0.397 - 0.351*weather.r)*h2;
}

float cloudProfile(float h) {
    return smoothstep(0.0, 0.075, h) * smoothstep(0.0, 0.12, 1.0-h);
}

float cloudBulkDensity(float3 q, float threshold) {
    // Filter the narrow condensation front over unresolved eddies.
    return smoothstep(-0.022, 0.165, cloudCore(q, threshold)) * cloudProfile(q.y);
}

// Add two rising scales of turbulent entrainment to the wind-borne bulk
// field. The volume already contains both cellular and fractal noise.
float cloudDensity(float3 q, float threshold, float detail) {
    float excess = cloudCore(q, threshold);
    if (excess <= -0.042) return 0.0;
    // The perturbation is capped at 0.042, so the skip above is exact.
    float3 p = float3(q.x, q.y*0.24 - cloudTime()*0.00016, q.z);
    float4 b = cloudShapeTex.SampleLevel(sampNoise, p.zxy*4.15 + float3(0.08, 0.35, 0.29), 0);
    float3 eddy = p.yzx * 20.7 + float3(-0.4*p.z, 0.55*p.z, -0.62*p.x) + b.gbr*0.27;
    float4 e = cloudShapeTex.SampleLevel(sampNoise, eddy + float3(0.52, 0.74, 0.30), 0);
    float billows = dot(b - 0.5, float4(0.041, 0.041, 0.078, 0.022));
    float wisps = dot(e - 0.5, float4(0.02, 0.016, 0.033, 0.016));
    excess += min(0.042, billows + detail*wisps);
    return smoothstep(0.0, 0.120, excess) * cloudProfile(q.y);
}

// The atmospheric grid holds liquid, ice and precipitation extinction
// (inverse metres), and the vertical air velocity in metres per second.
// Texture axes are world x, world z, altitude. Each 8-layer weather
// volume is followed by its angular moments. Fine and coarse volumes
// share their physical centre and vertical coordinates.
[[vk::binding(32,0)]] Texture3D<float4> climateTex;

float regionalWeather() {
#ifdef TIDELINE_SKY_PASS
    if (SKY_MODE == 2) return 0.;
#endif
    return u.skyWeight[9].w;
}

float3 climateCoord(float3 wp) {
    float2 xz = wp.xz - u.p15.zw * u.weather.w;
    return float3(xz*(1.0/8000.0) + 0.5625, wp.y*(1.0/3000.0));
}

float3 climateDelta(float3 direction) {
    return float3(direction.xz*(1.0/8000.0), direction.y*(1.0/3000.0));
}

float4 climateField(float3 lookup,bool light,out float2 beam) {
    // Interpolate between the resolutions over the last kilometre of
    // the local volume. Keep every tap inside its own texture brick.
    float2 d=abs(lookup.xy-.5);
    float weight=regionalWeather()*smoothstep(.3125,.4375,max(d.x,d.y));
    float h=clamp(lookup.z,.0625,.9375)*.25+(light ? .25 : 0.);
    float2 regional=(lookup.xy-.5)*.25+.5;
    float3 uvw=float3(clamp(lookup.xy,.0625,.9375),h);
    float3 outerUVW=float3(clamp(regional,.0625,.9375),h+.5);
    float4 local=climateTex.SampleLevel(sampNoise,weight>=1. ? outerUVW : uvw,0);
    beam=float2(local.w,weight);
    if(weight<=0.) return local;
    if(weight>=1.) {
        if(!light) local.w=0.;
        return local;
    }
    float4 outer=climateTex.SampleLevel(sampNoise,outerUVW,0);
    beam=float2(outer.w,weight);
    // Regional vertical motion is unresolved. The weather brick stores
    // the cell-mean sunlight in its place. The angular brick stores power.
    if(!light) outer.w=0.;
    return lerp(local,outer,weight);
}

float3 distantExtinction(float3 q, float threshold, float detail, bool fine) {
    float value = fine ? cloudDensity(q, threshold, detail) : cloudBulkDensity(q, threshold);
    float bulk = log(1.0 + 112.0*u.p16.x) * (1.0/112.0);
    return float3(value * lerp(u.p16.x, bulk, u.weather.x), 0, 0);
}

// Total, ice and precipitation extinction. The light probes need only
// the first component and can discard the phase calculation entirely.
float3 climateSample(float3 q, float3 uvw, float threshold, float detail, bool fine,
                     out float4 transport,out float2 beam) {
    transport=0;
    beam=0;
    // Rounded footprint. Warping the interior transition with the same eddies
    // as the condensate keeps an edge from cutting arcs into distant clouds.
    float2 d = 2.0*uvw.xy - 1.0;
    d *= lerp(1.0,.25,regionalWeather());
    d *= d;
    float radius4 = dot(d, d);
    if (radius4 >= 0.94) return distantExtinction(q, threshold, detail, fine);
    float time = cloudTime();
    float3 p = float3(0.8*q.x + 0.6*q.z, 0.129*q.y - time*0.000037, 0.8*q.z - 0.6*q.x);
    p = p*1.6 + float3(0.32, 0.81, 0.46);
    float4 a = cloudShapeTex.SampleLevel(sampNoise, p, 0) - 0.5;
    radius4 += (a.r + a.b)*radius4*(0.94 - radius4);
    float blend = u.weather.x * (1.0 - smoothstep(lerp(.11,.52,regionalWeather()), 0.94, radius4));
    float3 farField = 0;
    if (blend < 1.0) farField = distantExtinction(q, threshold, detail, fine);
    if (blend <= 0.0) return farField;
    float3 lookup = uvw + a.rbg*float3(0.126, 0.126, 0.077);
    // A small curl on cell boundaries avoids straight vertical cutoffs.
    lookup += a.w * float3(0.021, -0.017, 0.012);
    float4 water=climateField(lookup,false,beam);
    beam.y*=blend;
    transport=float4(lookup,blend);
    float cloud = max(water.x + water.y, 0.0);
    float3 resolved = float3(water.z, 0.0, water.z);
    if (cloud > 0.0) {
        // Rise and shear with the sampled updraft. Incommensurate periods
        // and rotated axes separate the cell envelope from its small curls.
        float lift = water.w / (1.0 + abs(water.w));
        float excess = dot(a.rgb, float3(0.38, 0.22, 0.40))*0.74;
        if (fine) {
            p.y -= 0.018*lift + time*0.000050;
            float4 b = cloudShapeTex.SampleLevel(sampNoise, p.zxy*3.347 + a.rgb*0.182, 0) - 0.5;
            excess += dot(b, float4(0.25, 0.26, 0.39, 0.10))*0.43;
            if (detail > 0.0) {
                float4 e = cloudShapeTex.SampleLevel(sampNoise, p.yzx*11.14 + b.rgb*0.178, 0) - 0.5;
                excess += detail*0.172*dot(e, float4(0.24, 0.03, 0.52, 0.21));
            }
        }
        // More condensate fills a larger share of the unresolved volume.
        // Approximate its expected filling fraction before scaling so that
        // cutting gaps in the coarse field does not simply discard condensate.
        float fill = saturate(cloud / max(2.1*u.weather.z, 0.0005));
        // Nearly saturated overcast fields fill more of each wet cell.
        fill += (1.0 - fill)*smoothstep(0.62, 1.0, u.p3.w)*0.54;
        float edge = 0.149 - 0.197*fill - 0.007*lift;
        // A wider penumbra filters the missing detail for light probes.
        if (!fine) excess += a.w*0.14;
        float width = fine ? 0.077 : 0.121;
        float fraction = smoothstep(edge + 0.036 - width, edge + 0.036 + width, excess);
        float expected = 0.071 + fill*(0.220 + 0.320*fill) + (fine ? 0.006*detail : 0.0);
        float profile = smoothstep(0.0, 0.14, q.y) * smoothstep(0.0, 0.21, 1.0 - q.y);
        float shape = fraction * profile;
        // Dampen the gain near a dry cell, where interpolation can create
        // tiny water paths and the filling estimate is least reliable.
        expected += 0.12*(1.0 - smoothstep(0.0, 0.08, fill));
        float local = cloud / expected;
        // Effective extinction of unresolved gaps. A gamma-distributed
        // optical depth with mean local*d and shape d/168 has mean
        // transmission exp(-effective*d), independent of march step.
        float effective = log(1.0 + local*168.0) * (1.0/168.0);
        resolved.x += shape * effective;
        if (fine) resolved.y = (water.y/cloud) * (shape * effective);
    }
    float3 mix=lerp(farField,resolved,blend);
    transport.w*=resolved.x/max(mix.x,1.e-7);
    return mix;
}

float3 climateExtinction(float3 q, float3 uvw, float threshold, float detail, bool fine) {
    float4 ignored;
    float2 beam;
    return climateSample(q,uvw,threshold,detail,fine,ignored,beam);
}

// Under a weather deck some of the beam that illuminates distant marine
// haze has already scattered. Average over unresolved columns along grazing
// paths, including both the distant ocean haze and the sky beyond the mesh.
float3 shadedHaze(float3 sky, float3 ambient, float elevation) {
    float below = u.p15.x - u.camPosTime.y;
    if (u.weather.x <= 0.0 || u.p3.w < 0.002 || elevation <= -0.025 || below <= 0.0) return sky;
    float slant = below / max(elevation, 0.001);
    float depth = max(0.0, u.p15.y - u.p15.x);
    float shade = u.weather.x * u.p3.w * (1.0 - exp(-depth*u.weather.z));
    float lowSun = 1.0 - smoothstep(0.10, 0.47, u.sunDir.y);
    shade *= (0.145 + 0.58*lowSun) * smoothstep(4500.0, 20100.0, slant);
    shade *= smoothstep(0.0, 85.0, below);
    // The sea-level camera sees sky just below horizontal. At altitude
    // the ocean and its sky fallback already converge towards the horizon.
    float altitude = smoothstep(8.0, 70.0, u.camPosTime.y - u.p1.z);
    shade *= lerp(smoothstep(-0.025, -0.005, elevation),
                  smoothstep(0.0, 0.038, elevation), altitude);
    return lerp(sky, ambient*0.62, shade);
}

#endif
