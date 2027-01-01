#include "cloud_field.slang"

// CPU table of single-scattering phase functions, with the forward delta
// removed. Uniform in angle and log radius. Read only once per view ray.
[[vk::binding(36,0)]] Texture2D<float4> dropletPhaseTex;
float4 dropletPhase(float mu,float radiusUm){
    float a=acos(clamp(mu,-1.0,1.0))*(255.0/PI);
    float r=4.0*clamp(log2(radiusUm),0.0,6.0);
    float2 uv=(float2(a,r)+.5)/float2(256,25);
    return dropletPhaseTex.SampleLevel(sampClamp,uv,0);
}

float phaseHG(float cosT, float g) {
    float g2 = g*g;
    float d = max(1.0 + g2 - 2.0*g*cosT, 1e-4);
    return (1.0 - g2) / (4.0 * PI * d * sqrt(d));
}

// Compress the angular distribution into its total and first moment.
// The nonnegative quadratic is the second-order Legendre expansion
// of the delta-scaled phase function, using a forward axis along the
// computed flux. A path to the eye travels in the opposite ray direction.
float diffuseSource(float4 transport,float3 dir,float g){
    float2 ignored;
    float4 moment=climateField(transport.xyz,true,ignored);
    float3 anisotropy=moment.xyz/max(moment.w,1.e-7);
    float3 forward=anisotropy*(g/(1.+g));
    float mu=-dot(forward,dir);
    float phase=1.+3.*mu+2.5*(3.*mu*mu-dot(forward,forward));
    return moment.w*phase/(4.*PI);
}

// Finite ice veil above the lower deck. A camera crossing it samples only
// the remaining column. Downward rays see its light in front of the clouds.
float4 highIceClouds(float3 dir, float3 sd, float3 sunRad, float cover, float surfaceDistance) {
    float up = abs(dir.y);
    if (up < 0.04) return 0;
    float height = max(8200.0, u.p15.y + 1300.0) - u.camPosTime.y;
    float t = height / dir.y;
    float halfDepth = 130.0 / up;
    if (t <= -halfDepth) return 0;
    float enter = max(0.0, t - halfDepth);
    float exit = min(t + halfDepth, surfaceDistance);
    if (exit <= enter) return 0;
    float2 p = (u.camPosTime.xz + dir.xz * (0.5 * (enter + exit)) - u.p15.zw * cloudTime()) / 21000.0;
    float2 wind = u.p15.zw;
    float2 stretch = wind * dot(wind, p) / max(dot(wind, wind), 0.25);
    float4 veil = cloudNoiseTex.SampleLevel(sampNoise, p*0.68 + float2(0.38,0.2), 0);
    float2 fibres = 1.82*p - 1.15*stretch + veil.rg*0.12;
    float4 ice = cloudNoiseTex.SampleLevel(sampNoise, fibres, 0);
    float coverage = smoothstep(0.48, 0.75, dot(ice.ga, float2(0.33, 0.24)) + 0.43*veil.g);
    // Thin-layer approximation with a capped slant path at grazing angles.
    float optical = coverage * cover * 0.075 * min(exit - enter, 520.0) / 260.0;
    float opacity = (1.0 - exp(-optical)) * smoothstep(0.04, 0.32, up);
    float3 light = sunRad * (0.145 + 0.25 * phaseHG(dot(dir, sd), 0.55));
    return float4(light * opacity, opacity);
}

// Quadratic partitions approach cubic for dense live cells to spend more
// samples near the illuminated edge of the cloud. Each integration bin
// is clipped to the slab before evaluating its midpoint.
float cloudLightDepth(float3 q, float3 lightStep, float threshold, float density,
                      float sigma, float reach, int shadowSteps, float3 uvw, float3 climateStep,
                      float volume, bool proceduralOnly) {
    float exitDist = (1.0 - q.y) / max(lightStep.y, 1e-7);
    float end = min(exitDist, reach);
    // At the default medium and high settings the first cubic bin
    // spans at most 76 m. Reuse the detailed local extinction.
    bool reuse = volume >= 1.0 && shadowSteps > 2;
    float invSteps = 1.0 / float(shadowSteps);
    // At the usual three procedural shadow steps all midpoints are known
    // before the first sample. Issue the independent texture reads together,
    // keeping the runtime step spacing and front-to-back integration order.
    if (proceduralOnly && shadowSteps == 3) {
        float3 f = float3(1, 2, 3) * invSteps;
        precise float3 edge = f*f*end;
        float3 mid = 0.5 * (float3(0, edge.xy) + edge);
        float a = cloudBulkDensity(q + lightStep*mid.x, threshold);
        float b = cloudBulkDensity(q + lightStep*mid.y, threshold);
        float c = cloudBulkDensity(q + lightStep*mid.z, threshold);
        float front = min(42.0, 0.31*edge.x);
        float path = a*(edge.x - front) + front*density;
        path += b*(edge.y - edge.x);
        path += c*(edge.z - edge.y);
        return sigma * path;
    }
    float start = reuse ? end*invSteps*invSteps*invSteps : 0.0;
    float thickness = density*start;
    for (int j = reuse ? 1 : 0; j < shadowSteps; ++j) {
        float f = float(j + 1) / float(shadowSteps);
        float next = f*f*end;
        next *= lerp(1.0, f, volume);
        float3 lp = q + lightStep * (0.5 * (start + next));
        float bulk;
        if (volume > 0.0) {
            float3 probe = uvw + climateStep * (0.5 * (start + next));
            bulk = climateExtinction(lp, probe, threshold, 0.0, false).x;
            if (j == 0 && shadowSteps > 2) bulk = lerp(bulk, density, volume);
        } else bulk = cloudBulkDensity(lp, threshold);
        // The resolved edge contributes to the near light path before
        // the lower frequency extinction estimate takes over.
        float front = (j == 0) ? min(42.0, 0.31*next) : 0.0;
        thickness += bulk * (next - start - front) + front * density;
        start = next;
    }
    return sigma * thickness;
}

// Distance at grid coordinate f is f + f*f/16400 metres. Its inverse
// spaces samples more densely near the eye, independent of ray angle.
static const float CLOUD_GRID_RANGE = 16400.0;
float cloudGridCoord(float t) {
    return 2.0*t / (1.0 + sqrt(1.0 + 4.0*t/CLOUD_GRID_RANGE));
}

// Returns premultiplied radiance and apparent opacity after aerial
// perspective. Solar visibility uses the unblurred optical depth.
float4 marchVolumetricClouds(float3 dir, float3 sd, float3 skyAmb, out float cloudTrans,
                             float surfaceDistance, bool proceduralOnly = false) {
    cloudTrans = 1.0;
    float depth = u.p15.y - u.p15.x;
    if (depth <= 10.0 || u.p3.w < 0.002) return 0;
    float3 cam = u.camPosTime.xyz;
    float t0 = 0.0, t1 = min(CLOUD_CUTOFF, surfaceDistance);
    if (abs(dir.y) < 1e-6) {
        if (cam.y <= u.p15.x || cam.y >= u.p15.y) return 0;
    } else {
        float2 hit = (u.p15.xy - cam.y) / dir.y;
        t0 = max(0.0, min(hit.x, hit.y));
        t1 = min(t1, max(hit.x, hit.y));
    }
    if (t1 <= t0 + 0.05) return 0;

    int maxSteps = max(8, int(u.p13.y + 0.5) * 2);
    int shadowSteps = max(1, int(u.p13.w + 0.5));
    if (u.camFwd.w > 0.5) maxSteps = max(8, (maxSteps * 2) / 3);

    float scale = max(u.p13.z, 0.05);
    float invPeriod = 1.0 / (CLOUD_PERIOD * scale);
    float3 origin = cloudCoord(cam + t0*dir, invPeriod, 1.0 / depth);
    float3 dq = cloudDelta(dir, invPeriod, 1.0 / depth);
    float3 dl = cloudDelta(sd, invPeriod, 1.0 / depth);
    float threshold = cloudThreshold(saturate(u.p3.w));
    float volume = proceduralOnly ? 0.0 : u.weather.x;
    bool live = volume > 0.0;
    float sigma = live ? 1.0 : max(u.p16.x, 0.0005);
    float3 climateOrigin = climateCoord(cam + t0*dir);
    float3 climateDir = climateDelta(dir);
    float3 climateSun = climateDelta(sd);
    float traversal = cloudTraversal(depth, scale);
    float path = min(t1 - t0, traversal);
    // Keep sample distances on a radial lattice even as the intersection
    // with the cloud base moves quickly across the horizon. Reserve one
    // interval for the sum of the two partial bins at entry and exit.
    float f0 = cloudGridCoord(t0);
    float f1 = cloudGridCoord(t0 + path);
    float limit = cloudGridCoord(traversal);
    float ds = min(limit / float(maxSteps-1), (f1-f0) / 7.0);
    float first = f0 + ds * (1.0 - frac(f0 / ds));
    float detail = 1.0 - smoothstep(120.0, 280.0, ds * (1.0 + 2.0*f0 / CLOUD_GRID_RANGE) / scale);
    float reach = min(2050.0 * scale, 0.92 * depth);

    float cosS = dot(dir, sd);
    float g = clamp(u.p16.y, 0.0, 0.95);
    // Convolving two Henyey-Greenstein lobes multiplies their g values.
    // Include paths that switch between the forward and backward lobes.
    const float a = 0.72, b = 0.28, back = -0.22;
    float ph = a*phaseHG(cosS, g) + b*phaseHG(cosS, back);
    float radius = u.skyWeight[3].w;
    float4 droplet = float4(ph,ph,ph,.85);
    if (live && radius>0.0) droplet=dropletPhase(cosS,radius);
    float ph2 = a*a*phaseHG(cosS, g*g) + 2.0*a*b*phaseHG(cosS, g*back)
              + b*b*phaseHG(cosS, back*back);
    float ph3 = a*a*a*phaseHG(cosS, g*g*g) + 3.0*a*a*b*phaseHG(cosS, g*g*back)
              + 3.0*a*b*b*phaseHG(cosS, g*back*back) + b*b*b*phaseHG(cosS, back*back*back);
    // Approximate the fraction of the surface air column above the slab.
    float column = exp(-(u.p15.x + 0.4*depth) / 6800.0);
    float3 sun = u.sunColor.rgb * u.sunDir.w * pow(saturate(u.p8.yzw), column);
    float3 ground = sun * (0.024 * saturate(sd.y));
    float3 accum = 0;
    float liquidBeam = 0;
    // Resolve a deeper optical tail near the bright solar disc.
    float stopT = cosS > 0.9995 ? 0.00008 : 0.004;
    if (live) stopT += 0.006 * u.weather.x * (1.0 - smoothstep(0.8, 0.995, cosS));
    float T = 1.0;
    float meanPath = 0.0;
    float near = 0.0;
    for (int i = 0; i < maxSteps; ++i) {
        if (near >= path) break;
        float boundary = first + float(i)*ds;
        float far = min(path, max(near, boundary*(1.0 + boundary/CLOUD_GRID_RANGE) - t0));
        float t = 0.5 * (near + far);
        float3 q = origin + dq*t;
        float density;
        float3 uvw = climateOrigin + climateDir*t;
        float3 medium = 0;
        float4 transport=0;
        float2 beam=0;
        if (live) {
            medium = climateSample(q, uvw, threshold, detail, true,transport,beam);
            density = medium.x;
        } else density = cloudDensity(q, threshold, detail);
        if (density > (live ? 1e-6 : 0.001)) {
            float tau = 0.0;
            // Use the regional grid's mean direct beam away from the
            // detailed updrafts. Mix transmissions across the transition.
            float resolved=live && u.skyWeight[2].w>0. ? beam.y : 0.;
            if (sd.y > 0.0 && resolved<1.)
                tau = cloudLightDepth(q, dl, threshold, density, sigma, reach, shadowSteps, uvw, climateSun, volume, proceduralOnly);
            float direct = exp(-tau);
            if(resolved>0.){
                direct=lerp(direct,beam.x,resolved);
                tau=-log(max(direct,1.e-7));
            }
            float t2 = sqrt(direct), t3 = sqrt(t2);
            float powder = 1.0 - exp(-density * sigma * 180.0);
            float scatter = ph * direct + ph2*(t2 - direct) + ph3*(t3 - t2);
            // Beer-Powder term for the unresolved diffuse tail of the phase function.
            // Scattering beyond the first three orders needs some depth.
            // A nearly empty edge should not emit a white rim at every angle.
            scatter += (0.035 + 0.172 * powder) * t3;
            float3 ambient = skyAmb * (0.53 + 0.52*q.y + 0.43*t3) + ground;
            float weight = T * (1.0 - exp(-density * sigma * (far-near)));
            if (live) {
                // Outside the finite weather grid retain the local estimate.
                // The diffuse solve already contains paths from the sun that
                // have scattered once or more. Keep only uncollided sunlight
                // in the direct source to avoid counting energy twice.
                float2 phases = medium.yz / density;
                float liquid = saturate(1.0-phases.x-phases.y);
                float tail = 1.0 / (1.0 + 0.22*tau);
                float diffuse = 0.63 + 0.54*powder;
                scatter += 0.129*diffuse*(tail - t3)*(u.weather.x + 0.40*phases.x);
                if(transport.w>.0 && u.skyWeight[2].w>.0) {
                    float w0=lerp(.999,.995,phases.x);
                    float moment=.85*.999 + (.80*.995-.85*.999)*phases.x + (droplet.a-.85)*.999*liquid;
                    float field=diffuseSource(transport,dir,moment/w0);
                    scatter=lerp(scatter,w0*(ph*direct+field),saturate(transport.w));
                    liquid*=lerp(1.,w0,saturate(transport.w));
                }
                scatter *= 1.0 - 0.42*phases.y;
                liquidBeam += weight*liquid*direct*(1.0-0.42*phases.y);
                ambient *= lerp(1.0, 0.94 + 0.21*tail + 0.16*q.y, u.weather.x) * (1.0 - 0.34*phases.y);
            }
            accum += weight * (sun * scatter + ambient);
            meanPath += t * weight;
            T -= weight;
            if (T < stopT) break;
        }
        near = far;
    }
    // Replace just the directly illuminated liquid contribution. Ice,
    // falling water and orders that have already scattered are separate.
    accum += sun*(liquidBeam*u.weather.x)*(droplet.rgb-ph);
    float horizonFade = cloudHorizonFade(t0);
    float dist = t0 + meanPath / max(1.0 - T, 1e-5);
    float contrast = horizonFade * exp(-dist * (0.000024 + 0.000016*u.p3.z));
    if (live) contrast *= exp(-u.weather.x * max(0.0, dist - 4300.0) * 0.000041);
    cloudTrans = lerp(1.0, T, horizonFade);
    return float4(accum * contrast, (1.0 - T) * contrast);
}
