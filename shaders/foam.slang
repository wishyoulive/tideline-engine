// Layered sea foam optics (included from common.slang, after shared math/noise).
// Implements:
//   - manual bilinear population state sampling (no sampler; matches swashSample conventions)
//   - Kubelka-Munk two-stream slab reflectance/transmittance for thick whitecap Ft + raft Fr
//   - advected material coordinates (dx,dz) for a filtered raft and bubble film
//   - submerged bubble-column extinction/scattering (applyBubbleColumn, exact fallback Gb=0)
//   - stranded dry foam crust (cracks from 3D noise frozen on bed, age-yellowed)
//   - offshore whitecaps transported by the shared directional spectrum
//   - debug views 25-27 helper

struct FoamSample {
    float Ft;   // thick whitecap air volume/area [m]
    float Fr;   // floating raft air volume/area [m]
    float Gb;   // submerged bubble-column air volume/area [m]
    float Nb;   // submerged bubble number/area [1/m^2]
    float dx;   // advected material-coordinate displacement x [m]
    float dz;   // advected material-coordinate displacement z [m]
    float Ns;   // surface bubble number/area [1/m^2]
    float age;  // mean surface/stranded age [s]
    float a_s;  // derived surface mean bubble radius [m]
    float a_b;  // derived submerged mean bubble radius [m]
    float inside;
};

FoamSample zeroFoamSample() {
    FoamSample f;
    f.Ft = 0.0; f.Fr = 0.0; f.Gb = 0.0; f.Nb = 0.0;
    f.dx = 0.0; f.dz = 0.0; f.Ns = 0.0; f.age = 0.0;
    f.a_s = 5.0e-4; f.a_b = 1.5e-4; f.inside = 0.0;
    return f;
}

void foamDerive(inout FoamSample f) {
    float surf = max(f.Ft, 0.0) + max(f.Fr, 0.0);
    float as = 5.0e-4;
    if (surf > 1e-12 && f.Ns > 1e-6) {
        as = pow(3.0 * surf / (4.0 * PI * max(f.Ns, 1e-9)), 0.3333333333);
    }
    f.a_s = clamp(as, 1e-4, 4e-3);
    float ab = 1.5e-4;
    if (f.Gb > 1e-12 && f.Nb > 1e-6) {
        ab = pow(3.0 * f.Gb / (4.0 * PI * max(f.Nb, 1e-9)), 0.3333333333);
    }
    f.a_b = clamp(ab, 1e-5, 2e-3);
}

// The solver stores gas thickness and bubble count per area. Age and
// material displacement belong to the gas. Weight those by surface gas,
// so a dry neighbour cannot stretch the pattern or reset old foam's age.
// RGBA32F filtering is optional on Vulkan, so gather the taps explicitly.
FoamSample sampleFoamPopulation(Texture2D<float4> foamTex, Texture2D<float4> foamAuxTex,
                                float2 xz, out float inside) {
    inside = swashInside(xz);
    FoamSample f = zeroFoamSample();
    if (inside < 0.5) return f;
    float2 g = (xz - float2(SWASH_X0,SWASH_Z0)) / SWASH_CELL - 0.5;
    int2 i = int2(floor(g));
    float2 t = frac(g);
    int2 mx = int2(SWASH_NX-1,SWASH_NZ-1);
    int2 a = clamp(i,int2(0,0),mx);
    int2 b = clamp(i+int2(1,1),int2(0,0),mx);
    float4 weights = float4(1-t.x,t.x,1-t.x,t.x) * float4(1-t.y,1-t.y,t.y,t.y);
    float4 q0 = foamTex.Load(int3(a,0));
    float4 q1 = foamTex.Load(int3(b.x,a.y,0));
    float4 q2 = foamTex.Load(int3(a.x,b.y,0));
    float4 q3 = foamTex.Load(int3(b,0));
    float4 q = max(q0*weights.x + q1*weights.y + q2*weights.z + q3*weights.w,0.0);
    float4 aux0 = foamAuxTex.Load(int3(a,0));
    float4 aux1 = foamAuxTex.Load(int3(b.x,a.y,0));
    float4 aux2 = foamAuxTex.Load(int3(a.x,b.y,0));
    float4 aux3 = foamAuxTex.Load(int3(b,0));
    float4 mass = weights * float4(q0.x+q0.y,q1.x+q1.y,q2.x+q2.y,q3.x+q3.y);
    float4 w = q.x + q.y > 1e-10 ? mass / (q.x+q.y) : weights;
    float3 label = aux0.xyw*w.x + aux1.xyw*w.y + aux2.xyw*w.z + aux3.xyw*w.w;
    f.Ft = q.x; f.Fr = q.y; f.Gb = q.z; f.Nb = q.w;
    f.dx = label.x; f.dz = label.y; f.age = max(label.z,0.0);
    f.Ns = max(dot(weights,float4(aux0.z,aux1.z,aux2.z,aux3.z)),0.0);
    f.inside = 1.0;
    foamDerive(f);
    return f;
}

FoamSample blendFoamSamples(FoamSample a, FoamSample b, float t) {
    float w = saturate(t);
    FoamSample o;
    o.Ft = lerp(a.Ft, b.Ft, w); o.Fr = lerp(a.Fr, b.Fr, w);
    o.Gb = lerp(a.Gb, b.Gb, w); o.Nb = lerp(a.Nb, b.Nb, w);
    // These are intensive properties. The contribution from a dry tap to
    // material displacement or age is zero, regardless of its blend weight.
    float gasA = (a.Ft + a.Fr) * (1.0 - w);
    float gasB = (b.Ft + b.Fr) * w;
    float share = gasB / max(gasA + gasB, 1e-12);
    o.dx = lerp(a.dx, b.dx, share); o.dz = lerp(a.dz, b.dz, share);
    o.Ns = lerp(a.Ns, b.Ns, w); o.age = lerp(a.age, b.age, share);
    o.inside = max(a.inside, b.inside);
    foamDerive(o);
    return o;
}

// Project a volume inventory into patches of thick foam and thin rafts.
// The overlap of independent patches tends to one at large optical depth.
float foamCoverageOf(FoamSample f) {
    float fill = max(f.Ft, 0.0) / 0.0028 + max(f.Fr, 0.0) / 0.00048;
    return 1.0 - exp(-fill);
}

// ---------------------------------------------------------------- 3D detail noise (procedural)
// Non-repeating hash-based 3D value noise evaluated on the advected material label X = p + d;
// no finite 2D lattice to tile/repeat. Value noise is bell-shaped; rank-remap through the
// normal CDF (erf) so coverage thresholds produce smooth, area-proportional lace.
float foamErf(float x) {
    // Abramowitz & Stegun 7.1.26 approximation (|err| < 1.5e-7)
    float s = (x >= 0.0) ? 1.0 : -1.0;
    float ax = abs(x);
    float t = 1.0 / (1.0 + 0.3275911 * ax);
    float y = 1.0 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t
                      - 0.284496736) * t + 0.254829592) * t * exp(-ax * ax);
    return s * y;
}
float foamUniformFromBell(float n, float sigma) {
    return saturate(0.5 + 0.5 * foamErf((n - 0.5) / max(sigma * 1.41421356, 1e-4)));
}
// Single 3D value-noise octave (8 hashes) remapped to ~uniform [0,1]; cheap enough for the
// foam-shaded ocean surf while remaining non-repeating.
float foamNoise3D(float3 x, uint seed) {
    return foamUniformFromBell(vnoise3(x, seed), 0.19);
}

// ---------------------------------------------------------------- Kubelka-Munk two-stream slab
// sigma_s = 3*phi*Q_ext/(4*a), Q_ext=2 ; sigma_a = gamma_w*(1-phi)*WATER_SIGMA
//           + c_org(age)*(0.35,0.65,1.00) age yellowing + c_dirt.
// Returns reflectance R and transmittance T (both <= 1; R -> 0, T -> 1 as d -> 0).
void foamKubelkaMunk(float d, float a_m, float phi, float age, float gammaW, float3 cDirt,
                     out float3 R, out float3 T) {
    float a = max(a_m, 1e-5);
    float sigma_s = 1.5 * phi / a;                 // 3*phi*2/(4*a)
    float c_org = 0.8 * (1.0 - exp(-max(age, 0.0) / 120.0));
    // aged organic/surfactant absorption: yellowing (blue absorbed most)
    float3 sigma_a = gammaW * (1.0 - phi) * WATER_SIGMA
                   + (c_org * 20.0) * float3(0.35, 0.65, 1.00) + cDirt;
    sigma_a = max(sigma_a, 0.0);
    float3 sig_tot = max(sigma_s + sigma_a, 1e-6);
    float3 b = sqrt(sigma_a / sig_tot);
    float3 Rinf = (1.0 - b) / (1.0 + b);
    float3 tau = sig_tot * max(d, 0.0);
    float3 e1 = exp(-b * tau);
    float3 e2 = e1 * e1;
    float3 denom = max(1.0 - Rinf * Rinf * e2, 1e-6);
    R = saturate(Rinf * (1.0 - e2) / denom);
    T = saturate((1.0 - Rinf * Rinf) * e1 / denom);
}

// Value and derivative in a single pass. Use a pair of rotated lattices
// to avoid horizontal/vertical ridges. The material coordinate already
// follows the resolved flow and needs no clock-dependent offset.
float raftNoise(float2 q, uint seed, out float2 grad) {
    float2 i = floor(q), x = q-i;
    float2 t = x*x*(3.0-2.0*x);
    float a = hash21(i,seed), b = hash21(i+float2(1,0),seed);
    float c = hash21(i+float2(0,1),seed), d = hash21(i+1,seed);
    grad = 6.0*x*(1.0-x)*float2(lerp(b-a,d-c,t.y),lerp(c-a,d-b,t.x));
    return lerp(lerp(a,b,t.x),lerp(c,d,t.x),t.y);
}

// Three radially weighted sites on an equilateral lattice avoid square
// terraces where the high-frequency film field crosses its drainage limit.
float foamFloc(float2 x, uint seed) {
    float2 cell = floor(x + (x.x+x.y)*0.36602540);
    float2 d0 = x - cell + (cell.x+cell.y)*0.21132487;
    float2 stepDir = d0.x > d0.y ? float2(1,0) : float2(0,1);
    float2 d1 = d0 - stepDir + 0.21132487;
    float2 d2 = d0 - 0.57735027;
    float3 weight = max(0.0,1.0-2.0*float3(dot(d0,d0),dot(d1,d1),dot(d2,d2)));
    weight *= weight;
    float3 sample = float3(hash21(cell,seed),hash21(cell+stepDir,seed),hash21(cell+1,seed));
    return dot(weight,sample) / max(dot(weight,1.0),1e-6);
}

// At close range clusters of packed bubbles share films. Evaluate the two
// nearest nuclei, using their distance difference for the film and the
// nearest offset for the curved liquid normal. A single hash per site
// supplies both jitter components and the local drainage variation.
float foamFilm(float2 x, float width, out float2 tilt, out float drainage) {
    int2 origin = int2(floor(x));
    float nearest = 9.0, next = 9.0;
    float2 center = 0;
    float drainageRate = 0;
    [unroll] for (int j=-1; j<=1; ++j) {
        [unroll] for (int i=-1; i<=1; ++i) {
            int2 site = origin + int2(i,j);
            uint h = hashU(uint(site.x)*0x9E3779B1u ^ uint(site.y)*0x85EBCA77u ^ 0xF17321Fu);
            float2 jitter = (float2(h&255u,(h>>8)&255u)-127.5)*(0.93/255.0);
            float2 toSite = float2(site) + 0.5 + jitter - x;
            float d = dot(toSite,toSite);
            if (d < nearest) {
                next = nearest;
                nearest = d;
                center = toSite;
                drainageRate = float((h>>16)&255u) * (1.0/255.0);
            } else {
                next = min(next,d);
            }
        }
    }
    float gap = sqrt(next)-sqrt(nearest);
    float film = 1.0-smoothstep(0.0,0.09+width,gap);
    drainage = smoothstep(0.15,0.56,gap)*smoothstep(0.44,0.84,drainageRate);
    tilt = center*(0.10+0.25*film);
    return film;
}

// In a resolved patch, all local gas lies inside the covered fraction. When
// the footprint exceeds a patch, shade its optical average. This avoids both
// painting an opaque film over trace concentrations and losing thin foam.
float3 applyFoamPopulation(float3 col, FoamSample fs, float2 p, float3 N,
                           float3 L, float sh, float3 sunRad, float3 skyAmb,
                           float pixFoot, float sedTint) {
    float Ft = max(fs.Ft, 0.0), Fr = max(fs.Fr, 0.0);
    float gas = Ft + Fr;
    if (gas <= 1e-7) return col;
    float area = foamCoverageOf(fs);
    float a = clamp(fs.a_s, 1e-4, 4e-3);
    float raft = Fr / gas;
    float2 X = p + float2(fs.dx, fs.dz);
    float3 Nf = N;
    float rim = 0.0;
    float coverage = area;
    float thicknessFactor = 1.0;
    float patchAA = 1.0 - smoothstep(0.08, 0.56, pixFoot);
    if (patchAA > 0.0) {
        float2 q = float2(0.8*X.x+0.6*X.y,0.8*X.y-0.6*X.x);
        float2 gp, gt;
        float pocket = raftNoise(1.95*q, 72u, gp);
        float2 r = float2(0.6*q.x-0.8*q.y,0.6*q.y+0.8*q.x);
        float bridge = raftNoise(5.70*r + gp*0.32, 73u, gt);
        float fineAA = noiseAA(pixFoot,16.0);
        float fleck = 0.5;
        float floc = 0.0;
        if (fineAA > 0.015) {
            fleck = foamFloc(18.9*q + 0.53*gt,74u);
            if (pixFoot < 0.023) {
                floc = noiseAA(pixFoot,46.0)*(foamFloc(38.3*r + 0.84*gp + 0.38*gt, 75u)-0.5);
            }
            thicknessFactor += 0.74*fineAA*(fleck-0.5) + floc;
        }
        // Material stretches into connected sheets around open pockets.
        // A broad transition integrates the contour over the pixel.
        float ridge = 1.0 - abs(pocket*2.0-1.0);
        float throat = bridge - 0.50 + 0.15*fineAA*(fleck-0.5);
        float lace = exp(-120.0*throat*throat) - 0.25;
        float score = 0.54*ridge + 0.46*bridge + 0.39*fineAA*(fleck-0.5) + 0.31*floc;
        score += (0.14+0.13*raft)*lace*noiseAA(pixFoot,7.0);
        float quantile = foamUniformFromBell(score - 0.079,0.173);
        float width = clamp(0.06 + pixFoot*2.8,0.06,0.38);
        float patch = smoothstep(1.0-area-width,1.0-area+width,quantile);
        patch *= smoothstep(0.0,0.055,area);
        // Some of the gas remains in unresolved films between patches.
        coverage = lerp(area, patch, 0.95*patchAA);
        float pores = smoothstep(0.14,0.36,floc) * smoothstep(0.14,0.60,fleck);
        coverage *= 1.0 - 0.32*pores;
        thicknessFactor += 0.18*pores;
        float2 foamSlope = float2(0.8*gp.x-0.6*gp.y,0.6*gp.x+0.8*gp.y)*0.18
                         + float2(0.96*gt.x+0.28*gt.y,0.96*gt.y-0.28*gt.x)*0.16*noiseAA(pixFoot,4.5);
        Nf = normalize(N + float3(foamSlope.x,0,foamSlope.y)*patchAA);
        if (pixFoot < 0.010 && coverage > 0.018) {
            float spacing = clamp(15.0*a,0.010,0.024);
            float detail = 1.0-smoothstep(0.08,0.41,pixFoot/spacing);
            if (detail > 0.01) {
                float2 xy = (q + 0.029*gt + 0.009*gp) / spacing;
                float2 tilt;
                float drain;
                float film = foamFilm(xy,pixFoot/spacing,tilt,drain);
                float2 slope = float2(0.8*tilt.x-0.6*tilt.y,0.6*tilt.x+0.8*tilt.y);
                Nf = normalize(Nf + float3(slope.x,0,slope.y)*detail);
                rim = detail*(0.32-film);
                float voids = detail*drain*(0.59+0.28*raft);
                coverage *= 1.0-voids;
                thicknessFactor *= 1.0+0.09*detail;
            }
        }
    }
    if (coverage < 1e-4) return col;

    // Two-stream solution for the combined gas volume at a packing fraction
    // between the thick and raft limits. Ice-blue skylight remains coloured
    // in shadow. Solar energy follows the surface normal and visibility.
    float phi = lerp(0.65,0.75,raft);
    float thickness = thicknessFactor * gas / max(phi*area,1e-6);
    float3 R,T;
    foamKubelkaMunk(thickness,a,phi,fs.age,3.0,
                    saturate(sedTint)*float3(0.5,1.6,2.3),R,T);
    float ndl = saturate(dot(Nf,L));
    float3 light = skyAmb + sunRad * (ndl*sh/PI);
    float3 scattered = R*light*(1.0-0.08*rim);
    return lerp(col, scattered + T*col, coverage);
}

// ---------------------------------------------------------------- submerged bubble column
// Transport optical depth of the bubble population with g=0.85 and
// Qext=2. The unscattered fraction retains the refracted bed and column.
float3 applyBubbleColumn(float3 water, float3 trans, float3 incident,
                         float depth, float cosWater, float2 bubbles) {
    if (bubbles.x <= 1e-12 || bubbles.y <= 1e-6 || depth <= 0.0) return water;
    float tau = 0.225 * bubbles.x / (max(bubbles.y,1e-5)*max(cosWater,0.25));
    tau = min(tau,12.0);
    float3 tauWater = -log(clamp(trans,1e-6,1.0));
    float3 k = sqrt(tauWater*(tauWater+2.0*tau));
    float3 back = tau / max(tauWater+tau+k,1e-6);
    return lerp(water,incident*back/PI,1.0-exp(-tau));
}

// ---------------------------------------------------------------- stranded dry foam crust
// bed.z in legacy inventory units -> d = strand*0.02 m crust, a=0.3 mm, gamma_w=1.5,
// c_dirt=1.5, cracks from 3D noise at p+(dx,dz) frozen on bed, age aux.a.
float3 applyStrandedFoam(float3 col, float2 p, float strand, float dx, float dz, float age,
                         float3 N, float3 L, float sh, float3 sunRad, float3 skyAmb,
                         float pixFoot, float sedTint, float sheetCover) {
    if (strand < 0.0018) return col;
    float avail = 1.0 - 0.55 * saturate(sheetCover);
    float3 X = float3(p.x + dx, 0.73, p.y + dz);
    float crackN = lerp(0.5,foamNoise3D(X / 0.45, 81u),noiseAA(pixFoot,2.22));
    float crack = smoothstep(0.28, 0.60, crackN);
    float A = saturate(strand / 0.05) * avail;
    float d = strand * 0.02 * (0.22 + 0.78 * crack) * avail;
    float3 R, T;
    float3 dirt = float3(0.65, 1.0, 1.5) * 1.5;
    foamKubelkaMunk(d, 3.0e-4, 0.55, max(age, 60.0), 1.5, dirt, R, T);
    float ndl = saturate(dot(N, L));
    float sunVis = lerp(0.55, 1.0, saturate(sh));
    float3 L_irr = sunRad * ndl * sunVis / PI + skyAmb * 2.0;
    float plane = saturate(A * (0.35 + 0.65 * crack));
    float3 outC = R * L_irr * 1.15 + T * col;
    outC = lerp(outC, outC * float3(0.94, 0.88, 0.78), saturate(sedTint) * 0.3);
    return lerp(col, outC, saturate(plane * 1.6));
}

// The simulated coast and analytic sea have different state descriptions.
// The latter uses the same phase-resolved wave spectrum as the displaced
// mesh. Only a crest losing vertical support can form a resolved whitecap.
// The mean wind-driven area provides the subpixel limit.
FoamSample oceanWhitecapSample(float4 moment,
                               float depthBreak, float depthGate, float pixFoot) {
    FoamSample f = zeroFoamSample();
    float fraction = u.wave.hdr[0].w * smoothstep(2.5,5.5,u.p1.w);
    if (u.p2.z<=0.0 || depthGate <= 1e-5 || (fraction<=1e-7 && depthBreak<=1e-5)) return f;
    float resolve = 1.0 - smoothstep(0.5,4.5,pixFoot);
    float patch = 0.0;
    float age = 0.0;
    if (resolve>0.0 && moment.z > 1e-9) {
        float omega = max(moment.w/(2.0*moment.z),0.12);
        // Surface pressure anomaly in units of the current spectrum's
        // standard deviation. Broad fronts can be at different depths.
        float invSigma = rsqrt(max(moment.z,1e-7));
        float pressure = moment.x * invSigma;
        float trailing = -moment.y * invSigma;
        age = atan2(max(trailing,0.0),max(0.20,pressure)) / omega;
        float threshold = sqrt(max(-2.0*log(max(2.0*fraction,1e-7)),0.0))-0.44;
        float width = 0.24 + saturate(pixFoot)*0.8;
        float tail = saturate(trailing*0.75);
        float power = pressure + 0.36*tail;
        patch = smoothstep(threshold-width,threshold+width,power);
        patch = max(patch,depthBreak*smoothstep(-0.1,1.2,pressure));
        patch *= smoothstep(0.0,0.07,moment.x+0.30*abs(moment.y));
    }
    // Blend to mean coverage as crests become subpixel. Gas volumes and
    // bubble number scale together, keeping bubble size independent of LOD.
    patch = lerp(fraction,patch,resolve)*depthGate;
    float fresh = exp(-age*0.85);
    f.Ft = 0.0032*patch*fresh;
    f.Fr = 0.00056*patch*(1.0-fresh);
    f.age = age;
    // Drift accumulates from the local time of formation.
    // This keeps labels bounded where the two water domains overlap.
    float2 drift = -u.wave.hdr[2].xy * (u.p1.w * 0.027 * age);
    f.dx = drift.x; f.dz = drift.y;
    f.a_s = 0.00060;
    f.Ns = (f.Ft+f.Fr)/(4.1887902048*f.a_s*f.a_s*f.a_s);
    f.inside = 1.0;
    return f;
}

// ---------------------------------------------------------------- debug views 25-27
float4 foamDebugView(float view, float Ft, float Fr, float Gb, float age,
                     float dx, float dz, float a_s, float a_b, float depth, float viewY) {
    if (view < 25.5) {
        return float4(saturate(Ft / 0.08), saturate(Fr / 0.03),
                      saturate(Gb / 0.05), saturate(age / 600.0));
    }
    if (view < 26.5) {
        float sigma_b = 3.0 * max(Gb, 0.0) * 2.0 / (4.0 * max(a_b, 1e-5));
        float tau_b = clamp(0.15 * sigma_b / max(viewY, 0.25), 0.0, 12.0);
        float transG = exp(-0.070 * depth / max(viewY, 0.22));
        float tau_a = -log(clamp(transG, 1e-5, 1.0));
        float Rwb = tau_b / max(tau_a + tau_b + sqrt(tau_a * (tau_a + 2.0 * tau_b)) + 1e-6, 1e-6);
        return float4(saturate(a_s / 0.004), saturate(a_b / 0.002),
                      saturate(tau_b / 4.0), saturate(Rwb));
    }
    float cov = saturate(max(Ft, 0.0) / 0.004 + max(Fr, 0.0) / 0.0012);
    return float4(saturate(dx / 64.0 * 0.5 + 0.5), saturate(dz / 64.0 * 0.5 + 0.5), cov, 1.0);
}
