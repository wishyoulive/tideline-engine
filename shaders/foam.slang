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
    float stretch; // material metres per metre on the sea surface
    float inside;
};

FoamSample zeroFoamSample() {
    FoamSample f;
    f.Ft = 0.0; f.Fr = 0.0; f.Gb = 0.0; f.Nb = 0.0;
    f.dx = 0.0; f.dz = 0.0; f.Ns = 0.0; f.age = 0.0;
    f.a_s = 5.0e-4; f.a_b = 1.5e-4; f.stretch = 1.0; f.inside = 0.0;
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
                                float2 xz, out float inside, bool skipEmptyLabels = false) {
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
    f.Ft = q.x; f.Fr = q.y; f.Gb = q.z; f.Nb = q.w;
    f.inside = 1.0;
    // An unblended ocean pixel consumes no surface labels below the
    // film threshold. Retain column gas, bubble size and exact coverage.
    if (skipEmptyLabels && q.x+q.y<=1e-7) {
        foamDerive(f);
        return f;
    }
    float4 aux0 = foamAuxTex.Load(int3(a,0));
    float4 aux1 = foamAuxTex.Load(int3(b.x,a.y,0));
    float4 aux2 = foamAuxTex.Load(int3(a.x,b.y,0));
    float4 aux3 = foamAuxTex.Load(int3(b,0));
    float4 mass = weights * float4(q0.x+q0.y,q1.x+q1.y,q2.x+q2.y,q3.x+q3.y);
    float4 w = q.x + q.y > 1e-10 ? mass / (q.x+q.y) : weights;
    float3 label = aux0.xyw*w.x + aux1.xyw*w.y + aux2.xyw*w.z + aux3.xyw*w.w;
    // Differentiate the mass-normalised displacement analytically.
    // Neighbours with no surface air cannot stretch a visible film.
    // Explicit derivatives also work inside divergent coastal branches.
    if (q.x+q.y > 1e-7) {
        float2 v0 = (q0.x+q0.y)*(aux0.xy-label.xy);
        float2 v1 = (q1.x+q1.y)*(aux1.xy-label.xy);
        float2 v2 = (q2.x+q2.y)*(aux2.xy-label.xy);
        float2 v3 = (q3.x+q3.y)*(aux3.xy-label.xy);
        float inv = 1.0 / ((q.x+q.y)*SWASH_CELL);
        float2 U = float2(1,0)+lerp(v1-v0,v3-v2,t.y)*inv;
        float2 V = float2(0,1)+lerp(v2-v0,v3-v1,t.x)*inv;
        // Largest absolute row sum of J^T J bounds squared stretching
        // along any direction. Keep at least the unwarped footprint.
        float stretch2 = max(dot(U,U),dot(V,V))+abs(dot(U,V));
        f.stretch = sqrt(max(stretch2,1.0));
    }
    f.dx = label.x; f.dz = label.y; f.age = max(label.z,0.0);
    f.Ns = max(dot(weights,float4(aux0.z,aux1.z,aux2.z,aux3.z)),0.0);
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
    o.stretch = lerp(a.stretch,b.stretch,share);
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

// A floc and its wet windows share the same three sites. Reusing
// their hashes puts larger windows near the interiors of the flocs.
struct FoamSites {
    float2 a, b, c;
    float3 support;
    uint3 hash;
};

uint foamHash(int2 site, uint seed) {
    return hashU(uint(site.x)*0x9E3779B1u ^ uint(site.y)*0x85EBCA77u ^ seed);
}

FoamSites foamSites(float2 x, uint seed) {
    float2 cell = floor(x + (x.x+x.y)*0.36602540);
    FoamSites s;
    s.a = x - cell + (cell.x+cell.y)*0.21132487;
    int2 stepDir = s.a.x > s.a.y ? int2(1,0) : int2(0,1);
    s.b = s.a - float2(stepDir) + 0.21132487;
    s.c = s.a - 0.57735027;
    // Each site is at squared distance 0.5 from the opposite edge
    // of the equilateral triangle. Adjacent triangles agree there.
    s.support = max(0.0,0.5-float3(dot(s.a,s.a),dot(s.b,s.b),dot(s.c,s.c)));
    int2 i = int2(cell);
    s.hash = uint3(foamHash(i,seed),foamHash(i+stepDir,seed),foamHash(i+1,seed));
    return s;
}

float foamFloc(FoamSites s) {
    float3 weight = s.support*s.support;
    float3 values = float3(s.hash&0xFFFFFFu)*(1.0/16777216.0);
    return dot(weight,values)/max(dot(weight,1.0),1e-6);
}

// Match the area under a soft edge for a locally uniform rank. Below
// one contour width, scale the contrast to avoid spurious white points
// at trace concentrations. Both limits remain exact at coarse footprints.
float foamContour(float rank, float area, float width) {
    float center = clamp(1.0-area,width,1.0-width);
    float window = smoothstep(center-width,center+width,rank);
    float weight = saturate(min(area,1.0-area)/width);
    return lerp(step(0.5,area),window,weight);
}

// A thin, translucent window bounded by a brighter curved meniscus.
// One site hash supplies the offset, radius and drainage variation.
// Widening the rim to a pixel also reduces its peak weight.
float2 foamWindow(float2 d, uint h, float width, float growth,
                  float support, inout float2 tilt) {
    float2 jitter = (float2(h&255u,(h>>8)&255u)-127.5)*(0.47/255.0);
    float size = float((h>>16)&255u)*(1.0/255.0);
    float wet = float(h>>24)*(1.0/255.0);
    float2 radial = d+jitter;
    float radius = (0.075+size*(0.046+0.241*size))*(0.91+0.22*growth);
    float gap = length(radial)-radius;
    float window = support*(1.0-smoothstep(-width,width,gap))*(0.15+0.85*wet);
    float rim = support*(1.0-smoothstep(0.0,0.048+width,abs(gap)))*(0.048/(0.048+width));
    tilt += radial*((0.7+wet)*window/max(0.12,radius));
    return float2(rim,window);
}

float2 foamWindows(FoamSites sites, float px, float growth, out float2 tilt) {
    float3 support = saturate(sites.support*6.0);
    float width = 0.012+0.62*px;
    tilt = 0;
    float2 cells = foamWindow(sites.a,sites.hash.x,width,growth,support.x,tilt);
    cells += foamWindow(sites.b,sites.hash.y,width,growth,support.y,tilt);
    cells += foamWindow(sites.c,sites.hash.z,width,growth,support.z,tilt);
    return saturate(cells);
}

// Smaller bubbles sit within a single staggered cell and need one hash.
float2 foamBubbles(float2 p, float px, float growth, out float2 tilt) {
    p.x += 0.618034*floor(p.y);
    float2 d = frac(p)-0.5;
    float support = saturate((0.5-max(abs(d.x),abs(d.y)))*9.0);
    tilt = 0;
    return foamWindow(d,foamHash(int2(floor(p)),0xA763B4Du),0.016+0.62*px,growth,support,tilt);
}

// Gas inventory is per projected area. Its mean optical thickness over
// an occupied patch is gas / (packing * area). Filtering removes small
// holes and bridges before it removes the area and two-stream response.
float3 applyFoamPopulation(float3 col, FoamSample fs, float2 p, float3 N,
                           float3 L, float sh, float3 sunRad, float3 skyAmb,
                           float pixFoot, float sedTint, float3 H, float facetF, float nv) {
    float Ft = max(fs.Ft,0.0), Fr = max(fs.Fr,0.0);
    float gas = Ft + Fr;
    if (gas <= 1e-7) return col;
    float area = foamCoverageOf(fs);
    float a = clamp(fs.a_s, 1e-4, 4e-3);
    float raft = Fr / gas;
    float age = fs.age / (fs.age+4.0);
    float exposed = saturate(0.15+0.52*raft+0.48*age);
    float growth = smoothstep(0.00035,0.0025,a);
    float2 X = p + float2(fs.dx,fs.dz);
    float3 Nf = N;
    float glaze = 0.0;
    float coverage = area;
    float thicknessFactor = 1.0;
    float footprint = pixFoot*fs.stretch;
    float patchAA = 1.0-smoothstep(0.040,0.15,footprint);
    if (patchAA > 0.0) {
        float2 q = float2(0.8*X.x+0.6*X.y,0.8*X.y-0.6*X.x);
        float2 gp, gt;
        float pocket = raftNoise(2.70*q,72u,gp)-0.5;
        // The bulk raft retains the transported coordinates. Smaller
        // daughter films renew during the parcel lifetime and inherit
        // half its mean travel. They survive compression of a broad patch.
        float2 fresh = p+0.5*float2(fs.dx,fs.dz);
        float2 r = float2(0.96*fresh.x-0.28*fresh.y,0.96*fresh.y+0.28*fresh.x);
        float bridgeAA = noiseAA(footprint,6.4);
        float bridge = bridgeAA*(raftNoise(6.40*r+gp*0.24,73u,gt)-0.5);
        float detailAA = noiseAA(footprint,19.0);
        float2 breakup = 0.0;
        float floc = 0.0;
        FoamSites sites = {};
        if (detailAA > 0.001) {
            breakup.x = foamFloc(foamSites(19.6*fresh+0.49*gt,0x47A65DA2u))-0.5;
            if (footprint < 0.028) {
                sites = foamSites(56.0*r+0.61*gp+0.94*gt,0xF17321Fu);
                breakup.y = foamFloc(sites)-0.5;
                floc = noiseAA(footprint,56.0)*breakup.y;
            }
        }

        // The primary sheets are broad and flooded. In a raft, more
        // gas lies on the rims of open pockets and on narrower bridges.
        float fleck = detailAA*breakup.x;
        float sheet = 0.59*pocket+0.57*bridge+0.64*fleck+0.34*floc;
        float chain = 0.85*bridge-0.43*pocket+0.33*fleck-0.18*floc;
        float rim0 = 0.5-abs(2.0*smoothstep(-0.45,0.45,chain)-1.0);
        float rim1 = 0.5-abs(2.0*smoothstep(-0.43,0.43,sheet)-1.0);
        // Folding filtered noise biases the ridges upward as its variance
        // shrinks. Remove the estimated mean before ranking the sheet.
        float bias = 0.16-bridgeAA*(0.12+0.025*bridgeAA)-0.020*detailAA;
        float lace = 0.37*pocket+0.26*bridge+0.46*fleck+0.38*floc+0.50*rim0+0.29*rim1-bias;
        float z = lerp(sheet,lace,saturate(0.19+0.78*raft+0.09*age));
        float sd = lerp(0.207,0.226,raft)*(0.83+0.17*detailAA);
        float rank = foamUniformFromBell(z+0.5,sd);
        float width = clamp(0.048+4.7*footprint,0.048,0.435);
        float patch = foamContour(rank,area,width);
        coverage = lerp(area,patch,0.966*patchAA);
        thicknessFactor += patchAA*(0.08*pocket+0.26*bridge+0.83*fleck+0.88*floc
                                    -(0.10+0.09*raft)*detailAA*(1.0-area));
        float2 foamSlope = float2(0.8*gp.x-0.6*gp.y,0.6*gp.x+0.8*gp.y)*0.14
                         + float2(0.96*gt.x+0.28*gt.y,0.96*gt.y-0.28*gt.x)*0.13*bridgeAA;

        if (footprint < 0.0083 && rank+area > 0.78) {
            // A changing bubble count alters the cavity fraction and
            // curvature, never the coordinates of the entire surface.
            float2 tilt;
            float edge = smoothstep(0.78,1.08,rank+area);
            float detail = edge*(1.0-smoothstep(0.07,0.46,footprint*56.0));
            float localGrowth = saturate(0.12+0.85*growth+0.45*fleck-0.35*bridge);
            float2 cells = detail*foamWindows(sites,footprint*56.0,localGrowth,tilt);
            float2 lens = float2(0.96*tilt.x+0.28*tilt.y,0.96*tilt.y-0.28*tilt.x)*detail;
            float limit = u.p13.x > 0.5 ? 0.44 : 0.30;
            if (footprint*215.0 < limit) {
                // Small bubbles cluster in the film between larger windows.
                float layer = edge*(1.0-smoothstep(0.07,limit,footprint*215.0));
                float2 fine = (q+0.011*gt+0.006*gp)*215.0+breakup*0.50;
                float2 bubbles = foamBubbles(fine,footprint*215.0,growth,tilt);
                layer *= 1.0-0.8*cells.y;
                cells += (1.0-cells)*bubbles*layer;
                lens += float2(0.8*tilt.x-0.6*tilt.y,0.6*tilt.x+0.8*tilt.y)*layer;
            }
            // Isolated caps beyond the sheet edge persist after the
            // liquid between them has drained.
            float satellite = saturate(6.0*area)*(0.84*cells.x+0.27*cells.y);
            float drained = saturate(0.52+0.33*exposed+0.15*growth
                                     -0.70*bridge+0.52*fleck-0.16*pocket);
            float window = cells.y*drained;
            coverage = lerp(coverage,1.0,saturate(satellite))*(1.0-window);
            thicknessFactor += 0.52*cells.x+(0.08+0.20*growth+0.06*age)*detail-0.21*cells.y;
            foamSlope += 0.58*lens;
            glaze = min(0.10,facetF)*saturate(6.0*area)*saturate(1.35*cells.y+0.75*cells.x);
        }
        // Rougher facets on a newly aerated layer relax as it drains.
        float freshSlope = (1.0-raft)/(1.0+fs.age);
        Nf = normalize(N+float3(foamSlope.x,0,foamSlope.y)*(patchAA*(1.0+1.4*freshSlope)));
    }
    if (max(coverage,glaze) < 1e-4) return col;

    float phi = lerp(0.65,0.79,exposed);
    float thickness = max(0.05,thicknessFactor)*gas/max(phi*area,1e-6);
    float3 R,T;
    // Oblique paths see more froth. Bound the grazing path by the
    // finite extent of a patch rather than a plane of infinite foam.
    thickness *= rsqrt(0.36+0.64*nv*nv);
    foamKubelkaMunk(thickness,a,phi,fs.age,3.0,
                    saturate(sedTint)*float3(0.5,1.6,2.3),R,T);
    float ndl = saturate(dot(Nf,L));
    float3 light = skyAmb + sunRad*(ndl*sh/PI);
    float3 patchLight = lerp(col,R*light+T*col,coverage);
    if (glaze > 0.0) {
        // Reserve part of the wet cap for the incident Fresnel return.
        // A broad half-vector lobe averages unresolved liquid slopes.
        float nh = saturate(dot(Nf,H));
        float highlight = (130.0/8.0)*pow(nh,128.0);
        patchLight = lerp(patchLight,skyAmb+sunRad*(highlight*ndl*sh/PI),glaze);
    }
    return patchLight;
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
// bed.z in legacy inventory units -> gas = strand*0.02 m, a=0.3 mm, gamma_w=1.5,
// Sediment attenuates the crust. Cracks follow the stranded material label.
float3 applyStrandedFoam(float3 col, float2 p, float strand, float dx, float dz, float age,
                         float3 N, float3 L, float sh, float3 sunRad, float3 skyAmb,
                         float pixFoot, float sedTint, float sheetCover) {
    if (strand < 0.0018) return col;
    // The bed stores an equivalent air column. Concentrate it into
    // ruptured rafts and divide by their area once to get patch thickness.
    float gas = 0.02*strand;
    float area = 1.0-exp(-gas/0.00048);
    float2 X = p + float2(dx,dz);
    float2 tilt;
    float rank = foamUniformFromBell(raftNoise(X*5.5,81u,tilt),0.21);
    float aa = noiseAA(pixFoot,5.5);
    float broken = foamContour(rank,area,clamp(pixFoot*8.0,0.025,0.44));
    float cover = lerp(area,broken,aa)*(1.0-saturate(sheetCover));
    if (cover<=1e-5) return col;
    float phi = 0.72;
    float d = gas / max(phi*area,1e-7);
    float3 R,T;
    float3 dirt = float3(0.65,1.0,1.5)*(1.0+2.0*saturate(sedTint));
    foamKubelkaMunk(d,3e-4,phi,age,1.5,dirt,R,T);
    float3 normal = normalize(N+float3(tilt.x,0,tilt.y)*(aa*0.12));
    float3 light = skyAmb+sunRad*(saturate(dot(normal,L))*sh/PI);
    return lerp(col,R*light+T*col,cover);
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
