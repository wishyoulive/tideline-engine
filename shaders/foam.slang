// w3-foam-population — layered sea foam optics (included from common.slang, after shared math/noise).
// Implements:
//   - manual bilinear population state sampling (no sampler; matches swashSample conventions)
//   - Kubelka-Munk two-stream slab reflectance/transmittance for thick whitecap Ft + raft Fr
//   - advected 3D material coordinates (dx,dz) for non-repeating lacy coverage and detail
//   - submerged bubble-column extinction/scattering (applyBubbleColumn, exact fallback Gb=0)
//   - stranded dry foam crust (cracks from 3D noise frozen on bed, age-yellowed)
//   - far-field analytic wind/wave whitecaps (TODO w1: feed JONSWAP WaveUB / W(U10) slots)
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

// Manual bilinear fetch of a swash RGBA32F foam texture (no sampler; RGBA32F filtering is
// not guaranteed). Matches swashSample() cell-centre / inside-domain contract exactly.
float4 foamRawSample(Texture2D<float4> tex, float2 xz, out float inside) {
    inside = swashInside(xz);
    if (inside < 0.5) return float4(0.0, 0.0, 0.0, 0.0);
    float2 f = (xz - float2(SWASH_X0, SWASH_Z0)) / SWASH_CELL - 0.5;
    float2 fl = floor(f);
    float2 t = saturate(f - fl);
    int2 i = int2(fl);
    int2 mx = int2(SWASH_NX - 1, SWASH_NZ - 1);
    int2 a = clamp(i, int2(0, 0), mx);
    int2 b = clamp(i + int2(1, 0), int2(0, 0), mx);
    int2 c = clamp(i + int2(0, 1), int2(0, 0), mx);
    int2 d = clamp(i + int2(1, 1), int2(0, 0), mx);
    float4 v00 = tex.Load(int3(a.x, a.y, 0));
    float4 v10 = tex.Load(int3(b.x, b.y, 0));
    float4 v01 = tex.Load(int3(c.x, c.y, 0));
    float4 v11 = tex.Load(int3(d.x, d.y, 0));
    return lerp(lerp(v00, v10, t.x), lerp(v01, v11, t.x), t.y);
}

FoamSample sampleFoamPopulation(Texture2D<float4> foamTex, Texture2D<float4> foamAuxTex,
                                float2 xz, out float inside) {
    float in0;
    float4 q = foamRawSample(foamTex, xz, in0);
    float in1;
    float4 a = foamRawSample(foamAuxTex, xz, in1);
    inside = min(in0, in1);
    FoamSample f = zeroFoamSample();
    if (inside < 0.5) return f;
    f.inside = 1.0;
    f.Ft = max(q.x, 0.0); f.Fr = max(q.y, 0.0);
    f.Gb = max(q.z, 0.0); f.Nb = max(q.w, 0.0);
    f.dx = a.x; f.dz = a.y;
    f.Ns = max(a.z, 0.0); f.age = max(a.w, 0.0);
    foamDerive(f);
    return f;
}

FoamSample blendFoamSamples(FoamSample a, FoamSample b, float t) {
    float w = saturate(t);
    FoamSample o;
    o.Ft = lerp(a.Ft, b.Ft, w); o.Fr = lerp(a.Fr, b.Fr, w);
    o.Gb = lerp(a.Gb, b.Gb, w); o.Nb = lerp(a.Nb, b.Nb, w);
    o.dx = lerp(a.dx, b.dx, w); o.dz = lerp(a.dz, b.dz, w);
    o.Ns = lerp(a.Ns, b.Ns, w); o.age = lerp(a.age, b.age, w);
    o.inside = max(a.inside, b.inside);
    foamDerive(o);
    return o;
}

float foamCoverageOf(FoamSample f) {
    return saturate(max(f.Ft, 0.0) / 0.004 + max(f.Fr, 0.0) / 0.0012);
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
    float3 e2 = exp(-2.0 * b * tau);
    float3 denom = max(1.0 - Rinf * Rinf * e2, 1e-6);
    R = saturate(Rinf * (1.0 - e2) / denom);
    T = saturate((1.0 - Rinf * Rinf) * e1 / denom);
}

// Layered foam compositing over an already-shaded water surface color `col`.
// Returns outCover = optical coverage proxy [0..1] for debug/audio use.
float3 applyFoamPopulation(float3 col, FoamSample fs, float2 p, float3 wp, float3 N, float3 V,
                           float3 L, float sh, float3 sunRad, float3 skyAmb,
                           float pixFoot, float sedTint, out float outCover) {
    float Ft = max(fs.Ft, 0.0);
    float Fr = max(fs.Fr, 0.0);
    outCover = 0.0;
    if (Ft + Fr <= 1e-7) return col;

    // material label X = p + d (d advected by the solver; no flow*time sliding lattice)
    float3 X = float3(p.x + fs.dx, wp.y * 1.5 + 1.37, p.y + fs.dz);
    float pixelAA = saturate(pixFoot * 1.5);
    float farAA = saturate(pixFoot * 2.2);
    // multi-scale 3D + cellular detail on the advected material label: clumping -> open lace
    // cells -> fine strands/bubbles. Warping breaks value-noise lattice into irregular tendrils.
    float n_cov = foamNoise3D(X / 1.25, 72u);
    float n_lace = lerp(foamNoise3D(X / 0.42 + float3(1.7, 0.3, -2.1), 73u), 0.5, pixelAA * 0.85);
    float n_lace2 = lerp(foamNoise3D(X / 0.21 + float3(3.1, 1.7, 5.3), 74u), 0.5, pixelAA * 0.85);
    float n_thick = foamNoise3D(X / 1.4, 75u);
    float n_thick2 = saturate(0.5 + (n_lace2 - 0.5) * 0.9);
    float2 wq = X.xz + (float2(foamNoise3D(X / 1.1, 77u), foamNoise3D(X / 1.1 + float3(4.2, 0.6, 2.8), 78u)) - 0.5) * 0.85;
    float cellsBig = worley2(wq * 2.9 + float2(1.3, 4.1), 771u);
    float cellsFine = worley2(wq * 6.3 - float2(2.7, 1.1), 773u);
    float holesBig = smoothstep(0.04, 0.34, cellsBig) * 0.72 + 0.28;
    float holesFine = smoothstep(0.02, 0.28, cellsFine) * 0.55 + 0.45;
    float filament = saturate(n_lace * 0.58 + n_lace2 * 0.42);

    // areal thick-foam coverage: sub-linear in thickness so thin rafts form lacy partial
    // patches and thick cores saturate smoothly (no binary white-patch threshold)
    float A_t = saturate(pow(max(Ft, 0.0) / 0.006, 0.38));
    float A_r = saturate(pow(max(Fr, 0.0) / 0.0009, 0.55));
    float w = 0.040 + 0.050 * saturate(pixFoot * 0.5);
    float covN = 0.34 * n_cov;
    // remap the triangular sum of two uniform noises back to uniform (area-proportional lace)
    float covScoreT = foamUniformFromBell(covN + 0.46 * n_lace + 0.20 * n_lace2, 0.215);
    float covScoreR = foamUniformFromBell(covN + 0.44 * n_lace2 + 0.22 * n_lace, 0.215);
    float c_t = smoothstep(1.0 - A_t - w, 1.0 - A_t + w, covScoreT);
    float c_r = smoothstep(1.0 - A_r - w, 1.0 - A_r + w, covScoreR);
    c_t *= smoothstep(0.0, 0.08, A_t);
    c_r *= smoothstep(0.0, 0.08, A_r);
    // open bubble cells perforate thin foam into lacy webs; distant pixels blend to mean density
    float laceT = lerp(holesBig * (0.62 + 0.38 * filament), 0.82, farAA);
    float laceR = lerp(holesFine * (0.55 + 0.45 * filament), 0.80, farAA);
    c_t *= laceT;
    c_r *= laceR;
    outCover = saturate(c_t * A_t + c_r * A_r);

    float d_t_eff = (Ft / 0.65) * c_t * (0.50 + 0.95 * n_thick) * (0.70 + 0.45 * filament);
    float d_r_eff = (Fr / 0.75) * c_r * (0.55 + 0.90 * n_thick2) * (0.72 + 0.40 * holesFine);
    if (d_t_eff + d_r_eff <= 1e-9) return col;

    float a_t = clamp(fs.a_s * exp(0.25 * (n_lace - 0.5)), 1e-4, 4e-3);
    float a_r = max(0.55 * a_t, 1e-4);

    float3 R_t, T_t, R_r, T_r;
    foamKubelkaMunk(d_t_eff, a_t, 0.65, fs.age, 4.0, float3(0.0, 0.0, 0.0), R_t, T_t);
    foamKubelkaMunk(d_r_eff, a_r, 0.75, fs.age, 4.0, float3(0.0, 0.0, 0.0), R_r, T_r);

    float ndl = saturate(dot(N, L));
    // Sun: Lambert 1/pi (w1 radiometry-ready). Until w1's calibrated skyIrradiance/shadow path
    // lands this branch keeps light readable: hemisphere sky irradiance/pi is ~2*skyAmb (skyAmb
    // is a directional sky-radiance blend), and partial sun through foam uses the legacy
    // shadow-softening lerp(0.55,1,sh) so a broken/zero shadow term cannot blacken whitewater.
    float sunVis = lerp(0.55, 1.0, saturate(sh));
    // Whitewater is a rough highly-scattering slab: low-angle sunlight still reaches tilted
    // bubble facets (no flat-plate cosine extinction), and sky ambient is partially neutralized
    // so foam reads white/grey instead of sky-blue paint.
    float ndlFoam = saturate(ndl * 1.65 + 0.30);
    float skyLum = dot(skyAmb, float3(0.2126, 0.7152, 0.0722));
    float3 skyNeut = lerp(skyAmb, float3(skyLum), 0.97) * float3(1.02, 1.0, 0.96);
    float3 L_irr = sunRad * ndlFoam * sunVis * 2.20 / PI + skyNeut * 1.85 + float3(0.035, 0.034, 0.032);
    float tau_t = (1.5 * 0.65 / a_t + 0.55) * d_t_eff;
    float tau_r = (1.5 * 0.75 / a_r + 0.55) * d_r_eff;
    float sss_t = 0.25 * saturate(dot(-V, L) * 0.5 + 0.5) * exp(-0.4 * tau_t);
    float sss_r = 0.25 * saturate(dot(-V, L) * 0.5 + 0.5) * exp(-0.4 * tau_r);

    // raft lies under/around the fresh thick whitecap; both are KM slabs over the water color
    float3 L1 = R_r * L_irr * (1.0 + sss_r) + T_r * col;
    float3 L2 = R_t * L_irr * (1.0 + sss_t) + T_t * L1;

    // specular wet film sheen + distance-AA sparkle (no unfiltered shimmer)
    float lumR = saturate(dot(R_t + R_r, float3(0.3333, 0.3333, 0.3333)));
    if (lumR > 1e-4) {
        float sheen = ggxSpec(N, L, V, 0.35);
        L2 += sunRad * sheen * ndl * sh * 0.09 * lumR;
        float sparkAA = saturate(1.0 - pixFoot * 8.0);
        float sparkN = hash21(float2(X.x * 1.3 + X.y * 0.7, X.z * 1.3 - X.y * 0.9) * 95.0, 451u);
        L2 += sunRad * pow(sparkN, 18.0) * ndl * sh * 0.10 * lumR * sparkAA;
    }
    L2 = lerp(L2, L2 * float3(0.92, 0.84, 0.72), saturate(sedTint) * 0.25);
    return L2;
}

// ---------------------------------------------------------------- submerged bubble column
// Two-stream extinction + reflectance for a bubble population (Gb [m air], a_b [m mean radius]).
// Exact identity when bubbles.x == 0 (returns the legacy water-column color bit-for-bit).
//   tau_b = (1-g) * (3*Gb*Q_ext/(4*a_b)) / max(V.y,0.25), g=0.85, Q_ext=2
//   kappa = sqrt(tau_a*(tau_a + 2*tau_b)); R_wb = tau_b/(tau_a + tau_b + kappa)
float3 applyBubbleColumn(float3 underwater, float3 bedLit, float3 trans, float3 L_inf,
                         float depth, float viewY, float2 bubbles) {
    if (!(bubbles.x > 1e-12) || !(bubbles.y > 1e-6) || !(depth > 0.0)) return underwater;
    float sigma_b = 3.0 * bubbles.x * 2.0 / (4.0 * max(bubbles.y, 5e-5)); // [1/m]
    float tau_b = 0.010 * sigma_b / max(viewY, 0.25);
    tau_b = clamp(tau_b, 0.0, 2.0);
    float3 tau_a = -log(clamp(trans, float3(1e-6, 1e-6, 1e-6), float3(1.0, 1.0, 1.0)));
    float3 kappa = sqrt(tau_a * (tau_a + 2.0 * tau_b));
    float3 Rwb = tau_b / max(tau_a + tau_b + kappa + 1e-6, 1e-6);
    float3 Tbed = exp(-(tau_a + tau_b));
    // water-column in-scatter term keeps the legacy asymptotic radiance and adds bubble
    // backscatter (blue-weighted because water absorbs red first)
    return Tbed * bedLit + L_inf * (1.0 - Tbed) + Rwb * L_inf * 0.12;
}

// ---------------------------------------------------------------- stranded dry foam crust
// bed.z in legacy inventory units -> d = strand*0.05 m crust, a=0.3 mm, gamma_w=1.5,
// c_dirt=1.5, cracks from 3D noise at p+(dx,dz) frozen on bed, age aux.a.
float3 applyStrandedFoam(float3 col, float2 p, float strand, float dx, float dz, float age,
                         float3 N, float3 L, float sh, float3 sunRad, float3 skyAmb,
                         float pixFoot, float sedTint, float sheetCover) {
    if (strand < 0.0018) return col;
    float avail = 1.0 - 0.55 * saturate(sheetCover);
    float3 X = float3(p.x + dx, 0.73, p.y + dz);
    float crackN = foamNoise3D(X / 0.45, 81u);
    float crack = smoothstep(0.28, 0.60, crackN);
    float A = saturate(strand / 0.05) * avail;
    float d = strand * 0.05 * (0.22 + 0.78 * crack) * avail;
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

// ---------------------------------------------------------------- far-field whitecaps (analytic)
// TODO(w1 merge): replace the 6-swell phase/steepness lookup below with w1's WaveField/JONSWAP
// WaveUB slots (swell + wind-sea comps) and its breaking probability P_b. Until then this uses
// the current analytic swell parameters + wind speed U10 from u.p1.w:
//   W(U10) = 3.84e-6 * U10^3.41 (Monahan & O'Muircheartaigh) -> zero below 3 m/s
//   Ft_oc ~ Ft_ref * P_b * exp(-age_w/tau_t) * patchMask
//   Fr_oc ~ raftYieldOcc * Ft_oc * (1 - exp(-age_w/tau_r))
FoamSample oceanWhitecapSample(float2 p, float t, float swell, float foamParam,
                               float breakSignal, float windSpeed, float depthGate,
                               out float whiteCapOut, float pixFoot) {
    FoamSample f = zeroFoamSample();
    whiteCapOut = 0.0;
    float U10 = max(windSpeed, 0.0);
    float W = 3.84e-6 * pow(U10, 3.41) * smoothstep(3.0, 5.0, U10);
    if (W <= 1e-7 || swell <= 0.01 || depthGate <= 1e-4) return f;
    float fscale = 0.6 + 0.4 * saturate(foamParam / 0.85);
    whiteCapOut = saturate(W * depthGate * fscale);
    float patchFrac = saturate(W * depthGate * fscale * 1.28);
    if (patchFrac <= 1e-5) return f;

    // TODO(w1): dominant component from WaveField/JONSWAP comps. In the current analytic
    // 6-swell field j=0 (L=27m, dir=(0.18,0.9837)) always has the largest k*A.
    const float L = 27.0;
    const float dx = 0.1800;
    const float dy = 0.9837;
    float k = TAU / L;
    float omega = sqrt(gravAccel() * k);
    float bestPhase = omega * t - k * (dx * p.x + dy * (p.y - WAVE_Z0));
    float phaseMod = bestPhase - floor(bestPhase / TAU) * TAU;
    float ageW = phaseMod / max(omega, 1e-4); // seconds since crest
    float fresh = exp(-ageW / 1.6);
    float raft = 0.10 * (1.0 - exp(-ageW / 12.0));
    float cg = omega / (2.0 * k);

    // wave-group advected coordinates for non-repeating lateral fragmentation
    float2 d0 = float2(dx, dy);
    float2 q = p - d0 * (cg * t);
    float along = dot(q, d0);
    float2 crossDir = float2(-d0.y, d0.x);
    float across = dot(q, crossDir) * 0.5;
    float3 Xg = float3(along, 0.37, across);

    // uniform hash cells (0.8 m along-crest x 0.4 m across) thresholded at area fraction
    // patchFrac -> mean optical coverage tracks Monahan W(U10) within a few percent and has
    // no repeating lattice autocorrelation; detail noise breaks up edges inside patches.
    float cell = hash31(float3(floor(along / 0.8), 0.37, floor(across / 0.4)), 772u);
    float pw = min(0.01, min(patchFrac, 1.0 - patchFrac) * 0.25 + 1e-6);
    float patch = smoothstep(1.0 - patchFrac - pw, 1.0 - patchFrac + pw, cell);
    // Sub-pixel hash cells alias into stipple/dots at distance: blend toward mean coverage.
    float aaPatch = saturate(pixFoot / 0.55);
    patch = lerp(patch, patchFrac, aaPatch);
    if (patch <= 1e-4) return f;
    float detail = 0.70 + 0.45 * foamNoise3D(Xg / 3.2, 773u);
    detail = lerp(detail, 0.925, saturate(pixFoot / 0.8));
    float amp = 0.90 + 0.10 * saturate(breakSignal);

    float Ft = 0.015 * patch * amp * depthGate * fresh * detail;
    float Fr = Ft * raft * (0.7 + 0.6 * detail);
    f.Ft = saturate(Ft);
    f.Fr = saturate(Fr);
    f.age = ageW;
    f.dx = 0.0; f.dz = 0.0;
    f.Ns = (f.Ft + f.Fr) / (4.1887902048 * 0.8e-3 * 0.8e-3 * 0.8e-3);
    f.inside = 1.0;
    foamDerive(f);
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
