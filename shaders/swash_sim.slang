// Swash / thin-water GPU solver: depth-integrated incompressible Navier-Stokes (shallow-water
// equations) in conservative finite-volume form, well-balanced over wet/dry terrain.
//
// Grid: NX x NZ cells (1024 x 640, 0.25 m), cell-centred conserved state:
//   stateIn/out = (h [m], qx [m^2/s], qy [m^2/s], foam F [0..foamMax])
//   bedIn/out   = (wetness [0..1], suspended sediment [kg/m^2], stranded foam [0..1], TKE [m^2/s^2])
//
// Numerical method (one dispatch per substep, dt is CFL-limited by the host):
//   - Primitive reconstruction: MUSCL with MC limiter on water surface eta = h + z_b and (u,v),
//     first-order fallback at wet/dry interfaces.
//   - Well-balanced hydrostatic reconstruction (Audusse et al. 2004) with the interface bed
//     z_f = max(z_L, z_R), positivity-preserving star depths.
//   - HLLC approximate Riemann solver with Davis wave-speed bounds and contact speed sM.
//   - Semi-implicit Manning bottom friction, surface wind stress, Smagorinsky eddy viscosity
//     (depth-averaged turbulent Reynolds stress), velocity cap.
//   - Seaward boundary: two-component linear-shallow-water swell elevation with characteristic
//     inflow velocity (generic elevation-forced boundary; no shoreline geometry in the kernel).
//     Landward/lateral boundaries: free-slip reflective walls.
//   - Coupled closures: Darcy infiltration <-> substrate wetness, drainage/evaporation, TKE
//     production from shear + breaking, advected foam with breaking generation / decay /
//     stranding / re-entrainment, Shields-parameter sediment resuspension + settling.
//
// SwashUB layout (matches src/sim/swash.h, 160 bytes = float4 u[10]):
//   u[0]=(nx,nz,substep,frame) u[1]=(x0,z0,cell,dt) u[2]=(time,seaLevel,g,manning_n)
//   u[3]=(infiltration,evaporation,drainage,foamGen)
//   u[4]=(foamDecay,foamStrand,foamMinDepth,foamMax)
//   u[5]=(inflowAmp,inflowPeriod,inflowMean,inflowAngle)
//   u[6]=(inflowAmp2,inflowPeriod2,inflowPhase,minDepth)
//   u[7]=(sedimentErode,sedimentDeposit,maxSpeed,pad)
//   u[8]=(turbCs,turbDamp,shieldsCrit,settling) u[9]=(windDrag,windSpeed,windAngle,pad)
//   u[10]=(playerX,playerZ,bodyRadius,wadeStrength) u[11]=(playerVelX,playerVelZ,footstepImpulse,pad)

struct SwashUB {
    float4 u[12];
};

[[vk::binding(0, 0)]] ConstantBuffer<SwashUB> ub;
[[vk::binding(1, 0)]] Texture2D<float> heightTex;
[[vk::binding(2, 0)]] Texture2D<float4> stateIn;
[[vk::binding(3, 0)]] Texture2D<float4> bedIn;
[[vk::binding(4, 0)]] RWTexture2D<float4> stateOut;
[[vk::binding(5, 0)]] RWTexture2D<float4> bedOut;

static const float SW_PI = 3.14159265358979;
static const float SW_TWO_PI = 6.28318530717959;
static const float WET_CAP = 0.02;          // substrate water capacity at saturation [m water equiv.]
static const float INF_HREF = 0.05;         // infiltration half-saturation depth [m]
static const float RHO_AIR_OVER_WATER = 0.001195;
static const float GRAIN_D50 = 2.5e-4;      // medium sand [m]
static const float SPEC_GRAV_MINUS1 = 1.65;
static const float SED_CAP = 0.20;          // suspended sediment cap [kg/m^2]

struct Cell {
    float h;
    float qx;
    float qy;
    float foam;
    float z;
    float eta;
    float u;
    float v;
    float sed;
};

struct Slope {
    float de;
    float du;
    float dv;
};

struct FaceFlux {
    float fh;       // mass flux across face (normal direction)
    float fx;       // global x-momentum flux (includes hydrostatic pressure correction)
    float fy;       // global y-momentum flux (includes hydrostatic pressure correction)
};

float safeVal(float v) {
    return (v == v && abs(v) < 1e20) ? v : 0.0;
}

float mcLimiter(float a, float b) {
    if (a * b <= 0.0) return 0.0;
    float s = (a > 0.0) ? 1.0 : -1.0;
    return s * min(min(2.0 * abs(a), 2.0 * abs(b)), 0.5 * abs(a + b));
}

float sstep(float a, float b, float x) {
    float t = saturate((x - a) / max(b - a, 1e-6));
    return t * t * (3.0 - 2.0 * t);
}

// Manual bilinear terrain sample matching shaders/common.slang heightSample (1024^2 R32F,
// world extent [-512, 512] on both axes; no dependence on hardware R32F filtering).
float terrainHeight(float2 xz) {
    float2 f = (xz + float2(512.0, 512.0)) - float2(0.5, 0.5);
    float2 fl = floor(f);
    float2 t = f - fl;
    int2 i = int2(fl);
    int2 mx = int2(1023, 1023);
    int2 a = clamp(i, int2(0, 0), mx);
    int2 b = clamp(i + int2(1, 0), int2(0, 0), mx);
    int2 c = clamp(i + int2(0, 1), int2(0, 0), mx);
    int2 d = clamp(i + int2(1, 1), int2(0, 0), mx);
    float h00 = heightTex.Load(int3(a.x, a.y, 0));
    float h10 = heightTex.Load(int3(b.x, b.y, 0));
    float h01 = heightTex.Load(int3(c.x, c.y, 0));
    float h11 = heightTex.Load(int3(d.x, d.y, 0));
    return lerp(lerp(h00, h10, t.x), lerp(h01, h11, t.x), t.y);
}

// Loads a cell with boundary ghost conditions applied. Out-of-range indices are clamped for
// the read and then transformed (mirror walls laterally/landward; elevation-forced swell ghost
// on the seaward boundary j < 0).
Cell loadCell(int i, int j, int NX, int NZ, float x0, float z0, float cell, float time,
              float seaLevel, float gravity, float minDepth, float inflowMean,
              float inflowAmp, float inflowPeriod, float inflowAmp2, float inflowPeriod2,
              float inflowPhase, float inflowAngle) {
    Cell c;
    int ii = clamp(i, 0, NX - 1);
    int jj = clamp(j, 0, NZ - 1);
    float x = x0 + (float(ii) + 0.5) * cell;
    float z = z0 + (float(jj) + 0.5) * cell;
    float4 s = stateIn.Load(int3(ii, jj, 0));
    float h = max(0.0, safeVal(s.x));
    c.h = h; c.qx = safeVal(s.y); c.qy = safeVal(s.z); c.foam = max(0.0, safeVal(s.w));
    c.z = terrainHeight(float2(x, z));
    c.sed = 0.0;
    float invh = (h > minDepth * 0.1) ? (1.0 / max(h, 1e-6)) : 0.0;
    c.u = c.qx * invh; c.v = c.qy * invh;

    if (i < 0 || i >= NX) {
        // lateral free-slip reflective wall: mirror normal velocity
        c.u = -c.u;
    }
    if (j >= NZ) {
        // landward free-slip reflective wall: mirror normal (z) velocity
        c.v = -c.v;
    }
    if (j < 0) {
        // Seaward boundary ghost (Flather characteristic open boundary): prescribed free-surface
        // elevation eta_b from two linear swell components; incoming Riemann invariant from the
        // boundary elevation, outgoing invariant taken from the interior cell. This lets the
        // mean water level set up / return flow adjust instead of pumping net mass into a
        // closed domain.
        float uInt = c.u;
        float vInt = c.v;
        float hInt = c.h;
        float cInt = sqrt(max(gravity * hInt, 0.0));
        float xg = x0 + (float(ii) + 0.5) * cell;
        // ghost bed equals the boundary cell bed so a calm sea is an exact lake-at-rest state
        float zb = c.z;
        float hRest = max(0.05, seaLevel + inflowMean - zb);
        float cRest = sqrt(max(gravity * hRest, 1e-4));
        float w1 = SW_TWO_PI / max(inflowPeriod, 0.1);
        float w2 = SW_TWO_PI / max(inflowPeriod2, 0.1);
        float k1 = w1 / max(cRest, 0.1);
        float k2 = w2 / max(cRest, 0.1);
        float st = sin(inflowAngle);
        float ct = cos(inflowAngle);
        float eta = seaLevel + inflowMean
                  + inflowAmp * sin(w1 * time - k1 * st * xg)
                  + inflowAmp2 * sin(w2 * time - k2 * st * xg + inflowPhase);
        float hg = max(0.0, eta - zb);
        float cg = sqrt(max(gravity * hg, 0.0));
        // decompose interior velocity along wave normal d=(st,ct) and tangent
        float unInt = uInt * st + vInt * ct;
        float utInt = uInt * ct - vInt * st;
        float unB = unInt + 2.0 * (cg - cInt);
        float ubx = unB * st + utInt * ct;
        float ubz = unB * ct - utInt * st;
        c.h = hg;
        c.z = zb;
        c.eta = max(eta, zb);
        c.u = ubx;
        c.v = ubz;
        c.qx = c.h * c.u;
        c.qy = c.h * c.v;
        c.foam = 0.0;
        if (c.h <= minDepth) {
            c.u = 0.0; c.v = 0.0; c.qx = 0.0; c.qy = 0.0;
        }
        return c;
    }
    c.eta = c.z + c.h;
    return c;
}

Slope slopeFor(Cell a, Cell b, Cell c, float minDepth) {
    Slope s; s.de = 0.0; s.du = 0.0; s.dv = 0.0;
    // First-order fallback wherever the stencil touches a dry/thin cell; keeps wet/dry fronts
    // monotone and prevents extrapolating surface elevation below the bed.
    if (b.h > minDepth && a.h > minDepth && c.h > minDepth) {
        s.de = mcLimiter(c.eta - b.eta, b.eta - a.eta);
        s.du = mcLimiter(c.u - b.u, b.u - a.u);
        s.dv = mcLimiter(c.v - b.v, b.v - a.v);
    }
    return s;
}

// HLLC flux in face-aligned (normal / tangential) coordinates.
void hllcFlux(float hL, float unL, float utL, float hR, float unR, float utR, float g,
              out float Fh, out float Fqn, out float Fqt) {
    Fh = 0.0; Fqn = 0.0; Fqt = 0.0;
    if (hL <= 0.0 && hR <= 0.0) return;
    float pL = 0.5 * g * hL * hL;
    float pR = 0.5 * g * hR * hR;
    float cL = sqrt(max(g * hL, 0.0));
    float cR = sqrt(max(g * hR, 0.0));
    float qnL = hL * unL;
    float qnR = hR * unR;
    float FhL = qnL;
    float FqnL = qnL * unL + pL;
    float FqtL = qnL * utL;
    float FhR = qnR;
    float FqnR = qnR * unR + pR;
    float FqtR = qnR * utR;

    float sL = min(unL - cL, unR - cR);
    float sR = max(unL + cL, unR + cR);
    if (sL >= 0.0) { Fh = FhL; Fqn = FqnL; Fqt = FqtL; return; }
    if (sR <= 0.0) { Fh = FhR; Fqn = FqnR; Fqt = FqtR; return; }

    float den = sL * hR - sR * hL;
    float sM;
    if (abs(den) < 1e-8) sM = 0.5 * (unL + unR);
    else sM = (sL * qnR - sR * qnL + (pR - pL)) / den;
    sM = clamp(sM, sL, sR);

    if (sM >= 0.0) {
        float dm = sL - sM;
        float hLs = (abs(dm) > 1e-6) ? hL * (sL - unL) / dm : 0.0;
        hLs = max(hLs, 0.0);
        Fh = FhL + sL * (hLs - hL);
        Fqn = FqnL + sL * (hLs * sM - qnL);
        Fqt = FqtL + sL * (hLs * utL - hL * utL);
    } else {
        float dm = sR - sM;
        float hRs = (abs(dm) > 1e-6) ? hR * (sR - unR) / dm : 0.0;
        hRs = max(hRs, 0.0);
        Fh = FhR + sR * (hRs - hR);
        Fqn = FqnR + sR * (hRs * sM - qnR);
        Fqt = FqtR + sR * (hRs * utR - hR * utR);
    }
}

// x-direction face between L and R. rightCorr=false adds the left-cell hydrostatic pressure
// correction (flux seen by cell L); rightCorr=true adds the right-cell correction (cell R).
FaceFlux evalXFace(Cell L, Slope sL, Cell R, Slope sR, float maxSpeed, float g,
                   float minDepth, bool rightCorr) {
    FaceFlux outF; outF.fh = 0.0; outF.fx = 0.0; outF.fy = 0.0;
    float zf = max(L.z, R.z);
    float etaL = L.eta + 0.5 * sL.de;
    float etaR = R.eta - 0.5 * sR.de;
    float hLf = max(0.0, etaL - L.z);
    float hRf = max(0.0, etaR - R.z);
    float hLs = max(0.0, etaL - zf);
    float hRs = max(0.0, etaR - zf);
    float uL = clamp(L.u + 0.5 * sL.du, -maxSpeed, maxSpeed);
    float vL = clamp(L.v + 0.5 * sL.dv, -maxSpeed, maxSpeed);
    float uR = clamp(R.u - 0.5 * sR.du, -maxSpeed, maxSpeed);
    float vR = clamp(R.v - 0.5 * sR.dv, -maxSpeed, maxSpeed);
    if (hLs <= 0.0) { uL = 0.0; vL = 0.0; }
    if (hRs <= 0.0) { uR = 0.0; vR = 0.0; }
    float Fh, Fqn, Fqt;
    hllcFlux(hLs, uL, vL, hRs, uR, vR, g, Fh, Fqn, Fqt);
    float hf = rightCorr ? hRf : hLf;
    float hs = rightCorr ? hRs : hLs;
    float corr = 0.5 * g * (hf * hf - hs * hs);
    outF.fh = Fh;
    outF.fx = Fqn + corr;
    outF.fy = Fqt;
    return outF;
}

FaceFlux evalZFace(Cell L, Slope sL, Cell R, Slope sR, float maxSpeed, float g,
                   float minDepth, bool rightCorr) {
    FaceFlux outF; outF.fh = 0.0; outF.fx = 0.0; outF.fy = 0.0;
    float zf = max(L.z, R.z);
    float etaL = L.eta + 0.5 * sL.de;
    float etaR = R.eta - 0.5 * sR.de;
    float hLf = max(0.0, etaL - L.z);
    float hRf = max(0.0, etaR - R.z);
    float hLs = max(0.0, etaL - zf);
    float hRs = max(0.0, etaR - zf);
    float vL = clamp(L.v + 0.5 * sL.dv, -maxSpeed, maxSpeed);
    float uL = clamp(L.u + 0.5 * sL.du, -maxSpeed, maxSpeed);
    float vR = clamp(R.v - 0.5 * sR.dv, -maxSpeed, maxSpeed);
    float uR = clamp(R.u - 0.5 * sR.du, -maxSpeed, maxSpeed);
    if (hLs <= 0.0) { uL = 0.0; vL = 0.0; }
    if (hRs <= 0.0) { uR = 0.0; vR = 0.0; }
    float Fh, Fqn, Fqt;
    // normal = +z, tangent = +x
    hllcFlux(hLs, vL, uL, hRs, vR, uR, g, Fh, Fqn, Fqt);
    float hf = rightCorr ? hRf : hLf;
    float hs = rightCorr ? hRs : hLs;
    float corr = 0.5 * g * (hf * hf - hs * hs);
    outF.fh = Fh;
    outF.fx = Fqt;
    outF.fy = Fqn + corr;
    return outF;
}

[shader("compute")]
[numthreads(8, 8, 1)]
void swash_step_main(uint3 id : SV_DispatchThreadID) {
    int NX = int(ub.u[0].x + 0.5);
    int NZ = int(ub.u[0].y + 0.5);
    int i = int(id.x);
    int j = int(id.y);
    if (i >= NX || j >= NZ) return;

    float x0 = ub.u[1].x;
    float z0 = ub.u[1].y;
    float cell = ub.u[1].z;
    float dt = ub.u[1].w;
    float time = ub.u[2].x;
    float seaLevel = ub.u[2].y;
    float g = ub.u[2].z;
    float manning = max(ub.u[2].w, 0.0);

    float infiltration = max(ub.u[3].x, 0.0);
    float evaporation = max(ub.u[3].y, 0.0);
    float drainage = max(ub.u[3].z, 0.0);
    float foamGen = max(ub.u[3].w, 0.0);

    float foamDecay = max(ub.u[4].x, 0.0);
    float foamStrand = max(ub.u[4].y, 0.0);
    float foamMinDepth = max(ub.u[4].z, 0.0);
    float foamMax = max(ub.u[4].w, 0.0);

    float inflowAmp = ub.u[5].x;
    float inflowPeriod = ub.u[5].y;
    float inflowMean = ub.u[5].z;
    float inflowAngle = ub.u[5].w;

    float inflowAmp2 = ub.u[6].x;
    float inflowPeriod2 = ub.u[6].y;
    float inflowPhase = ub.u[6].z;
    float minDepth = max(ub.u[6].w, 1e-5);

    float sedimentErode = max(ub.u[7].x, 0.0);
    float sedimentDeposit = max(ub.u[7].y, 0.0);
    float maxSpeed = max(ub.u[7].z, 0.1);

    float turbCs = max(ub.u[8].x, 0.0);
    float turbDamp = max(ub.u[8].y, 0.0);
    float shieldsCrit = max(ub.u[8].z, 1e-4);
    float settling = max(ub.u[8].w, 0.0);

    float windDrag = max(ub.u[9].x, 0.0);
    float windSpeed = ub.u[9].y;
    float windAngle = ub.u[9].z;
    float playerX = ub.u[10].x;
    float playerZ = ub.u[10].y;
    float playerRad = max(ub.u[10].z, 0.05);
    float wadeStrength = ub.u[10].w;
    float playerVX = ub.u[11].x;
    float playerVZ = ub.u[11].y;
    float footImpulse = ub.u[11].z;

    if (!(dt > 0.0) || !(cell > 0.0) || !(g > 0.0)) return;

    // ---- load cell + stencil (cross of ±2 cells) ----
    Cell cM = loadCell(i, j, NX, NZ, x0, z0, cell, time, seaLevel, g, minDepth, inflowMean,
                       inflowAmp, inflowPeriod, inflowAmp2, inflowPeriod2, inflowPhase, inflowAngle);
    Cell cL1 = loadCell(i - 1, j, NX, NZ, x0, z0, cell, time, seaLevel, g, minDepth, inflowMean,
                        inflowAmp, inflowPeriod, inflowAmp2, inflowPeriod2, inflowPhase, inflowAngle);
    Cell cR1 = loadCell(i + 1, j, NX, NZ, x0, z0, cell, time, seaLevel, g, minDepth, inflowMean,
                        inflowAmp, inflowPeriod, inflowAmp2, inflowPeriod2, inflowPhase, inflowAngle);
    Cell cL2 = loadCell(i - 2, j, NX, NZ, x0, z0, cell, time, seaLevel, g, minDepth, inflowMean,
                        inflowAmp, inflowPeriod, inflowAmp2, inflowPeriod2, inflowPhase, inflowAngle);
    Cell cR2 = loadCell(i + 2, j, NX, NZ, x0, z0, cell, time, seaLevel, g, minDepth, inflowMean,
                        inflowAmp, inflowPeriod, inflowAmp2, inflowPeriod2, inflowPhase, inflowAngle);
    Cell cD1 = loadCell(i, j - 1, NX, NZ, x0, z0, cell, time, seaLevel, g, minDepth, inflowMean,
                        inflowAmp, inflowPeriod, inflowAmp2, inflowPeriod2, inflowPhase, inflowAngle);
    Cell cU1 = loadCell(i, j + 1, NX, NZ, x0, z0, cell, time, seaLevel, g, minDepth, inflowMean,
                        inflowAmp, inflowPeriod, inflowAmp2, inflowPeriod2, inflowPhase, inflowAngle);
    Cell cD2 = loadCell(i, j - 2, NX, NZ, x0, z0, cell, time, seaLevel, g, minDepth, inflowMean,
                        inflowAmp, inflowPeriod, inflowAmp2, inflowPeriod2, inflowPhase, inflowAngle);
    Cell cU2 = loadCell(i, j + 2, NX, NZ, x0, z0, cell, time, seaLevel, g, minDepth, inflowMean,
                        inflowAmp, inflowPeriod, inflowAmp2, inflowPeriod2, inflowPhase, inflowAngle);

    float4 sC = stateIn.Load(int3(i, j, 0));
    float4 bC = bedIn.Load(int3(i, j, 0));
    float foamC = max(0.0, safeVal(sC.w));
    float wetC = clamp(safeVal(bC.x), 0.0, 1.0);
    float sedC = clamp(safeVal(bC.y), 0.0, SED_CAP);
    float strandC = max(0.0, safeVal(bC.z));
    float tkeC = clamp(safeVal(bC.w), 0.0, 8.0);

    // ---- MUSCL slopes ----
    Slope sCx = slopeFor(cL1, cM, cR1, minDepth);
    Slope sRx = slopeFor(cM, cR1, cR2, minDepth);
    Slope sLx = slopeFor(cL2, cL1, cM, minDepth);
    Slope sCz = slopeFor(cD1, cM, cU1, minDepth);
    Slope sUz = slopeFor(cM, cU1, cU2, minDepth);
    Slope sDz = slopeFor(cD2, cD1, cM, minDepth);

    // ---- face fluxes (hydrostatic-reconstructed HLLC) ----
    FaceFlux fRx = evalXFace(cM, sCx, cR1, sRx, maxSpeed, g, minDepth, false);
    FaceFlux fLx = evalXFace(cL1, sLx, cM, sCx, maxSpeed, g, minDepth, true);
    FaceFlux fRz = evalZFace(cM, sCz, cU1, sUz, maxSpeed, g, minDepth, false);
    FaceFlux fLz = evalZFace(cD1, sDz, cM, sCz, maxSpeed, g, minDepth, true);

    float invDx = 1.0 / cell;
    float h = cM.h - dt * invDx * ((fRx.fh - fLx.fh) + (fRz.fh - fLz.fh));
    float qx = cM.qx - dt * invDx * ((fRx.fx - fLx.fx) + (fRz.fx - fLz.fx));
    float qy = cM.qy - dt * invDx * ((fRx.fy - fLx.fy) + (fRz.fy - fLz.fy));
    float foam = foamC - dt * invDx * (
        (fRx.fh * ((fRx.fh >= 0.0) ? foamC : cR1.foam) - fLx.fh * ((fLx.fh >= 0.0) ? cL1.foam : foamC)) +
        (fRz.fh * ((fRz.fh >= 0.0) ? foamC : cU1.foam) - fLz.fh * ((fLz.fh >= 0.0) ? cD1.foam : foamC)));

    // neighbour sediment values come from bedIn directly
    cL1.sed = clamp(safeVal(bedIn.Load(int3(clamp(i - 1, 0, NX - 1), j, 0)).y), 0.0, SED_CAP);
    cR1.sed = clamp(safeVal(bedIn.Load(int3(clamp(i + 1, 0, NX - 1), j, 0)).y), 0.0, SED_CAP);
    cU1.sed = clamp(safeVal(bedIn.Load(int3(i, clamp(j + 1, 0, NZ - 1), 0)).y), 0.0, SED_CAP);
    cD1.sed = clamp(safeVal(bedIn.Load(int3(i, clamp(j - 1, 0, NZ - 1), 0)).y), 0.0, SED_CAP);
    float cCc = (cM.h > minDepth) ? (sedC / max(cM.h, 1e-6)) : 0.0;
    float cL1c = (cL1.h > minDepth) ? (cL1.sed / cL1.h) : 0.0;
    float cR1c = (cR1.h > minDepth) ? (cR1.sed / cR1.h) : 0.0;
    float cU1c = (cU1.h > minDepth) ? (cU1.sed / cU1.h) : 0.0;
    float cD1c = (cD1.h > minDepth) ? (cD1.sed / cD1.h) : 0.0;
    float sedFluxRx = fRx.fh * ((fRx.fh >= 0.0) ? cCc : cR1c);
    float sedFluxLx = fLx.fh * ((fLx.fh >= 0.0) ? cL1c : cCc);
    float sedFluxRz = fRz.fh * ((fRz.fh >= 0.0) ? cCc : cU1c);
    float sedFluxLz = fLz.fh * ((fLz.fh >= 0.0) ? cD1c : cCc);
    float sed = sedC - dt * invDx * ((sedFluxRx - sedFluxLx) + (sedFluxRz - sedFluxLz));

    // ---- positivity / dry handling ----
    h = safeVal(h); qx = safeVal(qx); qy = safeVal(qy);
    if (!(h > minDepth)) {
        h = 0.0; qx = 0.0; qy = 0.0;
    }
    if (!(foam == foam) || foam < 0.0) foam = 0.0;

    float speed = 0.0;
    float u = 0.0;
    float v = 0.0;
    float nuT = 1e-5;
    float strainMag = 0.0;

    if (h > minDepth) {
        float h13 = pow(h, 1.0 / 3.0);
        u = qx / h; v = qy / h;
        speed = sqrt(u * u + v * v);

        // ---- semi-implicit Manning bottom friction ----
        float drag = g * manning * manning * speed / max(h13 * h, 1e-8);
        float fric = 1.0 / (1.0 + dt * drag);
        qx *= fric; qy *= fric;

        // ---- surface wind stress (rho_air/rho_water folded into RHO_AIR_OVER_WATER) ----
        float2 wdir = float2(sin(windAngle), cos(windAngle));
        float2 wv = wdir * windSpeed;
        float wmag = length(wv);
        float2 tau = wdir * (windDrag * RHO_AIR_OVER_WATER * wmag * windSpeed);
        qx += dt * tau.x;
        qy += dt * tau.y;

        // ---- strain rate + Smagorinsky eddy viscosity (depth-averaged turbulent stress) ----
        float uL = cL1.u, uR = cR1.u, vL = cL1.v, vR = cR1.v;
        float uD = cD1.u, uU = cU1.u, vD = cD1.v, vU = cU1.v;
        float dudx = (uR - uL) / (2.0 * cell);
        float dvdx = (vR - vL) / (2.0 * cell);
        float dudz = (uU - uD) / (2.0 * cell);
        float dvdz = (vU - vD) / (2.0 * cell);
        strainMag = sqrt(2.0 * (dudx * dudx + dvdz * dvdz) + (dudz + dvdx) * (dudz + dvdx));
        float mixLen = turbCs * cell;
        nuT = mixLen * mixLen * strainMag * 4.0 + 1e-5;

        // explicit turbulent momentum diffusion (central faces; stable at CFL used here)
        float invDx2 = 1.0 / (cell * cell);
        float hR = max(cR1.h, 0.0), hL = max(cL1.h, 0.0), hU = max(cU1.h, 0.0), hD = max(cD1.h, 0.0);
        float uR2 = cR1.h > minDepth ? cR1.u : u;
        float uL2 = cL1.h > minDepth ? cL1.u : u;
        float uU2 = cU1.h > minDepth ? cU1.u : u;
        float uD2 = cD1.h > minDepth ? cD1.u : u;
        float vR2 = cR1.h > minDepth ? cR1.v : v;
        float vL2 = cL1.h > minDepth ? cL1.v : v;
        float vU2 = cU1.h > minDepth ? cU1.v : v;
        float vD2 = cD1.h > minDepth ? cD1.v : v;
        float lapU = (0.5 * (h + hR) * (uR2 - u) - 0.5 * (h + hL) * (u - uL2)
                    + 0.5 * (h + hU) * (uU2 - u) - 0.5 * (h + hD) * (u - uD2)) * invDx2;
        float lapV = (0.5 * (h + hR) * (vR2 - v) - 0.5 * (h + hL) * (v - vL2)
                    + 0.5 * (h + hU) * (vU2 - v) - 0.5 * (h + hD) * (v - vD2)) * invDx2;
        qx += dt * nuT * lapU;
        qy += dt * nuT * lapV;

        // mild foam diffusion
        float lapF = (cR1.foam - 2.0 * foamC + cL1.foam + cU1.foam - 2.0 * foamC + cD1.foam) * invDx2;
        foam += dt * min(max(nuT, 2e-4), 2e-3) * lapF;

        // re-evaluate velocity after friction/wind/diffusion
        float invh = 1.0 / h;
        u = qx * invh; v = qy * invh;
        speed = sqrt(u * u + v * v);
        if (speed > maxSpeed) {
            float sc = maxSpeed / speed;
            qx *= sc; qy *= sc;
            u = qx * invh; v = qy * invh; speed = maxSpeed;
        }
    }

    // ---- wetting / drying: inflow boundary mass consistency ----
    // (h is already floored; tiny depths become dry)

    // ---- infiltration into bed wetness + drainage / evaporation ----
    float wetNew = wetC;
    if (h > minDepth) {
        float infRate = infiltration * saturate(h / INF_HREF);
        float storageRoom = max(0.0, 1.0 - wetNew) * WET_CAP;
        float infDepth = min(min(h, infRate * dt), storageRoom);
        if (infDepth > 0.0) {
            h -= infDepth;
            wetNew = min(1.0, wetNew + infDepth / WET_CAP);
        }
    }
    if (!(wetNew == wetNew)) wetNew = 0.0;
    wetNew = clamp(wetNew * exp(-(drainage + evaporation) * dt), 0.0, 1.0);
    if (!(h > minDepth)) { h = 0.0; qx = 0.0; qy = 0.0; }

    // ---- breaking diagnostics, TKE, Shields sediment ----
    float Fr = 0.0;
    float breakInt = 0.0;
    float theta = 0.0;
    float kNew = tkeC;
    if (h > minDepth) {
        Fr = speed / sqrt(g * max(h, 1e-4));
        // bore/breaking indicator: supercritical Froude number and flow convergence (bores)
        float divU = (cR1.u - cL1.u) / (2.0 * cell) + (cU1.v - cD1.v) / (2.0 * cell);
        float conv = max(0.0, -divU);
        breakInt = saturate(sstep(0.75, 1.55, Fr) * saturate(speed / 1.2) + conv * 0.25);
        float h13 = pow(h, 1.0 / 3.0);
        theta = (manning * manning * speed * speed) /
                max(SPEC_GRAV_MINUS1 * GRAIN_D50 * h13, 1e-9);
        float pShear = 3.0 * nuT * strainMag * strainMag;
        float pBreak = 0.05 * breakInt * g * speed;
        float pFric = 0.02 * g * manning * manning * speed * speed * speed / max(h13, 1e-4);
        kNew = kNew + dt * (pShear + pBreak + pFric - turbDamp * kNew);
    } else {
        kNew = kNew * exp(-max(turbDamp, 0.05) * dt);
    }
    kNew = clamp(safeVal(kNew), 0.0, 8.0);

    // ---- sediment erosion / deposition ----
    if (h > minDepth) {
        float erodeRate = sedimentErode * saturate((theta - shieldsCrit) / shieldsCrit) * 0.05
                        * saturate(h / 0.05);
        float depRate = sedimentDeposit * settling * (sed / max(h, 0.02));
        sed += dt * (erodeRate - depRate);
    } else {
        sed = sed * exp(-dt * 2.0);
    }
    sed = clamp(safeVal(sed), 0.0, SED_CAP);

    // ---- foam: decay, stranding / re-entrainment, breaking generation ----
    float strandNew = strandC;
    if (h < foamMinDepth) {
        float frac = 1.0 - exp(-foamStrand * 2.0 * dt);
        float df = clamp(foam, 0.0, foamMax) * frac;
        foam -= df;
        strandNew = min(2.0, strandNew + df);
    } else {
        float frac = 1.0 - exp(-foamStrand * 0.5 * dt);
        float de = strandNew * frac;
        strandNew -= de;
        foam += de;
        float gen = foamGen * (0.35 * breakInt * saturate(speed / 1.5) + 0.015 * sqrt(max(kNew - 0.02, 0.0)));
        foam += dt * gen;
    }
    foam = clamp(safeVal(foam), 0.0, foamMax);
    foam *= exp(-foamDecay * dt);
    strandNew = clamp(safeVal(strandNew) * exp(-foamDecay * 0.25 * dt), 0.0, 2.0);

    // ---- live player wading coupling: moving body drag/entrainment + footstep pressure pulse ----
    // Guarded so wadeStrength == 0 (headless --shot / non-walking) changes nothing bit-wise.
    if (wadeStrength > 0.0 && h > minDepth) {
        float cxp = x0 + (float(i) + 0.5) * cell;
        float czp = z0 + (float(j) + 0.5) * cell;
        float2 relP = float2(cxp - playerX, czp - playerZ);
        float d2p = dot(relP, relP);
        float R = playerRad;
        float R2 = R * R;
        if (d2p < R2 * 10.0) {
            float rr = sqrt(max(d2p, 1e-8));
            float2 radDir = d2p > 1e-10 ? relP / rr : float2(0.0, 0.0);
            float inside = saturate(1.0 - rr / R);
            float falloff = exp(-d2p / max(R2, 1e-4));
            float2 pvel = float2(playerVX, playerVZ);
            float pspeed = length(pvel);
            float2 ucur = float2(qx, qy) / max(h, 1e-4);
            float2 accel = (pvel - ucur) * (inside * 2.6 + falloff * 0.7);
            float ahead = saturate(dot(radDir, pvel) / max(pspeed, 0.05));
            accel += radDir * ahead * pspeed * falloff * 1.1;
            qx += h * accel.x * dt;
            qy += h * accel.y * dt;
            float dragB = 1.0 / (1.0 + dt * (inside * 6.0 + falloff * 1.2));
            qx *= dragB; qy *= dragB;
            if (footImpulse > 0.0 && ub.u[0].z < 0.5) {
                float rs = rr / 0.55;
                float bump = exp(-rs * rs * 2.2) - 0.32 * exp(-pow((rs - 1.15) / 0.32, 2.0));
                float amp = 0.016 * (0.35 + 0.65 * saturate(h / 0.12));
                h += footImpulse * amp * bump;
                if (h < 0.0) h = 0.0;
                float cwave = sqrt(g * max(h, 1e-3));
                qx += radDir.x * footImpulse * 0.020 * bump * cwave;
                qy += radDir.y * footImpulse * 0.020 * bump * cwave;
            }
        }
    }

    // final sanitisation and write
    h = (h == h && abs(h) < 1e6) ? max(h, 0.0) : 0.0;
    qx = (qx == qx && abs(qx) < 1e9) ? qx : 0.0;
    qy = (qy == qy && abs(qy) < 1e9) ? qy : 0.0;
    if (h <= 0.0) { h = 0.0; qx = 0.0; qy = 0.0; }

    stateOut[int2(i, j)] = float4(h, qx, qy, foam);
    bedOut[int2(i, j)] = float4(wetNew, sed, strandNew, kNew);
}
