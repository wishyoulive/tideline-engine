// Swash / thin-water GPU solver: depth-integrated incompressible Navier-Stokes (shallow-water
// equations) in conservative finite-volume form, well-balanced over wet/dry terrain.
//
// Grid: NX x NZ cells (1024 x 640, 0.25 m), cell-centred conserved state:
//   stateIn/out = (h [m], qx [m^2/s], qy [m^2/s], foam F [0..foamMax])
//   bedIn/out   = (wetness [0..1], suspended sediment [kg/m^2], stranded foam [0..1], TKE [m^2/s^2])
//
// Numerical method (dt is CFL-limited by the host):
//   - Primitive reconstruction: MUSCL with MC limiter on water surface eta = h + z_b and (u,v),
//     first-order fallback at wet/dry interfaces.
//   - Well-balanced hydrostatic reconstruction (Audusse et al. 2004) with the interface bed
//     z_f = max(z_L, z_R), positivity-preserving star depths.
//   - HLLC approximate Riemann solver with Davis wave-speed bounds and contact speed sM.
//   - Semi-implicit Manning bottom friction, surface wind stress, Smagorinsky eddy viscosity
//     (depth-averaged turbulent Reynolds stress), velocity cap.
//   - Planetary charts exchange water at submerged perimeter faces using the
//     wave spectrum and outgoing Riemann invariant. Coastal strips retain
//     their seaward elevation boundary and three free-slip walls.
//   - Coupled closures: Darcy infiltration <-> substrate wetness, drainage/evaporation, TKE
//     production from shear + breaking, advected foam with breaking generation / decay /
//     stranding / re-entrainment, Shields-parameter sediment resuspension + settling.
//
// SwashUB layout (matches src/sim/coast_gpu_support.h, 192 bytes = float4 u[12]):
//   u[0]=(nx,nz,substep,frame) u[1]=(x0,z0,cell,dt) u[2]=(time,seaLevel,g,manning_n)
//   u[3]=(infiltration,evaporation,drainage,foamGen)
//   u[4]=(foamDecay,foamStrand,foamMinDepth,foamMax)
//   u[5]=(riverCenter,riverHalfWidth,inflowMean,riverPeakDischargePerMetre)
//   u[6]=(riverVx,riverVz,oceanEdges,minDepth)
//   u[7]=(sedimentErode,sedimentDeposit,maxSpeed,pad)
//   u[8]=(turbCs,turbDamp,shieldsCrit,settling) u[9]=(windDrag,windSpeed,windAngle,hasFootprints)
//   u[10]=(playerX,playerZ,bodyRadius,wadeStrength) u[11]=(playerVelX,playerVelZ,footstepImpulse,hasBodyImpulses)
//   Binding 16 stores a sparse directory of 8x8 blocks of body impulses.
//   u[7].w = canonical shore/material flag (1 = matTex + shoreTex canonical bed, 0 = legacy hash path)

#include "surface.slang"
//
// w3 foam population bindings (interface agreement w1/w2/w4/w5):
//   7 = matTex (bed drag and solid obstacle mask)   8 = WaveUB (shared wave forcing)
//   9 = foamIn (SAMPLED RGBA32F: Ft,Fr,Gb,Nb)
//  10 = foamAuxIn (SAMPLED RGBA32F: dx,dz,Ns,age)
//  11 = foamOut (STORAGE RGBA32F), 12 = foamAuxOut (STORAGE RGBA32F)
//  13 = FoamUB (UNIFORM_BUFFER, 192 B)
// Legacy scalar F branch is bit-preserved behind FoamUB.f[6].z (swash.foam.population=0).

struct SwashUB {
    float4 u[12];
};
struct FoamUB {
    float4 f[12];
};

[[vk::binding(0, 0)]] ConstantBuffer<SwashUB> ub;
[[vk::binding(1, 0)]] Texture2D<float> heightTex;
[[vk::binding(2, 0)]] Texture2D<float4> stateIn;
[[vk::binding(3, 0)]] Texture2D<float4> bedIn;
[[vk::binding(4, 0)]] RWTexture2D<float4> stateOut;
[[vk::binding(5, 0)]] RWTexture2D<float4> bedOut;
[[vk::binding(6, 0)]] Texture2D<float> elevTex;
// Shared wave field from Renderer (368 B; identical to FrameUB slots 35..57 / common.slang WaveUB).
// MUST MATCH shaders/common.slang waveLocalK / waveShoalKs / oceanWaveField.
struct WaveUB {
    float4 hdr[3];     // 0:(nComps,U10,sigmaTotal,whitecap) 1:(uStar,fetch,Hs,sigmaUnres)
                       // 2:(windDirX,windDirZ,sumA,chop)
    float4 compA[10];  // (dirX, dirZ, k_deep, amp_deep)
    float4 compB[10];  // (omega, phase, wavelengthDeep, flags)
};
[[vk::binding(8, 0)]] ConstantBuffer<WaveUB> wv;
[[vk::binding(7, 0)]] Texture2D<float4> matTex;       // canonical per-cell material (RGBA8)
[[vk::binding(14, 0)]] Texture2D<float4> shoreTexIn;  // canonical shore state (RGBA32F): r=wet,g=dz,b=comp,a=armour
[[vk::binding(15, 0)]] Texture2D<float4> footprintTex;// player deformation (2048^2 RGBA8)
[[vk::binding(9, 0)]] Texture2D<float4> foamIn;
[[vk::binding(10, 0)]] Texture2D<float4> foamAuxIn;
[[vk::binding(11, 0)]] RWTexture2D<float4> foamOut;
[[vk::binding(12, 0)]] RWTexture2D<float4> foamAuxOut;
[[vk::binding(13, 0)]] ConstantBuffer<FoamUB> fub;
[[vk::binding(16, 0)]] StructuredBuffer<float> bodyImpulses;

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

// MUST MATCH shaders/common.slang waveDispersionShoal() and Renderer::waveDispersionShoalCpu().
// Deep-water fast path (k0*h >= 4.5 => k=k0, Ks=1), single-tanh dispersion approximation,
// algebraic shoaling Ks via sinh(2kh)=2t/(1-t^2).
float swWaveDispersionShoal(float k0, float depth, out float ks) {
    float h = max(depth, 0.02);
    float y = k0 * h;
    if (y >= 4.5) { ks = 1.0; return k0; }
    float t0 = tanh(max(y, 1e-4));
    float corr = 1.0 + t0 * (1.0 - t0) * (0.14227804 + 0.13773981 * t0);
    float kl = k0 * corr / sqrt(max(t0, 1e-5));
    float kh = kl * h;
    if (kh >= 4.5) { ks = 1.0; return kl; }
    float tk = max(tanh(kh), 1e-4);
    float base = max(1.0 + kh * (1.0 / tk - tk), 0.01);
    ks = clamp((1.0 / sqrt(base)) * (1.0 / sqrt(sqrt(tk))), 0.45, 4.0);
    return kl;
}
// Canonical support maps (manual bilinear for the RGBA8 footprint map, texel Load for RGBA32F shore).
float footprintDepSwash(float2 xz) {
    float2 uv = (xz - float2(-80.0, -24.0)) / 160.0;
    if (uv.x <= 0.0 || uv.x >= 1.0 || uv.y <= 0.0 || uv.y >= 1.0) return 0.0;
    float2 f = uv * 2048.0 - 0.5;
    float2 fl = floor(f);
    float2 t = saturate(f - fl);
    int2 ip = int2(fl);
    int2 mx = int2(2047, 2047);
    int2 a = clamp(ip, int2(0, 0), mx);
    int2 b = clamp(ip + int2(1, 0), int2(0, 0), mx);
    int2 c = clamp(ip + int2(0, 1), int2(0, 0), mx);
    int2 d = clamp(ip + int2(1, 1), int2(0, 0), mx);
    float4 v00 = footprintTex.Load(int3(a.x, a.y, 0));
    float4 v10 = footprintTex.Load(int3(b.x, b.y, 0));
    float4 v01 = footprintTex.Load(int3(c.x, c.y, 0));
    float4 v11 = footprintTex.Load(int3(d.x, d.y, 0));
    float4 fp = lerp(lerp(v00, v10, t.x), lerp(v01, v11, t.x), t.y);
    return -0.026 * fp.r + 0.007 * fp.a;
}
float canonicalBedElev(int ii, int jj) {
    float e = elevTex.Load(int3(ii, jj, 0));
    if (ub.u[7][3] > 0.5) {
        float4 sh = shoreTexIn.Load(int3(ii, jj, 0));
        float x = ub.u[1].x + ((float)ii + 0.5) * ub.u[1].z;
        float z = ub.u[1].y + ((float)jj + 0.5) * ub.u[1].z;
        float dep = 0.0;
        if (ub.u[9].w > 0.5) dep = footprintDepSwash(float2(x, z));
        e += sh.g + dep;
    }
    return e;
}

// Match CoastalSim::boundaryGhost. The cardinal stencil never needs a
// diagonal ghost. At a corner each face gets its own inward unit normal.
Cell loadCell(int i, int j, int NX, int NZ, float x0, float z0, float cell, float time,
              float seaLevel, float gravity, float minDepth, float inflowMean) {
    Cell c;
    int ii = clamp(i, 0, NX - 1);
    int jj = clamp(j, 0, NZ - 1);
    float4 s = stateIn.Load(int3(ii, jj, 0));
    float h = max(0.0, safeVal(s.x));
    c.h = h; c.qx = safeVal(s.y); c.qy = safeVal(s.z); c.foam = max(0.0, safeVal(s.w));
    c.z = canonicalBedElev(ii, jj);
    c.sed = 0.0;
    float invh = (h > minDepth * 0.1) ? (1.0 / max(h, 1e-6)) : 0.0;
    c.u = c.qx * invh; c.v = c.qy * invh;

    if (i != ii || j != jj) {
        float2 inward = sign(float2(ii-i,jj-j));
        bool oceanEdges = ub.u[6].z > 0.5;
        float depthW = seaLevel + inflowMean - c.z;
        if (oceanEdges ? depthW <= minDepth : j >= 0) {
            if (i != ii) { c.u = -c.u; c.qx = -c.qx; }
            if (j != jj) { c.v = -c.v; c.qy = -c.qy; }
            c.eta = c.z + h;
            return c;
        }
        float uInt = c.u;
        float vInt = c.v;
        float hInt = c.h;
        float cInt = sqrt(max(gravity * hInt, 0.0));
        // Coordinates at the boundary face relative to the spectral origin (0, z0).
        float2 face = float2(x0,0) + (float2(ii,jj) + 0.5 - 0.5*inward) * cell;
        float zb = c.z;
        float depthEff = max(depthW, 0.02);
        float fade = sstep(0.0, 0.55, max(depthW, 0.0)) * sstep(-0.02, 0.22, depthW);
        float chopA = 0.55 * min(max(wv.hdr[2].w, 0.0), 2.0);
        int nComp = int(wv.hdr[0].x + 0.5);
        float etaW = 0.0;
        float sumA = 0.0;
        float2 incident = 0;
        float2 domDir = float2(0.0, 1.0);
        for (int ci = 0; ci < 10; ci++) {
            if (ci >= nComp) break;
            float4 A = wv.compA[ci];
            float amp = A.w;
            if (amp <= 1e-4) continue;
            float4 B = wv.compB[ci];
            if (B.w >= 3.5) continue; // normal-only short wave: not part of boundary elevation
            if (oceanEdges && dot(A.xy,inward) <= 0) continue;
            float ks;
            float kl = swWaveDispersionShoal(A.z, depthEff, ks);
            float aEff = amp * ks * fade;
            sumA += aEff;
            float ph = B.x * time - kl * dot(A.xy,face) + B.y;
            float s = sin(ph), cs = cos(ph);
            etaW += aEff * s * (1.0 + chopA * cs);
            if (oceanEdges)
                incident += A.xy * (aEff*s*B.x / (max(kl,1e-5)*max(depthW,0.2)));
            else domDir += A.xy * amp;
        }
        float lim = 0.78 * max(depthW, 0.05);
        float cap = (sumA > lim) ? lim / max(sumA, 1e-4) : 1.0;
        etaW *= cap;
        float eta = seaLevel + inflowMean + etaW;
        float hg = max(0.0, eta - zb);
        float cg = sqrt(max(gravity * hg, 0.0));
        if (oceanEdges) {
            // Retain u-2c from the interior and take u+2c from the ocean.
            // For a supercritical flow all characteristics have one sign.
            float2 velocity = float2(uInt,vInt);
            incident *= cap;
            float un = dot(inward,velocity), incoming = dot(inward,incident);
            float speed = un;
            if (un >= cInt) { c.h = hg; speed = incoming; }
            else if (un > -cInt) {
                float dc = 0.25 * (incoming-un + 2*(cg-cInt));
                speed += 2*dc;
                c.h = dc < -cInt ? 0 : max(0.0,hInt + dc*(2*cInt+dc)/gravity);
            }
            float2 tangent = float2(-inward.y,inward.x);
            float2 v = inward*speed + tangent*dot(tangent,speed>0 ? incident : velocity);
            c.u = c.h > minDepth ? v.x : 0;
            c.v = c.h > minDepth ? v.y : 0;
            c.qx = c.u*c.h;
            c.qy = c.v*c.h;
            c.eta = zb+c.h;
            c.foam = 0;
            return c;
        }
        float dl = length(domDir);
        if (dl > 1e-4) domDir /= dl; else domDir = float2(0.0, 1.0);
        float st = domDir.x;
        float ct = domDir.y;
        // decompose interior velocity along dominant wave normal d=(st,ct) and tangent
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
        // Trace the outgoing signal to the half-time face. Extrapolating
        // all the way to the spatial face with a forward Euler flux feeds
        // short waves at finite CFL. Use one bound for both axes, including
        // diagonal gravity modes in the unsplit update.
        float speed = abs(b.u) + abs(b.v) + (4.0/3.0)*sqrt(ub.u[2].z*b.h);
        float trace = saturate(1.0 - speed * ub.u[1].w / ub.u[1].z);
        s.de = trace*mcLimiter(c.eta - b.eta, b.eta - a.eta);
        s.du = trace*mcLimiter(c.u - b.u, b.u - a.u);
        s.dv = trace*mcLimiter(c.v - b.v, b.v - a.v);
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

struct FaceBase {
    float4 flux;   // x=fh, y=fN (normal momentum), z=fT (tangential momentum), w=zf
    float2 hydro;  // x=hLf, y=hLs (hydrostatic reconstruction depths on the L side)
};
FaceBase evalFaceBase(Cell L, Slope sL, Cell R, Slope sR, float maxSpeed, float g, bool alongZ) {
    FaceBase o; o.flux = float4(0.0, 0.0, 0.0, max(L.z, R.z)); o.hydro = float2(0.0, 0.0);
    float zf = o.flux.w;
    float etaL = L.eta + 0.5 * sL.de;
    float etaR = R.eta - 0.5 * sR.de;
    float hLf = max(0.0, etaL - L.z);
    float hLs = max(0.0, etaL - zf);
    float hRs = max(0.0, etaR - zf);
    float uL = clamp(L.u + 0.5 * sL.du, -maxSpeed, maxSpeed);
    float vL = clamp(L.v + 0.5 * sL.dv, -maxSpeed, maxSpeed);
    float uR = clamp(R.u - 0.5 * sR.du, -maxSpeed, maxSpeed);
    float vR = clamp(R.v - 0.5 * sR.dv, -maxSpeed, maxSpeed);
    if (hLs <= 0.0) { uL = 0.0; vL = 0.0; }
    if (hRs <= 0.0) { uR = 0.0; vR = 0.0; }
    float Fh, Fqn, Fqt;
    hllcFlux(hLs, alongZ ? vL : uL, alongZ ? uL : vL,
             hRs, alongZ ? vR : uR, alongZ ? uR : vR, g, Fh, Fqn, Fqt);
    o.flux = float4(Fh, Fqn, Fqt, zf);
    o.hydro = float2(hLf, hLs);
    return o;
}
// ---------------------------------------------------------------- w3 foam population state helpers
// foamTex RGBA32F: r=Ft thick whitecap air thickness [m], g=Fr raft thickness [m],
//                  b=Gb submerged bubble-column air thickness [m], a=Nb submerged number [1/m^2]
// foamAuxTex RGBA32F: r,g=dx,dz advected material displacement [m], b=Ns surface number [1/m^2],
//                     a=age [s]
struct FoamCell {
    float4 q;    // Ft, Fr, Gb, Nb
    float4 aux;  // dx, dz, Ns, age
};

FoamCell loadFoamCell(int i, int j, int NX, int NZ) {
    FoamCell c;
    c.q = float4(0.0, 0.0, 0.0, 0.0);
    c.aux = float4(0.0, 0.0, 0.0, 0.0);
    if (i < 0 || i >= NX || j < 0 || j >= NZ) return c;
    float4 q = foamIn.Load(int3(i, j, 0));
    float4 a = foamAuxIn.Load(int3(i, j, 0));
    c.q = float4(max(safeVal(q.x), 0.0), max(safeVal(q.y), 0.0), max(safeVal(q.z), 0.0), max(safeVal(q.w), 0.0));
    c.aux = float4(safeVal(a.x), safeVal(a.y), max(safeVal(a.z), 0.0), max(safeVal(a.w), 0.0));
    return c;
}

// Face flux for a depth-integrated/areal quantity Q advected by velocity u = fh / h_upwind.
// Using the same upwind state on both sides of an interior face keeps the finite-volume sum
// telescoping (exact closed-domain conservation of gas/numbers).
float faceVel(float fh, float hUp, float maxSpeed) {
    float v = fh / max(hUp, 0.01);
    return clamp(v, -maxSpeed, maxSpeed);
}

// Age and the material coordinate are properties of the surface gas.
// Move their first moments with Ft + Fr, then divide by the transported
// surface inventory. Crossing a face also changes the receiving cell's
// origin for X = p + d. Uniform flow therefore translates the pattern by
// the travelled distance, even when the displacement starts at zero.
float3 transportFoamLabels(FoamCell c, FoamCell L, FoamCell R, FoamCell D, FoamCell U,
                           float local, float4 incoming, float cell) {
    float keep = local * (c.q.x+c.q.y);
    float4 gas = incoming * float4(L.q.x+L.q.y, R.q.x+R.q.y, D.q.x+D.q.y, U.q.x+U.q.y);
    float total = keep + dot(gas,1.0);
    if (total <= 1e-14) return c.aux.xyw;
    float3 moment = keep*c.aux.xyw + gas.x*L.aux.xyw + gas.y*R.aux.xyw
                  + gas.z*D.aux.xyw + gas.w*U.aux.xyw;
    moment.xy += cell*(gas.yw-gas.xz);
    return moment/total;
}

FoamCell advectFoam(FoamCell cC, FoamCell cL, FoamCell cR, FoamCell cD, FoamCell cU,
                    float fhRx, float fhLx, float fhRz, float fhLz,
                    float hC, float hL, float hR, float hD, float hU,
                    float dt, float invDx, float maxSpeed) {
    float vRx = faceVel(fhRx, (fhRx >= 0.0) ? hC : hR, maxSpeed);
    float vLx = faceVel(fhLx, (fhLx >= 0.0) ? hL : hC, maxSpeed);
    float vRz = faceVel(fhRz, (fhRz >= 0.0) ? hC : hU, maxSpeed);
    float vLz = faceVel(fhLz, (fhLz >= 0.0) ? hD : hC, maxSpeed);
    float4 qRx = (fhRx >= 0.0) ? cC.q : cR.q;
    float4 qLx = (fhLx >= 0.0) ? cL.q : cC.q;
    float4 qRz = (fhRz >= 0.0) ? cC.q : cU.q;
    float4 qLz = (fhLz >= 0.0) ? cD.q : cC.q;
    float nRx = (fhRx >= 0.0) ? cC.aux.z : cR.aux.z;
    float nLx = (fhLx >= 0.0) ? cL.aux.z : cC.aux.z;
    float nRz = (fhRz >= 0.0) ? cC.aux.z : cU.aux.z;
    float nLz = (fhLz >= 0.0) ? cD.aux.z : cC.aux.z;
    FoamCell o;
    o.q = cC.q - dt * invDx * ((vRx * qRx - vLx * qLx) + (vRz * qRz - vLz * qLz));
    o.aux.z = cC.aux.z - dt * invDx * ((vRx * nRx - vLx * nLx) + (vRz * nRz - vLz * nLz));
    float4 flux = float4(vLx,-vRx,vLz,-vRz) * (dt*invDx);
    float keep = max(0.0,1.0 + dot(min(flux,0.0),1.0));
    o.aux.xyw = transportFoamLabels(cC,cL,cR,cD,cU,keep,max(flux,0.0),1.0/invDx);
    o.q = float4(max(safeVal(o.q.x), 0.0), max(safeVal(o.q.y), 0.0), max(safeVal(o.q.z), 0.0), max(safeVal(o.q.w), 0.0));
    o.aux = float4(safeVal(o.aux.x), safeVal(o.aux.y), max(safeVal(o.aux.z), 0.0), max(safeVal(o.aux.w), 0.0));
    return o;
}

FoamCell diffuseFoam(FoamCell c, FoamCell L, FoamCell R, FoamCell D, FoamCell U, float k) {
    FoamCell o = c;
    o.q.x = c.q.x + k * ((R.q.x - 2.0 * c.q.x + L.q.x) + (U.q.x - 2.0 * c.q.x + D.q.x));
    o.q.y = c.q.y + k * ((R.q.y - 2.0 * c.q.y + L.q.y) + (U.q.y - 2.0 * c.q.y + D.q.y));
    o.q.z = c.q.z + k * ((R.q.z - 2.0 * c.q.z + L.q.z) + (U.q.z - 2.0 * c.q.z + D.q.z));
    o.q.w = c.q.w + k * ((R.q.w - 2.0 * c.q.w + L.q.w) + (U.q.w - 2.0 * c.q.w + D.q.w));
    o.aux.z = c.aux.z + k * ((R.aux.z - 2.0 * c.aux.z + L.aux.z) + (U.aux.z - 2.0 * c.aux.z + D.aux.z));
    // The turbulent exchange is local and has no mean drift.
    o.aux.xyw = transportFoamLabels(c,L,R,D,U,1.0-4.0*k,k,0.0);
    o.q = float4(max(safeVal(o.q.x), 0.0), max(safeVal(o.q.y), 0.0), max(safeVal(o.q.z), 0.0), max(safeVal(o.q.w), 0.0));
    o.aux = float4(safeVal(o.aux.x), safeVal(o.aux.y), max(safeVal(o.aux.z), 0.0), max(safeVal(o.aux.w), 0.0));
    return o;
}

float foamRadiusFrom(float gasThickness, float numberDensity) {
    if (gasThickness <= 1e-14 || numberDensity <= 1e-9) return 0.0;
    return pow(3.0 * gasThickness / (4.0 * SW_PI * numberDensity), 0.3333333333);
}

// Mirror rockWakeGas in coastal.cpp. Existing stencil heights reject
// submerged or flat faces before loading any additional material texels.
float rockWakeFace(int2 p, float rise, float away, float h, float speed, float head) {
    if (h - rise >= head) return 0.0;
    if ((matFlagsFromTex(matTex.Load(int3(p, 0))) & MF_OBSTACLE) == 0) return 0.0;
    float vent = 1.0 - smoothstep(0.0, head, h - rise);
    return saturate(rise / h) * vent * saturate(0.5 + 0.5 * away / speed);
}

float rockWakeGas(int2 p, float4 rise, float h, float2 velocity, float speed,
                  float dtDrag, float fric, float g, float cell, float foamGen) {
    float gh = g * h, speed2 = speed * speed;
    if (speed2 <= 0.18 * 0.18 * gh) return 0.0;
    float head = min(0.8 * h, 0.5 * speed2 / g);
    // One drag budget per receiver, even where two boulders meet. The
    // boundary ghosts have the same elevation as the receiver (rise=0).
    float wake = rockWakeFace(p + int2(-1, 0), rise.x,  velocity.x, h, speed, head);
    wake = max(wake, rockWakeFace(p + int2(1, 0), rise.y, -velocity.x, h, speed, head));
    wake = max(wake, rockWakeFace(p + int2(0, -1), rise.z, velocity.y, h, speed, head));
    wake = max(wake, rockWakeFace(p + int2(0, 1), rise.w, -velocity.y, h, speed, head));
    if (wake <= 0.0) return 0.0;

    const float sigmaRho = 0.072 / 1000.0;
    float weber = speed2 * min(h, cell) / sigmaRho;
    wake *= smoothstep(0.18*0.18, 0.55*0.55, speed2 / gh) * smoothstep(100.0, 400.0, weber);
    float sub = saturate(fub.f[0].w);
    float aSurf = clamp(fub.f[1].w, 2e-5, 4e-3), aSub = clamp(fub.f[1].z, 1e-5, 2e-3);
    float cost = 3.0 * sigmaRho * ((1.0-sub)/aSurf + sub/aSub) + 0.5 * gh * sub;
    // Exact Manning energy loss per area / density. This form of 1-fric^2
    // keeps precision when dt*drag is small in single precision.
    float loss = 0.5 * h * speed2 * dtDrag * fric * (1.0 + fric);
    float efficiency = min(0.25, 0.04 * fub.f[6].y * (foamGen / 0.25));
    return efficiency * wake * loss / cost;
}

// Same gas [m] and count [1/m²] admission rule as foam_admission.h.
float admitFoam(inout float gas, inout float count, float offered, float radius,
                float gasMax, float countMax) {
    float v = 4.18879020478639 * radius * radius * radius;
    float add = max(0.0, min(offered, min(gasMax-gas, (countMax-count)*v)));
    gas += add;
    count += add / v;
    return add;
}

void evolveFoam(inout FoamCell fc, float h, float speed, float breakInt, float windBreaking, float kNew,
                float dt, float foamGen, float windSpeed, float foamStrand, float foamMinDepth,
                float foamMax, float wakeGas, inout float strandNew, out float legacyF) {
    float4 f0 = fub.f[0], f1 = fub.f[1], f2 = fub.f[2], f3 = fub.f[3];
    float4 f4 = fub.f[4], f5 = fub.f[5], f6 = fub.f[6];
    float kThick0 = max(f0.x, 0.0), kRaft = max(f0.y, 0.0), raftYield = f0.z, subFrac = saturate(f0.w);
    float C_brk = max(f1.x, 0.0), C_tke = max(f1.y, 0.0);
    float aInjSub = clamp(f1.z, 1e-5, 2e-3), aInjSurf = clamp(f1.w, 2e-5, 4e-3);
    float K_ep = max(f2.x, 0.0), aMin = max(f2.y, 1e-6), HmixMax = max(f2.z, 0.05), advMax = max(f2.w, 1.0);
    float C_cs = max(f3.x, 0.0), C_ct = max(f3.y, 0.0), C_brksurf = max(f3.z, 0.0), C_kb = max(f3.w, 0.0);
    float aRef = max(f4.x, 1e-5), kStrandMul = max(f4.y, 0.0), S_STRAND = max(f4.z, 1e-4), ageMax = max(f4.w, 1.0);
    float FtMax = max(f5.x, 0.0), FrMax = max(f5.y, 0.0), GbMax = max(f5.z, 0.0), NsMax = max(f5.w, 1e6);
    float C_wind = max(f6.x, 0.0);

    float Ft = max(fc.q.x, 0.0), Fr = max(fc.q.y, 0.0);
    float Gb = max(fc.q.z, 0.0), Nb = max(fc.q.w, 0.0);
    float dx = fc.aux.x, dz = fc.aux.y;
    float Ns = max(fc.aux.z, 0.0), age = clamp(fc.aux.w, 0.0, ageMax);
    // Compressed cells vent both moments in proportion.
    if (Ft > FtMax || Fr > FrMax) {
        float before = Ft + Fr;
        Ft = min(Ft, FtMax);
        Fr = min(Fr, FrMax);
        Ns *= (Ft+Fr)/before;
    }
    if (Gb > GbMax) {
        Nb *= GbMax/Gb;
        Gb = GbMax;
    }
    if (Ns > NsMax) {
        float keep = NsMax/Ns;
        Ft *= keep; Fr *= keep; Ns = NsMax;
    }
    if (Nb > NsMax) {
        Gb *= NsMax/Nb;
        Nb = NsMax;
    }
    float surfOld = Ft + Fr;
    float aB;
    float Hmix = clamp(h, 0.05, HmixMax);

    // ---- 1. air entrainment from breaking / TKE (+ optional wind aeration) ----
    float fgen = max(foamGen, 0.0);
    if (fgen > 0.0) {
        // Deadband: only genuine breaking events entrain air. Without this gate, the small
        // convergence/Froude residual of every passing swell slowly seeds foam over the whole
        // ocean until it accumulates into a permanent sheet over long runs.
        float brkOn = sstep(0.07, 0.24, breakInt);
        float S_air = fgen * (C_brk * breakInt * brkOn * saturate(speed / 1.2)
                            + C_tke * saturate(breakInt * 4.0) * sqrt(max(kNew - 0.05, 0.0)));
        // Wind sets the potential whitecap area. Only a resolved moving
        // breaker can inject that air. Convert dimensionless area to volume
        // flux with a 3 mm gas layer replenished over a 0.5 s overturn.
        if (windSpeed > 8.0 && C_wind > 0.0 && windBreaking > 0.07) {
            float W = saturate(3.84e-6 * pow(windSpeed,3.41));
            float active = sstep(0.07,0.24,windBreaking) * sstep(0.02,0.06,h)
                         * saturate(speed / 0.65);
            float area = max(W-0.01,0.0) * saturate((windSpeed-8.0)/12.0);
            // Conditional coverage inside an active breaker.
            float fraction = area / max(W,0.03);
            S_air += (fgen/0.25) * C_wind * fraction * (0.003/0.5) * active;
        }
        admitFoam(Ft, Ns, (1.0-subFrac)*S_air*dt, aInjSurf, FtMax, NsMax);
        admitFoam(Gb, Nb, subFrac*S_air*dt, aInjSub, GbMax, NsMax);
    }
    // ---- 2. buoyant rise of submerged bubbles to surface ----
    if (Gb > 1e-14 && Nb > 1e-9) {
        aB = clamp(foamRadiusFrom(Gb, Nb), 1e-5, 2e-3);
        float ur = min(2.18e6 * aB * aB, 0.35 * sqrt(aB / 0.002));
        // Move the same fraction of both measured moments. Blocked
        // bubbles remain submerged. Clamped radius sets velocity only.
        float frac = saturate(min(ur*dt/Hmix, min((FtMax-Ft)/Gb, (NsMax-Ns)/Nb)));
        float gas = frac*Gb, count = frac*Nb;
        Gb -= gas; Nb -= count;
        Ft += gas; Ns += count;
    }
    if (Gb <= 1e-14) { Gb = 0.0; Nb = 0.0; }

    if (Ft + Fr > surfOld) {
        float keep = surfOld / (Ft + Fr);
        dx *= keep; dz *= keep;
        age *= keep;
    }

    // ---- 3. Epstein-Plesset dissolution ----
    if (Gb > 1e-14 && Nb > 1e-9 && K_ep > 0.0) {
        float a0 = clamp(foamRadiusFrom(Gb, Nb), 1e-5, 2e-3);
        float a02 = a0 * a0;
        float aN2 = a02 - K_ep * dt;
        if (aN2 <= 0.0 || sqrt(max(aN2, 0.0)) < aMin) {
            Gb = 0.0; Nb = 0.0;
        } else {
            float ratio = aN2 / max(a02, 1e-20);
            Gb *= ratio * sqrt(ratio);
        }
    }

    // ---- 4. turbulent breakup ----
    if (Gb > 1e-14 && Nb > 1e-9 && C_kb > 0.0 && kNew > 1e-6) {
        aB = clamp(foamRadiusFrom(Gb, Nb), 1e-5, 2e-3);
        float l_mix = max(0.1 * max(h, 0.05), 0.03);
        float eps = 0.16 * pow(max(kNew, 0.0), 1.5) / l_mix;
        float We = 1000.0 * pow(max(eps, 0.0), 0.6666667) * pow(aB, 1.6666667) / 0.072;
        float k_brk = C_kb * (pow(max(eps, 0.0), 0.3333333) / pow(aB, 0.6666667))
                    * saturate(We / 1.2);
        Nb += 7.0 * k_brk * Nb * dt;
    }
    if (Ft > 1e-14 && Ns > 1e-6 && C_brksurf > 0.0) {
        float k_brk_s = C_brksurf * breakInt;
        Ns += k_brk_s * Ns * dt;
    }

    // ---- 5. coalescence ----
    if (Gb > 1e-14 && Nb > 1e-9 && C_cs > 0.0) {
        aB = clamp(foamRadiusFrom(Gb, Nb), 1e-5, 2e-3);
        float ur = min(2.18e6 * aB * aB, 0.35 * sqrt(aB / 0.002));
        float beta = Gb / Hmix;
        float k_cs = C_cs * saturate(beta / 1e-3) * (ur / max(Hmix, 0.05));
        Nb = max(0.0, Nb * (1.0 - min(k_cs * dt, 0.95)));
    }
    float surfTot = Ft + Fr;
    if (Ft > 1e-14 && Ns > 1e-6 && surfTot > 1e-12 && C_ct > 0.0) {
        float k_ct = C_ct * saturate(Ft / 0.008);
        Ns = max(0.0, Ns * (1.0 - min(k_ct * (Ft / max(surfTot, 1e-15)) * dt, 0.95)));
    }

    // ---- 6. surface bursting / multi-timescale raft decay ----
    if (Ft > 1e-14 && kThick0 > 0.0) {
        float aS = clamp(Ns > 1e-9 ? foamRadiusFrom(Ft+Fr, Ns) : aInjSurf, 1e-4, 4e-3);
        float k_t = kThick0 * pow(max(aS, 1e-5) / aRef, 0.3);
        float dFt = Ft * (1.0 - exp(-k_t * dt));
        Ns *= 1.0 - dFt/(Ft+Fr);
        Ft -= dFt;
        admitFoam(Fr, Ns, raftYield*dFt, 0.5*aS, FrMax, NsMax);
    }
    if (Fr > 1e-14 && kRaft > 0.0) {
        float dFr = Fr * (1.0 - exp(-kRaft * dt));
        Ns *= 1.0 - dFr/(Ft+Fr);
        Fr -= dFr;
    }

    // ---- 7. age, material coordinates, stranding / re-entrainment ----
    age = min(ageMax, age + dt);
    float strandCap = 0.08 * foamMax;
    if (h < foamMinDepth) {
        // Thin/dry sheet: foam can only leave into the bed inventory when stranding is enabled
        // (foamStrand=0 is the causal control and preserves all gas in place). Include the
        // submerged bubble gas column in the transfer: a dry cell cannot suspend bubbles, and
        // the total gas budget (Ft+Fr+Gb+strand*S_STRAND) stays closed.
        if (foamStrand > 0.0) {
            float frac = 1.0 - exp(-max(foamStrand, 0.0) * 1.1 * dt);
            float surf = Ft + Fr + Gb;
            float want = frac * surf;
            float roomU = max(0.0, strandCap - strandNew);
            float addU = min(want / S_STRAND, roomU);
            float dF = addU * S_STRAND;
            if (surf > 1e-15 && dF > 0.0) {
                float sc = max(0.0, 1.0 - dF / surf);
                Ft *= sc; Fr *= sc; Gb *= sc; Nb *= sc; Ns *= sc;
            }
            strandNew += addU;
        }
    } else {
        float frac = 1.0 - exp(-max(foamStrand, 0.0) * 1.6 * dt);
        float want = frac * max(strandNew, 0.0) * S_STRAND;
        if (want > 0.0) {
            float before = Ft + Fr;
            float aR = 0.5*clamp(Ns > 1e-9 ? foamRadiusFrom(before, Ns) : aInjSurf, 1e-4, 4e-3);
            float thick = admitFoam(Ft, Ns, 0.30*want, aR, FtMax, NsMax);
            float raft = admitFoam(Fr, Ns, 0.70*want, aR, FrMax, NsMax);
            if (thick+raft > 0.0) {
                strandNew -= (thick+raft)/S_STRAND;
                float keep = before/(Ft+Fr);
                dx *= keep; dz *= keep;
                age = keep*age + (1.0-keep)*dt;
            }
        }
    }
    float k_strand = kStrandMul * kRaft;
    strandNew *= exp(-max(k_strand, 0.0) * dt);
    strandNew = clamp(safeVal(strandNew), 0.0, strandCap);

    // Add fresh wake bubbles after transport. Limit gas and number together,
    // and retain the old surface population's share of its age/displacement.
    if (wakeGas > 0.0 && h > max(foamMinDepth, 0.02)) {
        float before = Ft + Fr;
        float dFt = admitFoam(Ft, Ns, (1.0-subFrac)*wakeGas, aInjSurf, FtMax, NsMax);
        admitFoam(Gb, Nb, subFrac*wakeGas, aInjSub, GbMax, NsMax);
        if (dFt > 0.0) {
            float keep = before/(Ft+Fr);
            dx *= keep; dz *= keep;
            age = keep*age + (1.0-keep)*dt;
        }
    }

    // ---- 8. clamps / sanitise ----
    Ft = clamp(safeVal(Ft), 0.0, FtMax);
    Fr = clamp(safeVal(Fr), 0.0, FrMax);
    Gb = clamp(safeVal(Gb), 0.0, GbMax);
    if (Gb <= 1e-14) { Gb = 0.0; Nb = 0.0; }
    Nb = clamp(safeVal(Nb), 0.0, NsMax);
    Ns = clamp(safeVal(Ns), 0.0, NsMax);
    age = clamp(safeVal(age), 0.0, ageMax);
    dx = clamp(safeVal(dx), -advMax, advMax);
    dz = clamp(safeVal(dz), -advMax, advMax);

    fc.q = float4(Ft, Fr, Gb, Nb);
    fc.aux = float4(dx, dz, Ns, age);
    // Map new-engine surface bubble gas (Ft/Fr, metres of gas column) to the legacy procedural
    // foam coverage scalar: thick breaker foam ~0.5-1 mm gas column -> visible coverage.
    legacyF = saturate((Ft + Fr) / 0.0035);
}

// Cache the common flux of every face of the 8x8 tile. Each cell solves its +x
// and +z faces, and the first two rows of lanes cover the remaining 16 faces.
// The two-cell cardinal halo covers the entire MUSCL stencil. Each lane loads
// one interior sample and one halo sample, including the original ghost rules.
// The four unused 2x2 corners are never referenced.
groupshared Cell stencil[12][12];
groupshared uint wetTile;
groupshared float4 shFluxX[8][9];
groupshared float4 shFluxZ[9][8];

void advanceSwash(uint3 id, out float4 st, out float4 bd) {
    int NX = int(ub.u[0].x + 0.5);
    int NZ = int(ub.u[0].y + 0.5);
    int i = int(id.x);
    int j = int(id.y);
    // The host grid is a multiple of the workgroup on both axes.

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

    float inflowMean = ub.u[5].z;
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

    int lx = i & 7, lz = j & 7;
    int cx = lx + 2, cz = lz + 2;
    int edge = (lz & 1) + (((lz & 2) != 0) ? 10 : 0);
    int2 halo = lz < 4 ? int2(lx + 2, edge) : int2(edge, lx + 2);

    // Only interior tiles can bypass reconstruction. A wet origin rules
    // out the fast path cheaply. Otherwise check all 64 depths plus the
    // 32 cardinal neighbours that can make any dryFlat test fail. Every
    // lane reaches both barriers regardless of subgroup size.
    int2 origin = int2(i-lx, j-lz);
    bool checkDry = origin.x > 0 && origin.x+8 < NX && origin.y > 0 && origin.y+8 < NZ &&
                    safeVal(stateIn.Load(int3(origin, 0)).x) <= minDepth;
    if (lx == 0 && lz == 0) wetTile = 0;
    GroupMemoryBarrierWithGroupSync();
    if (checkDry) {
        float hHere = safeVal(stateIn.Load(int3(i, j, 0)).x);
        float hEdge = 0;
        if (edge == 1 || edge == 10)
            hEdge = safeVal(stateIn.Load(int3(i+halo.x-cx, j+halo.y-cz, 0)).x);
        if (max(hHere, hEdge) > minDepth) InterlockedOr(wetTile, 1u);
    }
    GroupMemoryBarrierWithGroupSync();
    bool dryTile = checkDry && wetTile == 0;
    if (!dryTile) {
        [loop] for (int pass = 0; pass < 2; ++pass) {
            int2 tile = pass == 0 ? int2(cx, cz) : halo;
            stencil[tile.y][tile.x] = loadCell(i + tile.x - cx, j + tile.y - cz,
                NX, NZ, x0, z0, cell, time, seaLevel, g, minDepth, inflowMean);
        }
    }
    GroupMemoryBarrierWithGroupSync();
    float4 bC = bedIn.Load(int3(i, j, 0));
    float wetC = clamp(safeVal(bC.x), 0.0, 1.0);
    float sedC = clamp(safeVal(bC.y), 0.0, SED_CAP);
    float strandC = max(0.0, safeVal(bC.z));
    float tkeC = clamp(safeVal(bC.w), 0.0, 8.0);

    Cell cM = (Cell)0;
    Cell cL1 = cM, cR1 = cM, cD1 = cM, cU1 = cM;
    bool dryFlat = dryTile;
    if (!dryTile) {
        cM = stencil[cz][cx];
        cL1 = stencil[cz][cx-1];
        cR1 = stencil[cz][cx+1];
        cD1 = stencil[cz-1][cx];
        cU1 = stencil[cz+1][cx];
        float hCheck = max(cM.h, max(max(cL1.h, cR1.h), max(cD1.h, cU1.h)));
        dryFlat = hCheck <= minDepth && i >= 2 && i < NX-2 && j >= 2 && j < NZ-2;
    }
    Slope sCx = {0.0, 0.0, 0.0};
    Slope sCz = sCx;
    FaceBase bx; bx.flux = float4(0.0, 0.0, 0.0, 0.0); bx.hydro = float2(0.0, 0.0);
    FaceBase bz = bx;
    if (!dryFlat) {
        Cell cR2 = stencil[cz][cx+2];
        Cell cU2 = stencil[cz+2][cx];
        sCx = slopeFor(cL1, cM, cR1, minDepth);
        Slope sRx = slopeFor(cM, cR1, cR2, minDepth);
        sCz = slopeFor(cD1, cM, cU1, minDepth);
        Slope sUz = slopeFor(cM, cU1, cU2, minDepth);
        bx = evalFaceBase(cM, sCx, cR1, sRx, maxSpeed, g, false);
        bz = evalFaceBase(cM, sCz, cU1, sUz, maxSpeed, g, true);
    }
    shFluxX[lz][lx+1] = bx.flux;
    shFluxZ[lz+1][lx] = bz.flux;
    // Both leading edges use the same face-aligned HLLC solve. Consume
    // the result below with each cell's own hydrostatic correction.
    if (!dryTile && lz < 2) {
        bool alongZ = lz != 0;
        int2 start = alongZ ? int2(lx+2, 0) : int2(0, lx+2);
        int2 dir = alongZ ? int2(0, 1) : int2(1, 0);
        Cell a = stencil[start.y][start.x];
        Cell b = stencil[start.y+dir.y][start.x+dir.x];
        Cell c = stencil[start.y+2*dir.y][start.x+2*dir.x];
        Cell d = stencil[start.y+3*dir.y][start.x+3*dir.x];
        Slope sb = slopeFor(a, b, c, minDepth);
        Slope sc = slopeFor(b, c, d, minDepth);
        float4 flux = evalFaceBase(b, sb, c, sc, maxSpeed, g, alongZ).flux;
        if (alongZ) shFluxZ[0][lx] = flux;
        else shFluxX[lx][0] = flux;
    }
    GroupMemoryBarrierWithGroupSync();

    if (dryFlat) {
        bool usePopD = fub.f[6].z > 0.5;
        float wetD = clamp(wetC * exp(-(drainage + evaporation) * dt), 0.0, 1.0);
        float sedD = (ub.u[7][3] > 0.5) ? clamp(safeVal(sedC), 0.0, SED_CAP)
                                          : clamp(safeVal(sedC * exp(-dt * 2.0)), 0.0, SED_CAP);
        float strandD;
        if (usePopD) {
            float strandCap = 0.08 * foamMax;
            float kRaftD = max(fub.f[0].y, 0.0);
            float kStrandD = max(fub.f[4].y, 0.0) * kRaftD;
            float S_STRAND = max(fub.f[4].z, 1e-4);
            float ageMaxD = max(fub.f[4].w, 1.0);
            FoamCell fD = loadFoamCell(i, j, NX, NZ);
            float ageD = min(ageMaxD, fD.aux.w + dt);
            strandD = clamp(safeVal(strandC) * exp(-kStrandD * dt), 0.0, strandCap);
            float dFtot = max(fD.q.x, 0.0) + max(fD.q.y, 0.0) + max(fD.q.z, 0.0);
            if (foamStrand > 0.0 && dFtot > 1e-15) {
                float roomU = max(0.0, strandCap - strandD);
                float addU = min(dFtot / S_STRAND, roomU);
                float dF = addU * S_STRAND;
                strandD = clamp(strandD + addU, 0.0, strandCap);
                // anything above the bed capacity stays in the cell (no silent gas loss)
                float sc = saturate(1.0 - dF / max(dFtot, 1e-15));
                fD.q *= sc;
                fD.aux.z *= sc;
            }
            // Preserve residual gas through dry steps: with foamStrand>0 this is only the excess
            // above capacity; with foamStrand=0 it is the full state (causal control / re-wetting).
            foamOut[int2(i, j)] = fD.q;
            foamAuxOut[int2(i, j)] = float4(fD.aux.x, fD.aux.y, fD.aux.z, ageD);
        } else {
            strandD = clamp(safeVal(strandC) * exp(-foamDecay * 0.75 * dt), 0.0, 0.08 * foamMax);
            foamOut[int2(i, j)] = float4(0.0, 0.0, 0.0, 0.0);
            foamAuxOut[int2(i, j)] = float4(0.0, 0.0, 0.0, 0.0);
        }
        float tkeD = clamp(safeVal(tkeC * exp(-max(turbDamp, 0.05) * dt)), 0.0, 8.0);
        st = float4(0.0, 0.0, 0.0, 0.0);
        bd = float4(wetD, sedD, strandD, tkeD);
        return;
    }

    float foamC = cM.foam;
    bool usePop = fub.f[6].z > 0.5;
    FoamCell fC, fL, fR, fD, fU;
    fC.q = float4(0.0, 0.0, 0.0, 0.0); fC.aux = float4(0.0, 0.0, 0.0, 0.0);
    fL = fC; fR = fC; fD = fC; fU = fC;
    if (usePop) {
        fC = loadFoamCell(i, j, NX, NZ);
        fL = loadFoamCell(i - 1, j, NX, NZ);
        fR = loadFoamCell(i + 1, j, NX, NZ);
        fD = loadFoamCell(i, j - 1, NX, NZ);
        fU = loadFoamCell(i, j + 1, NX, NZ);
    }
    // The two sides of a face share the same base flux. Apply the
    // hydrostatic pressure correction for this cell on each side.
    FaceFlux fRx, fLx, fRz, fLz;
    {
        float corrL = 0.5 * g * (bx.hydro.x * bx.hydro.x - bx.hydro.y * bx.hydro.y);
        fRx.fh = bx.flux.x; fRx.fx = bx.flux.y + corrL; fRx.fy = bx.flux.z;
    }
    {
        float4 nbF = shFluxX[lz][lx];
        float etaR = cM.eta - 0.5 * sCx.de;
        float hRf = max(0.0, etaR - cM.z);
        float hRs = max(0.0, etaR - nbF.w);
        float corrR = 0.5 * g * (hRf * hRf - hRs * hRs);
        fLx.fh = nbF.x; fLx.fx = nbF.y + corrR; fLx.fy = nbF.z;
    }
    {
        float corrL = 0.5 * g * (bz.hydro.x * bz.hydro.x - bz.hydro.y * bz.hydro.y);
        fRz.fh = bz.flux.x; fRz.fx = bz.flux.z; fRz.fy = bz.flux.y + corrL;
    }
    // Slopes inside a wall need not match a clamped ghost's slopes.
    // Enforce no mass or tangential transport even during rapid drawdown.
    // Retain the impinging wave pressure normal to each wall.
    bool oceanEdges = ub.u[6].z > 0.5;
    bool openFace = oceanEdges && seaLevel + inflowMean - cM.z > minDepth;
    if (i == 0 && !openFace) { fLx.fh = 0; fLx.fy = 0; }
    if (i == NX - 1 && !openFace) { fRx.fh = 0; fRx.fy = 0; }
    if (j == NZ - 1 && !openFace) { fRz.fh = 0; fRz.fx = 0; }
    // Integrate a parabolic inflow over the part of this face inside
    // the upstream channel. Retain the cell's hydrostatic pressure.
    bool fresh = false;
    if (j == NZ - 1 && ub.u[5].w > 0 && ub.u[5].y > 0) {
        float a = ub.u[5].y;
        float offset = x0 + float(i)*cell - ub.u[5].x;
        float left = max(-a,offset), right = min(a,offset+cell);
        if (right > left) {
            float mid = 0.5*(left+right)/a;
            float span = (right-left)/a;
            float flux = ub.u[5].w * ((right-left)/cell) * max(0.0,1.0-mid*mid-span*span/12.0);
            fRz.fh = -flux;
            fRz.fx = -flux*ub.u[6].x;
            fRz.fy = 0.5*g*cM.h*cM.h-flux*ub.u[6].y;
            fresh = true;
            cU1.foam = 0;
            fU.q = 0;
            fU.aux = 0;
        }
    }
    {
        float4 nbF = shFluxZ[lz][lx];
        float etaR = cM.eta - 0.5 * sCz.de;
        float hRf = max(0.0, etaR - cM.z);
        float hRs = max(0.0, etaR - nbF.w);
        float corrR = 0.5 * g * (hRf * hRf - hRs * hRs);
        fLz.fh = nbF.x; fLz.fx = nbF.z; fLz.fy = nbF.y + corrR;
    }

    if (j == 0 && oceanEdges && !openFace) { fLz.fh = 0; fLz.fx = 0; }
    float invDx = 1.0 / cell;
    float h = cM.h - dt * invDx * ((fRx.fh - fLx.fh) + (fRz.fh - fLz.fh));
    float qx = cM.qx - dt * invDx * ((fRx.fx - fLx.fx) + (fRz.fx - fLz.fx));
    float qy = cM.qy - dt * invDx * ((fRx.fy - fLx.fy) + (fRz.fy - fLz.fy));
    float foam = foamC;
    FoamCell fState = fC;
    // With no gas or bubbles in the five cells, both transport operators
    // preserve the centre labels. Test all stored bits (including counts)
    // so even a trace of gas takes the full path. Local sources still run.
    uint4 gasBits = asuint(fC.q) | asuint(fL.q) | asuint(fR.q) | asuint(fD.q) | asuint(fU.q);
    uint numberBits = asuint(fC.aux.z) | asuint(fL.aux.z) | asuint(fR.aux.z)
                    | asuint(fD.aux.z) | asuint(fU.aux.z);
    bool transportGas = any(gasBits != 0) || numberBits != 0;
    if (usePop && transportGas) {
        fState = advectFoam(fC, fL, fR, fD, fU, fRx.fh, fLx.fh, fRz.fh, fLz.fh,
                            cM.h, cL1.h, cR1.h, cD1.h, cU1.h, dt, invDx, maxSpeed);
    } else if (!usePop) {
        foam = foamC - dt * invDx * (
            (fRx.fh * ((fRx.fh >= 0.0) ? foamC : cR1.foam) - fLx.fh * ((fLx.fh >= 0.0) ? cL1.foam : foamC)) +
            (fRz.fh * ((fRz.fh >= 0.0) ? foamC : cU1.foam) - fLz.fh * ((fLz.fh >= 0.0) ? cD1.foam : foamC)));
    }

    // neighbour sediment values come from bedIn directly
    cL1.sed = clamp(safeVal(bedIn.Load(int3(clamp(i - 1, 0, NX - 1), j, 0)).y), 0.0, SED_CAP);
    cR1.sed = clamp(safeVal(bedIn.Load(int3(clamp(i + 1, 0, NX - 1), j, 0)).y), 0.0, SED_CAP);
    cU1.sed = clamp(safeVal(bedIn.Load(int3(i, clamp(j + 1, 0, NZ - 1), 0)).y), 0.0, SED_CAP);
    cD1.sed = clamp(safeVal(bedIn.Load(int3(i, clamp(j - 1, 0, NZ - 1), 0)).y), 0.0, SED_CAP);
    if (oceanEdges) {
        if (i == 0) cL1.sed = 0;
        if (i == NX - 1) cR1.sed = 0;
        if (j == 0) cD1.sed = 0;
        if (j == NZ - 1) cU1.sed = 0;
    }
    float cCc = (cM.h > minDepth) ? (sedC / max(cM.h, 1e-6)) : 0.0;
    float cL1c = (cL1.h > minDepth) ? (cL1.sed / cL1.h) : 0.0;
    float cR1c = (cR1.h > minDepth) ? (cR1.sed / cR1.h) : 0.0;
    float cU1c = (!fresh && cU1.h > minDepth) ? (cU1.sed / cU1.h) : 0.0;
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
    float h13 = 0.0;
    float wakeGas = 0.0;

    float canonical = ub.u[7][3];
    float manningCell = manning;
    float infiltrationCell = infiltration;
    if (canonical > 0.5) {
        float4 matC = matTex.Load(int3(clamp(i, 0, NX - 1), clamp(j, 0, NZ - 1), 0));
        int mflags = matFlagsFromTex(matC);
        manningCell = manning * clamp(matManningMulFromTex(matC), 0.3, 2.5);
        float infScale = ((mflags & MF_ROCK) != 0) ? 0.12 : (((mflags & MF_GRAVEL) != 0) ? 0.55 : 1.0);
        infiltrationCell = infiltration * infScale;
    }

    if (h > minDepth) {
        h13 = pow(h, 0.3333333333);
        u = qx / h; v = qy / h;
        speed = sqrt(u * u + v * v);

        // ---- semi-implicit Manning bottom friction ----
        float drag = g * manningCell * manningCell * speed / max(h13 * h, 1e-8);
        float fric = 1.0 / (1.0 + dt * drag);
        qx *= fric; qy *= fric;
        if (canonical > 0.5 && usePop && foamGen > 0.0 && fub.f[6].y > 0.0 &&
            manning > 0.0 && h > max(foamMinDepth, 0.02)) {
            float4 rise = float4(cL1.z, cR1.z, cD1.z, cU1.z) - cM.z;
            wakeGas = rockWakeGas(int2(i, j), rise, h, float2(u, v), speed, dt*drag, fric, g, cell, foamGen);
        }

        // Diffuse the post-drag momentum. In a very thin film the
        // pre-drag velocity can reverse the sign of a damped discharge.
        u *= fric; v *= fric;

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
        // Cap the mean face depth at the harmonic mean's upper bound. This
        // prevents deep neighbors from driving unbounded shear in thin films.
        float4 hn = float4(hR, hL, hU, hD);
        float4 hf = min(0.5 * (h + hn), 2.0 * min(h, hn));
        float lapU = (hf.x * (uR2 - u) - hf.y * (u - uL2)
                    + hf.z * (uU2 - u) - hf.w * (u - uD2)) * invDx2;
        float lapV = (hf.x * (vR2 - v) - hf.y * (v - vL2)
                    + hf.z * (vU2 - v) - hf.w * (v - vD2)) * invDx2;
        qx += dt * nuT * lapU;
        qy += dt * nuT * lapV;

        // mild foam diffusion (legacy scalar or population gas/moment fields)
        if (usePop && transportGas) {
            float kdiff = min(max(nuT, 2e-4), 2e-3) * dt * invDx2;
            // zero-gradient (zero-flux) at domain edges and dry neighbours: diffusion must not
            // leak gas into dry/no-data cells where it would be silently discarded.
            FoamCell dL = (i > 0 && hL > minDepth) ? fL : fState;
            FoamCell dR = (i < NX - 1 && hR > minDepth) ? fR : fState;
            FoamCell dD = (j > 0 && hD > minDepth) ? fD : fState;
            FoamCell dU = (j < NZ - 1 && hU > minDepth) ? fU : fState;
            fState = diffuseFoam(fState, dL, dR, dD, dU, kdiff);
        } else if (!usePop) {
            float lapF = (cR1.foam - 2.0 * foamC + cL1.foam + cU1.foam - 2.0 * foamC + cD1.foam) * invDx2;
            foam += dt * min(max(nuT, 2e-4), 2e-3) * lapF;
        }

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
    float beforeSinks = h;
    float wetNew = wetC;
    if (h > minDepth) {
        float infRate = infiltrationCell * saturate(h / INF_HREF);
        float storageRoom = max(0.0, 1.0 - wetNew) * WET_CAP;
        float infDepth = min(min(h, infRate * dt), storageRoom);
        if (infDepth > 0.0) {
            h -= infDepth;
            wetNew = min(1.0, wetNew + infDepth / WET_CAP);
        }
    }
    // Capillary film drainage: after backwash a millimetre-to-centimetre sheet must soak in or
    // drain away within seconds instead of lingering as a permanent thin flood.
    // Match the CPU closed-basin control when all water sinks are disabled.
    bool sinksEnabled = infiltration > 0.0 || drainage > 0.0 || evaporation > 0.0;
    if (sinksEnabled && h > 0.0 && h < 0.05) {
        float filmK = 0.70 * saturate(1.0 - h / 0.05);
        float drain = h * (1.0 - exp(-filmK * dt));
        float room = max(0.0, 1.0 - wetNew) * WET_CAP;
        float sink = min(drain, room);
        h -= drain; // excess beyond bed storage percolates deeper/returns to groundwater
        wetNew = min(1.0, wetNew + sink / WET_CAP);
        if (h < 2e-4) h = 0.0;
    }
    // Infiltrated water takes its share of momentum. Keeping q fixed while
    // reducing h would accelerate the remaining film above the CFL bound.
    if (h < beforeSinks) {
        float retained = h / beforeSinks;
        qx *= retained;
        qy *= retained;
    }
    if (!(wetNew == wetNew)) wetNew = 0.0;
    wetNew = clamp(wetNew * exp(-(drainage + evaporation) * dt), 0.0, 1.0);
    if (!(h > minDepth)) { h = 0.0; qx = 0.0; qy = 0.0; }

    // ---- breaking diagnostics, TKE, Shields sediment ----
    float Fr = 0.0;
    float breakInt = 0.0;
    float foamBrk = 0.0;
    float theta = 0.0;
    float kNew = tkeC;
    if (h > minDepth) {
        Fr = speed / sqrt(g * max(h, 1e-4));
        // bore/breaking indicator: supercritical Froude number and flow convergence (bores)
        float divU = (cR1.u - cL1.u) / (2.0 * cell) + (cU1.v - cD1.v) / (2.0 * cell);
        float conv = max(0.0, -divU);
        // depth-limited breaking: steep free-surface slope in shoaling water (spilling breakers)
        float slX = ((cR1.z + cR1.h) - (cL1.z + cL1.h)) / (2.0 * cell);
        float slZ = ((cU1.z + cU1.h) - (cD1.z + cD1.h)) / (2.0 * cell);
        float slopeEta = sqrt(slX * slX + slZ * slZ);
        float steepBreak = sstep(0.08, 0.30, slopeEta) * (1.0 - sstep(1.8, 3.8, h)) * sstep(0.05, 0.24, h);
        breakInt = saturate(sstep(0.38, 1.00, Fr) * saturate(speed / 0.65) + conv * 0.45 + steepBreak * 0.85);
        // Foam entrainment obeys the same Froude supercritical criterion as the CPU new-engine
        // bubble model: only shallow surf bores aerate, not ordinary deep-water swell convergence.
        foamBrk = saturate(sstep(0.55, 1.10, Fr)) * sstep(0.02, 0.06, h);
        theta = (manningCell * manningCell * speed * speed) /
                max(SPEC_GRAV_MINUS1 * GRAIN_D50 * max(h13, 1e-5), 1e-9);
        float pShear = 3.0 * nuT * strainMag * strainMag;
        float pBreak = 0.05 * breakInt * g * speed;
        float pFric = 0.02 * g * manningCell * manningCell * speed * speed * speed / max(h13, 1e-4);
        kNew = kNew + dt * (pShear + pBreak + pFric - turbDamp * kNew);
    } else {
        kNew = kNew * exp(-max(turbDamp, 0.05) * dt);
    }
    kNew = clamp(safeVal(kNew), 0.0, 8.0);

    // ---- sediment erosion / deposition ----
    // Canonical sediment exchange runs in advanceShore after this update,
    // either inline or in the next dispatch. Keep the original source/sink
    // formula for shore.canonical=0.
    if (canonical > 0.5) {
        sed = clamp(safeVal(sed), 0.0, SED_CAP);
    } else if (h > minDepth) {
        float erodeRate = sedimentErode * saturate((theta - shieldsCrit) / shieldsCrit) * 0.05
                        * saturate(h / 0.05);
        float depRate = sedimentDeposit * settling * (sed / max(h, 0.02));
        sed += dt * (erodeRate - depRate);
        sed = clamp(safeVal(sed), 0.0, SED_CAP);
    } else {
        sed = sed * exp(-dt * 2.0);
        sed = clamp(safeVal(sed), 0.0, SED_CAP);
    }

    // ---- foam: population closure (default) or legacy scalar closure (A/B) ----
    float strandNew = strandC;
    if (usePop) {
        // A vent adds actual gas volume and number, once, before rise
        // and dissolution. Dry cells cannot hold a submerged population.
        if (ub.u[11].w>1.5 && h>minDepth) {
            uint start=uint(bodyImpulses[(id.y >> 3)*uint(NX >> 3)+(id.x >> 3)]);
            if (start!=0) {
                uint offset=start+128+2*((id.y & 7)*8+(id.x & 7));
                float gas=bodyImpulses[offset];
                if (gas>0) {
                    float bubbles=bodyImpulses[offset+1];
                    float retained=saturate((fub.f[5].z-fState.q.z)/gas);
                    if (bubbles>0) retained=min(retained,saturate((fub.f[5].w-fState.q.w)/bubbles));
                    fState.q.zw+=float2(gas,bubbles)*retained;
                }
            }
        }
        float legacyF = 0.0;
        evolveFoam(fState, h, speed, foamBrk, breakInt, kNew, dt, foamGen, windSpeed, foamStrand, foamMinDepth,
                   foamMax, wakeGas, strandNew, legacyF);
        foam = legacyF;
        foamOut[int2(i, j)] = fState.q;
        foamAuxOut[int2(i, j)] = fState.aux;
    } else {
        if (h < foamMinDepth) {
            float frac = 1.0 - exp(-foamStrand * 1.1 * dt);
            float df = min(clamp(foam, 0.0, foamMax), max(0.0, 0.08 * foamMax - strandNew)) * frac;
            foam -= df;
            strandNew = min(0.08 * foamMax, strandNew + df);
        } else {
            float frac = 1.0 - exp(-foamStrand * 1.6 * dt);
            float de = strandNew * frac;
            strandNew -= de;
            foam += de;
            float gen = foamGen * (1.20 * breakInt * saturate(speed / 1.2) + 0.010 * sqrt(max(kNew - 0.02, 0.0)));
            foam += dt * gen;
        }
        foam = clamp(safeVal(foam), 0.0, foamMax);
        foam *= exp(-foamDecay * dt);
        strandNew = clamp(safeVal(strandNew) * exp(-foamDecay * 0.75 * dt), 0.0, 0.08 * foamMax);
        foamOut[int2(i, j)] = float4(0.0, 0.0, 0.0, 0.0);
        foamAuxOut[int2(i, j)] = float4(0.0, 0.0, 0.0, 0.0);
    }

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
                float rsr = (rs - 1.15) / 0.32;
                float bump = exp(-rs * rs * 2.2) - 0.32 * exp(-rsr * rsr);
                // Pressure changes momentum. Continuity redistributes the water.
                float cwave = sqrt(g * max(h, 1e-3));
                qx += radDir.x * footImpulse * 0.020 * bump * cwave;
                qy += radDir.y * footImpulse * 0.020 * bump * cwave;
            }
        }
    }

    // One directory load shared by the wave, only on the first substep
    // with reactions. Inactive tiles skip the impulse field entirely.
    if (ub.u[11].w > 0.0 && h > minDepth) {
        uint start = uint(bodyImpulses[(id.y >> 3) * uint(NX >> 3) + (id.x >> 3)]);
        if (start != 0) {
            uint slot = start + 2 * ((id.y & 7) * 8 + (id.x & 7));
            float2 q = float2(qx,qy)+float2(bodyImpulses[slot],bodyImpulses[slot+1]);
            q *= min(1.0, h*maxSpeed/max(length(q),1e-10));
            qx = q.x;
            qy = q.y;
        }
    }

    // final sanitisation and write
    h = (h == h && abs(h) < 1e6) ? max(h, 0.0) : 0.0;
    qx = (qx == qx && abs(qx) < 1e9) ? qx : 0.0;
    qy = (qy == qy && abs(qy) < 1e9) ? qy : 0.0;
    if (h <= 0.0) { h = 0.0; qx = 0.0; qy = 0.0; }

    st = float4(h, qx, qy, foam);
    bd = float4(wetNew, sed, strandNew, kNew);
}

bool validSwashStep() {
    return ub.u[1].w > 0.0 && ub.u[1].z > 0.0 && ub.u[2].z > 0.0;
}

[shader("compute")]
[numthreads(8, 8, 1)]
void swash_step_main(uint3 id : SV_DispatchThreadID) {
    if (!validSwashStep()) return;
    float4 st, bd;
    advanceSwash(id, st, bd);
    stateOut[int2(id.xy)] = st;
    bedOut[int2(id.xy)] = bd;
}

// The shore step reads only the local swash result and immutable maps.
// Keep both conserved fields in registers until Exner exchange and runoff
// are complete. All lanes, including dry returns from advanceSwash, must
// participate in the final wave-signal reduction.
#define TIDELINE_FUSED
#include "coast_gpu_shore.slang"
#undef TIDELINE_FUSED

[shader("compute")]
[numthreads(8, 8, 1)]
void swash_shore_main(uint3 id : SV_DispatchThreadID) {
    if (!validSwashStep()) return;
    float4 st, bd;
    advanceSwash(id, st, bd);
    advanceShore(int2(id.xy), st, bd);
    stateOut[int2(id.xy)] = st;
    bedOut[int2(id.xy)] = bd;
}
