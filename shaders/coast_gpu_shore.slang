// Canonical shore state update pass (w2): reads solver state/bed + material/texture maps and
// writes the single-source RGBA32F shoreTex plus conservative Exner sediment exchange:
//   shore.r = canonical wetness [0..1]
//   shore.g = morphodynamic bed delta dz [m] (Exner, finite mobile inventory)
//   shore.b = compaction [0..1] (footprint + swash consolidation)
//   shore.a = armouring [0..1] (lag / Bagnold saltation sorting, reduces erodibility)
// Updates bed.g = suspended sediment after local exchange so mass is conserved:
//   d(sed)/dt + d(rho_bulk * dz)/dt = 0 within each cell (plus advective flux in solver).
#ifndef TIDELINE_FUSED
#include "surface.slang"
#endif

struct ShoreUB {
    float4 u[8];
};

#ifdef TIDELINE_FUSED
// The combined entry point already binds elevation, material, footprints
// and the previous shore through set 0. Set 1 is the normal shore layout.
[[vk::binding(0, 1)]] ConstantBuffer<ShoreUB> shoreUB;
[[vk::binding(7, 1)]] RWTexture2D<float4> shoreOut;
[[vk::binding(8, 1)]] Texture2D<float4> catchmentTex;
[[vk::binding(9, 1)]] RWStructuredBuffer<float> tileSignals;
#else
[[vk::binding(0, 0)]] ConstantBuffer<ShoreUB> shoreUB;
[[vk::binding(1, 0)]] RWTexture2D<float4> stateRW;   // swash state after solver substep
[[vk::binding(2, 0)]] RWTexture2D<float4> bedRW;     // bed after solver substep; .g updated in place
[[vk::binding(3, 0)]] Texture2D<float> elevTex;      // base terrain + rock obstacle top (R32F)
[[vk::binding(4, 0)]] Texture2D<float4> matTex;      // static material map (RGBA8)
[[vk::binding(5, 0)]] Texture2D<float4> footprintTex;// player deformation (2048^2 RGBA8, world -80..80 / -24..136)
[[vk::binding(6, 0)]] Texture2D<float4> shoreTexIn;  // previous canonical shoreTex parity
[[vk::binding(7, 0)]] RWTexture2D<float4> shoreOut;  // next canonical shoreTex parity

[[vk::binding(8, 0)]] Texture2D<float4> catchmentTex; // snow, surface film, salt crust, delivered runoff
[[vk::binding(9, 0)]] RWStructuredBuffer<float> tileSignals;
#endif
groupshared uint peakSignal;

static const float SH_SPEC_GRAV_MINUS1 = 1.65;
static const float SH_SED_CAP = 0.20;

float4 footprintSample(float2 xz) {
    float2 uv = (xz - float2(-80.0, -24.0)) / 160.0;
    if (uv.x <= 0.0 || uv.x >= 1.0 || uv.y <= 0.0 || uv.y >= 1.0) return float4(0.0, 0.0, 0.0, 0.0);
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
    return lerp(lerp(v00, v10, t.x), lerp(v01, v11, t.x), t.y);
}

void advanceShore(int2 ip, inout float4 st, inout float4 bd) {
    int NX = int(shoreUB.u[0].x + 0.5);
    int i = ip.x, j = ip.y;
    // Every lane reaches the wave-signal reduction, including dry tiles.

    float x0 = shoreUB.u[1].x, z0 = shoreUB.u[1].y;
    float cell = shoreUB.u[1].z, dt = shoreUB.u[1].w;
    float seaLevel = shoreUB.u[2].y;
    float friction = max(shoreUB.u[2].w, 0.0);
    float capillary = max(shoreUB.u[3].x, 1e-4);
    float erodeRate = max(shoreUB.u[3].y, 0.0);
    float depositScale = max(shoreUB.u[3].z, 0.0);
    float rhoBulk = max(shoreUB.u[3].w, 1.0);
    float mobileDepth = max(shoreUB.u[4].x, 0.0);
    float armourRate = max(shoreUB.u[4].y, 0.0);
    float compactRate = max(shoreUB.u[4].z, 0.0);
    float maxDz = max(shoreUB.u[4].w, 0.0);
    float windSpeed = max(shoreUB.u[5].x, 0.0);
    float windDrag = max(shoreUB.u[5].z, 0.0);
    float shieldsCrit = max(shoreUB.u[6].z, 1e-4);
    float settling = max(shoreUB.u[6].w, 0.0);

    float elev = elevTex.Load(int3(i, j, 0));
    float4 mat = matTex.Load(int3(i, j, 0));
    float4 shPrev = shoreTexIn.Load(int3(i, j, 0));

    float x = x0 + ((float)i + 0.5) * cell;
    float z = z0 + ((float)j + 0.5) * cell;
    float4 fp = 0.0;
    if (shoreUB.u[5].w > 0.5) fp = footprintSample(float2(x, z));
    float footDep = -0.026 * fp.r + 0.007 * fp.a;

    float h = max(0.0, shorelineSafe(st.x));
    float qx = shorelineSafe(st.y);
    float qy = shorelineSafe(st.z);
    float wetSolver = clamp(shorelineSafe(bd.x), 0.0, 1.0);
    float sed = clamp(shorelineSafe(bd.y), 0.0, SH_SED_CAP);
    float tke = clamp(shorelineSafe(bd.a), 0.0, 8.0);
    float wetPrev = clamp(shorelineSafe(shPrev.x), 0.0, 1.0);
    float dryTau = max(shoreUB.u[7].x, 1e-3);
    float dz = clamp(shorelineSafe(shPrev.y), -maxDz, maxDz);
    float comp = clamp(shorelineSafe(shPrev.b), 0.0, 1.0);
    float armour = clamp(shorelineSafe(shPrev.a), 0.0, 1.0);

    int flags = matFlagsFromTex(mat);
    bool rock = (flags & MF_ROCK) != 0;
    bool erodible = (flags & MF_ERODIBLE) != 0 && !rock;
    bool gravel = (flags & MF_GRAVEL) != 0;
    float d50 = matD50FromTex(mat);
    float manning = max(friction * matManningMulFromTex(mat), 1e-5);

    float minDepth = 1e-4;

    // ---------------- conservative Exner sediment exchange + dz evolution ----------------
    float dzNew = dz;
    float sedNew = sed;
    float eroDepth = 0.0;
    float eroMass = 0.0;
    float depMass = 0.0;

    if (h > minDepth) {
        // Bed shear from depth-averaged Manning friction plus breaking-wave TKE. The reference
        // depth floor avoids the 1/h singularity in thin films; effective velocity and Shields
        // excess are bounded so erodibility stays CFL-safe in the swash run-up tongue.
        float hEff = max(h, 0.02);
        float speed = min(sqrt(qx * qx + qy * qy) / max(h, 1e-4), 4.0);
        float uEff2 = min(speed * speed + 1.2 * tke, 16.0);
        float h13 = pow(hEff, 0.3333333333);
        float theta = (manning * manning * uEff2) /
                      max(SH_SPEC_GRAV_MINUS1 * d50 * max(h13, 1e-5), 1e-9);
        theta = min(theta, 8.0);
        float initMob = erodible ? (gravel ? mobileDepth * 0.22 : mobileDepth) : 0.0;
        float invDepth = max(0.0, initMob + dz);
        if (erodible && invDepth > 0.0) {
            float excess = saturate((theta - shieldsCrit) / shieldsCrit);
            float mobil = excess * (1.0 + 0.25 * excess);
            float er = erodeRate * mobil * (1.0 - 0.75 * armour) * (gravel ? 0.55 : 1.0);
            eroDepth = min(er * dt, invDepth);
            eroMass = eroDepth * rhoBulk;
            float room = max(0.0, SH_SED_CAP - sed);
            if (eroMass > room) { eroMass = room; eroDepth = eroMass / rhoBulk; }
        }
        // settling deposition (mass flux = ws * C = ws * sed / h, limited by available suspension)
        float depRateMass = settling * (sed / max(h, 0.02)) * depositScale * saturate(h / (h + 0.01));
        depMass = min(sed + eroMass, depRateMass * dt);
        float s = sed + eroMass - depMass;
        if (s > SH_SED_CAP) {
            float excessSed = s - SH_SED_CAP;
            s = SH_SED_CAP;
            eroMass = max(0.0, eroMass - excessSed);
            eroDepth = eroMass / rhoBulk;
        }
        sedNew = clamp(s, 0.0, SH_SED_CAP);
        float dzRaw = dz - eroDepth + depMass / rhoBulk;
        float dzClamped = clamp(dzRaw, -maxDz, maxDz);
        // If the safety clamp truncates the bed change, move the difference back into suspension
        // so rho_bulk*dz + sed stays conserved within a cell.
        float massDelta = (dzRaw - dzClamped) * rhoBulk;
        sedNew = clamp(sedNew + massDelta, 0.0, SH_SED_CAP);
        if (massDelta < 0.0) eroDepth = max(0.0, eroDepth + massDelta / rhoBulk);
        if (massDelta > 0.0) depMass = max(0.0, depMass - massDelta);
        dzNew = dzClamped;
    } else {
        // dry cells: suspended sediment settles out quickly and feeds the bed (mass conserving)
        float frac = 1.0 - exp(-max(2.0 * depositScale, 0.1) * dt);
        depMass = min(sed, sed * frac);
        sedNew = clamp(sed - depMass, 0.0, SH_SED_CAP);
        float dzRaw = dz + depMass / rhoBulk;
        float dzClamped = clamp(dzRaw, -maxDz, maxDz);
        float massDelta = (dzRaw - dzClamped) * rhoBulk;
        sedNew = clamp(sedNew + massDelta, 0.0, SH_SED_CAP);
        if (massDelta > 0.0) depMass = max(0.0, depMass - massDelta);
        dzNew = dzClamped;
    }

    // ---------------- armouring: erosion lag sorting + Bagnold saltation with moisture threshold ----------------
    float armourNew = armour;
    if (gravel) armourNew = max(armourNew, 0.35);
    if (erodible) {
        if (eroDepth > 0.0 && dt > 0.0) {
            float rateNorm = saturate((eroDepth / dt) / max(erodeRate, 1e-6));
            armourNew = min(1.0, armourNew + dt * armourRate * 1.5 * rateNorm * (1.0 - armourNew));
        }
        float wetNow = max(wetPrev, h > minDepth ? 1.0 : 0.0);
        if (h <= minDepth && wetNow < 0.18 && windSpeed > 0.05) {
            // Bagnold saltation: u* = sqrt(Cd)*U10; threshold ~0.18 m/s for dry medium sand and
            // grows with grain size and moisture (default breeze stays below threshold).
            float uStar = sqrt(max(windDrag, 1e-6)) * windSpeed;
            float uStarThr = 0.18 * sqrt(max(d50, 5e-5) / 2.5e-4) * sqrt(1.0 + 1.5 * wetNow);
            if (uStar > uStarThr) {
                float windDrive = (uStar / max(uStarThr, 1e-3) - 1.0) * saturate(1.0 - wetNow / 0.18);
                armourNew = min(1.0, armourNew + dt * armourRate * 0.6 * windDrive * (1.0 - armourNew));
            }
        }
        if (depMass > 0.0 && dt > 0.0) {
            float depRate = saturate((depMass / rhoBulk / dt) / max(erodeRate, 1e-6));
            armourNew = max(0.0, armourNew - dt * armourRate * 0.5 * depRate * (0.25 + armourNew));
        }
    }
    armourNew = clamp(armourNew, 0.0, 1.0);

    // ---------------- compaction: footprints + swash loading consolidation ----------------
    float compNew = comp * exp(-dt * 1e-4);
    compNew = max(compNew, clamp(fp.g, 0.0, 1.0) * 0.85);
    if (h > minDepth) compNew = saturate(compNew + dt * compactRate * 0.15 * saturate(h / 0.4) * (1.0 - compNew));
    compNew = clamp(compNew, 0.0, 1.0);

    // ---------------- canonical wetness (single source for all render materials) ----------------
    float wet = wetSolver;
    if (h > 0.0005) wet = max(wet, 0.98);
    // Liquid rain and drying share the CPU solver's exact film update. Keep
    // the original dry-weather calculation for deterministic regression runs.
    float film = shoreUB.u[7].z > 0.0 ? wetPrev * shoreUB.u[7].y + shoreUB.u[7].z : wetPrev * exp(-dt / dryTau);
    wet = max(wet, film);
    float zbNew = elev + dzNew + footDep;
    float capWet = canonicalCapillaryWetness(zbNew, seaLevel, capillary);
    wet = max(wet, capWet);
    wet = max(wet, clamp(fp.b, 0.0, 1.0) * 0.85);
    wet = clamp(wet, 0.0, 1.0);

    // Only the last substep can consume a 10 Hz catchment delivery.
    // Fresh water adds depth and zero horizontal momentum.
    if (shoreUB.u[7].w > 0.5) {
        float depth = catchmentTex.Load(int3(ip/8,0)).w;
        if (depth>0.0) st.x += depth;
    }
    shoreOut[ip] = float4(wet, dzNew, compNew, armourNew);
    bd.g = sedNew;

    // Last substep only. Reduce the positive characteristic speed over
    // every cell including shore fronts. The next frame consumes 40 KiB
    // after its normal fence, without downloading any full-resolution grid.
    if (shoreUB.u[0].w > 0.5) {
        bool leader = ((i | j) & 7) == 0;
        if (leader) peakSignal = 0;
        GroupMemoryBarrierWithGroupSync();
        float depth = max(st.x, 0.0);
        float signal = sqrt(depth * max(shoreUB.u[2].z, 0.0));
        if (depth > 0.0) signal += length(st.yz) / max(depth, 1e-6);
        InterlockedMax(peakSignal, asuint(isfinite(signal) ? signal : 1e30));
        GroupMemoryBarrierWithGroupSync();
        if (leader) tileSignals[(j >> 3) * (NX >> 3) + (i >> 3)] = asfloat(peakSignal);
    }
}

#ifndef TIDELINE_FUSED
[shader("compute")]
[numthreads(8, 8, 1)]
void shore_step_main(uint3 id : SV_DispatchThreadID) {
    int2 ip = int2(id.xy);
    float4 st = stateRW[ip], bd = bedRW[ip];
    float oldH = st.x, oldSed = bd.g;
    advanceShore(ip, st, bd);
    // Only catchment discharge and sediment exchange can modify these
    // planes. Preserve signed zero when comparing the stored bits.
    if (asuint(st.x) != asuint(oldH)) stateRW[ip] = st;
    if (asuint(bd.g) != asuint(oldSed)) bedRW[ip] = bd;
}
#endif
