// Verification suite for the 3D incompressible Navier-Stokes solver (src/physics/engine/hydro3d.*).
// Tests: divergence-free projection (PCG + SOR), plane Poiseuille (analytic), plane Couette
// (moving-wall analytic), 2D Taylor-Green vortex decay (analytic), 3D Taylor-Green vortex,
// Coriolis inertial oscillation (analytic), scalar advection mass/boundedness conservation,
// temperature diffusion conservation, Boussinesq buoyancy convection, wind drag / surface stress,
// Smagorinsky closure vs analytic strain, CFL substepping / truncation, lid-driven cavity
// (Ghia et al. 1982, Re=100 primary vortex centre).
//
// Compile:
//   zig c++ -c -std=c++20 -O2 -I src src/physics/engine/hydro3d.cpp -o build/hydro3d.o
//   zig c++ -c -std=c++20 -O2 -I src tools/physics/hydro3d_test.cpp -o build/hydro3d_test.o
//   zig c++ -O2 build/hydro3d_test.o build/hydro3d.o -o build/hydro3d_test.exe
// (separate compile steps keep Zig's LLVM frontend memory bounded)
#include "physics/engine/hydro3d.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>

using namespace tl::phys;
static constexpr double PI = 3.14159265358979323846;

static int fails = 0;
static void ck(bool ok, const char* name, const char* detail) {
    printf("[%s] %s | %s\n", ok ? "PASS" : "FAIL", name, detail);
    if (!ok) ++fails;
}

static double nowSec() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}

// ============================================================================================
// 1. Divergence-free projection on a staggered MAC grid (PCG and SOR).
// ============================================================================================
static void testProjection() {
    printf("\n== Projection / Poisson ==\n");
    const double k = 2.0 * PI;
    // Periodic box: smooth divergence-full trig field.
    {
        HydroConfig cfg;
        cfg.nx = cfg.ny = cfg.nz = 16;
        cfg.dx = cfg.dy = cfg.dz = 1.0 / 16.0;
        cfg.nu = 1e-3;
        cfg.poissonTol = 1e-10;
        cfg.poissonMaxIter = 600;
        for (int a = 0; a < 3; ++a) cfg.bcMin[a] = cfg.bcMax[a] = HydroBC::Periodic;
        Hydro3D f(cfg);
        for (int kk = 0; kk < 16; ++kk)
            for (int j = 0; j < 16; ++j)
                for (int i = 0; i <= 16; ++i) {
                    double x = i * cfg.dx, y = (j + 0.5) * cfg.dy, z = (kk + 0.5) * cfg.dz;
                    f.U(i, j, kk) = 0.5 * std::sin(k * x) * std::cos(k * y) + 0.2 * std::cos(k * z);
                }
        for (int kk = 0; kk < 16; ++kk)
            for (int j = 0; j <= 16; ++j)
                for (int i = 0; i < 16; ++i) {
                    double x = (i + 0.5) * cfg.dx, y = j * cfg.dy, z = (kk + 0.5) * cfg.dz;
                    f.V(i, j, kk) = -0.5 * std::cos(k * x) * std::sin(k * y) + 0.3 * std::sin(k * z);
                }
        for (int kk = 0; kk <= 16; ++kk)
            for (int j = 0; j < 16; ++j)
                for (int i = 0; i < 16; ++i) {
                    double x = (i + 0.5) * cfg.dx, y = (j + 0.5) * cfg.dy, z = kk * cfg.dz;
                    f.W(i, j, kk) = 0.4 * std::sin(k * x + 0.7) * std::cos(k * y) * std::cos(k * z) + 0.1;
                }
        f.applyBoundary();
        double div0max = f.maxDivergence();
        double div0l2 = f.l2Divergence();
        double t0 = nowSec();
        f.project(1.0);
        double dtms = (nowSec() - t0) * 1e3;
        double div1max = f.maxDivergence();
        double div1l2 = f.l2Divergence();
        char buf[512];
        snprintf(buf, sizeof buf,
                 "16^3 periodic: |div|_max %.3e -> %.3e, |div|_rms %.3e -> %.3e, PCG iters=%d relres=%.2e (%.1f ms)",
                 div0max, div1max, div0l2, div1l2, f.lastPoissonIters, f.lastPoissonResidual, dtms);
        ck(div1max < 1e-8 && div1l2 < 1e-9, "projection_periodic_pcg", buf);
    }
    // Closed no-slip box: singular Poisson (compatible RHS), Neumann walls.
    {
        HydroConfig cfg;
        cfg.nx = cfg.ny = cfg.nz = 12;
        cfg.dx = cfg.dy = cfg.dz = 0.1;
        cfg.poissonTol = 1e-10;
        cfg.poissonMaxIter = 800;
        Hydro3D f(cfg);
        for (int kk = 0; kk < 12; ++kk)
            for (int j = 0; j < 12; ++j)
                for (int i = 0; i <= 12; ++i)
                    f.U(i, j, kk) = std::sin(PI * i / 12.0) * std::cos(PI * (j + 0.5) / 12.0) * 1.5 +
                                    0.5 * std::sin(2.0 * PI * (kk + 0.5) / 12.0);
        for (int kk = 0; kk < 12; ++kk)
            for (int j = 0; j <= 12; ++j)
                for (int i = 0; i < 12; ++i)
                    f.V(i, j, kk) = std::sin(PI * j / 12.0) * (0.4 + 0.6 * std::cos(PI * (i + 0.5) / 12.0));
        for (int kk = 0; kk <= 12; ++kk)
            for (int j = 0; j < 12; ++j)
                for (int i = 0; i < 12; ++i)
                    f.W(i, j, kk) = std::sin(PI * kk / 12.0) * std::cos(PI * (i + 0.5) / 12.0) *
                                        std::sin(PI * (j + 0.5) / 12.0) * 1.2;
        f.applyBoundary();
        double div0 = f.maxDivergence();
        f.project(1.0);
        double div1 = f.maxDivergence();
        double divl2 = f.l2Divergence();
        char buf[400];
        snprintf(buf, sizeof buf, "12^3 closed no-slip: |div|_max %.3e -> %.3e (rms %.3e), iters=%d relres=%.2e",
                 div0, div1, divl2, f.lastPoissonIters, f.lastPoissonResidual);
        ck(div1 < 1e-8, "projection_closed_pcg", buf);
    }
    // SOR solver on periodic box.
    {
        HydroConfig cfg;
        cfg.nx = cfg.ny = cfg.nz = 12;
        cfg.dx = cfg.dy = cfg.dz = 1.0 / 12.0;
        cfg.poisson = HydroPoisson::SOR;
        cfg.poissonTol = 1e-8;
        cfg.poissonMaxIter = 3000;
        cfg.sorOmega = 1.85;
        for (int a = 0; a < 3; ++a) cfg.bcMin[a] = cfg.bcMax[a] = HydroBC::Periodic;
        Hydro3D f(cfg);
        for (int kk = 0; kk < 12; ++kk)
            for (int j = 0; j < 12; ++j)
                for (int i = 0; i <= 12; ++i)
                    f.U(i, j, kk) = std::sin(k * i * cfg.dx) * std::cos(k * (j + 0.5) * cfg.dy) +
                                    0.15 * std::cos(k * (kk + 0.5) * cfg.dz);
        for (int kk = 0; kk < 12; ++kk)
            for (int j = 0; j <= 12; ++j)
                for (int i = 0; i < 12; ++i)
                    f.V(i, j, kk) = -std::cos(k * (i + 0.5) * cfg.dx) * std::sin(k * j * cfg.dy) +
                                    0.2 * std::sin(k * (kk + 0.5) * cfg.dz);
        for (int kk = 0; kk <= 12; ++kk)
            for (int j = 0; j < 12; ++j)
                for (int i = 0; i < 12; ++i)
                    f.W(i, j, kk) = 0.3 * std::cos(k * (i + 0.5) * cfg.dx) *
                                    std::sin(k * (j + 0.5) * cfg.dy) * std::cos(k * kk * cfg.dz);
        f.applyBoundary();
        double div0 = f.maxDivergence();
        f.project(1.0);
        double div1 = f.maxDivergence();
        char buf[350];
        snprintf(buf, sizeof buf, "12^3 periodic SOR omega=1.85: |div|_max %.3e -> %.3e, iters=%d, relres=%.2e",
                 div0, div1, f.lastPoissonIters, f.lastPoissonResidual);
        ck(div1 < 1e-5, "projection_periodic_sor", buf);
    }
    // Open boundaries (x open, y/z periodic): pressure Dirichlet p=0 on the open faces.
    {
        HydroConfig cfg;
        cfg.nx = 12;
        cfg.ny = cfg.nz = 8;
        cfg.dx = cfg.dy = cfg.dz = 0.1;
        cfg.poissonTol = 1e-10;
        cfg.poissonMaxIter = 800;
        cfg.bcMin[0] = cfg.bcMax[0] = HydroBC::Open;
        cfg.bcMin[1] = cfg.bcMax[1] = HydroBC::Periodic;
        cfg.bcMin[2] = cfg.bcMax[2] = HydroBC::Periodic;
        Hydro3D f(cfg);
        for (int kk = 0; kk < 8; ++kk)
            for (int j = 0; j < 8; ++j)
                for (int i = 0; i <= 12; ++i)
                    f.U(i, j, kk) = 0.6 * std::sin(2.0 * PI * i / 12.0) + 0.4;
        for (int kk = 0; kk < 8; ++kk)
            for (int j = 0; j <= 8; ++j)
                for (int i = 0; i < 12; ++i)
                    f.V(i, j, kk) = 0.5 * std::sin(2.0 * PI * (j + 0.5) / 8.0) * std::cos(2.0 * PI * (i + 0.5) / 12.0) +
                                    0.25;
        for (int kk = 0; kk <= 8; ++kk)
            for (int j = 0; j < 8; ++j)
                for (int i = 0; i < 12; ++i)
                    f.W(i, j, kk) = 0.3 * std::sin(2.0 * PI * kk / 8.0) * std::cos(2.0 * PI * (i + 0.5) / 12.0);
        f.applyBoundary();
        double div0 = f.maxDivergence();
        f.project(1.0);
        double div1 = f.maxDivergence();
        char buf[400];
        snprintf(buf, sizeof buf, "12x8x8 open-x (p=0 Dirichlet): |div|_max %.3e -> %.3e, iters=%d relres=%.2e",
                 div0, div1, f.lastPoissonIters, f.lastPoissonResidual);
        ck(div1 < 1e-8, "projection_open_boundary", buf);
    }
}

// ============================================================================================
// 2. Plane Poiseuille channel flow (exact analytic steady solution).
//    Periodic x,z; no-slip walls at y=0,H; constant body acceleration G along x.
//    Analytic: u(y) = G/(2 nu) y (H - y), u_max = G H^2 / (8 nu), Q = G H^3 / (12 nu).
// ============================================================================================
static void testPoiseuille() {
    printf("\n== Poiseuille channel flow (analytic) ==\n");
    HydroConfig cfg;
    cfg.nx = 8;
    cfg.ny = 32;
    cfg.nz = 4;
    cfg.dx = 0.125; // Lx = 1
    cfg.dy = 1.0 / 32.0;
    cfg.dz = 0.125;
    cfg.nu = 0.1;
    cfg.bodyAccel[0] = 1.0;
    cfg.enableBuoyancy = false;
    cfg.bcMin[0] = cfg.bcMax[0] = HydroBC::Periodic;
    cfg.bcMin[2] = cfg.bcMax[2] = HydroBC::Periodic;
    cfg.bcMin[1] = cfg.bcMax[1] = HydroBC::SolidNoSlip;
    cfg.cflMax = 0.5;
    cfg.poissonTol = 1e-10;
    Hydro3D f(cfg);
    f.applyBoundary();
    double T = 12.0;
    double t0 = nowSec();
    while (f.time < T - 1e-12) f.step(0.05);
    double secs = nowSec() - t0;
    const double G = 1.0, nu = 0.1, H = 1.0;
    const double umaxA = G * H * H / (8.0 * nu);
    const double QA = G * H * H * H / (12.0 * nu);
    double maxErr = 0.0, maxV = 0.0, maxW = 0.0, minU = 1e9;
    for (int kk = 0; kk < cfg.nz; ++kk)
        for (int j = 0; j < cfg.ny; ++j) {
            double y = (j + 0.5) * cfg.dy;
            double ua = G / (2.0 * nu) * y * (H - y);
            double un = f.U(4, j, kk);
            maxErr = std::max(maxErr, std::fabs(un - ua));
            minU = std::min(minU, un);
            maxV = std::max(maxV, std::fabs(f.V(4, j, kk)));
            maxW = std::max(maxW, std::fabs(f.W(4, j, kk)));
        }
    double flux = 0.0;
    for (int j = 0; j < cfg.ny; ++j) flux += f.U(4, j, 0) * cfg.dy;
    double div = f.maxDivergence();
    char buf[560];
    snprintf(buf, sizeof buf,
             "ny=32 t=12s: u_mid %.6f (analytic %.6f); max|u-u_a| %.3e (%.4f%% of u_max); "
             "flux %.6f vs %.6f (%.4f%%); max|v|=%.1e max|w|=%.1e div=%.1e",
             f.U(4, 16, 0), G / (2.0 * nu) * (16.5 * cfg.dy) * (H - 16.5 * cfg.dy), maxErr,
             100.0 * maxErr / umaxA, flux, QA, 100.0 * std::fabs(flux - QA) / QA, maxV, maxW, div);
    ck(maxErr < 2e-4 && flux > 0.999 * QA && flux < 1.001 * QA && div < 1e-8 && minU > 0.0,
       "poiseuille_profile", buf);
    printf("       (240 steps in %.2f s, substeps/step last=%d, maxCfl=%.3f)\n", secs, f.lastSubsteps, f.lastMaxCfl);
    double symErr = 0.0;
    for (int j = 0; j < cfg.ny / 2; ++j)
        symErr = std::max(symErr, std::fabs(f.U(4, j, 0) - f.U(4, cfg.ny - 1 - j, 0)));
    snprintf(buf, sizeof buf, "centre symmetry max|u(y)-u(H-y)|=%.3e", symErr);
    ck(symErr < 1e-8, "poiseuille_symmetry", buf);
}

// ============================================================================================
// 3. Plane Couette flow (moving top wall): analytic linear profile u(y) = Uw * y/H.
// ============================================================================================
static void testCouette() {
    printf("\n== Couette flow (moving-wall no-slip, analytic) ==\n");
    HydroConfig cfg;
    cfg.nx = 4;
    cfg.ny = 16;
    cfg.nz = 2;
    cfg.dx = 0.25;
    cfg.dy = 1.0 / 16.0;
    cfg.dz = 0.25;
    cfg.nu = 0.5;
    cfg.enableBuoyancy = false;
    cfg.bcMin[0] = cfg.bcMax[0] = HydroBC::Periodic;
    cfg.bcMin[2] = cfg.bcMax[2] = HydroBC::Periodic;
    cfg.bcMin[1] = cfg.bcMax[1] = HydroBC::SolidNoSlip;
    cfg.wallVel[3][0] = 1.0; // top wall moves at u = 1
    Hydro3D f(cfg);
    f.applyBoundary();
    double t0 = nowSec();
    while (f.time < 5.0 - 1e-12) f.step(0.05);
    double maxErr = 0.0;
    for (int j = 0; j < cfg.ny; ++j) {
        double y = (j + 0.5) * cfg.dy;
        maxErr = std::max(maxErr, std::fabs(f.U(2, j, 0) - y / 1.0));
    }
    double maxV = 0.0;
    for (int j = 0; j <= cfg.ny; ++j) maxV = std::max(maxV, std::fabs(f.V(2, j, 0)));
    char buf[400];
    snprintf(buf, sizeof buf, "ny=16 t=5s nu=0.5: max|u-u_lin|=%.3e, max|v|=%.2e, maxDiv=%.2e (%.2f s)",
             maxErr, maxV, f.maxDivergence(), nowSec() - t0);
    ck(maxErr < 1e-5 && maxV < 1e-10 && f.maxDivergence() < 1e-8, "couette_linear_profile", buf);

    // Free-slip walls: zero shear stress, momentum conserved; a linear profile relaxes to uniform mean.
    {
        HydroConfig cfg2 = cfg;
        cfg2.wallVel[3][0] = 0.0;
        cfg2.bcMin[1] = cfg2.bcMax[1] = HydroBC::SolidFreeSlip;
        cfg2.nu = 0.5;
        Hydro3D g(cfg2);
        double mean0 = 0.0;
        for (int j = 0; j < cfg2.ny; ++j) {
            double y = (j + 0.5) * cfg2.dy;
            for (int k = 0; k < cfg2.nz; ++k)
                for (int i = 0; i <= cfg2.nx; ++i) g.U(i, j, k) = y;
            mean0 += y * cfg2.dy;
        }
        g.applyBoundary();
        while (g.time < 3.0 - 1e-12) g.step(0.05);
        double mean1 = 0.0, umin = 1e9, umax = -1e9;
        for (int j = 0; j < cfg2.ny; ++j) {
            mean1 += g.U(2, j, 0) * cfg2.dy;
            umin = std::min(umin, g.U(2, j, 0));
            umax = std::max(umax, g.U(2, j, 0));
        }
        snprintf(buf, sizeof buf,
                 "free-slip walls t=3s nu=0.5: linear profile -> [%.6f, %.6f], mean %.6f -> %.6f (momentum conserved)",
                 umin, umax, mean0, mean1);
        ck(std::fabs(mean1 - mean0) < 1e-10 && umax - umin < 1e-6, "free_slip_zero_shear", buf);
    }
}

// ============================================================================================
// 4. 2D Taylor-Green vortex embedded in 3D periodic box: analytic viscous decay.
//    u = U0 sin(kx) cos(ky), v = -U0 cos(kx) sin(ky), k = 2pi/L.
//    u,v ~ exp(-2 nu k^2 t); kinetic energy / enstrophy ~ exp(-4 nu k^2 t).
// ============================================================================================
static void testTaylorGreen2D() {
    printf("\n== 2D Taylor-Green vortex (analytic decay) ==\n");
    HydroConfig cfg;
    const int n = 32;
    const double L = 2.0 * PI;
    const double kk = 1.0;
    const double U0 = 1.0, nu = 0.01;
    cfg.nx = n;
    cfg.ny = n;
    cfg.nz = 2;
    cfg.dx = L / n;
    cfg.dy = L / n;
    cfg.dz = 0.5;
    cfg.nu = nu;
    cfg.enableBuoyancy = false;
    cfg.advection = HydroAdvection::MacCormack;
    cfg.tricubicAdvection = true;
    cfg.poissonTol = 1e-10;
    cfg.poissonMaxIter = 600;
    for (int a = 0; a < 3; ++a) cfg.bcMin[a] = cfg.bcMax[a] = HydroBC::Periodic;
    Hydro3D f(cfg);
    for (int k = 0; k < cfg.nz; ++k)
        for (int j = 0; j < n; ++j)
            for (int i = 0; i <= n; ++i) {
                double x = i * cfg.dx, y = (j + 0.5) * cfg.dy;
                f.U(i, j, k) = U0 * std::sin(kk * x) * std::cos(kk * y);
            }
    for (int k = 0; k < cfg.nz; ++k)
        for (int j = 0; j <= n; ++j)
            for (int i = 0; i < n; ++i) {
                double x = (i + 0.5) * cfg.dx, y = j * cfg.dy;
                f.V(i, j, k) = -U0 * std::cos(kk * x) * std::sin(kk * y);
            }
    f.applyBoundary();
    f.project(1.0);
    double E0 = f.kineticEnergy();
    double Z0 = f.enstrophy();
    double vol = L * L * cfg.dz * cfg.nz;
    double E0density = E0 / vol;
    const double dt = 0.01;
    const double T = 1.0;
    int nsteps = (int)std::lround(T / dt);
    double prevE = E0;
    bool monotone = true;
    double divMaxRun = 0.0;
    double t0 = nowSec();
    for (int s = 0; s < nsteps; ++s) {
        f.step(dt);
        double E = f.kineticEnergy();
        if (E > prevE * (1.0 + 1e-12)) monotone = false;
        prevE = E;
        divMaxRun = std::max(divMaxRun, f.maxDivergence());
    }
    double secs = nowSec() - t0;
    double E1 = f.kineticEnergy();
    double Z1 = f.enstrophy();
    double ratioNum = E1 / E0;
    double ratioZ = Z1 / Z0;
    double ratioAna = std::exp(-4.0 * nu * kk * kk * T);
    double errE = std::fabs(ratioNum - ratioAna) / ratioAna;
    char buf[560];
    snprintf(buf, sizeof buf,
             "32x32x2 L=2pi U0=1 nu=0.01 T=1s: E0/V %.6f (continuum 0.25), E(T)/E0 %.6f vs analytic %.6f "
             "(rel err %.2f%%); enstrophy ratio %.6f; maxDiv=%.2e; monotone=%s (%.2f s)",
             E0density, ratioNum, ratioAna, 100.0 * errE, ratioZ, divMaxRun, monotone ? "yes" : "NO", secs);
    ck(errE < 0.02 && monotone && divMaxRun < 1e-7, "taylor_green_2d_decay", buf);
    ck(E0density > 0.24 && E0density < 0.26, "taylor_green_initial_energy", "discrete E0/V matches 0.25");
    double errZ = std::fabs(ratioZ - ratioAna) / ratioAna;
    snprintf(buf, sizeof buf, "enstrophy ratio %.6f vs analytic %.6f (rel err %.2f%%)", ratioZ, ratioAna, 100.0 * errZ);
    ck(errZ < 0.025, "taylor_green_enstrophy_decay", buf);
}

// ============================================================================================
// 5. Coriolis inertial oscillation (exact rotation): f-plane Omega=(0,f/2,0), uniform u0.
//    du/dt = -f w, dw/dt = f u  =>  u = u0 cos(ft), w = u0 sin(ft).
// ============================================================================================
static void testCoriolis() {
    printf("\n== Coriolis inertial oscillation (exact) ==\n");
    HydroConfig cfg;
    cfg.nx = cfg.ny = cfg.nz = 8;
    cfg.dx = cfg.dy = cfg.dz = 0.125;
    cfg.nu = 0.0;
    cfg.enableBuoyancy = false;
    cfg.enableCoriolis = true;
    cfg.coriolisOmega[1] = 0.05; // f = 2*Omega_y = 0.1 rad/s
    for (int a = 0; a < 3; ++a) cfg.bcMin[a] = cfg.bcMax[a] = HydroBC::Periodic;
    cfg.cflMax = 1.0;
    Hydro3D f(cfg);
    f.fillVelocity(1.0, 0.0, 0.0);
    f.project(1.0);
    double E0 = f.kineticEnergy();
    const double T = 5.0, dt = 0.05;
    int nsteps = (int)std::lround(T / dt);
    for (int s = 0; s < nsteps; ++s) f.step(dt);
    double ft = 0.1 * T;
    double uc = std::cos(ft), ws = std::sin(ft);
    double maxErrU = 0.0, maxErrW = 0.0, maxAbsV = 0.0;
    for (int k = 0; k < 8; ++k)
        for (int j = 0; j < 8; ++j)
            for (int i = 0; i <= 8; ++i) {
                maxErrU = std::max(maxErrU, std::fabs(f.U(i, j, k) - uc));
                maxAbsV = std::max(maxAbsV, std::fabs(f.V(i, j, k)));
            }
    for (int k = 0; k <= 8; ++k)
        for (int j = 0; j < 8; ++j)
            for (int i = 0; i < 8; ++i) maxErrW = std::max(maxErrW, std::fabs(f.W(i, j, k) - ws));
    double Eratio = f.kineticEnergy() / E0;
    char buf[450];
    snprintf(buf, sizeof buf,
             "f=0.1 t=5s: u=%.8f vs cos(0.5)=%.8f (err %.2e); w=%.8f vs sin(0.5)=%.8f (err %.2e); "
             "|v|=%.2e; KE ratio=%.12f",
             f.U(0, 0, 0), uc, maxErrU, f.W(0, 0, 0), ws, maxErrW, maxAbsV, Eratio);
    ck(maxErrU < 1e-8 && maxErrW < 1e-8 && maxAbsV < 1e-10 && std::fabs(Eratio - 1.0) < 1e-10,
       "coriolis_inertial_oscillation", buf);
}

// ============================================================================================
// 6. Scalar advection: conservative MUSCL transport (mass, boundedness, transport speed),
//    closed-box mass conservation, and conservative temperature diffusion.
// ============================================================================================
static void testScalarConservation() {
    printf("\n== Scalar / temperature transport conservation ==\n");
    // 6a. Uniform advection u = 1 of a Gaussian dye blob in a periodic box.
    {
        HydroConfig cfg;
        cfg.nx = 32;
        cfg.ny = cfg.nz = 8;
        cfg.dx = cfg.dy = cfg.dz = 0.0625;
        cfg.nu = 0.0;
        cfg.enableBuoyancy = false;
        cfg.cflMax = 0.5;
        for (int a = 0; a < 3; ++a) cfg.bcMin[a] = cfg.bcMax[a] = HydroBC::Periodic;
        Hydro3D f(cfg);
        f.fillVelocity(1.0, 0.0, 0.0);
        int s = f.addScalar("dye", 0.0, 0.0, 0.0, 0.0);
        const double x0 = 0.4, y0 = 0.25, z0 = 0.25, sig = 0.12;
        double m0 = 0.0, mx0 = -1e9, cx0 = 0.0;
        for (int k = 0; k < cfg.nz; ++k)
            for (int j = 0; j < cfg.ny; ++j)
                for (int i = 0; i < cfg.nx; ++i) {
                    double x = (i + 0.5) * cfg.dx, y = (j + 0.5) * cfg.dy, z = (k + 0.5) * cfg.dz;
                    double r2 = (x - x0) * (x - x0) + (y - y0) * (y - y0) + (z - z0) * (z - z0);
                    double c = std::exp(-r2 / (2.0 * sig * sig));
                    f.Scal(s, i, j, k) = c;
                    mx0 = std::max(mx0, c);
                }
        m0 = f.totalScalar(s);
        for (int k = 0; k < cfg.nz; ++k)
            for (int j = 0; j < cfg.ny; ++j)
                for (int i = 0; i < cfg.nx; ++i)
                    cx0 += (i + 0.5) * cfg.dx * f.Scal(s, i, j, k);
        cx0 /= (m0 / (cfg.dx * cfg.dy * cfg.dz));
        double t0 = nowSec();
        const double T = 0.5, dt = 0.005;
        int steps = (int)std::lround(T / dt);
        for (int n = 0; n < steps; ++n) f.step(dt);
        double m1 = f.totalScalar(s);
        double minC = f.scalarMin(s), maxC = f.scalarMax(s);
        double cx1 = 0.0;
        for (int k = 0; k < cfg.nz; ++k)
            for (int j = 0; j < cfg.ny; ++j)
                for (int i = 0; i < cfg.nx; ++i) cx1 += (i + 0.5) * cfg.dx * f.Scal(s, i, j, k);
        cx1 /= (m1 / (cfg.dx * cfg.dy * cfg.dz));
        double drift = std::fabs(m1 - m0) / m0;
        double shift = cx1 - cx0;
        char buf[520];
        snprintf(buf, sizeof buf,
                 "uniform u=1 T=0.5s 32x8x8: scalar mass drift %.3e; min %.2e max %.6f (init %.6f); "
                 "centroid shift %.4f (expected %.4f) (%.2f s)",
                 drift, minC, maxC, mx0, shift, T, nowSec() - t0);
        ck(drift < 1e-12 && minC > -1e-12 && maxC <= mx0 * (1 + 1e-10) &&
               std::fabs(shift - T) < 0.02,
           "scalar_advection_conservation", buf);
    }
    // 6b. Closed no-slip box with a recirculating flow: conservative FV mass drift.
    {
        HydroConfig cfg;
        cfg.nx = cfg.ny = cfg.nz = 12;
        cfg.dx = cfg.dy = cfg.dz = 0.1;
        cfg.nu = 0.0;
        cfg.enableBuoyancy = false;
        Hydro3D f(cfg);
        for (int k = 0; k < 12; ++k)
            for (int j = 0; j < 12; ++j)
                for (int i = 0; i <= 12; ++i)
                    f.U(i, j, k) = 0.4 * std::sin(PI * (j + 0.5) / 12.0) * std::sin(PI * (k + 0.5) / 12.0) +
                                   0.2 * std::sin(PI * (k + 0.5) / 12.0);
        for (int k = 0; k < 12; ++k)
            for (int j = 0; j <= 12; ++j)
                for (int i = 0; i < 12; ++i)
                    f.V(i, j, k) = 0.3 * std::sin(PI * (i + 0.5) / 12.0) * std::sin(PI * (k + 0.5) / 12.0);
        for (int k = 0; k <= 12; ++k)
            for (int j = 0; j < 12; ++j)
                for (int i = 0; i < 12; ++i)
                    f.W(i, j, k) = 0.2 * std::sin(PI * (i + 0.5) / 12.0) * std::sin(PI * (j + 0.5) / 12.0);
        int s = f.addScalar("dye", 0.0, 0.0, 0.0, 0.0);
        for (int k = 0; k < 12; ++k)
            for (int j = 0; j < 12; ++j)
                for (int i = 0; i < 12; ++i) {
                    double x = (i + 0.5) * cfg.dx - 0.55, y = (j + 0.5) * cfg.dy - 0.6, z = (k + 0.5) * cfg.dz - 0.6;
                    f.Scal(s, i, j, k) = std::exp(-(x * x + y * y + z * z) / (2.0 * 0.15 * 0.15));
                }
        f.applyBoundary();
        f.project(1.0);
        double m0 = f.totalScalar(s);
        for (int n = 0; n < 30; ++n) f.step(0.01);
        double m1 = f.totalScalar(s);
        char buf[400];
        snprintf(buf, sizeof buf, "closed no-slip 12^3 vortex T=0.3s: mass drift %.3e, min %.2e max %.4f, div=%.2e",
                 std::fabs(m1 - m0) / m0, f.scalarMin(s), f.scalarMax(s), f.maxDivergence());
        ck(std::fabs(m1 - m0) / m0 < 1e-12 && f.scalarMin(s) > -1e-12, "scalar_closed_box_conservation", buf);
    }
    // 6c. Temperature diffusion with adiabatic walls: total heat conserved, peak diffuses.
    {
        HydroConfig cfg;
        cfg.nx = cfg.ny = cfg.nz = 12;
        cfg.dx = cfg.dy = cfg.dz = 0.1;
        cfg.nu = 0.0;
        cfg.kappaT = 1e-3;
        cfg.enableBuoyancy = false;
        Hydro3D f(cfg);
        double H0 = 0.0, H1 = 0.0;
        for (int k = 0; k < 12; ++k)
            for (int j = 0; j < 12; ++j)
                for (int i = 0; i < 12; ++i) {
                    double x = (i + 0.5) * cfg.dx - 0.6, y = (j + 0.5) * cfg.dy - 0.6, z = (k + 0.5) * cfg.dz - 0.6;
                    double dT = 5.0 * std::exp(-(x * x + y * y + z * z) / (2.0 * 0.15 * 0.15));
                    f.Temp(i, j, k) = cfg.T0 + dT;
                    H0 += dT;
                }
        H0 *= cfg.dx * cfg.dy * cfg.dz;
        for (int n = 0; n < 25; ++n) f.step(0.02);
        double tmax = -1e9, tmin = 1e9;
        for (int k = 0; k < 12; ++k)
            for (int j = 0; j < 12; ++j)
                for (int i = 0; i < 12; ++i) {
                    double dT = f.Temp(i, j, k) - cfg.T0;
                    H1 += dT;
                    tmax = std::max(tmax, dT);
                    tmin = std::min(tmin, dT);
                }
        H1 *= cfg.dx * cfg.dy * cfg.dz;
        char buf[400];
        snprintf(buf, sizeof buf,
                 "adiabatic T diffusion 12^3 T=0.5s kappa=1e-3: anomaly integral %.6e -> %.6e (drift %.2e), "
                 "peak dT %.4f, min dT %.3e",
                 H0, H1, std::fabs(H1 - H0) / H0, tmax, tmin);
        ck(std::fabs(H1 - H0) / H0 < 1e-10 && tmax < 5.0 && tmin > 0.0, "temperature_diffusion_conservation", buf);
    }
}

// ============================================================================================
// 7. Boussinesq buoyancy: bottom-heated layer with a horizontal temperature perturbation.
// ============================================================================================
static void testBuoyancy() {
    printf("\n== Boussinesq buoyancy convection ==\n");
    HydroConfig cfg;
    cfg.nx = 8;
    cfg.ny = 16;
    cfg.nz = 8;
    cfg.dx = cfg.dy = cfg.dz = 0.0625;
    cfg.nu = 0.002;
    cfg.kappaT = 0.0;
    cfg.betaT = 0.003; // ~1/300 K^-1 (air-like)
    cfg.enableBuoyancy = true;
    cfg.bcMin[0] = cfg.bcMax[0] = HydroBC::Periodic;
    cfg.bcMin[2] = cfg.bcMax[2] = HydroBC::Periodic;
    cfg.bcMin[1] = cfg.bcMax[1] = HydroBC::SolidNoSlip;
    Hydro3D f(cfg);
    const double dT = 10.0;
    const double Lx = cfg.nx * cfg.dx, H = cfg.ny * cfg.dy;
    double Tsum0 = 0.0;
    for (int k = 0; k < cfg.nz; ++k)
        for (int j = 0; j < cfg.ny; ++j)
            for (int i = 0; i < cfg.nx; ++i) {
                double xc = (i + 0.5) * cfg.dx, yc = (j + 0.5) * cfg.dy;
                double T = cfg.T0 + dT * (1.0 - yc / H) +
                           0.5 * std::cos(2.0 * PI * xc / Lx) * std::sin(PI * yc / H);
                f.Temp(i, j, k) = T;
                Tsum0 += T;
            }
    double rhoBottom = f.densityAt(0, 0, 0), rhoTop = f.densityAt(0, cfg.ny - 1, 0);
    double EratioStart = f.kineticEnergy();
    double t0 = nowSec();
    while (f.time < 3.0 - 1e-12) f.step(0.02);
    double KE = f.kineticEnergy();
    HydroDiagnostics dg = f.diagnostics();
    double Tsum1 = 0.0, meanT = 0.0;
    for (double v : f.T) { Tsum1 += v; meanT += v; }
    meanT /= (double)f.T.size();
    double heatFlux = 0.0;
    for (int k = 0; k < cfg.nz; ++k)
        for (int j = 0; j < cfg.ny; ++j)
            for (int i = 0; i < cfg.nx; ++i) {
                double v[3];
                f.velocityAtCell(i, j, k, v);
                heatFlux += v[1] * (f.Temp(i, j, k) - meanT);
            }
    heatFlux /= (double)f.T.size();
    double heatDrift = std::fabs(Tsum1 - Tsum0) / Tsum0;
    char buf[560];
    snprintf(buf, sizeof buf,
             "8x16x8 beta=0.003 dT=10K t=3s: rho_bot %.3f < rho_top %.3f kg/m^3; KE %.3e (start %.1e); "
             "<w'T'> %.3e K m/s; heat drift %.2e; max|v| %.3f div=%.1e (%.2f s)",
             rhoBottom, rhoTop, KE, EratioStart, heatFlux, heatDrift, f.maxAbsValue(1), f.maxDivergence(),
             nowSec() - t0);
    ck(rhoBottom < rhoTop && KE > 1e-8 && heatFlux > 0.0 && heatDrift < 1e-10 && f.maxDivergence() < 1e-7,
       "boussinesq_convection", buf);
    (void)dg;

    // Boussinesq buoyancy driven by a transported scalar (e.g. salinity / density anomaly).
    {
        HydroConfig c2;
        c2.nx = 8;
        c2.ny = 8;
        c2.nz = 4;
        c2.dx = c2.dy = c2.dz = 0.0625;
        c2.nu = 0.002;
        c2.enableBuoyancy = true;
        c2.betaT = 0.0;
        c2.bcMin[0] = c2.bcMax[0] = HydroBC::Periodic;
        c2.bcMin[2] = c2.bcMax[2] = HydroBC::Periodic;
        c2.bcMin[1] = c2.bcMax[1] = HydroBC::SolidNoSlip;
        Hydro3D g(c2);
        int s = g.addScalar("salinity", 0.0, 0.05, 0.0, 0.0); // B = 0.05 * c
        double Hc = c2.ny * c2.dy, Lx = c2.nx * c2.dx;
        double ctot0 = 0.0;
        for (int k = 0; k < c2.nz; ++k)
            for (int j = 0; j < c2.ny; ++j)
                for (int i = 0; i < c2.nx; ++i) {
                    double xc = (i + 0.5) * c2.dx, yc = (j + 0.5) * c2.dy;
                    double c = (1.0 - yc / Hc) + 0.2 * std::cos(2.0 * PI * xc / Lx) * std::sin(PI * yc / Hc);
                    g.Scal(s, i, j, k) = c;
                    ctot0 += c;
                }
        g.applyBoundary();
        double rhoBot = g.densityAt(0, 0, 0), rhoTop = g.densityAt(0, c2.ny - 1, 0);
        while (g.time < 2.0 - 1e-12) g.step(0.02);
        double ctot1 = 0.0;
        for (int k = 0; k < c2.nz; ++k)
            for (int j = 0; j < c2.ny; ++j)
                for (int i = 0; i < c2.nx; ++i) ctot1 += g.Scal(s, i, j, k);
        double drift = std::fabs(ctot1 - ctot0) / ctot0;
        char buf2[460];
        snprintf(buf2, sizeof buf2,
                 "scalar buoyancy 8x8x4 beta_s=0.05 t=2s: rho_bot %.3f < rho_top %.3f; KE %.3e; "
                 "scalar total drift %.2e; max|v| %.4f",
                 rhoBot, rhoTop, g.kineticEnergy(), drift, g.maxAbsValue(1));
        ck(rhoBot < rhoTop && g.kineticEnergy() > 1e-8 && drift < 1e-12 && g.maxDivergence() < 1e-7,
           "scalar_buoyancy_convection", buf2);
    }
}

// ============================================================================================
// 8. Wind forcing: volumetric wind drag (ODE check) and surface wind stress on top layer.
// ============================================================================================
static void testWind() {
    printf("\n== Wind drag / surface wind stress ==\n");
    // 8a. Volumetric wind drag + linear drag on uniform periodic flow: du/dt = wd*(Uw-u) - b*u.
    {
        HydroConfig cfg;
        cfg.nx = cfg.ny = cfg.nz = 8;
        cfg.dx = cfg.dy = cfg.dz = 0.125;
        cfg.nu = 0.0;
        cfg.enableBuoyancy = false;
        cfg.enableWind = true;
        cfg.windVel[0] = 2.0;
        cfg.windDrag = 0.5;
        cfg.dragCoeff = 0.1;
        for (int a = 0; a < 3; ++a) cfg.bcMin[a] = cfg.bcMax[a] = HydroBC::Periodic;
        Hydro3D f(cfg);
        f.fillVelocity(0.0, 0.0, 0.0);
        double dt = 0.01;
        int n = 100;
        for (int s = 0; s < n; ++s) f.step(dt);
        double uExact = (0.5 * 2.0 / 0.6) * (1.0 - std::pow(1.0 - 0.6 * dt, n));
        double uNum = f.U(0, 0, 0);
        double maxErr = 0.0;
        for (int k = 0; k < 8; ++k)
            for (int j = 0; j < 8; ++j)
                for (int i = 0; i <= 8; ++i) maxErr = std::max(maxErr, std::fabs(f.U(i, j, k) - uExact));
        char buf[400];
        snprintf(buf, sizeof buf, "windDrag=0.5 drag=0.1 Uw=2 t=1s: u=%.8f vs discrete ODE %.8f (max err %.2e)",
                 uNum, uExact, maxErr);
        ck(maxErr < 1e-9, "wind_drag_ode", buf);
    }
    // 8b. Surface wind stress on the top y layer: initial acceleration tau/(rho0*dy).
    {
        HydroConfig cfg;
        cfg.nx = 4;
        cfg.ny = 8;
        cfg.nz = 4;
        cfg.dx = cfg.dy = cfg.dz = 0.125;
        cfg.nu = 0.0;
        cfg.enableBuoyancy = false;
        cfg.enableWind = true;
        cfg.windVel[0] = 10.0;
        cfg.windStress = 0.002;
        cfg.rhoAir = 1.225;
        cfg.rho0 = 1000.0;
        cfg.bcMin[0] = cfg.bcMax[0] = HydroBC::Periodic;
        cfg.bcMin[2] = cfg.bcMax[2] = HydroBC::Periodic;
        cfg.bcMin[1] = cfg.bcMax[1] = HydroBC::SolidFreeSlip;
        Hydro3D f(cfg);
        f.zeroVelocity();
        double T = 0.004;
        f.step(T); // single CFL substep (stableDt limited by acceleration is >> T)
        double aExpect = cfg.rhoAir * cfg.windStress * 10.0 * 10.0 / (cfg.rho0 * cfg.dy);
        double uTop = f.U(2, cfg.ny - 1, 2);
        double uBelow = f.U(2, cfg.ny - 2, 2);
        double relErr = std::fabs(uTop - aExpect * T) / (aExpect * T);
        char buf[450];
        snprintf(buf, sizeof buf,
                 "Cd=0.002 Uwind=10 top layer: u_top=%.6e vs a*t=%.6e (rel err %.2e); u_below=%.2e",
                 uTop, aExpect * T, relErr, uBelow);
        ck(relErr < 2e-3 && uTop > 0.0 && std::fabs(uBelow) < 1e-12, "wind_surface_stress", buf);
    }
}

// ============================================================================================
// 9. Smagorinsky closure: pointwise nu_t = (Cs Delta)^2 |S| against analytic strain, and
//    3D Taylor-Green LES vs laminar run (energy stability + extra dissipation).
// ============================================================================================
static void testSmagorinsky() {
    printf("\n== Smagorinsky SGS closure ==\n");
    {
        HydroConfig cfg;
        const int n = 16;
        const double L = 2.0 * PI;
        cfg.nx = n;
        cfg.ny = n;
        cfg.nz = 2;
        cfg.dx = cfg.dy = L / n;
        cfg.dz = 0.5;
        cfg.nu = 0.01;
        cfg.enableBuoyancy = false;
        cfg.smagorinsky = true;
        cfg.smagorinskyCs = 0.17;
        for (int a = 0; a < 3; ++a) cfg.bcMin[a] = cfg.bcMax[a] = HydroBC::Periodic;
        Hydro3D f(cfg);
        for (int k = 0; k < 2; ++k)
            for (int j = 0; j < n; ++j)
                for (int i = 0; i <= n; ++i) {
                    double x = i * cfg.dx, y = (j + 0.5) * cfg.dy;
                    f.U(i, j, k) = std::sin(x) * std::cos(y);
                }
        for (int k = 0; k < 2; ++k)
            for (int j = 0; j <= n; ++j)
                for (int i = 0; i < n; ++i) {
                    double x = (i + 0.5) * cfg.dx, y = j * cfg.dy;
                    f.V(i, j, k) = -std::cos(x) * std::sin(y);
                }
        f.applyBoundary();
        std::vector<double> nu;
        f.computeEddyViscosity(nu);
        double delta = std::cbrt(cfg.dx * cfg.dy * cfg.dz);
        double cs2 = (cfg.smagorinskyCs * delta) * (cfg.smagorinskyCs * delta);
        double maxRel = 0.0, meanNu = 0.0;
        for (int k = 0; k < 2; ++k)
            for (int j = 0; j < n; ++j)
                for (int i = 0; i < n; ++i) {
                    double xc = (i + 0.5) * cfg.dx, yc = (j + 0.5) * cfg.dy;
                    // 2D TG strain: Sxx = c, Syy = -c, Sxy = 0 -> |S| = sqrt(2*2 c^2) = 2|c|.
                    double c = std::cos(xc) * std::cos(yc);
                    double Sabs = 2.0 * std::fabs(c);
                    double nuA = cs2 * Sabs;
                    double nuN = nu[f.ic(i, j, k)];
                    meanNu += nuN;
                    if (nuA > 1e-8) maxRel = std::max(maxRel, std::fabs(nuN - nuA) / nuA);
                }
        meanNu /= (double)(n * n * 2);
        char buf[420];
        snprintf(buf, sizeof buf,
                 "2D TG n=16 Cs=0.17 Delta=%.4f: max pointwise rel err of nu_t %.3f%% (expected O(h^2) ~0.6%%), mean nu_t %.4e m^2/s",
                 delta, 100.0 * maxRel, meanNu);
        ck(maxRel < 0.03 && meanNu > 0.0, "smagorinsky_analytic_strain", buf);
    }
    // 3D Taylor-Green vortex: laminar vs Smagorinsky.
    {
        const int n = 16;
        const double L = 2.0 * PI;
        auto run = [&](bool smag, double& keRatio, double& maxNu, bool& mono, double& divMax) {
            HydroConfig cfg;
            cfg.nx = cfg.ny = cfg.nz = n;
            cfg.dx = cfg.dy = cfg.dz = L / n;
            cfg.nu = 0.01;
            cfg.enableBuoyancy = false;
            cfg.smagorinsky = smag;
            cfg.smagorinskyCs = 0.17;
            cfg.poissonTol = 1e-9;
            cfg.poissonMaxIter = 600;
            for (int a = 0; a < 3; ++a) cfg.bcMin[a] = cfg.bcMax[a] = HydroBC::Periodic;
            Hydro3D f(cfg);
            for (int k = 0; k < n; ++k)
                for (int j = 0; j < n; ++j)
                    for (int i = 0; i <= n; ++i) {
                        double x = i * cfg.dx, y = (j + 0.5) * cfg.dy, z = (k + 0.5) * cfg.dz;
                        f.U(i, j, k) = std::sin(x) * std::cos(y) * std::cos(z);
                    }
            for (int k = 0; k < n; ++k)
                for (int j = 0; j <= n; ++j)
                    for (int i = 0; i < n; ++i) {
                        double x = (i + 0.5) * cfg.dx, y = j * cfg.dy, z = (k + 0.5) * cfg.dz;
                        f.V(i, j, k) = -std::cos(x) * std::sin(y) * std::cos(z);
                    }
            f.applyBoundary();
            f.project(1.0);
            double E0 = f.kineticEnergy();
            double prev = E0;
            mono = true;
            divMax = 0.0;
            double dt = 0.01;
            for (int s = 0; s < 50; ++s) {
                f.step(dt);
                double E = f.kineticEnergy();
                if (E > prev * (1.0 + 1e-10)) mono = false;
                prev = E;
                divMax = std::max(divMax, f.maxDivergence());
            }
            keRatio = prev / E0;
            maxNu = f.maxEddyViscositySeen;
        };
        double kLam, kSgs, nuLam, nuSgs, divLam, divSgs;
        bool monoLam, monoSgs;
        double t0 = nowSec();
        run(false, kLam, nuLam, monoLam, divLam);
        run(true, kSgs, nuSgs, monoSgs, divSgs);
        char buf[520];
        snprintf(buf, sizeof buf,
                 "3D TG 16^3 nu=0.01 T=0.5s: KE ratio laminar %.5f (mono=%s), Smagorinsky %.5f (mono=%s); "
                 "max nu_t %.3e, maxDiv %.1e; extra dissipation %.3f%% (%.2f s)",
                 kLam, monoLam ? "yes" : "NO", kSgs, monoSgs ? "yes" : "NO", nuSgs, std::max(divLam, divSgs),
                 100.0 * (kLam - kSgs) / kLam, nowSec() - t0);
        ck(monoLam && monoSgs && kSgs < kLam && kSgs > 0.0 && nuSgs > 0.0 &&
               std::max(divLam, divSgs) < 1e-6,
           "taylor_green_3d_les", buf);
    }
}

// ============================================================================================
// 10. CFL auto-substepping: strict CFL bound, truncation flag, uniform-flow invariance.
// ============================================================================================
static void testCfl() {
    printf("\n== CFL substepping ==\n");
    {
        HydroConfig cfg;
        cfg.nx = cfg.ny = cfg.nz = 16;
        cfg.dx = cfg.dy = cfg.dz = 0.1;
        cfg.nu = 0.0;
        cfg.enableBuoyancy = false;
        cfg.cflMax = 0.5;
        cfg.maxSubsteps = 64;
        for (int a = 0; a < 3; ++a) cfg.bcMin[a] = cfg.bcMax[a] = HydroBC::Periodic;
        Hydro3D f(cfg);
        f.fillVelocity(2.0, 0.0, 0.0); // rate = 2/0.1 = 20 1/s -> dt_cfl = 0.025
        double E0 = f.kineticEnergy();
        double adv = f.step(0.5);
        char buf[420];
        snprintf(buf, sizeof buf,
                 "u=2 dx=0.1 dt=0.5 cflMax=0.5: advanced %.6f, substeps=%d, maxCfl=%.4f, truncated=%s, KE drift %.2e",
                 adv, f.lastSubsteps, f.lastMaxCfl, f.lastTruncated ? "yes" : "NO",
                 std::fabs(f.kineticEnergy() - E0) / E0);
        ck(std::fabs(adv - 0.5) < 1e-9 && f.lastSubsteps >= 20 && f.lastMaxCfl <= 0.5 + 1e-9 &&
               !f.lastTruncated && std::fabs(f.kineticEnergy() - E0) / E0 < 1e-10,
           "cfl_substeps", buf);
        // Budget exhaustion -> returns time actually advanced, flags truncation, never exceeds CFL.
        HydroConfig cfg2 = cfg;
        cfg2.maxSubsteps = 3;
        Hydro3D g(cfg2);
        g.fillVelocity(2.0, 0.0, 0.0);
        double adv2 = g.step(0.5);
        snprintf(buf, sizeof buf,
                 "maxSubsteps=3 dt=0.5: advanced %.6f (<0.5), substeps=%d, maxCfl=%.4f, truncated=%s",
                 adv2, g.lastSubsteps, g.lastMaxCfl, g.lastTruncated ? "yes" : "NO");
        ck(adv2 < 0.5 && g.lastSubsteps == 3 && g.lastMaxCfl <= 0.5 + 1e-9 && g.lastTruncated,
           "cfl_truncation", buf);
    }
}

// ============================================================================================
// 11. Lid-driven cavity (2D-equivalent in a 3D box, z periodic), Re = U L / nu = 100:
//     compare primary vortex centre to Ghia, Ghia & Shin (1982) Re=100: (0.6172, 0.7344).
// ============================================================================================
static void testLidDrivenCavity() {
    printf("\n== Lid-driven cavity Re=100 (Ghia et al. 1982) ==\n");
    HydroConfig cfg;
    const int n = 20;
    cfg.nx = n;
    cfg.ny = n;
    cfg.nz = 2;
    cfg.dx = 1.0 / n;
    cfg.dy = 1.0 / n;
    cfg.dz = 0.5;
    cfg.nu = 0.01; // Re = U L / nu = 1 * 1 / 0.01 = 100
    cfg.enableBuoyancy = false;
    cfg.bcMin[0] = cfg.bcMax[0] = HydroBC::SolidNoSlip;
    cfg.bcMin[1] = HydroBC::SolidNoSlip;
    cfg.bcMax[1] = HydroBC::SolidNoSlip;
    cfg.wallVel[3][0] = 1.0; // top lid u = 1
    cfg.bcMin[2] = cfg.bcMax[2] = HydroBC::Periodic;
    cfg.cflMax = 0.5;
    cfg.poissonTol = 1e-9;
    cfg.poissonMaxIter = 600;
    Hydro3D f(cfg);
    f.applyBoundary();
    double t0 = nowSec();
    while (f.time < 15.0 - 1e-9) f.step(0.025);
    double secs = nowSec() - t0;

    // Streamfunction psi(i,j) = integral_0^y u dy from bottom wall (psi=0) via trapezoid.
    std::vector<double> psi((size_t)n * n, 0.0);
    double psiMin = 1e300, psiMax = -1e300;
    int pi = -1, pj = -1;
    for (int i = 0; i < n; ++i) {
        double acc = 0.0;
        for (int j = 0; j < n; ++j) {
            double v[3];
            f.velocityAtCell(i, j, 0, v);
            double uc = v[0];
            double val = acc + 0.5 * uc * cfg.dy;
            psi[(size_t)j * n + i] = val;
            if (val < psiMin) {
                psiMin = val;
                pi = i;
                pj = j;
            }
            if (val > psiMax) psiMax = val;
            acc = val;
        }
    }
    double xc = (pi + 0.5) * cfg.dx, yc = (pj + 0.5) * cfg.dy;
    double dxG = std::fabs(xc - 0.6172), dyG = std::fabs(yc - 0.7344);
    // Centreline velocities.
    double uMid = 0.0;
    {
        double v[3];
        f.velocityAtCell(n / 2, n / 2, 0, v);
        uMid = v[0];
    }
    double uMax = -1e9, uMin = 1e9;
    for (int k = 0; k < 2; ++k)
        for (int j = 0; j < n; ++j)
            for (int i = 0; i <= n; ++i) {
                uMax = std::max(uMax, f.U(i, j, k));
                uMin = std::min(uMin, f.U(i, j, k));
            }
    double div = f.maxDivergence();
    char buf[600];
    snprintf(buf, sizeof buf,
             "20x20x2 Re=100 t=15s: primary vortex centre (%.4f, %.4f) vs Ghia (0.6172, 0.7344), "
             "delta=(%.4f, %.4f); psi_min %.4e; u(0.5,0.5)=%.4f; u range [%.4f, %.4f]; div=%.1e (%.2f s)",
             xc, yc, dxG, dyG, psiMin, uMid, uMin, uMax, div, secs);
    ck(dxG < 0.035 && dyG < 0.035 && div < 1e-7 && uMax <= 1.0 + 1e-9 && uMin > -0.5,
       "lid_driven_cavity_ghia100", buf);
}

int main() {
    double tAll = nowSec();
    testProjection();
    testPoiseuille();
    testCouette();
    testTaylorGreen2D();
    testCoriolis();
    testScalarConservation();
    testBuoyancy();
    testWind();
    testSmagorinsky();
    testCfl();
    testLidDrivenCavity();
    printf("\n%d FAIL (total %.2f s)\n", fails, nowSec() - tAll);
    return fails == 0 ? 0 : 1;
}
