// Quantitative verification suite for the quantum dynamics + electronic structure module.
// Build: zig c++ -std=c++20 -O2 -Wall -Wextra -I src tools/physics/quantum_dynamics_test.cpp src/physics/engine/quantum_dynamics.cpp -o build/quantum_dynamics_test.exe
//
// Sections:
//   A. dense linear algebra + analytic free-packet helpers
//   B. Boys functions + primitive Gaussian integrals (s, p) against closed form / finite differences
//   C. STO-3G minimal basis, RHF (He, H2, LiH, H2O), observables, MP2 and SCF variants
//   D. bond-length scans (H2 with MP2, LiH)
//   E. 1D TDSE: Crank-Nicolson, split-operator, imaginary time, CAP, scalar/vector potentials
//   F. 2D TDSE: Crank-Nicolson, split-operator, imaginary time, CAP, gauge invariance
#include "physics/engine/quantum_dynamics.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <string>
#include <vector>

using namespace tl::phys::qd;

namespace {

int gPass = 0, gFail = 0;

void check(bool ok, const std::string& name, double value = 0.0, const std::string& unit = "") {
    if (ok) {
        ++gPass;
        std::printf("[PASS] %-62s % .6e %s\n", name.c_str(), value, unit.c_str());
    } else {
        ++gFail;
        std::printf("[FAIL] %-62s % .6e %s\n", name.c_str(), value, unit.c_str());
    }
}

double relErr(double a, double b) {
    return std::fabs(a - b) / std::max(std::fabs(b), 1e-300);
}

// Maximum deviation of C^T S C from the identity for a set of MO coefficients.
double orthonormalityError(const RHFResult& r) {
    int n = r.nBasis;
    double worst = 0.0;
    for (int p = 0; p < n; ++p)
        for (int q = 0; q < n; ++q) {
            double s = 0.0;
            for (int mu = 0; mu < n; ++mu)
                for (int nu = 0; nu < n; ++nu)
                    s += r.moCoefficients[(size_t)p * n + mu] * r.S[(size_t)mu * n + nu] *
                         r.moCoefficients[(size_t)q * n + nu];
            worst = std::max(worst, std::fabs(s - (p == q ? 1.0 : 0.0)));
        }
    return worst;
}

// max |(P S)^2 - 2 P S| (closed-shell idempotency P = 2 Cocc Cocc^T).
double idempotencyError(const RHFResult& r) {
    int n = r.nBasis;
    std::vector<double> PS((size_t)n * n, 0.0), PS2((size_t)n * n, 0.0);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            double s = 0.0;
            for (int k = 0; k < n; ++k) s += r.density[(size_t)i * n + k] * r.S[(size_t)k * n + j];
            PS[(size_t)i * n + j] = s;
        }
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            double s = 0.0;
            for (int k = 0; k < n; ++k) s += PS[(size_t)i * n + k] * PS[(size_t)k * n + j];
            PS2[(size_t)i * n + j] = s;
        }
    double worst = 0.0;
    for (size_t k = 0; k < PS.size(); ++k) worst = std::max(worst, std::fabs(PS2[k] - 2.0 * PS[k]));
    return worst;
}

double tracePS(const RHFResult& r) {
    int n = r.nBasis;
    double tr = 0.0;
    for (int i = 0; i < n; ++i)
        for (int k = 0; k < n; ++k) tr += r.density[(size_t)i * n + k] * r.S[(size_t)k * n + i];
    return tr;
}

// ---------------------------------------------------------------- A. linear algebra / analytic helpers
void testLinearAlgebraAndHelpers() {
    std::printf("\n-- A. dense linear algebra and analytic free-packet helpers --\n");

    // Symmetric 3x3 with known eigenvalues 1, 2, 5: A = [[2,1,0],[1,2,0],[0,0,5]].
    std::vector<double> A = {2.0, 1.0, 0.0, 1.0, 2.0, 0.0, 0.0, 0.0, 5.0};
    EigenSystem es = jacobiSymmetric(A, 3);
    bool eigOk = std::fabs(es.values[0] - 1.0) < 1e-11 && std::fabs(es.values[1] - 3.0) < 1e-11 &&
                 std::fabs(es.values[2] - 5.0) < 1e-11;
    check(eigOk, "Jacobi eigenvalues of [[2,1,0],[1,2,0],[0,0,5]]", es.values[0]);

    double ortho = 0.0, resid = 0.0;
    for (int k = 0; k < 3; ++k) {
        for (int l = 0; l < 3; ++l) {
            double d = 0.0;
            for (int i = 0; i < 3; ++i)
                d += es.vectors[(size_t)k * 3 + i] * es.vectors[(size_t)l * 3 + i];
            ortho = std::max(ortho, std::fabs(d - (k == l ? 1.0 : 0.0)));
        }
        for (int i = 0; i < 3; ++i) {
            double av = 0.0;
            for (int j = 0; j < 3; ++j) av += A[(size_t)i * 3 + j] * es.vectors[(size_t)k * 3 + j];
            resid = std::max(resid, std::fabs(av - es.values[(size_t)k] * es.vectors[(size_t)k * 3 + i]));
        }
    }
    check(ortho < 1e-11 && resid < 1e-11, "Jacobi eigenvectors orthonormal and A v = lambda v", std::max(ortho, resid));

    std::vector<double> M = {4.0, 1.0, 0.0, 1.0, 3.0, 1.0, 0.0, 1.0, 2.0};
    std::vector<double> b = {1.0, 2.0, 3.0}, x;
    bool solved = solveLinearSystem(M, b, x, 3);
    double linRes = 0.0;
    for (int i = 0; i < 3; ++i) {
        double s = 0.0;
        for (int j = 0; j < 3; ++j) s += M[(size_t)i * 3 + j] * x[(size_t)j];
        linRes = std::max(linRes, std::fabs(s - b[(size_t)i]));
    }
    check(solved && linRes < 1e-12, "Gaussian elimination residual |A x - b|", linRes);
    std::vector<double> singular = {1.0, 2.0, 2.0, 4.0}, xs;
    bool sing = solveLinearSystem(singular, std::vector<double>{1.0, 2.0}, xs, 2);
    check(!sing, "singular linear system rejected", 0.0);

    check(std::fabs(freeGaussianWidth(0.5, 0.0) - 0.5) < 1e-15 &&
              std::fabs(freeGaussianWidth(1.0, 1.0) - 1.118033988749895) < 1e-12,
          "freeGaussianWidth(0.5,0)=0.5 and (1,1)=1.11803399", freeGaussianWidth(1.0, 1.0));
    check(std::fabs(freeGaussianEnergy(2.0, 1.5) - 1.15625) < 1e-13,
          "freeGaussianEnergy(sigma=2,k0=1.5)=1.15625", freeGaussianEnergy(2.0, 1.5));

    // Numerical normalisation of the analytic free-packet density (Simpson).
    const int N = 4000;
    const double L = 20.0, h = 2.0 * L / N;
    double integral = 0.0;
    for (int i = 0; i <= N; ++i) {
        double xx = -L + h * i;
        double f = freeGaussianDensity1D(xx, 0.0, 1.5, 1.2, 2.5);
        double w = (i == 0 || i == N) ? 1.0 : ((i & 1) ? 4.0 : 2.0);
        integral += w * f;
    }
    integral *= h / 3.0;
    check(std::fabs(integral - 1.0) < 1e-7, "analytic Gaussian density integrates to 1", integral);
    double centerVal = freeGaussianDensity1D(0.0, 0.0, 1.5, 0.0, 0.0);
    check(std::fabs(centerVal - 1.0 / (std::sqrt(2.0 * PI) * 1.5)) < 1e-14,
          "freeGaussianDensity1D peak value", centerVal);

    check(std::fabs(bohrToAngstrom(1.0) - 0.529177210903) < 1e-11 &&
              std::fabs(angstromToBohr(bohrToAngstrom(2.3)) - 2.3) < 1e-12,
          "bohr/angstrom conversion round trip", bohrToAngstrom(1.0));
}

// ---------------------------------------------------------------- B. Boys + Gaussian integrals
void testBoysAndIntegrals() {
    std::printf("\n-- B. Boys function and primitive s/p Gaussian integrals --\n");

    static const double Trev[7] = {0.0, 0.5, 1.0, 5.0, 10.0, 25.0, 50.0};
    static const double Fref[7][5] = {
        {1.000000000000000e+00, 3.333333333333333e-01, 2.000000000000000e-01, 1.428571428571428e-01, 1.111111111111111e-01},
        {8.556243918921487e-01, 2.490937321795153e-01, 1.407505368259127e-01, 9.722202441693015e-02, 7.402351120587763e-02},
        {7.468241328124272e-01, 1.894723458204924e-01, 1.002687981450174e-01, 6.673227477682225e-02, 4.962324113315675e-02},
        {3.957123096105135e-01, 3.889743626114281e-02, 1.099543617843430e-02, 4.823923389308599e-03, 2.702951672607474e-03},
        {2.802473905066427e-01, 1.401009952884401e-02, 2.099244932838477e-03, 5.225412367214953e-04, 1.806194363643990e-04},
        {1.772453850902790e-01, 3.544907701527820e-03, 2.126944618139104e-04, 2.126944590363218e-05, 2.977722148749626e-06},
        {1.253314137315500e-01, 1.253314137315500e-03, 3.759942411946502e-05, 1.879971205973249e-06, 1.315979844181275e-07},
    };
    double maxBoysErr = 0.0;
    for (int it = 0; it < 7; ++it)
        for (int n = 0; n <= 4; ++n) {
            double v = boysFunction(n, Trev[it]);
            maxBoysErr = std::max(maxBoysErr, relErr(v, Fref[it][n]));
        }
    check(maxBoysErr < 1e-11, "Boys F_n(T), n=0..4, T up to 50 vs exact 1F1", maxBoysErr);
    double zeroErr = 0.0;
    for (int n = 0; n <= 5; ++n) zeroErr = std::max(zeroErr, std::fabs(boysFunction(n, 0.0) - 1.0 / (2.0 * n + 1.0)));
    check(zeroErr < 1e-14, "Boys F_n(0) = 1/(2n+1)", zeroErr);

    const int s[3] = {0, 0, 0}, px[3] = {1, 0, 0}, py[3] = {0, 1, 0}, pz[3] = {0, 0, 1};
    const double zero[3] = {0.0, 0.0, 0.0};
    const double a = 1.3;
    const double Ns = primitiveNorm(0, 0, 0, a), Np = primitiveNorm(1, 0, 0, a);
    double selfS = Ns * Ns * primitiveOverlap(s, a, zero, s, a, zero);
    double selfPx = Np * Np * primitiveOverlap(px, a, zero, px, a, zero);
    double selfPy = Np * Np * primitiveOverlap(py, a, zero, py, a, zero);
    check(std::fabs(selfS - 1.0) < 1e-12 && std::fabs(selfPx - 1.0) < 1e-12 && std::fabs(selfPy - 1.0) < 1e-12,
          "normalised primitive s/p self-overlap = 1", std::max({std::fabs(selfS - 1.0), std::fabs(selfPx - 1.0)}));
    double Ts = Ns * Ns * primitiveKinetic(s, a, zero, s, a, zero);
    double Tp = Np * Np * primitiveKinetic(px, a, zero, px, a, zero);
    check(std::fabs(Ts - 1.5 * a) < 1e-12 && std::fabs(Tp - 2.5 * a) < 1e-12,
          "same-centre primitive kinetic energy (3a/2 for s, 5a/2 for p)", Tp);
    double Vs = -Ns * Ns * primitiveNuclear(s, a, zero, s, a, zero, zero, 1.0);
    double Vp = -Np * Np * primitiveNuclear(px, a, zero, px, a, zero, zero, 1.0);
    double VsRef = 2.0 * std::sqrt(2.0 * a / PI);
    double VpRef = (4.0 / 3.0) * std::sqrt(2.0 * a / PI);
    check(std::fabs(Vs - VsRef) < 1e-12 && std::fabs(Vp - VpRef) < 1e-12,
          "same-centre primitive nuclear attraction <s|1/r|s>, <p|1/r|p>", Vp);
    double eriAnalytic = PI * PI * std::sqrt(PI) / 96.0;
    double eriSame = primitiveERI(px, 1.0, zero, s, 1.0, zero, px, 1.0, zero, s, 1.0, zero);
    check(std::fabs(eriSame - eriAnalytic) < 1e-11, "(px s|px s) same centre = pi^2 sqrt(pi)/96", eriSame);
    double oddS = Ns * Np * primitiveOverlap(s, a, zero, px, a, zero);
    double oddE = primitiveERI(px, 1.0, zero, s, 1.0, zero, s, 1.0, zero, s, 1.0, zero);
    check(std::fabs(oddS) < 1e-15 && std::fabs(oddE) < 1e-15, "parity: <s|px> and (px s|s s) vanish at one centre", oddE);

    // 8-fold ERI symmetry with mixed p functions on four centres.
    double A[3] = {0.3, -0.2, 0.5}, B[3] = {1.1, 0.4, -0.3};
    double C[3] = {-0.7, 0.9, 0.2}, D[3] = {0.2, -0.5, 1.0};
    double al = 1.1, be = 0.7, ga = 0.9, de = 1.3;
    double e0 = primitiveERI(px, al, A, s, be, B, py, ga, C, pz, de, D);
    double e1 = primitiveERI(py, ga, C, pz, de, D, px, al, A, s, be, B);
    double e2 = primitiveERI(s, be, B, px, al, A, pz, de, D, py, ga, C);
    double e3 = primitiveERI(py, ga, C, pz, de, D, s, be, B, px, al, A);
    double symErr = std::max({std::fabs(e0 - e1), std::fabs(e0 - e2), std::fabs(e0 - e3)});
    check(symErr < 1e-12 && std::fabs(e0) > 1e-4, "8-fold ERI permutation symmetry (p_x s|p_y p_z)", symErr);

    // Finite-difference derivative identities: p_x(A) = 1/(2a) d/dA_x s(A).
    auto Vss = [&](double ax, double bz) {
        double AA[3] = {ax, A[1], A[2]}, BB[3] = {B[0], B[1], bz};
        return primitiveNuclear(s, al, AA, s, be, BB, C, 7.0);
    };
    auto Kss = [&](double ax, double bz) {
        double AA[3] = {ax, A[1], A[2]}, BB[3] = {B[0], B[1], bz};
        return primitiveKinetic(s, al, AA, s, be, BB);
    };
    auto Ess = [&](double ax, double bz) {
        double AA[3] = {ax, A[1], A[2]}, BB[3] = {B[0], B[1], bz};
        return primitiveERI(s, al, AA, s, be, BB, s, ga, C, s, de, D);
    };
    const double h = 5e-4;
    auto mixedFD = [&](auto f, double x0, double y0) {
        return (f(x0 + h, y0 + h) - f(x0 + h, y0 - h) - f(x0 - h, y0 + h) + f(x0 - h, y0 - h)) / (4.0 * h * h);
    };
    double nucPP = primitiveNuclear(px, al, A, pz, be, B, C, 7.0);
    double nucFD = mixedFD(Vss, A[0], B[2]) / (4.0 * al * be);
    check(relErr(nucPP, nucFD) < 1e-4, "nuclear p_x p_z = (4ab)^-1 d^2/dA_x dB_z V_ss", nucPP);
    double kinPP = primitiveKinetic(px, al, A, pz, be, B);
    double kinFD = mixedFD(Kss, A[0], B[2]) / (4.0 * al * be);
    check(relErr(kinPP, kinFD) < 1e-4, "kinetic p_x p_z = (4ab)^-1 d^2/dA_x dB_z T_ss", kinPP);
    double eriPP = primitiveERI(px, al, A, pz, be, B, s, ga, C, s, de, D);
    double eriFD = mixedFD(Ess, A[0], B[2]) / (4.0 * al * be);
    check(relErr(eriPP, eriFD) < 1e-4, "ERI (p_x p_z|s s) = (4ab)^-1 d^2/dA_x dB_z (ss|ss)", eriPP);

    // Contracted s-s dipole integral equals the Gaussian product centre times overlap.
    QDBasisFunction fa, fb;
    fa.center[0] = A[0]; fa.center[1] = A[1]; fa.center[2] = A[2];
    fa.prims.push_back({al, Ns});
    fb.center[0] = B[0]; fb.center[1] = B[1]; fb.center[2] = B[2];
    fb.prims.push_back({be, primitiveNorm(0, 0, 0, be)});
    double Sz = overlapIntegral(fa, fb);
    double Pz = (al * A[2] + be * B[2]) / (al + be);
    double Dz = dipoleIntegral(fa, fb, 2);
    check(std::fabs(Dz - Pz * Sz) < 1e-13, "dipoleIntegral <s_A|z|s_B> = P_z <s_A|s_B>", Dz);
}

// ---------------------------------------------------------------- C. STO-3G electronic structure
void testElectronicStructure() {
    std::printf("\n-- C. STO-3G basis, RHF (He, H2, LiH, H2O), observables and MP2 --\n");

    QDBasisSet bHe = moleculeHe(), bH2 = moleculeH2(1.4), bLiH = moleculeLiH(3.015), bH2O = moleculeH2OExperimental();
    check(bHe.nBasis() == 1 && bH2.nBasis() == 2 && bLiH.nBasis() == 6 && bH2O.nBasis() == 7,
          "STO-3G basis sizes He/H2/LiH/H2O = 1/2/6/7", (double)bH2O.nBasis());
    double selfErr = 0.0, symS = 0.0;
    for (int i = 0; i < bH2O.nBasis(); ++i)
        for (int j = 0; j < bH2O.nBasis(); ++j) {
            double s = overlapIntegral(bH2O.funcs[(size_t)i], bH2O.funcs[(size_t)j]);
            if (i == j) selfErr = std::max(selfErr, std::fabs(s - 1.0));
            double sj = overlapIntegral(bH2O.funcs[(size_t)j], bH2O.funcs[(size_t)i]);
            symS = std::max(symS, std::fabs(s - sj));
        }
    check(selfErr < 1e-10 && symS < 1e-13, "STO-3G H2O overlaps normalised and symmetric", std::max(selfErr, symS));

    // Free H atom: one-electron core Hamiltonian = STO-3G H energy.
    std::vector<QDAtom> hAtom(1);
    hAtom[0].Z = 1;
    QDBasisSet bH = makeSTO3GBasis(hAtom);
    MolecularIntegrals miH = computeIntegrals(bH);
    check(std::fabs(miH.Hcore[0] + 0.46658185) < 1e-7, "H atom STO-3G core energy -0.46658185 Ha", miH.Hcore[0]);
    check(std::fabs(miH.T[0] - 0.76003188) < 1e-6 && std::fabs(miH.Vne[0] + 1.22661373) < 1e-6,
          "H atom STO-3G kinetic 0.760032 / nuclear -1.226614 Ha", miH.Vne[0]);

    // He closed-shell RHF.
    RHFResult he = runRHF(bHe, 2);
    check(he.converged && !he.failed && he.iterations <= 4, "He STO-3G RHF converged", (double)he.iterations);
    check(std::fabs(he.totalEnergy + 2.80778396) < 1e-6, "He STO-3G RHF energy -2.80778396 Ha (lit.)", he.totalEnergy);
    check(std::fabs(he.orbitalEnergies[0] + 0.8760355) < 1e-5, "He 1s orbital energy -0.876036 Ha", he.orbitalEnergies[0]);
    check(he.diisErrorNorm < 1e-10, "He DIIS commutator error", he.diisErrorNorm);

    // H2 at R = 1.4 bohr (Szabo & Ostlund STO-3G benchmark).
    RHFResult h2 = runRHF(bH2, 2);
    check(h2.converged && h2.iterations <= 4, "H2 (R=1.4 bohr) RHF converged", (double)h2.iterations);
    check(std::fabs(h2.totalEnergy + 1.11671433) < 1e-6, "H2 RHF energy -1.11671433 Ha (lit.)", h2.totalEnergy);
    check(std::fabs(h2.electronicEnergy + 1.83100004) < 1e-6 &&
              std::fabs(h2.nuclearRepulsion - 1.0 / 1.4) < 1e-12,
          "H2 electronic -1.831000 / nuclear 0.714286 Ha", h2.nuclearRepulsion);
    check(std::fabs(h2.homo + 0.578203) < 1e-5 && std::fabs(h2.lumo - 0.670268) < 1e-5,
          "H2 orbital energies -0.578203 / +0.670268 Ha", h2.homo);
    check(std::fabs(overlapIntegral(bH2.funcs[0], bH2.funcs[1]) - 0.659318) < 1e-5,
          "H2 S(1s_A,1s_B) at R=1.4 = 0.659318", overlapIntegral(bH2.funcs[0], bH2.funcs[1]));
    check(orthonormalityError(h2) < 1e-10, "H2 MO orthonormality C^T S C = I", orthonormalityError(h2));
    check(idempotencyError(h2) < 1e-9 && std::fabs(tracePS(h2) - 2.0) < 1e-9,
          "H2 density idempotency and Tr(PS)=2", idempotencyError(h2));
    MP2Result h2mp = runMP2(h2);
    check(h2mp.ok && std::fabs(h2mp.eMP2 + 0.01315787) < 1e-7, "H2 MP2 correlation -0.01315787 Ha", h2mp.eMP2);
    check(std::fabs(h2mp.eOppositeSpin - h2mp.eMP2) < 1e-12 && std::fabs(h2mp.eSameSpin) < 1e-12 &&
              h2mp.pairCount == 1 && std::fabs(h2mp.eTotal - (h2.totalEnergy + h2mp.eMP2)) < 1e-12,
          "H2 MP2 opposite-spin only, pairCount=1", h2mp.eSameSpin);
    {
        std::vector<double> mo = transformERIToMO(h2.ERI, h2.moCoefficients, 2);
        double v0101 = mo[(((0 * 2 + 1) * 2 + 0) * 2 + 1)];
        double gap = h2.orbitalEnergies[1] - h2.orbitalEnergies[0];
        double analytic = -v0101 * v0101 / (2.0 * gap);
        check(std::fabs(analytic - h2mp.eMP2) < 1e-12, "H2 MP2 = -(01|01)^2/(2 gap) from MO transform", analytic);
    }

    // H2O at experimental geometry: Szabo & Ostlund STO-3G reference.
    RHFResult w = runRHF(bH2O, 10);
    check(w.converged && !w.failed && w.iterations <= 12, "H2O STO-3G RHF converged (DIIS)", (double)w.iterations);
    check(std::fabs(w.totalEnergy + 74.9629) < 1e-4 && std::fabs(w.totalEnergy + 74.96292825) < 2e-6,
          "H2O STO-3G RHF energy -74.962928 Ha (lit. -74.9629)", w.totalEnergy);
    check(std::fabs(w.nuclearRepulsion - 9.19496485) < 1e-6, "H2O nuclear repulsion 9.194965 Ha", w.nuclearRepulsion);
    check(std::fabs(w.electronicEnergy + 84.15789310) < 1e-5, "H2O electronic energy -84.157893 Ha", w.electronicEnergy);
    check(std::fabs(w.homo + 0.391245) < 1e-4 && std::fabs(w.lumo - 0.605674) < 1e-4,
          "H2O HOMO -0.391245 / LUMO +0.605674 Ha", w.homo);
    // STO-3G H2O MO energies (a.u.): -20.2417, -1.2684, -0.6179, -0.4530, -0.3912, 0.6057, 0.7424.
    static const double epsLit[7] = {-20.2417, -1.2684, -0.6179, -0.4530, -0.3912, 0.6057, 0.7424};
    double epsMaxDiff = 0.0;
    for (int i = 0; i < 7; ++i) epsMaxDiff = std::max(epsMaxDiff, std::fabs(w.orbitalEnergies[(size_t)i] - epsLit[i]));
    check(epsMaxDiff < 2e-3, "H2O 7 MO energies match STO-3G reference table", epsMaxDiff);
    check(w.diisErrorNorm < 1e-10, "H2O DIIS commutator error at convergence", w.diisErrorNorm);
    check(orthonormalityError(w) < 1e-9, "H2O MO orthonormality C^T S C = I", orthonormalityError(w));
    check(idempotencyError(w) < 1e-7 && std::fabs(tracePS(w) - 10.0) < 1e-8,
          "H2O density idempotency and Tr(PS)=10", idempotencyError(w));

    auto mu = w.dipoleMoment();
    auto mq = w.mullikenCharges();
    check(std::fabs(mu[0]) < 1e-8 && std::fabs(mu[1]) < 1e-8 && std::fabs(mu[2] - 0.67898079) < 2e-4,
          "H2O dipole z = 0.678981 e*bohr", mu[2]);
    check(std::fabs(w.dipoleDebye() - 1.725797) < 5e-4, "H2O dipole magnitude 1.72580 Debye (STO-3G)", w.dipoleDebye());
    check(std::fabs(mq[0] + 0.3664) < 5e-3 && std::fabs(mq[1] - 0.1832) < 5e-3 &&
              std::fabs(mq[2] - 0.1832) < 5e-3 && std::fabs(mq[0] + mq[1] + mq[2]) < 1e-10,
          "H2O Mulliken charges O -0.3664, H +0.1832 (sum 0)", mq[0]);

    double rFar[3] = {0.0, 0.0, 20.0};
    double espFar = w.electrostaticPotential(rFar);
    double dipoleField = mu[2] / (20.0 * 20.0);
    check(relErr(espFar, dipoleField) < 0.02, "H2O ESP at z=20 bohr matches dipole/r^2 (quadrupole 0.9%)",
          espFar / dipoleField);
    double rO[3] = {0.0, 0.0, 0.0};
    check(w.electronDensity(rO) > 100.0 && w.electronDensity(rO) < 400.0,
          "H2O electron density at O nucleus (cusp region)", w.electronDensity(rO));

    // H2O MP2 correlation energy (STO-3G).
    MP2Result wmp = runMP2(w);
    check(wmp.ok && std::fabs(wmp.eMP2 + 0.03549264) < 1e-6 && wmp.eMP2 < 0.0,
          "H2O MP2 correlation -0.0354926 Ha", wmp.eMP2);
    check(std::fabs(wmp.eOppositeSpin + 0.03346752) < 1e-6 && std::fabs(wmp.eSameSpin + 0.00202512) < 1e-6,
          "H2O MP2 OS -0.0334675 / SS -0.0020251 Ha", wmp.eSameSpin);
    check(std::fabs(wmp.eMP2 - (wmp.eOppositeSpin + wmp.eSameSpin)) < 1e-12 &&
              std::fabs(wmp.eTotal - (w.totalEnergy + wmp.eMP2)) < 1e-12 && wmp.pairCount == 100,
          "H2O MP2 spin decomposition and total (100 pairs)", wmp.eTotal);
    check(std::fabs(wmp.eMP2 + 0.0355) < 5e-4 && std::fabs(wmp.eOppositeSpin) > std::fabs(wmp.eSameSpin),
          "H2O MP2 against literature -0.0355 Ha; opposite-spin dominates", wmp.eMP2);

    // SCF option variants.
    RHFOptions noDIIS;
    noDIIS.useDIIS = false;
    RHFResult wNoD = runRHF(bH2O, 10, noDIIS);
    check(wNoD.converged && wNoD.iterations > w.iterations && std::fabs(wNoD.totalEnergy - w.totalEnergy) < 1e-8,
          "H2O plain Roothaan (no DIIS) converges to same energy", (double)wNoD.iterations);
    RHFOptions damped;
    damped.damping = 0.5;
    RHFResult wDamp = runRHF(bH2O, 10, damped);
    check(wDamp.converged && std::fabs(wDamp.totalEnergy - w.totalEnergy) < 1e-8,
          "H2O damped SCF (damping=0.5) same energy", wDamp.totalEnergy);
    RHFOptions noStore;
    noStore.storeIntegrals = false;
    RHFResult wNS = runRHF(bH2O, 10, noStore);
    check(wNS.S.empty() && wNS.ERI.empty() && std::fabs(wNS.totalEnergy - w.totalEnergy) < 1e-9 &&
              std::fabs(wNS.mullikenCharges()[0] - mq[0]) < 1e-8,
          "storeIntegrals=false skips copies; Mulliken recomputed", wNS.totalEnergy);
    MolecularIntegrals miW = computeIntegrals(bH2O);
    RHFResult wMI = runRHFWithIntegrals(miW, bH2O, 10);
    check(std::fabs(wMI.totalEnergy - w.totalEnergy) < 1e-10 &&
              std::fabs(wMI.nuclearRepulsion - w.nuclearRepulsion) < 1e-12,
          "runRHFWithIntegrals matches runRHF", wMI.totalEnergy);
    RHFResult odd = runRHF(bH2O, 9);
    check(odd.failed && !odd.converged, "odd electron count rejected by closed-shell RHF", 0.0);

    // LiH at R = 3.015 bohr.
    RHFResult lih = runRHF(bLiH, 4);
    check(lih.converged && lih.iterations <= 15, "LiH (R=3.015 bohr) RHF converged", (double)lih.iterations);
    check(std::fabs(lih.totalEnergy + 7.8620) < 1e-3 && std::fabs(lih.totalEnergy + 7.86200927) < 2e-6,
          "LiH STO-3G RHF energy -7.862009 Ha (lit. -7.8620)", lih.totalEnergy);
    check(std::fabs(lih.homo + 0.285656) < 1e-4 && std::fabs(lih.lumo - 0.078257) < 1e-4,
          "LiH HOMO -0.285656 / LUMO +0.078257 Ha", lih.homo);
    check(std::fabs(lih.orbitalEnergies[3] - lih.orbitalEnergies[4]) < 1e-6 &&
              std::fabs(lih.orbitalEnergies[3] - 0.163939) < 1e-4,
          "LiH degenerate pi orbitals 0.163939 Ha", lih.orbitalEnergies[3]);
    auto muLi = lih.dipoleMoment();
    auto mqLi = lih.mullikenCharges();
    check(lih.dipoleDebye() > 4.8 && lih.dipoleDebye() < 4.9 && std::fabs(muLi[2] + 1.91113) < 2e-3,
          "LiH dipole moment 4.8576 Debye (z = -1.91113 a.u.)", lih.dipoleDebye());
    check(std::fabs(mqLi[0] + mqLi[1]) < 1e-10 && std::fabs(mqLi[0] + 0.0161) < 2e-3,
          "LiH Mulliken charges sum 0 (Li -0.0161, H +0.0161)", mqLi[0]);
    check(orthonormalityError(lih) < 1e-8 && tracePS(lih) > 3.99999 && tracePS(lih) < 4.00001,
          "LiH MO orthonormality and Tr(PS)=4", orthonormalityError(lih));
}

// ---------------------------------------------------------------- D. bond scans
void testBondScans() {
    std::printf("\n-- D. bond-length scans (H2 with MP2, LiH) --\n");
    BondScanResult h2 = scanH2Bond(0.8, 4.0, 33, true);
    bool allConv = (int)h2.points.size() == 33;
    double discreteMin = 1e30;
    int minIdx = -1;
    for (size_t i = 0; i < h2.points.size(); ++i) {
        if (!h2.points[i].converged) allConv = false;
        if (h2.points[i].totalEnergy < discreteMin) { discreteMin = h2.points[i].totalEnergy; minIdx = (int)i; }
    }
    check(allConv && h2.hasMinimum && h2.minimumIndex == minIdx, "H2 scan 33/33 RHF points converged, minimum bracketed",
          (double)h2.minimumIndex);
    check(std::fabs(h2.rEquilibriumBohr - 1.347657) < 0.01 && std::fabs(h2.rEquilibriumAngstrom - 0.71315) < 0.005,
          "H2 STO-3G equilibrium R_e = 1.3477 bohr = 0.71315 A", h2.rEquilibriumAngstrom);
    check(h2.energyAtMinimum < discreteMin - 1e-6, "H2 parabolic refinement lowers sampled minimum",
          h2.energyAtMinimum - discreteMin);
    check(std::fabs(h2.eSeparatedAtoms + 0.93316370) < 1e-7, "H2 separated atoms = 2*E(H) = -0.93316370 Ha",
          h2.eSeparatedAtoms);
    check(std::fabs(h2.bindingEnergy - 0.18446763) < 2e-3 && std::fabs(h2.bindingEnergyEv - 5.01962) < 0.05,
          "H2 STO-3G binding energy 5.02 eV vs separated H atoms", h2.bindingEnergyEv);
    const BondScanPoint& hp = h2.points[(size_t)h2.minimumIndex];
    check(hp.mp2Correlation < 0.0 && hp.mp2Energy < hp.totalEnergy && std::fabs(hp.mp2Correlation + 0.011971) < 5e-4,
          "H2 MP2 lowers minimum (correlation ~ -0.0120 Ha at grid point)", hp.mp2Correlation);

    BondScanResult lih = scanLiHBond(1.8, 6.0, 33, false);
    bool liConv = (int)lih.points.size() == 33;
    for (const auto& p : lih.points) if (!p.converged) liConv = false;
    check(liConv && lih.hasMinimum, "LiH scan 33/33 RHF points converged", (double)lih.points.size());
    check(std::fabs(lih.rEquilibriumBohr - 2.85937) < 0.03 && std::fabs(lih.rEquilibriumAngstrom - 1.5131) < 0.02,
          "LiH STO-3G equilibrium R_e = 2.8594 bohr = 1.5131 A", lih.rEquilibriumAngstrom);
    check(lih.energyAtMinimum < -7.86 && lih.energyAtMinimum > -7.87,
          "LiH minimum RHF energy -7.86339 Ha", lih.energyAtMinimum);
    check(std::fabs(lih.eSeparatedAtoms - lih.points.back().totalEnergy) < 1e-12 && lih.bindingEnergy > 0.0,
          "LiH scan reference at rMax (documented closed-shell reference)", lih.eSeparatedAtoms);
}

// ---------------------------------------------------------------- E. 1D TDSE
void testTDSE1D() {
    std::printf("\n-- E. 1D time-dependent Schrodinger equation --\n");

    // Free minimum-uncertainty Gaussian packet: Crank-Nicolson (n=2048).
    {
        int n = 2048;
        TDSE1D s;
        s.init(n, -80.0, 80.0);
        s.setGaussian(0.0, 2.0, 1.5);
        double E0 = s.totalEnergy();
        const double dt = 0.005;
        for (int k = 0; k < 400; ++k) s.stepCrankNicolson(dt);
        const double t = 2.0;
        double sig = freeGaussianWidth(2.0, t);
        check(std::fabs(s.norm() - 1.0) < 1e-10, "TDSE1D CN norm conservation (free packet)", s.norm() - 1.0);
        check(std::fabs(s.totalEnergy() - E0) < 1e-10, "TDSE1D CN energy conservation (free packet)",
              s.totalEnergy() - E0);
        check(relErr(s.width(), sig) < 1e-3, "TDSE1D CN free-packet width vs analytic", relErr(s.width(), sig));
        check(std::fabs(s.expectationX() - 3.0) / 3.0 < 5e-3, "TDSE1D CN packet centre = v t = 3.0",
              s.expectationX() - 3.0);
        int im = 0;
        double peak = 0.0;
        for (int i = 0; i < n; ++i) {
            double a = std::abs(s.psi()[(size_t)i]);
            if (a > peak) { peak = a; im = i; }
        }
        double rho = std::norm(s.psi()[(size_t)im]);
        double rhoA = freeGaussianDensity1D(s.x(im), 0.0, 2.0, 1.5, t);
        check(relErr(rho, rhoA) < 2e-3, "TDSE1D CN peak density vs analytic free Gaussian", relErr(rho, rhoA));
        check(std::fabs(s.expectationP() - 1.5) < 0.01, "TDSE1D CN canonical momentum <p> = 1.5",
              s.expectationP() - 1.5);
    }

    // Second-order spatial convergence of CN width error (n=512 vs n=1024).
    {
        double errs[2] = {0.0, 0.0};
        int ns[2] = {512, 1024};
        for (int k = 0; k < 2; ++k) {
            TDSE1D s;
            s.init(ns[k], -80.0, 80.0);
            s.setGaussian(0.0, 2.0, 1.5);
            for (int j = 0; j < 400; ++j) s.stepCrankNicolson(0.005);
            errs[k] = std::fabs(s.width() - freeGaussianWidth(2.0, 2.0));
        }
        double ratio = errs[0] / std::max(errs[1], 1e-300);
        check(ratio > 3.0 && errs[1] < errs[0], "TDSE1D CN width error converges ~4x (2nd order)", ratio);
    }

    // Split-operator FFT propagation (n=1024 power of two).
    {
        int n = 1024;
        TDSE1D s;
        s.init(n, -80.0, 80.0);
        s.setGaussian(0.0, 2.0, 1.5);
        double E0 = s.totalEnergy();
        for (int k = 0; k < 400; ++k) s.stepSplitOperator(0.005);
        double sig = freeGaussianWidth(2.0, 2.0);
        check(std::fabs(s.norm() - 1.0) < 1e-9, "TDSE1D split-operator norm conservation", s.norm() - 1.0);
        check(std::fabs(s.totalEnergy() - E0) < 1e-8, "TDSE1D split-operator energy conservation",
              s.totalEnergy() - E0);
        check(relErr(s.width(), sig) < 1e-5, "TDSE1D split-operator width exact vs analytic", relErr(s.width(), sig));
        check(std::fabs(s.expectationX() - 3.0) < 1e-5, "TDSE1D split-operator centre = 3.0",
              s.expectationX() - 3.0);
    }

    // Split-operator with non-power-of-two grid exercises the direct-DFT fallback.
    {
        int n = 300;
        TDSE1D s;
        s.init(n, -30.0, 30.0);
        s.setGaussian(0.0, 2.0, 0.5);
        for (int k = 0; k < 100; ++k) s.stepSplitOperator(0.005);
        double sig = freeGaussianWidth(2.0, 0.5);
        check(std::fabs(s.norm() - 1.0) < 1e-9 && relErr(s.width(), sig) < 1e-5 &&
                  std::fabs(s.expectationX() - 0.25) < 1e-5,
              "TDSE1D split-operator non-power-of-2 FFT fallback", relErr(s.width(), sig));
    }

    // Harmonic oscillator coherent state: period T = 2 pi (omega = 1, atomic units).
    {
        int n = 512;
        TDSE1D s;
        s.init(n, -20.0, 20.0);
        s.setPotential([](double x) { return 0.5 * x * x; });
        s.setGaussian(1.5, 1.0 / std::sqrt(2.0), 0.0);
        double E0 = s.totalEnergy();
        check(std::fabs(E0 - 1.625) < 2e-3, "HO coherent-state energy = 1/2 + x0^2/2 = 1.625", E0);
        for (int k = 0; k < 628; ++k) s.stepCrankNicolson(0.005);
        check(std::fabs(s.expectationX() + 1.5) < 3e-3, "HO coherent state at T/2: <x> = -1.5", s.expectationX());
        check(std::fabs(s.norm() - 1.0) < 1e-9, "HO CN norm conservation", s.norm() - 1.0);

        TDSE1D f;
        f.init(n, -20.0, 20.0);
        f.setPotential([](double x) { return 0.5 * x * x; });
        f.setGaussian(1.5, 1.0 / std::sqrt(2.0), 0.0);
        double Ef = f.totalEnergy();
        for (int k = 0; k < 1257; ++k) f.stepCrankNicolson(0.005);
        check(std::fabs(f.expectationX() - 1.5) < 3e-3 && std::fabs(f.expectationP()) < 0.03,
              "HO coherent state at T ~ 2 pi: <x> = 1.5, <p> = 0", f.expectationX());
        check(std::fabs(f.totalEnergy() - Ef) < 1e-9, "HO CN energy conservation over one period",
              f.totalEnergy() - Ef);

        TDSE1D sp;
        sp.init(n, -20.0, 20.0);
        sp.setPotential([](double x) { return 0.5 * x * x; });
        sp.setGaussian(1.5, 1.0 / std::sqrt(2.0), 0.0);
        double Es = sp.totalEnergy();
        for (int k = 0; k < 628; ++k) sp.stepSplitOperator(0.005);
        check(std::fabs(sp.expectationX() + 1.5) < 1e-3 && std::fabs(sp.totalEnergy() - Es) < 1e-6,
              "HO split-operator at T/2: <x> = -1.5", sp.expectationX());
    }

    // Imaginary-time ground state of the harmonic oscillator.
    {
        int n = 512;
        TDSE1D g;
        g.init(n, -15.0, 15.0);
        g.setPotential([](double x) { return 0.5 * x * x; });
        g.setGaussian(0.4, 1.0, 0.0);
        for (int it = 0; it < 2500; ++it) g.stepImaginaryTime(0.02);
        check(relErr(g.totalEnergy(), 0.5) < 5e-4, "HO imaginary-time ground energy = 0.5", g.totalEnergy());
        check(relErr(g.width(), std::sqrt(0.5)) < 5e-4, "HO ground-state width = 1/sqrt(2)", g.width());
        double num = 0.0;
        const double nf = std::pow(PI, -0.25);
        for (int i = 0; i < n; ++i) num += nf * std::exp(-0.5 * g.x(i) * g.x(i)) * g.psi()[(size_t)i].real();
        double overlap = num * g.dx();
        check(overlap > 0.9999 && std::fabs(g.norm() - 1.0) < 1e-9, "HO ground state matches analytic Gaussian",
              overlap);
    }

    // Imaginary-time ground state of the infinite well [0,1]: E1 = pi^2/2.
    {
        int n = 201;
        TDSE1D g;
        g.init(n, 0.0, 1.0);
        g.setPotential(std::vector<double>((size_t)n, 0.0));
        g.setGaussian(0.5, 0.15, 0.0);
        for (int it = 0; it < 8000; ++it) g.stepImaginaryTime(0.002);
        double Eex = PI * PI / 2.0;
        double wEx = std::sqrt(1.0 / 12.0 - 1.0 / (2.0 * PI * PI));
        check(relErr(g.kineticEnergy(), Eex) < 1e-4, "1D box imaginary-time E1 = pi^2/2", g.kineticEnergy());
        check(relErr(g.width(), wEx) < 1e-3, "1D box ground-state width", g.width());
        check(std::fabs(g.norm() - 1.0) < 1e-9 && std::abs(g.psi()[0]) == 0.0 && std::abs(g.psi()[n - 1]) == 0.0,
              "1D box ground state normalised with Dirichlet endpoints", g.norm());
    }

    // Imaginary-time stability guard for negative potentials and bad dtau.
    {
        TDSE1D g;
        g.init(101, -5.0, 5.0);
        g.setPotential(std::vector<double>(101, -2.0));
        g.setGaussian(0.0, 1.0, 0.0);
        bool ok1 = g.stepImaginaryTime(0.5);
        bool ok2 = g.stepImaginaryTime(2.0);
        bool ok0 = g.stepImaginaryTime(0.0);
        check(ok1 && !ok2 && !ok0 && std::fabs(g.norm() - 1.0) < 1e-9,
              "imaginary-time CN stability guard (dtau |Vmin|/2hbar < 1)", ok1 ? 1.0 : 0.0);
    }

    // Constant electric force from linear potential V = -F x (F = 0.5): <x> = F t^2 / 2.
    {
        int n = 1024;
        TDSE1D s;
        s.init(n, -100.0, 100.0);
        s.setGaussian(0.0, 3.0, 0.0);
        s.setPotential([](double x) { return -0.5 * x; });
        double E0 = s.totalEnergy();
        for (int k = 0; k < 400; ++k) s.stepCrankNicolson(0.005);
        check(std::fabs(s.expectationX() - 1.0) < 0.01, "linear potential V=-0.5x: <x>(t=2) = 1.0",
              s.expectationX());
        check(std::fabs(s.totalEnergy() - E0) < 1e-10 && std::fabs(s.norm() - 1.0) < 1e-10,
              "linear potential CN energy/norm conservation", s.totalEnergy() - E0);
    }

    // Uniform vector potential A = 1 (q = 1, k0 = 0): velocity <p - qA>/m = -1, canonical <p> = 0.
    {
        int n = 1024;
        TDSE1D s;
        s.init(n, -80.0, 80.0);
        s.setGaussian(0.0, 2.0, 0.0);
        s.setVectorPotential(std::vector<double>((size_t)n, 1.0));
        double E0 = s.totalEnergy();
        for (int k = 0; k < 400; ++k) s.stepCrankNicolson(0.005);
        check(std::fabs(s.expectationX() + 2.0) < 0.03, "1D CN uniform A=1: <x>(t=2) = -2", s.expectationX());
        check(std::fabs(s.expectationKineticMomentum() + 1.0) < 0.02, "1D CN covariant momentum <p - qA> = -1",
              s.expectationKineticMomentum());
        check(std::fabs(s.expectationP()) < 0.01 && std::fabs(s.norm() - 1.0) < 1e-10 &&
                  std::fabs(s.totalEnergy() - E0) < 1e-10,
              "1D CN uniform A: canonical <p> = 0, norm and energy conserved", s.expectationP());

        TDSE1D sp;
        sp.init(n, -80.0, 80.0);
        sp.setGaussian(0.0, 2.0, 0.0);
        sp.setVectorPotential(std::vector<double>((size_t)n, 1.0));
        for (int k = 0; k < 400; ++k) sp.stepSplitOperator(0.005);
        check(std::fabs(sp.expectationX() + 2.0) < 1e-4 && std::fabs(sp.expectationP()) < 1e-5,
              "1D split-operator uniform A=1: <x> = -2, canonical <p> = 0", sp.expectationX());
        check(std::fabs(sp.expectationKineticMomentum() + 1.0) < 0.02 && std::fabs(sp.norm() - 1.0) < 1e-9,
              "1D split-operator kinetic momentum <p - qA> = -1", sp.expectationKineticMomentum());
    }

    // Complex absorbing potential: CN and split-operator.
    {
        int n = 801;
        TDSE1D a, b;
        a.init(n, -40.0, 40.0);
        b.init(n, -40.0, 40.0);
        a.setGaussian(20.0, 2.0, 2.0);
        b.setGaussian(20.0, 2.0, 2.0);
        a.setAbsorbingLayer(0.15, 5.0);
        for (int k = 0; k < 600; ++k) {
            a.stepCrankNicolson(0.02);
            b.stepCrankNicolson(0.02);
        }
        double maxLeft = 0.0;
        for (int i = 0; i < n; ++i)
            if (a.x(i) < 10.0) maxLeft = std::max(maxLeft, std::abs(a.psi()[(size_t)i]));
        check(a.norm() < 0.01 && b.norm() > 0.999, "1D CN CAP absorbs packet (norm < 1% vs no-CAP 1)",
              a.norm());
        check(maxLeft < 5e-4, "1D CN CAP reflection amplitude left of layer < 5e-4", maxLeft);
        a.clearAbsorbingLayer();
        check(std::fabs(a.absorbingPotential()[n / 2]) < 1e-15, "clearAbsorbingLayer zeroes W", 0.0);
    }
    {
        int n = 512;
        TDSE1D a, b;
        a.init(n, -40.0, 40.0);
        b.init(n, -40.0, 40.0);
        a.setGaussian(-10.0, 2.0, 10.0);
        b.setGaussian(-10.0, 2.0, 10.0);
        a.setAbsorbingLayer(0.15, 5.0);
        for (int k = 0; k < 500; ++k) {
            a.stepSplitOperator(0.01);
            b.stepSplitOperator(0.01);
        }
        check(a.norm() < 0.1 && b.norm() > 0.7 && a.norm() < 0.1 * b.norm(),
              "1D split-operator CAP absorbs fast packet", a.norm());
    }
}

// ---------------------------------------------------------------- F. 2D TDSE
void testTDSE2D() {
    std::printf("\n-- F. 2D time-dependent Schrodinger equation --\n");

    // 2D free Gaussian packet, Crank-Nicolson (Strang directional sweeps).
    {
        int n = 128;
        TDSE2D s;
        s.init(n, n, -20.0, 20.0, -20.0, 20.0);
        s.setGaussian(0.0, 0.0, 2.0, 1.0, 0.5);
        double E0 = s.totalEnergy();
        for (int k = 0; k < 200; ++k) s.stepCrankNicolson(0.005);
        double sig = freeGaussianWidth(2.0, 1.0);
        check(std::fabs(s.norm() - 1.0) < 1e-10 && std::fabs(s.totalEnergy() - E0) < 1e-10,
              "TDSE2D CN norm and energy conservation", std::max(std::fabs(s.norm() - 1.0), std::fabs(s.totalEnergy() - E0)));
        check(relErr(s.widthX(), sig) < 2e-3 && relErr(s.widthY(), sig) < 2e-3,
              "TDSE2D CN isotropic width vs analytic", relErr(s.widthX(), sig));
        check(std::fabs(s.expectationX() - 1.0) < 0.03 && std::fabs(s.expectationY() - 0.5) < 0.01,
              "TDSE2D CN packet centre (0.981, 0.496) ~ (1.0, 0.5)", s.expectationX());
    }
    {
        int n = 128;
        TDSE2D s;
        s.init(n, n, -20.0, 20.0, -20.0, 20.0);
        s.setGaussian(0.0, 0.0, 2.0, 1.0, 0.5);
        double E0 = s.totalEnergy();
        for (int k = 0; k < 200; ++k) s.stepSplitOperator(0.005);
        double sig = freeGaussianWidth(2.0, 1.0);
        check(std::fabs(s.norm() - 1.0) < 1e-9 && std::fabs(s.totalEnergy() - E0) < 1e-8,
              "TDSE2D split-operator norm and energy conservation", std::fabs(s.totalEnergy() - E0));
        check(relErr(s.widthX(), sig) < 1e-5 && relErr(s.widthY(), sig) < 1e-5 &&
                  std::fabs(s.expectationX() - 1.0) < 1e-4 && std::fabs(s.expectationY() - 0.5) < 1e-4,
              "TDSE2D split-operator free packet exact width and centre", relErr(s.widthX(), sig));
    }

    // 2D uniform vector potential Ax = 1: drift -t along x.
    {
        int n = 128;
        TDSE2D s;
        s.init(n, n, -20.0, 20.0, -20.0, 20.0);
        s.setGaussian(0.0, 0.0, 2.0, 0.0, 0.0);
        std::vector<double> ax((size_t)n * n, 1.0), ay((size_t)n * n, 0.0);
        s.setVectorPotential(ax, ay);
        for (int k = 0; k < 200; ++k) s.stepCrankNicolson(0.005);
        check(std::fabs(s.expectationX() + 1.0) < 0.03 && std::fabs(s.expectationY()) < 1e-3 &&
                  std::fabs(s.norm() - 1.0) < 1e-10,
              "TDSE2D CN uniform A=(1,0): <x> = -1, <y> = 0", s.expectationX());
    }

    // 2D harmonic oscillator coherent state under CN (omega = 1, period 2 pi).
    {
        int n = 64;
        TDSE2D s;
        s.init(n, n, -8.0, 8.0, -8.0, 8.0);
        s.setPotential([](double x, double y) { return 0.5 * (x * x + y * y); });
        double sig = 1.0 / std::sqrt(2.0);
        std::vector<std::complex<double>> psi((size_t)n * n);
        for (int iy = 0; iy < n; ++iy)
            for (int ix = 0; ix < n; ++ix) {
                double x = s.x(ix), y = s.y(iy);
                psi[(size_t)iy * n + ix] = std::exp(-((x - 1.0) * (x - 1.0) + y * y) / (4.0 * sig * sig));
            }
        s.setWavefunction(psi);
        s.normalize();
        double E0 = s.totalEnergy();
        for (int k = 0; k < 628; ++k) s.stepCrankNicolson(0.01);
        check(std::fabs(s.expectationX() - 1.0) < 0.01 && std::fabs(s.expectationY()) < 0.01,
              "TDSE2D CN harmonic coherent state returns to x=1 at T~2pi", s.expectationX());
        check(std::fabs(s.totalEnergy() - E0) < 1e-6 && std::fabs(s.norm() - 1.0) < 1e-9,
              "TDSE2D CN harmonic energy and norm conservation", s.totalEnergy() - E0);
    }

    // 2D imaginary-time ground state of the square box [0,1]^2: E = pi^2.
    {
        int n = 65;
        TDSE2D g;
        g.init(n, n, 0.0, 1.0, 0.0, 1.0);
        g.setPotential(std::vector<double>((size_t)n * n, 0.0));
        std::vector<std::complex<double>> psi((size_t)n * n);
        for (int iy = 0; iy < n; ++iy)
            for (int ix = 0; ix < n; ++ix) {
                double x = ix / 64.0, y = iy / 64.0;
                psi[(size_t)iy * n + ix] = std::exp(-((x - 0.4) * (x - 0.4) + (y - 0.6) * (y - 0.6)) / 0.02);
            }
        g.setWavefunction(psi);
        for (int it = 0; it < 600; ++it) g.stepImaginaryTime(0.002);
        double wEx = std::sqrt(1.0 / 12.0 - 1.0 / (2.0 * PI * PI));
        check(relErr(g.totalEnergy(), PI * PI) < 3e-4, "2D box imaginary-time E11 = pi^2 = 9.869604", g.totalEnergy());
        check(relErr(g.widthX(), wEx) < 1e-3 && relErr(g.widthY(), wEx) < 1e-3,
              "2D box ground-state width 0.180756", g.widthX());
        check(std::fabs(g.expectationX() - 0.5) < 1e-3 && std::fabs(g.expectationY() - 0.5) < 1e-3,
              "2D box ground state centred at (0.5,0.5) from asymmetric start", g.expectationX());
        check(std::fabs(g.norm() - 1.0) < 1e-9 && std::abs(g.psi()[0]) == 0.0 &&
                  std::abs(g.psi()[(size_t)n * n - 1]) == 0.0,
              "2D box ground state normalised with Dirichlet corners", g.norm());
    }

    // 2D imaginary-time harmonic oscillator ground state: E0 = omega = 1.
    {
        int n = 65;
        TDSE2D g;
        g.init(n, n, -8.0, 8.0, -8.0, 8.0);
        g.setPotential([](double x, double y) { return 0.5 * (x * x + y * y); });
        std::vector<std::complex<double>> psi((size_t)n * n);
        for (int iy = 0; iy < n; ++iy)
            for (int ix = 0; ix < n; ++ix) {
                double x = g.x(ix), y = g.y(iy);
                psi[(size_t)iy * n + ix] = std::exp(-((x - 0.3) * (x - 0.3) + (y + 0.2) * (y + 0.2)) / 4.0);
            }
        g.setWavefunction(psi);
        for (int it = 0; it < 1200; ++it) g.stepImaginaryTime(0.01);
        check(relErr(g.totalEnergy(), 1.0) < 6e-3, "2D HO imaginary-time ground energy ~ 1.0", g.totalEnergy());
        check(relErr(g.widthX(), 1.0 / std::sqrt(2.0)) < 6e-3 && relErr(g.widthY(), 1.0 / std::sqrt(2.0)) < 6e-3,
              "2D HO ground-state width ~ 0.7071", g.widthX());
        check(std::fabs(g.expectationX()) < 0.01 && std::fabs(g.expectationY()) < 0.01 &&
                  std::fabs(g.norm() - 1.0) < 1e-9,
              "2D HO ground state centred at origin", g.expectationX());
    }

    // Gauge invariance of the 2D imaginary-time ground state with uniform Ax.
    {
        double E[2] = {0.0, 0.0};
        for (int ia = 0; ia < 2; ++ia) {
            int n = 41;
            TDSE2D g;
            g.init(n, n, 0.0, 1.0, 0.0, 1.0);
            g.setPotential(std::vector<double>((size_t)n * n, 0.0));
            if (ia == 1) {
                std::vector<double> ax((size_t)n * n, 1.0), ay((size_t)n * n, 0.0);
                g.setVectorPotential(ax, ay);
            }
            std::vector<std::complex<double>> psi((size_t)n * n);
            for (int iy = 0; iy < n; ++iy)
                for (int ix = 0; ix < n; ++ix) {
                    double x = ix / 40.0, y = iy / 40.0;
                    psi[(size_t)iy * n + ix] = std::exp(-((x - 0.4) * (x - 0.4) + (y - 0.6) * (y - 0.6)) / 0.05);
                }
            g.setWavefunction(psi);
            for (int it = 0; it < 2000; ++it) g.stepImaginaryTime(0.002);
            E[ia] = g.totalEnergy();
        }
        check(std::fabs(E[0] - E[1]) < 1e-8 && E[0] > 9.8 && E[0] < 9.9,
              "2D IM box ground energy gauge invariant under uniform Ax=1", std::fabs(E[0] - E[1]));
    }

    // 2D absorbing layers (CN and split-operator).
    {
        int n = 97;
        TDSE2D a, b;
        a.init(n, n, -20.0, 20.0, -20.0, 20.0);
        b.init(n, n, -20.0, 20.0, -20.0, 20.0);
        a.setGaussian(10.0, 0.0, 2.0, 2.0, 0.0);
        b.setGaussian(10.0, 0.0, 2.0, 2.0, 0.0);
        a.setAbsorbingLayer(0.2, 10.0);
        for (int k = 0; k < 334; ++k) {
            a.stepCrankNicolson(0.015);
            b.stepCrankNicolson(0.015);
        }
        check(a.norm() < 0.05 && b.norm() > 0.999 && a.norm() < 0.05 * b.norm(),
              "TDSE2D CN absorbing layer removes outgoing packet", a.norm());
    }
    {
        int n = 128;
        TDSE2D a, b;
        a.init(n, n, -20.0, 20.0, -20.0, 20.0);
        b.init(n, n, -20.0, 20.0, -20.0, 20.0);
        a.setGaussian(10.0, 0.0, 2.0, 2.0, 0.0);
        b.setGaussian(10.0, 0.0, 2.0, 2.0, 0.0);
        a.setAbsorbingLayer(0.15, 5.0);
        for (int k = 0; k < 600; ++k) {
            a.stepSplitOperator(0.01);
            b.stepSplitOperator(0.01);
        }
        check(a.norm() < 0.05 && b.norm() > 0.9 && a.norm() < 0.1 * b.norm(),
              "TDSE2D split-operator absorbing layer removes outgoing packet", a.norm());
    }
}

} // namespace

int main() {
    auto t0 = std::chrono::steady_clock::now();
    std::printf("=== Quantum dynamics + STO-3G electronic structure verification suite ===\n");
    testLinearAlgebraAndHelpers();
    testBoysAndIntegrals();
    testElectronicStructure();
    testBondScans();
    testTDSE1D();
    testTDSE2D();
    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("\n=== SUMMARY: %d passed, %d failed (%.2f s) ===\n", gPass, gFail, elapsed);
    return gFail ? 1 : 0;
}
