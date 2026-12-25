// Quantitative verification suite for the 3D Maxwell Yee FDTD solver.
// Build: zig c++ -std=c++20 -O2 -Wall -Wextra -I src tools/physics/maxwell3d_test.cpp src/physics/engine/maxwell3d.cpp -o build/maxwell3d_test.exe
#include "physics/engine/maxwell3d.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

using namespace tl::phys;

namespace {
int gPass = 0, gFail = 0;
constexpr double PI = 3.14159265358979323846;

void check(bool ok, const std::string& name, double value = 0.0, const std::string& unit = "") {
    if (ok) {
        ++gPass;
        std::printf("[PASS] %-52s % .6e %s\n", name.c_str(), value, unit.c_str());
    } else {
        ++gFail;
        std::printf("[FAIL] %-52s % .6e %s\n", name.c_str(), value, unit.c_str());
    }
}

MaxwellConfig cfg1D(int nx, int ny = 4, int nz = 4, double dx = 1.0e-3, bool cpml = true, int cpmlCells = 12) {
    MaxwellConfig c;
    c.nx = nx; c.ny = ny; c.nz = nz;
    c.dx = c.dy = c.dz = dx;
    c.cpmlEnabled = cpml;
    c.cpmlCells = cpmlCells;
    c.cpmlAxes = 1; // x only
    c.bcYMin = c.bcYMax = MaxwellBoundary::PEC; // E_y normal allowed, uniform plane wave
    c.bcZMin = c.bcZMax = MaxwellBoundary::PMC; // E_y tangential allowed, H_z normal
    c.bcXMin = c.bcXMax = MaxwellBoundary::PEC;
    return c;
}

std::pair<double, int> tracePeak(const std::vector<double>& v, int n0 = 0, int n1 = -1) {
    if (n1 < 0) n1 = static_cast<int>(v.size());
    double m = 0.0; int idx = n0;
    for (int n = n0; n < n1; ++n) {
        const double a = std::abs(v[static_cast<size_t>(n)]);
        if (a > m) { m = a; idx = n; }
    }
    return {v[static_cast<size_t>(idx)], idx};
}

std::vector<double> localExtrema(const std::vector<double>& v, double threshold) {
    std::vector<double> out;
    for (size_t i = 1; i + 1 < v.size(); ++i) {
        if (std::abs(v[i]) > std::abs(v[i - 1]) && std::abs(v[i]) >= std::abs(v[i + 1]) &&
            std::abs(v[i]) > threshold) {
            out.push_back(v[i]);
        }
    }
    return out;
}

// ---------------------------------------------------------------- 1. vacuum wave, Poynting, CPML
void testVacuumWavePoyntingCpml() {
    MaxwellConfig cfg = cfg1D(120, 8, 8, 1.0e-3, true, 10);
    MaxwellSolver s(cfg);
    const double dt = s.timeStep();
    const int isrc = 30, p1 = 55, p2 = 85;
    const int jm = cfg.ny / 2, km = cfg.nz / 2;
    std::vector<double> v1, v2;
    double maxEy = 0.0, maxHz = 0.0, sumEH = 0.0, sumE2 = 0.0, sumH2 = 0.0;
    for (int n = 0; n < 360; ++n) {
        s.clearSources();
        const double t = n * dt;
        const double t0 = 40.0 * dt, tau = 12.0 * dt;
        const double pulse = std::exp(-((t - t0) * (t - t0)) / (tau * tau));
        for (int j = 0; j < cfg.ny; ++j)
            for (int k = 0; k <= cfg.nz; ++k) s.Jy(isrc, j, k) = pulse;
        s.step();
        v1.push_back(s.Ey(p1, jm, km));
        v2.push_back(s.Ey(p2, jm, km));
        const double ey = s.Ey(p1, jm, km);
        const double hz = s.Hz(p1, jm, km);
        maxEy = std::max(maxEy, std::abs(ey));
        maxHz = std::max(maxHz, std::abs(hz));
        sumEH += ey * hz; sumE2 += ey * ey; sumH2 += hz * hz;
    }
    auto pk1 = tracePeak(v1);
    auto pk2 = tracePeak(v2);
    const double dist = (p2 - p1) * cfg.dx;
    const double tof = (pk2.second - pk1.second) * dt;
    const double cMeas = dist / tof;
    const double relErr = std::abs(cMeas - MaxwellSolver::c0) / MaxwellSolver::c0;
    check(relErr < 0.03, "vacuum plane-wave speed vs CODATA c0", relErr * 100.0, "% err");
    std::printf("       c_meas=%.6e m/s c0=%.6e m/s tof=%.3e s\n", cMeas, MaxwellSolver::c0, tof);

    const double eta0 = std::sqrt(MaxwellSolver::mu0 / MaxwellSolver::eps0);
    const double etaMeas = maxEy / maxHz;
    const double etaErr = std::abs(etaMeas - eta0) / eta0;
    const double corr = sumEH / std::sqrt(std::max(1e-300, sumE2 * sumH2));
    check(etaErr < 0.02, "plane-wave E/H impedance vs eta0 (376.73 Ohm)", etaErr * 100.0, "% err");
    check(corr > 0.9, "Poynting E x H correlation positive (+x)", corr, "corr");
    std::printf("       eta_meas=%.4f Ohm eta0=%.4f Ohm maxEy=%.4e maxHz=%.4e\n", etaMeas, eta0, maxEy, maxHz);

    double late = 0.0;
    for (int n = 220; n < 360; ++n) late = std::max(late, std::abs(v1[static_cast<size_t>(n)]));
    const double reflRatio = late / std::abs(pk1.first);
    const double reflDb = 20.0 * std::log10(std::max(reflRatio, 1e-16));
    check(reflDb < -40.0, "CPML reflection suppression (late max / incident)", reflDb, "dB");
    std::printf("       late=%.4e peak=%.4e reflRatio=%.3e\n", late, pk1.first, reflRatio);
}

// ---------------------------------------------------------------- 2. Fresnel dielectric interface
void testFresnelDielectric() {
    MaxwellConfig cfg = cfg1D(220, 8, 8, 1.0e-3, true, 12);
    MaxwellSolver s(cfg);
    MaxwellMaterial diel;
    diel.name = "n2_dielectric";
    diel.epsR = 4.0; diel.muR = 1.0;
    const int id = s.addMaterial(diel);
    check(s.findMaterial("n2_dielectric") == id && s.materialCount() == 2, "material registry lookup", static_cast<double>(id));
    s.setMaterialBox(100, 220, 0, 8, 0, 8, id);
    s.resetFields();
    const double dt = s.timeStep();
    const int isrc = 40, pL = 75, pT = 140;
    const int jm = 4, km = 4;
    std::vector<double> trL, trT;
    for (int n = 0; n < 900; ++n) {
        s.clearSources();
        const double t = n * dt;
        const double t0 = 50.0 * dt, tau = 14.0 * dt;
        const double pulse = std::exp(-((t - t0) * (t - t0)) / (tau * tau));
        for (int j = 0; j < cfg.ny; ++j)
            for (int k = 0; k <= cfg.nz; ++k) s.Jy(isrc, j, k) = pulse;
        s.step();
        trL.push_back(s.Ey(pL, jm, km));
        trT.push_back(s.Ey(pT, jm, km));
    }
    auto pkL = localExtrema(trL, 0.01);
    auto pkT = localExtrema(trT, 0.01);
    check(pkL.size() >= 2 && !pkT.empty(), "Fresnel incident/reflected/transmitted pulses detected", static_cast<double>(pkL.size()));
    if (pkL.size() >= 2 && !pkT.empty()) {
        const double inc = pkL[0];
        const double refl = pkL[1];
        const double trans = pkT[0];
        const double R = refl / inc;
        const double T = trans / inc;
        const double Ran = (1.0 - 2.0) / (1.0 + 2.0); // (n1-n2)/(n1+n2) = -1/3
        const double Tan = 2.0 * 1.0 / (1.0 + 2.0);   // 2 n1/(n1+n2) = 2/3
        check(std::abs(R - Ran) / std::abs(Ran) < 0.08, "dielectric interface Fresnel R amplitude", R, "vs -1/3");
        check(std::abs(T - Tan) / Tan < 0.08, "dielectric interface Fresnel T amplitude", T, "vs 2/3");
        std::printf("       inc=%.5e refl=%.5e trans=%.5e R=%.5f T=%.5f\n", inc, refl, trans, R, T);
    }
}

// ---------------------------------------------------------------- 3. PEC/PMC reflections
double runBoundaryReflection(MaxwellBoundary bcRight) {
    MaxwellConfig cfg;
    cfg.nx = 200; cfg.ny = 4; cfg.nz = 4;
    cfg.dx = cfg.dy = cfg.dz = 1.0e-3;
    cfg.cpmlEnabled = false; cfg.cpmlCells = 0;
    cfg.bcYMin = cfg.bcYMax = MaxwellBoundary::PEC;
    cfg.bcZMin = cfg.bcZMax = MaxwellBoundary::PMC;
    cfg.bcXMin = MaxwellBoundary::PEC;
    cfg.bcXMax = bcRight;
    MaxwellSolver s(cfg);
    const double dt = s.timeStep();
    const int isrc = 140, p = 160, jm = 2, km = 2;
    std::vector<double> tr;
    for (int n = 0; n < 300; ++n) {
        s.clearSources();
        const double t = n * dt;
        const double t0 = 40.0 * dt, tau = 12.0 * dt;
        const double pulse = std::exp(-((t - t0) * (t - t0)) / (tau * tau));
        for (int j = 0; j < cfg.ny; ++j)
            for (int k = 0; k <= cfg.nz; ++k) s.Jy(isrc, j, k) = pulse;
        s.step();
        tr.push_back(s.Ey(p, jm, km));
    }
    auto inc = tracePeak(tr, 40, 130);
    auto refl = tracePeak(tr, 180, 260);
    return refl.first / inc.first;
}

void testPecPmcReflection() {
    const double rPec = runBoundaryReflection(MaxwellBoundary::PEC);
    const double rPmc = runBoundaryReflection(MaxwellBoundary::PMC);
    check(std::abs(rPec + 1.0) < 0.03, "PEC boundary reflection coefficient (E tangential)", rPec, "vs -1");
    check(std::abs(rPmc - 1.0) < 0.03, "PMC boundary reflection coefficient (E tangential)", rPmc, "vs +1");
}

// ---------------------------------------------------------------- 4. charge continuity + Gauss law
void testChargeContinuityAndGauss() {
    MaxwellConfig cfg;
    cfg.nx = 20; cfg.ny = 20; cfg.nz = 20;
    cfg.dx = cfg.dy = cfg.dz = 1.0e-3;
    cfg.cpmlEnabled = false; cfg.cpmlCells = 0;
    MaxwellSolver s(cfg);
    const double dt = s.timeStep();
    const int nx = cfg.nx, ny = cfg.ny, nz = cfg.nz;
    auto snapshotRho = [&]() {
        std::vector<double> rho(static_cast<size_t>(nx + 1) * (ny + 1) * (nz + 1));
        for (int i = 0; i <= nx; ++i) for (int j = 0; j <= ny; ++j) for (int k = 0; k <= nz; ++k)
            rho[(static_cast<size_t>(i) * (ny + 1) + j) * (nz + 1) + k] = s.charge(i, j, k);
        return rho;
    };
    const std::vector<double> rho0 = snapshotRho();
    s.addJy(10, 10, 10, 1.0); // localized current pulse -> dipole charge pair
    s.step();
    const std::vector<double> rho1 = snapshotRho();
    std::vector<double> divJ;
    s.computeDivergenceJ(divJ);
    double maxCont = 0.0, maxDivJ = 0.0;
    for (size_t n = 0; n < rho0.size(); ++n) {
        const double res = std::abs((rho1[n] - rho0[n]) / dt + divJ[n]);
        maxCont = std::max(maxCont, res);
        maxDivJ = std::max(maxDivJ, std::abs(divJ[n]));
    }
    check(maxDivJ > 0.0, "localized J source produces charge divergence", maxDivJ, "C/m^3/s");
    check(maxCont <= 1e-9 * maxDivJ + 1e-12, "discrete continuity residual (rho_t + div J)", maxCont / maxDivJ, "relative");
    const double gauss1 = s.maxGaussError();
    const double scale = std::max(maxDivJ * dt, 1e-30) / MaxwellSolver::eps0;
    check(gauss1 <= 1e-8 * scale + 1e-9, "Gauss law after current injection", gauss1 / scale, "relative");
    const double q1 = s.totalCharge();
    const double qScale = std::max(std::abs(s.charge(10, 10, 10)) + std::abs(s.charge(10, 11, 10)), 1e-30);
    check(std::abs(q1) < 1e-10 * qScale, "total free charge conserved (dipole net 0)", std::abs(q1) / qScale, "relative");
    check(s.charge(10, 10, 10) * s.charge(10, 11, 10) < 0.0, "dipole charge pair opposite signs", s.charge(10, 10, 10), "C/m^3");
    s.clearSources();
    s.run(30);
    const double gauss2 = s.maxGaussError();
    check(gauss2 <= 1e-8 * scale + 1e-9, "Gauss law preserved during free evolution", gauss2 / scale, "relative");
    check(s.maxDivergenceE() > 0.0, "div E nonzero (static field persists)", s.maxDivergenceE(), "V/m^2");
    const double q2 = s.totalCharge();
    check(std::abs(q2) < 1e-10 * qScale, "total charge conserved after source off", std::abs(q2) / qScale, "relative");
}

// ---------------------------------------------------------------- 5. cavity modes, energy, mu/eps scaling
struct CavityResult { double freq = 0.0; double energyRelDrift = 0.0; };

CavityResult measureCavityMode(MaxwellSolver& s, int nx, int nz, int midj, int steps) {
    const double dt = s.timeStep();
    for (int i = 1; i < nx; ++i)
        for (int j = 0; j < s.ny(); ++j)
            for (int k = 1; k < nz; ++k)
                s.Ey(i, j, k) = std::sin(PI * i / nx) * std::sin(PI * k / nz);
    std::vector<double> tr;
    tr.reserve(static_cast<size_t>(steps));
    double e0 = 0.0, maxDrift = 0.0;
    for (int n = 0; n < steps; ++n) {
        s.step();
        tr.push_back(s.Ey(nx / 2, midj, nz / 2));
        if (n == 0) e0 = s.conservedEnergy();
        else maxDrift = std::max(maxDrift, std::abs(s.conservedEnergy() - e0) / std::max(1e-300, std::abs(e0)));
    }
    double firstT = -1.0, lastT = -1.0;
    int zc = 0;
    for (size_t n = 1; n < tr.size(); ++n) {
        if ((tr[n - 1] <= 0.0 && tr[n] > 0.0) || (tr[n - 1] >= 0.0 && tr[n] < 0.0)) {
            const double frac = std::abs(tr[n - 1]) / (std::abs(tr[n - 1]) + std::abs(tr[n]));
            const double tt = (static_cast<double>(n) - 1.0 + frac) * dt;
            if (firstT < 0.0) firstT = tt;
            lastT = tt;
            ++zc;
        }
    }
    CavityResult r;
    r.freq = 1.0 / (2.0 * (lastT - firstT) / std::max(1, zc - 1));
    r.energyRelDrift = maxDrift;
    return r;
}

void testCavityModes() {
    MaxwellConfig cfg;
    cfg.nx = 32; cfg.ny = 4; cfg.nz = 32;
    cfg.dx = cfg.dy = cfg.dz = 1.0e-3;
    cfg.cpmlEnabled = false; cfg.cpmlCells = 0;
    MaxwellSolver s(cfg);
    const double L = cfg.nx * cfg.dx;
    const double fAnalytic = MaxwellSolver::c0 / 2.0 * std::sqrt(2.0) / L;
    const CavityResult vacuum = measureCavityMode(s, cfg.nx, cfg.nz, 1, 500);
    check(std::abs(vacuum.freq - fAnalytic) / fAnalytic < 0.01, "PEC cavity TE(1,1) mode frequency vs analytic", vacuum.freq, "Hz");
    check(vacuum.energyRelDrift < 1e-6, "lossless PEC cavity symplectic energy drift", vacuum.energyRelDrift, "relative");
    std::printf("       f_meas=%.6e f_analytic=%.6e drift=%.3e\n", vacuum.freq, fAnalytic, vacuum.energyRelDrift);

    MaxwellMaterial eps4; eps4.name = "eps4"; eps4.epsR = 4.0;
    const int idE = s.addMaterial(eps4);
    s.fillMaterial(idE); s.resetFields();
    const CavityResult diel = measureCavityMode(s, cfg.nx, cfg.nz, 1, 1000);
    const double epsRatio = vacuum.freq / diel.freq;
    check(std::abs(epsRatio - 2.0) / 2.0 < 0.01, "dielectric epsR=4 cavity mode scaling (n=2)", epsRatio, "f0/f1");
    check(diel.energyRelDrift < 1e-6, "lossless dielectric cavity symplectic energy drift", diel.energyRelDrift, "relative");

    MaxwellMaterial mu4; mu4.name = "mu4"; mu4.muR = 4.0;
    const int idM = s.addMaterial(mu4);
    s.fillMaterial(idM); s.resetFields();
    const CavityResult mag = measureCavityMode(s, cfg.nx, cfg.nz, 1, 1000);
    const double muRatio = vacuum.freq / mag.freq;
    check(std::abs(muRatio - 2.0) / 2.0 < 0.01, "magnetic muR=4 cavity mode scaling (n=2)", muRatio, "f0/f1");
}

// ---------------------------------------------------------------- 6. lossy conductivity
void testLossyConductor() {
    MaxwellConfig cfg;
    cfg.nx = 16; cfg.ny = 4; cfg.nz = 16;
    cfg.dx = cfg.dy = cfg.dz = 1.0e-3;
    cfg.cpmlEnabled = false; cfg.cpmlCells = 0;
    MaxwellSolver s(cfg);
    MaxwellMaterial cond; cond.name = "lossy1"; cond.sigma = 1.0;
    const int id = s.addMaterial(cond);
    s.fillMaterial(id); s.resetFields();
    for (int i = 1; i < cfg.nx; ++i)
        for (int j = 0; j < cfg.ny; ++j)
            for (int k = 1; k < cfg.nz; ++k)
                s.Ey(i, j, k) = std::sin(PI * i / cfg.nx) * std::sin(PI * k / cfg.nz);
    const double E0 = s.totalEnergy();
    s.run(120);
    const double E1 = s.totalEnergy();
    const double ratio = E1 / std::max(E0, 1e-300);
    check(E0 > 0.0 && ratio < 0.1, "Ohmic conductivity sigma=1 S/m dissipates field energy", ratio, "E_final/E_initial");
}

// ---------------------------------------------------------------- 7. Drude cutoff + Lorentz resonance
double runDispersionProbe(const MaxwellMaterial& mat, double freq, int steps) {
    MaxwellConfig cfg = cfg1D(180, 4, 4, 1.0e-3, true, 12);
    MaxwellSolver s(cfg);
    const int id = s.addMaterial(mat);
    s.fillMaterial(id);
    s.resetFields();
    const double dt = s.timeStep();
    const double omega = 2.0 * PI * freq;
    const int isrc = 30, probe = 110, jm = 2, km = 2;
    double sum2 = 0.0;
    int cnt = 0;
    for (int n = 0; n < steps; ++n) {
        s.clearSources();
        const double t = n * dt;
        const double ramp = (n < 300) ? 0.5 * (1.0 - std::cos(PI * n / 300.0)) : 1.0;
        const double val = std::sin(omega * t) * ramp;
        for (int j = 0; j < cfg.ny; ++j)
            for (int k = 0; k <= cfg.nz; ++k) s.Jy(isrc, j, k) = val;
        s.step();
        if (n > steps - 200 && n > 300) {
            const double e = s.Ey(probe, jm, km);
            sum2 += e * e;
            ++cnt;
        }
    }
    return std::sqrt(sum2 / std::max(1, cnt));
}

void testDispersion() {
    const double f0 = 5.0e9;
    const double wHi = 2.0 * PI * 8.0e9, wLo = 2.0 * PI * 2.0e9;
    MaxwellMaterial drudeHi; drudeHi.name = "drude_fp8";
    drudeHi.epsR = 1.0;
    drudeHi.oscillators.push_back({0.0, 0.1 * wHi, wHi * wHi});
    MaxwellMaterial drudeLo; drudeLo.name = "drude_fp2";
    drudeLo.epsR = 1.0;
    drudeLo.oscillators.push_back({0.0, 0.1 * wLo, wLo * wLo});
    const double tCut = runDispersionProbe(drudeHi, f0, 1400);
    const double tPass = runDispersionProbe(drudeLo, f0, 1400);
    const double cutRatio = tCut / std::max(tPass, 1e-30);
    check(tCut > 0.0 && tPass > 0.0 && cutRatio < 0.05, "Drude plasma cutoff f=5GHz: fp=8GHz vs fp=2GHz", cutRatio, "T_cut/T_pass");
    std::printf("       Drude T_below=%.4e T_above=%.4e ratio=%.4e\n", tCut, tPass, cutRatio);

    const double wRes = 2.0 * PI * 5.0e9;
    MaxwellMaterial lorentz; lorentz.name = "lorentz_res";
    lorentz.epsR = 1.0;
    lorentz.oscillators.push_back({wRes, 0.2 * wRes, 0.8 * wRes * wRes});
    const double tRes = runDispersionProbe(lorentz, 5.0e9, 1800);
    const double tOff = runDispersionProbe(lorentz, 8.0e9, 1800);
    const double resRatio = tRes / std::max(tOff, 1e-30);
    check(tRes > 0.0 && tOff > 0.0 && resRatio < 0.05, "Lorentz resonance absorption at omega0 vs off-resonance", resRatio, "T_res/T_off");
    std::printf("       Lorentz T_res=%.4e T_off=%.4e ratio=%.4e\n", tRes, tOff, resRatio);
}

// ---------------------------------------------------------------- 8. 3D dipole radiation 1/r
void testDipoleRadiation() {
    MaxwellConfig cfg;
    cfg.nx = 42; cfg.ny = 42; cfg.nz = 42;
    cfg.dx = cfg.dy = cfg.dz = 1.0e-3;
    cfg.cpmlEnabled = true; cfg.cpmlCells = 8; cfg.cpmlAxes = 7;
    MaxwellSolver s(cfg);
    const double dt = s.timeStep();
    const int c = 21, r1 = 8, r2 = 12;
    const double t0 = 80.0 * dt, tau = 8.0 * dt;
    double p1 = 0.0, p2 = 0.0;
    for (int n = 0; n < 260; ++n) {
        s.clearSources();
        const double t = n * dt;
        const double u = (t - t0) / tau;
        s.Jz(c, c, c) = 1.0e-3 * (-2.0 * u / tau) * std::exp(-u * u);
        s.step();
        if (n > 20) {
            p1 = std::max(p1, std::abs(s.Ez(c + r1, c, c)));
            p2 = std::max(p2, std::abs(s.Ez(c + r2, c, c)));
        }
    }
    const double ratio = p1 / std::max(p2, 1e-300);
    const double expected = static_cast<double>(r2) / r1;
    check(std::abs(ratio - expected) / expected < 0.15, "3D electric dipole far-field E ~ 1/r ratio", ratio, "r2/r1=1.5");
    std::printf("       peak(r1)=%.4e peak(r2)=%.4e ratio=%.4f expected=%.4f\n", p1, p2, ratio, expected);
}

// ---------------------------------------------------------------- 9. magnetic current source
void testMagneticCurrentSource() {
    MaxwellConfig cfg = cfg1D(120, 4, 4, 1.0e-3, true, 10);
    MaxwellSolver s(cfg);
    const double dt = s.timeStep();
    const int isrc = 40, probe = 80, jm = 2, km = 2;
    double maxEy = 0.0, maxHz = 0.0;
    for (int n = 0; n < 220; ++n) {
        s.clearSources();
        const double t = n * dt;
        const double t0 = 40.0 * dt, tau = 12.0 * dt;
        const double pulse = std::exp(-((t - t0) * (t - t0)) / (tau * tau));
        for (int j = 0; j < cfg.ny; ++j)
            for (int k = 0; k <= cfg.nz; ++k) s.Mz(isrc, j, k) = pulse;
        s.step();
        maxEy = std::max(maxEy, std::abs(s.Ey(probe, jm, km)));
        maxHz = std::max(maxHz, std::abs(s.Hz(probe, jm, km)));
    }
    check(maxEy > 1e-9 && maxHz > 1e-9, "magnetic current Mz launches TE wave", maxEy / std::max(maxHz, 1e-300), "Ey/Hz");
}

} // namespace

int main() {
    std::printf("=== Maxwell3D FDTD verification suite ===\n");
    testVacuumWavePoyntingCpml();
    testFresnelDielectric();
    testPecPmcReflection();
    testChargeContinuityAndGauss();
    testCavityModes();
    testLossyConductor();
    testDispersion();
    testDipoleRadiation();
    testMagneticCurrentSource();
    std::printf("=== SUMMARY: %d passed, %d failed ===\n", gPass, gFail);
    return gFail ? 1 : 0;
}
