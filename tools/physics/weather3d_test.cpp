// Quantitative verification suite for the 3D atmospheric weather dynamics module
// (src/physics/engine/weather3d.{h,cpp}).  Compile:
//   zig c++ -std=c++20 -O2 -I src src/physics/engine/weather3d.cpp \
//       tools/physics/weather3d_test.cpp -o build/weather3d_test.exe
#include "physics/engine/weather3d.h"
#include <cmath>
#include <cstdio>
#include <vector>
#include <algorithm>
#include <chrono>

using namespace tl::phys::w3d;

static int g_fail = 0, g_pass = 0;
static void ck(bool ok, const char* name, const char* detail) {
    printf("[%s] %-44s | %s\n", ok ? "PASS" : "FAIL", name, detail);
    if (ok) g_pass++; else g_fail++;
}
static bool rel(double a, double b, double tol) { return std::fabs(a - b) <= std::fabs(b) * tol + 1e-14; }
static bool finiteAll(const std::vector<double>& v) {
    for (double x : v) if (!std::isfinite(x)) return false;
    return true;
}
// Frequency from least-squares harmonic projection scan (zero-mean signal).
static double measureOmega(const std::vector<double>& ts, const std::vector<double>& ys,
                           double wGuess) {
    double mean = 0.0;
    for (double y : ys) mean += y;
    mean /= std::max((size_t)1, ys.size());
    double bestW = wGuess, bestP = -1.0;
    const int N = 6000;
    for (int n = 0; n <= N; ++n) {
        double w = wGuess * (0.55 + 0.9 * (double)n / N);
        double sc = 0.0, ss = 0.0;
        for (size_t i = 0; i < ts.size(); ++i) {
            double y = ys[i] - mean;
            sc += y * std::cos(w * ts[i]);
            ss += y * std::sin(w * ts[i]);
        }
        double p = sc * sc + ss * ss;
        if (p > bestP) { bestP = p; bestW = w; }
    }
    return bestW;
}

// ============================================================================
// T1. Thermodynamics
// ============================================================================
static void testThermodynamics() {
    printf("\n--- T1: Moist thermodynamics ---\n");
    double es20 = satVaporPressureWater(293.15), es0 = satVaporPressureWater(273.15);
    ck(rel(es20, 2339.0, 0.01), "es_water_20C", "~2339 Pa");
    ck(rel(es0, 611.2, 0.01), "es_water_0C", "~611.2 Pa");
    double esIce = satVaporPressureIce(253.15);
    ck(esIce > 90.0 && esIce < 120.0, "es_ice_minus20C", "~103 Pa (Buck 1981)");
    ck(satVaporPressureIce(253.15) < satVaporPressureWater(253.15), "es_ice_below_water", "ice sat < supercooled water sat");
    double qs = satMixingRatio(293.15, 101325.0);
    ck(qs > 0.0140 && qs < 0.0152, "qsat_20C", "~0.0147 kg/kg");
    // Clausius-Clapeyron derivative check vs finite difference
    double dqfd = (satMixingRatio(293.16, 101325.0) - satMixingRatio(293.14, 101325.0)) / 0.02;
    double dqan = dSatMixingRatioDT(293.15, 101325.0, false);
    ck(rel(dqan, dqfd, 0.02), "dqsat_dT_ClausiusClapeyron", "analytic vs FD <2%");

    // saturation adjustment: condensation
    double T = 293.15, qv = 0.020, qc = 0.0;
    double H0 = Cpd * T + Lv0 * qv, qt0 = qv + qc;
    double dcond = saturationAdjust(T, qv, qc, qt0, 101325.0, false);
    double H1 = Cpd * T + Lv0 * qv;
    printf("  cond: T=%.3f qv=%.5f qc=%.5f dcond=%.5f Hrel=%.2e\n", T, qv, qc, dcond, (H1 - H0) / H0);
    ck(dcond > 0.0 && qc > 0.0 && rel(qv + qc, qt0, 1e-9), "saturation_cond_mass_conservation", "qv+qc conserved");
    ck(T > 293.15 && rel(H1, H0, 1e-9), "saturation_cond_enthalpy_conservation", "cpT + Lv qv conserved");
    ck(rel(qv, satMixingRatio(T, 101325.0, false), 1e-7), "saturation_result_on_qsat", "qv = qs(T)");
    // evaporation branch
    double T2 = 293.15, qv2 = 0.002, qc2 = 0.004;
    double H2 = Cpd * T2 + Lv0 * qv2;
    double dcond2 = saturationAdjust(T2, qv2, qc2, qv2 + qc2, 101325.0, false);
    ck(dcond2 < 0.0 && qc2 == 0.0 && rel(qv2, 0.006, 1e-9), "saturation_evap_mass", "qc fully evaporates");
    ck(T2 < 293.15 && rel(Cpd * T2 + Lv0 * qv2, H2, 1e-9), "saturation_evap_enthalpy", "evaporation cools, enthalpy conserved");
    // ice branch
    double T3 = 260.0, qv3 = 0.004, qi3 = 0.0; // supersaturated wrt ice at 260K (~qs_i 0.0013)
    double H3 = Cpd * T3 + Ls0 * qv3;
    saturationAdjust(T3, qv3, qi3, qv3 + qi3, 50000.0, true);
    ck(qi3 > 0.0 && T3 > 260.0 && rel(Cpd * T3 + Ls0 * qv3, H3, 1e-9), "saturation_ice_deposition", "deposition releases Ls");
    // lapse rates
    double gd = G0 / Cpd, gm = moistLapseRateKPerM(293.15, 101325.0);
    printf("  dry lapse=%.6f K/m, moist lapse(20C,1000hPa)=%.6f K/m\n", gd, gm);
    ck(rel(gd, 0.009758, 0.01), "dry_lapse_rate", "g/cp = 0.00976 K/m");
    ck(gm > 0.0035 && gm < gd, "moist_lapse_rate", "0.0035 < Gamma_m < Gamma_d");
    double lcl = lclHeightM(293.15, 0.010, 101325.0);
    printf("  LCL(20C, qv=0.010) = %.0f m\n", lcl);
    ck(lcl > 700.0 && lcl < 1800.0, "lcl_height", "plausible 0.7-1.8 km");
    double thv = virtualPotentialTemperature(300.0, 0.01, 0.001);
    ck(thv > 300.0 && rel(thv, 300.0 * (1.0 + 0.608 * 0.01 - 0.001), 1e-12), "virtual_potential_temp", "moist air buoyant");
    // Kirchhoff latent heat and moist static energy conservation through adjustment
    double Lv20 = latentHeatVaporisation(293.15);
    ck(rel(Lv20, Lv0 + (Cpv - Cl) * 20.0, 1e-12) && Lv20 < Lv0 && Lv20 > 2.4e6,
       "latent_heat_kirchhoff", "Lv(20C) = Lv0 + (cpv-cpl)*20K");
    double T4 = 295.0, qv4 = 0.020, qc4 = 0.0, z4 = 500.0;
    double mse0 = moistStaticEnergy(T4, z4, qv4, qc4);
    double qt4 = qv4 + qc4;
    saturationAdjust(T4, qv4, qc4, qt4, 90000.0, false);
    double mse1 = moistStaticEnergy(T4, z4, qv4, qc4);
    printf("  MSE(295K, qv=20g/kg, 500m): %.1f -> %.1f J/kg (rel drift %.2e)\n",
           mse0, mse1, (mse1 - mse0) / std::fabs(mse0));
    ck(rel(mse1, mse0, 1e-9), "moist_static_energy_conservation", "cpT + gz + Lv qv conserved in adjustment");
}

// ============================================================================
// T2. Hydrostatic atmosphere balance
// ============================================================================
static void testHydrostatic() {
    printf("\n--- T2: Hydrostatic reference atmosphere & rest state ---\n");
    ReferenceAtmosphere ref;
    RefState s0 = ref.at(0.0), s5 = ref.at(5000.0), s11 = ref.at(11000.0),
             s20 = ref.at(20000.0), s30 = ref.at(30000.0);
    printf("  US76: p(5km)=%.1f Pa T=%.2f K | p(11km)=%.1f Pa T=%.2f K | p(20km)=%.1f Pa | p(30km)=%.1f Pa T=%.2f K\n",
           s5.p, s5.T, s11.p, s11.T, s20.p, s30.p, s30.T);
    ck(rel(s0.rho, 1.2250, 0.002), "us76_sea_level_density", "1.225 kg/m^3");
    ck(rel(s5.p, 54019.9, 0.002), "us76_p_5km", "54019.9 Pa");
    ck(rel(s11.p, 22632.1, 0.002) && rel(s11.T, 216.65, 1e-9), "us76_tropopause", "p=22632 Pa, T=216.65 K");
    ck(rel(s20.p, 5474.9, 0.003), "us76_p_20km", "5474.9 Pa");
    ck(rel(s30.p, 1171.9, 0.005) && rel(s30.T, 226.65, 1e-4), "us76_p_30km", "1171.9 Pa, T=226.65 K");
    // dp/dz = -rho g numerical check at several altitudes (avoid layer boundaries)
    double maxRelErr = 0.0;
    for (double z : {1000.0, 6000.0, 15000.0, 25000.0, 35000.0}) {
        double dz = 1.0;
        double dpdz = (ref.at(z + dz).p - ref.at(z - dz).p) / (2.0 * dz);
        double rhs = -ref.at(z).rho * G0;
        maxRelErr = std::max(maxRelErr, std::fabs(dpdz - rhs) / std::fabs(rhs));
    }
    printf("  max |dp/dz + rho g| / |rho g| = %.2e\n", maxRelErr);
    ck(maxRelErr < 2e-5, "hydrostatic_balance_us76", "dp/dz = -rho g to <2e-5");

    // ReferenceAtmosphere anchors: surfaceTemp/surfacePressure define the profile
    {
        ReferenceAtmosphere rc;
        rc.surfaceTemp = 300.0;
        rc.surfacePressure = 100000.0;
        RefState c0 = rc.at(0.0), c5 = rc.at(5000.0);
        double dpdz = (rc.at(5100.0).p - rc.at(4900.0).p) / 200.0;
        double relH = std::fabs(dpdz + rc.at(5000.0).rho * G0) / (rc.at(5000.0).rho * G0);
        printf("  anchored ref: T(0)=%.2f K p(0)=%.1f Pa T(5km)=%.2f K hydro rel err=%.2e\n",
               c0.T, c0.p, c5.T, relH);
        ck(rel(c0.T, 300.0, 1e-12) && rel(c0.p, 100000.0, 1e-12) &&
           rel(c5.T, 300.0 - 0.0065 * 5000.0, 1e-9) && relH < 2e-5,
           "reference_atmosphere_anchors", "surfaceTemp/surfacePressure anchor profile; hydrostatic");
    }

    // Model at rest in anelastic mode
    for (int mode = 0; mode < 2; ++mode) {
        WeatherConfig cfg;
        cfg.nx = 8; cfg.ny = 8; cfg.nz = 12;
        cfg.dx = 1000.0; cfg.dy = 1000.0; cfg.dz = 500.0;
        cfg.pressureMode = mode == 0 ? PressureMode::Anelastic : PressureMode::Boussinesq;
        cfg.turbulence = TurbulenceScheme::None;
        cfg.microphysics = MicrophysicsScheme::None;
        cfg.surfaceFluxes = false;
        WeatherModel3D m(cfg);
        m.initializeReferenceState(0.0, true);
        double th0max = 0.0;
        for (int step = 0; step < 5; ++step) m.step(2.0);
        double wmax = 0.0;
        for (double x : m.w) wmax = std::max(wmax, std::fabs(x));
        for (int k = 0; k < m.config().nz; ++k)
            for (int j = 0; j < m.config().ny; ++j)
                for (int i = 0; i < m.config().nx; ++i) {
                    int c = m.cidx(i, j, k);
                    th0max = std::max(th0max, std::fabs(m.theta[c] - m.thetaRef[k]));
                }
        double div = m.maxAbsDivergence();
        printf("  mode=%s rest: max|w|=%.3e max|theta-thetaRef|=%.3e div=%.3e\n",
               mode == 0 ? "anelastic" : "boussinesq", wmax, th0max, div);
        ck(wmax < 1e-9 && th0max < 1e-10 && div < 1e-6,
           mode == 0 ? "anelastic_rest_state" : "boussinesq_rest_state",
           "reference atmosphere stays at rest, divergence-free");
    }
    // walled channel (periodic x, walls in y): uniform x-flow tangent to the walls is steady
    {
        WeatherConfig cfg;
        cfg.nx = 6; cfg.ny = 6; cfg.nz = 8;
        cfg.dx = 500.0; cfg.dy = 500.0; cfg.dz = 300.0;
        cfg.pressureMode = PressureMode::Boussinesq;
        cfg.stratificationN = 0.0;
        cfg.periodicX = true; cfg.periodicY = false;
        cfg.turbulence = TurbulenceScheme::None;
        cfg.microphysics = MicrophysicsScheme::None;
        WeatherModel3D m(cfg);
        m.initializeReferenceState(0.0, false);
        for (int k = 0; k < cfg.nz; ++k)
            for (int j = 0; j < cfg.ny; ++j)
                for (int iu = 0; iu < cfg.nx; ++iu)
                    if (m.uFaceFluid(iu, j, k)) m.u[m.uidx(iu, j, k)] = 5.0;
        for (int n = 0; n < 10; ++n) m.step(20.0);
        double umax = 0.0, umin = 1e300, wall = 0.0;
        for (int k = 0; k < cfg.nz; ++k)
            for (int j = 0; j < cfg.ny; ++j)
                for (int iu = 0; iu < cfg.nx; ++iu)
                    if (m.uFaceFluid(iu, j, k)) {
                        double uu = m.u[m.uidx(iu, j, k)];
                        umin = std::min(umin, uu);
                        umax = std::max(umax, std::fabs(uu));
                    }
        for (int k = 0; k < cfg.nz; ++k)
            for (int i = 0; i < cfg.nx; ++i) {
                wall = std::max(wall, std::fabs(m.v[m.vidx(i, 0, k)]));
                wall = std::max(wall, std::fabs(m.v[m.vidx(i, cfg.ny, k)]));
            }
        printf("  walled channel: u range=[%.6f, %.6f] m/s wall|v|=%.1e div=%.2e\n",
               umin, umax, wall, m.maxAbsDivergence());
        ck(rel(umax, 5.0, 1e-6) && rel(umin, umax, 1e-9) && wall < 1e-12 && m.maxAbsDivergence() < 1e-6,
           "walled_channel_steady", "uniform 5 m/s free-slip channel preserved, no wall penetration");
    }

    // Invalid grid/spacing normalization keeps cfg(), allocations and strides consistent
    {
        WeatherConfig bad;
        bad.nx = 0; bad.ny = -3; bad.nz = 1;
        bad.dx = 0.0; bad.dy = -500.0; bad.dz = 0.0;
        WeatherModel3D m(bad);
        const WeatherConfig& eff = m.config();
        bool sizesOk = eff.nx == 1 && eff.ny == 1 && eff.nz == 2 &&
                       eff.dx > 0.0 && eff.dy > 0.0 && eff.dz > 0.0 &&
                       m.theta.size() == size_t(eff.nx) * eff.ny * eff.nz &&
                       m.u.size() == size_t(eff.nx + 1) * eff.ny * eff.nz &&
                       m.v.size() == size_t(eff.nx) * (eff.ny + 1) * eff.nz &&
                       m.w.size() == size_t(eff.nx) * eff.ny * (eff.nz + 1);
        printf("  normalized 0x-3x1 grid -> %dx%dx%d dx=%.0f dz=%.0f, sizes_ok=%d\n",
               eff.nx, eff.ny, eff.nz, eff.dx, eff.dz, (int)sizesOk);
        ck(sizesOk, "invalid_grid_normalized", "cfg dims/spacing synced with all state allocations");
        m.initializeReferenceState(0.0, false);
        m.step(1.0);
        ck(finiteAll(m.theta) && finiteAll(m.u) && m.maxAbsDivergence() < 1e-6,
           "normalized_grid_steps", "clamped 1x1x2 grid steps finite and divergence-free");
    }
}

// ============================================================================
// T3. Dry gravity wave phase speed vs analytic
// ============================================================================
static void testDryGravityWave(double& outErr, double& outCfl) {
    printf("\n--- T3: Dry internal gravity wave (Boussinesq, non-rotating) ---\n");
    WeatherConfig cfg;
    cfg.nx = 24; cfg.ny = 2; cfg.nz = 24;
    cfg.dx = 1000.0; cfg.dy = 2000.0; cfg.dz = 10000.0 / 24.0;
    cfg.pressureMode = PressureMode::Boussinesq;
    cfg.periodicX = true; cfg.periodicY = true;
    cfg.theta0 = 300.0; cfg.stratificationN = 0.01; cfg.rho0 = 1.2;
    cfg.coriolisF = 0.0;
    cfg.turbulence = TurbulenceScheme::None;
    cfg.microphysics = MicrophysicsScheme::None;
    WeatherModel3D m(cfg);
    m.initializeReferenceState(0.0, false);
    const double Lx = cfg.nx * cfg.dx, H = cfg.nz * cfg.dz;
    const double kx = 2.0 * kPi / Lx, mz = kPi / H;
    const double N = cfg.stratificationN;
    const double A = 0.2; // K (small-amplitude linear wave)
    for (int k = 0; k < cfg.nz; ++k)
        for (int j = 0; j < cfg.ny; ++j)
            for (int i = 0; i < cfg.nx; ++i) {
                double x = m.xCenter(i), z = m.zCenter(k);
                m.theta[m.cidx(i, j, k)] += A * std::cos(kx * x) * std::sin(mz * z);
            }
    double omegaTheory = N * kx / std::sqrt(kx * kx + mz * mz);
    double cTheory = omegaTheory / kx;
    double dt = 5.0;
    double Ttot = 4.0 * 2.0 * kPi / omegaTheory;
    int nsteps = (int)std::ceil(Ttot / dt);
    std::vector<double> ts, ws;
    ts.reserve(nsteps); ws.reserve(nsteps);
    double t = 0.0;
    for (int n = 0; n < nsteps; ++n) {
        m.step(dt);
        t += dt;
        ts.push_back(t);
        ws.push_back(m.w[m.widx(0, 0, 12)]);
    }
    double omegaMeas = measureOmega(ts, ws, omegaTheory);
    double cMeas = omegaMeas / kx;
    double err = std::fabs(cMeas - cTheory) / cTheory;
    outErr = err;
    outCfl = m.lastMaxCfl;
    printf("  k=%.3e m=%.3e | omega theory=%.6f meas=%.6f rad/s | c theory=%.3f meas=%.3f m/s | rel err=%.3f%% | CFL=%.3f div=%.2e\n",
           kx, mz, omegaTheory, omegaMeas, cTheory, cMeas, 100.0 * err, m.lastMaxCfl, m.maxAbsDivergence());
    ck(err < 0.03, "dry_gravity_wave_phase_speed", "measured c within 3% of N/sqrt(k^2+m^2)");
    ck(finiteAll(m.theta) && finiteAll(m.w) && m.maxAbsDivergence() < 1e-6, "dry_gravity_wave_divfree", "divergence < 1e-6");
}

// ============================================================================
// T4. Moist gravity wave phase speed vs moist analytic stability
// ============================================================================
static void testMoistGravityWave(double& outErr, double& outNm) {
    printf("\n--- T4: Moist (saturated) gravity wave ---\n");
    WeatherConfig cfg;
    cfg.nx = 24; cfg.ny = 2; cfg.nz = 24;
    cfg.dx = 1000.0; cfg.dy = 2000.0; cfg.dz = 10000.0 / 24.0;
    cfg.pressureMode = PressureMode::Boussinesq;
    cfg.theta0 = 300.0; cfg.stratificationN = 0.014; cfg.rho0 = 1.2;
    cfg.turbulence = TurbulenceScheme::None;
    cfg.microphysics = MicrophysicsScheme::SaturationOnly;
    cfg.enableSedimentation = false;
    WeatherModel3D m(cfg);
    m.initializeReferenceState(0.0, false);
    // Construct a saturated, zero-buoyancy base state with cloud water qc_bg:
    // theta_v(z) = thetaRef(z) = theta0 exp(N^2 z / g), qv = qs(T,p), qc = qcBg.
    const double p0 = cfg.ref.surfacePressure;
    const double T00 = cfg.theta0 * exnerFunction(p0);
    const double Hhyd = Rd * T00 / G0;
    const double qcBg = 0.0015;
    std::vector<double> baseQv(cfg.nz), baseQc(cfg.nz, qcBg), baseT(cfg.nz), baseTh(cfg.nz);
    for (int k = 0; k < cfg.nz; ++k) {
        double z = m.zCenter(k);
        double p = p0 * std::exp(-z / Hhyd);
        double thRef = cfg.theta0 * std::exp(cfg.stratificationN * cfg.stratificationN * z / G0);
        double T = thRef * exnerFunction(p);
        for (int it = 0; it < 60; ++it) {
            double qs = satMixingRatio(T, p, false);
            double th = thRef / (1.0 + 0.608 * qs - qcBg);
            double Tn = th * exnerFunction(p);
            if (std::fabs(Tn - T) < 1e-11) { T = Tn; break; }
            T = Tn;
        }
        double qs = satMixingRatio(T, p, false);
        double th = thRef / (1.0 + 0.608 * qs - qcBg);
        baseT[k] = T; baseTh[k] = th; baseQv[k] = qs;
        for (int j = 0; j < cfg.ny; ++j)
            for (int i = 0; i < cfg.nx; ++i) {
                int c = m.cidx(i, j, k);
                m.theta[c] = th;
                m.qv[c] = qs;
                m.qc[c] = qcBg;
            }
    }
    // Verify zero base buoyancy and compute moist Brunt-Vaisala N_m^2 by parcel displacement:
    int kmid = cfg.nz / 2;
    double z = m.zCenter(kmid);
    double p = p0 * std::exp(-z / Hhyd);
    double Tp = baseT[kmid], qvp = baseQv[kmid], qcp = baseQc[kmid];
    double qt = qvp + qcp;
    // displace upward 1 m: dry-adiabatic lifting (theta conserved) followed by
    // isobaric saturation adjustment conserving qt and moist enthalpy.
    double dz = 1.0;
    double p2 = p0 * std::exp(-(z + dz) / Hhyd);
    double thetaP0 = Tp / exnerFunction(p);
    double T2 = thetaP0 * exnerFunction(p2);
    double qv2 = qvp, qc2 = qcp;
    saturationAdjust(T2, qv2, qc2, qt, p2, false);
    double thetaParcel = T2 / exnerFunction(p2);
    double thvParcel = virtualPotentialTemperature(thetaParcel, qv2, qc2);
    double thRef2 = cfg.theta0 * std::exp(cfg.stratificationN * cfg.stratificationN * (z + dz) / G0);
    double Nm2 = G0 * (thRef2 - thvParcel) / (cfg.theta0 * dz);
    double Nm = std::sqrt(std::max(Nm2, 0.0));
    outNm = Nm;
    double baseBuoy = G0 * (virtualPotentialTemperature(baseTh[kmid], baseQv[kmid], baseQc[kmid]) - cfg.theta0 *
                           std::exp(cfg.stratificationN * cfg.stratificationN * z / G0)) / cfg.theta0;
    printf("  base buoyancy=%.2e m/s2 | N_m=%.5f 1/s (dry N=%.3f) | qs=%.4f qc=%.4f T=%.2f K\n",
           baseBuoy, Nm, cfg.stratificationN, baseQv[kmid], qcBg, baseT[kmid]);
    ck(std::fabs(baseBuoy) < 1e-8, "moist_base_zero_buoyancy", "balanced saturated base");
    ck(Nm < cfg.stratificationN && Nm > 0.002, "moist_stability_reduced", "N_m < N_dry");

    const double Lx = cfg.nx * cfg.dx, H = cfg.nz * cfg.dz;
    const double kx = 2.0 * kPi / Lx, mz = kPi / H;
    const double A = 0.5;
    for (int k = 0; k < cfg.nz; ++k)
        for (int j = 0; j < cfg.ny; ++j)
            for (int i = 0; i < cfg.nx; ++i) {
                double x = m.xCenter(i), zz = m.zCenter(k);
                m.theta[m.cidx(i, j, k)] += A * std::cos(kx * x) * std::sin(mz * zz);
            }
    double omegaTheory = Nm * kx / std::sqrt(kx * kx + mz * mz);
    double cTheory = omegaTheory / kx;
    double dt = 15.0;
    double Ttot = 2.2 * 2.0 * kPi / omegaTheory;
    int nsteps = (int)std::ceil(Ttot / dt);
    std::vector<double> ts, ws;
    double t = 0.0;
    for (int n = 0; n < nsteps; ++n) {
        m.step(dt);
        t += dt;
        ts.push_back(t);
        ws.push_back(m.w[m.widx(0, 0, 12)]);
    }
    double omegaMeas = measureOmega(ts, ws, omegaTheory);
    double cMeas = omegaMeas / kx;
    double err = std::fabs(cMeas - cTheory) / cTheory;
    outErr = err;
    printf("  omega theory=%.6f meas=%.6f rad/s | c theory=%.3f meas=%.3f m/s | rel err=%.2f%% | CFL=%.3f\n",
           omegaTheory, omegaMeas, cTheory, cMeas, 100.0 * err, m.lastMaxCfl);
    ck(err < 0.10, "moist_gravity_wave_phase_speed", "measured c within 10% of N_m k/sqrt(k^2+m^2)");
    ck(m.maxAbsDivergence() < 1e-6, "moist_gravity_wave_divfree", "divergence < 1e-6");
    // total water conserved (no precipitation, closed domain, saturation-only physics)
    double wtot0 = 0.0;
    for (int k = 0; k < cfg.nz; ++k)
        for (int j = 0; j < cfg.ny; ++j)
            for (int i = 0; i < cfg.nx; ++i) {
                int c = m.cidx(i, j, k);
                wtot0 += m.rho0Cell[c] * (m.qv[c] + m.qc[c]) * cfg.dx * cfg.dy * cfg.dz;
            }
    double wtot1 = m.totalWaterKgInclPrecip();
    printf("  moisture wave total water: %.6f -> %.6f kg (rel drift %.2e)\n", wtot0, wtot1, (wtot1 - wtot0) / wtot0);
    ck(wtot0 > 0.0 && rel(wtot1, wtot0, 1e-9), "moist_wave_water_conservation", "total water conserved");
}

// ============================================================================
// T5. Moist convection: warm thermal rises, clouds and rain form
// ============================================================================
static void testMoistConvection() {
    printf("\n--- T5: Moist convection thermal ---\n");
    auto t0 = std::chrono::steady_clock::now();
    WeatherConfig cfg;
    cfg.nx = 16; cfg.ny = 16; cfg.nz = 16;
    cfg.dx = 500.0; cfg.dy = 500.0; cfg.dz = 300.0;
    cfg.pressureMode = PressureMode::Boussinesq;
    cfg.theta0 = 300.0; cfg.stratificationN = 0.01; cfg.rho0 = 1.2;
    cfg.turbulence = TurbulenceScheme::Deardorff;
    cfg.microphysics = MicrophysicsScheme::Full;
    cfg.enableSedimentation = true;
    cfg.surfaceFluxes = false;
    cfg.radiation = false;
    WeatherModel3D m(cfg);
    m.initializeReferenceState(0.90, true);
    double cx = 0.5 * cfg.nx * cfg.dx, cy = 0.5 * cfg.ny * cfg.dy;
    double cz = 1200.0, R = 800.0;
    for (int k = 0; k < cfg.nz; ++k)
        for (int j = 0; j < cfg.ny; ++j)
            for (int i = 0; i < cfg.nx; ++i) {
                double x = m.xCenter(i) - cx, y = m.yCenter(j) - cy, z = m.zCenter(k) - cz;
                double r2 = x * x + y * y + z * z;
                double gsn = std::exp(-r2 / (2.0 * R * R));
                int c = m.cidx(i, j, k);
                m.theta[c] += 3.0 * gsn;
                m.qv[c] += 0.0010 * gsn;
            }
    double w0 = m.totalWaterKgInclPrecip();
    double dt = 1.2;
    double peakW = 0.0, peakCloud = 0.0, peakRain = 0.0, cloudTopMax = 0.0;
    int nsteps = 600;
    for (int n = 0; n < nsteps; ++n) {
        m.step(dt);
        if ((n % 5) == 0 || n == nsteps - 1) {
            for (int k = 0; k < cfg.nz; ++k)
                for (int j = 0; j < cfg.ny; ++j)
                    for (int i = 0; i < cfg.nx; ++i) {
                        int c = m.cidx(i, j, k);
                        double wc = m.velocityWAtCell(i, j, k);
                        peakW = std::max(peakW, wc);
                        double cl = m.qc[c] + m.qi[c];
                        double rn = m.qr[c] + m.qs[c];
                        peakCloud = std::max(peakCloud, cl);
                        peakRain = std::max(peakRain, rn);
                        if (cl > 1e-5) cloudTopMax = std::max(cloudTopMax, m.zCenter(k));
                    }
        }
    }
    auto t1 = std::chrono::steady_clock::now();
    double secs = std::chrono::duration<double>(t1 - t0).count();
    double w1 = m.totalWaterKgInclPrecip();
    double precipTotal = 0.0;
    for (double p : m.surfacePrecip) precipTotal += p;
    double waterDrift = std::fabs(w1 - w0) / std::max(w0, 1e-30);
    bool finite = finiteAll(m.theta) && finiteAll(m.qv) && finiteAll(m.qc) && finiteAll(m.qr) && finiteAll(m.w);
    printf("  %d steps in %.2f s | peak w=%.2f m/s | peak cloud=%.3f g/kg | peak rain+snow=%.3f g/kg | cloud top=%.0f m\n",
           nsteps, secs, peakW, 1000.0 * peakCloud, 1000.0 * peakRain, cloudTopMax);
    printf("  total water %.3f -> %.3f kg (drift %.2e) | surface precip mean=%.4f mm | maxCFL=%.3f finite=%d\n",
           w0, w1, waterDrift, precipTotal * 1000.0, m.lastMaxCfl, (int)finite);
    ck(finite, "convection_finite", "no NaN/Inf");
    ck(peakW > 4.0, "thermal_rises", "peak updraft > 4 m/s");
    ck(peakCloud > 1.0e-4, "cloud_condensate_forms", "qc+qi > 0.1 g/kg");
    ck(cloudTopMax > 1800.0, "cloud_top_above_bubble_center", "cloud reaches > 1.8 km");
    ck(peakRain > 2.0e-5, "rain_or_snow_forms", "qr+qs > 0.02 g/kg");
    ck(precipTotal > 0.0, "surface_precipitation_reaches_ground", "surfacePrecip > 0");
    ck(waterDrift < 1e-4, "convection_water_conservation", "total water incl precip drift < 1e-4");
    ck(m.lastMaxCfl < 1.0, "convection_cfl_stable", "CFL < 1");
}

// ============================================================================
// T6. Conservation: dry mechanical energy, moist enthalpy, water
// ============================================================================
static void testConservation() {
    printf("\n--- T6: Total water / energy conservation ---\n");
    // (a) dry Boussinesq convective bubble: mechanical energy invariant KE + PE_eff
    {
        WeatherConfig cfg;
        cfg.nx = 14; cfg.ny = 14; cfg.nz = 16;
        cfg.dx = 500.0; cfg.dy = 500.0; cfg.dz = 300.0;
        cfg.pressureMode = PressureMode::Boussinesq;
        cfg.theta0 = 300.0; cfg.stratificationN = 0.01; cfg.rho0 = 1.2;
        cfg.turbulence = TurbulenceScheme::None;
        cfg.microphysics = MicrophysicsScheme::None;
        WeatherModel3D m(cfg);
        m.initializeReferenceState(0.0, false);
        double cx = 0.5 * cfg.nx * cfg.dx, cy = 0.5 * cfg.ny * cfg.dy, cz = 1500.0;
        for (int k = 0; k < cfg.nz; ++k)
            for (int j = 0; j < cfg.ny; ++j)
                for (int i = 0; i < cfg.nx; ++i) {
                    double x = m.xCenter(i) - cx, y = m.yCenter(j) - cy, z = m.zCenter(k) - cz;
                    double r2 = x * x + y * y + z * z;
                    m.theta[m.cidx(i, j, k)] += 2.0 * std::exp(-r2 / (2.0 * 600.0 * 600.0));
                }
        EnergyDiagnostics e0 = m.energyDiagnostics();
        double dt = 1.0;
        double maxRelDrift = 0.0;
        for (int n = 0; n < 120; ++n) {
            m.step(dt);
            EnergyDiagnostics e = m.energyDiagnostics();
            double drift = std::fabs(e.mechanical - e0.mechanical) / std::max(std::fabs(e0.mechanical), 1e-30);
            maxRelDrift = std::max(maxRelDrift, drift);
        }
        EnergyDiagnostics e1 = m.energyDiagnostics();
        printf("  dry bubble: KE %.3e -> %.3e J | PE_eff %.3e -> %.3e | mech drift max=%.3e | total drift=%.3e\n",
               e0.kinetic, e1.kinetic, e0.potentialEffective, e1.potentialEffective, maxRelDrift,
               std::fabs(e1.total - e0.total) / std::fabs(e0.total));
        ck(maxRelDrift < 0.01, "dry_mechanical_energy_conservation", "KE + PE_eff conserved <1% (Boussinesq)");
    }
    // (b) closed moist microphysics-only: water and moist enthalpy exact
    {
        WeatherConfig cfg;
        cfg.nx = 6; cfg.ny = 6; cfg.nz = 10;
        cfg.dx = 1000.0; cfg.dy = 1000.0; cfg.dz = 300.0;
        cfg.pressureMode = PressureMode::Boussinesq;
        cfg.theta0 = 300.0; cfg.stratificationN = 0.0; cfg.rho0 = 1.2;
        cfg.microphysics = MicrophysicsScheme::Full;
        cfg.enableSedimentation = false;
        WeatherModel3D m(cfg);
        m.initializeReferenceState(0.0, true);
        // warm saturated layer with cloud + rain, cold layer with ice/snow
        for (int k = 0; k < cfg.nz; ++k) {
            double p = m.presRef[k];
            double T = 290.0 - 3.0 * k;
            m.theta[m.cidx(0, 0, k)] = thetaFromTemp(T, p);
            for (int j = 0; j < cfg.ny; ++j)
                for (int i = 0; i < cfg.nx; ++i) {
                    int c = m.cidx(i, j, k);
                    m.theta[c] = thetaFromTemp(T, p);
                    m.qv[c] = 0.6 * satMixingRatio(T, p, T < 273.15);
                    m.qc[c] = (T > 273.0) ? 0.0025 : 0.0;
                    m.qr[c] = (T > 273.0) ? 0.0008 : 0.0;
                    m.qi[c] = (T < 268.0) ? 0.0004 : 0.0;
                    m.qs[c] = (T < 268.0) ? 0.0002 : 0.0;
                }
        }
        double wt0 = m.totalWaterKg(), ht0 = m.totalMoistEnthalpyJ();
        for (int n = 0; n < 40; ++n) m.stepMicrophysics(2.0);
        double wt1 = m.totalWaterKg(), ht1 = m.totalMoistEnthalpyJ();
        printf("  microphysics-only: water drift=%.2e | moist enthalpy drift=%.2e | qv/qc/qr/qi/qs present=%d\n",
               (wt1 - wt0) / wt0, (ht1 - ht0) / std::fabs(ht0),
               (int)(m.qv[0] >= 0.0 && m.qc[0] >= 0.0 && m.qr[0] >= 0.0));
        ck(rel(wt1, wt0, 1e-11), "microphysics_water_conservation", "total water drift < 1e-11");
        ck(rel(ht1, ht0, 1e-10), "microphysics_enthalpy_conservation", "moist enthalpy drift < 1e-10");
    }
    // (c) sedimentation conserves water including surface precipitation
    {
        WeatherConfig cfg;
        cfg.nx = 4; cfg.ny = 4; cfg.nz = 14;
        cfg.dx = 500.0; cfg.dy = 500.0; cfg.dz = 300.0;
        cfg.pressureMode = PressureMode::Boussinesq;
        cfg.microphysics = MicrophysicsScheme::Full;
        cfg.enableSedimentation = true;
        WeatherModel3D m(cfg);
        m.initializeReferenceState(0.0, true);
        for (int k = 1; k < 7; ++k)
            for (int j = 0; j < cfg.ny; ++j)
                for (int i = 0; i < cfg.nx; ++i) {
                    int c = m.cidx(i, j, k);
                    m.qr[c] = 0.001;
                    m.qs[c] = 0.0005;
                    m.qi[c] = 0.0002;
                }
        double w0 = m.totalWaterKgInclPrecip();
        double h0 = m.totalMoistEnthalpyJ();
        EnergyDiagnostics ed0 = m.energyDiagnostics();
        for (int n = 0; n < 20; ++n) m.stepSedimentation(1.5);
        double w1 = m.totalWaterKgInclPrecip();
        double h1 = m.totalMoistEnthalpyJ();
        EnergyDiagnostics ed1 = m.energyDiagnostics();
        double p = m.totalPrecipKg();
        double pIce = m.totalPrecipIceKg();
        double lat0 = ed0.latent + ed0.precipLatent, lat1 = ed1.latent + ed1.precipLatent;
        printf("  sedimentation: water incl precip drift=%.2e | precip=%.4f kg (ice %.4f kg)\n",
               (w1 - w0) / w0, p, pIce);
        printf("  freezing fallout enthalpy: h drift=%.2e | air latent+precip storage drift=%.2e (precipLatent %.2f kJ)\n",
               (h1 - h0) / std::fabs(h0), (lat1 - lat0) / std::fabs(lat0), ed1.precipLatent * 1e-3);
        ck(p > 0.0 && pIce > 0.0 && rel(w1, w0, 1e-11), "sedimentation_water_conservation", "mass incl precip conserved < 1e-11");
        ck(rel(h1, h0, 1e-11) && rel(lat1, lat0, 1e-11), "sedimentation_enthalpy_conservation",
           "moist enthalpy incl frozen precip storage conserved < 1e-11");
    }
}

// ============================================================================
// T7. CFL stability
// ============================================================================
static void testCFL() {
    printf("\n--- T7: CFL stability ---\n");
    WeatherConfig cfg;
    cfg.nx = 12; cfg.ny = 12; cfg.nz = 12;
    cfg.dx = 500.0; cfg.dy = 500.0; cfg.dz = 300.0;
    cfg.pressureMode = PressureMode::Boussinesq;
    cfg.stratificationN = 0.01;
    cfg.turbulence = TurbulenceScheme::Smagorinsky;
    cfg.microphysics = MicrophysicsScheme::None;
    WeatherModel3D m(cfg);
    m.initializeReferenceState(0.3, true);
    auto setU = [&](double U) {
        for (int k = 0; k < cfg.nz; ++k)
            for (int j = 0; j < cfg.ny; ++j)
                for (int iu = 0; iu < cfg.nx; ++iu)
                    if (m.uFaceFluid(iu, j, k)) m.u[m.uidx(iu, j, k)] = U;
    };
    setU(15.0);
    double dtStable = m.stableTimeStep();
    double cflRate = m.maxCfl();
    printf("  U=15 m/s dx=500 dz=300: maxCflRate=%.4f 1/s, stableTimeStep=%.2f s\n", cflRate, dtStable);
    ck(dtStable > 10.0 && dtStable < 30.0, "stable_dt_advection_limited", "~0.7/(U/dx) = 23 s");
    double dt = 0.85 * dtStable;
    bool finite = true;
    double ke0 = m.kineticEnergyJ();
    for (int n = 0; n < 60; ++n) {
        m.step(dt);
        if (!finiteAll(m.u) || !finiteAll(m.theta)) { finite = false; break; }
    }
    double ke1 = m.kineticEnergyJ();
    printf("  60 steps dt=%.2f s: finite=%d lastMaxCfl=%.3f KE ratio=%.5f max|u|=%.2f\n",
           dt, (int)finite, m.lastMaxCfl, ke1 / ke0, m.maxVelocity());
    ck(finite && m.lastMaxCfl < 1.0, "cfl_stable_integration", "CFL < 1, no blow-up");
    ck(std::fabs(ke1 / ke0 - 1.0) < 0.05, "cfl_energy_bounded", "KE bounded over 60 steps");
}

// ============================================================================
// T8. Rotation: inertial oscillation, thermal wind (baroclinic), vortex
// ============================================================================
static void testRotation() {
    printf("\n--- T8: Rotation, baroclinic thermal wind, vortex ---\n");
    // (a) inertial oscillation du/dt = f v, dv/dt = -f u  -> exact period 2*pi/f
    {
        WeatherConfig cfg;
        cfg.nx = 6; cfg.ny = 6; cfg.nz = 6;
        cfg.dx = 1000.0; cfg.dy = 1000.0; cfg.dz = 500.0;
        cfg.pressureMode = PressureMode::Boussinesq;
        cfg.stratificationN = 0.0;
        cfg.coriolisF = 0.02;
        cfg.turbulence = TurbulenceScheme::None;
        cfg.microphysics = MicrophysicsScheme::None;
        WeatherModel3D m(cfg);
        m.initializeReferenceState(0.0, false);
        for (int k = 0; k < cfg.nz; ++k)
            for (int j = 0; j < cfg.ny; ++j)
                for (int iu = 0; iu < cfg.nx; ++iu)
                    if (m.uFaceFluid(iu, j, k)) m.u[m.uidx(iu, j, k)] = 5.0;
        double U0 = 5.0, f = cfg.coriolisF;
        double dt = 2.0, T = 2.0 * kPi / f;
        int nsteps = (int)std::round(T / dt);
        double maxErr = 0.0, ke0 = m.kineticEnergyJ(), keMin = 1e300, keMax = 0.0;
        for (int n = 1; n <= nsteps; ++n) {
            m.step(dt);
            double t = n * dt;
            double uEx = U0 * std::cos(f * t), vEx = -U0 * std::sin(f * t);
            int iu = 0, j = 0, k = 0;
            double uNum = 0.5 * (m.u[m.uidx(0, 0, 0)] + m.u[m.uidx(1, 0, 0)]);
            double vNum = 0.5 * (m.v[m.vidx(0, 0, 0)] + m.v[m.vidx(0, 1, 0)]);
            maxErr = std::max(maxErr, std::max(std::fabs(uNum - uEx), std::fabs(vNum - vEx)) / U0);
            double ke = m.kineticEnergyJ();
            keMin = std::min(keMin, ke); keMax = std::max(keMax, ke);
            (void)iu; (void)j; (void)k;
        }
        printf("  inertial osc: f=%.3f period=%.1f s, %d steps | max rel error=%.3e | KE range/KE0=[%.6f, %.6f]\n",
               f, T, nsteps, maxErr, keMin / ke0, keMax / ke0);
        ck(maxErr < 0.01, "inertial_oscillation_exact", "u,v match U cos(ft), -U sin(ft)");
        ck(std::fabs(keMax / ke0 - 1.0) < 1e-3 && std::fabs(keMin / ke0 - 1.0) < 1e-3,
           "coriolis_energy_conservation", "KE conserved in inertial oscillation");
    }
    // (b) baroclinic thermal wind balance: initialize a balanced thermal-wind state
    //     theta' = A cos(k y) sin(m z), u = U0 sin(k y) cos(m z), U0 = -g A k/(f m theta0)
    {
        WeatherConfig cfg;
        cfg.nx = 4; cfg.ny = 16; cfg.nz = 16;
        cfg.dx = 150000.0; cfg.dy = 150000.0; cfg.dz = 500.0;
        cfg.pressureMode = PressureMode::Boussinesq;
        cfg.stratificationN = 0.005;
        cfg.coriolisF = 5.0e-4;
        cfg.turbulence = TurbulenceScheme::None;
        cfg.microphysics = MicrophysicsScheme::None;
        WeatherModel3D m(cfg);
        m.initializeReferenceState(0.0, false);
        const double A = 2.0; // K
        const double H = cfg.nz * cfg.dz, Ly = cfg.ny * cfg.dy;
        const double ky = 2.0 * kPi / Ly, mz = kPi / H;
        const double U0 = -G0 * A * ky / (cfg.coriolisF * mz * cfg.theta0);
        for (int k = 0; k < cfg.nz; ++k) {
            double z = m.zCenter(k);
            for (int j = 0; j < cfg.ny; ++j) {
                double y = m.yCenter(j);
                double dth = A * std::cos(ky * y) * std::sin(mz * z);
                for (int i = 0; i < cfg.nx; ++i) m.theta[m.cidx(i, j, k)] += dth;
            }
        }
        for (int k = 0; k < cfg.nz; ++k) {
            double z = m.zCenter(k);
            for (int j = 0; j < cfg.ny; ++j) {
                double y = m.yCenter(j);
                double uu = U0 * std::sin(ky * y) * std::cos(mz * z);
                for (int iu = 0; iu < cfg.nx; ++iu)
                    if (m.uFaceFluid(iu, j, k)) m.u[m.uidx(iu, j, k)] = uu;
            }
        }
        double dt = 20.0;
        int nsteps = 400; // 8000 s = 4 f^-1 periods
        for (int n = 0; n < nsteps; ++n) m.step(dt);
        // regress du/dz on thermal wind -(g/(f theta0)) dtheta/dy over interior (y,z)
        double num = 0.0, den = 0.0, corrN = 0.0, corrD1 = 0.0, corrD2 = 0.0;
        for (int k = 2; k < cfg.nz - 2; ++k) {
            for (int j = 2; j < cfg.ny - 2; ++j) {
                double dthdy = (m.theta[m.cidx(1, j + 1, k)] - m.theta[m.cidx(1, j - 1, k)]) / (2.0 * cfg.dy);
                double dudz = (m.velocityUAtCell(1, j, k + 1) - m.velocityUAtCell(1, j, k - 1)) / (2.0 * cfg.dz);
                double tw = -(G0 / (cfg.coriolisF * cfg.theta0)) * dthdy;
                num += dudz * tw; den += tw * tw;
                corrN += dudz * tw; corrD1 += dudz * dudz; corrD2 += tw * tw;
            }
        }
        double ratio = (den > 0) ? num / den : 0.0;
        double corr = corrN / std::sqrt(std::max(corrD1 * corrD2, 1e-60));
        double wmax = 0.0, umax = 0.0;
        for (double x : m.w) wmax = std::max(wmax, std::fabs(x));
        for (double x : m.u) umax = std::max(umax, std::fabs(x));
        printf("  thermal wind: U0=%.3f m/s | <du/dz>/<tw> ratio=%.3f correlation=%.3f | max|u|=%.3f max|w|=%.4f CFL=%.3f\n",
               U0, ratio, corr, umax, wmax, m.lastMaxCfl);
        ck(ratio > 0.85 && ratio < 1.15 && corr > 0.95, "baroclinic_thermal_wind",
           "balanced thermal-wind state preserved (du/dz matches -(g/f theta0) dtheta/dy)");
        ck(wmax < 0.15 * umax, "baroclinic_quasi_geostrophic", "w << u in balanced baroclinic flow");
        ck(umax > 0.6 * std::fabs(U0), "baroclinic_jet_retained", "zonal jet amplitude preserved");
    }
    // (c) barotropic vortex persistence
    {
        WeatherConfig cfg;
        cfg.nx = 24; cfg.ny = 24; cfg.nz = 6;
        cfg.dx = 4000.0; cfg.dy = 4000.0; cfg.dz = 500.0;
        cfg.pressureMode = PressureMode::Boussinesq;
        cfg.stratificationN = 0.005;
        cfg.coriolisF = 1.0e-4;
        cfg.turbulence = TurbulenceScheme::None;
        cfg.microphysics = MicrophysicsScheme::None;
        WeatherModel3D m(cfg);
        m.initializeReferenceState(0.0, false);
        const double Lx = cfg.nx * cfg.dx, Ly = cfg.ny * cfg.dy;
        const double cx = 0.5 * Lx, cy = 0.5 * Ly, R = 12000.0, V0 = 10.0;
        // streamfunction psi = psi0 exp(-r^2/(2R^2)); u = -dpsi/dy, v = dpsi/dx
        // -> Vtheta = V0 * (r/R) * exp(-(r^2 - R^2)/(2 R^2)) peak ~ V0 at r=R
        auto vel = [&](double x, double y, double& uu, double& vv) {
            double dx = x - cx, dy = y - cy;
            double r2 = dx * dx + dy * dy;
            double core = std::exp(-(r2 - R * R) / (2.0 * R * R));
            // divergence-free swirl: u = -V0 * (dy/R) * exp(...), v = V0 * (dx/R) * exp(...)
            // magnitude = V0 (r/R) exp(-(r^2-R^2)/(2R^2)) -> max ~V0 at r=R
            uu = -V0 * (dy / R) * core;
            vv = V0 * (dx / R) * core;
        };
        for (int k = 0; k < cfg.nz; ++k) {
            for (int j = 0; j < cfg.ny; ++j)
                for (int iu = 0; iu <= cfg.nx; ++iu) {
                    int iim = iu % cfg.nx;
                    if (m.uFaceFluid(iim, j, k)) {
                        double uu, vv;
                        vel(iim * cfg.dx, (j + 0.5) * cfg.dy, uu, vv);
                        m.u[m.uidx(iim, j, k)] = uu;
                    }
                }
            for (int jv = 0; jv <= cfg.ny; ++jv)
                for (int i = 0; i < cfg.nx; ++i) {
                    int jjm = jv % cfg.ny;
                    if (m.vFaceFluid(i, jjm, k)) {
                        double uu, vv;
                        vel((i + 0.5) * cfg.dx, jjm * cfg.dy, uu, vv);
                        m.v[m.vidx(i, jjm, k)] = vv;
                    }
                }
        }
        // initial field is projected inside the first step() if divergent
        double ke0 = m.kineticEnergyJ();
        double dt = 30.0;
        for (int n = 0; n < 160; ++n) m.step(dt);
        double ke1 = m.kineticEnergyJ();
        double peak = 0.0;
        // analytic initial peak tangential speed for comparison
        double peak0 = 0.0;
        for (int k = 0; k < cfg.nz; ++k)
            for (int j = 0; j < cfg.ny; ++j)
                for (int i = 0; i < cfg.nx; ++i) {
                    double sp = std::hypot(m.velocityUAtCell(i, j, k), m.velocityVAtCell(i, j, k));
                    peak = std::max(peak, sp);
                }
        for (int k = 0; k < cfg.nz; ++k)
            for (int j = 0; j < cfg.ny; ++j)
                for (int i = 0; i < cfg.nx; ++i) {
                    double x = m.xCenter(i) - cx, y = m.yCenter(j) - cy;
                    double r2 = x * x + y * y;
                    double core = std::exp(-(r2 - R * R) / (2.0 * R * R));
                    double sp = V0 * (std::sqrt(r2) / R) * core;
                    peak0 = std::max(peak0, sp);
                }
        printf("  vortex: KE %.3e -> %.3e (ratio %.3f) | peak speed %.2f -> %.2f m/s | div=%.2e CFL=%.3f\n",
               ke0, ke1, ke1 / ke0, peak0, peak, m.maxAbsDivergence(), m.lastMaxCfl);
        ck(ke1 / ke0 > 0.75 && ke1 / ke0 < 1.05, "vortex_energy_retention", "vortex KE decays < 25% over ~1 rotation");
        ck(peak > 0.75 * peak0, "vortex_peak_speed", "peak tangential speed retained");
        ck(m.maxAbsDivergence() < 1e-6, "vortex_divfree", "divergence < 1e-6");
    }
}

// ============================================================================
// T9. Surface fluxes (Monin-Obukhov bulk)
// ============================================================================
static void testSurfaceFluxes() {
    printf("\n--- T9: Surface layer bulk fluxes ---\n");
    WeatherConfig cfg;
    cfg.nx = 4; cfg.ny = 4; cfg.nz = 10;
    cfg.dx = 1000.0; cfg.dy = 1000.0; cfg.dz = 200.0;
    cfg.pressureMode = PressureMode::Boussinesq;
    cfg.stratificationN = 0.01;
    cfg.surfaceFluxes = true;
    cfg.prognosticSkinTemp = false;
    cfg.surfaceType.assign(cfg.nx * cfg.ny, 1); // ocean
    cfg.surfaceTempK.assign(cfg.nx * cfg.ny, 301.5);
    cfg.surfaceAlbedo.assign(cfg.nx * cfg.ny, 0.06);
    WeatherModel3D m(cfg);
    m.initializeReferenceState(0.8, true);
    for (int k = 0; k < cfg.nz; ++k)
        for (int j = 0; j < cfg.ny; ++j)
            for (int iu = 0; iu < cfg.nx; ++iu)
                if (m.uFaceFluid(iu, j, k)) m.u[m.uidx(iu, j, k)] = 10.0; // 10 m/s wind
    SurfaceFluxDiagnostic d = m.surfaceFluxColumn(0, 0);
    double Tlow = m.tempAt(0, 0, 0);
    double qsatLow = satMixingRatio(m.surfaceT[0], m.presRef[0], false);
    printf("  U=%.1f m/s z1=%.0f m Ta=%.2f K Ts=%.2f K | Cd=%.2e Ch=%.2e zeta=%.3f u*=%.2f\n",
           d.windSpeed, d.heightM, Tlow, m.surfaceT[0], d.dragCd, d.heatCh, d.moninObukhovZeta, d.frictionVelocity);
    printf("  SHF=%.1f W/m2 LHF=%.1f W/m2 evap=%.2e kg/m2/s | qsat_surf=%.4f qv_air=%.4f\n",
           d.sensibleHeatWm2, d.latentHeatWm2, d.evaporationKgM2S, qsatLow, m.qv[0]);
    ck(d.dragCd > 5e-4 && d.dragCd < 3.5e-3, "bulk_drag_coefficient", "Cd ~ 1e-3 over ocean");
    ck(d.moninObukhovZeta < 0.0, "unstable_boundary_layer", "zeta < 0 when Ts > Ta");
    ck(d.sensibleHeatWm2 > 5.0 && d.sensibleHeatWm2 < 150.0, "sensible_heat_flux", "positive, plausible 10-100 W/m2");
    ck(d.latentHeatWm2 > 20.0 && d.latentHeatWm2 < 400.0, "latent_heat_flux", "positive evaporation, plausible");
    ck(d.evaporationKgM2S > 0.0 && d.frictionVelocity > 0.1 && d.frictionVelocity < 0.8, "friction_velocity", "u* ~ 0.3 m/s");
    double thBefore = m.theta[0], qvBefore = m.qv[0], uBefore = m.velocityUAtCell(0, 0, 0);
    m.applySurfaceFluxes(20.0);
    double thAfter = m.theta[0], qvAfter = m.qv[0], uAfter = m.velocityUAtCell(0, 0, 0);
    printf("  20 s surface step: theta %.4f -> %.4f K | qv %.5f -> %.5f | u %.3f -> %.3f m/s\n",
           thBefore, thAfter, qvBefore, qvAfter, uBefore, uAfter);
    ck(thAfter > thBefore, "surface_warms_air_theta", "sensible heat raises theta");
    ck(qvAfter > qvBefore, "surface_moistens_air", "evaporation raises qv");
    ck(uAfter < uBefore && uAfter > 0.9 * uBefore, "surface_drag_slows_wind", "weak drag over 20 s");
    // Exact finite-volume tendencies using cell thickness dz (not similarity height z1)
    {
        double Pi0 = exnerFunction(m.presRef[0]);
        double dthEx = d.sensibleHeatWm2 * 20.0 / (m.rho0Cell[0] * Cpd * cfg.dz) / Pi0;
        double dqvEx = d.evaporationKgM2S * 20.0 / (m.rho0Cell[0] * cfg.dz);
        double duEx = -d.dragCd * std::max(d.windSpeed, 0.1) * 10.0 / cfg.dz * 20.0;
        printf("  FV tendencies: dtheta=%.6f (exp %.6f) dqv=%.3e (exp %.3e) du=%.5f (exp %.5f)\n",
               thAfter - thBefore, dthEx, qvAfter - qvBefore, dqvEx, uAfter - uBefore, duEx);
        ck(rel(thAfter - thBefore, dthEx, 1e-9) && rel(qvAfter - qvBefore, dqvEx, 1e-9),
           "surface_scalar_fv_tendency", "dtheta=SHF dt/(rho cp dz Pi), dqv=E dt/(rho dz)");
        ck(rel(uAfter - uBefore, duEx, 1e-9), "surface_drag_fv_exact",
           "du = -Cd Ueff u dt/dz (finite volume, not z1)");
    }

    // prognostic slab skin temperature: C dTs/dt = SW + LW - SH - LH
    WeatherConfig cs = cfg;
    cs.nx = 1; cs.ny = 1; cs.nz = 4;
    cs.prognosticSkinTemp = true;
    cs.skinHeatCapacity = 2.0e6;
    cs.surfaceType.assign(1, 1);
    cs.surfaceTempK.assign(1, 301.5);
    cs.surfaceAlbedo.assign(1, 0.06);
    cs.externalSwAbsorbed.assign(1, 200.0);
    cs.externalLwNet.assign(1, -50.0);
    WeatherModel3D ms(cs);
    ms.initializeReferenceState(0.8, true);
    SurfaceFluxDiagnostic dsk = ms.surfaceFluxColumn(0, 0);
    double Ts0 = ms.surfaceT[0];
    ms.applySurfaceFluxes(100.0);
    double dTsNum = ms.surfaceT[0] - Ts0;
    double dTsEx = 100.0 * (200.0 - 50.0 - dsk.sensibleHeatWm2 - dsk.latentHeatWm2) / 2.0e6;
    printf("  slab skin temp over 100 s: Ts %.4f -> %.4f K (dTs=%.5f, budget=%.5f K)\n",
           Ts0, ms.surfaceT[0], dTsNum, dTsEx);
    ck(dTsNum > 0.0 && rel(dTsNum, dTsEx, 1e-6), "skin_temperature_energy_budget",
       "C dTs/dt = SW + LW - SH - LH");

    // Coupled atmosphere + slab energy and water conservation under external
    // SW+LW forcing (multiple columns, prognostic slab, radiation off).
    {
        WeatherConfig ce;
        ce.nx = 4; ce.ny = 4; ce.nz = 6;
        ce.dx = 1000.0; ce.dy = 1000.0; ce.dz = 200.0;
        ce.pressureMode = PressureMode::Boussinesq;
        ce.stratificationN = 0.01;
        ce.surfaceFluxes = true;
        ce.prognosticSkinTemp = true;
        ce.skinHeatCapacity = 2.0e6;
        ce.turbulence = TurbulenceScheme::None;
        ce.microphysics = MicrophysicsScheme::None;
        const int ncol = ce.nx * ce.ny;
        ce.surfaceType.assign(ncol, 1);
        ce.surfaceTempK.assign(ncol, 301.5);
        ce.surfaceAlbedo.assign(ncol, 0.06);
        ce.externalSwAbsorbed.assign(ncol, 300.0);
        ce.externalLwNet.assign(ncol, -80.0);
        WeatherModel3D cm(ce);
        cm.initializeReferenceState(0.8, true);
        for (int k = 0; k < ce.nz; ++k)
            for (int j = 0; j < ce.ny; ++j)
                for (int iu = 0; iu < ce.nx; ++iu)
                    if (cm.uFaceFluid(iu, j, k)) cm.u[cm.uidx(iu, j, k)] = 8.0;
        const double dtc = 600.0;
        const double area = ce.dx * ce.dy;
        double evapSum = 0.0;
        for (int j = 0; j < ce.ny; ++j)
            for (int i = 0; i < ce.nx; ++i) evapSum += cm.surfaceFluxColumn(i, j).evaporationKgM2S;
        EnergyDiagnostics e0 = cm.energyDiagnostics();
        double sumTs0 = 0.0;
        for (double x : cm.surfaceT) sumTs0 += x;
        double water0 = cm.totalWaterKg();
        cm.applySurfaceFluxes(dtc);
        EnergyDiagnostics e1 = cm.energyDiagnostics();
        double sumTs1 = 0.0;
        for (double x : cm.surfaceT) sumTs1 += x;
        double water1 = cm.totalWaterKg();
        double dE = ((e1.internal + e1.latent) - (e0.internal + e0.latent))
                    + ce.skinHeatCapacity * (sumTs1 - sumTs0) * area;
        double expectedE = (300.0 - 80.0) * dtc * area * ncol;
        double dW = water1 - water0;
        double expectedW = evapSum * dtc * area;
        printf("  coupled atm+slab energy: dE+slab=%.6e expected=%.6e (%+.2e rel) | dW=%.4e expected=%.4e (%+.2e rel)\n",
               dE, expectedE, (dE - expectedE) / std::fabs(expectedE),
               dW, expectedW, (dW - expectedW) / std::fabs(expectedW));
        ck(rel(dE, expectedE, 1e-9), "coupled_atmosphere_slab_energy",
           "d(internal+latent)+C*dTs = (SW+LW)*dt*area");
        ck(rel(dW, expectedW, 1e-9) && dW > 0.0, "coupled_evaporation_water",
           "column water gain = E*dt*area");
    }

    // Evaporation into a saturated layer: excess vapour condenses conserving
    // total water and moist enthalpy (replaces the old silent qv clip).
    {
        WeatherConfig cc;
        cc.nx = 1; cc.ny = 1; cc.nz = 4;
        cc.dx = 500.0; cc.dy = 500.0; cc.dz = 200.0;
        cc.pressureMode = PressureMode::Boussinesq;
        cc.stratificationN = 0.0;
        cc.surfaceFluxes = true;
        cc.prognosticSkinTemp = false;
        cc.turbulence = TurbulenceScheme::None;
        cc.microphysics = MicrophysicsScheme::None;
        cc.surfaceType.assign(1, 1);
        cc.surfaceTempK.assign(1, 305.0);
        cc.surfaceAlbedo.assign(1, 0.06);
        WeatherModel3D cm(cc);
        cm.initializeReferenceState(1.0, true);
        for (int k = 0; k < cc.nz; ++k)
            for (int j = 0; j < cc.ny; ++j)
                for (int iu = 0; iu < cc.nx; ++iu)
                    if (cm.uFaceFluid(iu, j, k)) cm.u[cm.uidx(iu, j, k)] = 10.0;
        SurfaceFluxDiagnostic df = cm.surfaceFluxColumn(0, 0);
        double h0 = cm.totalMoistEnthalpyJ();
        double w0 = cm.totalWaterKg();
        const double dtc = 3000.0;
        cm.applySurfaceFluxes(dtc);
        double h1 = cm.totalMoistEnthalpyJ();
        double w1 = cm.totalWaterKg();
        double area = cc.dx * cc.dy;
        double qcLow = cm.qc[cm.cidx(0, 0, 0)];
        double expectedW = df.evaporationKgM2S * dtc * area;
        double expectedH = (df.sensibleHeatWm2 + df.latentHeatWm2) * dtc * area;
        printf("  condensation branch: qc(low)=%.3e g/kg dH=%.4e (exp %.4e) dW=%.4e (exp %.4e)\n",
               1e3 * qcLow, h1 - h0, expectedH, w1 - w0, expectedW);
        ck(qcLow > 0.0 && rel(w1 - w0, expectedW, 1e-9) && rel(h1 - h0, expectedH, 1e-9),
           "surface_condensation_conserving",
           "excess vapour condenses to qc; water & moist enthalpy conserved");
    }

    // Uniform-wind drag is exact per face and independent of column count
    {
        const int nxs[2] = {8, 16};
        double achieved[2] = {0.0, 0.0};
        bool allFacesOk = true;
        double maxRelErr = 0.0;
        for (int ic = 0; ic < 2; ++ic) {
            WeatherConfig cd = cfg;
            cd.nx = nxs[ic]; cd.ny = 4; cd.nz = 6;
            cd.prognosticSkinTemp = false;
            cd.surfaceFluxes = true;
            cd.surfaceType.assign(cd.nx * cd.ny, 1);
            cd.surfaceTempK.assign(cd.nx * cd.ny, 301.5);
            cd.surfaceAlbedo.assign(cd.nx * cd.ny, 0.06);
            WeatherModel3D dm(cd);
            dm.initializeReferenceState(0.8, true);
            for (int k = 0; k < cd.nz; ++k)
                for (int j = 0; j < cd.ny; ++j)
                    for (int iu = 0; iu < cd.nx; ++iu)
                        if (dm.uFaceFluid(iu, j, k)) dm.u[dm.uidx(iu, j, k)] = 10.0;
            SurfaceFluxDiagnostic dg = dm.surfaceFluxColumn(0, 0);
            const double dtg = 20.0;
            dm.applySurfaceFluxes(dtg);
            double dUex = -dg.dragCd * std::max(dg.windSpeed, 0.1) * 10.0 / cd.dz * dtg;
            double dUach = dm.velocityUAtCell(0, 0, 0) - 10.0;
            achieved[ic] = dUach;
            maxRelErr = std::max(maxRelErr, std::fabs(dUach - dUex) / std::fabs(dUex));
            for (int j = 0; j < cd.ny; ++j)
                for (int iu = 0; iu < cd.nx; ++iu) {
                    if (!dm.uFaceFluid(iu, j, 0)) continue;
                    if (std::fabs(dm.u[dm.uidx(iu, j, 0)] - (10.0 + dUex)) > 1e-10) allFacesOk = false;
                }
        }
        printf("  drag nx=8 du=%.6f, nx=16 du=%.6f (diff %.2e) | max face rel err=%.2e all_faces=%d\n",
               achieved[0], achieved[1], std::fabs(achieved[0] - achieved[1]), maxRelErr, (int)allFacesOk);
        ck(allFacesOk && maxRelErr < 1e-12 && std::fabs(achieved[0] - achieved[1]) < 1e-14,
           "surface_drag_face_exact_uniform",
           "every face du=-Cd U^2 dt/dz; identical for nx=8 and nx=16");
    }
}

// ============================================================================
// T10. Radiation: two-stream SW/LW energy balance, greenhouse effect
// ============================================================================
static void testRadiation() {
    printf("\n--- T10: Two-stream radiation ---\n");
    WeatherConfig cfg;
    cfg.nx = 1; cfg.ny = 1; cfg.nz = 64;
    cfg.dx = 1000.0; cfg.dy = 1000.0; cfg.dz = 500.0; // 0-32 km
    cfg.pressureMode = PressureMode::Anelastic;
    cfg.radiation = true;
    cfg.solarConstant = 1361.0;
    cfg.cosSolarZenith = 0.6;
    cfg.co2ppm = 415.0;
    cfg.surfaceAlbedo.assign(1, 0.20);
    cfg.surfaceTempK.assign(1, 288.15);
    cfg.microphysics = MicrophysicsScheme::None;
    cfg.turbulence = TurbulenceScheme::None;
    WeatherModel3D m(cfg);
    m.initializeReferenceState(0.5, true);
    // realistic dry stratosphere: fixed 4 ppmv water vapour above 12 km
    for (int k = 0; k < cfg.nz; ++k)
        if (m.zCenter(k) > 12000.0) m.qv[m.cidx(0, 0, k)] = 4.0e-6;
    m.computeRadiation();
    double incoming = cfg.solarConstant * cfg.cosSolarZenith;
    double area = cfg.dx * cfg.dy;
    double swAtmAbs = 0.0, lwAtmAbs = 0.0;
    double swMaxStrat = 0.0;
    for (int k = 0; k < cfg.nz; ++k) {
        int c = m.cidx(0, 0, k);
        double rho = m.rho0Cell[c];
        swAtmAbs += m.swHeating[c] * rho * Cpd * cfg.dz;
        lwAtmAbs += m.lwHeating[c] * rho * Cpd * cfg.dz;
        if (m.zCenter(k) > 18000.0) swMaxStrat = std::max(swMaxStrat, m.swHeating[c]);
    }
    double surfSw = m.surfaceSWAbs[0];
    double surfLwNet = m.surfaceLWNet[0]; // down - up
    double lwDown = m.lwDownSurfCol[0];
    double lwUp = lwDown - surfLwNet;
    double olr = m.olrCol[0];
    double swUp = m.swUpToaCol[0];
    double swResidual = incoming - swUp - surfSw - swAtmAbs;
    double lwResidual = (-surfLwNet) - olr - lwAtmAbs; // U_surf - D_surf - OLR = lwAtmAbs
    printf("  SW: in=%.1f out(TOA)=%.1f surfAbs=%.1f atmAbs=%.1f residual=%.2e W/m2\n",
           incoming, swUp, surfSw, swAtmAbs, swResidual);
    printf("  LW: OLR=%.1f lwDown(surf)=%.1f lwUp(surf)=%.1f netSurf=%.1f atmAbs=%.1f residual=%.2e W/m2\n",
           olr, lwDown, lwUp, surfLwNet, lwAtmAbs, lwResidual);
    printf("  stratospheric SW heating max=%.3e K/s (%.2f K/day)\n", swMaxStrat, swMaxStrat * 86400.0);
    ck(std::fabs(swResidual) < 1e-6 * incoming, "sw_energy_conservation", "in = reflected + surface + atmosphere");
    ck(std::fabs(lwResidual) < 1e-6 * std::max(std::fabs(olr), 1.0), "lw_energy_conservation", "column longwave budget closes");
    ck(swAtmAbs > 20.0 && swAtmAbs < 260.0, "sw_atmosphere_absorption", "plausible 20-260 W/m2 clear sky");
    ck(surfSw > 350.0 && surfSw < incoming, "sw_surface_absorption", "plausible clear-sky surface solar");
    ck(olr > 180.0 && olr < 340.0, "olr_plausible", "clear-sky OLR 180-340 W/m2");
    ck(lwDown > 180.0 && lwDown < 430.0, "lw_down_plausible", "downwelling LW 180-430 W/m2");
    ck(surfLwNet < 0.0 && lwUp > 300.0, "lw_surface_cools", "upward emission exceeds downwelling");
    // LW cooling in upper troposphere
    int kUT = 20; // ~10 km
    printf("  LW heating at z=%.0f m: %.3e K/s (%.2f K/day), SW: %.3e K/s\n",
           m.zCenter(kUT), m.lwHeating[m.cidx(0, 0, kUT)], m.lwHeating[m.cidx(0, 0, kUT)] * 86400.0,
           m.swHeating[m.cidx(0, 0, kUT)]);
    ck(m.lwHeating[m.cidx(0, 0, kUT)] < -2e-6, "lw_upper_troposphere_cooling",
       "LW cooling at 10 km < -2e-6 K/s (> 0.17 K/day)");
    ck(swMaxStrat > 0.0, "ozone_uv_absorption_heats_stratosphere", "SW heating in 18-32 km layer");

    // cloud-radiation interaction: insert liquid cloud 2-4 km
    double olrClear = olr, lwDownClear = lwDown, swUpClear = swUp, surfSwClear = surfSw;
    for (int k = 0; k < cfg.nz; ++k) {
        double z = m.zCenter(k);
        if (z >= 2000.0 && z <= 4000.0) m.qc[m.cidx(0, 0, k)] = 2.0e-4;
    }
    m.computeRadiation();
    double olrC = m.olrCol[0], lwDownC = m.lwDownSurfCol[0], swUpC = m.swUpToaCol[0], surfSwC = m.surfaceSWAbs[0];
    printf("  cloud: OLR %.1f -> %.1f | LWdown %.1f -> %.1f | SWup %.1f -> %.1f | SWsurf %.1f -> %.1f W/m2 | tau_c=%.1f\n",
           olrClear, olrC, lwDownClear, lwDownC, swUpClear, swUpC, surfSwClear, surfSwC, m.cloudOpticalDepthSW(0, 0, 1));
    ck(olrC < olrClear - 10.0, "cloud_greenhouse_olr_reduction", "cloud reduces OLR > 10 W/m2");
    ck(lwDownC > lwDownClear + 10.0, "cloud_enhances_downwelling_lw", "cloud LW downwelling increases");
    ck(swUpC > swUpClear + 30.0, "cloud_albedo_increase", "cloud raises reflected SW");
    ck(surfSwC < surfSwClear - 20.0, "cloud_shades_surface", "surface solar absorption drops");

    // Coupled radiation + surface fluxes + prognostic slab energy conservation
    // (operator-split stage of step: SW/LW atmospheric absorption + slab exchange)
    {
        WeatherConfig cr;
        cr.nx = 2; cr.ny = 2; cr.nz = 16;
        cr.dx = 1000.0; cr.dy = 1000.0; cr.dz = 500.0;
        cr.pressureMode = PressureMode::Boussinesq;
        cr.stratificationN = 0.01;
        cr.radiation = true;
        cr.solarConstant = 1361.0;
        cr.cosSolarZenith = 0.6;
        cr.co2ppm = 415.0;
        cr.surfaceFluxes = true;
        cr.prognosticSkinTemp = true;
        cr.skinHeatCapacity = 2.0e6;
        cr.turbulence = TurbulenceScheme::None;
        cr.microphysics = MicrophysicsScheme::None;
        const int ncol = cr.nx * cr.ny;
        cr.surfaceAlbedo.assign(ncol, 0.20);
        cr.surfaceTempK.assign(ncol, 290.0);
        WeatherModel3D cm(cr);
        cm.initializeReferenceState(0.5, true);
        const double dtc = 100.0;
        const double area = cr.dx * cr.dy;
        cm.computeRadiation();
        EnergyDiagnostics e0 = cm.energyDiagnostics();
        double sumTs0 = 0.0;
        for (double x : cm.surfaceT) sumTs0 += x;
        double incoming = cr.solarConstant * cr.cosSolarZenith;
        double toaSum = 0.0;
        for (int col = 0; col < ncol; ++col)
            toaSum += incoming - cm.swUpToaCol[col] - cm.olrCol[col];
        for (int k = 0; k < cr.nz; ++k)
            for (int j = 0; j < cr.ny; ++j)
                for (int i = 0; i < cr.nx; ++i) {
                    int c = cm.cidx(i, j, k);
                    cm.theta[c] += dtc * cm.radHeating[c];
                }
        cm.applySurfaceFluxes(dtc);
        EnergyDiagnostics e1 = cm.energyDiagnostics();
        double sumTs1 = 0.0;
        for (double x : cm.surfaceT) sumTs1 += x;
        double dE = ((e1.internal + e1.latent) - (e0.internal + e0.latent))
                    + cr.skinHeatCapacity * (sumTs1 - sumTs0) * area;
        double expected = toaSum * area * dtc;
        printf("  rad+surface+slab energy: dE=%.6e expected(TOA)=%.6e (%+.2e rel)\n",
               dE, expected, (dE - expected) / std::fabs(expected));
        ck(rel(dE, expected, 1e-8), "coupled_rad_surface_slab_energy",
           "d(atm int+lat)+C*dTs = (SWin-SWup-OLR) dt area");
    }

    // night: zero solar
    cfg.cosSolarZenith = 0.0;
    WeatherModel3D mn(cfg);
    mn.initializeReferenceState(0.5, true);
    for (int k = 0; k < cfg.nz; ++k)
        if (mn.zCenter(k) > 12000.0) mn.qv[mn.cidx(0, 0, k)] = 4.0e-6;
    mn.computeRadiation();
    double swSum = 0.0;
    for (double x : mn.swHeating) swSum += std::fabs(x);
    ck(mn.radiationIncomingSw == 0.0 && mn.radiationOutgoingSw < 1e-9 && swSum < 1e-12 &&
       mn.olrCol[0] > 100.0, "night_zero_solar_olr_continues", "no SW at night, LW persists");
    (void)area;
}

// ============================================================================
// T11. Terrain lower boundary
// ============================================================================
static void testTerrain() {
    printf("\n--- T11: Terrain lower boundary ---\n");
    WeatherConfig cfg;
    cfg.nx = 20; cfg.ny = 6; cfg.nz = 12;
    cfg.dx = 1000.0; cfg.dy = 1000.0; cfg.dz = 500.0; // 6 km
    cfg.pressureMode = PressureMode::Boussinesq;
    cfg.stratificationN = 0.01;
    cfg.theta0 = 300.0; cfg.rho0 = 1.2;
    cfg.turbulence = TurbulenceScheme::None;
    cfg.microphysics = MicrophysicsScheme::None;
    const int nx = cfg.nx, ny = cfg.ny, nz = cfg.nz;
    cfg.terrainHeight.assign(nx * ny, 0.0);
    double cx = 0.5 * nx * cfg.dx, cy = 0.5 * ny * cfg.dy;
    double H0 = 1500.0, sig = 1500.0;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            double x = (i + 0.5) * cfg.dx - cx, y = (j + 0.5) * cfg.dy - cy;
            double r2 = x * x + y * y;
            cfg.terrainHeight[j * nx + i] = H0 * std::exp(-r2 / (2.0 * sig * sig));
        }
    WeatherModel3D m(cfg);
    m.initializeReferenceState(0.0, false);
    int ic = nx / 2, jc = ny / 2, ie = 2, je = 2;
    printf("  terrain: h(center)=%.0f m -> kbot=%d (zc=%.0f m), h(edge)=%.1f m -> kbot=%d\n",
           m.terrain[m.colidx(ic, jc)], m.kbot[m.colidx(ic, jc)], m.zCenter(m.kbot[m.colidx(ic, jc)]),
           m.terrain[m.colidx(ie, je)], m.kbot[m.colidx(ie, je)]);
    ck(m.kbot[m.colidx(ic, jc)] == 3 && m.kbot[m.colidx(ie, je)] == 0, "terrain_mask_kbot", "hill columns masked below terrain");
    // rest state over terrain (dry hydrostatic): should stay at rest
    for (int n = 0; n < 5; ++n) m.step(1.0);
    double wmax = 0.0, solidVel = 0.0;
    for (double x : m.w) wmax = std::max(wmax, std::fabs(x));
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                if (!m.isFluid(i, j, k)) {
                    for (double x : {m.velocityUAtCell(i, j, k), m.velocityVAtCell(i, j, k), m.velocityWAtCell(i, j, k)})
                        solidVel = std::max(solidVel, std::fabs(x));
                }
            }
    printf("  rest over terrain: max|w|=%.3e solid-cell max|v|=%.3e div=%.3e\n", wmax, solidVel, m.maxAbsDivergence());
    ck(wmax < 1e-9 && solidVel < 1e-12, "terrain_rest_state", "no spurious flow, solid cells immobile");
    // wind over hill: upslope lifting and mass/divergence conservation
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int iu = 0; iu < nx; ++iu)
                if (m.uFaceFluid(iu, j, k)) m.u[m.uidx(iu, j, k)] = 10.0;
    double dt = 4.0;
    for (int n = 0; n < 45; ++n) m.step(dt);
    double upslopeW = 0.0, leeW = 0.0;
    int nUp = 0, nLee = 0;
    for (int j = 0; j < ny; ++j) {
        int kb = m.kbot[m.colidx(ic - 3, j)];
        upslopeW += m.w[m.widx(ic - 3, j, kb + 1)]; nUp++;
        int kb2 = m.kbot[m.colidx(ic + 3, j)];
        leeW += m.w[m.widx(ic + 3, j, kb2 + 1)]; nLee++;
    }
    upslopeW /= std::max(nUp, 1); leeW /= std::max(nLee, 1);
    // check terrain-face w is zero and fluid columns have no flow into terrain
    double wTerrainMax = 0.0;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            int kb = m.kbot[m.colidx(i, j)];
            if (kb > 0 && kb < nz) wTerrainMax = std::max(wTerrainMax, std::fabs(m.w[m.widx(i, j, kb)]));
        }
    printf("  wind over hill: mean w(upslope, lowest face)=%.3f m/s, w(lee)=%.3f m/s | w(terrain)=%.2e | div=%.2e CFL=%.3f\n",
           upslopeW, leeW, wTerrainMax, m.maxAbsDivergence(), m.lastMaxCfl);
    ck(wTerrainMax < 1e-12, "terrain_no_normal_flow", "w=0 at terrain boundary");
    ck(upslopeW > 0.05, "upslope_lifting", "positive w on windward slope");
    ck(m.maxAbsDivergence() < 1e-6, "terrain_divergence_free", "divergence < 1e-6 over terrain");
    // surface flux height uses terrain elevation
    cfg.surfaceFluxes = true;
    cfg.surfaceTempK.assign(nx * ny, 295.0);
    WeatherModel3D ms(cfg);
    ms.initializeReferenceState(0.0, false);
    SurfaceFluxDiagnostic dc = ms.surfaceFluxColumn(ic, jc);
    SurfaceFluxDiagnostic de = ms.surfaceFluxColumn(ie, je);
    printf("  surface flux height: hill z1=%.0f m, plain z1=%.0f m (terrain %.0f m)\n",
           dc.heightM, de.heightM, ms.terrain[ms.colidx(ic, jc)]);
    ck(rel(dc.heightM, ms.zCenter(ms.kbot[ms.colidx(ic, jc)]) - ms.terrain[ms.colidx(ic, jc)], 1e-9) &&
       dc.heightM != de.heightM, "terrain_surface_flux_height", "flux reference height = zc[kbot] - terrain");
}

// ============================================================================
// T12. Subgrid turbulence closures and Marshall-Palmer rain fall speed
// ============================================================================
static void testTurbulenceAndRain() {
    printf("\n--- T12: Turbulence closures & Marshall-Palmer rain ---\n");
    // (a) mass-weighted Marshall-Palmer fall speed
    {
        WeatherConfig cfg;
        cfg.nx = 1; cfg.ny = 1; cfg.nz = 2;
        cfg.pressureMode = PressureMode::Boussinesq;
        WeatherModel3D m(cfg);
        double v0 = m.rainFallSpeedMps(1.2, 0.0);
        double v1 = m.rainFallSpeedMps(1.2, 1.0e-3);
        double v4 = m.rainFallSpeedMps(1.2, 4.0e-3);
        double v10 = m.rainFallSpeedMps(1.2, 1.0e-2);
        printf("  MP mass-weighted vt(rho=1.2): qr=1e-3 -> %.3f m/s, 4e-3 -> %.3f, 1e-2 -> %.3f\n", v1, v4, v10);
        ck(v0 == 0.0 && v1 > 5.0 && v1 < 7.0 && v4 > v1 && v10 > v4 && v10 < 9.0,
           "marshall_palmer_fall_speed", "mass-weighted vt(1 g/kg) ~ 5-7 m/s, increases with qr");
    }
    // (b) Smagorinsky-Lilly analytic eddy viscosity on uniform shear
    {
        WeatherConfig cfg;
        cfg.nx = 4; cfg.ny = 4; cfg.nz = 12;
        cfg.dx = 500.0; cfg.dy = 500.0; cfg.dz = 300.0;
        cfg.pressureMode = PressureMode::Boussinesq;
        cfg.stratificationN = 0.0;
        cfg.turbulence = TurbulenceScheme::Smagorinsky;
        cfg.smagorinskyCs = 0.18;
        WeatherModel3D m(cfg);
        m.initializeReferenceState(0.0, false);
        const double S = 0.01; // du/dz [1/s]
        for (int k = 0; k < cfg.nz; ++k)
            for (int j = 0; j < cfg.ny; ++j)
                for (int iu = 0; iu <= cfg.nx; ++iu)
                    if (m.uFaceFluid(iu, j, k)) m.u[m.uidx(iu, j, k)] = S * m.zCenter(k);
        m.computeEddyDiffusivities();
        const double Delta = std::cbrt(cfg.dx * cfg.dy * cfg.dz);
        const double kmEx = (cfg.smagorinskyCs * Delta) * (cfg.smagorinskyCs * Delta) * S;
        int c = m.cidx(1, 1, 6);
        printf("  Smagorinsky neutral shear: km=%.6e analytic=%.6e kh/km=%.4f\n",
               m.km[c], kmEx, m.kh[c] / m.km[c]);
        ck(rel(m.km[c], kmEx, 1e-9) && rel(m.kh[c] / m.km[c], 1.0 / 0.7, 1e-9),
           "smagorinsky_neutral_viscosity", "km=(Cs*Delta)^2*|du/dz|, Pr_t=0.7");
        // stable stratification: Ri = N^2/S^2 = 0.09 -> Fm = sqrt(1 - Ri/0.25) = 0.8
        const double N = 0.003;
        for (int k = 0; k < cfg.nz; ++k)
            for (int j = 0; j < cfg.ny; ++j)
                for (int i = 0; i < cfg.nx; ++i) {
                    double z = m.zCenter(k);
                    m.theta[m.cidx(i, j, k)] += cfg.theta0 * N * N * z / cfg.gravity;
                }
        m.computeEddyDiffusivities();
        double Ri = N * N / (S * S);
        double Fm = std::sqrt(1.0 - Ri / 0.25);
        int c2 = m.cidx(1, 1, 6);
        printf("  Smagorinsky stratified: Ri=%.3f Fm=%.3f km=%.6e analytic=%.6e\n", Ri, Fm, m.km[c2], kmEx * Fm);
        ck(rel(m.km[c2], kmEx * Fm, 1e-6), "smagorinsky_stability_reduction", "Fm=sqrt(1-Ri/Ri_c), Ri_c=0.25");
    }
    // (c) Deardorff (1980) level-1 closure and TKE dissipation
    {
        WeatherConfig cfg;
        cfg.nx = 4; cfg.ny = 4; cfg.nz = 8;
        cfg.dx = 500.0; cfg.dy = 500.0; cfg.dz = 300.0;
        cfg.pressureMode = PressureMode::Boussinesq;
        cfg.stratificationN = 0.0;
        cfg.coriolisF = 0.0;
        cfg.turbulence = TurbulenceScheme::Deardorff;
        cfg.tkeBackground = 1.0e-9;
        cfg.microphysics = MicrophysicsScheme::None;
        WeatherModel3D m(cfg);
        m.initializeReferenceState(0.0, false);
        std::fill(m.tke.begin(), m.tke.end(), 0.01);
        m.computeEddyDiffusivities();
        const double Delta = std::cbrt(cfg.dx * cfg.dy * cfg.dz);
        int c = m.cidx(1, 1, 4);
        double e0 = 0.01;
        double kmEx = 0.1 * Delta * std::sqrt(e0);
        printf("  Deardorff: km=%.6e analytic=%.6e kh/km=%.3f ke/km=%.3f\n",
               m.km[c], kmEx, m.kh[c] / m.km[c], m.ke[c] / m.km[c]);
        ck(rel(m.km[c], kmEx, 1e-12) && rel(m.kh[c] / m.km[c], 3.0, 1e-12) &&
           rel(m.ke[c] / m.km[c], 2.0, 1e-12), "deardorff_level1_diffusivities",
           "km=0.1*l*sqrt(e), kh=3km, ke=2km for N=0 (l=Delta)");
        // zero shear / neutral: TKE dissipates at cEps*e^1.5/l, cEps = 0.93
        double dt = 10.0;
        m.step(dt);
        double cEps = 0.19 + 0.74;
        double eps = cEps * e0 * std::sqrt(e0) / Delta;
        double eEx = e0 - dt * eps;
        double eNum = m.tke[c];
        printf("  Deardorff TKE decay over %.0f s: e %.6f -> %.6f (analytic %.6f, rel err %.2e)\n",
               dt, e0, eNum, eEx, std::fabs(eNum - eEx) / e0);
        ck(rel(eNum, eEx, 1e-6), "deardorff_tke_dissipation_rate",
           "de/dt = -cEps*e^(3/2)/l (Heun stage average exact)");
    }
}

// ============================================================================
int main() {
    setvbuf(stdout, nullptr, _IONBF, 0);
    printf("=== weather3d_test: 3D atmospheric weather dynamics verification ===\n");
    testThermodynamics();
    testHydrostatic();
    double dryErr = 0, dryCfl = 0;
    testDryGravityWave(dryErr, dryCfl);
    double moistErr = 0, Nm = 0;
    testMoistGravityWave(moistErr, Nm);
    testMoistConvection();
    testConservation();
    testCFL();
    testRotation();
    testSurfaceFluxes();
    testRadiation();
    testTerrain();
    testTurbulenceAndRain();
    printf("\n=== SUMMARY: %d PASS, %d FAIL ===\n", g_pass, g_fail);
    printf("key numbers: dry wave rel err=%.3f%%, moist wave rel err=%.2f%%, N_m=%.4f 1/s\n",
           100.0 * dryErr, 100.0 * moistErr, Nm);
    return g_fail == 0 ? 0 : 1;
}
