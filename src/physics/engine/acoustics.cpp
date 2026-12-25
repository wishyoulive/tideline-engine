#include "physics/engine/acoustics.h"

#include <algorithm>
#include <complex>
#include <limits>

namespace tl::phys {

namespace {
constexpr double kRhoAirDry = 1.2041;
constexpr double kMolarMassDryAir = 0.0289644;  // kg/mol
constexpr double kMolarMassWater = 0.01801528;  // kg/mol
constexpr double kGasConstant = 8.314462618;    // J/(mol K)
constexpr double kT0Iso = 293.15;               // ISO 9613-1 reference temperature [K]
constexpr double kP0IsoKPa = 101.325;           // ISO 9613-1 reference pressure [kPa]
constexpr double kDbPerNp = 20.0 / 2.302585092994046; // 8.685889638...

inline double clampd(double v, double lo, double hi) { return v < lo ? lo : (v > hi ? hi : v); }
// Face density: arithmetic mean (the face control volume straddles half of each adjacent
// cell, finite-volume averaging). On a grid-aligned interface this reproduces the exact
// normal-incidence impedance reflection/transmission coefficient R=(Z2-Z1)/(Z2+Z1).
inline double faceDensity(double a, double b) { return 0.5 * (a + b); }

} // namespace

// =============================================================================================
// Air / water media
// =============================================================================================

double saturationVaporPressureAirPa(double tempK) {
    // Buck (1981), J. Appl. Meteorol. 20, 1527-1532 (over liquid water, enhancement factor ~1
    // ignored at 1 atm; accurate to ~0.05% for -30..50 C).
    double tc = tempK - 273.15;
    return 611.21 * std::exp((18.678 - tc / 234.5) * (tc / (257.14 + tc)));
}

double acousticAirDensityKgM3(double tempK, double relHumidityPct, double pressurePa) {
    double T = std::max(tempK, 1.0);
    double p = std::max(pressurePa, 1.0);
    double rh = clampd(relHumidityPct, 0.0, 100.0) * 0.01;
    double psat = std::min(saturationVaporPressureAirPa(T), 0.98 * p);
    double xw = rh * psat / p; // water vapour mole fraction (ideal mixture)
    double M = (1.0 - xw) * kMolarMassDryAir + xw * kMolarMassWater;
    return p * M / (kGasConstant * T);
}

double acousticAirSoundSpeedMps(double tempK, double relHumidityPct, double pressurePa) {
    double T = std::max(tempK, 1.0);
    double p = std::max(pressurePa, 1.0);
    double rh = clampd(relHumidityPct, 0.0, 100.0) * 0.01;
    double psat = std::min(saturationVaporPressureAirPa(T), 0.98 * p);
    double xw = rh * psat / p;
    double M = (1.0 - xw) * kMolarMassDryAir + xw * kMolarMassWater;
    // Vibrational relaxation is negligible for the small-signal speed at audible frequencies;
    // gamma = 1.4 for the diatomic mixture (error < 0.05% versus humid-air tables, e.g.
    // 331.3 + 0.606*T_C + 0.0124*RH% gives 344.0 m/s at 20 C / 50% RH).
    double gamma = 1.4;
    return std::sqrt(gamma * kGasConstant * T / M);
}

double airDynamicViscosityPaS(double tempK) {
    // Sutherland's law for dry air: mu = mu0 (T/T0)^{3/2} (T0+S)/(T+S).
    const double mu0 = 1.716e-5, T0 = 273.15, S = 110.4;
    double T = std::max(tempK, 50.0);
    return mu0 * std::pow(T / T0, 1.5) * (T0 + S) / (T + S);
}

double airThermalConductivityWmK(double tempK) {
    // Linear fit to NIST/CRC dry-air data: 0.02227 at 250 K, 0.02624 at 300 K, 0.0300 at 350 K.
    return 0.02227 + 7.9e-5 * (tempK - 250.0);
}

AcousticMedium acousticMediumAir(double tempC, double relHumidityPct, double pressurePa) {
    double T = tempC + 273.15;
    AcousticMedium m;
    m.tempK = T;
    m.pressurePa = pressurePa;
    m.densityKgM3 = acousticAirDensityKgM3(T, relHumidityPct, pressurePa);
    m.soundSpeedMps = acousticAirSoundSpeedMps(T, relHumidityPct, pressurePa);
    m.shearViscosityPaS = airDynamicViscosityPaS(T);
    m.bulkViscosityPaS = 0.0;
    m.thermalConductivityWmK = airThermalConductivityWmK(T);
    double xw = clampd(relHumidityPct, 0.0, 100.0) * 0.01 *
                std::min(saturationVaporPressureAirPa(T), 0.98 * pressurePa) / pressurePa;
    double M = (1.0 - xw) * kMolarMassDryAir + xw * kMolarMassWater;
    double Rsp = kGasConstant / M;
    const double gamma = 1.4;
    m.cpJkgK = gamma * Rsp / (gamma - 1.0);
    m.cvJkgK = m.cpJkgK / gamma;
    m.nonlinearityBA = 0.4; // ideal diatomic gas: B/A = gamma - 1 = 0.4
    return m;
}

double waterDynamicViscosityPaS(double tempC) {
    // Vogel equation for pure water: mu = 2.414e-5 * 10^(247.8 / (T_K - 140)) Pa s.
    double T = std::max(tempC + 273.15, 150.0);
    return 2.414e-5 * std::pow(10.0, 247.8 / (T - 140.0));
}

double seawaterDepthToPressurePa(double depthM) {
    // Hydrostatic approximation with rho ~ 1025 kg/m^3: ~10.05 kPa per metre + 1 atm surface.
    return 101325.0 + 1025.0 * 9.81 * std::max(depthM, 0.0);
}

double mackenzieSoundSpeedMps(double tempC, double salinityPsu, double depthM) {
    // Mackenzie (1981), JASA 70(3), 807-812, nine-term equation (T in C, S in PSU, D in m).
    double T = tempC, S = salinityPsu, D = depthM;
    return 1448.96 + 4.591 * T - 5.304e-2 * T * T + 2.374e-4 * T * T * T +
           1.340 * (S - 35.0) + 1.630e-2 * D + 1.675e-7 * D * D -
           1.025e-2 * T * (S - 35.0) - 7.139e-13 * T * D * D * D;
}

double unescoSeawaterDensityKgM3(double tempC, double salinityPsu, double pressurePa) {
    // EOS-80 (Millero & Poisson 1981; UNESCO Tech. Paper Mar. Sci. 44, 1983), P in bars (gauge).
    double T = tempC;
    double S = clampd(salinityPsu, 0.0, 42.0);
    double P = (pressurePa - 101325.0) * 1.0e-5; // gauge pressure in bar
    double S15 = std::sqrt(S * S * S);

    double rho_w = 999.842594 + 6.793952e-2 * T - 9.095290e-3 * T * T + 1.001685e-4 * T * T * T -
                   1.120083e-6 * T * T * T * T + 6.536332e-9 * T * T * T * T * T;
    double A = 8.24493e-1 - 4.0899e-3 * T + 7.6438e-5 * T * T - 8.2467e-7 * T * T * T +
               5.3875e-9 * T * T * T * T;
    double B = -5.72466e-3 + 1.0227e-4 * T - 1.6546e-6 * T * T;
    double C = 4.8314e-4;
    double rho0 = rho_w + A * S + B * S * std::sqrt(S) + C * S * S;

    double Kw = 19652.21 + 148.4206 * T - 2.327105 * T * T + 1.360477e-2 * T * T * T -
                5.155288e-5 * T * T * T * T;
    double K0 = Kw + (54.6746 - 0.603459 * T + 1.09987e-2 * T * T - 6.1670e-5 * T * T * T) * S +
                (7.944e-2 + 1.6483e-2 * T - 5.3009e-4 * T * T) * S15;
    double Ap = 3.239908 + 1.43713e-3 * T + 1.16092e-4 * T * T - 5.77905e-7 * T * T * T;
    double Bp = 8.50935e-5 - 6.12293e-6 * T + 5.2787e-8 * T * T;
    double K = K0 + P * (Ap + (2.2838e-3 - 1.0981e-5 * T - 1.6078e-6 * T * T) * S -
                         1.91075e-4 * S15) +
               P * P * (Bp + (-9.9348e-7 + 2.0816e-8 * T + 9.1697e-10 * T * T) * S);
    return rho0 / (1.0 - P / K);
}

AcousticMedium acousticMediumWater(double tempC, double salinityPsu, double depthM) {
    AcousticMedium m;
    m.tempK = tempC + 273.15;
    m.pressurePa = seawaterDepthToPressurePa(depthM);
    double S = std::max(salinityPsu, 0.0);
    m.densityKgM3 = unescoSeawaterDensityKgM3(tempC, S, m.pressurePa);
    if (S > 0.0) {
        m.soundSpeedMps = mackenzieSoundSpeedMps(tempC, S, depthM);
    } else {
        // Marczak (1997), JASA 102(5), 2879-2883: pure water sound speed 0..95 C.
        double T = tempC;
        m.soundSpeedMps = 1402.388 + 5.03830 * T - 5.81090e-2 * T * T + 3.3432e-4 * T * T * T -
                          1.47797e-6 * T * T * T * T + 3.1419e-9 * T * T * T * T * T;
    }
    // Seawater relative viscosity ~1 + 0.0018 S (Sharqawy et al. 2010, ~1.063 at S=35, 20 C).
    m.shearViscosityPaS = waterDynamicViscosityPaS(tempC) * (1.0 + 0.0018 * S);
    m.bulkViscosityPaS = 0.0;
    m.thermalConductivityWmK = 0.598; // water at 20 C (CRC)
    m.cpJkgK = 4182.0;
    m.cvJkgK = 4154.0; // cp - cv = T alpha^2/(rho kappa_T) ~ 28 J/(kg K) at 20 C
    m.nonlinearityBA = 5.0; // B/A of water at 20 C (Beyer 1960; Blackstock et al.)
    return m;
}

// =============================================================================================
// Material table
// =============================================================================================

int acousticMaterialCount() { return 10; }

AcousticMaterial acousticMaterial(AcousticMaterialId id) {
    AcousticMaterial m;
    m.id = id;
    switch (id) {
    case AcousticMaterialId::Air20C:
        m.name = "air_20C"; m.densityKgM3 = 1.2041; m.longitudinalSpeedMps = 343.21; m.shearSpeedMps = 0.0;
        break;
    case AcousticMaterialId::FreshWater20C:
        m.name = "fresh_water_20C"; m.densityKgM3 = 998.2; m.longitudinalSpeedMps = 1482.3; m.shearSpeedMps = 0.0;
        break;
    case AcousticMaterialId::Seawater20C35PSU:
        m.name = "seawater_20C_35PSU"; m.densityKgM3 = 1024.76; m.longitudinalSpeedMps = 1521.46; m.shearSpeedMps = 0.0;
        break;
    case AcousticMaterialId::SteelMild:
        m.name = "steel_mild"; m.densityKgM3 = 7850.0; m.longitudinalSpeedMps = 5960.0; m.shearSpeedMps = 3230.0;
        break;
    case AcousticMaterialId::Aluminum6061:
        m.name = "aluminum_6061"; m.densityKgM3 = 2700.0; m.longitudinalSpeedMps = 6320.0; m.shearSpeedMps = 3130.0;
        break;
    case AcousticMaterialId::SodaLimeGlass:
        m.name = "soda_lime_glass"; m.densityKgM3 = 2500.0; m.longitudinalSpeedMps = 5640.0; m.shearSpeedMps = 3340.0;
        break;
    case AcousticMaterialId::Concrete:
        m.name = "concrete"; m.densityKgM3 = 2400.0; m.longitudinalSpeedMps = 3700.0; m.shearSpeedMps = 1900.0;
        break;
    case AcousticMaterialId::OakWood:
        m.name = "oak_wood_grain"; m.densityKgM3 = 750.0; m.longitudinalSpeedMps = 3800.0; m.shearSpeedMps = 1600.0;
        break;
    case AcousticMaterialId::Ice:
        m.name = "ice"; m.densityKgM3 = 917.0; m.longitudinalSpeedMps = 3830.0; m.shearSpeedMps = 1900.0;
        break;
    case AcousticMaterialId::SoftRubber:
        m.name = "soft_rubber"; m.densityKgM3 = 1100.0; m.longitudinalSpeedMps = 1600.0; m.shearSpeedMps = 0.0;
        break;
    }
    return m;
}

// =============================================================================================
// Impedance / reflection / transmission
// =============================================================================================

double acousticImpedanceRayl(double densityKgM3, double soundSpeedMps) {
    return densityKgM3 * soundSpeedMps;
}

double acousticReflectionPressureNormal(double z1, double z2) {
    double den = z1 + z2;
    return den > 0.0 ? (z2 - z1) / den : 0.0;
}

double acousticTransmissionPressureNormal(double z1, double z2) {
    double den = z1 + z2;
    return den > 0.0 ? 2.0 * z2 / den : 0.0;
}

double acousticTransmissionIntensityNormal(double z1, double z2) {
    double den = z1 + z2;
    return den > 0.0 ? 4.0 * z1 * z2 / (den * den) : 0.0;
}

AcousticInterfaceResult acousticFluidInterface(double rho1, double c1, double rho2, double c2,
                                               double incidentAngleRad) {
    AcousticInterfaceResult r;
    double Z1 = rho1 * c1, Z2 = rho2 * c2;
    double th1 = clampd(incidentAngleRad, 0.0, 0.5 * kAcousticPi - 1e-9);
    r.incidentAngleRad = th1;
    double sinT = (c2 / c1) * std::sin(th1);
    if (std::fabs(sinT) > 1.0) {
        r.totalInternalReflection = true;
        r.criticalAngleRad = std::asin(clampd(c1 / c2, 0.0, 1.0));
        r.reflectionPressure = 1.0; // |R| = 1; real part is phase dependent (unit complex phase)
        r.transmissionPressure = 0.0;
        r.reflectionIntensity = 1.0;
        r.transmissionIntensity = 0.0;
        r.transmittedAngleRad = 0.5 * kAcousticPi;
        return r;
    }
    double th2 = std::asin(clampd(sinT, -1.0, 1.0));
    r.transmittedAngleRad = th2;
    if (c2 > c1) r.criticalAngleRad = std::asin(clampd(c1 / c2, 0.0, 1.0));
    double cos1 = std::cos(th1), cos2 = std::cos(th2);
    double num = Z2 * cos1 - Z1 * cos2;
    double den = Z2 * cos1 + Z1 * cos2;
    double R = den != 0.0 ? num / den : 0.0;
    double T = 1.0 + R; // pressure is continuous at the interface
    r.reflectionPressure = R;
    r.transmissionPressure = T;
    r.reflectionIntensity = R * R;
    // Normal power flux ratio: |T|^2 (Z1/Z2)(cos th2 / cos th1) = 4 Z1 Z2 cos1 cos2 / den^2.
    r.transmissionIntensity = den != 0.0 ? 4.0 * Z1 * Z2 * cos1 * cos2 / (den * den) : 0.0;
    return r;
}

// =============================================================================================
// Thermoviscous Stokes-Kirchhoff absorption
// =============================================================================================

double acousticThermoviscousCoefficientPaS(const AcousticMedium& m) {
    double mu = std::max(m.shearViscosityPaS, 0.0);
    double zeta = std::max(m.bulkViscosityPaS, 0.0);
    double cp = std::max(m.cpJkgK, 1e-9), cv = std::max(m.cvJkgK, 1e-9);
    double kappa = std::max(m.thermalConductivityWmK, 0.0);
    // A = 4/3 mu + zeta + kappa (1/cv - 1/cp)  [Pa s].
    return (4.0 / 3.0) * mu + zeta + kappa * (1.0 / cv - 1.0 / cp);
}

double stokesKirchhoffAlphaNpPerM(const AcousticMedium& m, double freqHz) {
    if (freqHz <= 0.0) return 0.0;
    double w = 2.0 * kAcousticPi * freqHz;
    double rho = m.densityKgM3, c = m.soundSpeedMps;
    if (rho <= 0.0 || c <= 0.0) return 0.0;
    double A = acousticThermoviscousCoefficientPaS(m);
    return w * w * A / (2.0 * rho * c * c * c);
}

double stokesKirchhoffAlphaDbPerM(const AcousticMedium& m, double freqHz) {
    return stokesKirchhoffAlphaNpPerM(m, freqHz) * kDbPerNp;
}

AcousticDispersion acousticDispersion(const AcousticMedium& m, double freqHz) {
    AcousticDispersion d;
    d.freqHz = freqHz;
    if (freqHz <= 0.0 || m.densityKgM3 <= 0.0 || m.soundSpeedMps <= 0.0) return d;
    double w = 2.0 * kAcousticPi * freqHz;
    double A = acousticThermoviscousCoefficientPaS(m);
    double eps = w * A / (m.densityKgM3 * m.soundSpeedMps * m.soundSpeedMps);
    // k = (w/c) sqrt(1 + i eps)  (exp(-i w t) convention -> Im(k) > 0 is attenuation).
    std::complex<double> k = (w / m.soundSpeedMps) * std::sqrt(std::complex<double>(1.0, eps));
    d.omegaRadS = w;
    d.attenuationNpPerM = k.imag();
    d.attenuationDbPerM = k.imag() * kDbPerNp;
    d.phaseSpeedMps = w / k.real();
    d.wavelengthM = 2.0 * kAcousticPi / k.real();
    // Group speed by centred difference of Re(k) with tiny frequency step.
    double hf = std::max(freqHz * 1e-4, 1e-3);
    auto kr = [&](double f) {
        double ww = 2.0 * kAcousticPi * f;
        double ee = ww * A / (m.densityKgM3 * m.soundSpeedMps * m.soundSpeedMps);
        return (ww / m.soundSpeedMps) * std::sqrt(std::complex<double>(1.0, ee)).real();
    };
    double dkdf = (kr(freqHz + hf) - kr(freqHz - hf)) / (2.0 * hf);
    d.groupSpeedMps = dkdf > 0.0 ? 2.0 * kAcousticPi / dkdf : m.soundSpeedMps;
    return d;
}

// =============================================================================================
// ISO 9613-1 atmospheric absorption
// =============================================================================================

Iso9613Absorption iso9613Absorption(double freqHz, double tempK, double relHumidityPct,
                                    double pressurePa) {
    Iso9613Absorption r;
    double f = std::max(freqHz, 1e-3);
    double T = std::max(tempK, 150.0);
    double pKPa = std::max(pressurePa, 1000.0) * 1e-3;
    double RH = clampd(relHumidityPct, 0.0, 100.0);
    double T0 = kT0Iso, T01 = 273.16, pr = kP0IsoKPa;

    // Saturation vapour pressure ratio from ISO 9613-1 (log10(p_sat/p_r)).
    double psatOverPr = std::pow(10.0, -6.8346 * std::pow(T01 / T, 1.261) + 4.6151);
    double h = RH * psatOverPr * (pr / pKPa); // molar water-vapour concentration [%]
    double frO = (pKPa / pr) * (24.0 + 4.04e4 * h * (0.02 + h) / (0.391 + h));
    double frN = (pKPa / pr) * std::pow(T / T0, -0.5) *
                 (9.0 + 280.0 * h * std::exp(-4.17 * (std::pow(T / T0, -1.0 / 3.0) - 1.0)));

    double f2 = f * f;
    double bClass = 1.84e-11 * (pr / pKPa) * std::sqrt(T / T0);
    double bOxy = std::pow(T / T0, -2.5) * 0.01275 * std::exp(-2239.1 / T) / (frO + f2 / frO);
    double bNit = std::pow(T / T0, -2.5) * 0.1068 * std::exp(-3352.0 / T) / (frN + f2 / frN);
    r.classicalDbPerM = 8.686 * f2 * bClass;
    r.oxygenDbPerM = 8.686 * f2 * bOxy;
    r.nitrogenDbPerM = 8.686 * f2 * bNit;
    r.alphaDbPerM = r.classicalDbPerM + r.oxygenDbPerM + r.nitrogenDbPerM;
    r.alphaNpPerM = r.alphaDbPerM / kDbPerNp;
    r.molarWaterPercent = h;
    r.relaxationOxyHz = frO;
    r.relaxationNitHz = frN;
    return r;
}

double iso9613AlphaDbPerM(double freqHz, double tempK, double relHumidityPct, double pressurePa) {
    return iso9613Absorption(freqHz, tempK, relHumidityPct, pressurePa).alphaDbPerM;
}

// =============================================================================================
// Bubbles
// =============================================================================================

BubbleMoments bubblePopulationMoments(const BubblePopulation& pop) {
    BubbleMoments m;
    double N = std::max(pop.numberDensityPerM3, 0.0);
    double am = std::max(pop.medianRadiusM, 1e-12);
    double L = std::log(std::max(pop.geometricSigma, 1.0000001));
    double L2 = L * L;
    // E[a^k] = a_m^k exp(k^2 L^2 / 2).
    m.m0 = N;
    m.m1 = N * am * std::exp(0.5 * L2);
    m.m2 = N * am * am * std::exp(2.0 * L2);
    m.m3 = N * am * am * am * std::exp(4.5 * L2);
    m.m4 = N * am * am * am * am * std::exp(8.0 * L2);
    m.voidFraction = (4.0 / 3.0) * kAcousticPi * m.m3;
    m.meanRadiusM = m.m0 > 0.0 ? m.m1 / m.m0 : 0.0;
    m.rmsRadiusM = m.m0 > 0.0 ? std::sqrt(m.m2 / m.m0) : 0.0;
    m.sauterMeanRadiusM = m.m2 > 0.0 ? m.m3 / m.m2 : 0.0;
    return m;
}

BubblePopulation bubblePopulationFromMoments(double numberDensityPerM3, double m1, double m2,
                                             double ambientPressurePa) {
    BubblePopulation pop;
    pop.numberDensityPerM3 = std::max(numberDensityPerM3, 0.0);
    pop.ambientPressurePa = ambientPressurePa;
    if (pop.numberDensityPerM3 <= 0.0 || m1 <= 0.0 || m2 <= 0.0) return pop;
    double mean = m1 / pop.numberDensityPerM3;
    double meanSq = m2 / pop.numberDensityPerM3;
    double ratio = meanSq / (mean * mean); // exp(L^2)
    double L2 = ratio > 1.0 ? std::log(ratio) : 1e-4;
    double L = std::sqrt(std::max(L2, 1e-4));
    pop.geometricSigma = std::exp(L);
    pop.medianRadiusM = mean * std::exp(-0.5 * L2);
    return pop;
}

double bubbleMinnaertResonanceHz(double radiusM, double ambientPressurePa, double densityKgM3,
                                 double polytropicIndex, double surfaceTensionNpm) {
    double a = std::max(radiusM, 1e-12);
    double rho = std::max(densityKgM3, 1e-6);
    double pg = ambientPressurePa + 2.0 * surfaceTensionNpm / a;
    double k = std::max(3.0 * polytropicIndex * pg - 2.0 * surfaceTensionNpm / a, 1e-9);
    return std::sqrt(k / rho) / (a * 2.0 * kAcousticPi);
}

namespace {
struct BubbleMode {
    double omega0 = 0.0; // rad/s
    double b = 0.0;      // amplitude damping rate [1/s] (energy decay 2b), b = delta*omega0
    double delta = 0.0;  // b/omega0, dimensionless
};

// Bubble breathing-mode resonance and damping evaluated at the mode frequency (standard
// resonance closure; Leighton 1994 ch. 4: viscous 2 mu/(rho a^2), thermal
// 3(kappa-1)/(2a) sqrt(2 D_g / omega0), radiation omega0^2 a/(2 c)).
BubbleMode bubbleModeForRadius(double a, const BubblePopulation& pop, const AcousticMedium& liquid) {
    BubbleMode bm;
    double rho = liquid.densityKgM3, c = liquid.soundSpeedMps;
    double mu = liquid.shearViscosityPaS;
    double sig = pop.surfaceTensionNpm;
    double kappa = std::max(pop.polytropicIndex, 1.0);
    double pg = pop.ambientPressurePa + 2.0 * sig / a;
    double omega0sq = (3.0 * kappa * pg - 2.0 * sig / a) / (rho * a * a);
    if (omega0sq <= 1e-6) omega0sq = 1e-6;
    double w0 = std::sqrt(omega0sq);
    double dVis = 2.0 * mu / (rho * w0 * a * a);
    double dTh = 0.0;
    if (kappa > 1.0001) {
        double Dg = std::max(pop.gasThermalDiffusivityM2S, 0.0);
        dTh = 3.0 * (kappa - 1.0) / (2.0 * a) * std::sqrt(2.0 * Dg / w0);
    }
    double dRad = w0 * a / (2.0 * c);
    bm.omega0 = w0;
    bm.delta = dVis + dTh + dRad;
    bm.b = bm.delta * w0;
    return bm;
}
} // namespace

BubblyMediumResult bubblyMediumProperties(const BubblePopulation& pop, const AcousticMedium& liquid,
                                          double freqHz) {
    BubblyMediumResult out;
    out.freqHz = freqHz;
    double omega = 2.0 * kAcousticPi * std::max(freqHz, 1e-9);
    double rho = liquid.densityKgM3, c = liquid.soundSpeedMps;
    BubbleMoments moms = bubblePopulationMoments(pop);
    out.voidFraction = moms.voidFraction;
    out.resonanceHzAtMedian = bubbleMinnaertResonanceHz(pop.medianRadiusM, pop.ambientPressurePa,
                                                       rho, pop.polytropicIndex,
                                                       pop.surfaceTensionNpm);
    BubbleMode medMode = bubbleModeForRadius(pop.medianRadiusM, pop, liquid);
    out.dampingRatioAtMedian = medMode.delta;

    // Wood low-frequency limit from population moments (adiabatic gas compressibility 1/(kappa p0),
    // consistent with the Minnaert stiffness used in the Commander-Prosperetti integral).
    double beta = clampd(moms.voidFraction, 0.0, 0.99);
    double kappaGas = 1.0 / (std::max(pop.polytropicIndex, 1.0) * pop.ambientPressurePa);
    double kappaMix = (1.0 - beta) / (rho * c * c) + beta * kappaGas;
    double rhoMix = (1.0 - beta) * rho + beta * pop.gasDensityKgM3;
    out.woodSoundSpeedMps = 1.0 / std::sqrt(rhoMix * kappaMix);

    // Liquid baseline: Stokes-Kirchhoff thermoviscous wavenumber.
    double alphaLiq = stokesKirchhoffAlphaNpPerM(liquid, freqHz);
    out.attenuationThermoviscousNpPerM = alphaLiq;
    double kl = omega / c;
    std::complex<double> kL2(kl * kl - alphaLiq * alphaLiq, 2.0 * kl * alphaLiq);

    // Commander & Prosperetti bubble term: 4 pi N a_m integral e^u phi(u) w^2 /
    // (w0^2 - w^2 - 2 i b w) du, with u = ln(a/a_m).
    std::complex<double> bubbleTerm(0.0, 0.0);
    double N = std::max(pop.numberDensityPerM3, 0.0);
    if (N > 0.0) {
        double am = std::max(pop.medianRadiusM, 1e-12);
        double L = std::log(std::max(pop.geometricSigma, 1.0000001));
        double uMin = -5.5 * L, uMax = 5.5 * L;
        const int nSteps = 512; // even for Simpson
        double h = (uMax - uMin) / nSteps;
        double norm = 1.0 / (L * std::sqrt(2.0 * kAcousticPi));
        std::complex<double> sum(0.0, 0.0);
        for (int i = 0; i <= nSteps; ++i) {
            double u = uMin + i * h;
            double wgt = (i == 0 || i == nSteps) ? 1.0 : ((i & 1) ? 4.0 : 2.0);
            double a = am * std::exp(u);
            double phi = std::exp(-0.5 * u * u / (L * L)) * norm;
            BubbleMode bm = bubbleModeForRadius(a, pop, liquid);
            double denRe = bm.omega0 * bm.omega0 - omega * omega;
            double denIm = -2.0 * bm.b * omega;
            std::complex<double> den(denRe, denIm);
            std::complex<double> val = (omega * omega) / den;
            // 4 pi N a_m integral e^u phi(u) w^2/den du; a_m e^u = a -> quadrature weight a*phi(u).
            sum += wgt * (a * phi) * val;
        }
        bubbleTerm = 4.0 * kAcousticPi * N * (h / 3.0) * sum;
    }

    std::complex<double> kEff2 = kL2 + bubbleTerm;
    std::complex<double> kEff = std::sqrt(kEff2);
    if (kEff.imag() < 0.0) kEff = -kEff; // choose branch with Im(k) >= 0 (attenuation)
    out.realWavenumberPerM = kEff.real();
    out.imagWavenumberPerM = kEff.imag();
    out.attenuationNpPerM = kEff.imag();
    out.attenuationBubbleNpPerM = std::max(kEff.imag() - alphaLiq, 0.0);
    out.phaseSpeedMps = kEff.real() > 1e-12 ? omega / kEff.real() : 0.0;
    return out;
}

// =============================================================================================
// Doppler
// =============================================================================================

double acousticDopplerFrequency(double emittedFreqHz, double soundSpeedMps,
                                double sourceVelTowardObserverMps,
                                double observerVelAwayFromSourceMps) {
    double c = soundSpeedMps;
    double den = c - sourceVelTowardObserverMps;
    if (std::fabs(den) < 1e-9 * std::fabs(c)) den = (den >= 0.0 ? 1.0 : -1.0) * 1e-9 * std::fabs(c);
    return emittedFreqHz * (c - observerVelAwayFromSourceMps) / den;
}

double acousticDopplerFrequencyVec(double emittedFreqHz, double soundSpeedMps,
                                   const AcousticVec3& sourcePos, const AcousticVec3& sourceVel,
                                   const AcousticVec3& observerPos, const AcousticVec3& observerVel) {
    AcousticVec3 n = (observerPos - sourcePos).normalized();
    return acousticDopplerFrequency(emittedFreqHz, soundSpeedMps, sourceVel.dot(n),
                                    observerVel.dot(n));
}

double acousticEnergyDensityJm3(double pressurePa, const AcousticVec3& velocityMps,
                                double densityKgM3, double soundSpeedMps) {
    double K = densityKgM3 * soundSpeedMps * soundSpeedMps;
    return (K > 0.0 ? 0.5 * pressurePa * pressurePa / K : 0.0) +
           0.5 * densityKgM3 * velocityMps.norm2();
}

AcousticVec3 acousticIntensityWm2(double pressurePa, const AcousticVec3& velocityMps) {
    return velocityMps * pressurePa;
}

// =============================================================================================
// AcousticSolver
// =============================================================================================

void AcousticSolver::configure(const AcousticGridConfig& cfg) {
    cfg_ = cfg;
    nx_ = std::max(cfg_.nx, 1);
    ny_ = std::max(cfg_.ny, 1);
    nz_ = std::max(cfg_.nz, 1);
    cfg_.nx = nx_; cfg_.ny = ny_; cfg_.nz = nz_;
    dx_ = std::max(cfg_.dx, 1e-9);
    cfg_.cpmlCells = std::max(cfg_.cpmlCells, 1);
    cfg_.cpmlOrder = std::max(cfg_.cpmlOrder, 1);
    dt_ = 0.0;
    time_ = 0.0;
    nonlinearEnabled_ = cfg_.nonlinear;
    thermoEnabled_ = false;
    relaxTauSpec_ = -1.0;

    size_t nc = (size_t)nx_ * ny_ * nz_;
    p_.assign(nc, 0.0);
    mem_.assign(nc, 0.0);
    vx_.assign((size_t)(nx_ + 1) * ny_ * nz_, 0.0);
    vy_.assign((size_t)nx_ * (ny_ + 1) * nz_, 0.0);
    vz_.assign((size_t)nx_ * ny_ * (nz_ + 1), 0.0);
    rho_.assign(nc, kRhoAirDry);
    Kr_.assign(nc, kRhoAirDry * 343.21 * 343.21);
    viscoA_.assign(nc, 0.0);
    ba_.assign(nc, 0.4);
    dK_.assign(nc, 0.0);
    tau_.assign(nc, 0.0);
    em_.assign(nc, 1.0);
    cP1_.assign(nc, 0.0);
    cP2_.assign(nc, 0.0);
    rhoVx_.assign((size_t)(nx_ + 1) * ny_ * nz_, kRhoAirDry);
    rhoVy_.assign((size_t)nx_ * (ny_ + 1) * nz_, kRhoAirDry);
    rhoVz_.assign((size_t)nx_ * ny_ * (nz_ + 1), kRhoAirDry);

    psiPx_.assign(nc, 0.0); psiPy_.assign(nc, 0.0); psiPz_.assign(nc, 0.0);
    psiVx_.assign(vx_.size(), 0.0); psiVy_.assign(vy_.size(), 0.0); psiVz_.assign(vz_.size(), 0.0);

    AcousticMedium air = acousticMediumAir();
    setUniformMedium(air); // sets material arrays and calls finalizeMedium()
}

void AcousticSolver::setUniformMedium(const AcousticMedium& m) {
    double A = acousticThermoviscousCoefficientPaS(m);
    size_t nc = (size_t)nx_ * ny_ * nz_;
    for (size_t c = 0; c < nc; ++c) {
        rho_[c] = m.densityKgM3;
        Kr_[c] = m.densityKgM3 * m.soundSpeedMps * m.soundSpeedMps;
        viscoA_[c] = A;
        ba_[c] = m.nonlinearityBA;
    }
    finalizeMedium();
}

void AcousticSolver::setCellMedium(int i, int j, int k, const AcousticMedium& m) {
    if (i < 0 || i >= nx_ || j < 0 || j >= ny_ || k < 0 || k >= nz_) return;
    int c = idxP(i, j, k);
    rho_[c] = m.densityKgM3;
    Kr_[c] = m.densityKgM3 * m.soundSpeedMps * m.soundSpeedMps;
    viscoA_[c] = acousticThermoviscousCoefficientPaS(m);
    ba_[c] = m.nonlinearityBA;
}

void AcousticSolver::computeFacesAndCfl() {
    // Arithmetic face averaging of density onto velocity faces (finite-volume control volume).
    for (int k = 0; k < nz_; ++k)
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i <= nx_; ++i) {
                int f = idxVx(i, j, k);
                if (i == 0) {
                    if (cfg_.boundary == AcousticBoundary::Periodic && nx_ > 1)
                        rhoVx_[f] = faceDensity(rho_[idxP(nx_ - 1, j, k)], rho_[idxP(0, j, k)]);
                    else rhoVx_[f] = rho_[idxP(0, j, k)];
                } else if (i == nx_) {
                    if (cfg_.boundary == AcousticBoundary::Periodic && nx_ > 1)
                        rhoVx_[f] = rhoVx_[idxVx(0, j, k)];
                    else rhoVx_[f] = rho_[idxP(nx_ - 1, j, k)];
                } else {
                    rhoVx_[f] = faceDensity(rho_[idxP(i - 1, j, k)], rho_[idxP(i, j, k)]);
                }
                if (rhoVx_[f] <= 0.0) rhoVx_[f] = 1e-9;
            }
    for (int k = 0; k < nz_; ++k)
        for (int j = 0; j <= ny_; ++j)
            for (int i = 0; i < nx_; ++i) {
                int f = idxVy(i, j, k);
                if (j == 0) {
                    if (cfg_.boundary == AcousticBoundary::Periodic && ny_ > 1)
                        rhoVy_[f] = faceDensity(rho_[idxP(i, ny_ - 1, k)], rho_[idxP(i, 0, k)]);
                    else rhoVy_[f] = rho_[idxP(i, 0, k)];
                } else if (j == ny_) {
                    if (cfg_.boundary == AcousticBoundary::Periodic && ny_ > 1)
                        rhoVy_[f] = rhoVy_[idxVy(i, 0, k)];
                    else rhoVy_[f] = rho_[idxP(i, ny_ - 1, k)];
                } else {
                    rhoVy_[f] = faceDensity(rho_[idxP(i, j - 1, k)], rho_[idxP(i, j, k)]);
                }
                if (rhoVy_[f] <= 0.0) rhoVy_[f] = 1e-9;
            }
    for (int k = 0; k <= nz_; ++k)
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i) {
                int f = idxVz(i, j, k);
                if (k == 0) {
                    if (cfg_.boundary == AcousticBoundary::Periodic && nz_ > 1)
                        rhoVz_[f] = faceDensity(rho_[idxP(i, j, nz_ - 1)], rho_[idxP(i, j, 0)]);
                    else rhoVz_[f] = rho_[idxP(i, j, 0)];
                } else if (k == nz_) {
                    if (cfg_.boundary == AcousticBoundary::Periodic && nz_ > 1)
                        rhoVz_[f] = rhoVz_[idxVz(i, j, 0)];
                    else rhoVz_[f] = rho_[idxP(i, j, nz_ - 1)];
                } else {
                    rhoVz_[f] = faceDensity(rho_[idxP(i, j, k - 1)], rho_[idxP(i, j, k)]);
                }
                if (rhoVz_[f] <= 0.0) rhoVz_[f] = 1e-9;
            }

    // Maximum wave speed (including unrelaxed stiffness margin if loss enabled).
    size_t nc = (size_t)nx_ * ny_ * nz_;
    cMax_ = 0.0;
    for (size_t c = 0; c < nc; ++c) {
        double c2 = (Kr_[c] + std::max(dK_[c], 0.0)) / std::max(rho_[c], 1e-12);
        double cs = std::sqrt(std::max(c2, 0.0));
        if (cs > cMax_) cMax_ = cs;
    }
    if (cMax_ <= 0.0) cMax_ = 343.0;
}

void AcousticSolver::buildRelaxationArrays() {
    // Zener / standard-linear-solid bulk relaxation written with an auxiliary viscous
    // pressure s (Pa) at half time steps:
    //   ds/dt = -(dK/tau) D - s/tau,     dp/dt = -(Kr + dK) D - s
    // where D = div v. Low frequency: s -> -dK D, so dp/dt -> -Kr D (relaxed modulus);
    // high frequency: s -> 0, dp/dt -> -(Kr+dK) D (unrelaxed modulus).
    // Exact exponential integration of s over one step with D at n+1/2 is second-order
    // accurate and avoids the O(dt/tau) phase error of a memory variable stored at integer
    // times.
    size_t nc = (size_t)nx_ * ny_ * nz_;
    if (!thermoEnabled_) {
        for (size_t c = 0; c < nc; ++c) {
            dK_[c] = 0.0; tau_[c] = 0.0; em_[c] = 1.0;
            cP1_[c] = Kr_[c] * dt_; cP2_[c] = 0.0;
        }
        return;
    }
    double tau = relaxTauSpec_ > 0.0 ? relaxTauSpec_ : dt_;
    tau = std::max(tau, 1e-12);
    double em = std::exp(-dt_ / tau);
    // Modulus defect chosen so the discrete relaxation matches the Stokes-Kirchhoff
    // low-frequency slope exactly: Im(K_eff) -> -dK * em * omega dt/(1-em) = -A omega.
    // For tau >> dt this reduces to dK = A/tau.
    double dKFactor = (1.0 - em) / (em * dt_);
    for (size_t c = 0; c < nc; ++c) {
        dK_[c] = viscoA_[c] * dKFactor;
        tau_[c] = tau;
        em_[c] = em;
        cP1_[c] = (Kr_[c] + dK_[c]) * dt_;
        cP2_[c] = dK_[c] * (1.0 - em);
    }
}

void AcousticSolver::buildCpmLProfiles() {
    cpmlActive_ = 0;
    if (cfg_.boundary != AcousticBoundary::CPML) {
        aPx_.assign(nx_, 0.0); bPx_.assign(nx_, 1.0); kPx_.assign(nx_, 1.0);
        aVx_.assign(nx_ + 1, 0.0); bVx_.assign(nx_ + 1, 1.0); kVx_.assign(nx_ + 1, 1.0);
        aPy_.assign(ny_, 0.0); bPy_.assign(ny_, 1.0); kPy_.assign(ny_, 1.0);
        aVy_.assign(ny_ + 1, 0.0); bVy_.assign(ny_ + 1, 1.0); kVy_.assign(ny_ + 1, 1.0);
        aPz_.assign(nz_, 0.0); bPz_.assign(nz_, 1.0); kPz_.assign(nz_, 1.0);
        aVz_.assign(nz_ + 1, 0.0); bVz_.assign(nz_ + 1, 1.0); kVz_.assign(nz_ + 1, 1.0);
        return;
    }
    int np = cfg_.cpmlCells;
    int axisActive[3];
    axisActive[0] = (nx_ >= 2 * np + 2) ? 1 : 0;
    axisActive[1] = (ny_ >= 2 * np + 2) ? 1 : 0;
    axisActive[2] = (nz_ >= 2 * np + 2) ? 1 : 0;
    cpmlActive_ = axisActive[0] | (axisActive[1] << 1) | (axisActive[2] << 2);
    cpmlAlphaMax_ = cfg_.cpmlAlphaMax >= 0.0 ? cfg_.cpmlAlphaMax
                                             : kAcousticPi * cMax_ / (12.0 * dx_);
    double m = (double)cfg_.cpmlOrder;
    double R0 = clampd(cfg_.cpmlR0, 1e-15, 0.9);

    auto buildAxis = [&](int n, bool active, std::vector<double>& aP, std::vector<double>& bP,
                         std::vector<double>& kP, std::vector<double>& aV,
                         std::vector<double>& bV, std::vector<double>& kV) {
        aP.assign(n, 0.0); bP.assign(n, 1.0); kP.assign(n, 1.0);
        aV.assign(n + 1, 0.0); bV.assign(n + 1, 1.0); kV.assign(n + 1, 1.0);
        if (!active) return;
        double L = np * dx_;
        double sigmaMax = -(m + 1.0) * std::log(R0) * cMax_ / (2.0 * L);
        auto coeff = [&](double dist, double& a, double& b, double& k) {
            double frac = clampd(dist / L, 0.0, 1.0);
            double sigma = sigmaMax * std::pow(frac, m);
            k = 1.0;
            double alpha = (frac > 0.0) ? cpmlAlphaMax_ * (1.0 - frac) : 0.0;
            b = std::exp(-(sigma / k + alpha) * dt_);
            double den = k * (sigma + k * alpha);
            a = (sigma > 1e-12 && den > 1e-30) ? (sigma / den) * (b - 1.0) : 0.0;
        };
        double domainLen = n * dx_;
        for (int i = 0; i < n; ++i) {
            double x = (i + 0.5) * dx_;
            double dist = 0.0;
            if (x < L) dist = L - x;
            else if (x > domainLen - L) dist = x - (domainLen - L);
            coeff(dist, aP[i], bP[i], kP[i]);
        }
        for (int i = 0; i <= n; ++i) {
            double x = i * dx_;
            double dist = 0.0;
            if (x < L) dist = L - x;
            else if (x > domainLen - L) dist = x - (domainLen - L);
            coeff(dist, aV[i], bV[i], kV[i]);
        }
    };

    buildAxis(nx_, axisActive[0], aPx_, bPx_, kPx_, aVx_, bVx_, kVx_);
    buildAxis(ny_, axisActive[1], aPy_, bPy_, kPy_, aVy_, bVy_, kVy_);
    buildAxis(nz_, axisActive[2], aPz_, bPz_, kPz_, aVz_, bVz_, kVz_);
}

void AcousticSolver::finalizeMedium() {
    if (thermoEnabled_) {
        // Fixed point between tau = dt (default) and dt = cfl dx / cMax with unrelaxed stiffness.
        buildRelaxationArrays();
        for (int iter = 0; iter < 4; ++iter) {
            computeFacesAndCfl();
            if (cfg_.dt > 0.0) dt_ = cfg_.dt;
            else dt_ = cfg_.cfl * dx_ / std::max(cMax_, 1e-9);
            buildRelaxationArrays();
        }
    } else {
        computeFacesAndCfl();
        if (cfg_.dt > 0.0) dt_ = cfg_.dt;
        else dt_ = cfg_.cfl * dx_ / std::max(cMax_, 1e-9);
        buildRelaxationArrays();
    }
    if (dt_ <= 0.0) dt_ = 1e-9;
    buildRelaxationArrays();
    buildCpmLProfiles();
    if (psiPx_.size() != p_.size()) psiPx_.assign(p_.size(), 0.0);
    if (psiPy_.size() != p_.size()) psiPy_.assign(p_.size(), 0.0);
    if (psiPz_.size() != p_.size()) psiPz_.assign(p_.size(), 0.0);
    if (psiVx_.size() != vx_.size()) psiVx_.assign(vx_.size(), 0.0);
    if (psiVy_.size() != vy_.size()) psiVy_.assign(vy_.size(), 0.0);
    if (psiVz_.size() != vz_.size()) psiVz_.assign(vz_.size(), 0.0);
}

void AcousticSolver::enableThermoViscousLoss(bool enabled, double relaxationTimeS) {
    thermoEnabled_ = enabled;
    relaxTauSpec_ = relaxationTimeS;
    buildRelaxationArrays();
    // cMax changes slightly because the unrelaxed stiffness Kr + dK is used for stability;
    // iterate the (weak) fixed point between tau = dt and dt = cfl dx / cMax.
    for (int iter = 0; iter < 4; ++iter) {
        computeFacesAndCfl();
        if (cfg_.dt <= 0.0) dt_ = cfg_.cfl * dx_ / std::max(cMax_, 1e-9);
        buildRelaxationArrays();
    }
    buildCpmLProfiles();
}

void AcousticSolver::setNonlinear(bool enabled) { nonlinearEnabled_ = enabled; }

void AcousticSolver::resetFields() {
    std::fill(p_.begin(), p_.end(), 0.0);
    std::fill(vx_.begin(), vx_.end(), 0.0);
    std::fill(vy_.begin(), vy_.end(), 0.0);
    std::fill(vz_.begin(), vz_.end(), 0.0);
    std::fill(mem_.begin(), mem_.end(), 0.0);
    std::fill(psiPx_.begin(), psiPx_.end(), 0.0);
    std::fill(psiPy_.begin(), psiPy_.end(), 0.0);
    std::fill(psiPz_.begin(), psiPz_.end(), 0.0);
    std::fill(psiVx_.begin(), psiVx_.end(), 0.0);
    std::fill(psiVy_.begin(), psiVy_.end(), 0.0);
    std::fill(psiVz_.begin(), psiVz_.end(), 0.0);
    time_ = 0.0;
}

double AcousticSolver::stabilityLimitDt() const {
    return dx_ / (std::max(cMax_, 1e-9) * std::sqrt(3.0));
}
double AcousticSolver::courantNumber() const { return cMax_ * dt_ / dx_; }
bool AcousticSolver::isStable() const { return courantNumber() <= 1.0 / std::sqrt(3.0) + 1e-9; }

int AcousticSolver::wrapCell(int i, int n) const {
    if (n <= 0) return 0;
    if (cfg_.boundary == AcousticBoundary::Periodic) {
        i %= n;
        if (i < 0) i += n;
        return i;
    }
    return i < 0 ? 0 : (i >= n ? n - 1 : i);
}
int AcousticSolver::wrapFaceX(int i) const {
    if (cfg_.boundary == AcousticBoundary::Periodic) {
        i %= nx_;
        if (i < 0) i += nx_;
        return i;
    }
    return i < 0 ? 0 : (i > nx_ ? nx_ : i);
}
int AcousticSolver::wrapFaceY(int j) const {
    if (cfg_.boundary == AcousticBoundary::Periodic) {
        j %= ny_;
        if (j < 0) j += ny_;
        return j;
    }
    return j < 0 ? 0 : (j > ny_ ? ny_ : j);
}
int AcousticSolver::wrapFaceZ(int k) const {
    if (cfg_.boundary == AcousticBoundary::Periodic) {
        k %= nz_;
        if (k < 0) k += nz_;
        return k;
    }
    return k < 0 ? 0 : (k > nz_ ? nz_ : k);
}

double AcousticSolver::pressureAt(int i, int j, int k) const {
    if (i < 0 || i >= nx_ || j < 0 || j >= ny_ || k < 0 || k >= nz_) return 0.0;
    return p_[idxP(i, j, k)];
}
double AcousticSolver::vxAt(int i, int j, int k) const { return vx_[idxVx(wrapFaceX(i), j, k)]; }
double AcousticSolver::vyAt(int i, int j, int k) const { return vy_[idxVy(i, wrapFaceY(j), k)]; }
double AcousticSolver::vzAt(int i, int j, int k) const { return vz_[idxVz(i, j, wrapFaceZ(k))]; }
void AcousticSolver::setPressureAt(int i, int j, int k, double pPa) {
    if (i < 0 || i >= nx_ || j < 0 || j >= ny_ || k < 0 || k >= nz_) return;
    p_[idxP(i, j, k)] = pPa;
}
void AcousticSolver::setVxAt(int i, int j, int k, double v) {
    if (i < 0 || i > nx_ || j < 0 || j >= ny_ || k < 0 || k >= nz_) return;
    vx_[idxVx(i, j, k)] = v;
}
void AcousticSolver::setVyAt(int i, int j, int k, double v) {
    if (i < 0 || i >= nx_ || j < 0 || j > ny_ || k < 0 || k >= nz_) return;
    vy_[idxVy(i, j, k)] = v;
}
void AcousticSolver::setVzAt(int i, int j, int k, double v) {
    if (i < 0 || i >= nx_ || j < 0 || j >= ny_ || k < 0 || k > nz_) return;
    vz_[idxVz(i, j, k)] = v;
}
double AcousticSolver::densityAt(int i, int j, int k) const { return rho_[idxP(i, j, k)]; }
double AcousticSolver::bulkModulusAt(int i, int j, int k) const { return Kr_[idxP(i, j, k)]; }
double AcousticSolver::soundSpeedAt(int i, int j, int k) const {
    int c = idxP(i, j, k);
    return std::sqrt(std::max(Kr_[c] / rho_[c], 0.0));
}

double AcousticSolver::vxCell(int i, int j, int k) const {
    int ic = wrapCell(i, nx_), jc = wrapCell(j, ny_), kc = wrapCell(k, nz_);
    return 0.5 * (vx_[idxVx(ic, jc, kc)] + vx_[idxVx(ic + 1, jc, kc)]);
}
double AcousticSolver::vyCell(int i, int j, int k) const {
    int ic = wrapCell(i, nx_), jc = wrapCell(j, ny_), kc = wrapCell(k, nz_);
    return 0.5 * (vy_[idxVy(ic, jc, kc)] + vy_[idxVy(ic, jc + 1, kc)]);
}
double AcousticSolver::vzCell(int i, int j, int k) const {
    int ic = wrapCell(i, nx_), jc = wrapCell(j, ny_), kc = wrapCell(k, nz_);
    return 0.5 * (vz_[idxVz(ic, jc, kc)] + vz_[idxVz(ic, jc, kc + 1)]);
}

void AcousticSolver::updateVelocities() {
    const double invDx = 1.0 / dx_;
    const bool periodic = cfg_.boundary == AcousticBoundary::Periodic;
    const bool usePmlX = (cpmlActive_ & 1) != 0;
    const bool usePmlY = (cpmlActive_ & 2) != 0;
    const bool usePmlZ = (cpmlActive_ & 4) != 0;
    const double dt = dt_;

    // ---- vx faces -------------------------------------------------------------------------
    {
        int iStart = periodic ? 0 : 1;
        int iEnd = periodic ? nx_ - 1 : nx_ - 1;
        for (int k = 0; k < nz_; ++k)
            for (int j = 0; j < ny_; ++j)
                for (int i = iStart; i <= iEnd; ++i) {
                    int im = (i == 0) ? nx_ - 1 : i - 1;
                    double raw = (p_[idxP(i, j, k)] - p_[idxP(im, j, k)]) * invDx;
                    double eff = raw;
                    int f = idxVx(i, j, k);
                    if (usePmlX) {
                        double psi = bVx_[i] * psiVx_[f] + aVx_[i] * raw;
                        psiVx_[f] = psi;
                        eff = raw / kVx_[i] + psi;
                    }
                    double acc = -eff / rhoVx_[f];
                    if (nonlinearEnabled_) {
                        double pf = 0.5 * (p_[idxP(i, j, k)] + p_[idxP(im, j, k)]);
                        int cl = idxP(im, j, k), cr = idxP(i, j, k);
                        double Kf = 0.5 * (Kr_[cl] + dK_[cl] + Kr_[cr] + dK_[cr]);
                        if (Kf > 1e-9) acc *= (1.0 - pf / Kf);
                    }
                    vx_[f] += dt * acc;
                }
        if (periodic) {
            for (int k = 0; k < nz_; ++k)
                for (int j = 0; j < ny_; ++j)
                    vx_[idxVx(nx_, j, k)] = vx_[idxVx(0, j, k)];
        } else {
            for (int k = 0; k < nz_; ++k)
                for (int j = 0; j < ny_; ++j) {
                    vx_[idxVx(0, j, k)] = 0.0;
                    vx_[idxVx(nx_, j, k)] = 0.0;
                }
        }
    }

    // ---- vy faces -------------------------------------------------------------------------
    {
        int jStart = periodic ? 0 : 1;
        for (int k = 0; k < nz_; ++k)
            for (int j = jStart; j <= ny_ - 1; ++j)
                for (int i = 0; i < nx_; ++i) {
                    int jm = (j == 0) ? ny_ - 1 : j - 1;
                    double raw = (p_[idxP(i, j, k)] - p_[idxP(i, jm, k)]) * invDx;
                    double eff = raw;
                    int f = idxVy(i, j, k);
                    if (usePmlY) {
                        double psi = bVy_[j] * psiVy_[f] + aVy_[j] * raw;
                        psiVy_[f] = psi;
                        eff = raw / kVy_[j] + psi;
                    }
                    double acc = -eff / rhoVy_[f];
                    if (nonlinearEnabled_) {
                        double pf = 0.5 * (p_[idxP(i, j, k)] + p_[idxP(i, jm, k)]);
                        int c1 = idxP(i, jm, k), c2 = idxP(i, j, k);
                        double Kf = 0.5 * (Kr_[c1] + dK_[c1] + Kr_[c2] + dK_[c2]);
                        if (Kf > 1e-9) acc *= (1.0 - pf / Kf);
                    }
                    vy_[f] += dt * acc;
                }
        if (periodic) {
            for (int k = 0; k < nz_; ++k)
                for (int i = 0; i < nx_; ++i)
                    vy_[idxVy(i, ny_, k)] = vy_[idxVy(i, 0, k)];
        } else {
            for (int k = 0; k < nz_; ++k)
                for (int i = 0; i < nx_; ++i) {
                    vy_[idxVy(i, 0, k)] = 0.0;
                    vy_[idxVy(i, ny_, k)] = 0.0;
                }
        }
    }

    // ---- vz faces -------------------------------------------------------------------------
    {
        int kStart = periodic ? 0 : 1;
        for (int k = kStart; k <= nz_ - 1; ++k)
            for (int j = 0; j < ny_; ++j)
                for (int i = 0; i < nx_; ++i) {
                    int km = (k == 0) ? nz_ - 1 : k - 1;
                    double raw = (p_[idxP(i, j, k)] - p_[idxP(i, j, km)]) * invDx;
                    double eff = raw;
                    int f = idxVz(i, j, k);
                    if (usePmlZ) {
                        double psi = bVz_[k] * psiVz_[f] + aVz_[k] * raw;
                        psiVz_[f] = psi;
                        eff = raw / kVz_[k] + psi;
                    }
                    double acc = -eff / rhoVz_[f];
                    if (nonlinearEnabled_) {
                        double pf = 0.5 * (p_[idxP(i, j, k)] + p_[idxP(i, j, km)]);
                        int c1 = idxP(i, j, km), c2 = idxP(i, j, k);
                        double Kf = 0.5 * (Kr_[c1] + dK_[c1] + Kr_[c2] + dK_[c2]);
                        if (Kf > 1e-9) acc *= (1.0 - pf / Kf);
                    }
                    vz_[f] += dt * acc;
                }
        if (periodic) {
            for (int j = 0; j < ny_; ++j)
                for (int i = 0; i < nx_; ++i)
                    vz_[idxVz(i, j, nz_)] = vz_[idxVz(i, j, 0)];
        } else {
            for (int j = 0; j < ny_; ++j)
                for (int i = 0; i < nx_; ++i) {
                    vz_[idxVz(i, j, 0)] = 0.0;
                    vz_[idxVz(i, j, nz_)] = 0.0;
                }
        }
    }

    if (nonlinearEnabled_) applyNonlinearAdvectionVelocity();
}

void AcousticSolver::applyNonlinearAdvectionVelocity() {
    // Adds -(v.grad)v to the velocity update using centred staggered differences.
    const double invDx = 1.0 / dx_;
    const double dt = dt_;
    const bool periodic = cfg_.boundary == AcousticBoundary::Periodic;

    // vx faces
    {
        int iStart = periodic ? 0 : 1;
        for (int k = 0; k < nz_; ++k)
            for (int j = 0; j < ny_; ++j)
                for (int i = iStart; i <= nx_ - 1; ++i) {
                    int im = (i == 0) ? nx_ - 1 : i - 1;
                    double uL = 0.5 * (vxCell(im, j, k) + vxCell(i, j, k));
                    double dudx = (vxCell(i, j, k) - vxCell(im, j, k)) * invDx;
                    double vAt = 0.5 * (vyCell(im, j, k) + vyCell(i, j, k));
                    double wAt = 0.5 * (vzCell(im, j, k) + vzCell(i, j, k));
                    double dudy = 0.25 * ((vxCell(im, j + 1, k) - vxCell(im, j - 1, k)) +
                                          (vxCell(i, j + 1, k) - vxCell(i, j - 1, k))) * invDx;
                    double dudz = 0.25 * ((vxCell(im, j, k + 1) - vxCell(im, j, k - 1)) +
                                          (vxCell(i, j, k + 1) - vxCell(i, j, k - 1))) * invDx;
                    double adv = uL * dudx + vAt * dudy + wAt * dudz;
                    vx_[idxVx(i, j, k)] -= dt * adv;
                }
    }
    // vy faces
    {
        int jStart = periodic ? 0 : 1;
        for (int k = 0; k < nz_; ++k)
            for (int j = jStart; j <= ny_ - 1; ++j)
                for (int i = 0; i < nx_; ++i) {
                    int jm = (j == 0) ? ny_ - 1 : j - 1;
                    double vL = 0.5 * (vyCell(i, jm, k) + vyCell(i, j, k));
                    double dvdy = (vyCell(i, j, k) - vyCell(i, jm, k)) * invDx;
                    double uAt = 0.5 * (vxCell(i, jm, k) + vxCell(i, j, k));
                    double wAt = 0.5 * (vzCell(i, jm, k) + vzCell(i, j, k));
                    double dvdx = 0.25 * ((vyCell(i + 1, jm, k) - vyCell(i - 1, jm, k)) +
                                          (vyCell(i + 1, j, k) - vyCell(i - 1, j, k))) * invDx;
                    double dvdz = 0.25 * ((vyCell(i, jm, k + 1) - vyCell(i, jm, k - 1)) +
                                          (vyCell(i, j, k + 1) - vyCell(i, j, k - 1))) * invDx;
                    double adv = uAt * dvdx + vL * dvdy + wAt * dvdz;
                    vy_[idxVy(i, j, k)] -= dt * adv;
                }
    }
    // vz faces
    {
        int kStart = periodic ? 0 : 1;
        for (int k = kStart; k <= nz_ - 1; ++k)
            for (int j = 0; j < ny_; ++j)
                for (int i = 0; i < nx_; ++i) {
                    int km = (k == 0) ? nz_ - 1 : k - 1;
                    double wL = 0.5 * (vzCell(i, j, km) + vzCell(i, j, k));
                    double dwdz = (vzCell(i, j, k) - vzCell(i, j, km)) * invDx;
                    double uAt = 0.5 * (vxCell(i, j, km) + vxCell(i, j, k));
                    double vAt = 0.5 * (vyCell(i, j, km) + vyCell(i, j, k));
                    double dwdx = 0.25 * ((vzCell(i + 1, j, km) - vzCell(i - 1, j, km)) +
                                          (vzCell(i + 1, j, k) - vzCell(i - 1, j, k))) * invDx;
                    double dwdy = 0.25 * ((vzCell(i, j + 1, km) - vzCell(i, j - 1, km)) +
                                          (vzCell(i, j + 1, k) - vzCell(i, j - 1, k))) * invDx;
                    double adv = uAt * dwdx + vAt * dwdy + wL * dwdz;
                    vz_[idxVz(i, j, k)] -= dt * adv;
                }
    }
}

void AcousticSolver::updatePressure() {
    const double invDx = 1.0 / dx_;
    const double dt = dt_;
    const double cellVol = dx_ * dx_ * dx_;
    const bool usePmlX = (cpmlActive_ & 1) != 0;
    const bool usePmlY = (cpmlActive_ & 2) != 0;
    const bool usePmlZ = (cpmlActive_ & 4) != 0;
    (void)cellVol;

    for (int k = 0; k < nz_; ++k)
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i) {
                int c = idxP(i, j, k);
                // divergence (staggered)
                double dvx = (vx_[idxVx(i + 1, j, k)] - vx_[idxVx(i, j, k)]) * invDx;
                double dvy = (vy_[idxVy(i, j + 1, k)] - vy_[idxVy(i, j, k)]) * invDx;
                double dvz = (vz_[idxVz(i, j, k + 1)] - vz_[idxVz(i, j, k)]) * invDx;

                double cx = dvx, cy = dvy, cz = dvz;
                if (usePmlX) {
                    double psi = bPx_[i] * psiPx_[c] + aPx_[i] * dvx;
                    psiPx_[c] = psi;
                    cx = dvx / kPx_[i] + psi;
                }
                if (usePmlY) {
                    double psi = bPy_[j] * psiPy_[c] + aPy_[j] * dvy;
                    psiPy_[c] = psi;
                    cy = dvy / kPy_[j] + psi;
                }
                if (usePmlZ) {
                    double psi = bPz_[k] * psiPz_[c] + aPz_[k] * dvz;
                    psiPz_[c] = psi;
                    cz = dvz / kPz_[k] + psi;
                }
                double D = cx + cy + cz;

                double pOld = p_[c];
                // Relaxation auxiliary viscous pressure s (half time level):
                // s^{n+1/2} = em s^{n-1/2} - dK (1-em) D^{n+1/2}
                double sNew = 0.0;
                if (tau_[c] > 0.0) sNew = em_[c] * mem_[c] - cP2_[c] * D;
                double pNew = pOld - cP1_[c] * D - dt * sNew;

                if (nonlinearEnabled_) {
                    double vxc = 0.5 * (vx_[idxVx(i, j, k)] + vx_[idxVx(i + 1, j, k)]);
                    double vyc = 0.5 * (vy_[idxVy(i, j, k)] + vy_[idxVy(i, j + 1, k)]);
                    double vzc = 0.5 * (vz_[idxVz(i, j, k)] + vz_[idxVz(i, j, k + 1)]);
                    int ip = wrapCell(i + 1, nx_), im = wrapCell(i - 1, nx_);
                    int jp = wrapCell(j + 1, ny_), jm = wrapCell(j - 1, ny_);
                    int kp = wrapCell(k + 1, nz_), km = wrapCell(k - 1, nz_);
                    double dpdx = (p_[idxP(ip, j, k)] - p_[idxP(im, j, k)]) * 0.5 * invDx;
                    double dpdy = (p_[idxP(i, jp, k)] - p_[idxP(i, jm, k)]) * 0.5 * invDx;
                    double dpdz = (p_[idxP(i, j, kp)] - p_[idxP(i, j, km)]) * 0.5 * invDx;
                    double advP = vxc * dpdx + vyc * dpdy + vzc * dpdz;
                    pNew -= dt * ((1.0 + ba_[c]) * pOld * D + advP);
                }

                if (tau_[c] > 0.0) mem_[c] = sNew;
                p_[c] = pNew;
            }
}

void AcousticSolver::step() {
    updateVelocities();
    updatePressure();
    time_ += dt_;
}

void AcousticSolver::step(int n) {
    for (int s = 0; s < n; ++s) step();
}

namespace {
struct TriWeights {
    int i0 = 0, i1 = 0;
    double w0 = 1.0, w1 = 0.0;
};
// 1D linear interpolation weights for a point at coordinate xRelative in units of cells,
// where grid samples are at integer indices (i.e. xRelative = x/dx or x/dx - 0.5).
TriWeights linearWeights(double xRel, int n, bool periodic) {
    TriWeights t;
    int i0 = (int)std::floor(xRel);
    double f = xRel - i0;
    int i1 = i0 + 1;
    if (periodic) {
        i0 %= n; if (i0 < 0) i0 += n;
        i1 %= n; if (i1 < 0) i1 += n;
        t.i0 = i0; t.i1 = i1; t.w0 = 1.0 - f; t.w1 = f;
    } else {
        if (i0 < 0) { i0 = 0; i1 = 0; f = 0.0; }
        if (i0 >= n) { i0 = n - 1; i1 = n - 1; f = 0.0; }
        if (i1 >= n) { i1 = n - 1; }
        t.i0 = i0; t.i1 = i1; t.w0 = 1.0 - f; t.w1 = f;
    }
    return t;
}
} // namespace

void AcousticSolver::addMonopoleSource(const AcousticVec3& posM, double volumeVelocityM3S) {
    const bool periodic = cfg_.boundary == AcousticBoundary::Periodic;
    TriWeights tx = linearWeights(posM.x / dx_ - 0.5, nx_, periodic);
    TriWeights ty = linearWeights(posM.y / dx_ - 0.5, ny_, periodic);
    TriWeights tz = linearWeights(posM.z / dx_ - 0.5, nz_, periodic);
    const int ix[2] = {tx.i0, tx.i1}, iy[2] = {ty.i0, ty.i1}, iz[2] = {tz.i0, tz.i1};
    const double wx[2] = {tx.w0, tx.w1}, wy[2] = {ty.w0, ty.w1}, wz[2] = {tz.w0, tz.w1};
    double vol = dx_ * dx_ * dx_;
    for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b)
            for (int c2 = 0; c2 < 2; ++c2) {
                double w = wx[a] * wy[b] * wz[c2];
                if (w == 0.0) continue;
                int c = idxP(ix[a], iy[b], iz[c2]);
                double Ku = Kr_[c] + dK_[c];
                p_[c] += Ku * volumeVelocityM3S * w * dt_ / vol;
            }
}

void AcousticSolver::addBodyForce(const AcousticVec3& posM, const AcousticVec3& forceN) {
    const bool periodic = cfg_.boundary == AcousticBoundary::Periodic;
    double vol = dx_ * dx_ * dx_;
    double dt = dt_, invVol = 1.0 / vol;

    // x-component: vx faces are at x = i dx; y,z at cell centres (j+0.5)dx.
    if (forceN.x != 0.0) {
        TriWeights tx = linearWeights(posM.x / dx_, periodic ? nx_ : nx_ + 1, periodic);
        TriWeights ty = linearWeights(posM.y / dx_ - 0.5, ny_, periodic);
        TriWeights tz = linearWeights(posM.z / dx_ - 0.5, nz_, periodic);
        int ix[2] = {tx.i0, tx.i1};
        double wx[2] = {tx.w0, tx.w1};
        int iy[2] = {ty.i0, ty.i1}, iz[2] = {tz.i0, tz.i1};
        double wy[2] = {ty.w0, ty.w1}, wz[2] = {tz.w0, tz.w1};
        for (int a = 0; a < 2; ++a) {
            int i = ix[a];
            if (!periodic) { i = std::max(1, std::min(nx_ - 1, i)); }
            for (int b = 0; b < 2; ++b)
                for (int c2 = 0; c2 < 2; ++c2) {
                    double w = wx[a] * wy[b] * wz[c2];
                    if (w == 0.0) continue;
                    int f = idxVx(i, iy[b], iz[c2]);
                    vx_[f] += forceN.x * w * dt * invVol / rhoVx_[f];
                }
        }
    }
    // y-component: vy faces at y = j dx; x,z at cell centres.
    if (forceN.y != 0.0) {
        TriWeights tx = linearWeights(posM.x / dx_ - 0.5, nx_, periodic);
        TriWeights ty = linearWeights(posM.y / dx_, periodic ? ny_ : ny_ + 1, periodic);
        TriWeights tz = linearWeights(posM.z / dx_ - 0.5, nz_, periodic);
        int ix[2] = {tx.i0, tx.i1}, iy[2] = {ty.i0, ty.i1}, iz[2] = {tz.i0, tz.i1};
        double wx[2] = {tx.w0, tx.w1}, wy[2] = {ty.w0, ty.w1}, wz[2] = {tz.w0, tz.w1};
        for (int b = 0; b < 2; ++b) {
            int j = iy[b];
            if (!periodic) { j = std::max(1, std::min(ny_ - 1, j)); }
            for (int a = 0; a < 2; ++a)
                for (int c2 = 0; c2 < 2; ++c2) {
                    double w = wx[a] * wy[b] * wz[c2];
                    if (w == 0.0) continue;
                    int f = idxVy(ix[a], j, iz[c2]);
                    vy_[f] += forceN.y * w * dt * invVol / rhoVy_[f];
                }
        }
    }
    // z-component: vz faces at z = k dx; x,y at cell centres.
    if (forceN.z != 0.0) {
        TriWeights tx = linearWeights(posM.x / dx_ - 0.5, nx_, periodic);
        TriWeights ty = linearWeights(posM.y / dx_ - 0.5, ny_, periodic);
        TriWeights tz = linearWeights(posM.z / dx_, periodic ? nz_ : nz_ + 1, periodic);
        int ix[2] = {tx.i0, tx.i1}, iy[2] = {ty.i0, ty.i1}, iz[2] = {tz.i0, tz.i1};
        double wx[2] = {tx.w0, tx.w1}, wy[2] = {ty.w0, ty.w1}, wz[2] = {tz.w0, tz.w1};
        for (int c2 = 0; c2 < 2; ++c2) {
            int k = iz[c2];
            if (!periodic) { k = std::max(1, std::min(nz_ - 1, k)); }
            for (int a = 0; a < 2; ++a)
                for (int b = 0; b < 2; ++b) {
                    double w = wx[a] * wy[b] * wz[c2];
                    if (w == 0.0) continue;
                    int f = idxVz(ix[a], iy[b], k);
                    vz_[f] += forceN.z * w * dt * invVol / rhoVz_[f];
                }
        }
    }
}

void AcousticSolver::addPressureImpulseCell(int i, int j, int k, double deltaPa) {
    if (i < 0 || i >= nx_ || j < 0 || j >= ny_ || k < 0 || k >= nz_) return;
    p_[idxP(i, j, k)] += deltaPa;
}

double AcousticSolver::probePressure(const AcousticVec3& posM) const {
    const bool periodic = cfg_.boundary == AcousticBoundary::Periodic;
    TriWeights tx = linearWeights(posM.x / dx_ - 0.5, nx_, periodic);
    TriWeights ty = linearWeights(posM.y / dx_ - 0.5, ny_, periodic);
    TriWeights tz = linearWeights(posM.z / dx_ - 0.5, nz_, periodic);
    const int ix[2] = {tx.i0, tx.i1}, iy[2] = {ty.i0, ty.i1}, iz[2] = {tz.i0, tz.i1};
    const double wx[2] = {tx.w0, tx.w1}, wy[2] = {ty.w0, ty.w1}, wz[2] = {tz.w0, tz.w1};
    double sum = 0.0;
    for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b)
            for (int c = 0; c < 2; ++c)
                sum += wx[a] * wy[b] * wz[c] * p_[idxP(ix[a], iy[b], iz[c])];
    return sum;
}

AcousticVec3 AcousticSolver::probeVelocity(const AcousticVec3& posM) const {
    const bool periodic = cfg_.boundary == AcousticBoundary::Periodic;
    TriWeights tx = linearWeights(posM.x / dx_ - 0.5, nx_, periodic);
    TriWeights ty = linearWeights(posM.y / dx_ - 0.5, ny_, periodic);
    TriWeights tz = linearWeights(posM.z / dx_ - 0.5, nz_, periodic);
    const int ix[2] = {tx.i0, tx.i1}, iy[2] = {ty.i0, ty.i1}, iz[2] = {tz.i0, tz.i1};
    const double wx[2] = {tx.w0, tx.w1}, wy[2] = {ty.w0, ty.w1}, wz[2] = {tz.w0, tz.w1};
    AcousticVec3 v;
    for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b)
            for (int c = 0; c < 2; ++c) {
                double w = wx[a] * wy[b] * wz[c];
                int i = ix[a], j = iy[b], k = iz[c];
                v.x += w * 0.5 * (vx_[idxVx(i, j, k)] + vx_[idxVx(i + 1, j, k)]);
                v.y += w * 0.5 * (vy_[idxVy(i, j, k)] + vy_[idxVy(i, j + 1, k)]);
                v.z += w * 0.5 * (vz_[idxVz(i, j, k)] + vz_[idxVz(i, j, k + 1)]);
            }
    return v;
}

double AcousticSolver::totalEnergyJ() const {
    // Instantaneous physical acoustic energy at integer time t_n:
    //   E = sum_cells p^2/(2 Kr) V + sum_faces (1/2) rho_face v(t_n)^2 V
    // After a full step p is at t_n and v at t_{n-1/2}; v(t_n) is reconstructed to second order
    // with v(t_n) = v(t_{n-1/2}) - (dt/(2 rho)) grad p(t_n).  This removes the O(omega dt)
    // staggered-time oscillation that a naive p^n/v^{n-1/2} energy would show.
    // Each staggered face owns one cell volume; for periodic domains the duplicated outer
    // face (index n) is excluded so every face is counted exactly once.
    const double vol = dx_ * dx_ * dx_;
    const double invDx = 1.0 / dx_;
    const double halfDt = 0.5 * dt_;
    const bool periodic = cfg_.boundary == AcousticBoundary::Periodic;
    double sum = 0.0;
    for (int k = 0; k < nz_; ++k)
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i) {
                int c = idxP(i, j, k);
                sum += Kr_[c] > 0.0 ? 0.5 * p_[c] * p_[c] / Kr_[c] : 0.0;
            }
    int iMax = (periodic && nx_ > 1) ? nx_ - 1 : nx_;
    for (int k = 0; k < nz_; ++k)
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i <= iMax; ++i) {
                int f = idxVx(i, j, k);
                double v = vx_[f];
                if (i >= 1 && i <= nx_ - 1) {
                    double raw = (p_[idxP(i, j, k)] - p_[idxP(i - 1, j, k)]) * invDx;
                    v -= halfDt * raw / rhoVx_[f];
                } else if (periodic && i == 0 && nx_ > 1) {
                    double raw = (p_[idxP(0, j, k)] - p_[idxP(nx_ - 1, j, k)]) * invDx;
                    v -= halfDt * raw / rhoVx_[f];
                }
                sum += 0.5 * rhoVx_[f] * v * v;
            }
    int jMax = (periodic && ny_ > 1) ? ny_ - 1 : ny_;
    for (int k = 0; k < nz_; ++k)
        for (int j = 0; j <= jMax; ++j)
            for (int i = 0; i < nx_; ++i) {
                int f = idxVy(i, j, k);
                double v = vy_[f];
                if (j >= 1 && j <= ny_ - 1) {
                    double raw = (p_[idxP(i, j, k)] - p_[idxP(i, j - 1, k)]) * invDx;
                    v -= halfDt * raw / rhoVy_[f];
                } else if (periodic && j == 0 && ny_ > 1) {
                    double raw = (p_[idxP(i, 0, k)] - p_[idxP(i, ny_ - 1, k)]) * invDx;
                    v -= halfDt * raw / rhoVy_[f];
                }
                sum += 0.5 * rhoVy_[f] * v * v;
            }
    int kMax = (periodic && nz_ > 1) ? nz_ - 1 : nz_;
    for (int k = 0; k <= kMax; ++k)
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i) {
                int f = idxVz(i, j, k);
                double v = vz_[f];
                if (k >= 1 && k <= nz_ - 1) {
                    double raw = (p_[idxP(i, j, k)] - p_[idxP(i, j, k - 1)]) * invDx;
                    v -= halfDt * raw / rhoVz_[f];
                } else if (periodic && k == 0 && nz_ > 1) {
                    double raw = (p_[idxP(i, j, 0)] - p_[idxP(i, j, nz_ - 1)]) * invDx;
                    v -= halfDt * raw / rhoVz_[f];
                }
                sum += 0.5 * rhoVz_[f] * v * v;
            }
    return sum * vol;
}

AcousticDiagnostics AcousticSolver::diagnostics() const {
    AcousticDiagnostics d;
    d.timeS = time_;
    d.dtS = dt_;
    d.courantNumber = courantNumber();
    d.stabilityLimitDtS = stabilityLimitDt();
    d.stable = isStable();
    double vol = dx_ * dx_ * dx_;
    double pot = 0.0, maxp = 0.0, sump2 = 0.0;
    size_t nc = (size_t)nx_ * ny_ * nz_;
    for (int k = 0; k < nz_; ++k)
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i) {
                int c = idxP(i, j, k);
                pot += Kr_[c] > 0.0 ? 0.5 * p_[c] * p_[c] / Kr_[c] : 0.0;
                double ap = std::fabs(p_[c]);
                if (ap > maxp) maxp = ap;
                sump2 += p_[c] * p_[c];
            }
    d.potentialEnergyJ = pot * vol;
    d.totalEnergyJ = totalEnergyJ();
    d.kineticEnergyJ = d.totalEnergyJ - d.potentialEnergyJ;
    d.maxAbsPressurePa = maxp;
    d.rmsPressurePa = nc > 0 ? std::sqrt(sump2 / (double)nc) : 0.0;
    d.netPoyntingFluxXW = poyntingFluxXW(nx_ / 2);
    return d;
}

AcousticVec3 AcousticSolver::poyntingAtCell(int i, int j, int k) const {
    AcousticVec3 v;
    v.x = 0.5 * (vx_[idxVx(i, j, k)] + vx_[idxVx(i + 1, j, k)]);
    v.y = 0.5 * (vy_[idxVy(i, j, k)] + vy_[idxVy(i, j + 1, k)]);
    v.z = 0.5 * (vz_[idxVz(i, j, k)] + vz_[idxVz(i, j, k + 1)]);
    return v * p_[idxP(i, j, k)];
}

double AcousticSolver::poyntingFluxXW(int iFace) const {
    if (iFace < 0 || iFace > nx_) return 0.0;
    double area = dx_ * dx_;
    double sum = 0.0;
    for (int k = 0; k < nz_; ++k)
        for (int j = 0; j < ny_; ++j) {
            double pf;
            if (iFace == 0) pf = p_[idxP(0, j, k)];
            else if (iFace == nx_) pf = p_[idxP(nx_ - 1, j, k)];
            else pf = 0.5 * (p_[idxP(iFace - 1, j, k)] + p_[idxP(iFace, j, k)]);
            sum += pf * vx_[idxVx(iFace, j, k)];
        }
    return sum * area;
}

double AcousticSolver::poyntingFluxYW(int jFace) const {
    if (jFace < 0 || jFace > ny_) return 0.0;
    double area = dx_ * dx_;
    double sum = 0.0;
    for (int k = 0; k < nz_; ++k)
        for (int i = 0; i < nx_; ++i) {
            double pf;
            if (jFace == 0) pf = p_[idxP(i, 0, k)];
            else if (jFace == ny_) pf = p_[idxP(i, ny_ - 1, k)];
            else pf = 0.5 * (p_[idxP(i, jFace - 1, k)] + p_[idxP(i, jFace, k)]);
            sum += pf * vy_[idxVy(i, jFace, k)];
        }
    return sum * area;
}

double AcousticSolver::poyntingFluxZW(int kFace) const {
    if (kFace < 0 || kFace > nz_) return 0.0;
    double area = dx_ * dx_;
    double sum = 0.0;
    for (int j = 0; j < ny_; ++j)
        for (int i = 0; i < nx_; ++i) {
            double pf;
            if (kFace == 0) pf = p_[idxP(i, j, 0)];
            else if (kFace == nz_) pf = p_[idxP(i, j, nz_ - 1)];
            else pf = 0.5 * (p_[idxP(i, j, kFace - 1)] + p_[idxP(i, j, kFace)]);
            sum += pf * vz_[idxVz(i, j, kFace)];
        }
    return sum * area;
}

AcousticSnapshot AcousticSolver::captureSnapshot() const {
    AcousticSnapshot s;
    s.nx = nx_; s.ny = ny_; s.nz = nz_; s.dx = dx_; s.timeS = time_;
    size_t nc = (size_t)nx_ * ny_ * nz_;
    s.pressurePa.assign(nc, 0.0f);
    s.velocityX.assign(nc, 0.0f);
    s.velocityY.assign(nc, 0.0f);
    s.velocityZ.assign(nc, 0.0f);
    for (int k = 0; k < nz_; ++k)
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i) {
                size_t c = (size_t)idxP(i, j, k);
                s.pressurePa[c] = (float)p_[c];
                s.velocityX[c] = (float)(0.5 * (vx_[idxVx(i, j, k)] + vx_[idxVx(i + 1, j, k)]));
                s.velocityY[c] = (float)(0.5 * (vy_[idxVy(i, j, k)] + vy_[idxVy(i, j + 1, k)]));
                s.velocityZ[c] = (float)(0.5 * (vz_[idxVz(i, j, k)] + vz_[idxVz(i, j, k + 1)]));
            }
    return s;
}

} // namespace tl::phys
