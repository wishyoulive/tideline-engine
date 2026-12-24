#include "physics/advanced.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace tl::phys {

// ---------------- Relativity ----------------
double lorentzGamma(double beta) {
    double b2 = beta * beta;
    if (b2 >= 1.0) return std::numeric_limits<double>::infinity();
    return 1.0 / std::sqrt(1.0 - b2);
}
Vec4 lorentzBoostX(const Vec4& v, double beta) {
    double g = lorentzGamma(beta);
    if (!std::isfinite(g)) return v;
    return { g * (v.t - beta * v.x), g * (v.x - beta * v.t), v.y, v.z };
}
double invariantInterval2(const Vec4& v) { return v.t*v.t - v.x*v.x - v.y*v.y - v.z*v.z; }
double properTimeRate(double beta) { double b2 = beta * beta; return b2 >= 1.0 ? 0.0 : std::sqrt(1.0 - b2); }
double relDopplerFactor(double beta, double cosThetaView) {
    double b2 = beta * beta;
    if (b2 >= 1.0) return 0.0;
    return std::sqrt(1.0 - b2) / std::max(1e-12, 1.0 - beta * cosThetaView);
}
double relativisticEnergyJ(double massKg, double momentumKgMs) {
    double mc2 = massKg * Constants::c * Constants::c;
    double pc = momentumKgMs * Constants::c;
    return std::sqrt(mc2 * mc2 + pc * pc);
}
double relativisticMomentumKgMs(double massKg, double beta) {
    double g = lorentzGamma(beta);
    if (!std::isfinite(g)) return std::numeric_limits<double>::infinity();
    return g * massKg * beta * Constants::c;
}
double schwarzschildRadiusM(double massKg) { return 2.0 * Constants::G * massKg / (Constants::c * Constants::c); }
double gravTimeDilationFactor(double r, double massKg) {
    double rs = schwarzschildRadiusM(massKg);
    if (r <= rs) return 0.0;
    return std::sqrt(std::max(0.0, 1.0 - rs / r));
}
double grLightDeflectionRad(double M, double impactParamM) {
    return 4.0 * Constants::G * M / std::max(impactParamM * Constants::c * Constants::c, 1e-30);
}
double schwarzschildIscoR(double M) { return 6.0 * Constants::G * M / (Constants::c * Constants::c); }
double schwarzschildPhotonSphereR(double M) { return 3.0 * Constants::G * M / (Constants::c * Constants::c); }
double grCircularOrbitOmega(double M, double r) {
    return std::sqrt(Constants::G * M / std::max(r * r * r, 1e-30));
}
double grCircularOrbitEnergyPerMass(double M, double r) {
    double rs = schwarzschildRadiusM(M);
    if (r <= 1.5 * rs) return 0.0;
    return (1.0 - rs / r) / std::sqrt(1.0 - 1.5 * rs / r);
}
GeodesicState grOrbitAccel(const GeodesicState& s, double M) {
    double r = std::max(s.r, 1e-9);
    double r2 = r * r;
    double r4 = r2 * r2;
    double pr = s.pr;
    double pphi = s.L / r2;
    double dr = pr;
    double dpr = -Constants::G * M / r2 + s.L * s.L / (r2 * r) - 3.0 * Constants::G * M * s.L * s.L / (Constants::c * Constants::c * r4);
    return { dr, dpr, pphi, 0.0 };
}
GeodesicState grOrbitStepRK4(const GeodesicState& s, double M, double dTau) {
    auto add = [](const GeodesicState& a, const GeodesicState& b, double k) {
        return GeodesicState{ a.r + b.r*k, a.pr + b.pr*k, a.phi + b.phi*k, a.L + b.L*k };
    };
    GeodesicState k1 = grOrbitAccel(s, M);
    GeodesicState k2 = grOrbitAccel(add(s, k1, dTau*0.5), M);
    GeodesicState k3 = grOrbitAccel(add(s, k2, dTau*0.5), M);
    GeodesicState k4 = grOrbitAccel(add(s, k3, dTau), M);
    return { s.r + dTau/6.0*(k1.r + 2*k2.r + 2*k3.r + k4.r),
             s.pr + dTau/6.0*(k1.pr + 2*k2.pr + 2*k3.pr + k4.pr),
             s.phi + dTau/6.0*(k1.phi + 2*k2.phi + 2*k3.phi + k4.phi), s.L };
}

// ---------------- Quantum / atomic / statistical ----------------
double planckLengthM() { return std::sqrt(Constants::hbar * Constants::G / (Constants::c*Constants::c*Constants::c)); }
double planckTimeS() { return planckLengthM() / Constants::c; }
double planckMassKg() { return std::sqrt(Constants::hbar * Constants::c / Constants::G); }
double planckEnergyJ() { return planckMassKg() * Constants::c * Constants::c; }
double planckTemperatureK() { return planckEnergyJ() / Constants::kB; }
double blackbodyRadianceWm2SrNm(double wavelengthM, double tempK) {
    double l = std::max(wavelengthM, 1e-12);
    double x = Constants::hPlanck * Constants::c / (l * Constants::kB * std::max(tempK, 1e-9));
    if (x > 700.0) return 0.0;
    return (2.0 * Constants::hPlanck * Constants::c * Constants::c / std::pow(l, 5.0)) / std::expm1(x);
}
double blackbodyExitanceWm2(double tempK) { return Constants::sigmaSB * std::pow(std::max(tempK, 0.0), 4.0); }
double wienPeakWavelengthM(double tempK) { return 2.897771955e-3 / std::max(tempK, 1e-9); }
double hydrogenEnergyLevelJ(int n, int Z) {
    int nn = std::max(1, n);
    return -13.605693122994 * Constants::eV * (double)(Z * Z) / (double)(nn * nn);
}
double hydrogenTransitionWavelengthM(int nHigh, int nLow, int Z) {
    double dE = hydrogenEnergyLevelJ(nHigh, Z) - hydrogenEnergyLevelJ(nLow, Z);
    return Constants::hPlanck * Constants::c / std::max(std::fabs(dE), 1e-99);
}
double particleInBoxEnergyJ(int n, double lengthM, double massKg) {
    double k = Constants::pi * (double)std::max(1, n) / std::max(lengthM, 1e-15);
    return Constants::hbar * Constants::hbar * k * k / (2.0 * std::max(massKg, 1e-35));
}
double shoEnergyLevelJ(int n, double omegaRadS) { return Constants::hbar * omegaRadS * ((double)n + 0.5); }
double deBroglieWavelengthM(double momentumKgMs) { return Constants::hPlanck / std::max(std::fabs(momentumKgMs), 1e-99); }
double uncertaintyMinProduct() { return 0.5 * Constants::hbar; }
double fermiDirac(double energyJ, double muJ, double tempK) {
    double x = (energyJ - muJ) / std::max(Constants::kB * tempK, 1e-30);
    if (x > 700.0) return 0.0;
    return 1.0 / (std::exp(x) + 1.0);
}
double boseEinstein(double energyJ, double muJ, double tempK) {
    double x = (energyJ - muJ) / std::max(Constants::kB * tempK, 1e-30);
    if (x > 700.0) return 0.0;
    double d = std::expm1(x);
    return d > 0.0 ? 1.0 / d : 0.0;
}
double maxwellBoltzmannSpeedPdf(double speed, double massKg, double tempK) {
    if (speed < 0.0) return 0.0;
    double a = massKg / (2.0 * Constants::pi * Constants::kB * std::max(tempK, 1e-9));
    return 4.0 * Constants::pi * std::pow(a, 1.5) * speed * speed * std::exp(-a * speed * speed);
}
double mostProbableSpeed(double massKg, double tempK) { return std::sqrt(2.0 * Constants::kB * tempK / std::max(massKg, 1e-35)); }
double dominantSpeed(double massKg, double tempK) { return mostProbableSpeed(massKg, tempK); }
double wkbTunnelingProbability(double energyJ, double barrierJ, double widthM, double massKg) {
    if (energyJ >= barrierJ) return 1.0;
    double kappa = std::sqrt(2.0 * std::max(massKg, 1e-35) * (barrierJ - energyJ)) / Constants::hbar;
    double T = std::exp(-2.0 * kappa * std::max(widthM, 0.0));
    return std::max(0.0, std::min(1.0, T));
}
double fineStructureSplittingJ(int Z, int n) {
    double e0 = std::fabs(hydrogenEnergyLevelJ(n, Z));
    return e0 * Constants::alphaFS * Constants::alphaFS / (double)std::max(n, 1);
}

// ---------------- Thermo / chemistry / transport ----------------
double idealGasPressure(double moles, double tempK, double volumeM3) {
    return moles * Constants::kB * Constants::NA * tempK / std::max(volumeM3, 1e-30);
}
double idealGasEntropySackurTetrodeJPerMol(double massKg, double tempK, double numberDensity) {
    double m = std::max(massKg, 1e-35), T = std::max(tempK, 1e-9), n = std::max(numberDensity, 1e-30);
    double thermal = 2.0 * Constants::pi * m * Constants::kB * T / (Constants::hPlanck * Constants::hPlanck);
    double S = Constants::kB * (2.5 + std::log(std::pow(thermal, 1.5) / n));
    return S * Constants::NA;
}
double carnotEfficiency(double Th, double Tc) { return Th > 0.0 ? std::max(0.0, 1.0 - Tc / Th) : 0.0; }
double arrheniusRate(double prefactor, double activationJ, double tempK) {
    return prefactor * std::exp(-activationJ / (Constants::kB * std::max(tempK, 1e-9)));
}
double stokesEinsteinDiffusion(double tempK, double viscosityPas, double radiusM) {
    return Constants::kB * tempK / (6.0 * Constants::pi * std::max(viscosityPas, 1e-30) * std::max(radiusM, 1e-12));
}
double capillaryLengthM(double surfaceTension, double density, double g) {
    return std::sqrt(std::max(surfaceTension, 0.0) / std::max(density * std::fabs(g), 1e-30));
}
double reynoldsNumber(double density, double speed, double lengthM, double viscosityPas) {
    return density * std::fabs(speed) * lengthM / std::max(viscosityPas, 1e-30);
}
double stokesDragForce(double radiusM, double viscosityPas, double speed) {
    return 6.0 * Constants::pi * viscosityPas * radiusM * speed;
}
double thermalConductivityFromWiedemannFranz(double electricalSigma, double tempK) {
    const double L = 2.443e-8; // W Ohm / K^2
    return L * electricalSigma * tempK;
}
double chemicalPotentialIdealGas(double mu0J, double tempK, double pressure, double p0) {
    return mu0J + Constants::kB * tempK * std::log(std::max(pressure, 1e-30) / std::max(p0, 1e-30));
}

// ---------------- Electromagnetism ----------------
Vec3 lorentzForceLaw(double q, const Vec3& E, const Vec3& v, const Vec3& B) {
    return { q * (E.x + v.y * B.z - v.z * B.y),
             q * (E.y + v.z * B.x - v.x * B.z),
             q * (E.z + v.x * B.y - v.y * B.x) };
}
double poyntingMagnitude(const Vec3& E, const Vec3& B) {
    double cx = E.y * B.z - E.z * B.y, cy = E.z * B.x - E.x * B.z, cz = E.x * B.y - E.y * B.x;
    return std::sqrt(cx * cx + cy * cy + cz * cz) / Constants::mu0;
}
double larmorRadiationPowerW(double q, double accelM2s) {
    double k = q * q * accelM2s * accelM2s / (6.0 * Constants::pi * Constants::eps0 * std::pow(Constants::c, 3.0));
    return k;
}
double dipoleRadiationPowerW(double dipoleMomentCm, double omegaRadS) {
    double p = dipoleMomentCm;
    return p * p * std::pow(omegaRadS, 4.0) / (12.0 * Constants::pi * Constants::eps0 * std::pow(Constants::c, 3.0));
}
double radiationPressurePa(const Vec3& E, const Vec3& B) { return poyntingMagnitude(E, B) / Constants::c; }
double cyclotronFrequencyRadS(double q, double B, double massKg) {
    return std::fabs(q) * std::fabs(B) / std::max(massKg, 1e-35);
}
double plasmaFrequencyRadS(double electronDensityM3) {
    return std::sqrt(std::max(electronDensityM3, 0.0) * Constants::eCharge * Constants::eCharge / (Constants::eps0 * Constants::me));
}
double dielectricVacuumWaveSpeed() { return 1.0 / std::sqrt(Constants::eps0 * Constants::mu0); }

// ---------------- Orbit / astro / cosmology ----------------
double keplerOrbitalPeriodS(double centralMassKg, double semiMajorAxisM) {
    double a = std::max(semiMajorAxisM, 1e-9);
    return 2.0 * Constants::pi * std::sqrt(a * a * a / std::max(Constants::G * centralMassKg, 1e-30));
}
double visVivaSpeed(double centralMassKg, double r, double a) {
    double mu = Constants::G * centralMassKg;
    return std::sqrt(std::max(0.0, mu * (2.0 / std::max(r, 1e-9) - 1.0 / std::max(a, 1e-9))));
}
double escapeVelocity(double centralMassKg, double r) {
    return std::sqrt(2.0 * Constants::G * centralMassKg / std::max(r, 1e-9));
}
double keplerOrbitRadius(double a, double e, double trueAnomaly) {
    double denom = 1.0 + e * std::cos(trueAnomaly);
    return denom > 1e-9 ? a * (1.0 - e * e) / denom : std::numeric_limits<double>::infinity();
}
double hohmannDeltaV(double mu, double r1, double r2) {
    double at = 0.5 * (r1 + r2);
    double v1 = std::sqrt(mu / r1), vt1 = std::sqrt(std::max(0.0, mu * (2.0 / r1 - 1.0 / at)));
    double v2 = std::sqrt(mu / r2), vt2 = std::sqrt(std::max(0.0, mu * (2.0 / r2 - 1.0 / at)));
    return std::fabs(vt1 - v1) + std::fabs(v2 - vt2);
}
double tidalAcceleration(double massKg, double distanceM, double extentM) {
    double a = gravitationalAcceleration(massKg, distanceM);
    return 2.0 * a * extentM / std::max(distanceM, 1e-9);
}
double rocheLimitFluidM(double primaryMass, double secondaryDensity) {
    return 2.44 * std::cbrt(3.0 * primaryMass / (4.0 * Constants::pi * std::max(secondaryDensity, 1e-9)));
}
double jeansMassKg(double tempK, double numberDensity, double meanMolecularMassKg) {
    double cs2 = Constants::kB * tempK / std::max(meanMolecularMassKg, 1e-30);
    double rho = std::max(numberDensity * meanMolecularMassKg, 1e-30);
    double lambdaJ = std::sqrt(Constants::pi * cs2 / (Constants::G * rho));
    return Constants::pi / 6.0 * rho * lambdaJ * lambdaJ * lambdaJ;
}
double hubbleParameterS(double H0kmSmpc) {
    const double mpc = 3.0856775814913673e22;
    return (H0kmSmpc * 1000.0) / mpc;
}
double hubbleLawVelocity(double distanceM, double H0kmSmpc) { return hubbleParameterS(H0kmSmpc) * distanceM; }
double friedmannH2(double a, double densityKgM3, double curvatureK, double lambdaSi) {
    double aa = std::max(a, 1e-9);
    return 8.0 * Constants::pi * Constants::G * densityKgM3 / 3.0 - curvatureK * Constants::c * Constants::c / (aa * aa)
         + lambdaSi * Constants::c * Constants::c / 3.0;
}
double cmbTemperatureRedshift(double z) { return 2.72548 * (1.0 + z); }
double hawkingTemperatureK(double massKg) {
    return Constants::hbar * std::pow(Constants::c, 3.0) /
           (8.0 * Constants::pi * Constants::G * std::max(massKg, 1e-35) * Constants::kB);
}
double blackHoleEvaporationTimeS(double massKg) {
    double M = std::max(massKg, 0.0);
    return 5120.0 * Constants::pi * Constants::G * Constants::G * M * M * M /
           (Constants::hbar * std::pow(Constants::c, 4.0));
}
double schwarzschildEntropyJK(double massKg) {
    double M = std::max(massKg, 0.0);
    return 4.0 * Constants::pi * Constants::kB * Constants::G * M * M / (Constants::hbar * Constants::c);
}

// ---------------- Standard Model effective table ----------------
static const ParticleRec SM[] = {
    {"up",      "u",  2.2e6,      2.0/3.0, 0.5, Stat::Fermion, (uint8_t)(ForceCoupling::Strong|ForceCoupling::EM|ForceCoupling::Weak|ForceCoupling::Gravity), 1},
    {"down",    "d",  4.7e6,     -1.0/3.0, 0.5, Stat::Fermion, (uint8_t)(ForceCoupling::Strong|ForceCoupling::EM|ForceCoupling::Weak|ForceCoupling::Gravity), 1},
    {"charm",   "c",  1.275e9,    2.0/3.0, 0.5, Stat::Fermion, (uint8_t)(ForceCoupling::Strong|ForceCoupling::EM|ForceCoupling::Weak|ForceCoupling::Gravity), 2},
    {"strange", "s",  93.5e6,    -1.0/3.0, 0.5, Stat::Fermion, (uint8_t)(ForceCoupling::Strong|ForceCoupling::EM|ForceCoupling::Weak|ForceCoupling::Gravity), 2},
    {"top",     "t",  172.76e9,   2.0/3.0, 0.5, Stat::Fermion, (uint8_t)(ForceCoupling::Strong|ForceCoupling::EM|ForceCoupling::Weak|ForceCoupling::Gravity), 3},
    {"bottom",  "b",  4.18e9,    -1.0/3.0, 0.5, Stat::Fermion, (uint8_t)(ForceCoupling::Strong|ForceCoupling::EM|ForceCoupling::Weak|ForceCoupling::Gravity), 3},
    {"electron","e",  0.51099895e6, -1.0, 0.5, Stat::Fermion, (uint8_t)(ForceCoupling::EM|ForceCoupling::Weak|ForceCoupling::Gravity), 1},
    {"muon",    "μ",  105.658e6,  -1.0, 0.5, Stat::Fermion, (uint8_t)(ForceCoupling::EM|ForceCoupling::Weak|ForceCoupling::Gravity), 2},
    {"tau",     "τ",  1.77686e9,  -1.0, 0.5, Stat::Fermion, (uint8_t)(ForceCoupling::EM|ForceCoupling::Weak|ForceCoupling::Gravity), 3},
    {"nu_e",    "νe", 0.0,         0.0, 0.5, Stat::Fermion, (uint8_t)(ForceCoupling::Weak|ForceCoupling::Gravity), 1},
    {"nu_mu",   "νμ", 0.0,         0.0, 0.5, Stat::Fermion, (uint8_t)(ForceCoupling::Weak|ForceCoupling::Gravity), 2},
    {"nu_tau",  "ντ", 0.0,         0.0, 0.5, Stat::Fermion, (uint8_t)(ForceCoupling::Weak|ForceCoupling::Gravity), 3},
    {"photon",  "γ",  0.0,         0.0, 1.0, Stat::Boson,   (uint8_t)(ForceCoupling::EM|ForceCoupling::Gravity), 0},
    {"gluon",   "g",  0.0,         0.0, 1.0, Stat::Boson,   (uint8_t)(ForceCoupling::Strong|ForceCoupling::Gravity), 0},
    {"W+",      "W+", 80.377e9,    1.0, 1.0, Stat::Boson,   (uint8_t)(ForceCoupling::EM|ForceCoupling::Weak|ForceCoupling::Gravity), 0},
    {"W-",      "W-", 80.377e9,   -1.0, 1.0, Stat::Boson,   (uint8_t)(ForceCoupling::EM|ForceCoupling::Weak|ForceCoupling::Gravity), 0},
    {"Z",       "Z",  91.1876e9,   0.0, 1.0, Stat::Boson,   (uint8_t)(ForceCoupling::Weak|ForceCoupling::Gravity), 0},
    {"Higgs",   "H",  125.10e9,    0.0, 0.0, Stat::Boson,   (uint8_t)(ForceCoupling::Weak|ForceCoupling::Gravity), 0},
};
const ParticleRec* standardModelTable(int& count) { count = (int)(sizeof(SM)/sizeof(SM[0])); return SM; }

static const NuclideRec NUCLIDES[] = {
    {"n", 0, 1, 1.0086649159}, {"H-1", 1, 1, 1.0078250322}, {"D", 1, 2, 2.0141017781},
    {"T", 1, 3, 3.0160492813}, {"He-3", 2, 3, 3.0160293226}, {"He-4", 2, 4, 4.0026032541},
    {"Li-6", 3, 6, 6.0151228874}, {"Li-7", 3, 7, 7.0160034366}, {"C-12", 6, 12, 12.0},
    {"O-16", 8, 16, 15.9949146196}, {"Fe-56", 26, 56, 55.9349363},
    {"Kr-92", 36, 92, 91.9261562}, {"Ba-141", 56, 141, 140.9144110},
    {"U-235", 92, 235, 235.0439299}, {"U-238", 92, 238, 238.0507882},
};
const NuclideRec* keyNuclides(int& count) { count = (int)(sizeof(NUCLIDES)/sizeof(NUCLIDES[0])); return NUCLIDES; }
double nuclideMassKg(int Z, int A, bool* found) {
    for(const auto& n : NUCLIDES) if(n.Z == Z && n.A == A) {
        if(found) *found = true;
        return n.atomicMassU * Constants::uMass;
    }
    if(found) *found = false;
    return 0.0;
}
double nuclearReactionQJ(const std::vector<std::pair<int,int>>& reactantsA,
                         const std::vector<std::pair<int,int>>& productsA) {
    double mr = 0.0, mp = 0.0;
    bool ok = true;
    for(auto& r : reactantsA) { bool f=false; double m=nuclideMassKg(r.first,r.second,&f); if(!f) ok=false; mr += m; }
    for(auto& r : productsA) { bool f=false; double m=nuclideMassKg(r.first,r.second,&f); if(!f) ok=false; mp += m; }
    if(!ok) return 0.0;
    return (mr - mp) * Constants::c * Constants::c;
}
double fusionDTEnergyJ() {
    return nuclearReactionQJ({{1,2},{1,3}}, {{2,4},{0,1}});
}
double fissionU235EnergyJ() {
    // thermal-neutron induced: U-235 + n -> Ba-141 + Kr-92 + 3n
    return nuclearReactionQJ({{92,235},{0,1}}, {{56,141},{36,92},{0,1},{0,1},{0,1}});
}

FundamentalCouplings fundamentalCouplings() {
    FundamentalCouplings c;
    c.alphaEM = Constants::alphaFS;
    c.alphaStrong = 0.1180; // effective alpha_s(M_Z)
    c.alphaWeak = 0.0338;   // effective electroweak coupling at M_Z
    c.gNewtonDimlessAtProtonScale = Constants::G * Constants::mp * Constants::mp / (Constants::hbar * Constants::c);
    return c;
}

} // namespace tl::phys

namespace tl::phys {
void relParticlePush(double pos[3], double vel[3], double chargeC, double massKg,
                     const Vec3& E, const Vec3& B, double dt) {
    if(dt <= 0.0 || massKg <= 1e-35) return;
    double v2 = vel[0]*vel[0] + vel[1]*vel[1] + vel[2]*vel[2];
    double beta2 = std::min(v2 / (Constants::c * Constants::c), 0.999999999999);
    double gamma = 1.0 / std::sqrt(1.0 - beta2);
    double u[3] = { gamma*vel[0], gamma*vel[1], gamma*vel[2] };
    double qdtm = chargeC * dt / (2.0 * massKg);
    // half electric kick
    for(int c=0;c<3;c++) u[c] += qdtm * (c==0?E.x:(c==1?E.y:E.z));
    // rotation in B (exact Rodrigues; gamma from u)
    double u2 = u[0]*u[0] + u[1]*u[1] + u[2]*u[2];
    double g2 = std::sqrt(1.0 + u2 / (Constants::c * Constants::c));
    Vec3 w = { -B.x * (chargeC * dt / (g2 * massKg)), -B.y * (chargeC * dt / (g2 * massKg)), -B.z * (chargeC * dt / (g2 * massKg)) };
    double th = std::sqrt(w.x*w.x + w.y*w.y + w.z*w.z);
    if(th > 1e-15) {
        double ax = w.x/th, ay = w.y/th, az = w.z/th;
        double ct = std::cos(th), st = std::sin(th);
        double axu = ax*u[0] + ay*u[1] + az*u[2];
        double cx = ay*u[2] - az*u[1], cy = az*u[0] - ax*u[2], cz = ax*u[1] - ay*u[0];
        double un[3];
        un[0] = u[0]*ct + cx*st + ax*axu*(1.0 - ct);
        un[1] = u[1]*ct + cy*st + ay*axu*(1.0 - ct);
        un[2] = u[2]*ct + cz*st + az*axu*(1.0 - ct);
        u[0]=un[0]; u[1]=un[1]; u[2]=un[2];
    }
    // second half electric kick
    for(int c=0;c<3;c++) u[c] += qdtm * (c==0?E.x:(c==1?E.y:E.z));
    double u2f = u[0]*u[0] + u[1]*u[1] + u[2]*u[2];
    double gf = std::sqrt(1.0 + u2f / (Constants::c * Constants::c));
    for(int c=0;c<3;c++) { vel[c] = u[c] / gf; pos[c] += vel[c] * dt; }
}
double twoBodyDecayMomentumKgMs(double parentMassKg, double m1Kg, double m2Kg) {
    if(parentMassKg <= 0.0) return 0.0;
    double M2 = parentMassKg * parentMassKg;
    double a = M2 - (m1Kg + m2Kg)*(m1Kg + m2Kg);
    double b = M2 - (m1Kg - m2Kg)*(m1Kg - m2Kg);
    if(a <= 0.0 || b <= 0.0) return 0.0;
    return std::sqrt(a * b) / (2.0 * parentMassKg) * Constants::c; // kg m/s
}
double relativisticBetaFromMomentum(double momentumKgMs, double massKg) {
    double p = momentumKgMs;
    double mc = massKg * Constants::c;
    return p / std::sqrt(p*p + mc*mc);
}

} // namespace tl::phys
