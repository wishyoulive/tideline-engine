#pragma once
// Advanced universal physics kernels: special/general relativity, quantum/statistical,
// thermodynamics, electromagnetism, particle/nuclear reactions, orbital mechanics, cosmology,
// and Planck-scale constants. Effective models where physics is unsolved; see docs/UNIVERSAL_PHYSICS.md.
#include "physics/universal.h"

namespace tl::phys {

// ---------------- Relativity (SR + Schwarzschild effective GR) ----------------
struct Vec4 { double t, x, y, z; }; // t = ct (metres), spatial metres
double lorentzGamma(double beta);
Vec4 lorentzBoostX(const Vec4& v, double beta); // boost along +x
double invariantInterval2(const Vec4& v);        // ct² - x² - y² - z²
double properTimeRate(double beta);              // dτ/dt = sqrt(1-beta²)
double relDopplerFactor(double beta, double cosThetaView); // moving source observed freq/emitted
double relativisticEnergyJ(double massKg, double momentumKgMs);
double relativisticMomentumKgMs(double massKg, double beta);
double schwarzschildRadiusM(double massKg);
double gravTimeDilationFactor(double r, double massKg); // sqrt(1 - rs/r)
double grLightDeflectionRad(double M, double impactParamM); // weak-field 4GM/(bc²)
double schwarzschildIscoR(double M);
double schwarzschildPhotonSphereR(double M);
double grCircularOrbitOmega(double M, double r); // coordinate angular frequency sqrt(GM/r^3)
double grCircularOrbitEnergyPerMass(double M, double r); // specific energy E/mc²
// Geodesic radial equation in Schwarzschild using proper time; state (r, pr=dr/dτ, phi, L).
struct GeodesicState { double r, pr, phi, L; };
GeodesicState grOrbitAccel(const GeodesicState& s, double M); // returns derivatives (dr/dτ, dpr/dτ, dphi/dτ, dL/dτ)
GeodesicState grOrbitStepRK4(const GeodesicState& s, double M, double dTau);

// ---------------- Quantum / atomic / statistical ----------------
double planckLengthM(), planckTimeS(), planckMassKg(), planckTemperatureK(), planckEnergyJ();
double blackbodyRadianceWm2SrNm(double wavelengthM, double tempK); // Planck spectral radiance
double blackbodyExitanceWm2(double tempK);                          // Stefan-Boltzmann
double wienPeakWavelengthM(double tempK);
double hydrogenEnergyLevelJ(int n, int Z = 1);
double hydrogenTransitionWavelengthM(int nHigh, int nLow, int Z = 1);
double particleInBoxEnergyJ(int n, double lengthM, double massKg);
double shoEnergyLevelJ(int n, double omegaRadS);
double deBroglieWavelengthM(double momentumKgMs);
double uncertaintyMinProduct(); // hbar/2
double fermiDirac(double energyJ, double muJ, double tempK);
double boseEinstein(double energyJ, double muJ, double tempK);
double maxwellBoltzmannSpeedPdf(double speed, double massKg, double tempK);
double mostProbableSpeed(double massKg, double tempK);
double dominantSpeed(double massKg, double tempK);
double wkbTunnelingProbability(double energyJ, double barrierJ, double widthM, double massKg);
double fineStructureSplittingJ(int Z, int n); // leading fine-structure scale (effective)

// ---------------- Thermodynamics / chemistry / transport ----------------
double idealGasPressure(double moles, double tempK, double volumeM3);
double idealGasEntropySackurTetrodeJPerMol(double massKg, double tempK, double numberDensity); // per molecule * NA? returns J/mol/K
double carnotEfficiency(double Th, double Tc);
double arrheniusRate(double prefactor, double activationJ, double tempK);
double stokesEinsteinDiffusion(double tempK, double viscosityPas, double radiusM);
double capillaryLengthM(double surfaceTension, double density, double g);
double reynoldsNumber(double density, double speed, double lengthM, double viscosityPas);
double stokesDragForce(double radiusM, double viscosityPas, double speed);
double thermalConductivityFromWiedemannFranz(double electricalSigma, double tempK);
double chemicalPotentialIdealGas(double mu0J, double tempK, double pressure, double p0 = 101325.0);

// ---------------- Electromagnetism ----------------
struct Vec3 { double x, y, z; };
Vec3 lorentzForceLaw(double q, const Vec3& E, const Vec3& v, const Vec3& B);
double poyntingMagnitude(const Vec3& E, const Vec3& B);
double larmorRadiationPowerW(double q, double accelM2s);
double dipoleRadiationPowerW(double dipoleMomentCm, double omegaRadS);
double radiationPressurePa(const Vec3& E, const Vec3& B);
double cyclotronFrequencyRadS(double q, double B, double massKg);
double plasmaFrequencyRadS(double electronDensityM3);
double dielectricVacuumWaveSpeed();

// ---------------- Orbit / astrophysics / cosmology ----------------
double keplerOrbitalPeriodS(double centralMassKg, double semiMajorAxisM);
double visVivaSpeed(double centralMassKg, double r, double a);
double escapeVelocity(double centralMassKg, double r);
double keplerOrbitRadius(double a, double e, double trueAnomaly);
double hohmannDeltaV(double mu, double r1, double r2);
double tidalAcceleration(double massKg, double distanceM, double extentM); // differential gravity
double rocheLimitFluidM(double primaryMass, double secondaryDensity);
double jeansMassKg(double tempK, double numberDensity, double meanMolecularMassKg);
double hubbleParameterS(double H0kmSmpc);
double hubbleLawVelocity(double distanceM, double H0kmSmpc);
double friedmannH2(double scaleFactor, double densityKgM3, double curvatureK, double lambdaSi);
double cmbTemperatureRedshift(double z);
double blackHoleEvaporationTimeS(double massKg); // Hawking effective
double hawkingTemperatureK(double massKg);
double schwarzschildEntropyJK(double massKg);

// ---------------- Particles / nuclear reactions (Standard Model effective table) ----------------
enum class Stat : uint8_t { Fermion, Boson };
enum ForceCoupling : uint8_t { Gravity=1, Weak=2, EM=4, Strong=8 };
struct ParticleRec {
    const char* name;
    const char* symbol;
    double massEv;
    double chargeE;
    double spin;
    Stat stat;
    uint8_t couples; // bitmask ForceCoupling
    int generation;  // 1..3 for fermions, 0 gauge/Higgs
};
const ParticleRec* standardModelTable(int& count);

struct NuclideRec { const char* name; int Z; int A; double atomicMassU; };
const NuclideRec* keyNuclides(int& count);
double nuclideMassKg(int Z, int A, bool* found = nullptr);
double nuclearReactionQJ(const std::vector<std::pair<int,int>>& reactantsA,
                         const std::vector<std::pair<int,int>>& productsA);
// Convenience known reactions (J): D+T->He4+n, U235+n->Ba141+Kr92+3n
double fusionDTEnergyJ();
double fissionU235EnergyJ();

// ---------------- Fundamental / Planck scale accounting ----------------
struct FundamentalCouplings {
    double alphaEM;      // fine structure
    double alphaStrong;  // effective at ~MZ scale
    double alphaWeak;    // effective at ~MZ scale
    double gNewtonDimlessAtProtonScale; // G mp²/(hbar c)
};
FundamentalCouplings fundamentalCouplings();

// ---------------- Charged-particle / relativistic dynamics ----------------
// Relativistic Boris-style push (u = gamma*v): half E kick, exact rotation in B, half E kick.
void relParticlePush(double pos[3], double vel[3], double chargeC, double massKg,
                     const Vec3& E, const Vec3& B, double dt);
double twoBodyDecayMomentumKgMs(double parentMassKg, double m1Kg, double m2Kg);
double relativisticBetaFromMomentum(double momentumKgMs, double massKg);

} // namespace tl::phys
