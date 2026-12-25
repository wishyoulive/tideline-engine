#pragma once
// Tideline Engine — engine-owned physical acoustics layer (physics only; no renderer, geo,
// audio or platform headers). SI units unless noted.
//
// Conventions
//   * linear acoustics: pressure perturbation p [Pa], particle velocity v [m/s],
//     density rho [kg/m^3], sound speed c [m/s], acoustic impedance Z = rho*c [Rayl].
//   * harmonic time dependence exp(-i*omega*t). Plane-wave attenuation exp(i*(k*x - omega*t))
//     with Im(k) > 0 in the direction of propagation, alpha = Im(k) [Np/m].
//   * bulk modulus K = rho*c^2 [Pa]; nonlinearity parameter B/A, beta = 1 + B/(2A).
//
// References (formulas and data)
//   * Kinsler, Frey, Coppens & Sanders, Fundamentals of Acoustics, 4th ed. (Wiley, 2000):
//     Stokes-Kirchhoff thermoviscous absorption eq. (10-5); fluid-fluid reflection/transmission;
//     impedance tables; Doppler relations.
//   * ISO 9613-1:2013, "Acoustics — Attenuation of sound during propagation outdoors — Part 1:
//     Calculation of the absorption of sound by the atmosphere" (exact band formula used below).
//   * Mackenzie, K.V. (1981), "Nine-term equation for sound speed in the oceans",
//     J. Acoust. Soc. Am. 70(3), 807–812.
//   * Millero & Poisson (1981), Deep-Sea Res. 28A, 625–629 / UNESCO Tech. Paper Mar. Sci. 44
//     (1983) EOS-80 seawater density and secant bulk modulus.
//   * Leighton, T.G., The Acoustic Bubble (Academic Press, 1994): Minnaert resonance with
//     surface tension, bubble damping (viscous/thermal/radiation).
//   * Commander & Prosperetti (1989), J. Acoust. Soc. Am. 85(2), 732–746: linear effective
//     wavenumber of a dilute bubbly liquid (used as the standard closure for bubbly water).
//   * Roden & Gedney (2000), Geophysics 65(5), 1576–1586; Komatitsch & Martin (2007),
//     Geophysics 72(5), SM155–SM167: CPML recursive-convolution coefficients.
//   * Virieux (1986), Geophysics 51(4), 889–901: staggered velocity-pressure finite differences.
//   * Blackstock, Hamilton & Pierce, Nonlinear Acoustics (Acoust. Soc. Am., 1998): Westervelt/
//     Burgers nonlinearity, second-harmonic growth, shock distance x_s = rho c^3/(beta omega p_a).
//   * Vogel / Andrade viscosity and Sutherland's formula for air; CRC Handbook data.

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace tl::phys {

constexpr double kAcousticPi = 3.14159265358979323846;

// ---------------------------------------------------------------------------------------------
// Small 3-vector (named to avoid clashing with other physics modules' Vec3 types).
// ---------------------------------------------------------------------------------------------
struct AcousticVec3 {
    double x = 0.0, y = 0.0, z = 0.0;
    AcousticVec3() = default;
    AcousticVec3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}
    AcousticVec3 operator+(const AcousticVec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    AcousticVec3 operator-(const AcousticVec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    AcousticVec3 operator*(double s) const { return {x * s, y * s, z * s}; }
    AcousticVec3 operator/(double s) const { return {x / s, y / s, z / s}; }
    AcousticVec3& operator+=(const AcousticVec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    double dot(const AcousticVec3& o) const { return x * o.x + y * o.y + z * o.z; }
    AcousticVec3 cross(const AcousticVec3& o) const {
        return {y * o.z - z * o.y, z * o.x - x * o.z, x * o.y - y * o.x};
    }
    double norm2() const { return x * x + y * y + z * z; }
    double norm() const { return std::sqrt(norm2()); }
    AcousticVec3 normalized() const {
        double n = norm();
        return n > 0.0 ? (*this) / n : AcousticVec3{};
    }
};

// ---------------------------------------------------------------------------------------------
// Homogeneous fluid medium properties and presets.
// ---------------------------------------------------------------------------------------------
struct AcousticMedium {
    double densityKgM3 = 1.2041;            // rho0
    double soundSpeedMps = 343.21;          // small-signal (lossless) sound speed c
    double shearViscosityPaS = 1.825e-5;    // dynamic viscosity mu
    double bulkViscosityPaS = 0.0;          // volume/bulk viscosity zeta
    double thermalConductivityWmK = 0.02569;// kappa
    double cpJkgK = 1005.0;                 // isobaric specific heat
    double cvJkgK = 718.0;                  // isochoric specific heat
    double nonlinearityBA = 0.4;            // B/A (0.4 dry air, ~5.0 water)
    double tempK = 293.15;
    double pressurePa = 101325.0;
    double gamma() const { return cvJkgK > 0.0 ? cpJkgK / cvJkgK : 1.4; }
    double impedanceRayl() const { return densityKgM3 * soundSpeedMps; }
    double bulkModulusPa() const { return densityKgM3 * soundSpeedMps * soundSpeedMps; }
};

// Humid-air ideal-gas mixture (molar mass corrected for water-vapour mole fraction).
double acousticAirDensityKgM3(double tempK, double relHumidityPct, double pressurePa);
double acousticAirSoundSpeedMps(double tempK, double relHumidityPct, double pressurePa);
// Buck (1981) saturation vapour pressure over liquid water [Pa] (accurate ~0.05% for -30..50 C).
double saturationVaporPressureAirPa(double tempK);
// Dynamic viscosity of dry air [Pa s] (Sutherland's law, 1.716e-5 at 273.15 K, S=110.4 K).
double airDynamicViscosityPaS(double tempK);
// Thermal conductivity of air [W/(m K)] (linear fit to NIST/CRC data 250-350 K, 0.0223 at 250 K).
double airThermalConductivityWmK(double tempK);

AcousticMedium acousticMediumAir(double tempC = 20.0, double relHumidityPct = 50.0,
                                 double pressurePa = 101325.0);
// Pure water (salinity = 0) or seawater: Mackenzie sound speed, UNESCO EOS-80 density,
// Vogel viscosity (with seawater relative-viscosity correction, Sharqawy et al. 2010).
AcousticMedium acousticMediumWater(double tempC = 20.0, double salinityPsu = 0.0,
                                   double depthM = 0.0);
double waterDynamicViscosityPaS(double tempC);
double seawaterDepthToPressurePa(double depthM);

// Tabulated engineering materials (longitudinal wave speed; fluids are longitudinal only).
// Values: Kinsler et al. 4th ed. Appendix tables, CRC Handbook of Chemistry and Physics,
// and standard ultrasonic NDT reference tables.
enum class AcousticMaterialId : int {
    Air20C = 0,
    FreshWater20C,
    Seawater20C35PSU,
    SteelMild,
    Aluminum6061,
    SodaLimeGlass,
    Concrete,
    OakWood,
    Ice,
    SoftRubber
};
struct AcousticMaterial {
    AcousticMaterialId id = AcousticMaterialId::Air20C;
    const char* name = "";
    double densityKgM3 = 0.0;
    double longitudinalSpeedMps = 0.0;
    double shearSpeedMps = 0.0; // 0 for fluids
    double impedanceRayl() const { return densityKgM3 * longitudinalSpeedMps; }
    double shearImpedanceRayl() const { return densityKgM3 * shearSpeedMps; }
};
AcousticMaterial acousticMaterial(AcousticMaterialId id);
int acousticMaterialCount();

// ---------------------------------------------------------------------------------------------
// Impedance, reflection and transmission at planar interfaces (exact, lossless).
// ---------------------------------------------------------------------------------------------
double acousticImpedanceRayl(double densityKgM3, double soundSpeedMps);

struct AcousticInterfaceResult {
    double incidentAngleRad = 0.0;
    double transmittedAngleRad = 0.0;
    double reflectionPressure = 0.0;    // R = p_reflected / p_incident
    double transmissionPressure = 0.0;  // T = p_transmitted / p_incident at the interface
    double reflectionIntensity = 0.0;   // reflected normal-intensity / incident normal-intensity
    double transmissionIntensity = 0.0; // transmitted normal-intensity / incident normal-intensity
    double criticalAngleRad = -1.0;     // >=0 when medium 2 is faster and TIR exists
    bool totalInternalReflection = false;
};
// Fluid-fluid interface. R = (Z2 cos th1 - Z1 cos th2)/(Z2 cos th1 + Z1 cos th2) with
// Snell sin(th1)/c1 = sin(th2)/c2. For a solid, pass its longitudinal impedance (normal
// incidence is exact; oblique mode conversion is outside this fluid-layer scope).
AcousticInterfaceResult acousticFluidInterface(double rho1, double c1, double rho2, double c2,
                                               double incidentAngleRad = 0.0);
double acousticReflectionPressureNormal(double z1, double z2);
double acousticTransmissionPressureNormal(double z1, double z2);
double acousticTransmissionIntensityNormal(double z1, double z2);

// ---------------------------------------------------------------------------------------------
// Thermoviscous (Stokes-Kirchhoff) absorption and dispersion.
// ---------------------------------------------------------------------------------------------
// A = (4/3) mu + zeta + kappa (1/cv - 1/cp)  [Pa s]  (Kirchhoff's thermoviscous coefficient).
double acousticThermoviscousCoefficientPaS(const AcousticMedium& m);
// alpha = omega^2 A / (2 rho c^3)  [Np/m], omega = 2*pi*f.
double stokesKirchhoffAlphaNpPerM(const AcousticMedium& m, double freqHz);
double stokesKirchhoffAlphaDbPerM(const AcousticMedium& m, double freqHz);
struct AcousticDispersion {
    double freqHz = 0.0;
    double omegaRadS = 0.0;
    double attenuationNpPerM = 0.0;
    double attenuationDbPerM = 0.0;
    double phaseSpeedMps = 0.0;
    double groupSpeedMps = 0.0;
    double wavelengthM = 0.0;
};
// Complex longitudinal wavenumber k = (omega/c) sqrt(1 + i omega A/(rho c^2)),
// first-order Kirchhoff thermoviscous linearisation (attenuation exact to O(A^2)).
AcousticDispersion acousticDispersion(const AcousticMedium& m, double freqHz);

// ---------------------------------------------------------------------------------------------
// ISO 9613-1 atmospheric absorption (temperature/humidity/pressure dependent, 50..10 kHz).
// ---------------------------------------------------------------------------------------------
struct Iso9613Absorption {
    double alphaDbPerM = 0.0;
    double alphaNpPerM = 0.0;
    double classicalDbPerM = 0.0;
    double oxygenDbPerM = 0.0;
    double nitrogenDbPerM = 0.0;
    double molarWaterPercent = 0.0;   // h, percent molar concentration of water vapour
    double relaxationOxyHz = 0.0;     // f_r,O
    double relaxationNitHz = 0.0;     // f_r,N
};
Iso9613Absorption iso9613Absorption(double freqHz, double tempK, double relHumidityPct,
                                    double pressurePa);
double iso9613AlphaDbPerM(double freqHz, double tempK, double relHumidityPct, double pressurePa);

// ---------------------------------------------------------------------------------------------
// Underwater acoustics: Mackenzie sound speed, UNESCO density, bubbles.
// ---------------------------------------------------------------------------------------------
// Mackenzie (1981) nine-term equation, T [degC] 0..30, S [PSU] 30..40, D [m] 0..8000.
double mackenzieSoundSpeedMps(double tempC, double salinityPsu, double depthM);
// EOS-80 (Millero & Poisson 1981) density [kg/m^3] at pressure P [Pa].
double unescoSeawaterDensityKgM3(double tempC, double salinityPsu, double pressurePa);

// Lognormal bubble number-density distribution: n(a) da = N/(a ln(sigma) sqrt(2 pi)) *
// exp(-(ln(a/median))^2 / (2 ln^2(sigma))) da  [bubbles / m^3 / m].
struct BubblePopulation {
    double numberDensityPerM3 = 0.0;    // N = integral n(a) da [1/m^3]
    double medianRadiusM = 1.0e-3;      // geometric median radius a_m [m]
    double geometricSigma = 1.4;        // dimensionless sigma > 1 (geometric std deviation)
    double ambientPressurePa = 101325.0;
    double surfaceTensionNpm = 0.0728;  // sigma, water-air 20 C
    double polytropicIndex = 1.4;       // kappa (adiabatic gas)
    double gasThermalDiffusivityM2S = 2.1e-5; // air at 20 C
    double gasDensityKgM3 = 1.204;
};

// Population moments M_k = integral a^k n(a) da (analytic for the lognormal closure).
struct BubbleMoments {
    double m0 = 0.0; // [1/m^3]   total number density
    double m1 = 0.0; // [1/m^2]   integral a n(a) da
    double m2 = 0.0; // [1/m]     integral a^2 n(a) da
    double m3 = 0.0; // [1]       integral a^3 n(a) da  (void fraction = 4 pi/3 m3)
    double m4 = 0.0; // [m]       integral a^4 n(a) da
    double voidFraction = 0.0;
    double meanRadiusM = 0.0;
    double rmsRadiusM = 0.0;
    double sauterMeanRadiusM = 0.0; // m3/m2
};
BubbleMoments bubblePopulationMoments(const BubblePopulation& pop);
// Reconstruct a lognormal population from moments: N = m0, median = m1^2/m2 * exp(ln^2 sigma)
// solved iteratively from m1 and m2 (moment matching).
BubblePopulation bubblePopulationFromMoments(double numberDensityPerM3, double m1, double m2,
                                             double ambientPressurePa = 101325.0);

// Minnaert resonance with surface tension (Leighton 1994 eq. 3.11 / 4.6):
// f0 = 1/(2 pi a) sqrt( (3 kappa (p0 + 2 sigma/a) - 2 sigma/a) / rho ).
double bubbleMinnaertResonanceHz(double radiusM, double ambientPressurePa, double densityKgM3,
                                 double polytropicIndex = 1.4,
                                 double surfaceTensionNpm = 0.0728);

struct BubblyMediumResult {
    double freqHz = 0.0;
    double phaseSpeedMps = 0.0;
    double attenuationNpPerM = 0.0;         // total Im(k_eff) (liquid thermoviscous + bubbles)
    double attenuationBubbleNpPerM = 0.0;   // bubble contribution only
    double attenuationThermoviscousNpPerM = 0.0;
    double realWavenumberPerM = 0.0;
    double imagWavenumberPerM = 0.0;
    double woodSoundSpeedMps = 0.0;        // low-frequency Wood limit from population moments
    double resonanceHzAtMedian = 0.0;
    double voidFraction = 0.0;
    double dampingRatioAtMedian = 0.0;      // delta = b/omega0 at median radius
};
// Commander & Prosperetti (1989) linear effective wavenumber for a dilute bubble population:
//   k_eff^2 = k_l^2 + 4 pi * integral a n(a) omega^2 / (w0(a)^2 - w^2 - 2 i b(a) w) da
// with viscous + thermal + radiation damping b(a) (standard closure). The integral is evaluated
// by deterministic composite Simpson quadrature in ln(a) (+/-5.5 ln sigma).
BubblyMediumResult bubblyMediumProperties(const BubblePopulation& pop, const AcousticMedium& liquid,
                                          double freqHz);

// Acoustic Doppler shift. Positive sourceVelTowardObserver = approaching, positive
// observerVelAwayFromSource = receding:
//   f_obs = f_emit * (c - v_observer_away) / (c - v_source_toward)
double acousticDopplerFrequency(double emittedFreqHz, double soundSpeedMps,
                                double sourceVelTowardObserverMps,
                                double observerVelAwayFromSourceMps);
// Vector form; n is the unit vector from source to observer at emission:
//   f_obs = f_emit * (c - v_obs . n) / (c - v_src . n)
double acousticDopplerFrequencyVec(double emittedFreqHz, double soundSpeedMps,
                                   const AcousticVec3& sourcePos, const AcousticVec3& sourceVel,
                                   const AcousticVec3& observerPos,
                                   const AcousticVec3& observerVel);

// Enthalpy-free intensity / energy helpers.
double acousticEnergyDensityJm3(double pressurePa, const AcousticVec3& velocityMps,
                                double densityKgM3, double soundSpeedMps);
AcousticVec3 acousticIntensityWm2(double pressurePa, const AcousticVec3& velocityMps);

// ---------------------------------------------------------------------------------------------
// 3D first-order velocity-pressure staggered-grid acoustic FDTD solver.
//
//   dv/dt + (v.grad)v = -(1/rho) grad p                    (momentum)
//   dp/dt + v.grad p  = -(rho c^2 + (1 + B/A) p) div v     (continuity + nonlinear EOS)
//   (both nonlinear terms active only when cfg.nonlinear = true)
//
// p lives at cell centres; vx, vy, vz live on staggered x/y/z faces (MAC/Yee layout).
// Variable density is arithmetic-averaged onto velocity faces (finite-volume face control
// volume straddling both cells); bulk modulus is cell-centred. On a grid-aligned planar
// interface this staggered scheme reproduces the exact normal-incidence impedance
// reflection/transmission coefficients. (Standard staggered-grid treatment, Virieux 1986.)
//
// Boundaries: CPML (convolutional PML, Roden & Gedney 2000) on all six faces, Rigid (v_n = 0),
// or Periodic. An axis whose extent is too small to hold two PML layers + interior is
// automatically treated without PML (so 1D test grids nx x 1 x 1 work with CPML on x).
//
// Thermoviscous loss in the time domain: standard-linear-solid (Zener) bulk-modulus
// relaxation with auxiliary viscous pressure s (Pa) at half time steps:
//   ds/dt = -(dK/tau) div v - s/tau,   dp/dt = -(K_r + dK) div v - s
// where A = (4/3)mu + zeta + kappa(1/cv - 1/cp) [Pa s]. The modulus defect is
//   dK = A (1 - exp(-dt/tau)) / (exp(-dt/tau) dt)
// so the discrete relaxation matches the Stokes-Kirchhoff low-frequency attenuation
// alpha = A omega^2/(2 rho c^3) exactly; for tau >> dt, dK -> A/tau. The s equation is
// integrated exponentially (unconditionally stable). With the default tau = dt the
// discrete attenuation at 100 kHz on a 24-pt/wavelength grid is 0.98 of the continuum
// Stokes-Kirchhoff value (measured in acoustics_test.cpp).
//
// Time scheme: leapfrog, p at integer steps, v at half steps. CFL stability limit for a
// cubic cell: c_max dt/dx <= 1/sqrt(3).
// ---------------------------------------------------------------------------------------------
enum class AcousticBoundary : uint8_t { CPML = 0, Rigid = 1, Periodic = 2 };

struct AcousticGridConfig {
    int nx = 32, ny = 32, nz = 32;
    double dx = 0.01;              // isotropic cell size [m]
    double dt = 0.0;               // 0 -> cfl * dx / cMax
    double cfl = 0.5;              // Courant number C = cMax * dt / dx (limit 1/sqrt(3))
    AcousticBoundary boundary = AcousticBoundary::CPML;
    int cpmlCells = 8;             // thickness of CPML layer in cells
    double cpmlR0 = 1e-6;          // theoretical normal-incidence reflection target
    int cpmlOrder = 3;             // polynomial grading order m
    double cpmlAlphaMax = -1.0;    // < 0 -> auto = pi*cMax/(12 dx) rad/s
    bool nonlinear = false;
};

struct AcousticDiagnostics {
    double timeS = 0.0;
    double dtS = 0.0;
    double courantNumber = 0.0;
    double stabilityLimitDtS = 0.0;
    bool stable = true;
    double kineticEnergyJ = 0.0;
    double potentialEnergyJ = 0.0;
    double totalEnergyJ = 0.0;
    double maxAbsPressurePa = 0.0;
    double rmsPressurePa = 0.0;
    double netPoyntingFluxXW = 0.0; // Poynting flux through the mid-x plane (positive +x)
};

// Cell-centred snapshot for a separate audio rendering layer (floats keep snapshots compact).
struct AcousticSnapshot {
    int nx = 0, ny = 0, nz = 0;
    double dx = 0.0;
    double timeS = 0.0;
    std::vector<float> pressurePa;   // [nx*ny*nz], cell centres
    std::vector<float> velocityX;    // [nx*ny*nz], cell-centred
    std::vector<float> velocityY;
    std::vector<float> velocityZ;
};

class AcousticSolver {
public:
    AcousticSolver() = default;

    // ---- setup -------------------------------------------------------------------------
    void configure(const AcousticGridConfig& cfg);
    // Uniform medium; triggers finalizeMedium() (face densities, CFL timestep, CPML profiles).
    void setUniformMedium(const AcousticMedium& m);
    // Per-cell medium assignment (e.g. layered interfaces). Call finalizeMedium() afterwards.
    void setCellMedium(int i, int j, int k, const AcousticMedium& m);
    void finalizeMedium();

    // Enable the Zener bulk-relaxation representation of Stokes-Kirchhoff thermoviscous loss.
    // relaxationTimeS < 0 -> tau = dt. The modulus defect is dK = A (1-exp(-dt/tau))/(exp(-dt/tau) dt),
    // which matches the discrete low-frequency Stokes-Kirchhoff attenuation exactly (dK -> A/tau
    // for tau >> dt).
    void enableThermoViscousLoss(bool enabled, double relaxationTimeS = -1.0);
    void setNonlinear(bool enabled);
    void resetFields();

    // ---- introspection -----------------------------------------------------------------
    const AcousticGridConfig& config() const { return cfg_; }
    int nx() const { return nx_; }
    int ny() const { return ny_; }
    int nz() const { return nz_; }
    double dx() const { return dx_; }
    double dt() const { return dt_; }
    double time() const { return time_; }
    double cMax() const { return cMax_; }
    double stabilityLimitDt() const;
    double courantNumber() const;
    bool isStable() const;
    bool thermoViscousEnabled() const { return thermoEnabled_; }
    bool nonlinearEnabled() const { return nonlinearEnabled_; }
    int cpmlCellsActive() const { return cpmlActive_; } // bitmask: 1=x, 2=y, 4=z PML active

    // ---- field access (raw layout for coupling / tests) ---------------------------------
    double pressureAt(int i, int j, int k) const;
    double vxAt(int i, int j, int k) const; // faces: i in [0,nx]
    double vyAt(int i, int j, int k) const; // faces: j in [0,ny]
    double vzAt(int i, int j, int k) const; // faces: k in [0,nz]
    void setPressureAt(int i, int j, int k, double pPa);
    void setVxAt(int i, int j, int k, double v);
    void setVyAt(int i, int j, int k, double v);
    void setVzAt(int i, int j, int k, double v);
    double densityAt(int i, int j, int k) const;
    double bulkModulusAt(int i, int j, int k) const;
    double soundSpeedAt(int i, int j, int k) const;
    const std::vector<double>& pressureField() const { return p_; }
    const std::vector<double>& vxField() const { return vx_; }
    const std::vector<double>& vyField() const { return vy_; }
    const std::vector<double>& vzField() const { return vz_; }

    // ---- stepping ----------------------------------------------------------------------
    void step();
    void step(int n);

    // Sources: call before step(); the injection uses the current dt.
    // Monopole: volume velocity Q [m^3/s] (e.g. pulsating sphere / loudspeaker volume flow).
    void addMonopoleSource(const AcousticVec3& posM, double volumeVelocityM3S);
    // Dipole / body force: point force F [N] (e.g. inertial dipole source).
    void addBodyForce(const AcousticVec3& posM, const AcousticVec3& forceN);
    // Add a pressure impulse directly to a single cell (for initial-condition style tests).
    void addPressureImpulseCell(int i, int j, int k, double deltaPa);

    // ---- probes and diagnostics --------------------------------------------------------
    double probePressure(const AcousticVec3& posM) const;
    AcousticVec3 probeVelocity(const AcousticVec3& posM) const;
    double totalEnergyJ() const;
    AcousticDiagnostics diagnostics() const;
    AcousticVec3 poyntingAtCell(int i, int j, int k) const;
    double poyntingFluxXW(int iFace) const; // net +x acoustic power across the plane x = iFace*dx
    double poyntingFluxYW(int jFace) const;
    double poyntingFluxZW(int kFace) const;
    AcousticSnapshot captureSnapshot() const;

private:
    // indices
    int idxP(int i, int j, int k) const { return (k * ny_ + j) * nx_ + i; }
    int idxVx(int i, int j, int k) const { return (k * ny_ + j) * (nx_ + 1) + i; }
    int idxVy(int i, int j, int k) const { return (k * (ny_ + 1) + j) * nx_ + i; }
    int idxVz(int i, int j, int k) const { return (k * ny_ + j) * nx_ + i; }
    int wrapCell(int i, int n) const;
    int wrapFaceX(int i) const;
    int wrapFaceY(int j) const;
    int wrapFaceZ(int k) const;

    // kernels
    void updateVelocities();
    void updatePressure();
    void applyNonlinearAdvectionVelocity();
    void buildCpmLProfiles();
    void buildRelaxationArrays();
    void computeFacesAndCfl();
    double vxCell(int i, int j, int k) const;
    double vyCell(int i, int j, int k) const;
    double vzCell(int i, int j, int k) const;

    AcousticGridConfig cfg_{};
    int nx_ = 0, ny_ = 0, nz_ = 0;
    double dx_ = 0.0, dt_ = 0.0, time_ = 0.0;
    double cMax_ = 0.0;
    bool nonlinearEnabled_ = false;
    bool thermoEnabled_ = false;
    double relaxTauSpec_ = -1.0;
    int cpmlActive_ = 0; // 0 none, 1 x, 2 x+y, 3 x+y+z (bitmask)
    double cpmlAlphaMax_ = 0.0;

    // fields
    std::vector<double> p_;             // [nx*ny*nz]
    std::vector<double> vx_, vy_, vz_;  // faces
    std::vector<double> mem_;           // relaxation auxiliary viscous pressure s [Pa]

    // CPML memory variables
    std::vector<double> psiPx_, psiPy_, psiPz_; // cell-centred (divergence memories)
    std::vector<double> psiVx_, psiVy_, psiVz_; // face-centred (gradient memories)

    // CPML coefficients (1D profiles)
    std::vector<double> aPx_, bPx_, kPx_, aVx_, bVx_, kVx_;
    std::vector<double> aPy_, bPy_, kPy_, aVy_, bVy_, kVy_;
    std::vector<double> aPz_, bPz_, kPz_, aVz_, bVz_, kVz_;

    // material (cell arrays) and derived face density
    std::vector<double> rho_;     // cell density
    std::vector<double> Kr_;      // cell relaxed bulk modulus (rho c^2)
    std::vector<double> viscoA_;  // cell thermoviscous coefficient A [Pa s]
    std::vector<double> ba_;      // cell B/A
    std::vector<double> dK_;      // cell relaxation modulus defect
    std::vector<double> tau_;     // cell relaxation time
    std::vector<double> em_;      // exp(-dt/tau)
    std::vector<double> cP1_;     // (Kr + dK) dt
    std::vector<double> cP2_;     // dK (1 - em)
    std::vector<double> rhoVx_, rhoVy_, rhoVz_; // arithmetic-averaged face densities
};

} // namespace tl::phys
