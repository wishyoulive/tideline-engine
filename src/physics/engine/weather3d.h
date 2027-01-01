#pragma once
// ============================================================================
// weather3d.h  --  Engine-owned 3D moist atmospheric weather dynamics module.
//
// Physics (SI units throughout, no renderer/geo/audio/platform dependencies):
//   * 3D Arakawa-C staggered finite-volume primitive equations for a moist
//     atmosphere in either Boussinesq or anelastic (Ogura-Phillips / Lipps-
//     Hemler style) form with rigid-lid / periodic or walled horizontal BCs
//     (walled domains impose zero normal velocity at lateral boundaries).
//   * Reference hydrostatic atmosphere: US Standard Atmosphere 1976 layers
//     (anelastic mode) or constant-N Boussinesq reference.
//   * Coriolis force on an f-plane or beta-plane in the traditional
//     approximation: du/dt = +f v, dv/dt = -f u, f = f0 + beta (y - Ly/2).
//   * Buoyancy with virtual temperature and condensate loading.
//   * Subgrid turbulence: Smagorinsky-Lilly (2nd order) or Deardorff (1980)
//     level-1 prognostic TKE closure (Moeng 1984 length scale / dissipation).
//   * Lower boundary: terrain height masking (shaved/stair-step cells) with
//     zero-normal-flow at the terrain face, surface bulk fluxes from Monin-
//     Obukhov similarity (Businger-Dyer psi functions, iterative zeta), and a
//     prognostic slab skin temperature.
//   * Moist thermodynamics: Buck/Alduchov-Eskridge saturation vapour pressure
//     over water & ice, Newton saturation adjustment conserving moist enthalpy
//     and total water (liquid and ice branches).
//   * Bulk cloud microphysics: Kessler (1969) autoconversion/accretion or
//     advected liquid drop number with Khairoutdinov-Kogan autoconversion,
//     gamma spectra for cloud optics and mass-weighted droplet fallout, rain
//     evaporation from a Marshall-Palmer (1948) drop-size distribution with
//     Maxwell diffusion + Pruppacher-Klett ventilation and Atlas-Ulbrich
//     (1977) terminal velocity, monodisperse snow sublimation, freezing/melting
//     at documented thresholds and sub-cycled flux-form sedimentation with
//     surface precipitation storage (total water conserved).
//   * Radiation: two-stream adding solver. Shortwave: 5 spectral bands
//     (UV/visible/NIR, ozone + water vapour + CO2 absorption, Rayleigh
//     scattering, cloud scattering with delta-scaling). Longwave: 3 bands
//     (Planck-fraction weighted, H2O rotational/vibrational + CO2 15 um +
//     ozone 9.6 um + cloud absorption/emission), exact Schwarzschild isothermal
//     layer emission. Surface albedo/emission and heating-rate coupling.
//   * Explicit time integration: two-stage Heun (RK2) with exact discrete
//     projection (variable-coefficient pressure Poisson: direct transform on
//     the live 8³ grid, multigrid PCG on other periodic flat domains, diagonal CG
//     for terrain-masked or walled domains); scalar advection in conservative
//     MUSCL flux form (van Leer limiter); operator-split microphysics,
//     radiation and surface fluxes.
//
// All model state vectors are public for engine integration and testing:
//   scalar fields (theta, qv, qc, qi, qr, qs, tke, phi): size nx*ny*nz, idx = cidx
//   u: (nx+1)*ny*nz  (face i at x = i*dx, between cells i-1 and i; periodic: u[nx]=u[0])
//   v: nx*(ny+1)*nz  (face j at y = j*dy, between cells j-1 and j; periodic: v[ny]=v[0])
//   w: nx*ny*(nz+1)  (face k at z = zf[k], between cells k-1 and k; w[0]=w[nz]=0)
// ============================================================================
#include <array>
#include <cmath>
#include <vector>
#include <span>
#include <cstddef>

namespace tl::phys::w3d {

// ---------------------------------------------------------------- constants
inline constexpr double Rd   = 287.05;        // dry air gas constant [J/kg/K]
inline constexpr double Rv   = 461.5;         // water vapour gas constant [J/kg/K]
inline constexpr double Eps  = Rd / Rv;       // 0.62198
inline constexpr double Cpd  = 1005.0;        // dry air cp [J/kg/K]
inline constexpr double Cvd  = Cpd - Rd;      // dry air cv [J/kg/K]
inline constexpr double Cpv  = 1850.0;        // water vapour cp [J/kg/K]
inline constexpr double Cl   = 4186.0;        // liquid water cp [J/kg/K]
inline constexpr double Ci   = 2106.0;        // ice cp [J/kg/K]
inline constexpr double Lv0  = 2.501e6;       // latent heat of vaporisation at 0C [J/kg]
inline constexpr double Lf0  = 3.337e5;       // latent heat of fusion at 0C [J/kg]
inline constexpr double Ls0  = Lv0 + Lf0;     // latent heat of sublimation at 0C [J/kg]
inline constexpr double G0   = 9.80665;       // standard gravity [m/s^2]
inline constexpr double P00  = 100000.0;      // reference pressure for theta [Pa]
inline constexpr double Kappa= Rd / Cpd;      // 0.2857
inline constexpr double T0C  = 273.15;        // freezing point [K]
inline constexpr double VonKarman = 0.40;     // von Karman constant
inline constexpr double StefanBoltzmann = 5.670374419e-8; // W/m^2/K^4
inline constexpr double SolarConstantTSI = 1361.0;        // Kopp & Lean 2011 [W/m^2]
inline constexpr double WaterDensity = 1000.0;            // kg/m^3
inline constexpr double IceDensity   = 917.0;             // kg/m^3
inline constexpr double cloudShape   = 10.0;              // gamma shape of the droplet radius distribution
inline constexpr double kPi = 3.14159265358979323846;

// Latent heats with mild temperature dependence (linearised Kirchhoff, consistent
// with cp_v - cp_l = 1850 - 4186 = -2336 J/kg/K). Used by the Clausius-Clapeyron
// derivative dSatMixingRatioDT and moistLapseRateKPerM. The bulk saturation
// adjustment, microphysics and totalMoistEnthalpyJ use the headline reference
// values Lv0, Lf0, Ls0 = Lv0 + Lf0 (standard constant-L Kessler convention), so
// the discrete moist-enthalpy budget closes exactly under condensation,
// freezing/melting and precipitation fallout.
inline double latentHeatVaporisation(double T) { return Lv0 + (Cpv - Cl) * (T - T0C); }
inline double latentHeatSublimation(double T)  { return Ls0 + (Cpv - Ci) * (T - T0C); }

// -------------------------------------------------------- thermodynamics API
// Saturation vapour pressure [Pa]: Buck (1981) / Alduchov-Eskridge (1996)
// over liquid water (611.21 Pa, 18.678, 234.5, 257.14) and Buck (1981) over ice
// (611.15 Pa, 23.036, 333.7, 279.82); valid -80C .. +50C, accuracy < 0.2%.
inline double satVaporPressureWater(double T) {
    double Tc = T - T0C;
    return 611.21 * std::exp((18.678 - Tc / 234.5) * (Tc / (257.14 + Tc)));
}
inline double satVaporPressureIce(double T) {
    double Tc = T - T0C;
    return 611.15 * std::exp((23.036 - Tc / 333.7) * (Tc / (279.82 + Tc)));
}
// Saturation mixing ratio [kg/kg] with the e_s >= p guard.
double satMixingRatio(double T, double p, bool ice = false);
// d(qs)/dT along saturation with Clausius-Clapeyron [1/K].
double dSatMixingRatioDT(double T, double p, bool ice = false);
double exnerFunction(double p);                         // (p/P00)^(Rd/Cpd)
double tempFromTheta(double theta, double p);           // theta * Exner(p)
double thetaFromTemp(double T, double p);               // T / Exner(p)
// Virtual potential temperature with condensate loading [K].
double virtualPotentialTemperature(double theta, double qv, double qc = 0.0,
                                   double qi = 0.0, double qr = 0.0, double qs = 0.0);
// Moist static enthalpy per kg dry air: cp*T + g*z + Lv0*qv - Lf0*(qi+qs) [J/kg].
// Cloud liquid (qc) and rain (qr) carry no latent term relative to the liquid
// reference state; qv - (qi+qs) enthalpy form matches saturationAdjust().
double moistStaticEnergy(double T, double z, double qv, double qc = 0.0,
                         double qi = 0.0, double qr = 0.0, double qs = 0.0);
// Lifting condensation level [m]: lift the parcel dry-adiabatically (constant
// theta, qv) and solve qs(theta*Exner(p'), p') = qv by bisection (exact root
// of the saturation equation, not the Espy approximation).
double lclHeightM(double T, double qv, double p);
// Pseudo-adiabatic (moist) lapse rate [K/m] at (T,p) saturated.
double moistLapseRateKPerM(double T, double p);

// Saturation adjustment at constant pressure: conserves qv + qcond = qtotal
// and the constant-reference moist enthalpy cp*T + L0*qv, with L0 = Lv0
// (ice=false) or Ls0 (ice=true). (The Buck saturation curve has a derivative
// consistent with the temperature-dependent Kirchhoff latent heat; the
// enthalpy bookkeeping itself uses the standard constant Lv0/Ls0 convention.)
// Updates T, qv, qcond in place; returns dqcond (positive = condensation).
double saturationAdjust(double& T, double& qv, double& qcond, double qtotal,
                        double p, bool ice);

// ------------------------------------------------------ reference atmosphere
struct RefState {
    double T = 288.15;   // temperature [K]
    double p = 101325.0; // pressure [Pa]
    double rho = 1.225;  // density [kg/m^3]
    double theta = 288.15; // potential temperature [K]
};

// US Standard Atmosphere 1976 lapse-rate structure (0-47 km layers: troposphere
// 0-11 km L=-6.5 K/km, 11-20 km isothermal 216.65 K, 20-32 km L=+1.0 K/km,
// 32-47 km L=+2.8 K/km) anchored at the fields below. surfaceTemp shifts all
// layer base temperatures by (surfaceTemp - 288.15 K), preserving layer
// continuity and lapse rates; surfacePressure is the sea-level pressure used
// by hypsometric integration of the pressure profile. Defaults reproduce
// US Standard Atmosphere 1976 exactly. (Boussinesq mode uses theta0 and
// surfacePressure for its isothermal hydrostatic Exner profile.)
class ReferenceAtmosphere {
public:
    double surfacePressure = 101325.0; // Pa, sea-level anchor
    double surfaceTemp     = 288.15;   // K, sea-level anchor (288.15 => US76)
    RefState at(double z) const;
};

// ------------------------------------------------------------- configuration
enum class PressureMode { Boussinesq = 0, Anelastic = 1 };
enum class TurbulenceScheme { None = 0, Smagorinsky = 1, Deardorff = 2 };
enum class MicrophysicsScheme { None = 0, SaturationOnly = 1, WarmRain = 2, Full = 3 };

struct WeatherConfig {
    // grid (uniform cubic/rectangular cells; vertical coordinate z = zBottom + k*dz)
    int nx = 24, ny = 24, nz = 24;
    double dx = 1000.0, dy = 1000.0, dz = 350.0;
    double zBottom = 0.0;
    PressureMode pressureMode = PressureMode::Anelastic;
    bool periodicX = true, periodicY = true;
    // rotation: f = coriolisF + coriolisBeta*(y - Ly/2)
    double coriolisF = 0.0, coriolisBeta = 0.0;
    double gravity = G0;
    // Boussinesq reference: rho0 constant, thetaRef(z) = theta0*exp(N^2 z/g)
    double theta0 = 300.0;
    double stratificationN = 0.01;   // Brunt-Vaisala frequency of reference [1/s]
    double rho0 = 1.2;               // kg/m^3
    // Anelastic reference
    ReferenceAtmosphere ref;
    // turbulence
    TurbulenceScheme turbulence = TurbulenceScheme::None;
    double smagorinskyCs = 0.18;
    double tkeBackground = 1.0e-5;   // m^2/s^2 floor
    // microphysics
    MicrophysicsScheme microphysics = MicrophysicsScheme::None;
    bool enableSedimentation = true;
    double autoThreshold = 1.0e-3;   // Kessler qc0 [kg/kg]
    double autoRate = 1.0e-3;        // Kessler k_auto [1/s]
    double accretionRate = 2.2;      // Kessler k_acc [1/s]
    double iceAutoThreshold = 1.0e-4;
    double iceAutoRate = 1.0e-3;
    // radiation
    bool radiation = false;
    double solarConstant = SolarConstantTSI; // W/m^2
    double cosSolarZenith = 1.0;     // mu0 in [0,1]
    double co2ppm = 415.0;
    // surface
    bool surfaceFluxes = false;
    bool prognosticSkinTemp = false;
    double skinHeatCapacity = 2.0e6; // J/m^2/K (land slab)
    std::vector<double> terrainHeight; // nx*ny [m]; empty => flat z=0
    std::vector<double> surfaceTempK;  // nx*ny; empty => ref.surfaceTemp
    std::vector<double> surfaceAlbedo; // nx*ny; empty => 0.2 land, 0.06 ocean
    std::vector<int> surfaceType;      // nx*ny; 0 land, 1 ocean; empty => 0
    double z0mLand = 0.10, z0hLand = 0.05;
    double z0mOcean = 1.5e-4, z0hOcean = 1.5e-4;
    // optional externally supplied surface radiative forcing if radiation off
    std::vector<double> externalSwAbsorbed; // nx*ny W/m^2
    std::vector<double> externalLwNet;      // nx*ny W/m^2 (down - up)
    double time = 0.0;

    // Concentration of newly activated cloud drops and representative ice
    // crystal population [m^-3]. The liquid number evolves if spectrumRain
    // is enabled. The default retains user-configured Kessler rates.
    double cloudNumberM3 = 1.0e8, iceNumberM3 = 1.0e5;
    bool spectrumRain = false;
    bool traceChemistry = false; // transport NO, NO2 and ozone

    // WeatherModel3D normalizes invalid entries in its constructor (nx,ny >= 1,
    // nz >= 2, non-positive/non-finite dx,dy,dz replaced by defaults) and stores
    // the effective values in config() so sizes and strides always agree.
    size_t cells() const { return size_t(nx) * size_t(ny) * size_t(nz); }
    size_t cols()  const { return size_t(nx) * size_t(ny); }
};

// ------------------------------------------------------------- diagnostics
struct CloudOptics {
    double liquidPathKgM2=0, icePathKgM2=0, rainPathKgM2=0, snowPathKgM2=0;
    // M3/M2 across the whole column. Absent phases have radius zero.
    double liquidRadiusM=0, iceRadiusM=0, rainRadiusM=0;
    double opticalDepth=0, precipOpticalDepth=0; // visible, vertical
    double cloudBaseM=0, cloudTopM=0, cloudFraction=0; // altitude and area fraction
};

struct SurfaceExchange {
    // Integrated into the air. enthalpyJ already includes Lv0*vapourKg.
    double vapourKg=0, sensibleJ=0, enthalpyJ=0;
};

struct SurfaceFluxDiagnostic {
    double dragCd = 0.0, heatCh = 0.0, moistCe = 0.0;
    double moninObukhovZeta = 0.0;
    double frictionVelocity = 0.0; // u_* [m/s]
    double tauX = 0.0, tauY = 0.0; // surface stress [N/m^2] (on atmosphere, signed)
    double sensibleHeatWm2 = 0.0;  // positive upward from surface
    double latentHeatWm2 = 0.0;    // positive upward from surface
    double evaporationKgM2S = 0.0;
    double windSpeed = 0.0, heightM = 0.0;
};

struct EnergyDiagnostics {
    double kinetic = 0.0;            // [J] 1/2 rho0 |u|^2 summed on staggered faces
    double potentialEffective = 0.0; // [J] -int rho0 g z theta_v'/theta_v,ref (exact PE_eff in Boussinesq)
    double internal = 0.0;           // [J] int rho0 cp T
    double latent = 0.0;             // [J] int rho0 (Lv0 qv - Lf0 (qi+qs)) in air
    double precipLatent = 0.0;       // [J] -Lf0 * frozen precipitation stored at surface
    // In Boussinesq mode mechanical = kinetic + potentialEffective is conserved by the
    // dry adiabatic dynamics; internal+latent+precipLatent is conserved by moist
    // microphysics and precipitation fallout. total = mechanical + internal + latent
    // + precipLatent (mechanical drifts only through the Boussinesq pressure-work
    // approximation cp*theta*Exner(z) not being advectively invariant).
    double mechanical = 0.0;         // kinetic + potentialEffective
    double total = 0.0;              // kinetic + potentialEffective + internal + latent + precipLatent
};

// Optional scalar exchange along a periodic flow line. The outward
// concentration and the returning one can differ when the streamline
// extends through an enclosing grid. The velocity is signed towards
// increasing indices. The weight is that stage's share of the time step.
struct TracerBoundary {
    // theta, vapour, liquid, ice, rain, snow, TKE, drops, NO, NO2, O3.
    static constexpr int count=11;
    using Mix=std::array<double,count>;
    virtual Mix crossing(bool alongX,int line,int k,double speed,double weight,const Mix& outgoing)=0;
    virtual ~TracerBoundary()=default;
};

class WeatherModel3D {
public:
    explicit WeatherModel3D(const WeatherConfig& cfg);

    const WeatherConfig& config() const { return cfg_; }

    // ------------------------------------------------------------ indexing
    inline int cidx(int i, int j, int k) const { return (k * ny_ + j) * nx_ + i; }
    inline int uidx(int i, int j, int k) const { return (k * ny_ + j) * (nx_ + 1) + i; }
    inline int vidx(int i, int j, int k) const { return (k * (ny_ + 1) + j) * nx_ + i; }
    inline int widx(int i, int j, int k) const { return (k * ny_ + j) * nx_ + i; }
    inline int colidx(int i, int j) const { return j * nx_ + i; }
    inline int wrapI(int i) const {
        if (!cfg_.periodicX) return i;
        if (i >= 0 && i < nx_) return i;
        if (i < 0) { i += nx_; if (i < 0) i += nx_; return i; }
        i -= nx_; if (i >= nx_) i -= nx_;
        return i;
    }
    inline int wrapJ(int j) const {
        if (!cfg_.periodicY) return j;
        if (j >= 0 && j < ny_) return j;
        if (j < 0) { j += ny_; if (j < 0) j += ny_; return j; }
        j -= ny_; if (j >= ny_) j -= ny_;
        return j;
    }

    bool inDomainX(int i) const { return cfg_.periodicX || (i >= 0 && i < nx_); }
    bool inDomainY(int j) const { return cfg_.periodicY || (j >= 0 && j < ny_); }
    bool isFluid(int i, int j, int k) const;
    bool uFaceFluid(int iu, int j, int k) const;
    bool vFaceFluid(int i, int jv, int k) const;
    bool wFaceFluid(int i, int j, int k) const;

    // physical grid coordinates
    double xCenter(int i) const { return (i + 0.5) * dx_; }
    double yCenter(int j) const { return (j + 0.5) * dy_; }
    double yFace(int j) const { return j * dy_; }
    double zCenter(int k) const { return zc[size_t(k)]; }
    double zFace(int k) const { return zf[size_t(k)]; }

    // ------------------------------------------------ field access on grid
    double tempAt(int i, int j, int k) const;         // K, from theta & p_ref
    double pressAt(int i, int j, int k) const;        // Pa (reference pressure)
    double thetaVAt(int i, int j, int k) const;       // K
    double buoyancyAt(int i, int j, int k) const;     // m/s^2
    double velocityUAtCell(int i, int j, int k) const;
    double velocityVAtCell(int i, int j, int k) const;
    double velocityWAtCell(int i, int j, int k) const;
    double columnWaterKgM2(int i, int j) const;       // vapour+condensate+precip integrated
    double cloudOpticalDepthSW(int i, int j, int band) const;
    CloudOptics cloudOptics(int i, int j) const;
    // Optional one flag per column. A nested grid counts its exterior
    // columns only, excluding the cells replaced by the finer model.
    CloudOptics meanCloudOptics(std::span<const bool> include={}) const;
    // Each channel is the vertical optical depth across this cell.
    struct LayerOptics { double liquid, ice, rain, snow; };
    LayerOptics cellOptics(int i,int j,int k) const {
        if(i<0 || j<0 || k<0 || i>=nx_ || j>=ny_ || k>=nz_) return {};
        return layerOptics(cidx(i,j,k));
    }
    bool setSolarForcing(double cosine,double irradiance);
    bool setResolvedSurface(int i,int j,double fraction);
    // Apply a signed, integrated external exchange to the first fluid cell.
    // The caller debits only the returned amounts from its surface stores.
    SurfaceExchange addSurfaceExchange(int i, int j, double vapourKg, double sensibleJ);
    // Restart on an equivalent grid and physical configuration. Failure
    // leaves the current solution, diagnostics and boundary state unchanged.
    std::vector<double> snapshot() const;
    bool restore(std::span<const double> state);

    // ------------------------------------------------ initialization
    // Fills theta/thetaRef & moisture with reference state at given RH [0..1]
    void initializeReferenceState(double relativeHumidity, bool setMoisture = true);
    void setTerrainHeight(const std::vector<double>& terrain);
    void setSurfaceTemperature(double T);

    // ------------------------------------------------ eddy closure
    void computeEddyDiffusivities(); // fills km, kh, ke arrays (cell centres)

    // ------------------------------------------------ time integration
    void step(double dt,TracerBoundary* outer=nullptr);
    double stableTimeStep() const;   // recommended stable dt from current state
    double maxCfl() const;           // max(Courant, wave, diffusion, TKE, fall) number
    double maxAbsDivergence() const;
    double maxVelocity() const;

    // ------------------------------------------------ microphysics (operator split)
    void stepMicrophysics(double dt);
    void stepSedimentation(double dt);
    // Mass-weighted terminal fall speed of Marshall-Palmer rain [m/s].
    double rainFallSpeedMps(double rhoAir, double qr) const;

    // ------------------------------------------------ radiation
    // Computes two-stream SW+LW columwise; fills swHeating, lwHeating, radHeating
    // [K/s], surfaceSWAbs/surfaceLWNet [W/m^2], swDownSurfCol, lwDownSurfCol,
    // swUpToaCol, olrCol, radiationIncomingSw, radiationOutgoingSw, radiationOlr.
    void computeRadiation();
    void reactTraceGases(double dt);

    // ------------------------------------------------ surface layer
    // Monin-Obukhov bulk diagnostics at similarity height z1 = zc[kbot] - terrain.
    SurfaceFluxDiagnostic surfaceFluxColumn(int i, int j) const;
    // Finite-volume application of the surface fluxes to the lowest cell layer
    // of thickness dz (scalars / (rho dz), drag stress per shared face / (rho dz),
    // TKE u*^3/dz); evaporation excess condenses via saturationAdjust. With
    // prognosticSkinTemp, slab energy changes by (SW + LW - SHF - LHF)*dt/C.
    void applySurfaceFluxes(double dt);

    // ------------------------------------------------ diagnostics
    double kineticEnergyJ() const;
    EnergyDiagnostics energyDiagnostics() const;
    double dryMassKg() const;
    double totalWaterKg() const;      // domain integral of rho0*(qv+qc+qi+qr+qs)
    double totalPrecipKg() const;     // surfacePrecip * dx*dy summed (all phases)
    double totalPrecipIceKg() const;  // surfacePrecipIce * dx*dy summed (snow/cloud-ice)
    double totalWaterKgInclPrecip() const;
    double totalMoistEnthalpyJ() const; // internal + latent + frozen-precip storage
    double totalMassKg() const;       // dry + all water + precip (sanity)

    // -------------------------------------------------------------- state
    std::vector<double> u, v, w;
    std::vector<double> theta, qv, qc, qi, qr, qs, tke;
    std::vector<double> cloudDrops; // drops / kg dry air, empty without spectrumRain
    std::vector<double> noPpb,no2Ppb,o3Ppb;
    std::vector<double> photoLight; // visible flux relative to incident, recomputed at each radiation step
    std::vector<double> phi;          // pressure potential [m^2/s^2] (p'/rho0)
    std::vector<double> km, kh, ke;   // eddy viscosity / diffusivity [m^2/s]

    // reference & grid arrays
    std::vector<double> zc, zf;       // zc[nz], zf[nz+1]
    std::vector<double> tempRef, presRef, thetaRef, rho0Ref; // [nz]
    std::vector<double> rho0Cell;     // [nx*ny*nz]
    std::vector<double> buoy;         // cached buoyancy per cell (computed as needed)
    std::vector<int> kbot;            // [nx*ny] lowest fluid level index
    std::vector<double> terrain;      // [nx*ny] effective terrain height at interface
    std::vector<double> surfaceT;     // [nx*ny] skin temperature [K]
    std::vector<double> surfaceAlbedo; // [nx*ny]
    std::vector<int> surfaceType;     // [nx*ny]
    std::vector<double> surfacePrecip; // [nx*ny] accumulated precip [kg/m^2]
    std::vector<double> surfacePrecipIce; // [nx*ny] snow/ice subset of surfacePrecip [kg/m^2]
    std::vector<double> surfaceSWAbs;  // [nx*ny] W/m^2 absorbed solar at surface
    std::vector<double> surfaceLWNet;  // [nx*ny] W/m^2 net LW at surface (down-up)
    // Radiation tendencies: swHeating/lwHeating are temperature tendencies dT/dt [K/s];
    // radHeating = (swHeating+lwHeating)/Exner(p_ref) is the potential-temperature tendency [K/s].
    std::vector<double> swHeating, lwHeating, radHeating; // [nx*ny*nz] K/s
    std::vector<double> swDownSurfCol, lwDownSurfCol, swUpToaCol, olrCol; // [nx*ny]
    std::vector<double> sensHeatCol, latHeatCol; // [nx*ny] applied SHF/LHF W/m^2 diagnostics

    // global radiation diagnostics (last computeRadiation call)
    double radiationIncomingSw = 0.0; // W/m^2 horizontal TOA downward
    double radiationOutgoingSw = 0.0; // W/m^2 TOA upward
    double radiationOlr = 0.0;        // W/m^2 TOA upward LW
    double radiationLwDownSurfMean = 0.0;
    double radiationSwDownSurfMean = 0.0;
    double simTime = 0.0;

    // step diagnostics
    double lastMaxCfl = 0.0;
    double lastSteps = 0.0;
    double lastProjectionIters = 0.0;
    double lastProjectionResidual = 0.0;

private:
    WeatherConfig cfg_;
    int nx_ = 0, ny_ = 0, nz_ = 0;
    double dx_ = 0.0, dy_ = 0.0, dz_ = 0.0;
    double x0_ = 0.0, y0_ = 0.0, z0_ = 0.0;
    // microphysics: Gauss-Laguerre quadrature for Marshall-Palmer DSD integrals
    static constexpr int kLagN = 12;
    double lagX_[kLagN]{}, lagW_[kLagN]{};

    void buildGrid();
    void buildReference();
    void buildLaguerre();
    void enforceMasks();
    void recomputeKbot();

    // physics internals
    void computeMomentumTendency(const std::vector<double>& uu, const std::vector<double>& vv,
                                 const std::vector<double>& ww, const std::vector<double>& th,
                                 const std::vector<double>& qvv, const std::vector<double>& qcc,
                                 const std::vector<double>& qii, const std::vector<double>& qrr,
                                 const std::vector<double>& qss, const std::vector<double>& kma,
                                 const std::vector<double>& kha, const std::vector<double>& tkea,
                                 std::vector<double>& du, std::vector<double>& dv,
                                 std::vector<double>& dw, std::vector<double>& dtke,
                                 bool computeTkeSource = true) const;
    struct Tracer {
        const std::vector<double>& field;
        const std::vector<double>& diffusivity;
        std::vector<double>& rate;
    };
    void computeScalarTendencies(const std::vector<double>& uu, const std::vector<double>& vv,
                                 const std::vector<double>& ww, const std::array<Tracer,TracerBoundary::count>& fields,
                                 TracerBoundary* outer) const;
    void project(std::vector<double>& uu, std::vector<double>& vv, std::vector<double>& ww,
                 double dt);
    void solvePoisson(std::vector<double>& x, const std::vector<double>& rhs,
                      double tol, int maxIter);
    void applyDiffusionTendencyMomentum(const std::vector<double>& uu, const std::vector<double>& vv,
                                        const std::vector<double>& ww,
                                        const std::vector<double>& kma,
                                        std::vector<double>& du, std::vector<double>& dv,
                                        std::vector<double>& dw) const;
    void applyDiffusionTendencyScalar(const std::vector<double>& s, const std::vector<double>& khField,
                                      std::vector<double>& ds) const;
    double computeBuoyancy(int i, int j, int k) const;
    void updateBuoyancy();
    double sampleU(const std::vector<double>& uu, int i, int j, int k) const;
    double sampleV(const std::vector<double>& vv, int i, int j, int k) const;
    double sampleW(const std::vector<double>& ww, int i, int j, int k) const;
    double sampleCell(const std::vector<double>& s, int i, int j, int k) const;

    // Moments of cloudy and precipitating layers. Projected areas are
    // stored as twice geometric area per horizontal area (Qext=2).
    int resolvedColumn_=-1;
    double resolvedArea_=0;
    LayerOptics layerOptics(int c) const;
    CloudOptics summarizeOptics(int first,int end,std::span<const bool> include={}) const;
    std::vector<double> stateHeader() const;

    // radiation helpers
    void swTwoStreamColumn(int i, int j, std::span<const LayerOptics> optical);
    void lwTwoStreamColumn(int i, int j, std::span<const LayerOptics> optical);
    void planckBandFractions(double T, double frac[3]) const;
};

} // namespace tl::phys::w3d
