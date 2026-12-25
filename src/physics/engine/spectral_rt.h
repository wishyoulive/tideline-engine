#pragma once
// Full-spectrum optical properties and radiative transfer (engine-owned physics layer).
// No renderer / geo / audio / platform / UI headers are included here.  All quantities are SI
// unless a field name says otherwise.  This module provides:
//   1. Measured spectral complex refractive-index tables for water, ice, fused silica,
//      air, iron, gold, aluminium and condensed-phase chlorophyll a (UV..MWIR, explicit
//      table ranges; see the comments at the tables in spectral_rt.cpp for sources).
//   2. Complex-angle Fresnel reflection (amplitude, power, phase, TIR) and a multi-layer
//      thin-film solver for arbitrary complex indices and oblique incidence, s and p.
//   3. Exact angular Mie scattering amplitudes S1(theta), S2(theta), Mueller matrices,
//      efficiencies, asymmetry factor, and polydisperse particle-size-distribution (PSD)
//      integration (monodisperse, lognormal, gamma, exponential).
//   4. Exact Rayleigh phase function / phase matrix and cross section.
//   5. Geometric-optics rainbow caustic angles (primary and secondary), dispersed bow
//      angles and Fresnel polarization, plus the Airy fold-caustic profile derived from
//      the droplet eikonal phase.
//   6. 3D Monte Carlo radiative transfer on a rectangular grid (homogeneous or
//      inhomogeneous), with absorption, scattering, Mie/HG/Rayleigh phase functions,
//      delta tracking, Russian roulette, next-event estimation, surface BRDFs and
//      background radiance.  Forward flux MC and backward radiance path tracing are
//      both unbiased estimators.
//   7. CIE 1931 2-degree colour matching functions (380..780 nm, 5 nm table), XYZ
//      integration of arbitrary spectra, and Planck blackbody chromaticity.
//   8. Kramers-Kronig real-index from imaginary-index utility and an analytic
//      Schuster-Schwarzschild two-stream reference for isotropic slabs.

#include "physics/universal.h"
#include <array>
#include <complex>
#include <cstdint>
#include <vector>

namespace tl::phys::srt {

using cplx = std::complex<double>;
inline constexpr double kPi = 3.14159265358979323846;

// ============================================================================
// 1. Measured complex refractive index tables
// ============================================================================
enum class Material {
    Water = 0,      // liquid H2O, 25 C
    Ice,            // solid H2O, 266 K (-7 C)
    Quartz,         // fused silica SiO2, 20 C (Malitson UV-vis-NIR + Kischkat IR film)
    Air,            // standard dry air 15 C, 101325 Pa (Edlen 1966)
    Iron,           // Fe, room temperature
    Gold,           // Au, room temperature
    Aluminum,       // Al, evaporated film (McPeak) + IR (Ordal)
    Chlorophyll,    // condensed-phase chlorophyll a (PhotochemCAD extinction + KK)
    Count
};

struct OpticalConstants {
    double n = 1.0; // real part of complex refractive index
    double k = 0.0; // imaginary part (extinction coefficient, >= 0)
};

struct NKTable {
    Material material;
    const char* name;
    const char* source; // short citation; full citations at table definitions in .cpp
    int count;
    const double* lambdaM;
    const double* n;
    const double* k;
};

const NKTable& nkTable(Material m);
const char* materialName(Material m);
void nkRange(Material m, double& minLambdaM, double& maxLambdaM);

// Interpolated complex index.  n is interpolated linearly in log(lambda), k is
// interpolated linearly in log(lambda) when both bracketing values are positive
// (log-k interpolation) and linearly otherwise.  Outside the table range the nearest
// endpoint is returned (use refractiveIndexChecked to test range).
OpticalConstants refractiveIndex(Material m, double lambdaM);
OpticalConstants refractiveIndexChecked(Material m, double lambdaM, bool& insideRange);
cplx complexRefractiveIndex(Material m, double lambdaM);

// First-order Kramers-Kronig relation for a weakly absorbing medium:
//   n(lambda) - nBackground = (2/pi) P int_0^inf k(l') lambda^2 / (l' (lambda^2 - l'^2)) dl'
// The integral is evaluated on the supplied increasing wavelength grid with the
// principal-value singularity removed analytically.  The grid should extend well beyond
// the absorbing band (both sides) for quantitative accuracy.  For strong bands (k ~ n)
// iterate on epsilon = (n+ik)^2 externally.
double kramersKronigN(const std::vector<double>& lambdaM, const std::vector<double>& k,
                      double lambdaTargetM, double nBackground = 1.0);
std::vector<double> kramersKronigNTable(const std::vector<double>& lambdaM,
                                        const std::vector<double>& k,
                                        const std::vector<double>& targetsM,
                                        double nBackground = 1.0);

// ============================================================================
// 2. Fresnel (complex angle) and thin films (oblique, s and p)
// ============================================================================
struct FresnelResult {
    cplx rs{0.0, 0.0}; // s-polarised amplitude reflection coefficient
    cplx rp{0.0, 0.0}; // p-polarised amplitude reflection coefficient
    double Rs = 0.0;   // |rs|^2
    double Rp = 0.0;   // |rp|^2
    double Runpolarized = 0.0; // (Rs + Rp)/2
    double phaseS = 0.0;       // arg(rs) [rad]
    double phaseP = 0.0;       // arg(rp) [rad]
    double thetaT = 0.0;       // real refraction angle [rad] (NaN if evanescent)
    bool tir = false;          // total internal reflection (real n1 > n2, lossless)
};

// Exact Fresnel reflection for complex n1, n2 and real incidence angle thetaIRad.
// The normal wavevector in medium 2 is chosen with Im(n2 cos theta_t) >= 0 so the
// transmitted field decays away from the interface (or propagates forward if lossless).
FresnelResult fresnelComplex(cplx n1, cplx n2, double thetaIRad);

struct ThinFilmLayer {
    cplx n{1.5, 0.0};
    double thicknessM = 0.0;
};

// thinFilmReflection: layers are ordered from the incident medium to the substrate
// (layers[0] is adjacent to nIncident, layers.back() is adjacent to nSubstrate).

struct ThinFilmResult {
    cplx rs{0.0, 0.0};
    cplx rp{0.0, 0.0};
    double Rs = 0.0;
    double Rp = 0.0;
    double Runpolarized = 0.0;
};

// Characteristic-matrix (Abeles) solution for a stack of parallel layers between two
// semi-infinite media at incidence angle thetaIRad and vacuum wavelength lambdaM.
// Handles complex indices (n + i k with k >= 0, exp(-i omega t) convention), oblique
// incidence, s and p polarisation, and TIR.  Layers are ordered incident-medium first;
// a zero-thickness stack (or empty layer list) reproduces fresnelComplex exactly for
// both amplitudes (including the complex rs/rp sign and phase convention).
ThinFilmResult thinFilmReflection(cplx nIncident, const std::vector<ThinFilmLayer>& layers,
                                  cplx nSubstrate, double thetaIRad, double lambdaM);

// ============================================================================
// 3. Mie scattering, Mueller matrices, particle size distributions
// ============================================================================
struct Mat4 {
    double m[4][4] = {}; // row-major Mueller matrix
};

// 4x4 Mueller matrix for a spherical particle from the complex amplitude scattering
// functions S1(theta) (perpendicular) and S2(theta) (parallel).  Stokes vector
// convention: I = |E_par|^2 + |E_perp|^2, Q = |E_par|^2 - |E_perp|^2,
// U = 2 Re(E_par E_perp*), V = -2 Im(E_par E_perp*).  Entries have units of |S|^2
// (i.e. differential cross-section = M11/k^2).
Mat4 mieMueller(cplx S1, cplx S2);

// Convert an un-normalised scattering Mueller matrix (M11 = 0.5(|S1|^2+|S2|^2)) to
// the dimensionless phase matrix P = M / (k^2 sigma_sca) whose M11 integrates to 1
// over solid angle.
Mat4 normalizeMuellerToPhase(const Mat4& mueller, double k, double sigmaScaM2);

struct MieAngularResult {
    double radiusM = 0.0;
    double lambdaM = 0.0;
    double mediumIndex = 1.0;
    cplx relativeIndex{1.5, 0.0}; // m = n_particle / n_medium
    double x = 0.0;               // size parameter 2 pi a n_med / lambda
    double qext = 0.0;
    double qsca = 0.0;
    double qabs = 0.0;
    double g = 0.0;               // asymmetry factor <cos theta>
    double sigmaExtM2 = 0.0;
    double sigmaScaM2 = 0.0;
    double sigmaAbsM2 = 0.0;
    int nTheta = 0;
    std::vector<double> thetaRad; // 0..pi inclusive
    std::vector<double> cosTheta;
    std::vector<cplx> S1;
    std::vector<cplx> S2;
};

// Bohren-Huffman Mie series evaluated at nTheta equally spaced scattering angles
// theta = 0..pi.  Handles absorbing spheres and x up to several thousand (logarithmic
// derivative downward recurrence).  The partial-wave sum is hard-capped at nmax = 60000
// (valid for x up to ~50000; beyond that the series is truncated).
MieAngularResult mieAngular(double radiusM, double lambdaM, cplx relativeIndex,
                            int nTheta = 180, double mediumIndex = 1.0);

// Rayleigh phase function P(mu) = 3/(16 pi) (1 + mu^2) [1/sr] (integrates to 1).
double rayleighPhase(double cosTheta);
// Exact Rayleigh normalised phase matrix (M11 = P; units 1/sr) for the Stokes
// convention above: [[1+mu^2, mu^2-1, 0, 0], [mu^2-1, 1+mu^2, 0, 0],
//                      [0, 0, 2mu, 0], [0, 0, 0, 2mu]] * 3/(16 pi).
Mat4 rayleighPhaseMatrix(double cosTheta);
// Rayleigh scattering cross-section for a small dielectric sphere with in-medium
// polarizability volume alpha [m^3]: sigma = (8 pi/3) k^4 alpha^2, with
// k = 2 pi n_med / lambda (alpha = a^3 (eps_p - eps_m)/(eps_p + 2 eps_m)).
double rayleighCrossSectionM2(double wavelengthM, double polarizabilityVolumeM3,
                              double mediumIndex = 1.0);

enum class PSDKind { Monodisperse, Lognormal, Gamma, Exponential };

struct PSD {
    PSDKind kind = PSDKind::Lognormal;
    double rMinM = 1e-7;
    double rMaxM = 1e-3;
    double r0M = 1e-5;          // monodisperse radius / lognormal median / gamma scale / exp mean
    double sigma = 0.4;         // lognormal geometric standard deviation (ln units)
    double alpha = 4.0;         // gamma shape (mode = alpha * r0M)
    double numberDensityM3 = 1e8; // total number density (truncated PSD normalised to this)
};

// dn/dr [m^-4] normalised so that integral_{rMin}^{rMax} n(r) dr = numberDensityM3.
double psdNumberDensity(const PSD& psd, double radiusM);

struct PSDStats {
    double numberDensityM3 = 0.0;
    double meanRadiusM = 0.0;
    double stdRadiusM = 0.0;
    double effectiveRadiusM = 0.0; // <r^3>/<r^2>
    double meanAreaM2 = 0.0;       // <pi r^2>
};

PSDStats psdStats(const PSD& psd);
double psdEffectiveRadius(const PSD& psd); // convenience: <r^3>/<r^2>

struct PolydisperseOptics {
    double numberDensityM3 = 0.0;
    double extM_inv = 0.0;
    double scaM_inv = 0.0;
    double absM_inv = 0.0;
    double g = 0.0;
    double meanRadiusM = 0.0;
    double effectiveRadiusM = 0.0;
    double qextBar = 0.0; // ensemble-averaged Qext (cross-section weighted)
    double qscaBar = 0.0;
    double singleScatterAlbedo = 0.0;
};

// Integrate single-sphere Mie efficiencies over the PSD using log-spaced radii and
// Simpson/trapezoid quadrature: beta = int n(r) pi r^2 Q dr, g weighted by scattering.
PolydisperseOptics polydisperseMie(const PSD& psd, double lambdaM, cplx relativeIndex,
                                   double mediumIndex = 1.0, int nRadii = 64);

// ============================================================================
// 4. Scalar phase functions for radiative transfer
// ============================================================================
enum class PhaseKind { Isotropic, HenyeyGreenstein, Rayleigh, MieTable };

struct PhaseFunction {
    PhaseKind kind = PhaseKind::Isotropic;
    double g = 0.0;                 // mean cosine (for HG: input g; for tables: measured)
    std::vector<double> mu;         // increasing cos(theta) grid in [-1, 1]
    std::vector<double> P;          // phase function [1/sr], integral P dOmega = 1
    std::vector<double> cdf;        // integral_{-1}^{mu} 2 pi P dmu in [0,1]

    double eval(double cosTheta) const;    // P(cos theta) [1/sr]
    double pdfMu(double cosTheta) const;   // 2 pi P(cos theta)
    double sampleCosTheta(double u) const; // inverse CDF for u in [0,1)
    double meanCosine() const;             // numerical <cos theta>
};

PhaseFunction isotropicPhase();
PhaseFunction henyeyGreensteinPhase(double g);
PhaseFunction rayleighPhaseFunction();
PhaseFunction miePhaseFunction(double radiusM, double lambdaM, cplx relativeIndex,
                               int nTheta = 1024, double mediumIndex = 1.0);
PhaseFunction polydisperseMiePhaseFunction(const PSD& psd, double lambdaM, cplx relativeIndex,
                                           int nTheta = 1024, double mediumIndex = 1.0,
                                           int nRadii = 24);

// ============================================================================
// 5. Rainbow: geometric caustic, polarization, Airy fold-caustic
// ============================================================================
struct RainbowBow {
    double geometricAngleRad = 0.0; // angle from the anti-solar point
    double incidenceAngleRad = 0.0; // internal incidence angle i at the caustic
    double refractionAngleRad = 0.0;// refraction angle r
    double intensityS = 0.0;        // geometric s-polarised intensity (Fresnel amplitudes)
    double intensityP = 0.0;        // geometric p-polarised intensity
    double polarization = 0.0;      // (Is - Ip)/(Is + Ip); positive => E perpendicular to scattering plane
};

struct RainbowResult {
    RainbowBow primary;   // one internal reflection
    RainbowBow secondary; // two internal reflections
};

// Geometric-optics Descartes ray: internalReflections=1 (primary) or 2 (secondary).
RainbowBow rainbowBow(double refractiveIndex, int internalReflections);

// Primary/secondary angles for measured red (656.3 nm) and violet (404.7 nm) indices
// of the material table; fills red/violet bow angles and dispersion (violet-red).
struct RainbowDispersion {
    RainbowBow primaryRed, primaryViolet, secondaryRed, secondaryViolet;
    double primaryPrimaryAngleRedRad = 0.0, primaryPrimaryAngleVioletRad = 0.0;
    double secondaryAngleRedRad = 0.0, secondaryAngleVioletRad = 0.0;
    double primaryDispersionRad = 0.0;   // violet - red for primary (negative)
    double secondaryDispersionRad = 0.0; // violet - red for secondary (positive)
};
RainbowDispersion rainbowDispersed(Material material, double lambdaRedM = 656.3e-9,
                                    double lambdaVioletM = 404.7e-9);

// Airy function Ai(x), evaluated by Taylor series for |x| <= 6 and asymptotic form
// beyond (relative error < 1e-8 for x <= 6, < 1e-6 asymptotic).
double airyAi(double x);

// Airy fold-caustic variable z and intensity Ai(z)^2 for the rainbow of a sphere of
// radius radiusM at wavelength lambdaM.  The z-scale is derived from the third-order
// expansion of the Debye eikonal phase at the Descartes ray, so the Airy maximum lies
// slightly on the bright (inside) side of the geometric bow.  angleFromAntiSolarRad is
// the observation angle measured from the anti-solar point.
double rainbowAiryZ(double refractiveIndex, double radiusM, double lambdaM,
                    int internalReflections, double angleFromAntiSolarRad);
double rainbowAiryIntensity(double refractiveIndex, double radiusM, double lambdaM,
                            int internalReflections, double angleFromAntiSolarRad);
// Observation angle (from anti-solar) of the first Airy maximum (z = -1.01879297).
double rainbowAiryPeakAngle(double refractiveIndex, double radiusM, double lambdaM,
                            int internalReflections);

// ============================================================================
// 6. CIE 1931 2-degree colourimetry
// ============================================================================
struct CIECMF {
    double lambdaNm;
    double xbar;
    double ybar;
    double zbar;
};
const CIECMF* cie1931Table(); // 81 entries, 380..780 nm step 5 nm
int cie1931Count();

struct XYZ {
    double X = 0.0, Y = 0.0, Z = 0.0;
};

// Planck spectral radiance B_lambda(lambda,T) [W m^-2 sr^-1 m^-1].
double planckSpectralRadiance(double wavelengthM, double temperatureK);

// Integrate a sampled spectrum against the CIE 1931 2-degree table.  Input wavelengths
// must be increasing (any sampling); the spectral radiance is linearly interpolated to
// the 5 nm CMF nodes and summed with dlambda = 5 nm.  Values outside 380..780 nm are
// ignored.  The arbitrary 5 nm factor is retained (only chromaticity is usually used).
XYZ cieXYZFromSpectrum(const std::vector<double>& lambdaM, const std::vector<double>& radiance);
XYZ cieXYZBlackbody(double temperatureK, double lambdaMinM = 380e-9, double lambdaMaxM = 780e-9);
XYZ cieXYZEqualEnergy();
void xyzToChromaticity(const XYZ& c, double& x, double& y);

// ============================================================================
// 7. Radiative transfer: analytic two-stream reference + 3D Monte Carlo
// ============================================================================
// Schuster-Schwarzschild two-stream (mu = 1/2 closure) for a homogeneous slab of
// thickness L with isotropic scattering under diffuse Lambertian illumination.
// sigmaA, sigmaS in 1/m.  R + T + A = 1 exactly in this closure.  Evaluated in the
// cancellation-free negative-exponential form so arbitrarily thick optical depths
// (tau = (sigmaA+sigmaS) L, including > 700) remain finite.
struct TwoStreamFlux {
    double reflectance = 0.0;
    double transmittance = 0.0;
    double absorptance = 0.0;
};
TwoStreamFlux twoStreamDiffuseIsotropic(double sigmaA, double sigmaS, double thicknessM);

// Rectangular participating medium on an nx*ny*nz grid.  x,y are periodic; z in
// [0,lz] has a surface at z=0 and an open top at z=lz.  Per-cell coefficients are
// piecewise constant.
struct MediumGrid {
    int nx = 1, ny = 1, nz = 1;
    double lx = 1.0, ly = 1.0, lz = 1.0;
    std::vector<double> sigmaA;   // absorption coefficient per cell [1/m]
    std::vector<double> sigmaS;   // scattering coefficient per cell [1/m]
    std::vector<int> phaseIndex;  // index into MCScene::phases per cell
    // Delta-tracking majorant.  setUniform/setZProfile maintain it; after manual
    // cell edits it may be stale, and mcSlabFlux/mcRadiance automatically use
    // max(majorantSigmaT, computeMajorant()) so no manual refresh is required.
    double majorantSigmaT = 0.0;

    MediumGrid();
    void resize(int nx, int ny, int nz, double lx, double ly, double lz);
    void setUniform(double sigmaAValue, double sigmaSValue, double lx = 1.0,
                    double ly = 1.0, double lz = 1.0);
    // Empty input vectors are safely treated as a single zero-coefficient layer;
    // mismatched lengths use min(size) layers and negative coefficients clamp to 0.
    void setZProfile(const std::vector<double>& sigmaAbyZ, const std::vector<double>& sigmaSbyZ,
                     double lx, double ly, double lz);
    int cellIndex(double x, double y, double z) const;
    double sigmaAAt(double x, double y, double z) const;
    double sigmaSAt(double x, double y, double z) const;
    double sigmaTAt(double x, double y, double z) const;
    int phaseAt(double x, double y, double z) const;
    double computeMajorant() const;
    bool isUniform() const;
};

enum class SurfaceKind { Black, Transparent, Lambertian, SmoothFresnel, GGX };

struct SurfaceBRDF {
    SurfaceKind kind = SurfaceKind::Black;
    double albedo = 0.0;             // Lambertian reflectance (also diffuse part of GGX)
    cplx ior{1.5, 0.0};              // relative to medium above (conductor if k > 0)
    double roughness = 0.2;          // GGX Trowbridge-Reitz alpha = roughness (alpha^2 = roughness^2 in D, G, sampling)
    double specularWeight = 0.0;     // GGX mixture weight for specular lobe [0,1]

    // Bidirectional reflectance distribution f_r(wi, wo) [1/sr] for unit normal +z.
    // wi and wo point away from the surface (both z > 0).  SmoothFresnel is a delta
    // lobe and returns 0 from eval.
    double eval(const double wi[3], const double wo[3]) const;

    // Sample a reflected (hemisphere, wo.z > 0) direction for an incident direction d
    // pointing toward the surface (d.z < 0).  Returns the throughput weight W such
    // that the reflected radiance contribution is W * L_in(wo) for Lambertian and
    // smooth Fresnel (weight in [0,1]); for GGX the lobe is chosen with probability
    // specularWeight and the returned weight is f_r(wi,wo) cos theta_o / p_mix(wo)
    // where p_mix = ws p_GGX + (1-ws) cos theta_o/pi is the two-lobe mixture pdf
    // (unbiased estimator of the same integral as SurfaceBRDF::eval).
    double sample(const double d[3], double u1, double u2, double u3, double wo[3]) const;
};

struct MCScene {
    MediumGrid medium;
    std::vector<PhaseFunction> phases; // if empty or index out of range => isotropic
    SurfaceBRDF bottom;                // surface at z = 0
};

struct MCFluxOptions {
    double incidentDir[3] = {0.0, 0.0, -1.0}; // propagation direction of illumination (z < 0)
    bool diffuseIncident = false;             // sample Lambertian incidence instead of collimated
    int nPhotons = 100000;
    uint64_t seed = 0x9e3779b97f4a7c15ULL;
    int maxScatter = 512;
    bool useRussianRoulette = true;
    double rrThreshold = 0.02;
};

struct MCFluxResult {
    double reflectance = 0.0;
    double transmittance = 0.0;
    double absorptance = 0.0;
    double reflectanceStdErr = 0.0;
    double transmittanceStdErr = 0.0;
    long long nPhotons = 0;
    long long nScatterEvents = 0;
    long long nSurfaceReflections = 0;
    long long nRussianRouletteKills = 0;
    double energySum() const { return reflectance + transmittance + absorptance; }
};

// Forward photon Monte Carlo for hemispherical reflectance/transmittance/absorptance of
// the slab for collimated or diffuse illumination.  Weighted-albedo tracking, delta
// tracking for inhomogeneous grids, phase sampling, surface BRDF and Russian roulette.
MCFluxResult mcSlabFlux(const MCScene& scene, const MCFluxOptions& options);

struct MCRadianceOptions {
    int nSamples = 20000;
    uint64_t seed = 0xabcdef0123456789ULL;
    int maxDepth = 64;
    bool useNEE = true;
    bool useRussianRoulette = true;
    double rrThreshold = 0.05;
    double sunDir[3] = {0.0, 0.0, -1.0}; // propagation direction of sunlight (z < 0)
    double sunRadiance = 0.0;            // L_sun [W m^-2 sr^-1] along the collimated beam
    double backgroundRadiance = 0.0;     // isotropic radiance above z = lz
};

struct MCRadianceResult {
    double radiance = 0.0;
    double variance = 0.0;
    double stdErr = 0.0;
    long long samples = 0;
    long long scatterEvents = 0;
    long long neeContributions = 0;
    long long surfaceHits = 0;
    long long backgroundHits = 0;
    long long rrKills = 0;
};

// Backward path-tracing estimator of radiance arriving at point (x,y,z) from the
// direction traceDir (unit vector pointing from the point into the scene).  Includes
// next-event estimation to the collimated sun (with exact grid shadow transmittance),
// background radiance at the open top, bottom-surface BRDF, Russian roulette and
// unbiased weight tracking.
MCRadianceResult mcRadiance(const MCScene& scene, double x, double y, double z,
                            const double traceDir[3], const MCRadianceOptions& options);

} // namespace tl::phys::srt
