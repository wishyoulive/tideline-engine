#pragma once
// Physics-engine optics: wave-particle duality of light, spectral media, scattering and
// radiative transfer. Engine-owned (no renderer/geo includes); renderer later consumes results.
#include "physics/universal.h"
#include <complex>
#include <vector>

namespace tl::phys {

// ---------------- Particle nature of light / photon interactions ----------------
double photonFrequencyHz(double wavelengthM);
double photonEnergyJ(double wavelengthM);
double photonMomentumKgMs(double wavelengthM);
double photonEnergyEv(double wavelengthM);
double radiationPressurePaIntensity(double intensityWm2, double reflectance = 0.0); // (1+R)I/c
double photoelectricMaxKEJ(double wavelengthM, double workFunctionEv); // 0 below threshold
struct ComptonResult { double lambdaPrimeM; double electronKEJ; double electronRecoilAngleRad; };
ComptonResult comptonScatter(double wavelengthM, double photonScatterAngleRad);
bool pairProductionAllowed(double photonEnergyJ, double nucleusChargeZ = 1.0); // E >= 2 me c^2 (+ recoil)
double photonFluxPerW(double wavelengthM); // photons/s per watt

// ---------------- Wave optics ----------------
double sellmeierRefractiveIndex(const std::vector<double>& B, const std::vector<double>& C, double lambdaUm);
double refractiveIndexWater(double wavelengthM);
double refractiveIndexQuartz(double wavelengthM);
double refractiveIndexAir(double wavelengthM);
double refractiveIndexSubstance(const SubstanceSpec& s, double wavelengthM); // measured for water/quartz/air, Lorentz-Lorenz generic
double fresnelReflectanceS(double n1, double n2, double thetaI); // power reflectance |r_s|^2 (TIR -> 1)
double fresnelReflectanceP(double n1, double n2, double thetaI);
double snellRefractionAngle(double n1, double n2, double thetaI); // NaN if TIR
double brewsterAngleRad(double n1, double n2);
double criticalAngleRad(double n1, double n2);
double thinFilmReflectanceNormal(double n1, double n2, double n3, double thicknessM, double lambdaM);
double doubleSlitIntensity(double thetaRad, double slitSeparationM, double slitWidthM, double lambdaM);
double rayleighCrossSectionM2(double wavelengthM, double polarizabilityVolumeA3);
struct MieResult { double qext, qsca, g; };
MieResult mieSphere(double radiusM, double wavelengthM, std::complex<double> relIndex, double mediumIndex = 1.0);

// ---------------- Spectral absorbing/scattering media ----------------
static const int OPTICS_BANDS = 7;
const double* opticsBandWavelengthsM(); // 400..700 nm
double waterAbsorptionCoeff(double wavelengthM); // measured effective pure-water absorption [1/m]
double waterScatteringCoeff(double wavelengthM); // pure-water molecular scattering [1/m]
struct BubbleOptics {
    double numberDensityM3 = 0.0;
    double radiusM = 0.0;
    double sigmaExtM2 = 0.0, sigmaScaM2 = 0.0, g = 0.0;
    double absorptionM_inv = 0.0, scatteringM_inv = 0.0, extinctionM_inv = 0.0;
};
// Bubble population optical properties derived from fluid-grid state (air thickness Gb, number Nb).
BubbleOptics bubblePopulationOptics(double gbAirThicknessM, double nbPerM2, double columnDepthM,
                                    double wavelengthM, double waterIndex = 1.333);
struct MediumOptics {
    double absorptionM_inv = 0.0; // a(lambda)
    double scatteringM_inv = 0.0; // b(lambda)
    double g = 0.0;               // mean scattering cosine
    double extinctionM_inv() const { return absorptionM_inv + scatteringM_inv; }
    double singleScatterAlbedo() const { double e = extinctionM_inv(); return e > 1e-30 ? scatteringM_inv / e : 0.0; }
};
MediumOptics waterMediumOptics(double wavelengthM, double clarity = 0.0, double chlConc = 0.0, double sedConc = 0.0);
MediumOptics applyBubbleLayer(const MediumOptics& base, const BubbleOptics& b);

// ---------------- Radiative transfer (two-stream Kubelka-Munk slab with background) ----------------
struct TwoStreamResult {
    double reflectance = 0.0;  // total diffuse reflectance (including background through slab)
    double transmittance = 0.0;// total diffuse transmittance
    double absorbed = 0.0;     // absorbed fraction (1 - R - T when no transmission loss)
};
TwoStreamResult twoStreamSlab(const MediumOptics& medium, double thicknessM, double backgroundReflectance = 0.0);

} // namespace tl::phys
