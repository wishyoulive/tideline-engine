#pragma once
// Engine-owned electromagnetism + coherent optics / laser physics (SI; no renderer/audio deps).
#include "physics/engine/optics.h"
#include <complex>
#include <string>
#include <vector>

namespace tl::phys {

// ---------------- Broadband EM spectrum / material dispersion ----------------
enum class EMRegion : uint8_t { Radio, Microwave, Terahertz, Infrared, Visible, Ultraviolet, XRay, Gamma };
EMRegion emRegionForWavelengthM(double wavelengthM);
const char* emRegionName(EMRegion r);
struct LorentzOscillator { double strength; double resonanceRadS; double dampingRadS; };
// Complex relative permittivity: eps_inf + sum S/(wr^2 - w^2 - i*w*g) - wp^2/(w^2 + i*w*gamma)
std::complex<double> complexPermittivity(double omegaRadS, double epsInf,
                                         const std::vector<LorentzOscillator>& oscillators,
                                         double plasmaFreqRadS = 0.0, double drudeGammaRadS = 0.0);
std::complex<double> complexRefractiveIndex(double omegaRadS, double epsInf,
                                            const std::vector<LorentzOscillator>& oscillators,
                                            double plasmaFreqRadS = 0.0, double drudeGammaRadS = 0.0,
                                            double muRel = 1.0);
double speedOfLightInMaterial(double epsRel, double muRel = 1.0);
double skinDepthM(double omegaRadS, double conductivitySpm, double muRel = 1.0);
double metalNormalReflectivity(double omegaRadS, double plasmaFreqRadS, double drudeGammaRadS = 0.0);
double absorptionCoefficientFromK(double omegaRadS, double kExtinction);

// ---------------- Maxwell FDTD (2D TEz Yee grid) ----------------
class FDTDGrid2D {
public:
    int nx = 0, ny = 0;
    double dx = 1e-3, dt = 0.0;
    double c0 = Constants::c;
    std::vector<double> Hz, Ex, Ey;
    std::vector<double> epsR, sigmaSpm, muR; // material arrays per cell
    bool pecBoundary = true;

    FDTDGrid2D() = default;
    void init(int nx_, int ny_, double dx_, double courant = 0.5);
    void setUniformMaterial(double epsRel, double sigma, double muRel = 1.0);
    void setCellMaterial(int i, int j, double epsRel, double sigma, double muRel = 1.0);
    void addGaussianPulseEz(double cx, double cy, double amplitude, double wavelengthM, double widthM);
    void step();
    double totalEnergyJPerM() const;
    double poyntingMagnitudeAt(int i, int j) const;
};

// ---------------- Coherent optics / lasers ----------------
struct EinsteinCoefficients { double A21; double B21; double B12; };
EinsteinCoefficients einsteinAB(double transitionFrequencyHz, double degeneracyRatioG1OverG2 = 1.0);
struct LaserMedium {
    double wavelengthM = 532e-9;
    double spontaneousRateA = 1.0e8;   // 1/s
    double sigmaEmissionM2 = 1.0e-20;  // stimulated emission cross-section
    double sigmaAbsorptionM2 = 1.0e-20;
    double upperLifetimeS = 1.0e-8;
    double degeneracyG1 = 1.0, degeneracyG2 = 1.0;
    double refractiveIndex = 1.0;
};
double laserGainPerM(const LaserMedium& m, double inversionDensityM3); // sigmaE*(N2 - g2/g1*N1)
struct LaserCavity {
    double lengthM = 0.3;
    double mirrorReflectivityR1 = 0.99, mirrorReflectivityR2 = 0.95;
    double internalLossPerM = 0.1;
    double modeWavelengthM = 532e-9;
};
double cavityPhotonLifetimeS(const LaserCavity& c);
double cavityThresholdGainPerM(const LaserCavity& c);
double laserThresholdPumpDensity(const LaserMedium& m, const LaserCavity& c);
struct TwoLevelRateState { double N1 = 0.0, N2 = 0.0; double photonDensityM3 = 0.0; };
void stepTwoLevelRates(TwoLevelRateState& s, const LaserMedium& m, const LaserCavity& c,
                       double pumpRateM3S, double dt, bool includeStimulatedEmission = true);
double laserOutputIntensityWm2(double photonDensityM3, double photonEnergyJ, double outCouplingFrac, double modeVolumeM3);
double schawlowTownesLinewidthHz(double wavelengthM, double cavityPhotonLifetimeS, double outputPowerW);

// Coherent Gaussian beam (paraxial TEM00)
struct GaussianBeam { double wavelengthM = 532e-9, waistRadiusM = 1e-3, powerW = 0.01, refractiveIndex = 1.0; };
double gaussianRayleighRangeM(const GaussianBeam& b);
double gaussianBeamRadiusM(const GaussianBeam& b, double zM);
double gaussianBeamIntensityWm2(const GaussianBeam& b, double zM, double radialM);
double gaussianFarFieldDivergenceRad(const GaussianBeam& b);
double gaussianPeakIntensityAtWaistWm2(const GaussianBeam& b);

} // namespace tl::phys
