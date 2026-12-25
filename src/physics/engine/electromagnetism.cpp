#include "physics/engine/electromagnetism.h"
#include <algorithm>
#include <cmath>
#include <limits>

namespace tl::phys {

EMRegion emRegionForWavelengthM(double lambda) {
    if(lambda >= 1.0) return EMRegion::Radio;
    if(lambda >= 1e-3) return EMRegion::Microwave;
    if(lambda >= 1e-4) return EMRegion::Terahertz;
    if(lambda >= 750e-9) return EMRegion::Infrared;
    if(lambda >= 380e-9) return EMRegion::Visible;
    if(lambda >= 1e-8) return EMRegion::Ultraviolet;
    if(lambda >= 1e-11) return EMRegion::XRay;
    return EMRegion::Gamma;
}
const char* emRegionName(EMRegion r) {
    switch(r) {
        case EMRegion::Radio: return "radio";
        case EMRegion::Microwave: return "microwave";
        case EMRegion::Terahertz: return "terahertz";
        case EMRegion::Infrared: return "infrared";
        case EMRegion::Visible: return "visible";
        case EMRegion::Ultraviolet: return "ultraviolet";
        case EMRegion::XRay: return "xray";
        case EMRegion::Gamma: return "gamma";
    }
    return "unknown";
}
std::complex<double> complexPermittivity(double w, double epsInf,
                                         const std::vector<LorentzOscillator>& oscillators,
                                         double wp, double drudeGamma) {
    using cd = std::complex<double>;
    cd eps(epsInf, 0.0);
    for(const auto& o : oscillators) {
        double w0 = o.resonanceRadS;
        cd denom(w0*w0 - w*w, -w * o.dampingRadS);
        if(std::abs(denom) > 1e-30) eps += o.strength / denom;
    }
    if(wp > 0.0) {
        cd den(w*w, w * std::max(drudeGamma, 0.0));
        if(std::abs(den) > 1e-30) eps -= (wp*wp) / den;
    }
    return eps;
}
std::complex<double> complexRefractiveIndex(double omegaRadS, double epsInf,
                                            const std::vector<LorentzOscillator>& oscillators,
                                            double wp, double drudeGamma, double muRel) {
    std::complex<double> eps = complexPermittivity(omegaRadS, epsInf, oscillators, wp, drudeGamma);
    return std::sqrt(eps * muRel);
}
double speedOfLightInMaterial(double epsRel, double muRel) {
    return Constants::c / std::sqrt(std::max(epsRel * muRel, 1e-12));
}
double skinDepthM(double omegaRadS, double conductivitySpm, double muRel) {
    if(omegaRadS <= 0.0 || conductivitySpm <= 0.0) return std::numeric_limits<double>::infinity();
    return std::sqrt(2.0 / (omegaRadS * Constants::mu0 * std::max(muRel, 1e-9) * conductivitySpm));
}
double metalNormalReflectivity(double omegaRadS, double wp, double gamma) {
    auto eps = complexPermittivity(omegaRadS, 1.0, {}, wp, gamma);
    std::complex<double> n = std::sqrt(eps);
    std::complex<double> r = (std::complex<double>(1.0,0.0) - n) / (std::complex<double>(1.0,0.0) + n);
    return std::clamp(std::norm(r), 0.0, 1.0);
}
double absorptionCoefficientFromK(double omegaRadS, double kExt) {
    return 2.0 * std::max(kExt, 0.0) * omegaRadS / Constants::c;
}

// ---------------- FDTD 2D TEz ----------------
void FDTDGrid2D::init(int nx_, int ny_, double dx_, double courant) {
    nx = std::max(4, nx_); ny = std::max(4, ny_);
    dx = std::max(dx_, 1e-9);
    dt = courant * dx / (c0 * std::sqrt(2.0));
    size_t n = (size_t)nx * (size_t)ny;
    Hz.assign(n, 0.0); Ex.assign(n, 0.0); Ey.assign(n, 0.0);
    epsR.assign(n, 1.0); sigmaSpm.assign(n, 0.0); muR.assign(n, 1.0);
}
void FDTDGrid2D::setUniformMaterial(double epsRel, double sigma, double muRel) {
    std::fill(epsR.begin(), epsR.end(), epsRel);
    std::fill(sigmaSpm.begin(), sigmaSpm.end(), sigma);
    std::fill(muR.begin(), muR.end(), muRel);
}
void FDTDGrid2D::setCellMaterial(int i, int j, double epsRel, double sigma, double muRel) {
    if(i < 0 || j < 0 || i >= nx || j >= ny) return;
    size_t k = (size_t)j * nx + i;
    epsR[k] = epsRel; sigmaSpm[k] = sigma; muR[k] = muRel;
}
void FDTDGrid2D::addGaussianPulseEz(double cx, double cy, double amplitude, double wavelengthM, double widthM) {
    (void)wavelengthM;
    for(int j = 0; j < ny; j++) for(int i = 0; i < nx; i++) {
        double x = (double)i * dx, y = (double)j * dx;
        double r2 = (x-cx)*(x-cx) + (y-cy)*(y-cy);
        double w = std::max(widthM, dx);
        Hz[(size_t)j * nx + i] += amplitude * std::exp(-0.5 * r2 / (w*w));
    }
}
double FDTDGrid2D::totalEnergyJPerM() const {
    double e = 0.5 * Constants::eps0, h = 0.5 * Constants::mu0;
    for(size_t k = 0; k < Hz.size(); k++) {
        e += 0.5 * Constants::eps0 * epsR[k] * (Ex[k]*Ex[k] + Ey[k]*Ey[k]) * dx * dx;
        e += 0.5 * Constants::mu0 * muR[k] * Hz[k]*Hz[k] * dx * dx;
    }
    return e;
}
double FDTDGrid2D::poyntingMagnitudeAt(int i, int j) const {
    if(i < 0 || j < 0 || i >= nx || j >= ny) return 0.0;
    size_t k = (size_t)j * nx + i;
    // S = E x H; with H along z, Sx = -Ey*Hz, Sy = Ex*Hz
    double sx = -Ey[k] * Hz[k], sy = Ex[k] * Hz[k];
    return std::sqrt(sx*sx + sy*sy);
}
void FDTDGrid2D::step() {
    double invdx = 1.0 / dx;
    std::vector<double> hz2 = Hz, ex2 = Ex, ey2 = Ey;
    auto at = [&](const std::vector<double>& a, int i, int j)->double {
        i = std::clamp(i, 0, nx - 1); j = std::clamp(j, 0, ny - 1);
        return a[(size_t)j * nx + i];
    };
    for(int j = 0; j < ny; j++) for(int i = 0; i < nx; i++) {
        size_t k = (size_t)j * nx + i;
        double curlE = (at(Ex,i,j+1) - at(Ex,i,j)) * invdx - (at(Ey,i+1,j) - at(Ey,i,j)) * invdx;
        hz2[k] = Hz[k] + dt / (Constants::mu0 * std::max(muR[k], 1e-9)) * curlE;
    }
    for(int j = 0; j < ny; j++) for(int i = 0; i < nx; i++) {
        size_t k = (size_t)j * nx + i;
        double curlHz_x = (hz2[k] - at(hz2,i,j-1)) * invdx;
        double curlHz_y = (hz2[k] - at(hz2,i-1,j)) * invdx;
        double eps0e = Constants::eps0 * epsR[k];
        ex2[k] = Ex[k] + dt / std::max(eps0e, 1e-18) * (curlHz_x - sigmaSpm[k] * Ex[k]);
        ey2[k] = Ey[k] - dt / std::max(eps0e, 1e-18) * (curlHz_y + sigmaSpm[k] * Ey[k]);
    }
    if(pecBoundary) {
        for(int i = 0; i < nx; i++) { ex2[i] = ex2[(size_t)(ny-1)*nx + i] = 0.0; ey2[i] = ey2[(size_t)(ny-1)*nx+i] = 0.0; }
        for(int j = 0; j < ny; j++) { ex2[(size_t)j*nx] = ex2[(size_t)j*nx + nx-1] = 0.0; ey2[(size_t)j*nx] = ey2[(size_t)j*nx + nx - 1] = 0.0; }
    }
    Hz.swap(hz2); Ex.swap(ex2); Ey.swap(ey2);
}

// ---------------- Einstein relations / laser physics ----------------
EinsteinCoefficients einsteinAB(double freqHz, double degRatioG1OverG2) {
    EinsteinCoefficients e;
    double w = 2.0 * Constants::pi * std::max(freqHz, 1e-9);
    double ratioAB = Constants::hbar * w*w*w / (Constants::pi * Constants::pi * std::pow(Constants::c, 3.0)); // J s/m^3
    e.A21 = 1.0; // normalized; caller scales by actual A
    e.B21 = e.A21 / std::max(ratioAB, 1e-99);
    e.B12 = e.B21 / std::max(degRatioG1OverG2, 1e-12); // g1 B12 = g2 B21 -> B12 = (g2/g1) B21
    return e;
}
double laserGainPerM(const LaserMedium& m, double inversionDensityM3) {
    double deltaN = inversionDensityM3; // caller supplies effective inversion N2 - (g2/g1) N1
    return m.sigmaEmissionM2 * deltaN;
}
double cavityPhotonLifetimeS(const LaserCavity& c) {
    double lossRt = -std::log(std::max(c.mirrorReflectivityR1, 1e-9)) - std::log(std::max(c.mirrorReflectivityR2, 1e-9))
                  + 2.0 * std::max(c.internalLossPerM, 0.0) * c.lengthM;
    if(lossRt <= 1e-12) return 1e30;
    double roundTrip = 2.0 * c.lengthM / Constants::c;
    return roundTrip / lossRt;
}
double cavityThresholdGainPerM(const LaserCavity& c) {
    return std::max(c.internalLossPerM, 0.0)
         + (-std::log(std::max(c.mirrorReflectivityR1, 1e-9)) - std::log(std::max(c.mirrorReflectivityR2, 1e-9)))
           / (2.0 * std::max(c.lengthM, 1e-9));
}
double laserThresholdPumpDensity(const LaserMedium& m, const LaserCavity& c) {
    double gth = cavityThresholdGainPerM(c);
    double invTh = gth / std::max(m.sigmaEmissionM2, 1e-30);
    return invTh / std::max(m.upperLifetimeS, 1e-12);
}
void stepTwoLevelRates(TwoLevelRateState& s, const LaserMedium& m, const LaserCavity& c,
                       double pumpRateM3S, double dt, bool includeStimulatedEmission) {
    if(dt <= 0.0) return;
    s.N1 = std::max(0.0, s.N1); s.N2 = std::max(0.0, s.N2); s.photonDensityM3 = std::max(0.0, s.photonDensityM3);
    double Ntot = s.N1 + s.N2;
    double p1 = Ntot > 1e-12 ? s.N1 / Ntot : 0.0;
    double pump = std::max(pumpRateM3S, 0.0) * p1;
    double decay = s.N2 / std::max(m.upperLifetimeS, 1e-12);
    double inv = s.N2 - (m.degeneracyG2 / std::max(m.degeneracyG1, 1e-9)) * s.N1;
    double n = m.refractiveIndex > 1e-6 ? m.refractiveIndex : 1.0;
    double stim = 0.0;
    if(includeStimulatedEmission) {
        // stimulated rate per volume = c/n * sigmaE * inversion * photon_density
        stim = (Constants::c / n) * m.sigmaEmissionM2 * inv * s.photonDensityM3;
    }
    double tauC = cavityPhotonLifetimeS(c);
    double photonLoss = tauC < 1e29 ? s.photonDensityM3 / tauC : 0.0;
    double dN2 = dt * (pump - decay - stim);
    double dN1 = dt * (-pump + decay + stim);
    // spontaneous emission fraction beta_sp onto lasing mode (small); most escapes/other modes
    double betaSpont = 1e-4;
    double dPhi = dt * (stim - photonLoss + betaSpont * decay);
    s.N2 = std::max(0.0, s.N2 + dN2);
    s.N1 = std::max(0.0, s.N1 + dN1);
    double newTot = s.N1 + s.N2;
    if(Ntot > 1e-12 && newTot > 0.0) { s.N1 *= Ntot / newTot; s.N2 *= Ntot / newTot; }
    s.photonDensityM3 = std::max(0.0, s.photonDensityM3 + dPhi);
}
double laserOutputIntensityWm2(double photonDensityM3, double photonEnergyJ, double outCouplingFrac, double /*modeVolumeM3*/) {
    return std::max(0.0, photonDensityM3 * photonEnergyJ * Constants::c * std::clamp(outCouplingFrac, 0.0, 1.0));
}
double schawlowTownesLinewidthHz(double wavelengthM, double cavityPhotonLifetimeS, double outputPowerW) {
    double nu = Constants::c / std::max(wavelengthM, 1e-15);
    double dnuC = 1.0 / (2.0 * Constants::pi * std::max(cavityPhotonLifetimeS, 1e-15));
    return (Constants::pi * Constants::hPlanck * nu * dnuC * dnuC) / std::max(outputPowerW, 1e-30);
}
double gaussianRayleighRangeM(const GaussianBeam& b) {
    double n = std::max(b.refractiveIndex, 1e-6);
    return Constants::pi * b.waistRadiusM * b.waistRadiusM * n / std::max(b.wavelengthM, 1e-15);
}
double gaussianBeamRadiusM(const GaussianBeam& b, double zM) {
    double zR = gaussianRayleighRangeM(b);
    return b.waistRadiusM * std::sqrt(1.0 + (zM / std::max(zR, 1e-12)) * (zM / std::max(zR, 1e-12)));
}
double gaussianBeamIntensityWm2(const GaussianBeam& b, double zM, double radialM) {
    double w = gaussianBeamRadiusM(b, zM);
    return 2.0 * b.powerW / (Constants::pi * w * w) * std::exp(-2.0 * radialM * radialM / (w * w));
}
double gaussianFarFieldDivergenceRad(const GaussianBeam& b) {
    double n = std::max(b.refractiveIndex, 1e-6);
    return b.wavelengthM / (Constants::pi * n * std::max(b.waistRadiusM, 1e-12));
}
double gaussianPeakIntensityAtWaistWm2(const GaussianBeam& b) {
    return 2.0 * b.powerW / (Constants::pi * b.waistRadiusM * b.waistRadiusM);
}

} // namespace tl::phys
