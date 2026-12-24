#include "physics/engine/optics.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <complex>

namespace tl::phys {

// ---------------- Particle nature of light ----------------
double photonFrequencyHz(double wavelengthM) { return Constants::c / std::max(wavelengthM, 1e-15); }
double photonEnergyJ(double wavelengthM) { return Constants::hPlanck * photonFrequencyHz(wavelengthM); }
double photonMomentumKgMs(double wavelengthM) { return Constants::hPlanck / std::max(wavelengthM, 1e-15); }
double photonEnergyEv(double wavelengthM) { return photonEnergyJ(wavelengthM) / Constants::eV; }
double radiationPressurePaIntensity(double intensityWm2, double reflectance) {
    return intensityWm2 * (1.0 + reflectance) / Constants::c;
}
double photoelectricMaxKEJ(double wavelengthM, double workFunctionEv) {
    double E = photonEnergyJ(wavelengthM);
    double W = std::max(0.0, workFunctionEv) * Constants::eV;
    return E > W ? E - W : 0.0;
}
ComptonResult comptonScatter(double wavelengthM, double theta) {
    const double lambdaC = Constants::hPlanck / (Constants::me * Constants::c); // 2.42631 pm
    ComptonResult r;
    double oneMinusCos = 1.0 - std::cos(theta);
    r.lambdaPrimeM = wavelengthM + lambdaC * oneMinusCos;
    double E0 = photonEnergyJ(wavelengthM), E1 = photonEnergyJ(r.lambdaPrimeM);
    r.electronKEJ = std::max(0.0, E0 - E1);
    // electron momentum = p0 - p1; angle relative to incoming photon direction
    double p0 = photonMomentumKgMs(wavelengthM), p1 = photonMomentumKgMs(r.lambdaPrimeM);
    double px = p1 * std::cos(theta), py = p1 * std::sin(theta);
    double ex = p0 - px, ey = -py;
    r.electronRecoilAngleRad = std::atan2(ey, ex);
    return r;
}
bool pairProductionAllowed(double photonEnergyJ, double /*Z*/) {
    const double threshold = 2.0 * Constants::me * Constants::c * Constants::c;
    return photonEnergyJ >= threshold;
}
double photonFluxPerW(double wavelengthM) { return 1.0 / photonEnergyJ(wavelengthM); }

// ---------------- Dispersion / refractive index ----------------
double sellmeierRefractiveIndex(const std::vector<double>& B, const std::vector<double>& C, double lambdaUm) {
    double l2 = lambdaUm * lambdaUm, n2 = 1.0;
    for(size_t i = 0; i < std::min(B.size(), C.size()); i++) n2 += B[i] * l2 / (l2 - C[i] * C[i]);
    return std::sqrt(std::max(1.0, n2));
}
double refractiveIndexWater(double wavelengthM) {
    // Daimon & Masumura (2007) visible/NIR Sellmeier, wavelength in micrometres
    double um = wavelengthM * 1e6;
    double l2 = um * um;
    double n2 = 1.0 + 0.75831 * l2 / (l2 - 0.01007) + 0.08495 * l2 / (l2 - 8.91377);
    return std::sqrt(std::max(1.0, n2));
}
double refractiveIndexQuartz(double wavelengthM) {
    const std::vector<double> B = {0.6961663, 0.4079426, 0.8974794};
    const std::vector<double> C = {0.0684043, 0.1162414, 9.896161};
    return sellmeierRefractiveIndex(B, C, wavelengthM * 1e6);
}
double refractiveIndexAir(double wavelengthM) {
    double um = wavelengthM * 1e6;
    return 1.0 + 2.765e-4 * (1.0 + 0.0054 / (um * um));
}
double refractiveIndexSubstance(const SubstanceSpec& s, double wavelengthM) {
    if(s.name.find("water") != std::string::npos) return refractiveIndexWater(wavelengthM);
    if(s.name.find("quartz") != std::string::npos || s.name.find("sand") != std::string::npos || s.name.find("silica") != std::string::npos)
        return refractiveIndexQuartz(wavelengthM);
    if(s.name.find("air") != std::string::npos) return refractiveIndexAir(wavelengthM);
    // Lorentz-Lorenz from atomic number density and mean polarizability volume
    double alphaM3 = std::max(s.polarizabilityA3, 0.01) * 1e-30;
    double LL = std::max(0.0, s.numberDensity * alphaM3 / 3.0); // n*4pi*alpha/(3*4pi eps0)
    if(LL >= 0.99) LL = 0.99;
    double n2 = (1.0 + 2.0 * LL) / (1.0 - LL);
    return std::clamp(std::sqrt(std::max(1.0, n2)), 1.0, 4.0);
}

// ---------------- Wave optics ----------------
double fresnelReflectanceS(double n1, double n2, double thetaI) {
    double ci = std::cos(thetaI), si = std::sin(thetaI);
    double sinT2 = (n1 / n2) * (n1 / n2) * si * si;
    if(sinT2 >= 1.0) return 1.0;
    double ct = std::sqrt(1.0 - sinT2);
    double rs = (n1 * ci - n2 * ct) / (n1 * ci + n2 * ct);
    return rs * rs;
}
double fresnelReflectanceP(double n1, double n2, double thetaI) {
    double ci = std::cos(thetaI), si = std::sin(thetaI);
    double sinT2 = (n1 / n2) * (n1 / n2) * si * si;
    if(sinT2 >= 1.0) return 1.0;
    double ct = std::sqrt(1.0 - sinT2);
    double rp = (n2 * ci - n1 * ct) / (n2 * ci + n1 * ct);
    return rp * rp;
}
double snellRefractionAngle(double n1, double n2, double thetaI) {
    double s = (n1 / std::max(n2, 1e-9)) * std::sin(thetaI);
    if(std::fabs(s) > 1.0) return std::numeric_limits<double>::quiet_NaN();
    return std::asin(s);
}
double brewsterAngleRad(double n1, double n2) { return std::atan2(n2, n1); }
double criticalAngleRad(double n1, double n2) {
    if(n1 <= n2) return std::numeric_limits<double>::quiet_NaN();
    return std::asin(n2 / n1);
}
double thinFilmReflectanceNormal(double n1, double n2, double n3, double thicknessM, double lambdaM) {
    double r12 = (n1 - n2) / (n1 + n2), r23 = (n2 - n3) / (n2 + n3);
    double delta = 2.0 * Constants::pi * n2 * thicknessM / std::max(lambdaM, 1e-15);
    double c = std::cos(2.0 * delta);
    double num = r12*r12 + r23*r23 + 2.0*r12*r23*c;
    double den = 1.0 + r12*r12*r23*r23 + 2.0*r12*r23*c;
    return std::clamp(num / std::max(den, 1e-15), 0.0, 1.0);
}
double doubleSlitIntensity(double thetaRad, double slitSeparationM, double slitWidthM, double lambdaM) {
    double k = Constants::pi / std::max(lambdaM, 1e-15);
    double s = std::sin(thetaRad);
    double interference = std::pow(std::cos(k * slitSeparationM * s), 2.0);
    double u = k * slitWidthM * s;
    double env = std::fabs(u) < 1e-9 ? 1.0 : std::pow(std::sin(u) / u, 2.0);
    return interference * env;
}
double rayleighCrossSectionM2(double wavelengthM, double polarizabilityVolumeA3) {
    double k = 2.0 * Constants::pi / std::max(wavelengthM, 1e-15);
    double alphaVol = std::max(polarizabilityVolumeA3, 0.0) * 1e-30;
    return (8.0 * Constants::pi / 3.0) * std::pow(k, 4.0) * alphaVol * alphaVol;
}

// Mie scattering for a homogeneous sphere in a non-absorbing medium (Bohren-Huffman).
MieResult mieSphere(double radiusM, double wavelengthM, std::complex<double> relIndex, double mediumIndex) {
    using cd = std::complex<double>;
    MieResult r{0,0,0};
    if(radiusM <= 0.0 || wavelengthM <= 0.0) return r;
    double x = 2.0 * Constants::pi * radiusM * mediumIndex / wavelengthM;
    cd m = relIndex / std::max(mediumIndex, 1e-9);
    if(x > 140.0) {
        // Geometric-optics / anomalous-diffraction limiting regime: extinction paradox Qext -> 2.
        double refl = std::norm((m - cd(1.0,0.0)) / (m + cd(1.0,0.0))); // normal-incidence-ish Fresnel
        r.qext = 2.0;
        r.qsca = std::min(2.0, 2.0 * (1.0 - 0.5 * refl));
        r.g = 0.78;
        return r;
    }
    int nmax = std::max(3, (int)std::floor(x + 4.0 * std::cbrt(x) + 2.0));
    if(nmax > 180) nmax = 180;
    cd z = m * x;
    std::vector<cd> D((size_t)nmax + 1, cd(0.0,0.0));
    D[nmax] = cd(0.0,0.0);
    for(int n = nmax; n >= 1; n--) D[n-1] = cd((double)n, 0.0) / z - cd(1.0,0.0) / (D[n] + cd((double)n, 0.0) / z);
    std::vector<double> psi(nmax + 2), chi(nmax + 2);
    psi[0] = std::sin(x); psi[1] = std::sin(x) / x - std::cos(x);
    chi[0] = std::cos(x); chi[1] = std::cos(x) / x + std::sin(x);
    std::vector<cd> an(nmax + 1), bn(nmax + 1);
    double qext = 0.0, qsca = 0.0, gsum = 0.0;
    for(int n = 1; n <= nmax; n++) {
        if(n >= 2) {
            psi[n] = (double)(2*n - 1) / x * psi[n-1] - psi[n-2];
            chi[n] = (double)(2*n - 1) / x * chi[n-1] - chi[n-2];
        }
        cd xi_n(psi[n], -chi[n]), xi_nm1(psi[n-1], -chi[n-1]);
        cd termA = D[n] / m + cd((double)n / x, 0.0);
        cd termB = m * D[n] + cd((double)n / x, 0.0);
        an[n] = (termA * psi[n] - psi[n-1]) / (termA * xi_n - xi_nm1);
        bn[n] = (termB * psi[n] - psi[n-1]) / (termB * xi_n - xi_nm1);
        double an2 = std::norm(an[n]), bn2 = std::norm(bn[n]);
        qext += (2*n + 1) * (an[n].real() + bn[n].real());
        qsca += (2*n + 1) * (an2 + bn2);
        if(n > 1) {
            gsum += ((double)n * (n - 1) / (n + 0.5)) * (an[n].real() * an[n-1].real() + an[n].imag() * an[n-1].imag()
                                                           + bn[n].real() * bn[n-1].real() + bn[n].imag() * bn[n-1].imag());
        }
    }
    // Bohren-Huffman asymmetry expression using cross terms requires a_n b_n^* pairing:
    // recompute standard g formula from stored an,bn and derivatives relation approximations:
    double gnum = 0.0, gden = 0.0;
    for(int n = 1; n <= nmax; n++) {
        double w = (double)(2*n + 1);
        double qn = std::norm(an[n]) + std::norm(bn[n]);
        gden += w * qn;
        if(n < nmax) {
            double nn = (double)n * ((double)n + 2.0) / ((double)n + 1.0);
            double re = an[n].real() * an[n+1].real() + an[n].imag() * an[n+1].imag()
                      + bn[n].real() * bn[n+1].real() + bn[n].imag() * bn[n+1].imag();
            gnum += nn * re;
        }
        double reab = an[n].real() * bn[n].real() + an[n].imag() * bn[n].imag();
        gnum += ((double)(2*n + 1) / ((double)n * ((double)n + 1.0))) * reab;
    }
    (void)gsum;
    r.qext = 2.0 / (x * x) * qext;
    r.qsca = 2.0 / (x * x) * qsca;
    r.g = gden > 1e-20 ? std::clamp(4.0 / (x * x) * gnum / std::max(r.qsca, 1e-20), -0.99, 0.99) : 0.0;
    return r;
}

// ---------------- Spectral media ----------------
static const double BAND_LAMBDA[OPTICS_BANDS] = {400e-9, 450e-9, 500e-9, 550e-9, 600e-9, 650e-9, 700e-9};
const double* opticsBandWavelengthsM() { return BAND_LAMBDA; }
static const double WATER_ABS[OPTICS_BANDS] = {0.0069, 0.0100, 0.0250, 0.0600, 0.2250, 0.3400, 0.6200};
double waterAbsorptionCoeff(double wavelengthM) {
    double nm = wavelengthM * 1e9;
    if(nm <= BAND_LAMBDA[0]*1e9) return WATER_ABS[0];
    for(int i = 0; i < OPTICS_BANDS - 1; i++) {
        double a0 = BAND_LAMBDA[i]*1e9, a1 = BAND_LAMBDA[i+1]*1e9;
        if(nm <= a1) { double t = (nm - a0) / (a1 - a0); return WATER_ABS[i]*(1-t) + WATER_ABS[i+1]*t; }
    }
    return WATER_ABS[OPTICS_BANDS - 1];
}
double waterScatteringCoeff(double wavelengthM) {
    return 0.0014 * std::pow(550e-9 / std::max(wavelengthM, 1e-12), 4.32);
}
BubbleOptics bubblePopulationOptics(double gbAirThicknessM, double nbPerM2, double columnDepthM,
                                    double wavelengthM, double waterIndex) {
    BubbleOptics b;
    if(gbAirThicknessM <= 1e-14 || nbPerM2 <= 1e-9) return b;
    double depth = std::max(columnDepthM, 1e-3);
    double radius = std::cbrt(3.0 * gbAirThicknessM / (4.0 * 3.141592653589793 * nbPerM2));
    b.radiusM = std::clamp(radius, 5e-6, 4e-3);
    b.numberDensityM3 = nbPerM2 / depth;
    MieResult m = mieSphere(b.radiusM, wavelengthM, std::complex<double>(1.0, 0.0), waterIndex);
    double area = Constants::pi * b.radiusM * b.radiusM;
    b.sigmaExtM2 = m.qext * area;
    b.sigmaScaM2 = m.qsca * area;
    b.g = m.g;
    b.extinctionM_inv = b.numberDensityM3 * b.sigmaExtM2;
    b.scatteringM_inv = b.numberDensityM3 * b.sigmaScaM2;
    b.absorptionM_inv = std::max(0.0, b.extinctionM_inv - b.scatteringM_inv);
    return b;
}
MediumOptics waterMediumOptics(double wavelengthM, double clarity, double chlConc, double sedConc) {
    MediumOptics m;
    m.absorptionM_inv = waterAbsorptionCoeff(wavelengthM);
    double nm = wavelengthM * 1e9;
    // chlorophyll-a Soret/Q bands, suspended sediment broad scattering/absorption
    double chlShape = 0.75 * std::exp(-std::pow((nm - 438.0) / 26.0, 2.0)) + 0.55 * std::exp(-std::pow((nm - 675.0) / 22.0, 2.0));
    m.absorptionM_inv += 0.20 * std::max(0.0, chlConc) * chlShape + 0.10 * std::max(0.0, sedConc) * std::exp(-std::pow((nm - 550.0) / 95.0, 2.0));
    double bp = 0.006 + 0.012 * std::max(0.0, clarity) + 0.020 * std::max(0.0, sedConc);
    m.scatteringM_inv = waterScatteringCoeff(wavelengthM) + bp * std::pow(550.0 / std::max(nm, 1.0), 0.6);
    m.g = 0.75;
    return m;
}
MediumOptics applyBubbleLayer(const MediumOptics& base, const BubbleOptics& b) {
    MediumOptics m = base;
    m.absorptionM_inv += b.absorptionM_inv;
    double btot = base.scatteringM_inv + b.scatteringM_inv;
    if(btot > 1e-30) m.g = (base.scatteringM_inv * base.g + b.scatteringM_inv * b.g) / btot;
    m.scatteringM_inv = btot;
    return m;
}

// ---------------- Radiative transfer (two-stream Kubelka-Munk) ----------------
TwoStreamResult twoStreamSlab(const MediumOptics& medium, double thicknessM, double backgroundReflectance) {
    TwoStreamResult out;
    double L = std::max(0.0, thicknessM), a = std::max(0.0, medium.absorptionM_inv), b = std::max(0.0, medium.scatteringM_inv);
    double g = std::clamp(medium.g, -0.99, 0.99);
    double K = 2.0 * a;
    double S = 0.75 * b * (1.0 - g);
    double Rg = std::clamp(backgroundReflectance, 0.0, 1.0);
    if(S <= 1e-12) {
        double T = std::exp(-K * L);
        out.reflectance = Rg * T * T;
        out.transmittance = T * (1.0 - Rg);
        out.absorbed = std::max(0.0, 1.0 - out.reflectance - out.transmittance - Rg * (1.0 - T) * 0.0);
    } else if(K <= 1e-12) {
        double R = S * L / (1.0 + S * L);
        double T = 1.0 / (1.0 + S * L);
        double denom = std::max(1.0 - R * Rg, 1e-12);
        out.reflectance = R + T * T * Rg / denom;
        out.transmittance = T * (1.0 - Rg) / denom;
        out.absorbed = 0.0;
    } else {
        double ak = 1.0 + K / S;
        double bk = std::sqrt(std::max(ak * ak - 1.0, 0.0));
        double tau = bk * S * L;
        double sh = std::sinh(tau), ch = std::cosh(tau);
        double den = ak * sh + bk * ch;
        double R = den > 1e-30 ? sh / den : 0.0;
        double T = den > 1e-30 ? bk / den : 0.0;
        double denom = std::max(1.0 - R * Rg, 1e-12);
        double Rtot = R + T * T * Rg / denom;
        double Ttot = T * (1.0 - Rg) / denom;
        out.reflectance = Rtot;
        out.transmittance = Ttot;
        out.absorbed = std::clamp(1.0 - Rtot - Ttot, 0.0, 1.0);
    }
    return out;
}

} // namespace tl::phys
