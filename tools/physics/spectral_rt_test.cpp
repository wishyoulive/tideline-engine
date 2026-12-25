#include "physics/engine/spectral_rt.h"
#include <cmath>
#include <cstdio>
#include <vector>
#include <algorithm>

using namespace tl::phys::srt;
static int fails = 0, passes = 0;
static void ck(bool ok, const char* name, const char* detail) {
    printf("[%s] %s | %s\n", ok ? "PASS" : "FAIL", name, detail);
    if (ok) passes++; else fails++;
}
static bool rel(double a, double b, double tol) {
    return std::fabs(a - b) <= std::fabs(b) * tol + 1e-30;
}
static bool absd(double a, double b, double tol) { return std::fabs(a - b) <= tol; }
static double deg(double r) { return r * 180.0 / kPi; }
static double rad(double d) { return d * kPi / 180.0; }

// Gauss-Legendre nodes/weights on [-1,1].
static void gaussLegendre(int n, std::vector<double>& x, std::vector<double>& w) {
    x.resize(static_cast<size_t>(n));
    w.resize(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        double z = std::cos(kPi * (i + 0.75) / (n + 0.5));
        for (int it = 0; it < 100; ++it) {
            double p0 = 1.0, p1 = z;
            for (int k = 2; k <= n; ++k) {
                double p2 = ((2.0 * k - 1.0) * z * p1 - (k - 1.0) * p0) / k;
                p0 = p1; p1 = p2;
            }
            double dp = n * (z * p1 - p0) / (z * z - 1.0);
            double dz = p1 / dp;
            z -= dz;
            if (std::fabs(dz) < 1e-15) break;
        }
        double p0 = 1.0, p1 = z;
        for (int k = 2; k <= n; ++k) {
            double p2 = ((2.0 * k - 1.0) * z * p1 - (k - 1.0) * p0) / k;
            p0 = p1; p1 = p2;
        }
        double dp = n * (z * p1 - p0) / (z * z - 1.0);
        x[static_cast<size_t>(i)] = z;
        w[static_cast<size_t>(i)] = 2.0 / ((1.0 - z * z) * dp * dp);
    }
}

// Independent quadrature of the directional-hemispherical reflectance
// R(wi) = integral_{hemisphere} f_r(wi,wo) cos(theta_o) dOmega using eval().
static double brdfHemisphericalReflectance(const SurfaceBRDF& b, const double wi[3]) {
    const int nMu = 128, nPhi = 192;
    std::vector<double> gx, gw;
    gaussLegendre(nMu, gx, gw);
    double sum = 0.0;
    for (int i = 0; i < nMu; ++i) {
        double mu = 0.5 * (gx[static_cast<size_t>(i)] + 1.0);
        double wmu = 0.5 * gw[static_cast<size_t>(i)];
        double s = std::sqrt(std::max(0.0, 1.0 - mu * mu));
        for (int j = 0; j < nPhi; ++j) {
            double phi = 2.0 * kPi * (j + 0.5) / nPhi;
            double wo[3] = {s * std::cos(phi), s * std::sin(phi), mu};
            sum += wmu * (2.0 * kPi / nPhi) * b.eval(wi, wo) * mu;
        }
    }
    return sum;
}

// Independent single-stack Airy recursion (Brehmer/Abeles amplitude form) in the
// same Fresnel convention as fresnelComplex: layers[0] adjacent to incident medium,
// r_p = (n_j cos_i - n_i cos_j)/(n_j cos_i + n_i cos_j), forward phase exp(+i beta)
// with beta = 2 pi n ct d / lambda for n = n + i k (exp(-i omega t)).
static cplx testCosTheta(cplx n0, cplx nj, double sin0) {
    cplx sn = n0 * sin0 / nj;
    cplx ct = std::sqrt(cplx(1.0, 0.0) - sn * sn);
    cplx kz = nj * ct;
    if (kz.imag() < 0.0 || (kz.imag() == 0.0 && kz.real() < 0.0)) ct = -ct;
    return ct;
}
static void airyStackReference(cplx nInc, const std::vector<ThinFilmLayer>& layers, cplx nSub,
                               double thetaI, double lamM, cplx& rs, cplx& rp) {
    double sin0 = std::sin(thetaI);
    int N = static_cast<int>(layers.size());
    std::vector<cplx> ns;
    ns.reserve(static_cast<size_t>(N) + 2);
    ns.push_back(nInc);
    for (const ThinFilmLayer& l : layers) ns.push_back(l.n);
    ns.push_back(nSub);
    std::vector<cplx> ct(ns.size());
    ct[0] = cplx(std::cos(thetaI), 0.0);
    for (size_t j = 1; j < ns.size(); ++j) ct[j] = testCosTheta(nInc, ns[j], sin0);
    auto coeff = [&](int i, int j, bool isP) -> cplx {
        cplx ni = ns[static_cast<size_t>(i)], nj = ns[static_cast<size_t>(j)];
        cplx cti = ct[static_cast<size_t>(i)], ctj = ct[static_cast<size_t>(j)];
        if (!isP) return (ni * cti - nj * ctj) / (ni * cti + nj * ctj);
        return (nj * cti - ni * ctj) / (nj * cti + ni * ctj);
    };
    auto evalPol = [&](bool isP) -> cplx {
        cplx r = coeff(N, N + 1, isP);
        for (int j = N - 1; j >= 0; --j) {
            cplx beta = (2.0 * kPi * ns[static_cast<size_t>(j + 1)] *
                         ct[static_cast<size_t>(j + 1)] * layers[static_cast<size_t>(j)].thicknessM) / lamM;
            cplx e = std::exp(cplx(0.0, 2.0) * beta);
            cplx rtop = coeff(j, j + 1, isP);
            r = (rtop + r * e) / (1.0 + rtop * r * e);
        }
        return r;
    };
    rs = evalPol(false);
    rp = evalPol(true);
}

int main() {
    // ================= CIE 1931 colourimetry =================
    {
        const CIECMF* t = cie1931Table();
        double sx = 0, sy = 0, sz = 0;
        for (int i = 0; i < cie1931Count(); ++i) { sx += t[i].xbar; sy += t[i].ybar; sz += t[i].zbar; }
        printf("[cie] sums xbar=%.6f ybar=%.6f zbar=%.6f count=%d\n", sx, sy, sz, cie1931Count());
        ck(cie1931Count() == 81 && std::fabs(t[0].lambdaNm - 380.0) < 1e-9 && std::fabs(t[80].lambdaNm - 780.0) < 1e-9,
           "cie_table_380_780_5nm", "81 entries");
        ck(rel(sx, sy, 1e-3) && rel(sx, sz, 1e-3), "cie_equal_energy_sums", "sums equal => white x=y=1/3");
        XYZ w = cieXYZEqualEnergy();
        double wx, wy; xyzToChromaticity(w, wx, wy);
        printf("[cie] equal-energy white xy=(%.5f,%.5f)\n", wx, wy);
        ck(absd(wx, 1.0 / 3.0, 1e-3) && absd(wy, 1.0 / 3.0, 1e-3), "cie_white_point", "x=y=1/3");
        // monochromatic 550 nm
        std::vector<double> l1 = {550e-9}, r1 = {1.0};
        XYZ m550 = cieXYZFromSpectrum(l1, r1);
        double mx, my; xyzToChromaticity(m550, mx, my);
        printf("[cie] 550nm xy=(%.5f,%.5f)\n", mx, my);
        ck(absd(mx, 0.3016, 0.005) && absd(my, 0.6923, 0.005), "cie_550nm_chromaticity", "measured table x=0.3016 y=0.6923");
        XYZ bbA = cieXYZBlackbody(2856.0), bbD = cieXYZBlackbody(6500.0);
        double ax, ay, dx, dy; xyzToChromaticity(bbA, ax, ay); xyzToChromaticity(bbD, dx, dy);
        printf("[cie] BB2856 xy=(%.5f,%.5f) BB6500 xy=(%.5f,%.5f)\n", ax, ay, dx, dy);
        ck(absd(ax, 0.4476, 0.004) && absd(ay, 0.4074, 0.004), "cie_illuminantA_2856K", "x=0.4476 y=0.4074");
        ck(absd(dx, 0.3135, 0.004) && absd(dy, 0.3237, 0.004), "cie_daylight_6500K", "x~0.3135 y~0.3237");
        XYZ b1 = cieXYZBlackbody(1500.0), b2 = cieXYZBlackbody(20000.0);
        double x1, y1, x2, y2; xyzToChromaticity(b1, x1, y1); xyzToChromaticity(b2, x2, y2);
        ck(x1 > dx && dx > x2 && y1 > dy, "cie_blackbody_temperature_order", "cooler is redder");
        // Planck peak wavelength: Wien 2897.77 um K / T
        double lamPeak = 2.897771955e-3 / 5800.0;
        double bL = planckSpectralRadiance(lamPeak * 0.95, 5800.0), bC = planckSpectralRadiance(lamPeak, 5800.0), bR = planckSpectralRadiance(lamPeak * 1.05, 5800.0);
        ck(bC > bL && bC > bR, "planck_wien_peak", "B_lambda max near Wien wavelength");
        // Physical spectra through measured tables + CIE integration
        {
            std::vector<double> lamW, radW, lamAu, radAu;
            for (int nm = 380; nm <= 780; nm += 2) {
                double l = nm * 1e-9;
                lamW.push_back(l);
                OpticalConstants oc = refractiveIndex(Material::Water, l);
                double alpha = 4.0 * kPi * oc.k / l;
                radW.push_back(std::exp(-alpha * 1.0)); // 1 m pure water
                double R = fresnelComplex(cplx(1, 0), complexRefractiveIndex(Material::Gold, l), 0.0).Runpolarized;
                if (nm <= 700) { lamAu.push_back(l); radAu.push_back(R); }
            }
            XYZ wxyz = cieXYZFromSpectrum(lamW, radW);
            double wx2, wy2; xyzToChromaticity(wxyz, wx2, wy2);
            XYZ auxyz = cieXYZFromSpectrum(lamAu, radAu);
            double ax2, ay2; xyzToChromaticity(auxyz, ax2, ay2);
            printf("[cie] water-1m transmitted xy=(%.4f,%.4f) | gold reflected xy=(%.4f,%.4f)\n", wx2, wy2, ax2, ay2);
            ck(wx2 < 0.32 && wy2 > 0.32, "cie_water_transmission_blue_shift", "red absorbed, blue-green transmitted");
            ck(ax2 > 0.38 && ay2 > 0.36, "cie_gold_reflectance_yellow", "measured Au n,k gives yellow metal");
        }
    }

    // ================= measured optical constants =================
    {
        bool inRange = false;
        OpticalConstants w550 = refractiveIndexChecked(Material::Water, 550e-9, inRange);
        printf("[nk] water 550nm inRange=%d n=%.5f k=%.3e\n", inRange, w550.n, w550.k);
        ck(inRange, "nk_water_range", "550nm inside measured table");
        OpticalConstants w589 = refractiveIndex(Material::Water, 589.3e-9);
        ck(absd(w589.n, 1.3336, 0.001) && w589.k < 1e-6, "nk_water_589nm", "n=1.3336 k<1e-6");
        OpticalConstants w1450 = refractiveIndex(Material::Water, 1450e-9);
        OpticalConstants w3000 = refractiveIndex(Material::Water, 3000e-9);
        printf("[nk] water k(1450nm)=%.3e k(3000nm)=%.3f\n", w1450.k, w3000.k);
        ck(w1450.k > 1e-4 && w1450.k < 1e-2 && w3000.k > 0.1, "nk_water_IR_absorption", "vibrational bands");
        // Absorption coefficient from k: alpha = 4 pi k / lambda at 550 nm matches measured ~0.06 /m
        double alpha550 = 4.0 * kPi * w550.k / 550e-9;
        printf("[nk] water alpha(550nm from k)=%.4f 1/m\n", alpha550);
        ck(alpha550 > 0.02 && alpha550 < 0.12, "nk_water_alpha_consistent", "pure water ~0.06 /m at 550nm");
        bool outFlag = true;
        refractiveIndexChecked(Material::Water, 100e-9, outFlag);
        ck(!outFlag, "nk_range_flag_outside", "100nm outside water table flagged");
        OpticalConstants ice = refractiveIndex(Material::Ice, 589.3e-9);
        OpticalConstants quartz = refractiveIndex(Material::Quartz, 589.3e-9);
        OpticalConstants q10 = refractiveIndex(Material::Quartz, 10.0e-6);
        OpticalConstants air = refractiveIndex(Material::Air, 589.3e-9);
        printf("[nk] ice n=%.5f | quartz n=%.5f | quartz IR10 n=%.3f k=%.3f | air n=%.7f\n", ice.n, quartz.n, q10.n, q10.k, air.n);
        ck(absd(ice.n, 1.3097, 0.001) && absd(quartz.n, 1.4585, 0.002), "nk_ice_quartz_visible", "ice 1.3097 quartz 1.4585");
        ck(q10.n > 2.0 && q10.k > 0.2, "nk_quartz_reststrahlen", "10um phonon band high n,k");
        ck(absd(air.n, 1.000277, 2e-5), "nk_air_589nm", "n=1.000277");
        OpticalConstants gold = refractiveIndex(Material::Gold, 550e-9);
        OpticalConstants gold10 = refractiveIndex(Material::Gold, 10e-6);
        printf("[nk] gold 550nm n=%.3f k=%.3f | 10um n=%.2f k=%.2f\n", gold.n, gold.k, gold10.n, gold10.k);
        ck(absd(gold.n, 0.43, 0.08) && absd(gold.k, 2.46, 0.2), "nk_gold_visible", "Johnson-Christy 550nm");
        ck(gold10.n > 8.0 && gold10.k > 50.0, "nk_gold_MWIR_drude", "10um high n,k");
        OpticalConstants al = refractiveIndex(Material::Aluminum, 550e-9);
        OpticalConstants fe = refractiveIndex(Material::Iron, 550e-9);
        printf("[nk] Al 550nm n=%.3f k=%.3f | Fe n=%.3f k=%.3f\n", al.n, al.k, fe.n, fe.k);
        ck(absd(al.n, 0.789, 0.08) && absd(al.k, 5.85, 0.3), "nk_aluminum_visible", "McPeak 550nm");
        ck(absd(fe.n, 2.95, 0.15) && absd(fe.k, 2.93, 0.15), "nk_iron_visible", "Johnson-Christy 550nm");
        OpticalConstants chl428 = refractiveIndex(Material::Chlorophyll, 428e-9);
        OpticalConstants chl662 = refractiveIndex(Material::Chlorophyll, 662e-9);
        OpticalConstants chl550 = refractiveIndex(Material::Chlorophyll, 550e-9);
        OpticalConstants chl700 = refractiveIndex(Material::Chlorophyll, 700e-9);
        printf("[nk] chlorophyll k(428)=%.3f k(662)=%.3f k(550)=%.4f n(700)=%.3f\n", chl428.k, chl662.k, chl550.k, chl700.n);
        ck(chl428.k > 0.8 && chl662.k > 0.9 && chl550.k < 0.1 * chl662.k, "nk_chlorophyll_bands", "Soret 428nm and Qy 662nm");
        ck(absd(chl700.n, 1.50, 0.02), "nk_chlorophyll_anchor", "KK n(700nm)=1.50");
        ck(refractiveIndex(Material::Water, 400e-9).n > refractiveIndex(Material::Water, 700e-9).n,
           "nk_water_normal_dispersion", "n(400)>n(700)");
        ck(refractiveIndex(Material::Air, 400e-9).n > refractiveIndex(Material::Air, 700e-9).n,
           "nk_air_dispersion", "blue index larger");
        // metal colour: gold reflectance rises from green to red
        double Rg550 = fresnelComplex(cplx(1, 0), complexRefractiveIndex(Material::Gold, 550e-9), 0.0).Runpolarized;
        double Rg650 = fresnelComplex(cplx(1, 0), complexRefractiveIndex(Material::Gold, 650e-9), 0.0).Runpolarized;
        printf("[nk] gold normal R550=%.3f R650=%.3f\n", Rg550, Rg650);
        ck(Rg650 > Rg550 + 0.05, "nk_gold_red_reflectance", "gold reflects red more than green");
    }

    // ================= Kramers-Kronig =================
    {
        // Lorentz oscillator eps = 1 + wp^2/(w0^2 - w^2 - i gamma w)
        auto lor = [](double lamM) -> OpticalConstants {
            double lam0 = 500e-9, w0 = 2.0 * kPi / lam0, wl = 2.0 * kPi / lamM;
            double wp = 0.05 * w0, gam = 0.08 * w0;
            double A = w0 * w0 - wl * wl, B = gam * wl;
            double er = 1.0 + wp * wp * A / (A * A + B * B);
            double ei = wp * wp * B / (A * A + B * B);
            double mag = std::sqrt(er * er + ei * ei);
            return {std::sqrt(std::max(0.0, 0.5 * (mag + er))), std::sqrt(std::max(0.0, 0.5 * (mag - er)))};
        };
        const int N = 20000;
        double lmin = 1e-8, lmax = 1e-3;
        std::vector<double> lam(N), kk(N);
        for (int i = 0; i < N; ++i) {
            double t = static_cast<double>(i) / (N - 1);
            lam[i] = lmin * std::pow(lmax / lmin, t);
            kk[i] = lor(lam[i]).k;
        }
        double maxErr = 0.0;
        for (double target : {400e-9, 450e-9, 500e-9, 550e-9, 600e-9, 700e-9}) {
            double nKK = kramersKronigN(lam, kk, target, 1.0);
            double nExact = lor(target).n;
            maxErr = std::max(maxErr, std::fabs(nKK - nExact));
            printf("[kk] lam=%.0fnm n_KK=%.6f n_exact=%.6f diff=%.2e\n", target * 1e9, nKK, nExact, nKK - nExact);
        }
        ck(maxErr < 5e-4, "kk_lorentz_oscillator", "KK n matches analytic within 5e-4");
        // Fresnel with a KK-consistent complex index: lossless below resonance has phase 0/pi
        OpticalConstants below = lor(1000e-9);
        printf("[kk] oscillator k(1000nm)=%.3e (transparent below resonance)\n", below.k);
        ck(below.k < 1e-3, "kk_causal_oscillator_transparent_tail", "k decays below resonance");
    }

    // ================= Fresnel complex angle =================
    {
        FresnelResult f0 = fresnelComplex(cplx(1.0, 0.0), cplx(1.5, 0.0), 0.0);
        printf("[fresnel] normal n=1.5 R=%.6f Rs=%.6f Rp=%.6f\n", f0.Runpolarized, f0.Rs, f0.Rp);
        ck(absd(f0.Rs, 0.04, 1e-12) && absd(f0.Rp, 0.04, 1e-12), "fresnel_normal_004", "R=0.04");
        double thB = std::atan(1.5);
        FresnelResult fB = fresnelComplex(cplx(1.0, 0.0), cplx(1.5, 0.0), thB);
        printf("[fresnel] Brewster %.2f deg: Rs=%.4f Rp=%.2e\n", deg(thB), fB.Rs, fB.Rp);
        ck(fB.Rp < 1e-12 && fB.Rs > 0.1, "fresnel_brewster_p_zero", "Rp=0 at atan(n)");
        // TIR phases
        double thTIR = rad(50.0);
        FresnelResult fT = fresnelComplex(cplx(1.5, 0.0), cplx(1.0, 0.0), thTIR);
        double gamma = std::sqrt(1.5 * 1.5 * std::sin(thTIR) * std::sin(thTIR) - 1.0);
        double phS = -2.0 * std::atan(gamma / (1.5 * std::cos(thTIR)));
        double phP = -2.0 * std::atan(1.5 * gamma / std::cos(thTIR));
        printf("[fresnel] TIR 50deg Rs=%.6f Rp=%.6f phaseS=%.4f (%.4f) phaseP=%.4f (%.4f) tir=%d\n",
               fT.Rs, fT.Rp, fT.phaseS, phS, fT.phaseP, phP, (int)fT.tir);
        ck(absd(fT.Rs, 1.0, 1e-12) && absd(fT.Rp, 1.0, 1e-12) && fT.tir && std::isnan(fT.thetaT),
           "fresnel_TIR_unit_reflectance", "Rs=Rp=1 below critical");
        ck(absd(fT.phaseS, phS, 0.01) && absd(fT.phaseP, phP, 0.01), "fresnel_TIR_phase", "phase shifts match analytic");
        // reciprocity R(1->1.5, th) == R(1.5->1, th_t)
        double th1 = rad(30.0);
        FresnelResult fa = fresnelComplex(cplx(1.0, 0.0), cplx(1.5, 0.0), th1);
        double th2 = std::asin(std::sin(th1) / 1.5);
        FresnelResult fb = fresnelComplex(cplx(1.5, 0.0), cplx(1.0, 0.0), th2);
        printf("[fresnel] reciprocity Rs %.9f vs %.9f, Rp %.9f vs %.9f\n", fa.Rs, fb.Rs, fa.Rp, fb.Rp);
        ck(absd(fa.Rs, fb.Rs, 1e-12) && absd(fa.Rp, fb.Rp, 1e-12), "fresnel_reciprocity", "R_s, R_p symmetric");
        // absorbing metal
        cplx nAu = complexRefractiveIndex(Material::Gold, 550e-9);
        FresnelResult fm = fresnelComplex(cplx(1.0, 0.0), nAu, rad(45.0));
        double Rnorm = ((nAu.real() - 1) * (nAu.real() - 1) + nAu.imag() * nAu.imag()) /
                       ((nAu.real() + 1) * (nAu.real() + 1) + nAu.imag() * nAu.imag());
        printf("[fresnel] gold 45deg Rs=%.4f Rp=%.4f (normal R=%.4f) phaseP=%.3f\n", fm.Rs, fm.Rp, Rnorm, fm.phaseP);
        ck(fm.Rs > 0.7 && fm.Rs < 1.0 && fm.Rp < fm.Rs && std::fabs(fm.phaseP) > 0.1, "fresnel_metal_absorbing", "high R, phase shift");
    }

    // ================= thin films =================
    {
        double lam = 550e-9;
        // zero thickness equals single interface (complex rs AND rp, not just powers)
        std::vector<ThinFilmLayer> zero = {{cplx(1.5, 0), 0.0}};
        ThinFilmResult tf0 = thinFilmReflection(cplx(1, 0), zero, cplx(1.5, 0), rad(60.0), lam);
        FresnelResult fr60 = fresnelComplex(cplx(1, 0), cplx(1.5, 0), rad(60.0));
        double zrs60 = std::abs(tf0.rs - fr60.rs), zrp60 = std::abs(tf0.rp - fr60.rp);
        printf("[film] zero thickness 60deg: |drs|=%.2e |drp|=%.2e (film rp=%.6f%+.6fi fresnel rp=%.6f%+.6fi)\n",
               zrs60, zrp60, tf0.rp.real(), tf0.rp.imag(), fr60.rp.real(), fr60.rp.imag());
        ck(zrs60 < 1e-12 && zrp60 < 1e-12 && absd(tf0.Rs, fr60.Rs, 1e-12) && absd(tf0.Rp, fr60.Rp, 1e-12),
           "thin_film_zero_thickness", "complex rs and rp (sign+phase) match fresnelComplex at 60deg");
        ThinFilmResult tfEmpty = thinFilmReflection(cplx(1, 0), std::vector<ThinFilmLayer>{}, cplx(1.5, 0), rad(60.0), lam);
        ck(std::abs(tfEmpty.rs - fr60.rs) < 1e-12 && std::abs(tfEmpty.rp - fr60.rp) < 1e-12,
           "thin_film_empty_stack_matches_fresnel", "zero layers == bare interface");
        // Absorbing substrate with zero-thickness layer: complex amplitudes/phases match
        cplx nAu550 = complexRefractiveIndex(Material::Gold, 550e-9);
        FresnelResult frAu = fresnelComplex(cplx(1, 0), nAu550, rad(40.0));
        std::vector<ThinFilmLayer> zeroAu = {{nAu550, 0.0}};
        ThinFilmResult tfAu0 = thinFilmReflection(cplx(1, 0), zeroAu, nAu550, rad(40.0), lam);
        double azrs = std::abs(tfAu0.rs - frAu.rs), azrp = std::abs(tfAu0.rp - frAu.rp);
        printf("[film] zero thickness Au 40deg: |drs|=%.2e |drp|=%.2e (film rp=%.5f%+.5fi fresnel rp=%.5f%+.5fi)\n",
               azrs, azrp, tfAu0.rp.real(), tfAu0.rp.imag(), frAu.rp.real(), frAu.rp.imag());
        ck(azrs < 1e-12 && azrp < 1e-12 && absd(std::arg(tfAu0.rp), std::arg(frAu.rp), 1e-12),
           "thin_film_zero_thickness_absorbing", "complex rs/rp and phase match absorbing fresnelComplex");
        {
            // Normal incidence: dielectric and metallic zero-thickness stacks must match
            // fresnelComplex in complex rs and rp (rp = -rs at normal in this convention).
            FresnelResult frN = fresnelComplex(cplx(1, 0), cplx(1.5, 0), 0.0);
            ThinFilmResult tfN = thinFilmReflection(cplx(1, 0), zero, cplx(1.5, 0), 0.0, lam);
            FresnelResult frNAu = fresnelComplex(cplx(1, 0), nAu550, 0.0);
            ThinFilmResult tfNAu = thinFilmReflection(cplx(1, 0), std::vector<ThinFilmLayer>{}, nAu550, 0.0, lam);
            double errN = std::max(std::abs(tfN.rs - frN.rs), std::abs(tfN.rp - frN.rp));
            double errNAu = std::max(std::abs(tfNAu.rs - frNAu.rs), std::abs(tfNAu.rp - frNAu.rp));
            printf("[film] zero thickness normal: |dcomplex| diel=%.2e metal=%.2e (film rp=%.4f%+.4fi fresnel rp=%.4f%+.4fi)\n",
                   errN, errNAu, tfNAu.rp.real(), tfNAu.rp.imag(), frNAu.rp.real(), frNAu.rp.imag());
            ck(errN < 1e-12 && errNAu < 1e-12 && tfNAu.rp.real() > 0.0,
               "thin_film_zero_thickness_normal", "normal-incidence complex rs/rp match for dielectric and Au");
        }
        // Independent Airy recursion checks complex amplitudes (sign + phase) for
        // lossless, absorbing, multilayer (order) and TIR stacks.
        auto airyErr = [&](cplx nInc, const std::vector<ThinFilmLayer>& lays, cplx nSub,
                           double thDeg, double lamM, ThinFilmResult& tfOut, cplx& rsRef, cplx& rpRef) -> double {
            tfOut = thinFilmReflection(nInc, lays, nSub, rad(thDeg), lamM);
            airyStackReference(nInc, lays, nSub, rad(thDeg), lamM, rsRef, rpRef);
            return std::max(std::abs(tfOut.rs - rsRef), std::abs(tfOut.rp - rpRef));
        };
        ThinFilmResult tfD1, tfD2, tfAbs, tfMulti, tfTir;
        cplx rsRef, rpRef;
        {
            std::vector<ThinFilmLayer> d1 = {{cplx(1.38, 0.0), 100e-9}};
            double e30 = airyErr(cplx(1, 0), d1, cplx(1.5, 0), 30.0, lam, tfD1, rsRef, rpRef);
            double e70 = airyErr(cplx(1, 0), d1, cplx(1.5, 0), 70.0, lam, tfD2, rsRef, rpRef);
            printf("[film] Airy dielectric 100nm n=1.38 on glass 30/70deg: max|dcomplex|=%.2e / %.2e Rs=%.6f Rp=%.6f arg(rs)=%.4f arg(rp)=%.4f\n",
                   e30, e70, tfD1.Rs, tfD1.Rp, std::arg(tfD1.rs), std::arg(tfD1.rp));
            ck(e30 < 1e-11 && e70 < 1e-11 && absd(tfD1.Runpolarized, 0.5 * (tfD1.Rs + tfD1.Rp), 1e-15),
               "thin_film_dielectric_complex_phase", "complex rs/rp match independent Airy recursion 30/70deg");
        }
        {
            std::vector<ThinFilmLayer> au20 = {{nAu550, 20e-9}};
            double e45 = airyErr(cplx(1, 0), au20, cplx(1.5, 0), 45.0, lam, tfAbs, rsRef, rpRef);
            printf("[film] Airy absorbing 20nm Au on glass 45deg: max|dcomplex|=%.2e Rs=%.6f Rp=%.6f phase diff(s-p)=%.4f\n",
                   e45, tfAbs.Rs, tfAbs.Rp, std::arg(tfAbs.rp / tfAbs.rs));
            ck(e45 < 1e-11, "thin_film_absorbing_complex_phase", "complex rs/rp match Airy for lossy film");
            // Energy constraint over a thickness sweep: passive film on glass must
            // have R <= 1 at every thickness (the old +i propagation matrix
            // produced R = 1.024 at 40nm normal incidence).
            double maxR = 0.0, r20 = 0.0, r40 = 0.0;
            bool bounded = true, airyOk = true;
            for (double dnm : {0.0, 1.0, 5.0, 10.0, 20.0, 40.0, 80.0, 150.0, 300.0}) {
                std::vector<ThinFilmLayer> lay = {{nAu550, dnm * 1e-9}};
                ThinFilmResult tf = thinFilmReflection(cplx(1, 0), lay, cplx(1.5, 0), 0.0, lam);
                cplx rsr, rpr;
                airyStackReference(cplx(1, 0), lay, cplx(1.5, 0), 0.0, lam, rsr, rpr);
                if (!(tf.Rs >= 0.0 && tf.Rs <= 1.0 && std::isfinite(tf.Rs))) bounded = false;
                if (std::abs(tf.rs - rsr) > 1e-11 || std::abs(tf.rp - rpr) > 1e-11) airyOk = false;
                maxR = std::max(maxR, tf.Rs);
                if (dnm == 20.0) r20 = tf.Rs;
                if (dnm == 40.0) r40 = tf.Rs;
            }
            printf("[film] Au film sweep 0..300nm normal: R(0)=0.0400 R(20nm)=%.5f R(40nm)=%.5f maxR=%.5f bounded=%d\n", r20, r40, maxR, (int)bounded);
            ck(bounded && airyOk && maxR < 1.0 && r40 > r20 && r20 > 0.05,
               "thin_film_absorbing_energy_bounded", "0<=R<=1 over thickness sweep, matches Airy, R(40nm)<1");
        }
        {
            std::vector<ThinFilmLayer> multi = {{cplx(1.38, 0.0), 90e-9}, {cplx(2.1, 0.0), 60e-9}};
            double em = airyErr(cplx(1, 0), multi, cplx(1.5, 0), 35.0, 633e-9, tfMulti, rsRef, rpRef);
            printf("[film] Airy 2-layer (1.38/90nm + 2.1/60nm) on glass 35deg: max|dcomplex|=%.2e Rs=%.5f Rp=%.5f\n",
                   em, tfMulti.Rs, tfMulti.Rp);
            ck(em < 1e-11, "thin_film_multilayer_airy_order", "two-layer complex amplitudes with incident-first ordering");
        }
        {
            // Frustrated TIR: glass (1.5) / 100 nm air gap (1.0) / glass (1.5) at 60deg.
            // The evanescent normal wavevector in the gap must use the decaying branch.
            std::vector<ThinFilmLayer> gap = {{cplx(1.0, 0.0), 100e-9}};
            double et = airyErr(cplx(1.5, 0), gap, cplx(1.5, 0), 60.0, lam, tfTir, rsRef, rpRef);
            printf("[film] Airy frustrated TIR glass/100nm-air-gap/glass 60deg: max|dcomplex|=%.2e Rs=%.6f Rp=%.6f\n",
                   et, tfTir.Rs, tfTir.Rp);
            ck(et < 1e-11 && tfTir.Rs < 1.0 && tfTir.Rs > 0.0, "thin_film_tir_complex",
               "frustrated-TIR evanescent gap matches Airy recursion (R<1)");
        }
        // quarter-wave AR layer
        double nf = std::sqrt(1.5);
        std::vector<ThinFilmLayer> ar = {{cplx(nf, 0), lam / (4.0 * nf)}};
        ThinFilmResult tfa = thinFilmReflection(cplx(1, 0), ar, cplx(1.5, 0), 0.0, lam);
        printf("[film] quarter-wave AR nf=%.4f R=%.3e\n", nf, tfa.Runpolarized);
        ck(tfa.Runpolarized < 1e-8, "thin_film_quarterwave_AR", "R~0 at design wavelength");
        // reflectivity shifts away from design wavelength
        ThinFilmResult tfa2 = thinFilmReflection(cplx(1, 0), ar, cplx(1.5, 0), 0.0, 400e-9);
        ck(tfa2.Runpolarized > 1e-3, "thin_film_detuned", "non-zero away from design");
        // angular polarised: at 60 deg Rs > Rp for bare glass and Rs ~ Rp for normal
        ck(fr60.Rs > fr60.Rp + 0.05, "thin_film_bare_angular_polarization", "Rs>Rp at 60deg");
        // multilayer 2 layers vs Fresnel 0-thickness sanity and 0<=R<=1
        std::vector<ThinFilmLayer> multi = {{cplx(1.38, 0), 90e-9}, {cplx(2.1, 0), 60e-9}};
        ThinFilmResult tfm = thinFilmReflection(cplx(1, 0), multi, cplx(1.5, 0), rad(35.0), 633e-9);
        printf("[film] 2-layer at 35deg Rs=%.4f Rp=%.4f\n", tfm.Rs, tfm.Rp);
        ck(tfm.Rs >= 0.0 && tfm.Rs <= 1.0 && tfm.Rp >= 0.0 && tfm.Rp <= 1.0 && tfm.Rs != tfm.Rp,
           "thin_film_multilayer_bounds", "0<=R<=1 and polarisation splitting");
        // absorbing film (gold) with complex index
        std::vector<ThinFilmLayer> au = {{nAu550, 20e-9}};
        ThinFilmResult tfau = thinFilmReflection(cplx(1, 0), au, cplx(1.5, 0), 0.0, 550e-9);
        printf("[film] 20nm gold film on glass R=%.4f (Airy physical: 0.3433)\n", tfau.Runpolarized);
        ck(tfau.Rs > 0.30 && tfau.Rs < 0.38 && absd(tfau.Rs, tfau.Rp, 1e-12) && tfau.Rs <= 1.0,
           "thin_film_absorbing_metal", "complex index handled; 20nm Au on glass R~0.343");
    }

    // ================= Rayleigh / Mie / Mueller =================
    {
        double lam = 550e-9;
        // Rayleigh matrix identities
        Mat4 r90 = rayleighPhaseMatrix(0.0);
        Mat4 r0 = rayleighPhaseMatrix(1.0);

        ck(absd(r90.m[0][0], 3.0 / (16.0 * kPi), 1e-12) && absd(r90.m[0][1], -3.0 / (16.0 * kPi), 1e-12) &&
           absd(r90.m[2][2], 0.0, 1e-12), "rayleigh_matrix_90deg", "unpolarized -> Q/I=-1");
        ck(absd(r0.m[0][0], 3.0 / (8.0 * kPi), 1e-12) && absd(r0.m[2][2], 3.0 / (8.0 * kPi), 1e-12),
           "rayleigh_matrix_forward", "M11=M33=3/(8pi)");
        // integral of M11 over solid angle = 1
        double intR = 0; int nR = 2000;
        for (int i = 0; i < nR; ++i) { double mu = -1.0 + (i + 0.5) * 2.0 / nR; intR += rayleighPhase(mu) * 2.0 * kPi * (2.0 / nR); }
        ck(absd(intR, 1.0, 1e-4), "rayleigh_phase_normalization", "2pi int P dmu = 1");
        // small-x Mie Rayleigh limit
        cplx m(1.5, 0.0);
        double x = 0.01, a = x * lam / (2.0 * kPi);
        MieAngularResult ms = mieAngular(a, lam, m, 361, 1.0);
        double Qray = (8.0 / 3.0) * std::pow(x, 4.0) * std::pow((1.5 * 1.5 - 1.0) / (1.5 * 1.5 + 2.0), 2.0);
        printf("[mie] small-x Qsca=%.6e rayleighQ=%.6e Qext=%.6e g=%.2e\n", ms.qsca, Qray, ms.qext, ms.g);
        ck(rel(ms.qsca, Qray, 0.03), "mie_small_x_rayleigh_limit", "Qsca -> Rayleigh within 3%");
        ck(rel(ms.qext, ms.qsca, 0.01) && std::fabs(ms.g) < 1e-4, "mie_small_x_conservative", "Qext~Qsca, g~0");
        // optical theorem from S1(0)
        double qOpt = 4.0 / (x * x) * ms.S1[0].real();
        printf("[mie] optical theorem 4/x^2 Re S1(0)=%.6e vs qext=%.6e\n", qOpt, ms.qext);
        ck(rel(qOpt, ms.qext, 0.01), "mie_optical_theorem", "S1(0) reproduces Qext");
        // angular normalization and g for x=2
        double a2 = 2.0 * lam / (2.0 * kPi);
        MieAngularResult m2 = mieAngular(a2, lam, cplx(1.33, 0.0), 720, 1.0);
        double intS11 = 0, intCos = 0, intS = 0;
        for (int i = 0; i + 1 < m2.nTheta; ++i) {
            double th0 = m2.thetaRad[i], th1 = m2.thetaRad[i + 1];
            double s0 = 0.5 * (std::norm(m2.S1[i]) + std::norm(m2.S2[i]));
            double s1 = 0.5 * (std::norm(m2.S1[i + 1]) + std::norm(m2.S2[i + 1]));
            double dth = th1 - th0;
            intS11 += 0.5 * (s0 * std::sin(th0) + s1 * std::sin(th1)) * dth;
            intCos += 0.5 * (s0 * std::cos(th0) * std::sin(th0) + s1 * std::cos(th1) * std::sin(th1)) * dth;
            intS += 0.5 * (s0 * std::sin(th0) + s1 * std::sin(th1)) * dth;
        }
        double normInt = 2.0 * kPi * intS11;
        double expectedNorm = kPi * m2.x * m2.x * m2.qsca;
        double gAng = 2.0 * kPi * intCos / (2.0 * kPi * intS);
        printf("[mie] x=2 Qext=%.5f Qsca=%.5f g=%.5f gAng=%.5f norm=%.6f expected=%.6f\n", m2.qext, m2.qsca, m2.g, gAng, normInt, expectedNorm);
        ck(rel(normInt, expectedNorm, 0.02), "mie_angular_normalization", "2pi int S11 sin = pi x^2 Qsca");
        ck(absd(gAng, m2.g, 0.005), "mie_asymmetry_angular", "angular <cos> matches series g");
        // Mueller Rayleigh limit at x=0.01: normalized Mie Mueller vs Rayleigh phase matrix
        double maxMErr = 0.0, maxMScale = 0.0, maxRatioErr = 0.0;
        for (int j = 0; j < ms.nTheta; j += 45) {
            Mat4 mm = normalizeMuellerToPhase(mieMueller(ms.S1[j], ms.S2[j]), 2.0 * kPi / lam, ms.sigmaScaM2);
            Mat4 rr = rayleighPhaseMatrix(ms.cosTheta[j]);
            maxMScale = std::max(maxMScale, std::fabs(rr.m[0][0]));
            for (int r = 0; r < 4; ++r) for (int c = 0; c < 4; ++c)
                maxMErr = std::max(maxMErr, std::fabs(mm.m[r][c] - rr.m[r][c]));
            maxRatioErr = std::max(maxRatioErr, std::fabs(mm.m[0][1] / mm.m[0][0] - rr.m[0][1] / rr.m[0][0]));
            maxRatioErr = std::max(maxRatioErr, std::fabs(mm.m[2][2] / mm.m[0][0] - rr.m[2][2] / rr.m[0][0]));
        }
        printf("[mie] small-x normalized Mueller max abs err=%.3e (scale %.3e) max ratio err=%.4f\n", maxMErr, maxMScale, maxRatioErr);
        ck(maxMErr < 0.05 * maxMScale && maxRatioErr < 0.02, "mie_mueller_rayleigh_limit", "normalized Mueller matches Rayleigh");
        // large x extinction paradox
        double al = 100.0 * lam / (2.0 * kPi);
        MieAngularResult ml = mieAngular(al, lam, cplx(1.33, 0.0), 360, 1.0);
        MieAngularResult ma = mieAngular(al, lam, cplx(1.33, 0.01), 360, 1.0);
        printf("[mie] x=100 real Qext=%.4f Qsca=%.4f g=%.4f | absorbing Qabs=%.4f\n", ml.qext, ml.qsca, ml.g, ma.qabs);
        ck(ml.qext > 1.8 && ml.qext < 2.4 && ml.qsca <= ml.qext + 1e-9, "mie_large_x_extinction", "Qext ~ 2");
        ck(ma.qabs > 0.05 && ma.qext > ma.qsca, "mie_absorbing_particle", "Qabs>0, Qext>Qsca");
        ck(ml.g > 0.7 && ml.g < 0.95, "mie_large_x_forward_peak", "g~0.8");
        // Series completion beyond the old nmax=20000 cap: x=25000 and 50000 must
        // reproduce the extinction paradox Qext ~ 2 (old cap truncated to 1.28).
        double ax25 = 25000.0 * lam / (2.0 * kPi);
        MieAngularResult m25 = mieAngular(ax25, lam, cplx(1.33, 0.0), 2, 1.0);
        MieAngularResult m50 = mieAngular(2.0 * ax25, lam, cplx(1.33, 0.0), 2, 1.0);
        printf("[mie] x=25000 Qext=%.5f g=%.4f | x=50000 Qext=%.5f g=%.4f\n", m25.qext, m25.g, m50.qext, m50.g);
        ck(m25.qext > 1.9 && m25.qext < 2.1 && m50.qext > 1.9 && m50.qext < 2.1 && m25.g > 0.8 && m50.g > 0.8,
           "mie_large_x_nmax_cap", "x=25000/50000 beyond old 20000 cap: Qext~2");
        // Rayleigh cross-section scaling
        double s1 = rayleighCrossSectionM2(400e-9, 1.5e-6), s2 = rayleighCrossSectionM2(800e-9, 1.5e-6);
        ck(rel(s1 / s2, 16.0, 1e-9), "rayleigh_cross_section_lambda4", "sigma ~ lambda^-4");
    }

    // ================= PSD and phase functions =================
    {
        PSD logn;
        logn.kind = PSDKind::Lognormal; logn.rMinM = 1e-8; logn.rMaxM = 1e-3;
        logn.r0M = 1e-5; logn.sigma = 0.4; logn.numberDensityM3 = 1e8;
        PSDStats st = psdStats(logn);
        double effTheory = logn.r0M * std::exp(2.5 * 0.4 * 0.4);
        double meanTheory = logn.r0M * std::exp(0.5 * 0.4 * 0.4);
        printf("[psd] lognormal mean=%.3e (%.3e) reff=%.3e (%.3e) area=%.3e\n", st.meanRadiusM, meanTheory, st.effectiveRadiusM, effTheory, st.meanAreaM2);
        ck(rel(st.effectiveRadiusM, effTheory, 0.03) && rel(st.meanRadiusM, meanTheory, 0.03), "psd_lognormal_moments", "<r^3>/<r^2>=r0 exp(2.5 sigma^2)");
        // integrate psdNumberDensity * dr over log grid = Ntot
        double Nsum = 0; int NP = 2000; double lr0 = std::log(1e-8), lr1 = std::log(1e-3), dlr = (lr1 - lr0) / NP;
        for (int i = 0; i < NP; ++i) {
            double lr = lr0 + (i + 0.5) * dlr; double r = std::exp(lr);
            Nsum += psdNumberDensity(logn, r) * r * dlr;
        }
        printf("[psd] integrated number density %.4e vs 1e8\n", Nsum);
        ck(rel(Nsum, 1e8, 0.03), "psd_normalization", "integral dn/dr dr = Ntot");
        // monodisperse optics equals single Mie
        PSD mono; mono.kind = PSDKind::Monodisperse; mono.r0M = 2e-6; mono.numberDensityM3 = 1e6;
        PolydisperseOptics mo = polydisperseMie(mono, 550e-9, cplx(1.33, 0.0), 1.0, 16);
        MieAngularResult single = mieAngular(2e-6, 550e-9, cplx(1.33, 0.0), 32, 1.0);
        double extSingle = 1e6 * kPi * 4e-12 * single.qext;
        printf("[psd] mono ext=%.6f Mie=%.6f g=%.4f\n", mo.extM_inv, extSingle, mo.g);
        ck(rel(mo.extM_inv, extSingle, 1e-10) && rel(mo.g, single.g, 1e-10), "psd_monodisperse_matches_mie", "exact single sphere");
        // polydisperse cloud droplet optics
        PSD cloud; cloud.kind = PSDKind::Lognormal; cloud.rMinM = 1e-7; cloud.rMaxM = 1e-3; cloud.r0M = 8e-6; cloud.sigma = 0.25; cloud.numberDensityM3 = 1e8;
        PolydisperseOptics po = polydisperseMie(cloud, 550e-9, cplx(1.33, 0.0), 1.0, 48);
        printf("[psd] cloud ext=%.4f 1/m sca=%.4f g=%.4f qextBar=%.3f reff=%.2fum\n", po.extM_inv, po.scaM_inv, po.g, po.qextBar, po.effectiveRadiusM * 1e6);
        ck(po.extM_inv > 0 && po.scaM_inv > 0 && po.absM_inv < 1e-9 && po.g > 0.7 && po.g < 0.95, "psd_cloud_optics", "conservative, forward scattering");
        ck(rel(po.qextBar, 2.0, 0.25), "psd_cloud_qext_bar", "extinction efficiency ~2");
        PSD cloud2 = cloud; cloud2.numberDensityM3 = 2e8;
        PolydisperseOptics po2 = polydisperseMie(cloud2, 550e-9, cplx(1.33, 0.0), 1.0, 48);
        ck(rel(po2.extM_inv, 2.0 * po.extM_inv, 1e-9), "psd_linear_number_density", "ext doubles with N");
        // gamma distribution moments
        PSD gam; gam.kind = PSDKind::Gamma; gam.rMinM = 1e-8; gam.rMaxM = 5e-3; gam.r0M = 1e-5; gam.alpha = 4.0; gam.numberDensityM3 = 1e6;
        PSDStats gs = psdStats(gam);
        double gMean = (4.0 + 1.0) * 1e-5;
        double gEff = 1e-5 * (4.0 + 3.0);
        printf("[psd] gamma mean=%.3e (%.3e) reff=%.3e (%.3e)\n", gs.meanRadiusM, gMean, gs.effectiveRadiusM, gEff);
        ck(rel(gs.meanRadiusM, gMean, 0.03) && rel(gs.effectiveRadiusM, gEff, 0.03), "psd_gamma_moments", "mean=(a+1)r0, reff=(a+3)r0");
        // Phase functions
        PhaseFunction iso = isotropicPhase();
        ck(absd(iso.eval(0.3), 1.0 / (4.0 * kPi), 1e-12) && absd(iso.sampleCosTheta(0.5), 0.0, 1e-12), "phase_isotropic", "1/4pi");
        PhaseFunction hg = henyeyGreensteinPhase(0.7);
        double intHG = 0, meanHG = 0; int NHG = 4000;
        for (int i = 0; i < NHG; ++i) {
            double mu = -1.0 + (i + 0.5) * 2.0 / NHG;
            intHG += hg.eval(mu) * 2.0 * kPi * (2.0 / NHG);
            meanHG += mu * hg.eval(mu) * 2.0 * kPi * (2.0 / NHG);
        }
        double meanSamp = 0; int NS = 60000;
        for (int i = 0; i < NS; ++i) meanSamp += hg.sampleCosTheta((i + 0.5) / NS);
        meanSamp /= NS;
        printf("[phase] HG norm=%.5f <cos>num=%.4f <cos>samp=%.4f P(1)/P(-1)=%.1f\n", intHG, meanHG, meanSamp, hg.eval(1.0) / hg.eval(-1.0));
        ck(absd(intHG, 1.0, 1e-3) && absd(meanSamp, 0.7, 0.01) && absd(hg.eval(1.0) / hg.eval(-1.0), std::pow((1.7 / 0.3), 3.0), 1e-6),
           "phase_HG", "normalised, g=0.7 sampled");
        PhaseFunction ray = rayleighPhaseFunction();
        ck(absd(ray.eval(0.0) / ray.eval(1.0), 0.5, 1e-9) && absd(ray.sampleCosTheta(0.5), 0.0, 0.08), "phase_rayleigh", "P(90)=0.5 P(0)");
        // Mie phase function table
        PhaseFunction mp = miePhaseFunction(2e-6, 550e-9, cplx(1.33, 0.0), 1024, 1.0);
        double gm = mp.meanCosine();
        MieAngularResult mref = mieAngular(2e-6, 550e-9, cplx(1.33, 0.0), 32, 1.0);
        double meanSample = 0; int NM = 50000;
        for (int i = 0; i < NM; ++i) meanSample += mp.sampleCosTheta((i + 0.5) / NM);
        meanSample /= NM;
        printf("[phase] Mie table g=%.4f gTable=%.4f gSample=%.4f cdfEnd=%.6f P(1)=%.4f\n", mref.g, gm, meanSample, mp.cdf.back(), mp.eval(1.0));
        ck(absd(gm, mref.g, 0.01) && absd(meanSample, mref.g, 0.015) && absd(mp.cdf.back(), 1.0, 1e-6),
           "phase_mie_table", "g and sampling match Mie");
        PSD cloudPhase = cloud;
        PhaseFunction pmp = polydisperseMiePhaseFunction(cloudPhase, 550e-9, cplx(1.33, 0.0), 512, 1.0, 10);
        printf("[phase] polydisperse Mie g=%.4f cdfEnd=%.6f eval(1)=%.2f eval(-1)=%.3e\n",
               pmp.g, pmp.cdf.back(), pmp.eval(1.0), pmp.eval(-1.0));
        ck(absd(pmp.g, po.g, 0.05) && absd(pmp.cdf.back(), 1.0, 1e-6) && pmp.eval(1.0) > 100.0 * pmp.eval(-1.0),
           "phase_polydisperse_mie", "forward peaked cloud phase");
        // Monodisperse PSD must yield the exact single-sphere Mie phase table
        // (psdRawShape is zero for a delta distribution).
        PSD monoPhase; monoPhase.kind = PSDKind::Monodisperse; monoPhase.r0M = 2e-6; monoPhase.numberDensityM3 = 1e6;
        PhaseFunction pMono = polydisperseMiePhaseFunction(monoPhase, 550e-9, cplx(1.33, 0.0), 256, 1.0, 8);
        PhaseFunction pSingle = miePhaseFunction(2e-6, 550e-9, cplx(1.33, 0.0), 256, 1.0);
        double maxPdiff = 0.0;
        for (size_t i = 0; i < std::min(pMono.P.size(), pSingle.P.size()); ++i)
            maxPdiff = std::max(maxPdiff, std::fabs(pMono.P[i] - pSingle.P[i]));
        printf("[phase] monodisperse PSD phase: max|dP|=%.2e g=%.5f (single %.5f)\n", maxPdiff, pMono.g, pSingle.g);
        ck(pMono.kind == PhaseKind::MieTable && pSingle.P.size() == pMono.P.size() && maxPdiff < 1e-12 &&
           absd(pMono.g, pSingle.g, 1e-12) && absd(pMono.cdf.back(), 1.0, 1e-6),
           "phase_polydisperse_monodisperse", "monodisperse PSD phase == exact Mie table");
    }

    // ================= rainbow =================
    {
        RainbowBow prim = rainbowBow(1.333, 1);
        RainbowBow sec = rainbowBow(1.333, 2);
        printf("[rainbow] primary=%.4f deg (i=%.3f r=%.3f) P=%.4f Is=%.5f Ip=%.5e\n", deg(prim.geometricAngleRad), deg(prim.incidenceAngleRad), deg(prim.refractionAngleRad), prim.polarization, prim.intensityS, prim.intensityP);
        printf("[rainbow] secondary=%.4f deg (i=%.3f r=%.3f) P=%.4f\n", deg(sec.geometricAngleRad), deg(sec.incidenceAngleRad), deg(sec.refractionAngleRad), sec.polarization);
        ck(absd(deg(prim.geometricAngleRad), 42.078, 0.08), "rainbow_primary_angle", "42.08 deg at n=1.333");
        ck(absd(deg(sec.geometricAngleRad), 50.89, 0.15), "rainbow_secondary_angle", "50.89 deg at n=1.333");
        ck(prim.polarization > 0.9 && prim.polarization < 0.97, "rainbow_primary_polarization", "s-polarised P~0.924");
        ck(sec.polarization > 0.7 && sec.polarization < 0.87 && sec.polarization < prim.polarization, "rainbow_secondary_polarization", "P~0.807, weaker");
        RainbowDispersion rd = rainbowDispersed(Material::Water, 656.3e-9, 404.7e-9);
        printf("[rainbow] water red/violet primary %.3f/%.3f deg secondary %.3f/%.3f deg\n",
               deg(rd.primaryPrimaryAngleRedRad), deg(rd.primaryPrimaryAngleVioletRad),
               deg(rd.secondaryAngleRedRad), deg(rd.secondaryAngleVioletRad));
        ck(rd.primaryPrimaryAngleRedRad > rd.primaryPrimaryAngleVioletRad + rad(1.5), "rainbow_primary_dispersion", "red outside violet");
        ck(rd.secondaryAngleVioletRad > rd.secondaryAngleRedRad + rad(2.0), "rainbow_secondary_dispersion", "violet outside red");
        // Airy function
        double ai0 = airyAi(0.0);
        double aiZero = airyAi(-2.3381074105);
        double aiPeak = airyAi(-1.0187929716);
        double aiDeriv0 = (airyAi(1e-5) - airyAi(-1e-5)) / 2e-5;
        printf("[airy] Ai(0)=%.6f Ai(-2.338)=%.2e Ai(-1.0188)=%.6f Ai'(0)=%.6f\n", ai0, aiZero, aiPeak, aiDeriv0);
        ck(absd(ai0, 0.35502805, 1e-6) && absd(aiZero, 0.0, 2e-3) && absd(aiDeriv0, -0.2588194, 1e-4) && absd(aiPeak, 0.5356567, 2e-3),
           "airy_ai_values", "standard Airy values");
        double a1 = 50e-6, a2 = 200e-6, lam = 550e-9;
        double alphaGeom = prim.geometricAngleRad;
        double alphaPeak = rainbowAiryPeakAngle(1.333, a1, lam, 1);
        double shift1 = alphaGeom - alphaPeak;
        double shift2 = alphaGeom - rainbowAiryPeakAngle(1.333, a2, lam, 1);
        double zGeom = rainbowAiryZ(1.333, a1, lam, 1, alphaGeom);
        double Ipeak = rainbowAiryIntensity(1.333, a1, lam, 1, alphaPeak);
        double Igeom = rainbowAiryIntensity(1.333, a1, lam, 1, alphaGeom);
        printf("[airy] a=50um peak=%.4f deg shift=%.4f deg (a=200um shift=%.4f) ratio=%.3f z(geom)=%.3e Ipeak=%.4f Igeom=%.4f\n",
               deg(alphaPeak), deg(shift1), deg(shift2), shift1 / shift2, zGeom, Ipeak, Igeom);
        ck(shift1 > 0.0 && deg(shift1) > 0.5 && deg(shift1) < 5.0, "rainbow_airy_peak_inside", "peak on bright side inside bow");
        ck(rel(shift1 / shift2, std::pow(4.0, 2.0 / 3.0), 0.02), "rainbow_airy_scale_lambda_a", "shift ~ (lambda/a)^(2/3)");
        ck(absd(zGeom, 0.0, 1e-3) && Ipeak > Igeom, "rainbow_airy_caustic", "z=0 at geometric caustic, Airy peak brighter");
    }

    // ================= surface BRDF =================
    {
        SurfaceBRDF lam; lam.kind = SurfaceKind::Lambertian; lam.albedo = 0.5;
        double wi[3] = {0.0, 0.0, 1.0}, wo[3] = {std::sin(0.5), 0.0, std::cos(0.5)};
        ck(absd(lam.eval(wi, wo), 0.5 / kPi, 1e-12), "brdf_lambertian", "rho/pi");
        double d[3] = {0.0, 0.0, -1.0}, out[3];
        double w = lam.sample(d, 0.3, 0.6, 0.5, out);
        ck(absd(w, 0.5, 1e-12) && out[2] > 0.0, "brdf_lambertian_sample", "weight=albedo");
        SurfaceBRDF ggx; ggx.kind = SurfaceKind::GGX; ggx.albedo = 0.2; ggx.specularWeight = 0.8; ggx.roughness = 0.35; ggx.ior = cplx(1.5, 0.0);
        double a[3] = {0.3, 0.2, std::sqrt(1.0 - 0.13)}, b[3] = {-0.4, 0.1, std::sqrt(1.0 - 0.17)};
        double e1 = ggx.eval(a, b), e2 = ggx.eval(b, a);
        printf("[brdf] GGX f(a,b)=%.6f f(b,a)=%.6f\n", e1, e2);
        ck(rel(e1, e2, 1e-12), "brdf_ggx_reciprocity", "f_r(wi,wo)=f_r(wo,wi)");
        SurfaceBRDF sm; sm.kind = SurfaceKind::SmoothFresnel; sm.ior = cplx(1.5, 0.0);
        double d60[3] = {std::sin(rad(60.0)), 0.0, -std::cos(rad(60.0))};
        double w60 = sm.sample(d60, 0.5, 0.5, 0.5, out);
        double Rf = fresnelComplex(cplx(1, 0), cplx(1.5, 0), rad(60.0)).Runpolarized;
        printf("[brdf] smooth Fresnel weight=%.5f analytic=%.5f outz=%.4f\n", w60, Rf, out[2]);
        ck(absd(w60, Rf, 1e-12) && absd(out[2], std::cos(rad(60.0)), 1e-12), "brdf_fresnel_sample", "reflect + Fresnel weight");
        // GGX sampling average reflectance for a rough dielectric slab against black
        // GGX mixture sampling must be an unbiased estimator of
        // R(wi) = integral eval(wi,wo) cos(theta_o) dOmega for every specularWeight.
        // (Previously the specular branch returned fspec*cos/pdf without branch
        // probability and the diffuse branch (1-ws)*albedo, so mixed-lobe flux was
        // attenuated by the selection probability; ws=0.5 gave 0.153 vs 0.278.)
        double wi60[3] = {std::sin(rad(60.0)), 0.0, std::cos(rad(60.0))};
        SurfaceBRDF mix; mix.kind = SurfaceKind::GGX; mix.albedo = 0.5; mix.roughness = 0.35; mix.ior = cplx(1.5, 0.0);
        mix.specularWeight = 1.0;
        double RspecQuad = brdfHemisphericalReflectance(mix, wi60);
        mix.specularWeight = 0.0;
        double RdiffQuad = brdfHemisphericalReflectance(mix, wi60);
        printf("[brdf] GGX quadrature 60deg: R_spec=%.6f R_diff=%.6f (albedo 0.5)\n", RspecQuad, RdiffQuad);
        ck(absd(RdiffQuad, 0.5, 1e-9), "brdf_ggx_diffuse_endpoint", "ws=0 quadrature equals albedo");
        bool mixOk = true;
        double worstMix = 0.0;
        const int NMIX = 200000;
        for (double ws : {0.0, 0.25, 0.5, 0.8, 1.0}) {
            mix.specularWeight = ws;
            double Rquad = brdfHemisphericalReflectance(mix, wi60);
            double expected = ws * RspecQuad + (1.0 - ws) * 0.5;
            double sum = 0.0;
            for (int i = 0; i < NMIX; ++i) {
                double u1 = std::fmod(0.7548776662466927 * (i + 0.5), 1.0);
                double u2 = std::fmod(0.5698402909980532 * (i + 0.5), 1.0);
                double u3 = (i + 0.5) / NMIX; // stratified branch selection
                double woS[3];
                sum += mix.sample(d60, u1, u2, u3, woS);
            }
            double Rmc = sum / NMIX;
            double err = std::fabs(Rmc - Rquad);
            worstMix = std::max(worstMix, err);
            printf("[brdf] GGX mixture ws=%.2f: MC=%.5f quad=%.5f expected=%.5f abs_err=%.5f\n",
                   ws, Rmc, Rquad, expected, err);
            if (!(std::fabs(Rquad - expected) < 1e-9) || !(err < 0.004) || !(Rmc >= -1e-9 && Rmc <= 1.0)) mixOk = false;
        }
        ck(mixOk, "brdf_ggx_mc_matches_eval_quadrature", "unbiased mixture sampling ws=0/0.25/0.5/0.8/1 vs eval quadrature");
        // Energy conservation: albedo=1 mixture reflectance = ws*R_spec + (1-ws) <= 1
        mix.albedo = 1.0;
        mix.specularWeight = 1.0;
        double RspecOne = brdfHemisphericalReflectance(mix, wi60);
        mix.specularWeight = 0.5;
        double RmixOne = brdfHemisphericalReflectance(mix, wi60);
        mix.specularWeight = 0.0;
        double sumDiffOne = 0.0;
        for (int i = 0; i < 1000; ++i) {
            double wD = mix.sample(d60, (i + 0.5) / 1000.0, std::fmod(0.61803398875 * (i + 0.5), 1.0), 0.5, out);
            sumDiffOne += wD;
        }
        printf("[brdf] GGX energy: R_spec(albedo=1)=%.5f R_mix(ws=0.5,albedo=1)=%.5f expected=%.5f diffuse sample=%.6f\n",
               RspecOne, RmixOne, 0.5 * RspecOne + 0.5, sumDiffOne / 1000.0);
        ck(RspecOne > 0.0 && RspecOne <= 1.0 && RmixOne <= 1.0 + 1e-9 &&
           absd(RmixOne, 0.5 * RspecOne + 0.5, 1e-9) && absd(sumDiffOne / 1000.0, 1.0, 1e-12),
           "brdf_ggx_mixture_energy", "single-scatter spec <=1, mixture R linear and <=1, pure diffuse albedo 1");
        // Same mixture through mcSlabFlux over a vacuum/GGX bottom: flux estimator
        // and eval() quadrature must agree for all mixed weights (critic repro).
        MCScene scvggx;
        scvggx.medium.setUniform(0.0, 0.0, 1.0, 1.0, 1.0);
        scvggx.bottom.kind = SurfaceKind::GGX;
        scvggx.bottom.albedo = 0.5;
        scvggx.bottom.roughness = 0.35;
        scvggx.bottom.ior = cplx(1.5, 0.0);
        bool slabOk = true;
        double worstSlab = 0.0;
        for (double ws : {0.25, 0.5, 0.8}) {
            scvggx.bottom.specularWeight = ws;
            double Rquad = brdfHemisphericalReflectance(scvggx.bottom, wi60);
            MCFluxOptions og;
            og.incidentDir[0] = wi60[0]; og.incidentDir[1] = 0.0; og.incidentDir[2] = -wi60[2];
            og.nPhotons = 200000; og.seed = 0xC0FFEEULL + static_cast<uint64_t>(ws * 1000.0);
            og.maxScatter = 4;
            og.useRussianRoulette = false; // exact per-photon energy accounting
            MCFluxResult rg = mcSlabFlux(scvggx, og);
            double err = std::fabs(rg.reflectance - Rquad);
            worstSlab = std::max(worstSlab, err);
            printf("[mc] vacuum GGX ws=%.2f: R=%.5f (quad %.5f, ratio %.4f) A=%.5f sum=%.6f\n",
                   ws, rg.reflectance, Rquad, rg.reflectance / Rquad, rg.absorptance, rg.energySum());
            if (!(err < 0.008) || !(std::fabs(rg.energySum() - 1.0) < 1e-9)) slabOk = false;
        }
        ck(slabOk, "mc_ggx_mixture_matches_eval", "vacuum/GGX flux matches eval quadrature for ws=0.25/0.5/0.8");
    }

    // ================= analytic two-stream =================
    {
        TwoStreamFlux f0 = twoStreamDiffuseIsotropic(0.5, 0.0, 1.0);
        TwoStreamFlux f1 = twoStreamDiffuseIsotropic(0.2, 1.0, 1.0);
        TwoStreamFlux fc = twoStreamDiffuseIsotropic(0.0, 2.0, 1.0);
        printf("[2stream] abs-only T=%.5f (e^-1=%.5f) | mixed R=%.4f T=%.4f A=%.4f | cons R+T=%.8f\n",
               f0.transmittance, std::exp(-1.0), f1.reflectance, f1.transmittance, f1.absorptance, fc.reflectance + fc.transmittance);
        ck(absd(f0.transmittance, std::exp(-1.0), 1e-12), "2stream_absorption_limit", "T=e^{-2 tau} with mu=1/2");
        ck(absd(f1.reflectance + f1.transmittance + f1.absorptance, 1.0, 1e-12), "2stream_energy", "R+T+A=1");
        ck(absd(fc.reflectance + fc.transmittance, 1.0, 1e-12) && absd(fc.reflectance, 2.0 / 3.0, 1e-12),
           "2stream_conservative", "tau=2: R=tau/(1+tau)=2/3");
        // Optically thick slabs: textbook exp(+2 lambda tau) overflows for
        // 2 lambda tau > 709; the negative-exponential form must stay finite.
        TwoStreamFlux t450 = twoStreamDiffuseIsotropic(150.0, 300.0, 1.0); // tau=450, omega=2/3
        double u23 = std::sqrt(1.0 - 2.0 / 3.0);
        double rInf23 = (1.0 - u23) / (1.0 + u23);
        bool fin450 = std::isfinite(t450.reflectance) && std::isfinite(t450.transmittance) && std::isfinite(t450.absorptance);
        printf("[2stream] tau=450 omega=2/3: R=%.9f (R_inf=%.9f) T=%.3e A=%.9f finite=%d\n",
               t450.reflectance, rInf23, t450.transmittance, t450.absorptance, (int)fin450);
        ck(fin450 && absd(t450.reflectance, rInf23, 1e-9) && absd(t450.absorptance, 1.0 - rInf23, 1e-9) &&
           t450.transmittance >= 0.0 && t450.transmittance < 1e-200 && absd((t450.reflectance + t450.transmittance + t450.absorptance), 1.0, 1e-12),
           "2stream_thick_tau450_finite", "tau=450: finite R=R_inf, T underflows gracefully, R+T+A=1");
        TwoStreamFlux t150 = twoStreamDiffuseIsotropic(50.0, 100.0, 1.0); // tau=150
        bool fin150 = std::isfinite(t150.reflectance) && std::isfinite(t150.transmittance) && std::isfinite(t150.absorptance);
        double t150Expect = 2.0 * (2.0 * u23) * std::exp(-2.0 * u23 * 150.0) /
                            (4.0 * u23 + (1.0 - u23) * (1.0 - u23) * (1.0 - std::exp(-4.0 * u23 * 150.0)));
        printf("[2stream] tau=150 omega=2/3: R=%.9f T=%.6e (expect %.6e) A=%.9f\n",
               t150.reflectance, t150.transmittance, t150Expect, t150.absorptance);
        ck(fin150 && absd(t150.reflectance, rInf23, 1e-9) && rel(t150.transmittance, t150Expect, 1e-6) &&
           absd((t150.reflectance + t150.transmittance + t150.absorptance), 1.0, 1e-12), "2stream_tau150_finite", "tau=150 finite and matches analytic T");
        // Sweep omega x tau for finiteness, bounds, energy conservation, asymptotes.
        bool sweepOk = true;
        double sweepWorstEnergy = 0.0;
        for (double omega : {0.0, 0.25, 0.5, 2.0 / 3.0, 0.9, 0.99, 1.0 - 1e-12, 1.0}) {
            for (double tau : {1e-6, 1.0, 10.0, 150.0, 450.0, 1e4, 1e8}) {
                TwoStreamFlux f = twoStreamDiffuseIsotropic(1.0 - omega, omega, tau);
                bool fin = std::isfinite(f.reflectance) && std::isfinite(f.transmittance) && std::isfinite(f.absorptance);
                double e = f.reflectance + f.transmittance + f.absorptance;
                sweepWorstEnergy = std::max(sweepWorstEnergy, std::fabs(e - 1.0));
                bool rangeOk = f.reflectance >= 0.0 && f.reflectance <= 1.0 &&
                               f.transmittance >= 0.0 && f.transmittance <= 1.0 &&
                               f.absorptance >= -1e-15 && f.absorptance <= 1.0;
                if (!fin || !rangeOk || !(std::fabs(e - 1.0) < 1e-12)) sweepOk = false;
                if (omega < 1.0 && 4.0 * std::sqrt(1.0 - omega) * tau > 1000.0) {
                    // Deep optical depth in the absorbing sense: exp(-2 lambda tau) < 1e-217,
                    // so R equals the semi-infinite limit and T underflows to ~0.
                    double uu = std::sqrt(1.0 - omega);
                    double rinf = (1.0 - uu) / (1.0 + uu);
                    if (!(std::fabs(f.reflectance - rinf) < 1e-12) || !(f.transmittance < 1e-200)) sweepOk = false;
                }
            }
        }
        printf("[2stream] sweep omega x tau: all finite/in [0,1], worst |R+T+A-1|=%.2e\n", sweepWorstEnergy);
        ck(sweepOk, "2stream_thick_omega_tau_sweep", "8 omega (incl 2/3, 0.99, 1) x 7 tau incl 450, 1e4, 1e8: finite, energy=1, asymptotes");
        // Classic textbook form (valid when 2 lambda tau < 709) must agree to machine precision.
        bool classicOk = true;
        for (double omega : {0.1, 0.4, 2.0 / 3.0, 0.9}) {
            for (double tau : {0.05, 0.5, 2.0, 10.0}) {
                TwoStreamFlux f = twoStreamDiffuseIsotropic(1.0 - omega, omega, tau);
                double A = 2.0 - omega;
                double lam2 = 2.0 * std::sqrt(1.0 - omega);
                double e2 = std::exp(2.0 * lam2 * tau);
                double D = (A + lam2) * e2 - (A - lam2);
                double Rref = omega * (e2 - 1.0) / D;
                double Tref = 2.0 * lam2 * std::exp(lam2 * tau) / D;
                if (std::fabs(f.reflectance - Rref) > 1e-12 || std::fabs(f.transmittance - Tref) > 1e-12) classicOk = false;
            }
        }
        ck(classicOk, "2stream_matches_classic_form", "stable form equals textbook formula for tau<=10 to 1e-12");
        // Thickness limits: zero slab, ultra-thin, ultra-thick, near-conservative.
        TwoStreamFlux tZero = twoStreamDiffuseIsotropic(0.5, 1.0, 0.0);
        TwoStreamFlux tThin = twoStreamDiffuseIsotropic(0.5, 1.0, 1e-9);
        TwoStreamFlux tHuge = twoStreamDiffuseIsotropic(0.5, 1.0, 1e12);
        TwoStreamFlux tCons450 = twoStreamDiffuseIsotropic(0.0, 1.0, 450.0);
        TwoStreamFlux tNearCons = twoStreamDiffuseIsotropic(1e-12, 1.0, 100.0);
        double uA = std::sqrt(1.0 - 1.0 / 1.5); // omega = 1.0/1.5 = 2/3 for (0.5,1.0)
        double rInfA = (1.0 - uA) / (1.0 + uA);
        printf("[2stream] limits: L=0 T=%.9f | L=1e-9 T=%.9f | L=1e12 R=%.9f (Rinf %.9f) | cons tau=450 R=%.9f | near-cons R=%.9f\n",
               tZero.transmittance, tThin.transmittance, tHuge.reflectance, rInfA,
               tCons450.reflectance, tNearCons.reflectance);
        ck(absd(tZero.transmittance, 1.0, 1e-15) && absd(tZero.reflectance, 0.0, 1e-15) &&
           tThin.transmittance > 0.999999 && tThin.transmittance < 1.0 && absd((tThin.reflectance + tThin.transmittance + tThin.absorptance), 1.0, 1e-12) &&
           std::isfinite(tHuge.reflectance) && absd(tHuge.reflectance, rInfA, 1e-9) && tHuge.transmittance < 1e-200 &&
           absd(tCons450.reflectance, 450.0 / 451.0, 1e-12) && absd(tCons450.transmittance, 1.0 / 451.0, 1e-12) &&
           std::isfinite(tNearCons.reflectance) && absd((tNearCons.reflectance + tNearCons.transmittance + tNearCons.absorptance), 1.0, 1e-12) &&
           tNearCons.reflectance > 0.98 && tNearCons.reflectance < 1.0,
           "2stream_thickness_limits", "L=0/thin/huge, conservative tau=450, near-conservative all finite & conserving");
    }

    // ================= Monte Carlo radiative transfer =================
    {
        // 1. homogeneous Beer-Lambert pure absorption
        MCScene sc;
        sc.medium.setUniform(0.5, 0.0, 1.0, 1.0, 4.0);
        sc.bottom.kind = SurfaceKind::Transparent;
        MCFluxOptions o;
        o.incidentDir[0] = 0; o.incidentDir[1] = 0; o.incidentDir[2] = -1;
        o.nPhotons = 200000; o.seed = 12345; o.maxScatter = 64;
        MCFluxResult r = mcSlabFlux(sc, o);
        printf("[mc] Beer absorption R=%.5f T=%.5f (exact %.5f) A=%.5f sum=%.6f\n", r.reflectance, r.transmittance, std::exp(-2.0), r.absorptance, r.energySum());
        ck(absd(r.transmittance, std::exp(-2.0), 0.006) && r.reflectance < 1e-9 && absd(r.energySum(), 1.0, 1e-9),
           "mc_beer_lambert", "homogeneous pure absorption T=exp(-tau)");
        // 2. oblique Beer-Lambert
        MCFluxOptions oo = o; oo.incidentDir[0] = std::sin(rad(60.0)); oo.incidentDir[2] = -std::cos(rad(60.0)); oo.nPhotons = 200000; oo.seed = 222;
        MCFluxResult ro = mcSlabFlux(sc, oo);
        printf("[mc] oblique 60deg T=%.5f expected=%.5f\n", ro.transmittance, std::exp(-4.0));
        ck(absd(ro.transmittance, std::exp(-4.0), 0.006), "mc_beer_oblique", "path length / mu0");
        // 3. inhomogeneous two-layer absorption (delta tracking)
        MCScene sci;
        sci.medium.setZProfile({0.8, 0.2}, {0.0, 0.0}, 1.0, 1.0, 4.0);
        sci.bottom.kind = SurfaceKind::Transparent;
        MCFluxOptions oi = o; oi.seed = 333; oi.nPhotons = 200000;
        MCFluxResult ri = mcSlabFlux(sci, oi);
        printf("[mc] inhomogeneous 2-layer T=%.5f expected=%.5f (sum sigma dz=2.0)\n", ri.transmittance, std::exp(-2.0));
        ck(absd(ri.transmittance, std::exp(-2.0), 0.006), "mc_inhomogeneous_beer", "delta tracking two-layer");
        // 3D x-inhomogeneous medium: two vertical columns with different absorption
        MediumGrid gEmpty;
        gEmpty.setZProfile({}, {}, 1.0, 1.0, 2.0);
        bool emptySafe = gEmpty.nz == 1 && gEmpty.sigmaA.size() == 1 && gEmpty.sigmaS[0] == 0.0 &&
                         gEmpty.sigmaA[0] == 0.0 && gEmpty.majorantSigmaT == 0.0;
        gEmpty.setZProfile({0.3, 0.7}, {}, 1.0, 1.0, 2.0);
        emptySafe = emptySafe && gEmpty.nz == 1 && gEmpty.sigmaA[0] == 0.0 && gEmpty.sigmaS[0] == 0.0;
        printf("[mc] setZProfile empty/short profile safe=%d nz=%d\n", (int)emptySafe, gEmpty.nz);
        ck(emptySafe, "grid_set_zprofile_empty_safe", "empty or short profiles zero-filled, no OOB");
        MCScene sc3;
        sc3.medium.resize(2, 1, 1, 2.0, 1.0, 1.0);
        sc3.medium.sigmaA[0] = 0.5; sc3.medium.sigmaA[1] = 1.5;
        // Deliberately leave majorantSigmaT at its stale 0 from resize(): mcSlabFlux
        // must recompute/guard it for manually edited 3D grids.
        sc3.bottom.kind = SurfaceKind::Transparent;
        MCFluxOptions o3 = o; o3.seed = 3434; o3.nPhotons = 200000;
        MCFluxResult r3 = mcSlabFlux(sc3, o3);
        double Tcol = 0.5 * (std::exp(-0.5) + std::exp(-1.5));
        printf("[mc] 3D x-inhomogeneous columns (stale majorant=%g): T=%.5f expected=%.5f\n",
               sc3.medium.majorantSigmaT, r3.transmittance, Tcol);
        ck(absd(r3.transmittance, Tcol, 0.006) && sc3.medium.majorantSigmaT == 0.0,
           "mc_3d_inhomogeneous_columns", "x-varying delta tracking with auto-computed majorant");
        // Same defensive majorant check on the backward radiance path tracer.
        {
            MCScene sr3;
            sr3.medium.resize(1, 1, 2, 1.0, 1.0, 1.0);
            sr3.medium.sigmaA[0] = 0.5; sr3.medium.sigmaA[1] = 1.5; // stale majorant = 0
            sr3.bottom.kind = SurfaceKind::Black;
            MCRadianceOptions or3;
            or3.nSamples = 150000; or3.seed = 3435; or3.sunRadiance = 0.0; or3.backgroundRadiance = 1.0;
            or3.rrThreshold = 0.001;
            double tdUp[3] = {0.0, 0.0, 1.0};
            MCRadianceResult rr3 = mcRadiance(sr3, 0.5, 0.5, 1e-7, tdUp, or3);
            printf("[mc] 3D manual-z radiance (stale majorant=%g): L=%.5f expected=%.5f stdErr=%.4f\n",
                   sr3.medium.majorantSigmaT, rr3.radiance, std::exp(-1.0), rr3.stdErr);
            ck(absd(rr3.radiance, std::exp(-1.0), 0.01) && sr3.medium.majorantSigmaT == 0.0 && rr3.backgroundHits > 0,
               "mc_radiance_auto_majorant", "mcRadiance recomputes majorant for manually edited grid");
        }
        // 4. conservative scattering energy conservation
        MCScene scc;
        scc.medium.setUniform(0.0, 2.0, 1.0, 1.0, 1.0);
        scc.bottom.kind = SurfaceKind::Transparent;
        scc.phases.push_back(isotropicPhase());
        MCFluxOptions oc = o; oc.seed = 444; oc.nPhotons = 200000; oc.maxScatter = 2000;
        MCFluxResult rc = mcSlabFlux(scc, oc);
        printf("[mc] conservative scattering R=%.4f T=%.4f R+T=%.5f\n", rc.reflectance, rc.transmittance, rc.reflectance + rc.transmittance);
        ck(absd(rc.reflectance + rc.transmittance, 1.0, 0.008) && rc.absorptance < 1e-9, "mc_conservative_energy", "R+T=1 for albedo=1");
        // 5. two-stream comparison (diffuse incidence)
        MCScene sc2s;
        sc2s.medium.setUniform(0.2, 1.0, 1.0, 1.0, 1.0);
        sc2s.bottom.kind = SurfaceKind::Transparent;
        sc2s.phases.push_back(isotropicPhase());
        MCFluxOptions od = o; od.seed = 555; od.nPhotons = 300000; od.diffuseIncident = true; od.maxScatter = 2000;
        MCFluxResult rd2 = mcSlabFlux(sc2s, od);
        TwoStreamFlux ts = twoStreamDiffuseIsotropic(0.2, 1.0, 1.0);
        printf("[mc] two-stream diffuse: MC R=%.4f T=%.4f A=%.4f | analytic R=%.4f T=%.4f A=%.4f\n",
               rd2.reflectance, rd2.transmittance, rd2.absorptance, ts.reflectance, ts.transmittance, ts.absorptance);
        ck(absd(rd2.reflectance, ts.reflectance, 0.06) && absd(rd2.transmittance, ts.transmittance, 0.06) &&
           absd(rd2.reflectance + rd2.transmittance, ts.reflectance + ts.transmittance, 0.02) &&
           absd(rd2.absorptance, ts.absorptance, 0.02) &&
           absd(rd2.reflectance + rd2.transmittance + rd2.absorptance, 1.0, 0.01),
           "mc_vs_two_stream", "diffuse isotropic slab: total escape/absorption within 0.02, R/T split within closure 0.06");
        // 6. surface BRDF in vacuum: Lambertian albedo 0.5
        MCScene scv; scv.medium.setUniform(0.0, 0.0, 1.0, 1.0, 1.0);
        scv.bottom.kind = SurfaceKind::Lambertian; scv.bottom.albedo = 0.5;
        MCFluxOptions ov = o; ov.seed = 666; ov.nPhotons = 50000;
        MCFluxResult rv = mcSlabFlux(scv, ov);
        printf("[mc] vacuum Lambertian 0.5: R=%.4f A=%.4f\n", rv.reflectance, rv.absorptance);
        ck(absd(rv.reflectance, 0.5, 0.008) && absd(rv.absorptance, 0.5, 0.008), "mc_surface_lambertian", "R=albedo");
        MCScene scf; scf.medium.setUniform(0.0, 0.0, 1.0, 1.0, 1.0);
        scf.bottom.kind = SurfaceKind::SmoothFresnel; scf.bottom.ior = cplx(1.5, 0.0);
        MCFluxOptions of = o; of.seed = 777; of.nPhotons = 100000;
        MCFluxResult rf = mcSlabFlux(scf, of);
        printf("[mc] vacuum smooth Fresnel n=1.5: R=%.4f (0.04) A=%.4f\n", rf.reflectance, rf.absorptance);
        ck(absd(rf.reflectance, 0.04, 0.004), "mc_surface_fresnel", "R=0.04");
        // 7. RR unbiasedness & energy with absorbing scattering slab
        MCScene scr; scr.medium.setUniform(0.5, 1.0, 1.0, 1.0, 3.0);
        scr.bottom.kind = SurfaceKind::Lambertian; scr.bottom.albedo = 0.3;
        scr.phases.push_back(isotropicPhase());
        MCFluxOptions orr = o; orr.seed = 888; orr.nPhotons = 100000; orr.maxScatter = 2000;
        MCFluxResult rrr = mcSlabFlux(scr, orr);
        MCFluxOptions orr0 = orr; orr0.useRussianRoulette = false; orr0.seed = 999;
        MCFluxResult rrr0 = mcSlabFlux(scr, orr0);
        printf("[mc] RR on: R=%.4f T=%.4f A=%.4f sum=%.5f kills=%lld | RR off R=%.4f T=%.4f A=%.4f sum=%.5f\n",
               rrr.reflectance, rrr.transmittance, rrr.absorptance, rrr.energySum(), rrr.nRussianRouletteKills,
               rrr0.reflectance, rrr0.transmittance, rrr0.absorptance, rrr0.energySum());
        ck(absd(rrr.energySum(), 1.0, 0.012) && rrr.nRussianRouletteKills > 0 && absd(rrr.reflectance, rrr0.reflectance, 0.02) &&
           absd(rrr.transmittance, rrr0.transmittance, 0.02), "mc_russian_roulette", "unbiased, energy conserved");
        // 8. Mie phase function transport energy (cloud-like forward scattering)
        PSD cloud; cloud.kind = PSDKind::Lognormal; cloud.rMinM = 1e-7; cloud.rMaxM = 1e-3; cloud.r0M = 8e-6; cloud.sigma = 0.25; cloud.numberDensityM3 = 1e8;
        MCScene scm;
        scm.medium.setUniform(0.0, 2.0, 1.0, 1.0, 1.0);
        scm.bottom.kind = SurfaceKind::Transparent;
        scm.phases.push_back(polydisperseMiePhaseFunction(cloud, 550e-9, cplx(1.33, 0.0), 256, 1.0, 8));
        MCFluxOptions om = o; om.seed = 1010; om.nPhotons = 100000; om.maxScatter = 2000;
        MCFluxResult rm = mcSlabFlux(scm, om);
        printf("[mc] Mie phase cloud slab: R=%.4f T=%.4f R+T=%.5f g=%.3f\n", rm.reflectance, rm.transmittance, rm.reflectance + rm.transmittance, scm.phases[0].g);
        ck(absd(rm.reflectance + rm.transmittance, 1.0, 0.012) && scm.phases[0].g > 0.7 && rm.transmittance > rm.reflectance,
           "mc_mie_phase_energy", "forward phase transmits more, R+T=1");

        // ---- radiance path tracing ----
        // 9. background radiance through pure absorbing slab
        MCScene sb; sb.medium.setUniform(0.5, 0.0, 1.0, 1.0, 2.0); sb.bottom.kind = SurfaceKind::Black;
        MCRadianceOptions ob; ob.nSamples = 120000; ob.seed = 2020; ob.sunRadiance = 0.0; ob.backgroundRadiance = 1.0;
        double td[3] = {0.0, 0.0, 1.0};
        MCRadianceResult rb = mcRadiance(sb, 0.5, 0.5, 1e-7, td, ob);
        printf("[mc] background through slab: L=%.4f (exact %.4f) stdErr=%.4f\n", rb.radiance, std::exp(-1.0), rb.stdErr);
        ck(absd(rb.radiance, std::exp(-1.0), 0.008) && rb.backgroundHits > 0, "mc_background_radiance", "Beer-Lambert background");
        // 10. NEE single scattering analytic (isotropic, normal incidence)
        MCScene ss; ss.medium.setUniform(0.95, 0.05, 1.0, 1.0, 0.2); ss.bottom.kind = SurfaceKind::Black;
        ss.phases.push_back(isotropicPhase());
        MCRadianceOptions os; os.nSamples = 300000; os.seed = 3030; os.sunRadiance = 1.0; os.sunDir[0] = 0; os.sunDir[1] = 0; os.sunDir[2] = -1; os.backgroundRadiance = 0.0; os.rrThreshold = 0.001;
        double tdd[3] = {0.0, 0.0, -1.0};
        MCRadianceResult rs = mcRadiance(ss, 0.5, 0.5, 0.2 - 1e-7, tdd, os);
        double tauS = 0.2, sigT = 1.0, sigS = 0.05;
        double L1 = (sigS / (4.0 * kPi)) * (1.0 - std::exp(-2.0 * tauS)) / (2.0 * sigT);
        printf("[mc] NEE single scatter: L=%.6e analytic1=%.6e ratio=%.3f stdErr=%.2e nee=%lld\n", rs.radiance, L1, rs.radiance / L1, rs.stdErr, rs.neeContributions);
        ck(rel(rs.radiance, L1, 0.04) && rs.neeContributions > 0, "mc_nee_single_scattering", "matches analytic single-scatter radiance");
        // 11. reciprocity: L(theta_i -> theta_o)/mu_i == L(theta_o -> theta_i)/mu_o
        MCScene sr; sr.medium.setUniform(0.2, 1.0, 1.0, 1.0, 1.0); sr.bottom.kind = SurfaceKind::Black;
        sr.phases.push_back(isotropicPhase());
        MCRadianceOptions or1; or1.nSamples = 150000; or1.seed = 4040; or1.sunRadiance = 1.0; or1.rrThreshold = 0.01;
        double thi = rad(30.0), tho = rad(45.0);
        or1.sunDir[0] = std::sin(thi); or1.sunDir[1] = 0.0; or1.sunDir[2] = -std::cos(thi);
        double tr1[3] = {std::sin(tho), 0.0, -std::cos(tho)};
        MCRadianceResult r1 = mcRadiance(sr, 0.5, 0.5, 1.0 - 1e-7, tr1, or1);
        MCRadianceOptions or2 = or1; or2.seed = 5050;
        or2.sunDir[0] = std::sin(tho); or2.sunDir[1] = 0.0; or2.sunDir[2] = -std::cos(tho);
        double tr2[3] = {std::sin(thi), 0.0, -std::cos(thi)};
        MCRadianceResult r2 = mcRadiance(sr, 0.5, 0.5, 1.0 - 1e-7, tr2, or2);
        double q1 = r1.radiance / std::cos(thi), q2 = r2.radiance / std::cos(tho);
        printf("[mc] reciprocity L1=%.5e L2=%.5e ratio L1/mu_i / (L2/mu_o)=%.4f (stdErr rel %.3f)\n", r1.radiance, r2.radiance, q1 / q2, r1.stdErr / r1.radiance);
        ck(rel(q1, q2, 0.08), "mc_reciprocity", "BRDF reciprocity L/mu symmetric");
    }

    printf("\n[spectral_rt] SUMMARY: %d passed, %d failed\n", passes, fails);
    return fails ? 1 : 0;
}
