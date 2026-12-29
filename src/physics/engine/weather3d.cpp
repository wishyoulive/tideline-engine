#include "physics/engine/weather3d.h"
#include <algorithm>
#include <cmath>

namespace tl::phys::w3d {

namespace {
constexpr double cloudShape = 10.0, iceShape = 5.0; // gamma shape, not the exponent
constexpr double nucleusMass = 4.0*kPi*WaterDensity/3.0*1e-18; // 1 um volume radius
constexpr double rainN0 = 8e6; // Marshall-Palmer intercept [m^-4]
constexpr double swCloudScale[5] = {1.05,1.0,0.97,0.94,0.90};

// The zeroth moment is carried per kg dry air, just like the cloud mass.
// A newly cloudy cell activates the specified aerosol population up to the
// number supportable by its mass. Evaporation shrinks the drops down to
// the nucleus scale before returning the last particles to the reservoir.
inline double activeDrops(double liquid, double count, double rho, double target) {
    if (!(liquid>0)) return 0;
    return std::min(liquid/nucleusMass,count>0 ? count : target/rho);
}

// Gamma radius distribution n(r) proportional to r^(nu-1) exp(-r/b).
// M3/M2 = b*(nu+2), M3/M0 = b^3*nu*(nu+1)*(nu+2).
inline double radiusM(double mass, double number, double density, double nu) {
    if (!(mass>0) || !(number>0)) return 0;
    return std::cbrt((3*mass/(4*kPi*density*number))*
                     ((nu+2)*(nu+2)/(nu*(nu+1))));
}
inline double inverseRainSlope(double rainKgM3) {
    return std::sqrt(std::sqrt(rainKgM3/(kPi*WaterDensity*rainN0)));
}
inline double depthOf(double path, double density, double re) {
    return re>0 ? 1.5*path/(density*re) : 0;
}
inline double radiusOf(double path, double density, double depth) {
    return depth>0 ? 1.5*path/(density*depth) : 0;
}
} // namespace


// ============================================================================
// 1. Moist thermodynamics
// ============================================================================
double satMixingRatio(double T, double p, bool ice) {
    double es = ice ? satVaporPressureIce(T) : satVaporPressureWater(T);
    es = std::min(es, 0.99 * p);
    es = std::max(es, 1e-8);
    return Eps * es / std::max(p - es, 1.0);
}
double dSatMixingRatioDT(double T, double p, bool ice) {
    double es = ice ? satVaporPressureIce(T) : satVaporPressureWater(T);
    es = std::min(es, 0.99 * p);
    double L = ice ? latentHeatSublimation(T) : latentHeatVaporisation(T);
    double desdT = es * L / (Rv * T * T); // Clausius-Clapeyron
    return Eps * p / ((p - es) * (p - es)) * desdT;
}
double exnerFunction(double p) { return std::pow(std::max(p, 1.0) / P00, Kappa); }
double tempFromTheta(double theta, double p) { return theta * exnerFunction(p); }
double thetaFromTemp(double T, double p) { return T / exnerFunction(p); }

double virtualPotentialTemperature(double theta, double qv, double qc, double qi, double qr, double qs) {
    // Standard virtual temperature: Tv = T (1 + 0.608 qv - q_cond); same factor for theta.
    double qcond = qc + qi + qr + qs;
    return theta * (1.0 + 0.608 * std::max(qv, 0.0) - std::max(qcond, 0.0));
}
double moistStaticEnergy(double T, double z, double qv, double qc, double qi, double qr, double qs) {
    // Constant reference latent heats (Lv0, Lf0) match saturationAdjust() and
    // totalMoistEnthalpyJ(); liquid cloud/rain have zero latent term relative to
    // the liquid reference state. g*z uses standard gravity G0 (diagnostic).
    (void)qc; (void)qr;
    return Cpd * T + G0 * z + Lv0 * qv - Lf0 * (qi + qs);
}
double lclHeightM(double T, double qv, double p) {
    // Lifting condensation level: lift parcel dry-adiabatically (constant theta and
    // mixing ratio) until qv = qs(T',p'); then z = cp/g (T - T') from dry adiabatic
    // hydrostatic balance.  Exact (not an Espy approximation).
    if (qv <= 1e-9 || p <= 100.0) return 0.0;
    double qsat0 = satMixingRatio(T, p, false);
    if (qv >= qsat0) return 0.0;
    double theta = thetaFromTemp(T, p);
    double lo = 0.2 * p, hi = p;
    for (int it = 0; it < 80; ++it) {
        double mid = 0.5 * (lo + hi);
        double Tm = theta * exnerFunction(mid);
        double qs = satMixingRatio(Tm, mid, false);
        if (qs > qv) hi = mid; else lo = mid; // lower p -> lower T -> lower qs
    }
    double pLcl = 0.5 * (lo + hi);
    double TLcl = theta * exnerFunction(pLcl);
    return Cpd * (T - TLcl) / G0;
}
double moistLapseRateKPerM(double T, double p) {
    double qs = satMixingRatio(T, p, false);
    double L = latentHeatVaporisation(T);
    double dqs = dSatMixingRatioDT(T, p, false);
    // Pseudo-adiabatic lapse rate: Gamma_m = g (1 + L qs/(Rd T)) / (cp + L^2 qs/(Rv T^2))
    double num = G0 * (1.0 + L * qs / (Rd * T));
    double den = Cpd + L * L * qs / (Rv * T * T);
    (void)dqs;
    return num / den;
}

double saturationAdjust(double& T, double& qv, double& qcond, double qtotal, double p, bool ice) {
    qtotal = std::max(qtotal, 0.0);
    qv = std::max(qv, 0.0);
    qcond = std::max(qcond, 0.0);
    const double L0c = ice ? Ls0 : Lv0; // enthalpy reference (consistent with constant L in adjustment)
    double H = Cpd * T + L0c * qv;       // conserved moist enthalpy
    // Check unsaturated branch: all condensate evaporated
    double T_unsat = (H - L0c * qtotal) / Cpd;
    double qs_unsat = satMixingRatio(T_unsat, p, ice);
    double qcond_new;
    if (qtotal <= qs_unsat) {
        T = T_unsat;
        qv = qtotal;
        qcond_new = 0.0;
    } else {
        // Saturated: solve F(T) = cp T + L0c qs(T) - H = 0, monotone increasing.
        double Ta = std::clamp(T, 150.0, 420.0);
        // Initial guess from enthalpy with existing qs
        for (int it = 0; it < 12; ++it) {
            double qs = satMixingRatio(Ta, p, ice);
            double dqs = dSatMixingRatioDT(Ta, p, ice);
            double F = Cpd * Ta + L0c * qs - H;
            double dF = Cpd + L0c * dqs;
            // Newton with step limit to remain physical
            double dT = -F / dF;
            dT = std::clamp(dT, -40.0, 40.0);
            Ta += dT;
            Ta = std::clamp(Ta, 150.0, 420.0);
            if (std::fabs(F) < 1e-9 * (Cpd * 300.0)) break;
        }
        T = Ta;
        qv = satMixingRatio(T, p, ice);
        qcond_new = qtotal - qv;
        if (qcond_new < 0.0) { qv = qtotal; qcond_new = 0.0; }
    }
    // Close the discrete enthalpy budget even in the presence of a
    // residual from the finite saturation solve.
    T=(H-L0c*qv)/Cpd;
    double dcond = qcond_new - qcond;
    qcond = qcond_new;
    return dcond;
}

// ============================================================================
// 2. Reference atmosphere (US Standard Atmosphere 1976, 0-47 km)
// ============================================================================
RefState ReferenceAtmosphere::at(double z) const {
    // Layers: base geopotential altitude H_b [m], base temperature T_b [K], lapse L [K/m]
    // US Standard Atmosphere 1976 (NOAA-S/T 76-1562) Table 4.
    struct Layer { double zb, Tb, L; };
    static const Layer layers[4] = {
        {0.0,     288.15, -0.0065},
        {11000.0, 216.65,  0.0},
        {20000.0, 216.65,  0.0010},
        {32000.0, 228.65,  0.0028},
    };
    // Anchor the US76 layer structure at surfaceTemp / surfacePressure:
    // all layer base temperatures shift by dT, preserving continuity at the
    // layer boundaries (288.15 - 0.0065*11000 = 216.65) and lapse rates.
    double Tsurf = (std::isfinite(surfaceTemp) && surfaceTemp > 120.0) ? surfaceTemp : 288.15;
    double Psurf = (std::isfinite(surfacePressure) && surfacePressure > 1000.0) ? surfacePressure : 101325.0;
    double dT = Tsurf - 288.15;
    // Compute pressure at layer bases by hypsometric integration
    double pb[4];
    pb[0] = Psurf;
    for (int l = 0; l < 3; ++l) {
        double dz = layers[l + 1].zb - layers[l].zb;
        double Tb = layers[l].Tb + dT, L = layers[l].L;
        if (std::fabs(L) < 1e-12) pb[l + 1] = pb[l] * std::exp(-G0 * dz / (Rd * Tb));
        else {
            double Tt = Tb + L * dz;
            pb[l + 1] = pb[l] * std::pow(Tt / Tb, -G0 / (Rd * L));
        }
    }
    double zz = std::max(z, -2000.0);
    int l = 0;
    for (int i = 0; i < 4; ++i) if (zz >= layers[i].zb) l = i;
    double dz = zz - layers[l].zb;
    double Tb = layers[l].Tb + dT;
    double T = Tb + layers[l].L * dz;
    double p;
    if (std::fabs(layers[l].L) < 1e-12) p = pb[l] * std::exp(-G0 * dz / (Rd * Tb));
    else p = pb[l] * std::pow(T / Tb, -G0 / (Rd * layers[l].L));
    RefState s;
    s.T = T;
    s.p = p;
    s.rho = p / (Rd * T);
    s.theta = T * std::pow(P00 / p, Kappa);
    return s;
}

// ============================================================================
// 3. Model construction, grid, reference state, masks
// ============================================================================
WeatherModel3D::WeatherModel3D(const WeatherConfig& cfg)
    : cfg_(cfg) {
    // Normalize invalid grid dimensions/spacing and write the effective values
    // back into cfg_ BEFORE any allocation, so cfg_.cells()/cols() always match
    // the internal strides nx_, ny_, nz_ used for indexing.
    if (cfg_.nx < 1) cfg_.nx = 1;
    if (cfg_.ny < 1) cfg_.ny = 1;
    if (cfg_.nz < 2) cfg_.nz = 2;
    if (!(cfg_.dx > 0.0) || !std::isfinite(cfg_.dx)) cfg_.dx = 1000.0;
    if (!(cfg_.dy > 0.0) || !std::isfinite(cfg_.dy)) cfg_.dy = 1000.0;
    if (!(cfg_.dz > 0.0) || !std::isfinite(cfg_.dz)) cfg_.dz = 350.0;
    if (!std::isfinite(cfg_.zBottom)) cfg_.zBottom = 0.0;
    if (!(cfg_.cloudNumberM3>=1e6 && cfg_.cloudNumberM3<=1e10)) cfg_.cloudNumberM3=1e8;
    if (!(cfg_.iceNumberM3>=1 && cfg_.iceNumberM3<=1e10)) cfg_.iceNumberM3=1e5;
    nx_ = cfg_.nx; ny_ = cfg_.ny; nz_ = cfg_.nz;
    dx_ = cfg_.dx; dy_ = cfg_.dy; dz_ = cfg_.dz; z0_ = cfg_.zBottom;
    x0_ = 0.0;
    y0_ = 0.0;
    buildGrid();
    buildReference();
    buildLaguerre();

    const size_t ncell = cfg_.cells();
    const size_t nu = size_t(nx_ + 1) * ny_ * nz_;
    const size_t nv = size_t(nx_) * (ny_ + 1) * nz_;
    const size_t nw = size_t(nx_) * ny_ * (nz_ + 1);
    const size_t ncol = cfg_.cols();
    u.assign(nu, 0.0); v.assign(nv, 0.0); w.assign(nw, 0.0);
    theta.assign(ncell, 0.0); qv.assign(ncell, 0.0); qc.assign(ncell, 0.0);
    qi.assign(ncell, 0.0); qr.assign(ncell, 0.0); qs.assign(ncell, 0.0);
    if(cfg_.spectrumRain) cloudDrops.assign(ncell,0.0);
    tke.assign(ncell, cfg_.tkeBackground);
    phi.assign(ncell, 0.0);
    km.assign(ncell, 0.0); kh.assign(ncell, 0.0); ke.assign(ncell, 0.0);
    buoy.assign(ncell, 0.0);
    rho0Cell.assign(ncell, 1.0);
    kbot.assign(ncol, 0);
    terrain.assign(ncol, 0.0);
    surfaceT.assign(ncol, cfg_.ref.surfaceTemp);
    surfaceAlbedo.assign(ncol, 0.2);
    surfaceType.assign(ncol, 0);
    surfacePrecip.assign(ncol, 0.0);
    surfacePrecipIce.assign(ncol, 0.0);
    surfaceSWAbs.assign(ncol, 0.0);
    surfaceLWNet.assign(ncol, 0.0);
    swHeating.assign(ncell, 0.0); lwHeating.assign(ncell, 0.0); radHeating.assign(ncell, 0.0);
    swDownSurfCol.assign(ncol, 0.0); lwDownSurfCol.assign(ncol, 0.0);
    swUpToaCol.assign(ncol, 0.0); olrCol.assign(ncol, 0.0);
    sensHeatCol.assign(ncol, 0.0); latHeatCol.assign(ncol, 0.0);

    // Terrain / surface overrides from config
    if ((int)cfg_.terrainHeight.size() == nx_ * ny_) terrain = cfg_.terrainHeight;
    if ((int)cfg_.surfaceTempK.size() == nx_ * ny_) surfaceT = cfg_.surfaceTempK;
    if ((int)cfg_.surfaceType.size() == nx_ * ny_) surfaceType = cfg_.surfaceType;
    if ((int)cfg_.surfaceAlbedo.size() == nx_ * ny_) surfaceAlbedo = cfg_.surfaceAlbedo;
    else {
        for (size_t c = 0; c < ncol; ++c)
            surfaceAlbedo[c] = (surfaceType[c] == 1) ? 0.06 : 0.20;
    }
    if ((int)cfg_.surfaceTempK.size() != nx_ * ny_) {
        for (size_t c = 0; c < ncol; ++c) surfaceT[c] = cfg_.ref.surfaceTemp;
    }
    if ((int)cfg_.externalSwAbsorbed.size() == nx_ * ny_) surfaceSWAbs = cfg_.externalSwAbsorbed;
    if ((int)cfg_.externalLwNet.size() == nx_ * ny_) surfaceLWNet = cfg_.externalLwNet;
    recomputeKbot();

    // reference cell fields
    for (int k = 0; k < nz_; ++k) {
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i) {
                int c = cidx(i, j, k);
                rho0Cell[c] = rho0Ref[k];
                theta[c] = thetaRef[k];
            }
    }
    enforceMasks();
    updateBuoyancy();
    simTime = cfg_.time;
}

void WeatherModel3D::buildGrid() {
    zf.assign(nz_ + 1, 0.0);
    zc.assign(nz_, 0.0);
    for (int k = 0; k <= nz_; ++k) zf[k] = z0_ + k * dz_;
    for (int k = 0; k < nz_; ++k) zc[k] = z0_ + (k + 0.5) * dz_;
}

void WeatherModel3D::buildReference() {
    tempRef.assign(nz_, 0.0); presRef.assign(nz_, 0.0);
    thetaRef.assign(nz_, 0.0); rho0Ref.assign(nz_, 0.0);
    const bool anelastic = (cfg_.pressureMode == PressureMode::Anelastic);
    for (int k = 0; k < nz_; ++k) {
        double z = zc[k];
        if (anelastic) {
            RefState s = cfg_.ref.at(z);
            tempRef[k] = s.T;
            presRef[k] = s.p;
            rho0Ref[k] = s.rho;
            thetaRef[k] = s.theta;
        } else {
            // Boussinesq: constant N reference potential temperature, isothermal
            // hydrostatic pressure profile for Exner/microphysics/radiation.
            double T0 = cfg_.theta0 * exnerFunction(cfg_.ref.surfacePressure);
            double H = Rd * T0 / cfg_.gravity;
            double p = cfg_.ref.surfacePressure * std::exp(-z / H);
            double th = cfg_.theta0 * std::exp(cfg_.stratificationN * cfg_.stratificationN * z / cfg_.gravity);
            tempRef[k] = th * exnerFunction(p);
            presRef[k] = p;
            rho0Ref[k] = cfg_.rho0;
            thetaRef[k] = th;
        }
    }
}

void WeatherModel3D::buildLaguerre() {
    // Gauss-Laguerre nodes/weights for weight e^{-x}: roots of L_n found by
    // sign-change scan + bisection (robust), weights w_i = 1/(x_i [L_n'(x_i)]^2).
    const int n = kLagN;
    auto evalLn = [&](double x, double& Ln, double& Lnm1) {
        // returns L_n(x) and L_{n-1}(x) via stable three-term recurrence
        double L0 = 1.0, L1 = 1.0 - x;
        if (n == 0) { Ln = L0; Lnm1 = 0.0; return; }
        if (n == 1) { Ln = L1; Lnm1 = L0; return; }
        for (int k = 2; k <= n; ++k) {
            double L2 = ((2.0 * k - 1.0 - x) * L1 - (k - 1.0) * L0) / k;
            L0 = L1; L1 = L2;
        }
        Ln = L1; Lnm1 = L0;
    };
    int found = 0;
    double xPrev = 0.0, fPrev = 1.0;
    double step = 0.02;
    double xMax = 120.0;
    for (double x = step; x <= xMax && found < n; x += step) {
        double Ln, Lnm1;
        evalLn(x, Ln, Lnm1);
        if ((fPrev > 0.0) != (Ln > 0.0)) {
            double lo = xPrev, hi = x;
            for (int it = 0; it < 100; ++it) {
                double mid = 0.5 * (lo + hi);
                double Lm, Lmm;
                evalLn(mid, Lm, Lmm);
                if ((fPrev > 0.0) != (Lm > 0.0)) hi = mid; else lo = mid;
            }
            double root = 0.5 * (lo + hi);
            double Lr, Lrm;
            evalLn(root, Lr, Lrm);
            double dLn = n * (Lr - Lrm) / root; // L_n'(x) = n (L_n - L_{n-1}) / x
            lagX_[found] = root;
            lagW_[found] = 1.0 / (root * dLn * dLn);
            found++;
            // skip ahead slightly past the root to avoid re-detecting
            evalLn(root + 0.01, Lr, Lrm);
            fPrev = Lr; xPrev = root + 0.01;
            x = root + 0.01;
            continue;
        }
        xPrev = x; fPrev = Ln;
    }
    // sort ascending (they are found ascending already)
}

void WeatherModel3D::recomputeKbot() {
    for (int j = 0; j < ny_; ++j)
        for (int i = 0; i < nx_; ++i) {
            double h = terrain[colidx(i, j)];
            int kb = nz_;
            for (int k = 0; k < nz_; ++k) {
                if (zc[k] >= h) { kb = k; break; }
            }
            kbot[colidx(i, j)] = kb;
            // Effective terrain boundary for fluxes is the actual configured height;
            // the lowest fluid cell is the first cell whose centre is above terrain.
        }
}

bool WeatherModel3D::isFluid(int i, int j, int k) const {
    if (k < 0 || k >= nz_) return false;
    if (!inDomainX(i) || !inDomainY(j)) return false;
    int ii = cfg_.periodicX ? wrapI(i) : i;
    int jj = cfg_.periodicY ? wrapJ(j) : j;
    return k >= kbot[colidx(ii, jj)];
}

bool WeatherModel3D::uFaceFluid(int iu, int j, int k) const {
    if (k < 0 || k >= nz_) return false;
    if (!inDomainY(j)) return false;
    int jj = cfg_.periodicY ? wrapJ(j) : j;
    if (cfg_.periodicX) {
        int iuMod = ((iu % nx_) + nx_) % nx_;
        int left = (iuMod - 1 + nx_) % nx_;
        int right = iuMod;
        return k >= kbot[colidx(left, jj)] && k >= kbot[colidx(right, jj)];
    } else {
        if (iu <= 0 || iu >= nx_) return false;
        return k >= kbot[colidx(iu - 1, jj)] && k >= kbot[colidx(iu, jj)];
    }
}
bool WeatherModel3D::vFaceFluid(int i, int jv, int k) const {
    if (k < 0 || k >= nz_) return false;
    if (!inDomainX(i)) return false;
    int ii = cfg_.periodicX ? wrapI(i) : i;
    if (cfg_.periodicY) {
        int jvMod = ((jv % ny_) + ny_) % ny_;
        int south = (jvMod - 1 + ny_) % ny_;
        int north = jvMod;
        return k >= kbot[colidx(ii, south)] && k >= kbot[colidx(ii, north)];
    } else {
        if (jv <= 0 || jv >= ny_) return false;
        return k >= kbot[colidx(ii, jv - 1)] && k >= kbot[colidx(ii, jv)];
    }
}
bool WeatherModel3D::wFaceFluid(int i, int j, int k) const {
    if (k <= 0 || k >= nz_) return false;
    if (!inDomainX(i) || !inDomainY(j)) return false;
    int ii = cfg_.periodicX ? wrapI(i) : i;
    int jj = cfg_.periodicY ? wrapJ(j) : j;
    int kb = kbot[colidx(ii, jj)];
    return k > kb && k < nz_;
}

void WeatherModel3D::enforceMasks() {
    // u faces
    for (int k = 0; k < nz_; ++k)
        for (int j = 0; j < ny_; ++j)
            for (int iu = 0; iu <= nx_; ++iu) {
                if (!uFaceFluid(iu, j, k)) u[uidx(iu, j, k)] = 0.0;
            }
    // periodic mirror
    if (cfg_.periodicX) {
        for (int k = 0; k < nz_; ++k)
            for (int j = 0; j < ny_; ++j)
                u[uidx(nx_, j, k)] = u[uidx(0, j, k)];
    }
    // v faces
    for (int k = 0; k < nz_; ++k)
        for (int jv = 0; jv <= ny_; ++jv)
            for (int i = 0; i < nx_; ++i) {
                if (!vFaceFluid(i, jv, k)) v[vidx(i, jv, k)] = 0.0;
            }
    if (cfg_.periodicY) {
        for (int k = 0; k < nz_; ++k)
            for (int i = 0; i < nx_; ++i)
                v[vidx(i, ny_, k)] = v[vidx(i, 0, k)];
    }
    // w faces
    for (int k = 0; k <= nz_; ++k)
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i) {
                if (!wFaceFluid(i, j, k)) w[widx(i, j, k)] = 0.0;
            }
}

void WeatherModel3D::setTerrainHeight(const std::vector<double>& h) {
    if ((int)h.size() == nx_ * ny_) {
        terrain = h;
        recomputeKbot();
        enforceMasks();
    }
}
SurfaceExchange WeatherModel3D::addSurfaceExchange(int i,int j,double vapourKg,double sensibleJ) {
    if(!inDomainX(i) || !inDomainY(j) || !std::isfinite(vapourKg) ||
       !std::isfinite(sensibleJ) || (vapourKg==0 && sensibleJ==0)) return {};
    i=(i%nx_+nx_)%nx_;
    j=(j%ny_+ny_)%ny_;
    int k=kbot[colidx(i,j)];
    if(k>=nz_) return {};
    int c=cidx(i,j,k);
    double mass=rho0Cell[c]*dx_*dy_*dz_;
    if(!(mass>0) || !std::isfinite(mass)) return {};
    vapourKg=std::max(vapourKg,-qv[c]*mass);
    double vapour=std::max(0.,qv[c]+vapourKg/mass);
    double T=tempAt(i,j,k)+sensibleJ/(Cpd*mass);
    if(vapour>0.25 || !(T>=150 && T<=380)) return {};
    bool frozen=cfg_.microphysics==MicrophysicsScheme::Full && T<T0C && qc[c]<=1e-12;
    double& field=frozen?qi[c]:qc[c];
    double condensate=field;
    if(cfg_.microphysics!=MicrophysicsScheme::None && vapour>satMixingRatio(T,presRef[k],frozen))
        saturationAdjust(T,vapour,condensate,vapour+field,presRef[k],frozen);
    if(!(T>=150 && T<=380) || !std::isfinite(vapour+condensate) ||
       !std::isfinite(sensibleJ+Lv0*vapourKg)) return {};
    theta[c]=thetaFromTemp(T,presRef[k]);
    qv[c]=vapour;
    field=condensate;
    if(cfg_.spectrumRain)
        cloudDrops[c]=activeDrops(qc[c],cloudDrops[c],rho0Cell[c],cfg_.cloudNumberM3);
    buoy[c]=computeBuoyancy(i,j,k);
    return {vapourKg,sensibleJ,sensibleJ+Lv0*vapourKg};
}

std::vector<double> WeatherModel3D::stateHeader() const {
    const auto& c=cfg_;
    return {1.,double(nx_),double(ny_),double(nz_),dx_,dy_,dz_,z0_,
            double(c.pressureMode),double(c.periodicX),double(c.periodicY),
            c.coriolisF,c.coriolisBeta,c.gravity,c.theta0,c.stratificationN,c.rho0,
            c.ref.surfacePressure,c.ref.surfaceTemp,double(c.turbulence),c.smagorinskyCs,
            c.tkeBackground,double(c.microphysics),double(c.enableSedimentation),
            c.autoThreshold,c.autoRate,c.accretionRate,c.iceAutoThreshold,c.iceAutoRate,
            c.cloudNumberM3,c.iceNumberM3,double(c.spectrumRain),
            double(c.radiation),c.solarConstant,c.cosSolarZenith,c.co2ppm,
            double(c.surfaceFluxes),double(c.prognosticSkinTemp),c.skinHeatCapacity,
            c.z0mLand,c.z0hLand,c.z0mOcean,c.z0hOcean};
}

namespace {
// Fixed order and lengths from an already-constructed model. Data in the
// snapshot never determines an allocation size. Keep the projection warm
// start and lagged tendencies so the next step reproduces uninterrupted runs.
template<class Model,class Visitor>
void visitWeatherFields(Model& m,Visitor visit) {
    auto field=[&](auto& v,double lo,double hi) { for(auto& x:v) visit(x,lo,hi); };
    for(auto* v:{&m.u,&m.v,&m.w}) field(*v,-5000,5000);
    field(m.theta,1,1e5);
    for(auto* v:{&m.qv,&m.qc,&m.qi,&m.qr,&m.qs}) field(*v,0,1);
    field(m.cloudDrops,0,1e13);
    field(m.tke,0,1e8);
    field(m.phi,-1e12,1e12);
    for(auto* v:{&m.km,&m.kh,&m.ke}) field(*v,0,1e10);
    field(m.buoy,-1e6,1e6);
    field(m.terrain,-1e6,1e6);
    field(m.surfaceT,100,1000);
    field(m.surfaceAlbedo,0,1);
    field(m.surfaceType,0,1);
    for(auto* v:{&m.surfacePrecip,&m.surfacePrecipIce}) field(*v,0,1e10);
    for(auto* v:{&m.surfaceSWAbs,&m.surfaceLWNet,&m.swHeating,&m.lwHeating,&m.radHeating,
                 &m.swDownSurfCol,&m.lwDownSurfCol,&m.swUpToaCol,&m.olrCol,
                 &m.sensHeatCol,&m.latHeatCol}) field(*v,-1e12,1e12);
    for(auto* d:{&m.radiationIncomingSw,&m.radiationOutgoingSw,&m.radiationOlr,
                 &m.radiationLwDownSurfMean,&m.radiationSwDownSurfMean,
                 &m.lastMaxCfl,&m.lastSteps,&m.lastProjectionIters,
                 &m.lastProjectionResidual}) visit(*d,0,1e13);
    visit(m.simTime,-1e13,1e13);
}
} // namespace

std::vector<double> WeatherModel3D::snapshot() const {
    auto state=stateHeader();
    state.reserve(state.size()+21*cfg_.cells()+17*cfg_.cols()+12);
    visitWeatherFields(*this,[&](double x,double,double){ state.push_back(x); });
    return state;
}

bool WeatherModel3D::restore(std::span<const double> state) {
    auto header=stateHeader();
    if(state.size()<header.size() || !std::equal(header.begin(),header.end(),state.begin()))
        return false;
    WeatherModel3D next=*this;
    size_t cursor=header.size();
    bool good=true;
    visitWeatherFields(next,[&](auto& x,double lo,double hi){
        if(!good || cursor>=state.size()){ good=false; return; }
        double v=state[cursor++];
        if(!(v>=lo && v<=hi)){ good=false; return; }
        x=v;
        if(double(x)!=v) good=false;
    });
    if(!good || cursor!=state.size() || std::trunc(next.lastSteps)!=next.lastSteps ||
       std::trunc(next.lastProjectionIters)!=next.lastProjectionIters) return false;
    next.recomputeKbot();
    for(size_t col=0;col<cfg_.cols();++col)
        if(next.surfacePrecipIce[col]>next.surfacePrecip[col]) return false;
    for(int k=0;k<nz_;++k){
        double pi=exnerFunction(presRef[k]);
        for(int j=0;j<ny_;++j) for(int i=0;i<nx_;++i) {
            int c=cidx(i,j,k);
            double T=next.theta[c]*pi;
            if(T<100 || T>420) return false;
        }
    }
    // Reject velocity outside a solid boundary or inconsistent periodic faces.
    auto uu=next.u, vv=next.v, ww=next.w;
    next.enforceMasks();
    if(uu!=next.u || vv!=next.v || ww!=next.w) return false;
    *this=std::move(next);
    return true;
}

void WeatherModel3D::setSurfaceTemperature(double T) {
    std::fill(surfaceT.begin(), surfaceT.end(), T);
}

// ============================================================================
// 4. Field evaluation helpers
// ============================================================================
double WeatherModel3D::tempAt(int i, int j, int k) const {
    return theta[cidx(wrapI(i), wrapJ(j), k)] * exnerFunction(presRef[k]);
}
double WeatherModel3D::pressAt(int i, int j, int k) const {
    (void)i; (void)j; return presRef[k];
}
double WeatherModel3D::thetaVAt(int i, int j, int k) const {
    int ii = cfg_.periodicX ? wrapI(i) : i;
    int jj = cfg_.periodicY ? wrapJ(j) : j;
    int c = cidx(ii, jj, k);
    return virtualPotentialTemperature(theta[c], qv[c], qc[c], qi[c], qr[c], qs[c]);
}
double WeatherModel3D::computeBuoyancy(int i, int j, int k) const {
    int ii = cfg_.periodicX ? wrapI(i) : i;
    int jj = cfg_.periodicY ? wrapJ(j) : j;
    int c = cidx(ii, jj, k);
    double thv = virtualPotentialTemperature(theta[c], qv[c], qc[c], qi[c], qr[c], qs[c]);
    const double g = cfg_.gravity;
    if (cfg_.pressureMode == PressureMode::Boussinesq) {
        // theta_v' relative to reference dry potential temperature; constant theta0 denominator
        return g * (thv - thetaRef[k]) / cfg_.theta0;
    }
    // Anelastic: relative to reference virtual potential temperature (dry ref => thetaRef)
    double thvRef = thetaRef[k];
    return g * (thv - thvRef) / std::max(thvRef, 1.0);
}
double WeatherModel3D::buoyancyAt(int i, int j, int k) const {
    return computeBuoyancy(i, j, k);
}
void WeatherModel3D::updateBuoyancy() {
    for (int k = 0; k < nz_; ++k)
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i)
                buoy[cidx(i, j, k)] = computeBuoyancy(i, j, k);
}
double WeatherModel3D::velocityUAtCell(int i, int j, int k) const {
    int ii = cfg_.periodicX ? wrapI(i) : i;
    int jj = cfg_.periodicY ? wrapJ(j) : j;
    int iuW = cfg_.periodicX ? ii : ii; // west face index
    int iuE = ii + 1;
    if (cfg_.periodicX) iuE = (ii + 1) % nx_;
    // note: periodic east face for cell nx-1 is u[nx] mirror (==u[0]); using modulo equals u[0]
    return 0.5 * (u[uidx(iuW, jj, k)] + u[uidx(iuE, jj, k)]);
}
double WeatherModel3D::velocityVAtCell(int i, int j, int k) const {
    int ii = cfg_.periodicX ? wrapI(i) : i;
    int jj = cfg_.periodicY ? wrapJ(j) : j;
    int jvS = jj;
    int jvN = cfg_.periodicY ? (jj + 1) % ny_ : jj + 1;
    return 0.5 * (v[vidx(ii, jvS, k)] + v[vidx(ii, jvN, k)]);
}
double WeatherModel3D::velocityWAtCell(int i, int j, int k) const {
    int ii = cfg_.periodicX ? wrapI(i) : i;
    int jj = cfg_.periodicY ? wrapJ(j) : j;
    return 0.5 * (w[widx(ii, jj, k)] + w[widx(ii, jj, k + 1)]);
}
double WeatherModel3D::columnWaterKgM2(int i, int j) const {
    int ii = wrapI(i), jj = wrapJ(j);
    double w = 0.0;
    for (int k = kbot[colidx(ii, jj)]; k < nz_; ++k) {
        int c = cidx(ii, jj, k);
        w += rho0Cell[c] * dz_ * (qv[c] + qc[c] + qi[c] + qr[c] + qs[c]);
    }
    return w + surfacePrecip[colidx(ii, jj)];
}

void WeatherModel3D::initializeReferenceState(double relativeHumidity, bool setMoisture) {
    double rh = std::clamp(relativeHumidity, 0.0, 1.0);
    for (int k = 0; k < nz_; ++k) {
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i) {
                int c = cidx(i, j, k);
                theta[c] = thetaRef[k];
                if (setMoisture) {
                    double T = thetaRef[k] * exnerFunction(presRef[k]);
                    qv[c] = rh * satMixingRatio(T, presRef[k], false);
                }
                qc[c] = 0.0; qi[c] = 0.0; qr[c] = 0.0; qs[c] = 0.0;
                tke[c] = cfg_.tkeBackground;
            }
    }
    std::fill(u.begin(), u.end(), 0.0);
    std::fill(v.begin(), v.end(), 0.0);
    std::fill(w.begin(), w.end(), 0.0);
    std::fill(phi.begin(), phi.end(), 0.0);
    std::fill(surfacePrecip.begin(), surfacePrecip.end(), 0.0);
    std::fill(surfacePrecipIce.begin(), surfacePrecipIce.end(), 0.0);
    std::fill(cloudDrops.begin(),cloudDrops.end(),0.0);
    enforceMasks();
    updateBuoyancy();
}

// ============================================================================
// 5. Sampling helpers
// ============================================================================
double WeatherModel3D::sampleU(const std::vector<double>& uu, int i, int j, int k) const {
    if (k < 0 || k >= nz_) return 0.0;
    int jj;
    if (cfg_.periodicY) jj = wrapJ(j); else { if (j < 0 || j >= ny_) return 0.0; jj = j; }
    int ii;
    if (cfg_.periodicX) ii = wrapI(i);
    else { if (i < 0 || i > nx_) return 0.0; ii = i; }
    return uu[uidx(ii, jj, k)];
}
double WeatherModel3D::sampleV(const std::vector<double>& vv, int i, int j, int k) const {
    if (k < 0 || k >= nz_) return 0.0;
    int ii;
    if (cfg_.periodicX) ii = wrapI(i); else { if (i < 0 || i >= nx_) return 0.0; ii = i; }
    int jj;
    if (cfg_.periodicY) jj = wrapJ(j);
    else { if (j < 0 || j > ny_) return 0.0; jj = j; }
    return vv[vidx(ii, jj, k)];
}
double WeatherModel3D::sampleW(const std::vector<double>& ww, int i, int j, int k) const {
    if (k <= 0 || k >= nz_) return 0.0;
    int ii, jj;
    if (cfg_.periodicX) ii = wrapI(i); else { if (i < 0 || i >= nx_) return 0.0; ii = i; }
    if (cfg_.periodicY) jj = wrapJ(j); else { if (j < 0 || j >= ny_) return 0.0; jj = j; }
    return ww[widx(ii, jj, k)];
}
double WeatherModel3D::sampleCell(const std::vector<double>& s, int i, int j, int k) const {
    int ii = cfg_.periodicX ? wrapI(i) : std::clamp(i, 0, nx_ - 1);
    int jj = cfg_.periodicY ? wrapJ(j) : std::clamp(j, 0, ny_ - 1);
    int kk = std::clamp(k, 0, nz_ - 1);
    return s[cidx(ii, jj, kk)];
}

// ============================================================================
// 6. Eddy-viscosity closure (Smagorinsky-Lilly / Deardorff level-1 TKE)
// ============================================================================
void WeatherModel3D::computeEddyDiffusivities() {
    std::fill(km.begin(), km.end(), 0.0);
    std::fill(kh.begin(), kh.end(), 0.0);
    std::fill(ke.begin(), ke.end(), 0.0);
    if (cfg_.turbulence == TurbulenceScheme::None) return;
    // Refresh the cached buoyancy so the static-stability term N^2 is consistent
    // with the current theta/moisture even when called outside step().
    updateBuoyancy();
    const double Delta = std::cbrt(dx_ * dy_ * dz_);
    const double Cs = cfg_.smagorinskyCs;

    auto X = [&](int i) { return cfg_.periodicX ? wrapI(i) : std::clamp(i, 0, nx_ - 1); };
    auto Y = [&](int j) { return cfg_.periodicY ? wrapJ(j) : std::clamp(j, 0, ny_ - 1); };
    auto uC = [&](int i, int j, int k) { return 0.5 * (sampleU(u, i, j, k) + sampleU(u, i + 1, j, k)); };
    auto vC = [&](int i, int j, int k) { return 0.5 * (sampleV(v, i, j, k) + sampleV(v, i, j + 1, k)); };
    auto wC = [&](int i, int j, int k) { return 0.5 * (sampleW(w, i, j, k) + sampleW(w, i, j, k + 1)); };
    auto dXs = [&](auto fn, int i, int j, int k) -> double {
        if (nx_ == 1) return 0.0;
        if (cfg_.periodicX) return (fn(X(i + 1), j, k) - fn(X(i - 1), j, k)) / (2.0 * dx_);
        if (i == 0) return (fn(1, j, k) - fn(0, j, k)) / dx_;
        if (i == nx_ - 1) return (fn(nx_ - 1, j, k) - fn(nx_ - 2, j, k)) / dx_;
        return (fn(i + 1, j, k) - fn(i - 1, j, k)) / (2.0 * dx_);
    };
    auto dYs = [&](auto fn, int i, int j, int k) -> double {
        if (ny_ == 1) return 0.0;
        if (cfg_.periodicY) return (fn(i, Y(j + 1), k) - fn(i, Y(j - 1), k)) / (2.0 * dy_);
        if (j == 0) return (fn(i, 1, k) - fn(i, 0, k)) / dy_;
        if (j == ny_ - 1) return (fn(i, ny_ - 1, k) - fn(i, ny_ - 2, k)) / dy_;
        return (fn(i, j + 1, k) - fn(i, j - 1, k)) / (2.0 * dy_);
    };
    auto dZs = [&](auto fn, int i, int j, int k) -> double {
        if (k == 0) return (fn(i, j, 1) - fn(i, j, 0)) / dz_;
        if (k == nz_ - 1) return (fn(i, j, nz_ - 1) - fn(i, j, nz_ - 2)) / dz_;
        return (fn(i, j, k + 1) - fn(i, j, k - 1)) / (2.0 * dz_);
    };

    for (int k = 0; k < nz_; ++k) {
        for (int j = 0; j < ny_; ++j) {
            for (int i = 0; i < nx_; ++i) {
                if (!isFluid(i, j, k)) continue;
                int c = cidx(i, j, k);
                double S11 = (sampleU(u, i + 1, j, k) - sampleU(u, i, j, k)) / dx_;
                double S22 = (sampleV(v, i, j + 1, k) - sampleV(v, i, j, k)) / dy_;
                double S33 = (sampleW(w, i, j, k + 1) - sampleW(w, i, j, k)) / dz_;
                double S12 = 0.5 * (dYs(uC, i, j, k) + dXs(vC, i, j, k));
                double S13 = 0.5 * (dZs(uC, i, j, k) + dXs(wC, i, j, k));
                double S23 = 0.5 * (dZs(vC, i, j, k) + dYs(wC, i, j, k));
                double S2 = 2.0 * (S11 * S11 + S22 * S22 + S33 * S33
                                   + 2.0 * (S12 * S12 + S13 * S13 + S23 * S23));
                // static stability from discrete d(buoyancy)/dz = N^2
                double N2 = dZs([&](int a, int b, int cc) { return buoy[cidx(a, b, cc)]; }, i, j, k);
                if (cfg_.turbulence == TurbulenceScheme::Smagorinsky) {
                    double Ri = (S2 > 1e-12) ? N2 / S2 : (N2 > 0 ? 10.0 : 0.0);
                    double Fm = 1.0;
                    if (Ri > 0.0) Fm = std::sqrt(std::max(0.0, 1.0 - Ri / 0.25)); // Ri_c = 0.25
                    double Km = (Cs * Delta) * (Cs * Delta) * std::sqrt(std::max(S2, 0.0)) * Fm;
                    km[c] = Km;
                    kh[c] = Km / 0.7; // turbulent Prandtl number 0.7
                    ke[c] = 0.0;
                } else {
                    // Deardorff (1980) / Moeng (1984) level-1 closure
                    double e = std::max(tke[c], cfg_.tkeBackground);
                    double l0 = Delta;
                    double N = std::sqrt(std::max(N2, 0.0));
                    double l = l0;
                    if (N > 1e-8) l = std::min(l0, 0.76 * std::sqrt(e) / N);
                    l = std::max(l, 0.05 * dz_);
                    double Km = 0.1 * l * std::sqrt(e);
                    km[c] = Km;
                    kh[c] = Km * (1.0 + 2.0 * l / Delta);
                    ke[c] = 2.0 * Km;
                }
            }
        }
    }
}

// ============================================================================
// 7. Momentum tendency: advection, Coriolis, buoyancy, TKE source
// ============================================================================
void WeatherModel3D::computeMomentumTendency(const std::vector<double>& uu, const std::vector<double>& vv,
                                             const std::vector<double>& ww, const std::vector<double>& th,
                                             const std::vector<double>& qvv, const std::vector<double>& qcc,
                                             const std::vector<double>& qii, const std::vector<double>& qrr,
                                             const std::vector<double>& qss, const std::vector<double>& kma,
                                             const std::vector<double>& kha, const std::vector<double>& tkea,
                                             std::vector<double>& du, std::vector<double>& dv,
                                             std::vector<double>& dw, std::vector<double>& dtke,
                                             bool computeTkeSource) const {
    const size_t ncell = cfg_.cells();
    du.assign(u.size(), 0.0); dv.assign(v.size(), 0.0); dw.assign(w.size(), 0.0);
    if (computeTkeSource) dtke.assign(ncell, 0.0);
    const double g = cfg_.gravity;
    const bool bouss = (cfg_.pressureMode == PressureMode::Boussinesq);
    auto bAt = [&](int i, int j, int k) -> double {
        int ii = cfg_.periodicX ? wrapI(i) : i;
        int jj = cfg_.periodicY ? wrapJ(j) : j;
        int c = cidx(ii, jj, k);
        double thv = virtualPotentialTemperature(th[c], qvv[c], qcc[c], qii[c], qrr[c], qss[c]);
        if (bouss) return g * (thv - thetaRef[k]) / cfg_.theta0;
        return g * (thv - thetaRef[k]) / std::max(thetaRef[k], 1.0);
    };
    auto fAtY = [&](double y) { return cfg_.coriolisF + cfg_.coriolisBeta * (y - 0.5 * ny_ * dy_); };

    auto dY_of = [&](auto fn, int i, int j, int k) -> double {
        if (ny_ == 1) return 0.0;
        if (cfg_.periodicY) return (fn(i, wrapJ(j + 1), k) - fn(i, wrapJ(j - 1), k)) / (2.0 * dy_);
        if (j == 0) return (fn(i, 1, k) - fn(i, 0, k)) / dy_;
        if (j == ny_ - 1) return (fn(i, ny_ - 1, k) - fn(i, ny_ - 2, k)) / dy_;
        return (fn(i, j + 1, k) - fn(i, j - 1, k)) / (2.0 * dy_);
    };
    auto dX_of = [&](auto fn, int i, int j, int k) -> double {
        if (nx_ == 1) return 0.0;
        if (cfg_.periodicX) return (fn(wrapI(i + 1), j, k) - fn(wrapI(i - 1), j, k)) / (2.0 * dx_);
        if (i == 0) return (fn(1, j, k) - fn(0, j, k)) / dx_;
        if (i == nx_ - 1) return (fn(nx_ - 1, j, k) - fn(nx_ - 2, j, k)) / dx_;
        return (fn(i + 1, j, k) - fn(i - 1, j, k)) / (2.0 * dx_);
    };
    auto dZ_of = [&](auto fn, int i, int j, int k) -> double {
        if (k == 0) return (fn(i, j, 1) - fn(i, j, 0)) / dz_;
        if (k == nz_ - 1) return (fn(i, j, nz_ - 1) - fn(i, j, nz_ - 2)) / dz_;
        return (fn(i, j, k + 1) - fn(i, j, k - 1)) / (2.0 * dz_);
    };

    // ---------------- u faces --------------
    int iuBegin = cfg_.periodicX ? 0 : 1;
    int iuEnd = cfg_.periodicX ? nx_ : nx_; // exclusive
    for (int k = 0; k < nz_; ++k) {
        for (int j = 0; j < ny_; ++j) {
            for (int iu = iuBegin; iu < iuEnd; ++iu) {
                if (!uFaceFluid(iu, j, k)) continue;
                int jj = cfg_.periodicY ? wrapJ(j) : j;
                double uc = sampleU(uu, iu, jj, k);
                double uEast = sampleU(uu, iu + 1, jj, k);
                double uWest = sampleU(uu, iu - 1, jj, k);
                double dudx = (uEast - uWest) / (2.0 * dx_);
                auto uRow = [&](int a, int b, int cc) { return sampleU(uu, a, b, cc); };
                double dudy = dY_of(uRow, iu, jj, k);
                double dudz = dZ_of(uRow, iu, jj, k);
                double vAtU = 0.25 * (sampleV(vv, iu - 1, jj, k) + sampleV(vv, iu, jj, k)
                                      + sampleV(vv, iu - 1, jj + 1, k) + sampleV(vv, iu, jj + 1, k));
                double wAtU = 0.25 * (sampleW(ww, iu - 1, jj, k) + sampleW(ww, iu, jj, k)
                                      + sampleW(ww, iu - 1, jj, k + 1) + sampleW(ww, iu, jj, k + 1));
                double adv = -(uc * dudx + vAtU * dudy + wAtU * dudz);
                double f = fAtY((jj + 0.5) * dy_);
                du[uidx(iu, jj, k)] = adv + f * vAtU;
            }
        }
    }
    // ---------------- v faces --------------
    int jvBegin = cfg_.periodicY ? 0 : 1;
    for (int k = 0; k < nz_; ++k) {
        for (int jv = jvBegin; jv < ny_; ++jv) {
            for (int i = 0; i < nx_; ++i) {
                if (!vFaceFluid(i, jv, k)) continue;
                int ii = cfg_.periodicX ? wrapI(i) : i;
                double vc = sampleV(vv, ii, jv, k);
                double dvdy = (sampleV(vv, ii, jv + 1, k) - sampleV(vv, ii, jv - 1, k)) / (2.0 * dy_);
                auto vCol = [&](int a, int b, int cc) { return sampleV(vv, a, b, cc); };
                double dvdx = dX_of(vCol, ii, jv, k);
                auto vRow = [&](int a, int b, int cc) { return sampleV(vv, a, b, cc); };
                double dvdz = dZ_of(vRow, ii, jv, k);
                double uAtV = 0.25 * (sampleU(uu, ii, jv - 1, k) + sampleU(uu, ii + 1, jv - 1, k)
                                      + sampleU(uu, ii, jv, k) + sampleU(uu, ii + 1, jv, k));
                double wAtV = 0.25 * (sampleW(ww, ii, jv - 1, k) + sampleW(ww, ii, jv, k)
                                      + sampleW(ww, ii, jv - 1, k + 1) + sampleW(ww, ii, jv, k + 1));
                double adv = -(vc * dvdy + uAtV * dvdx + wAtV * dvdz);
                double f = fAtY(jv * dy_);
                dv[vidx(ii, jv, k)] = adv - f * uAtV;
            }
        }
    }
    // ---------------- w faces --------------
    for (int k = 1; k < nz_; ++k) {
        for (int j = 0; j < ny_; ++j) {
            for (int i = 0; i < nx_; ++i) {
                if (!wFaceFluid(i, j, k)) continue;
                double wc = sampleW(ww, i, j, k);
                auto wFn = [&](int a, int b, int cc) { return sampleW(ww, a, b, cc); };
                double dwdx = dX_of(wFn, i, j, k);
                double dwdy = dY_of(wFn, i, j, k);
                double dwdz = (sampleW(ww, i, j, k + 1) - sampleW(ww, i, j, k - 1)) / (2.0 * dz_);
                double uAtW = 0.25 * (sampleU(uu, i, j, k - 1) + sampleU(uu, i + 1, j, k - 1)
                                      + sampleU(uu, i, j, k) + sampleU(uu, i + 1, j, k));
                double vAtW = 0.25 * (sampleV(vv, i, j, k - 1) + sampleV(vv, i, j + 1, k - 1)
                                      + sampleV(vv, i, j, k) + sampleV(vv, i, j + 1, k));
                double adv = -(wc * dwdz + uAtW * dwdx + vAtW * dwdy);
                double bf = 0.5 * (bAt(i, j, k - 1) + bAt(i, j, k));
                dw[widx(i, j, k)] = adv + bf;
            }
        }
    }

    // ---------------- turbulence diffusion of momentum --------------
    applyDiffusionTendencyMomentum(uu, vv, ww, kma, du, dv, dw);

    // ---------------- Deardorff TKE source terms --------------
    if (cfg_.turbulence == TurbulenceScheme::Deardorff && computeTkeSource) {
        const double Delta = std::cbrt(dx_ * dy_ * dz_);
        auto X = [&](int i) { return cfg_.periodicX ? wrapI(i) : std::clamp(i, 0, nx_ - 1); };
        auto Y = [&](int j) { return cfg_.periodicY ? wrapJ(j) : std::clamp(j, 0, ny_ - 1); };
        auto uC = [&](int i, int j, int k) { return 0.5 * (sampleU(uu, i, j, k) + sampleU(uu, i + 1, j, k)); };
        auto vC = [&](int i, int j, int k) { return 0.5 * (sampleV(vv, i, j, k) + sampleV(vv, i, j + 1, k)); };
        auto wC = [&](int i, int j, int k) { return 0.5 * (sampleW(ww, i, j, k) + sampleW(ww, i, j, k + 1)); };
        auto dXl = [&](auto fn, int i, int j, int k) -> double {
            if (nx_ == 1) return 0.0;
            if (cfg_.periodicX) return (fn(X(i + 1), j, k) - fn(X(i - 1), j, k)) / (2.0 * dx_);
            if (i == 0) return (fn(1, j, k) - fn(0, j, k)) / dx_;
            if (i == nx_ - 1) return (fn(nx_ - 1, j, k) - fn(nx_ - 2, j, k)) / dx_;
            return (fn(i + 1, j, k) - fn(i - 1, j, k)) / (2.0 * dx_);
        };
        auto dYl = [&](auto fn, int i, int j, int k) -> double {
            if (ny_ == 1) return 0.0;
            if (cfg_.periodicY) return (fn(i, Y(j + 1), k) - fn(i, Y(j - 1), k)) / (2.0 * dy_);
            if (j == 0) return (fn(i, 1, k) - fn(i, 0, k)) / dy_;
            if (j == ny_ - 1) return (fn(i, ny_ - 1, k) - fn(i, ny_ - 2, k)) / dy_;
            return (fn(i, j + 1, k) - fn(i, j - 1, k)) / (2.0 * dy_);
        };
        auto dZl = [&](auto fn, int i, int j, int k) -> double {
            if (k == 0) return (fn(i, j, 1) - fn(i, j, 0)) / dz_;
            if (k == nz_ - 1) return (fn(i, j, nz_ - 1) - fn(i, j, nz_ - 2)) / dz_;
            return (fn(i, j, k + 1) - fn(i, j, k - 1)) / (2.0 * dz_);
        };
        for (int k = 0; k < nz_; ++k) {
            for (int j = 0; j < ny_; ++j) {
                for (int i = 0; i < nx_; ++i) {
                    if (!isFluid(i, j, k)) continue;
                    int c = cidx(i, j, k);
                    double S11 = (sampleU(uu, i + 1, j, k) - sampleU(uu, i, j, k)) / dx_;
                    double S22 = (sampleV(vv, i, j + 1, k) - sampleV(vv, i, j, k)) / dy_;
                    double S33 = (sampleW(ww, i, j, k + 1) - sampleW(ww, i, j, k)) / dz_;
                    double S12 = 0.5 * (dYl(uC, i, j, k) + dXl(vC, i, j, k));
                    double S13 = 0.5 * (dZl(uC, i, j, k) + dXl(wC, i, j, k));
                    double S23 = 0.5 * (dZl(vC, i, j, k) + dYl(wC, i, j, k));
                    double S2 = 2.0 * (S11 * S11 + S22 * S22 + S33 * S33
                                       + 2.0 * (S12 * S12 + S13 * S13 + S23 * S23));
                    double N2 = dZl([&](int a, int b, int cc) { return bAt(a, b, cc); }, i, j, k);
                    double e = std::max(tkea[c], cfg_.tkeBackground);
                    double N = std::sqrt(std::max(N2, 0.0));
                    double l = Delta;
                    if (N > 1e-8) l = std::min(Delta, 0.76 * std::sqrt(e) / N);
                    l = std::max(l, 0.05 * dz_);
                    double cEps = 0.19 + 0.74 * l / Delta;
                    double prodS = kma[c] * S2;
                    double prodB = -kha[c] * N2;
                    double eps = cEps * e * std::sqrt(e) / l;
                    dtke[c] = prodS + prodB - eps;
                }
            }
        }
    }
}

// ============================================================================
// 8. Turbulence diffusion operators
// ============================================================================
void WeatherModel3D::applyDiffusionTendencyMomentum(const std::vector<double>& uu, const std::vector<double>& vv,
                                                    const std::vector<double>& ww,
                                                    const std::vector<double>& kma,
                                                    std::vector<double>& du, std::vector<double>& dv,
                                                    std::vector<double>& dw) const {
    if (cfg_.turbulence == TurbulenceScheme::None) return;
    auto Kc = [&](int i, int j, int k) -> double {
        if (k < 0 || k >= nz_) return 0.0;
        if (!inDomainX(i) || !inDomainY(j)) return 0.0;
        int ii = cfg_.periodicX ? wrapI(i) : i;
        int jj = cfg_.periodicY ? wrapJ(j) : j;
        return isFluid(ii, jj, k) ? kma[cidx(ii, jj, k)] : 0.0;
    };
    auto UC = [&](int iu, int j, int k) -> double {
        if (k < 0 || k >= nz_ || !inDomainY(j)) return 0.0;
        int jj = cfg_.periodicY ? wrapJ(j) : j;
        int ii;
        if (cfg_.periodicX) ii = ((iu % nx_) + nx_) % nx_;
        else { if (iu < 0 || iu > nx_) return 0.0; ii = iu; }
        return uu[uidx(ii, jj, k)];
    };
    auto VC = [&](int i, int jv, int k) -> double {
        if (k < 0 || k >= nz_ || !inDomainX(i)) return 0.0;
        int ii = cfg_.periodicX ? wrapI(i) : i;
        int jj;
        if (cfg_.periodicY) jj = ((jv % ny_) + ny_) % ny_;
        else { if (jv < 0 || jv > ny_) return 0.0; jj = jv; }
        return vv[vidx(ii, jj, k)];
    };
    const double invdx2 = 1.0 / (dx_ * dx_), invdy2 = 1.0 / (dy_ * dy_), invdz2 = 1.0 / (dz_ * dz_);

    // ---- u faces ----
    int iuBegin = cfg_.periodicX ? 0 : 1;
    for (int k = 0; k < nz_; ++k) {
        for (int j = 0; j < ny_; ++j) {
            int jj = cfg_.periodicY ? wrapJ(j) : j;
            for (int iu = iuBegin; iu < nx_; ++iu) {
                if (!uFaceFluid(iu, jj, k)) continue;
                int right = cfg_.periodicX ? ((iu % nx_) + nx_) % nx_ : iu;
                int left = cfg_.periodicX ? (right - 1 + nx_) % nx_ : iu - 1;
                double uc = UC(iu, jj, k);
                double d = 0.0;
                // x direction: midpoints are cell centres right (east) and left (west)
                double Ke = Kc(right, jj, k);
                double Kw = Kc(left, jj, k);
                double uE = UC(iu + 1, jj, k), uW = UC(iu - 1, jj, k);
                d += (Ke * (uE - uc) - Kw * (uc - uW)) * invdx2;
                // y direction
                double Ks = 0.0, Kn = 0.0;
                if (cfg_.periodicY) {
                    int jm = wrapJ(jj - 1), jp = wrapJ(jj + 1);
                    Ks = 0.25 * (Kc(left, jm, k) + Kc(right, jm, k) + Kc(left, jj, k) + Kc(right, jj, k));
                    Kn = 0.25 * (Kc(left, jj, k) + Kc(right, jj, k) + Kc(left, jp, k) + Kc(right, jp, k));
                    d += (Kn * (UC(iu, jp, k) - uc) - Ks * (uc - UC(iu, jm, k))) * invdy2;
                } else {
                    if (jj < ny_ - 1) {
                        int jp = jj + 1;
                        Kn = 0.25 * (Kc(left, jj, k) + Kc(right, jj, k) + Kc(left, jp, k) + Kc(right, jp, k));
                        d += Kn * (UC(iu, jp, k) - uc) * invdy2;
                    }
                    if (jj > 0) {
                        int jm = jj - 1;
                        Ks = 0.25 * (Kc(left, jm, k) + Kc(right, jm, k) + Kc(left, jj, k) + Kc(right, jj, k));
                        d -= Ks * (uc - UC(iu, jm, k)) * invdy2;
                    }
                }
                // z direction
                if (k < nz_ - 1) {
                    double Kt = 0.25 * (Kc(left, jj, k) + Kc(right, jj, k) + Kc(left, jj, k + 1) + Kc(right, jj, k + 1));
                    d += Kt * (UC(iu, jj, k + 1) - uc) * invdz2;
                }
                if (k > 0) {
                    double Kb = 0.25 * (Kc(left, jj, k - 1) + Kc(right, jj, k - 1) + Kc(left, jj, k) + Kc(right, jj, k));
                    d -= Kb * (uc - UC(iu, jj, k - 1)) * invdz2;
                }
                du[uidx(right, jj, k)] += d;
            }
        }
    }
    // ---- v faces ----
    int jvBegin = cfg_.periodicY ? 0 : 1;
    for (int k = 0; k < nz_; ++k) {
        for (int jv = jvBegin; jv < ny_; ++jv) {
            for (int i = 0; i < nx_; ++i) {
                if (!vFaceFluid(i, jv, k)) continue;
                int ii = cfg_.periodicX ? wrapI(i) : i;
                int north = cfg_.periodicY ? ((jv % ny_) + ny_) % ny_ : jv;
                int south = cfg_.periodicY ? (north - 1 + ny_) % ny_ : jv - 1;
                double vc = VC(ii, jv, k);
                double d = 0.0;
                double Kn = Kc(ii, north, k), Ks = Kc(ii, south, k);
                double vN = VC(ii, jv + 1, k), vS = VC(ii, jv - 1, k);
                d += (Kn * (vN - vc) - Ks * (vc - vS)) * invdy2;
                // x direction
                if (cfg_.periodicX) {
                    int im = wrapI(ii - 1), ip = wrapI(ii + 1);
                    double Kw = 0.25 * (Kc(im, south, k) + Kc(im, north, k) + Kc(ii, south, k) + Kc(ii, north, k));
                    double Ke = 0.25 * (Kc(ii, south, k) + Kc(ii, north, k) + Kc(ip, south, k) + Kc(ip, north, k));
                    d += (Ke * (VC(ip, jv, k) - vc) - Kw * (vc - VC(im, jv, k))) * invdx2;
                } else {
                    if (ii < nx_ - 1) {
                        int ip = ii + 1;
                        double Ke = 0.25 * (Kc(ii, south, k) + Kc(ii, north, k) + Kc(ip, south, k) + Kc(ip, north, k));
                        d += Ke * (VC(ip, jv, k) - vc) * invdx2;
                    }
                    if (ii > 0) {
                        int im = ii - 1;
                        double Kw = 0.25 * (Kc(im, south, k) + Kc(im, north, k) + Kc(ii, south, k) + Kc(ii, north, k));
                        d -= Kw * (vc - VC(im, jv, k)) * invdx2;
                    }
                }
                // z direction
                if (k < nz_ - 1) {
                    double Kt = 0.25 * (Kc(ii, south, k) + Kc(ii, north, k) + Kc(ii, south, k + 1) + Kc(ii, north, k + 1));
                    d += Kt * (VC(ii, jv, k + 1) - vc) * invdz2;
                }
                if (k > 0) {
                    double Kb = 0.25 * (Kc(ii, south, k - 1) + Kc(ii, north, k - 1) + Kc(ii, south, k) + Kc(ii, north, k));
                    d -= Kb * (vc - VC(ii, jv, k - 1)) * invdz2;
                }
                dv[vidx(ii, north, k)] += d;
            }
        }
    }
    // ---- w faces ----
    for (int k = 1; k < nz_; ++k) {
        for (int j = 0; j < ny_; ++j) {
            int jj = cfg_.periodicY ? wrapJ(j) : j;
            for (int i = 0; i < nx_; ++i) {
                if (!wFaceFluid(i, jj, k)) continue;
                int ii = cfg_.periodicX ? wrapI(i) : i;
                double wc = ww[widx(ii, jj, k)];
                double d = 0.0;
                // vertical: midpoint above is cell k, below is cell k-1
                double Kup = 0.0, Kdn = 0.0;
                double wUp = 0.0, wDn = 0.0;
                if (k < nz_ - 1 && wFaceFluid(ii, jj, k + 1)) {
                    Kup = Kc(ii, jj, k);
                    wUp = ww[widx(ii, jj, k + 1)];
                    d += Kup * (wUp - wc) * invdz2;
                }
                if (k > 1 && wFaceFluid(ii, jj, k - 1)) {
                    Kdn = Kc(ii, jj, k - 1);
                    wDn = ww[widx(ii, jj, k - 1)];
                    d -= Kdn * (wc - wDn) * invdz2;
                }
                // horizontal K at the w point = average of the two cells straddling the face
                auto Kwp = [&](int a, int b) -> double {
                    if (k - 1 < 0 || k >= nz_) return 0.0;
                    if (!inDomainX(a) || !inDomainY(b)) return 0.0;
                    int aa = cfg_.periodicX ? wrapI(a) : a;
                    int bb = cfg_.periodicY ? wrapJ(b) : b;
                    return 0.5 * (Kc(aa, bb, k - 1) + Kc(aa, bb, k));
                };
                // x direction
                if (nx_ > 1) {
                    if (cfg_.periodicX) {
                        int im = wrapI(ii - 1), ip = wrapI(ii + 1);
                        double Ke = 0.5 * (Kwp(ii, jj) + Kwp(ip, jj));
                        double Kw = 0.5 * (Kwp(im, jj) + Kwp(ii, jj));
                        double we = wFaceFluid(ip, jj, k) ? ww[widx(ip, jj, k)] : 0.0;
                        double wwv = wFaceFluid(im, jj, k) ? ww[widx(im, jj, k)] : 0.0;
                        d += (Ke * (we - wc) - Kw * (wc - wwv)) * invdx2;
                    } else {
                        if (ii < nx_ - 1 && wFaceFluid(ii + 1, jj, k)) {
                            double Ke = 0.5 * (Kwp(ii, jj) + Kwp(ii + 1, jj));
                            d += Ke * (ww[widx(ii + 1, jj, k)] - wc) * invdx2;
                        }
                        if (ii > 0 && wFaceFluid(ii - 1, jj, k)) {
                            double Kw = 0.5 * (Kwp(ii - 1, jj) + Kwp(ii, jj));
                            d -= Kw * (wc - ww[widx(ii - 1, jj, k)]) * invdx2;
                        }
                    }
                }
                // y direction
                if (ny_ > 1) {
                    if (cfg_.periodicY) {
                        int jm = wrapJ(jj - 1), jp = wrapJ(jj + 1);
                        double Kn = 0.5 * (Kwp(ii, jj) + Kwp(ii, jp));
                        double Ks = 0.5 * (Kwp(ii, jm) + Kwp(ii, jj));
                        double wn = wFaceFluid(ii, jp, k) ? ww[widx(ii, jp, k)] : 0.0;
                        double ws = wFaceFluid(ii, jm, k) ? ww[widx(ii, jm, k)] : 0.0;
                        d += (Kn * (wn - wc) - Ks * (wc - ws)) * invdy2;
                    } else {
                        if (jj < ny_ - 1 && wFaceFluid(ii, jj + 1, k)) {
                            double Kn = 0.5 * (Kwp(ii, jj) + Kwp(ii, jj + 1));
                            d += Kn * (ww[widx(ii, jj + 1, k)] - wc) * invdy2;
                        }
                        if (jj > 0 && wFaceFluid(ii, jj - 1, k)) {
                            double Ks = 0.5 * (Kwp(ii, jj - 1) + Kwp(ii, jj));
                            d -= Ks * (wc - ww[widx(ii, jj - 1, k)]) * invdy2;
                        }
                    }
                }
                dw[widx(ii, jj, k)] += d;
            }
        }
    }
}

void WeatherModel3D::applyDiffusionTendencyScalar(const std::vector<double>& s,
                                                  const std::vector<double>& khField,
                                                  std::vector<double>& ds) const {
    if (cfg_.turbulence == TurbulenceScheme::None) return;
    const double invdx2 = 1.0 / (dx_ * dx_), invdy2 = 1.0 / (dy_ * dy_), invdz2 = 1.0 / (dz_ * dz_);
    for (int k = 0; k < nz_; ++k) {
        for (int j = 0; j < ny_; ++j) {
            for (int i = 0; i < nx_; ++i) {
                if (!isFluid(i, j, k)) continue;
                int c = cidx(i, j, k);
                double sc = s[c];
                double Kc = khField[c];
                double d = 0.0;
                // x
                if (cfg_.periodicX || i + 1 < nx_) {
                    int ip = cfg_.periodicX ? wrapI(i + 1) : i + 1;
                    if (isFluid(ip, j, k)) {
                        int cn = cidx(ip, j, k);
                        double Kf = 0.5 * (Kc + khField[cn]);
                        d += Kf * (s[cn] - sc) * invdx2;
                    }
                }
                if (cfg_.periodicX || i - 1 >= 0) {
                    int im = cfg_.periodicX ? wrapI(i - 1) : i - 1;
                    if (isFluid(im, j, k)) {
                        int cn = cidx(im, j, k);
                        double Kf = 0.5 * (Kc + khField[cn]);
                        d -= Kf * (sc - s[cn]) * invdx2;
                    }
                }
                // y
                if (cfg_.periodicY || j + 1 < ny_) {
                    int jp = cfg_.periodicY ? wrapJ(j + 1) : j + 1;
                    if (isFluid(i, jp, k)) {
                        int cn = cidx(i, jp, k);
                        double Kf = 0.5 * (Kc + khField[cn]);
                        d += Kf * (s[cn] - sc) * invdy2;
                    }
                }
                if (cfg_.periodicY || j - 1 >= 0) {
                    int jm = cfg_.periodicY ? wrapJ(j - 1) : j - 1;
                    if (isFluid(i, jm, k)) {
                        int cn = cidx(i, jm, k);
                        double Kf = 0.5 * (Kc + khField[cn]);
                        d -= Kf * (sc - s[cn]) * invdy2;
                    }
                }
                // z
                if (k + 1 < nz_ && isFluid(i, j, k + 1)) {
                    int cn = cidx(i, j, k + 1);
                    double Kf = 0.5 * (Kc + khField[cn]);
                    d += Kf * (s[cn] - sc) * invdz2;
                }
                if (k - 1 >= 0 && isFluid(i, j, k - 1)) {
                    int cn = cidx(i, j, k - 1);
                    double Kf = 0.5 * (Kc + khField[cn]);
                    d -= Kf * (sc - s[cn]) * invdz2;
                }
                ds[c] += d;
            }
        }
    }
}

// ============================================================================
// 9. Conservative MUSCL scalar advection
// ============================================================================
void WeatherModel3D::computeAdvectionOnly(const std::vector<double>& uu, const std::vector<double>& vv,
                                          const std::vector<double>& ww, const std::vector<double>& s,
                                          std::vector<double>& ds) const {
    ds.assign(cfg_.cells(), 0.0);
    auto limiter = [](double a, double b) -> double {
        if (a * b <= 0.0) return 0.0;
        return 2.0 * a * b / (a + b); // van Leer harmonic limiter
    };

    auto xFlux = [&](int iu, int jj, int k) -> double {
        int left, right, iuMod;
        if (cfg_.periodicX) {
            iuMod = wrapI(iu);
            left = wrapI(iuMod - 1);
            right = iuMod;
        } else {
            if (iu <= 0 || iu >= nx_) return 0.0;
            iuMod = iu; left = iu - 1; right = iu;
        }
        if (!isFluid(left, jj, k) || !isFluid(right, jj, k)) return 0.0;
        double vel = uu[uidx(iuMod, jj, k)];
        if (vel == 0.0) return 0.0;
        int up, down, uuC = -1;
        if (vel > 0.0) {
            up = left; down = right;
            int ip = cfg_.periodicX ? wrapI(left - 1) : left - 1;
            if (inDomainX(ip) && isFluid(ip, jj, k)) uuC = ip;
        } else {
            up = right; down = left;
            int ip = cfg_.periodicX ? wrapI(right + 1) : right + 1;
            if (inDomainX(ip) && isFluid(ip, jj, k)) uuC = ip;
        }
        double sU = s[cidx(up, jj, k)];
        double sD = s[cidx(down, jj, k)];
        double slope = (uuC >= 0) ? limiter(sU - s[cidx(uuC, jj, k)], sD - sU) : 0.0;
        double sf = sU + 0.5 * slope;
        double rhoF = 0.5 * (rho0Cell[cidx(left, jj, k)] + rho0Cell[cidx(right, jj, k)]);
        return rhoF * vel * sf;
    };
    auto yFlux = [&](int i, int jv, int k) -> double {
        int south, north, jvMod;
        if (cfg_.periodicY) {
            jvMod = wrapJ(jv);
            south = wrapJ(jvMod - 1);
            north = jvMod;
        } else {
            if (jv <= 0 || jv >= ny_) return 0.0;
            jvMod = jv; south = jv - 1; north = jv;
        }
        if (!isFluid(i, south, k) || !isFluid(i, north, k)) return 0.0;
        double vel = vv[vidx(i, jvMod, k)];
        if (vel == 0.0) return 0.0;
        int up, down, uuC = -1;
        if (vel > 0.0) {
            up = south; down = north;
            int jp = cfg_.periodicY ? wrapJ(south - 1) : south - 1;
            if (inDomainY(jp) && isFluid(i, jp, k)) uuC = jp;
        } else {
            up = north; down = south;
            int jp = cfg_.periodicY ? wrapJ(north + 1) : north + 1;
            if (inDomainY(jp) && isFluid(i, jp, k)) uuC = jp;
        }
        double sU = s[cidx(i, up, k)];
        double sD = s[cidx(i, down, k)];
        double slope = (uuC >= 0) ? limiter(sU - s[cidx(i, uuC, k)], sD - sU) : 0.0;
        double sf = sU + 0.5 * slope;
        double rhoF = 0.5 * (rho0Cell[cidx(i, south, k)] + rho0Cell[cidx(i, north, k)]);
        return rhoF * vel * sf;
    };
    auto zFlux = [&](int i, int j, int kf) -> double {
        if (kf <= 0 || kf >= nz_) return 0.0;
        int below = kf - 1, above = kf;
        if (!isFluid(i, j, below) || !isFluid(i, j, above)) return 0.0;
        double vel = ww[widx(i, j, kf)];
        if (vel == 0.0) return 0.0;
        int up, down, uuC = -1;
        if (vel > 0.0) {
            up = below; down = above;
            if (below - 1 >= 0 && isFluid(i, j, below - 1)) uuC = below - 1;
        } else {
            up = above; down = below;
            if (above + 1 < nz_ && isFluid(i, j, above + 1)) uuC = above + 1;
        }
        double sU = s[cidx(i, j, up)];
        double sD = s[cidx(i, j, down)];
        double slope = (uuC >= 0) ? limiter(sU - s[cidx(i, j, uuC)], sD - sU) : 0.0;
        double sf = sU + 0.5 * slope;
        double rhoF = 0.5 * (rho0Cell[cidx(i, j, below)] + rho0Cell[cidx(i, j, above)]);
        return rhoF * vel * sf;
    };

    for (int k = 0; k < nz_; ++k) {
        for (int j = 0; j < ny_; ++j) {
            int jj = cfg_.periodicY ? wrapJ(j) : j;
            for (int i = 0; i < nx_; ++i) {
                if (!isFluid(i, jj, k)) continue;
                int ii = cfg_.periodicX ? wrapI(i) : i;
                int c = cidx(ii, jj, k);
                double Fe = xFlux(ii + 1, jj, k);
                double Fw = xFlux(ii, jj, k);
                double Gn = yFlux(ii, jj + 1, k);
                double Gs = yFlux(ii, jj, k);
                double Ht = zFlux(ii, jj, k + 1);
                double Hb = zFlux(ii, jj, k);
                double div = (Fe - Fw) / dx_ + (Gn - Gs) / dy_ + (Ht - Hb) / dz_;
                ds[c] = -div / rho0Cell[c];
            }
        }
    }
}

void WeatherModel3D::computeScalarTendency(const std::vector<double>& uu, const std::vector<double>& vv,
                                           const std::vector<double>& ww, const std::vector<double>& s,
                                           const std::vector<double>& khField, bool conserveMass,
                                           std::vector<double>& ds) const {
    (void)conserveMass;
    // An absent phase has exactly zero face flux and zero diffusion.
    if (std::all_of(s.begin(),s.end(),[](double q){return q==0;})) {
        ds.assign(s.size(),0.0);
        return;
    }
    computeAdvectionOnly(uu, vv, ww, s, ds);
    applyDiffusionTendencyScalar(s, khField, ds);
}

// ============================================================================
// 10. Pressure projection: variable-coefficient Poisson
//     Geometric multigrid V-cycle preconditioned CG for flat lower boundary;
//     diagonal-preconditioned CG fallback for terrain-masked columns.
// ============================================================================
namespace {

struct MGLevel {
    int nx = 0, ny = 0, nz = 0;
    std::vector<double> cx, cy, cz; // conductances to +x,+y,+z neighbour
    std::vector<double> diag;
    size_t n() const { return (size_t)nx * ny * nz; }
    inline int idx(int i, int j, int k) const { return (k * ny + j) * nx + i; }
};

static void mgBuildDiag(MGLevel& L, bool periodicX, bool periodicY) {
    const int nx = L.nx, ny = L.ny, nz = L.nz;
    L.diag.assign(L.n(), 0.0);
    for (int k = 0; k < nz; ++k) {
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                int c = L.idx(i, j, k);
                double d = L.cx[c] + L.cy[c] + L.cz[c];
                int im = periodicX ? (i - 1 + nx) % nx : i - 1;
                if (im >= 0) d += L.cx[L.idx(im, j, k)];
                int jm = periodicY ? (j - 1 + ny) % ny : j - 1;
                if (jm >= 0) d += L.cy[L.idx(i, jm, k)];
                if (k > 0) d += L.cz[L.idx(i, j, k - 1)];
                L.diag[c] = d;
            }
        }
    }
}

static void mgApply(const MGLevel& L, const std::vector<double>& x, std::vector<double>& out,
                    bool periodicX, bool periodicY) {
    const int nx = L.nx, ny = L.ny, nz = L.nz;
    out.assign(L.n(), 0.0);
    for (int k = 0; k < nz; ++k) {
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                int c = L.idx(i, j, k);
                double v = L.diag[c] * x[c];
                int ip = periodicX ? (i + 1) % nx : i + 1;
                if (ip < nx) v -= L.cx[c] * x[L.idx(ip, j, k)];
                int im = periodicX ? (i - 1 + nx) % nx : i - 1;
                if (im >= 0) v -= L.cx[L.idx(im, j, k)] * x[L.idx(im, j, k)];
                int jp = periodicY ? (j + 1) % ny : j + 1;
                if (jp < ny) v -= L.cy[c] * x[L.idx(i, jp, k)];
                int jm = periodicY ? (j - 1 + ny) % ny : j - 1;
                if (jm >= 0) v -= L.cy[L.idx(i, jm, k)] * x[L.idx(i, jm, k)];
                if (k + 1 < nz) v -= L.cz[c] * x[L.idx(i, j, k + 1)];
                if (k > 0) v -= L.cz[L.idx(i, j, k - 1)] * x[L.idx(i, j, k - 1)];
                out[c] = v;
            }
        }
    }
}

static void mgCoarsen(const MGLevel& F, MGLevel& C, bool periodicX, bool periodicY) {
    C.nx = F.nx / 2; C.ny = F.ny / 2; C.nz = F.nz / 2;
    C.cx.assign(C.n(), 0.0); C.cy.assign(C.n(), 0.0); C.cz.assign(C.n(), 0.0);
    for (int K = 0; K < C.nz; ++K)
        for (int J = 0; J < C.ny; ++J)
            for (int I = 0; I < C.nx; ++I) {
                int cc = C.idx(I, J, K);
                double sx = 0, sy = 0, sz = 0;
                for (int d1 = 0; d1 < 2; ++d1)
                    for (int d2 = 0; d2 < 2; ++d2) {
                        sx += F.cx[F.idx(2 * I + 1, 2 * J + d1, 2 * K + d2)];
                        sy += F.cy[F.idx(2 * I + d1, 2 * J + 1, 2 * K + d2)];
                        sz += F.cz[F.idx(2 * I + d1, 2 * J + d2, 2 * K + 1)];
                    }
                C.cx[cc] = sx; C.cy[cc] = sy; C.cz[cc] = sz;
            }
    mgBuildDiag(C, periodicX, periodicY);
}

// Damped-Jacobi smoothing (symmetric: same sweep count pre/post)
static void mgSmooth(const MGLevel& L, std::vector<double>& x, const std::vector<double>& b,
                     int sweeps, double omega, bool periodicX, bool periodicY) {
    std::vector<double> Ax;
    for (int s = 0; s < sweeps; ++s) {
        mgApply(L, x, Ax, periodicX, periodicY);
        for (size_t c = 0; c < L.n(); ++c)
            if (L.diag[c] > 1e-30) x[c] += omega * (b[c] - Ax[c]) / L.diag[c];
    }
}

static void mgCoarseSolve(MGLevel& L, std::vector<double>& x, const std::vector<double>& b,
                          bool periodicX, bool periodicY) {
    const size_t n = L.n();
    std::vector<double> r(n), z(n), p(n), Ap(n), Ax;
    mgApply(L, x, Ax, periodicX, periodicY);
    for (size_t c = 0; c < n; ++c) r[c] = b[c] - Ax[c];
    auto dot = [&](const std::vector<double>& a, const std::vector<double>& bb) {
        double s = 0; for (size_t c = 0; c < n; ++c) s += a[c] * bb[c]; return s;
    };
    double bnorm = std::sqrt(dot(b, b));
    if (bnorm < 1e-30) { std::fill(x.begin(), x.end(), 0.0); return; }
    for (size_t c = 0; c < n; ++c) z[c] = (L.diag[c] > 1e-30) ? r[c] / L.diag[c] : 0.0;
    p = z;
    double rz = dot(r, z);
    for (int it = 0; it < 200; ++it) {
        if (std::sqrt(dot(r, r)) <= 1e-11 * bnorm) break;
        mgApply(L, p, Ap, periodicX, periodicY);
        double pAp = dot(p, Ap);
        if (pAp <= 1e-300) break;
        double alpha = rz / pAp;
        for (size_t c = 0; c < n; ++c) { x[c] += alpha * p[c]; r[c] -= alpha * Ap[c]; }
        for (size_t c = 0; c < n; ++c) z[c] = (L.diag[c] > 1e-30) ? r[c] / L.diag[c] : 0.0;
        double rz2 = dot(r, z);
        double beta = (std::fabs(rz) > 1e-300) ? rz2 / rz : 0.0;
        for (size_t c = 0; c < n; ++c) p[c] = z[c] + beta * p[c];
        rz = rz2;
    }
}

static void mgVcycle(std::vector<MGLevel>& levels, int lvl, std::vector<double>& x,
                     const std::vector<double>& b, bool periodicX, bool periodicY) {
    MGLevel& L = levels[lvl];
    if (lvl == (int)levels.size() - 1) {
        mgCoarseSolve(L, x, b, periodicX, periodicY);
        return;
    }
    mgSmooth(L, x, b, 2, 0.8, periodicX, periodicY);
    const MGLevel& F = L;
    MGLevel& C = levels[lvl + 1];
    std::vector<double> Ax, r(F.n());
    mgApply(F, x, Ax, periodicX, periodicY);
    for (size_t c = 0; c < F.n(); ++c) r[c] = b[c] - Ax[c];
    std::vector<double> bc(C.n(), 0.0);
    for (int K = 0; K < C.nz; ++K)
        for (int J = 0; J < C.ny; ++J)
            for (int I = 0; I < C.nx; ++I) {
                double s = 0;
                for (int d1 = 0; d1 < 2; ++d1)
                    for (int d2 = 0; d2 < 2; ++d2)
                        for (int d3 = 0; d3 < 2; ++d3)
                            s += r[F.idx(2 * I + d1, 2 * J + d2, 2 * K + d3)];
                bc[C.idx(I, J, K)] = s;
            }
    std::vector<double> ec(C.n(), 0.0);
    mgVcycle(levels, lvl + 1, ec, bc, periodicX, periodicY);
    for (int K = 0; K < C.nz; ++K)
        for (int J = 0; J < C.ny; ++J)
            for (int I = 0; I < C.nx; ++I) {
                double e = ec[C.idx(I, J, K)];
                for (int d1 = 0; d1 < 2; ++d1)
                    for (int d2 = 0; d2 < 2; ++d2)
                        for (int d3 = 0; d3 < 2; ++d3)
                            x[F.idx(2 * I + d1, 2 * J + d2, 2 * K + d3)] += e;
            }
    mgSmooth(L, x, b, 2, 0.8, periodicX, periodicY);
}

// Multigrid-preconditioned CG on flat domain. Returns iterations.
static int mgSolveFlat(const std::vector<double>& cx, const std::vector<double>& cy,
                       const std::vector<double>& cz, int nx, int ny, int nz,
                       bool periodicX, bool periodicY, std::vector<double>& x,
                       const std::vector<double>& rhs, double tol, int maxIter,
                       double& relResidual) {
    std::vector<MGLevel> levels;
    levels.emplace_back();
    levels[0].nx = nx; levels[0].ny = ny; levels[0].nz = nz;
    levels[0].cx = cx; levels[0].cy = cy; levels[0].cz = cz;
    mgBuildDiag(levels[0], periodicX, periodicY);
    while ((levels.back().nx % 2 == 0) && (levels.back().ny % 2 == 0) &&
           (levels.back().nz % 2 == 0) && levels.back().nx >= 2 && levels.back().ny >= 2 &&
           levels.back().nz >= 2) {
        MGLevel c;
        mgCoarsen(levels.back(), c, periodicX, periodicY);
        if (c.nx < 1 || c.ny < 1 || c.nz < 1) break;
        levels.push_back(std::move(c));
        if (levels.back().nx < 2 || levels.back().ny < 2 || levels.back().nz < 2) break;
    }
    const size_t n = (size_t)nx * ny * nz;
    std::vector<double> b(n, 0.0);
    double sumb = 0.0, sumx=0.0;
    for (size_t c = 0; c < n; ++c) { b[c] = -rhs[c]; sumb += b[c]; sumx+=x[c]; }
    double mean = sumb / (double)n, gauge=sumx/double(n);
    for (size_t c = 0; c < n; ++c) { b[c] -= mean; x[c] -= gauge; }
    auto dot = [&](const std::vector<double>& a, const std::vector<double>& bb) {
        double s = 0; for (size_t c = 0; c < n; ++c) s += a[c] * bb[c]; return s;
    };
    double bnorm = std::sqrt(dot(b, b));
    if (bnorm < 1e-24) {
        std::fill(x.begin(),x.end(),0.0);
        relResidual = 0.0;
        return 0;
    }
    std::vector<double> Ax, r(n), z(n), p(n), Ap(n);
    mgApply(levels[0], x, Ax, periodicX, periodicY);
    for (size_t c = 0; c < n; ++c) r[c] = b[c] - Ax[c];
    { double s = 0; for (double v : r) s += v; s /= (double)n; for (double& v : r) v -= s; }
    // After applying surface fluxes the new divergence can be orders
    // of magnitude smaller than the pre-transport pressure correction.
    // Starting with that correction destroys the tiny RHS by cancellation.
    // Choose the better residual without relaxing the solver tolerance.
    if(dot(r,r)>bnorm*bnorm) {
        std::fill(x.begin(),x.end(),0.0);
        r=b;
    }
    auto precondition = [&](const std::vector<double>& rr, std::vector<double>& zz) {
        zz.assign(n, 0.0);
        mgVcycle(levels, 0, zz, rr, periodicX, periodicY);
        double s = 0; for (double v : zz) s += v; s /= (double)n; for (double& v : zz) v -= s;
    };
    precondition(r, z);
    p = z;
    double rz = dot(r, z);
    double rnorm = std::sqrt(dot(r, r));
    double target = tol * bnorm;
    int it = 0;
    for (it = 0; it < maxIter; ++it) {
        if (rnorm <= target) break;
        mgApply(levels[0], p, Ap, periodicX, periodicY);
        double pAp = dot(p, Ap);
        if (pAp <= 1e-300) break;
        double alpha = rz / pAp;
        for (size_t c = 0; c < n; ++c) { x[c] += alpha * p[c]; r[c] -= alpha * Ap[c]; }
        rnorm = std::sqrt(dot(r, r));
        if (rnorm <= target) { ++it; break; }
        precondition(r, z);
        double rz2 = dot(r, z);
        double beta = (std::fabs(rz) > 1e-300) ? rz2 / rz : 0.0;
        for (size_t c = 0; c < n; ++c) p[c] = z[c] + beta * p[c];
        rz = rz2;
    }
    relResidual = rnorm / std::max(bnorm, 1e-300);
    return it;
}

} // anonymous namespace

// ----------------------------------------------------------------------------
// Terrain / general diagonal-preconditioned CG (also used as fallback)
// ----------------------------------------------------------------------------

void WeatherModel3D::solvePoisson(std::vector<double>& x, const std::vector<double>& rhs,
                                  double tol, int maxIter) {
    const size_t ncell = cfg_.cells();
    // ---- fast path: flat lower boundary -> geometric multigrid PCG ----
    bool flat = cfg_.periodicX && cfg_.periodicY;
    if (flat) {
        for (int c = 0; c < nx_ * ny_; ++c) if (kbot[c] != 0) { flat = false; break; }
    }
    if (flat) {
        const size_t nu = (size_t)nx_ * ny_ * nz_;
        std::vector<double> cx(nu, 0.0), cy(nu, 0.0), cz(nu, 0.0);
        const double invdx2 = 1.0 / (dx_ * dx_), invdy2 = 1.0 / (dy_ * dy_), invdz2 = 1.0 / (dz_ * dz_);
        for (int k = 0; k < nz_; ++k) {
            double rho = rho0Ref[k];
            double rhoTop = (k + 1 < nz_) ? 0.5 * (rho0Ref[k] + rho0Ref[k + 1]) : 0.0;
            for (int j = 0; j < ny_; ++j) {
                for (int i = 0; i < nx_; ++i) {
                    int c = cidx(i, j, k);
                    bool hasX = cfg_.periodicX || (i + 1 < nx_);
                    bool hasY = cfg_.periodicY || (j + 1 < ny_);
                    cx[c] = hasX ? rho * invdx2 : 0.0;
                    cy[c] = hasY ? rho * invdy2 : 0.0;
                    cz[c] = rhoTop * invdz2;
                }
            }
        }
        double relRes = 0.0;
        int it = mgSolveFlat(cx, cy, cz, nx_, ny_, nz_, cfg_.periodicX, cfg_.periodicY,
                             x, rhs, tol, maxIter, relRes);
        lastProjectionIters = (double)it;
        lastProjectionResidual = relRes;
        return;
    }
    std::vector<double> diag(ncell, 0.0);
    auto rhoAt = [&](int i, int j, int k) -> double {
        (void)i; (void)j;
        if (k < 0 || k >= nz_) return 0.0;
        return rho0Ref[k];
    };
    const double invdx2 = 1.0 / (dx_ * dx_), invdy2 = 1.0 / (dy_ * dy_), invdz2 = 1.0 / (dz_ * dz_);
    // Build diagonal of B = -A (A = div(rho0 grad), negative semi-definite)
    for (int k = 0; k < nz_; ++k) {
        for (int j = 0; j < ny_; ++j) {
            for (int i = 0; i < nx_; ++i) {
                if (!isFluid(i, j, k)) continue;
                int c = cidx(i, j, k);
                double d = 0.0;
                int ip = cfg_.periodicX ? wrapI(i + 1) : i + 1;
                if ((cfg_.periodicX || i + 1 < nx_) && isFluid(ip, j, k))
                    d += rhoAt(i, j, k) * invdx2;
                int im = cfg_.periodicX ? wrapI(i - 1) : i - 1;
                if ((cfg_.periodicX || i - 1 >= 0) && isFluid(im, j, k))
                    d += rhoAt(i, j, k) * invdx2;
                int jp = cfg_.periodicY ? wrapJ(j + 1) : j + 1;
                if ((cfg_.periodicY || j + 1 < ny_) && isFluid(i, jp, k))
                    d += rhoAt(i, j, k) * invdy2;
                int jm = cfg_.periodicY ? wrapJ(j - 1) : j - 1;
                if ((cfg_.periodicY || j - 1 >= 0) && isFluid(i, jm, k))
                    d += rhoAt(i, j, k) * invdy2;
                if (k + 1 < nz_ && isFluid(i, j, k + 1))
                    d += 0.5 * (rhoAt(i, j, k) + rhoAt(i, j, k + 1)) * invdz2;
                if (k - 1 >= 0 && isFluid(i, j, k - 1))
                    d += 0.5 * (rhoAt(i, j, k) + rhoAt(i, j, k - 1)) * invdz2;
                diag[c] = d;
            }
        }
    }
    auto applyB = [&](const std::vector<double>& in, std::vector<double>& out) {
        std::fill(out.begin(), out.end(), 0.0);
        for (int k = 0; k < nz_; ++k) {
            for (int j = 0; j < ny_; ++j) {
                for (int i = 0; i < nx_; ++i) {
                    if (!isFluid(i, j, k)) continue;
                    int c = cidx(i, j, k);
                    double rho = rhoAt(i, j, k);
                    double v = diag[c] * in[c];
                    int ip = cfg_.periodicX ? wrapI(i + 1) : i + 1;
                    if ((cfg_.periodicX || i + 1 < nx_) && isFluid(ip, j, k))
                        v -= rho * invdx2 * in[cidx(ip, j, k)];
                    int im = cfg_.periodicX ? wrapI(i - 1) : i - 1;
                    if ((cfg_.periodicX || i - 1 >= 0) && isFluid(im, j, k))
                        v -= rho * invdx2 * in[cidx(im, j, k)];
                    int jp = cfg_.periodicY ? wrapJ(j + 1) : j + 1;
                    if ((cfg_.periodicY || j + 1 < ny_) && isFluid(i, jp, k))
                        v -= rho * invdy2 * in[cidx(i, jp, k)];
                    int jm = cfg_.periodicY ? wrapJ(j - 1) : j - 1;
                    if ((cfg_.periodicY || j - 1 >= 0) && isFluid(i, jm, k))
                        v -= rho * invdy2 * in[cidx(i, jm, k)];
                    if (k + 1 < nz_ && isFluid(i, j, k + 1))
                        v -= 0.5 * (rho + rhoAt(i, j, k + 1)) * invdz2 * in[cidx(i, j, k + 1)];
                    if (k - 1 >= 0 && isFluid(i, j, k - 1))
                        v -= 0.5 * (rho + rhoAt(i, j, k - 1)) * invdz2 * in[cidx(i, j, k - 1)];
                    out[c] = v;
                }
            }
        }
    };
    // mean helper over fluid cells
    auto subtractMean = [&](std::vector<double>& v) {
        double sum = 0.0; long long cnt = 0;
        for (int k = 0; k < nz_; ++k)
            for (int j = 0; j < ny_; ++j)
                for (int i = 0; i < nx_; ++i)
                    if (isFluid(i, j, k)) { sum += v[cidx(i, j, k)]; cnt++; }
        if (cnt == 0) return;
        double m = sum / (double)cnt;
        for (int k = 0; k < nz_; ++k)
            for (int j = 0; j < ny_; ++j)
                for (int i = 0; i < nx_; ++i)
                    if (isFluid(i, j, k)) v[cidx(i, j, k)] -= m;
    };
    auto dot = [&](const std::vector<double>& a, const std::vector<double>& b) {
        double s = 0.0;
        for (int k = 0; k < nz_; ++k)
            for (int j = 0; j < ny_; ++j)
                for (int i = 0; i < nx_; ++i)
                    if (isFluid(i, j, k)) s += a[cidx(i, j, k)] * b[cidx(i, j, k)];
        return s;
    };

    std::vector<double> b(ncell, 0.0);
    for (int k = 0; k < nz_; ++k)
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i)
                if (isFluid(i, j, k)) b[cidx(i, j, k)] = -rhs[cidx(i, j, k)];
    subtractMean(b);
    double bnorm = std::sqrt(dot(b, b));
    if (bnorm < 1e-22) {
        std::fill(x.begin(), x.end(), 0.0);
        lastProjectionIters = 0; lastProjectionResidual = 0.0;
        return;
    }
    subtractMean(x);
    std::vector<double> Ax(ncell, 0.0), r(ncell, 0.0), z(ncell, 0.0), p(ncell, 0.0), Ap(ncell, 0.0);
    applyB(x, Ax);
    for (size_t c = 0; c < ncell; ++c) r[c] = b[c] - Ax[c];
    subtractMean(r);
    if(dot(r,r)>bnorm*bnorm) {
        std::fill(x.begin(),x.end(),0.0);
        r=b;
    }
    auto precond = [&](const std::vector<double>& rr, std::vector<double>& zz) {
        for (size_t c = 0; c < ncell; ++c) zz[c] = (diag[c] > 1e-30) ? rr[c] / diag[c] : 0.0;
        subtractMean(zz);
    };
    precond(r, z);
    p = z;
    double rz = dot(r, z);
    double rnorm = std::sqrt(dot(r, r));
    int it = 0;
    double target = tol * bnorm;
    for (it = 0; it < maxIter; ++it) {
        if (rnorm <= target) break;
        applyB(p, Ap);
        double pAp = dot(p, Ap);
        if (pAp <= 1e-300) break;
        double alpha = rz / pAp;
        for (size_t c = 0; c < ncell; ++c) { x[c] += alpha * p[c]; r[c] -= alpha * Ap[c]; }
        rnorm = std::sqrt(dot(r, r));
        if (rnorm <= target) { ++it; break; }
        precond(r, z);
        double rznew = dot(r, z);
        double beta = (std::fabs(rz) > 1e-300) ? rznew / rz : 0.0;
        for (size_t c = 0; c < ncell; ++c) p[c] = z[c] + beta * p[c];
        rz = rznew;
    }
    // zero solid entries
    for (int k = 0; k < nz_; ++k)
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i)
                if (!isFluid(i, j, k)) x[cidx(i, j, k)] = 0.0;
    lastProjectionIters = (double)it;
    lastProjectionResidual = rnorm / std::max(bnorm, 1e-300);
}

void WeatherModel3D::project(std::vector<double>& uu, std::vector<double>& vv, std::vector<double>& ww,
                             double dt) {
    const size_t ncell = cfg_.cells();
    // zero non-fluid faces
    for (int k = 0; k < nz_; ++k) {
        for (int j = 0; j < ny_; ++j) {
            for (int iu = 0; iu <= nx_; ++iu)
                if (!uFaceFluid(iu, j, k)) uu[uidx(iu, j, k)] = 0.0;
        }
    }
    if (cfg_.periodicX)
        for (int k = 0; k < nz_; ++k)
            for (int j = 0; j < ny_; ++j) uu[uidx(nx_, j, k)] = uu[uidx(0, j, k)];
    for (int k = 0; k < nz_; ++k) {
        for (int jv = 0; jv <= ny_; ++jv) {
            for (int i = 0; i < nx_; ++i)
                if (!vFaceFluid(i, jv, k)) vv[vidx(i, jv, k)] = 0.0;
        }
    }
    if (cfg_.periodicY)
        for (int k = 0; k < nz_; ++k)
            for (int i = 0; i < nx_; ++i) vv[vidx(i, ny_, k)] = vv[vidx(i, 0, k)];
    for (int k = 0; k <= nz_; ++k)
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i)
                if (!wFaceFluid(i, j, k)) ww[widx(i, j, k)] = 0.0;

    std::vector<double> rhs(ncell, 0.0);
    bool columnFlow=std::all_of(kbot.begin(),kbot.end(),[&](int kb){ return kb==kbot[0]; });
    for (int k = 0; k < nz_; ++k) {
        for (int j = 0; j < ny_; ++j) {
            for (int i = 0; i < nx_; ++i) {
                if (!isFluid(i, j, k)) continue;
                int c = cidx(i, j, k);
                double rhoH = rho0Ref[k];
                // east face of cell i is u face index i+1 (index nx mirrors 0 when periodic)
                double ue = cfg_.periodicX ? uu[uidx(i + 1, j, k)]
                                           : ((i + 1 < nx_) ? uu[uidx(i + 1, j, k)] : 0.0);
                double uw = uu[uidx(i, j, k)];
                double vn, vs;
                if (cfg_.periodicY) vn = vv[vidx(i, j + 1, k)];
                else vn = (j + 1 < ny_) ? vv[vidx(i, j + 1, k)] : 0.0;
                vs = vv[vidx(i, j, k)];
                double wt = (k + 1 < nz_ && isFluid(i, j, k + 1)) ? ww[widx(i, j, k + 1)] : 0.0;
                double wb = (k - 1 >= 0 && isFluid(i, j, k - 1)) ? ww[widx(i, j, k)] : 0.0;
                double rhoT = (k + 1 < nz_) ? 0.5 * (rho0Ref[k] + rho0Ref[k + 1]) : 0.0;
                double rhoB = (k - 1 >= 0) ? 0.5 * (rho0Ref[k] + rho0Ref[k - 1]) : 0.0;
                columnFlow = columnFlow && ue==uw && vn==vs && wb==ww[widx(0,0,k)];
                double div = rhoH * ((ue - uw) / dx_ + (vn - vs) / dy_) + (rhoT * wt - rhoB * wb) / dz_;
                rhs[c] = div / dt;
            }
        }
    }
    // A uniform marine layer often has only a vertical pressure
    // correction. With impermeable top and bottom and no horizontal
    // divergence, rho*w must vanish on every face. Integrate the exact
    // gradient directly. Any horizontal variation takes the full solver.
    if(columnFlow){
        double pressure=0;
        for(int k=0;k<nz_;++k) {
            pressure+=ww[widx(0,0,k)]*dz_/dt;
            std::fill_n(phi.begin()+cidx(0,0,k),nx_*ny_,pressure);
        }
        std::fill(ww.begin(),ww.end(),0.);
        lastProjectionIters=lastProjectionResidual=0;
        return;
    }
    // enforce compatibility (zero mean over fluid cells)
    {
        double sum = 0.0; long long cnt = 0;
        for (int k = 0; k < nz_; ++k) for (int j = 0; j < ny_; ++j) for (int i = 0; i < nx_; ++i)
            if (isFluid(i, j, k)) { sum += rhs[cidx(i, j, k)]; cnt++; }
        if (cnt > 0) { double m = sum / (double)cnt;
            for (int k = 0; k < nz_; ++k) for (int j = 0; j < ny_; ++j) for (int i = 0; i < nx_; ++i)
                if (isFluid(i, j, k)) rhs[cidx(i, j, k)] -= m; }
    }
    solvePoisson(phi, rhs, 1e-8, 500);
    // subtract pressure gradient
    double invdx = 1.0 / dx_, invdy = 1.0 / dy_, invdz = 1.0 / dz_;
    int iuBegin = cfg_.periodicX ? 0 : 1;
    for (int k = 0; k < nz_; ++k) {
        for (int j = 0; j < ny_; ++j) {
            int jj = cfg_.periodicY ? wrapJ(j) : j;
            for (int iu = iuBegin; iu < nx_; ++iu) {
                if (!uFaceFluid(iu, jj, k)) continue;
                int right = cfg_.periodicX ? ((iu % nx_) + nx_) % nx_ : iu;
                int left = cfg_.periodicX ? (right - 1 + nx_) % nx_ : iu - 1;
                double grad = (phi[cidx(right, jj, k)] - phi[cidx(left, jj, k)]) * invdx;
                uu[uidx(right, jj, k)] -= dt * grad;
            }
        }
    }
    int jvBegin = cfg_.periodicY ? 0 : 1;
    for (int k = 0; k < nz_; ++k) {
        for (int jv = jvBegin; jv < ny_; ++jv) {
            for (int i = 0; i < nx_; ++i) {
                if (!vFaceFluid(i, jv, k)) continue;
                int ii = cfg_.periodicX ? wrapI(i) : i;
                int north = cfg_.periodicY ? ((jv % ny_) + ny_) % ny_ : jv;
                int south = cfg_.periodicY ? (north - 1 + ny_) % ny_ : jv - 1;
                double grad = (phi[cidx(ii, north, k)] - phi[cidx(ii, south, k)]) * invdy;
                vv[vidx(ii, north, k)] -= dt * grad;
            }
        }
    }
    for (int k = 1; k < nz_; ++k) {
        for (int j = 0; j < ny_; ++j) {
            int jj = cfg_.periodicY ? wrapJ(j) : j;
            for (int i = 0; i < nx_; ++i) {
                if (!wFaceFluid(i, jj, k)) continue;
                int ii = cfg_.periodicX ? wrapI(i) : i;
                double grad = (phi[cidx(ii, jj, k)] - phi[cidx(ii, jj, k - 1)]) * invdz;
                ww[widx(ii, jj, k)] -= dt * grad;
            }
        }
    }
    // re-enforce masks and periodic mirrors
    for (int k = 0; k < nz_; ++k) {
        for (int j = 0; j < ny_; ++j)
            for (int iu = 0; iu <= nx_; ++iu)
                if (!uFaceFluid(iu, j, k)) uu[uidx(iu, j, k)] = 0.0;
    }
    if (cfg_.periodicX)
        for (int k = 0; k < nz_; ++k)
            for (int j = 0; j < ny_; ++j) uu[uidx(nx_, j, k)] = uu[uidx(0, j, k)];
    for (int k = 0; k < nz_; ++k) {
        for (int jv = 0; jv <= ny_; ++jv)
            for (int i = 0; i < nx_; ++i)
                if (!vFaceFluid(i, jv, k)) vv[vidx(i, jv, k)] = 0.0;
    }
    if (cfg_.periodicY)
        for (int k = 0; k < nz_; ++k)
            for (int i = 0; i < nx_; ++i) vv[vidx(i, ny_, k)] = vv[vidx(i, 0, k)];
    for (int k = 0; k <= nz_; ++k)
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i)
                if (!wFaceFluid(i, j, k)) ww[widx(i, j, k)] = 0.0;
}

// ============================================================================
// 11. Time integration (Heun RK2 + projection, operator-split physics)
// ============================================================================
void WeatherModel3D::step(double dt) {
    if (!(dt>0) || !std::isfinite(dt)) return;
    const size_t ncell = cfg_.cells();
    // Ensure the initial velocity field is solenoidal (handles user-supplied initial
    // data and the small divergence introduced by terrain surface drag).
    if (maxAbsDivergence() > 1e-7) project(u, v, w, dt);
    // state 0 backups
    std::vector<double> u0 = u, v0 = v, w0 = w;
    std::vector<double> th0 = theta, qv0 = qv, qc0 = qc, qi0 = qi, qr0 = qr, qs0 = qs, tke0 = tke;

    updateBuoyancy();
    computeEddyDiffusivities();
    // ---- stage 1 tendencies from state 0 ----
    std::vector<double> du, dv, dw, dtke;
    computeMomentumTendency(u, v, w, theta, qv, qc, qi, qr, qs, km, kh, tke, du, dv, dw, dtke);
    std::vector<double> dtke1 = dtke;
    std::vector<double> dsTh, dsQv, dsQc, dsQi, dsQr, dsQs, dsTke;
    std::vector<double> dsDrop, drop1;
    if(cfg_.spectrumRain) {
        for(size_t c=0;c<ncell;++c)
            cloudDrops[c]=activeDrops(qc[c],cloudDrops[c],rho0Cell[c],cfg_.cloudNumberM3);
        computeScalarTendency(u,v,w,cloudDrops,kh,true,dsDrop);
    }
    computeScalarTendency(u, v, w, theta, kh, true, dsTh);
    computeScalarTendency(u, v, w, qv, kh, true, dsQv);
    computeScalarTendency(u, v, w, qc, kh, true, dsQc);
    computeScalarTendency(u, v, w, qi, kh, true, dsQi);
    computeScalarTendency(u, v, w, qr, kh, true, dsQr);
    computeScalarTendency(u, v, w, qs, kh, true, dsQs);
    computeScalarTendency(u, v, w, tke, ke, false, dsTke);
    std::vector<double> u1(u0.size()), v1(v0.size()), w1(w0.size());
    for (size_t n = 0; n < u0.size(); ++n) u1[n] = u0[n] + dt * du[n];
    for (size_t n = 0; n < v0.size(); ++n) v1[n] = v0[n] + dt * dv[n];
    for (size_t n = 0; n < w0.size(); ++n) w1[n] = w0[n] + dt * dw[n];
    project(u1, v1, w1, dt);
    auto advanceScalar = [&](const std::vector<double>& s0, const std::vector<double>& ds, double dtt,
                             bool nonneg) {
        std::vector<double> out = s0;
        for (int k = 0; k < nz_; ++k)
            for (int j = 0; j < ny_; ++j)
                for (int i = 0; i < nx_; ++i) {
                    if (!isFluid(i, j, k)) continue;
                    int c = cidx(i, j, k);
                    double v2 = s0[c] + dtt * ds[c];
                    if (nonneg && v2 < 0.0) v2 = 0.0;
                    out[c] = v2;
                }
        return out;
    };
    if(cfg_.spectrumRain) drop1=advanceScalar(cloudDrops,dsDrop,dt,true);
    std::vector<double> th1 = advanceScalar(th0, dsTh, dt, false);
    std::vector<double> qv1 = advanceScalar(qv0, dsQv, dt, true);
    std::vector<double> qc1 = advanceScalar(qc0, dsQc, dt, true);
    std::vector<double> qi1 = advanceScalar(qi0, dsQi, dt, true);
    std::vector<double> qr1 = advanceScalar(qr0, dsQr, dt, true);
    std::vector<double> qs1 = advanceScalar(qs0, dsQs, dt, true);
    std::vector<double> tke1 = tke0;
    for (int k = 0; k < nz_; ++k)
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i) {
                int c = cidx(i, j, k);
                if (!isFluid(i, j, k)) continue;
                double v2 = tke0[c] + dt * (dsTke[c] + dtke[c]);
                tke1[c] = std::max(v2, cfg_.tkeBackground);
            }

    // ---- stage 2 tendencies from state 1 (K fields lagged, standard explicit LES splitting) ----
    computeMomentumTendency(u1, v1, w1, th1, qv1, qc1, qi1, qr1, qs1, km, kh, tke1, du, dv, dw, dtke, false);
    dtke = dtke1;
    if(cfg_.spectrumRain) computeScalarTendency(u1,v1,w1,drop1,kh,true,dsDrop);
    computeScalarTendency(u1, v1, w1, th1, kh, true, dsTh);
    computeScalarTendency(u1, v1, w1, qv1, kh, true, dsQv);
    computeScalarTendency(u1, v1, w1, qc1, kh, true, dsQc);
    computeScalarTendency(u1, v1, w1, qi1, kh, true, dsQi);
    computeScalarTendency(u1, v1, w1, qr1, kh, true, dsQr);
    computeScalarTendency(u1, v1, w1, qs1, kh, true, dsQs);
    computeScalarTendency(u1, v1, w1, tke1, ke, false, dsTke);
    std::vector<double> u2 = u1, v2 = v1, w2 = w1;
    for (size_t n = 0; n < u2.size(); ++n) u2[n] = u1[n] + dt * du[n];
    for (size_t n = 0; n < v2.size(); ++n) v2[n] = v1[n] + dt * dv[n];
    for (size_t n = 0; n < w2.size(); ++n) w2[n] = w1[n] + dt * dw[n];
    project(u2, v2, w2, dt);
    std::vector<double> th2 = advanceScalar(th1, dsTh, dt, false);
    std::vector<double> qv2 = advanceScalar(qv1, dsQv, dt, true);
    std::vector<double> qc2 = advanceScalar(qc1, dsQc, dt, true);
    std::vector<double> qi2 = advanceScalar(qi1, dsQi, dt, true);
    std::vector<double> qr2 = advanceScalar(qr1, dsQr, dt, true);
    std::vector<double> qs2 = advanceScalar(qs1, dsQs, dt, true);
    std::vector<double> tke2 = tke1;
    for (int k = 0; k < nz_; ++k)
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i) {
                int c = cidx(i, j, k);
                if (!isFluid(i, j, k)) continue;
                double v3 = tke1[c] + dt * (dsTke[c] + dtke[c]);
                tke2[c] = std::max(v3, cfg_.tkeBackground);
            }

    // ---- Heun average (both velocities divergence-free, average stays divergence-free) ----
    for (size_t n = 0; n < u.size(); ++n) u[n] = 0.5 * (u0[n] + u2[n]);
    for (size_t n = 0; n < v.size(); ++n) v[n] = 0.5 * (v0[n] + v2[n]);
    for (size_t n = 0; n < w.size(); ++n) w[n] = 0.5 * (w0[n] + w2[n]);
    for (int k = 0; k < nz_; ++k)
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i) {
                int c = cidx(i, j, k);
                if (!isFluid(i, j, k)) continue;
                theta[c] = 0.5 * (th0[c] + th2[c]);
                if(cfg_.spectrumRain)
                    cloudDrops[c]=0.5*(cloudDrops[c]+std::max(0.,drop1[c]+dt*dsDrop[c]));
                qv[c] = std::max(0.0, 0.5 * (qv0[c] + qv2[c]));
                qc[c] = std::max(0.0, 0.5 * (qc0[c] + qc2[c]));
                qi[c] = std::max(0.0, 0.5 * (qi0[c] + qi2[c]));
                qr[c] = std::max(0.0, 0.5 * (qr0[c] + qr2[c]));
                qs[c] = std::max(0.0, 0.5 * (qs0[c] + qs2[c]));
                tke[c] = std::max(cfg_.tkeBackground, 0.5 * (tke0[c] + tke2[c]));
            }
    enforceMasks();

    // ---- operator-split physics: radiation, surface fluxes, cloud microphysics ----
    if (cfg_.radiation) {
        computeRadiation();
        for (int k = 0; k < nz_; ++k)
            for (int j = 0; j < ny_; ++j)
                for (int i = 0; i < nx_; ++i) {
                    if (!isFluid(i, j, k)) continue;
                    int c = cidx(i, j, k);
                    theta[c] += dt * radHeating[c];
                }
    } else {
        std::fill(radHeating.begin(), radHeating.end(), 0.0);
        std::fill(swHeating.begin(), swHeating.end(), 0.0);
        std::fill(lwHeating.begin(), lwHeating.end(), 0.0);
    }
    if (cfg_.surfaceFluxes) {
        applySurfaceFluxes(dt);
        project(u, v, w, dt);
    }
    if (cfg_.microphysics != MicrophysicsScheme::None) stepMicrophysics(dt);

    simTime += dt;
    updateBuoyancy();
    lastMaxCfl = maxCfl() * dt;
    lastSteps += 1.0;
}

// ============================================================================
// 12. CFL diagnostics
// ============================================================================
double WeatherModel3D::maxCfl() const {
    double advRate = 0.0;
    double waveRate = 0.0;
    double diffRate = 0.0;
    double tkeRate = 0.0;
    double fallRate = 0.0;
    const double invdx = 1.0 / dx_, invdy = 1.0 / dy_, invdz = 1.0 / dz_;
    const double g = cfg_.gravity;
    const bool bouss = (cfg_.pressureMode == PressureMode::Boussinesq);
    const double Delta = std::cbrt(dx_ * dy_ * dz_);
    double maxK = 0.0;
    for (int k = 0; k < nz_; ++k) {
        for (int j = 0; j < ny_; ++j) {
            for (int i = 0; i < nx_; ++i) {
                if (!isFluid(i, j, k)) continue;
                int c = cidx(i, j, k);
                double uc = velocityUAtCell(i, j, k);
                double vc = velocityVAtCell(i, j, k);
                double wc = velocityWAtCell(i, j, k);
                advRate = std::max(advRate, std::fabs(uc) * invdx + std::fabs(vc) * invdy + std::fabs(wc) * invdz);
                // total static stability N^2 = (g/thetaRef) d(thetaV)/dz
                double thvM = (k > 0 && isFluid(i, j, k - 1)) ? thetaVAt(i, j, k - 1) : thetaVAt(i, j, k);
                double thvP = (k + 1 < nz_ && isFluid(i, j, k + 1)) ? thetaVAt(i, j, k + 1) : thetaVAt(i, j, k);
                double dzEff = ((k > 0 && isFluid(i, j, k - 1)) ? dz_ : 0.0) + ((k + 1 < nz_ && isFluid(i, j, k + 1)) ? dz_ : 0.0);
                double N2 = 0.0;
                if (dzEff > 0.0) N2 = (g / std::max(thetaRef[k], 1.0)) * (thvP - thvM) / dzEff;
                (void)bouss;
                waveRate = std::max(waveRate, std::sqrt(std::max(N2, 0.0)));
                maxK = std::max(maxK, std::max(km[c], kh[c]));
                if (cfg_.turbulence == TurbulenceScheme::Deardorff && tke[c] > 0.0) {
                    double e = std::max(tke[c], cfg_.tkeBackground);
                    double l = Delta;
                    double N = std::sqrt(std::max(N2, 0.0));
                    if (N > 1e-8) l = std::min(Delta, 0.76 * std::sqrt(e) / N);
                    l = std::max(l, 0.05 * dz_);
                    double cEps = 0.19 + 0.74 * l / Delta;
                    tkeRate = std::max(tkeRate, cEps * std::sqrt(e) / l);
                }
                double qrC = qr[c];
                if (qrC > 1e-9) fallRate = std::max(fallRate, rainFallSpeedMps(rho0Cell[c], qrC) * invdz);
                if (qs[c] > 1e-9) fallRate = std::max(fallRate, 1.2 * invdz);
                if (qi[c] > 1e-9) fallRate = std::max(fallRate, 0.2 * invdz);
            }
        }
    }
    diffRate = 2.0 * maxK * (invdx * invdx + invdy * invdy + invdz * invdz);
    return std::max({advRate, waveRate, diffRate, tkeRate, fallRate});
}

double WeatherModel3D::stableTimeStep() const {
    double rate = maxCfl();
    if (rate < 1e-9) rate = 1e-9;
    return 0.7 / rate;
}

double WeatherModel3D::maxAbsDivergence() const {
    double maxDiv = 0.0;
    for (int k = 0; k < nz_; ++k) {
        for (int j = 0; j < ny_; ++j) {
            for (int i = 0; i < nx_; ++i) {
                if (!isFluid(i, j, k)) continue;
                double rhoH = rho0Ref[k];
                double ue = cfg_.periodicX ? u[uidx(i + 1, j, k)] : (i + 1 < nx_ ? u[uidx(i + 1, j, k)] : 0.0);
                double uw = u[uidx(i, j, k)];
                double vn = cfg_.periodicY ? v[vidx(i, j + 1, k)] : (j + 1 < ny_ ? v[vidx(i, j + 1, k)] : 0.0);
                double vs = v[vidx(i, j, k)];
                double wt = (k + 1 < nz_ && isFluid(i, j, k + 1)) ? w[widx(i, j, k + 1)] : 0.0;
                double wb = (k - 1 >= 0 && isFluid(i, j, k - 1)) ? w[widx(i, j, k)] : 0.0;
                double rhoT = (k + 1 < nz_) ? 0.5 * (rho0Ref[k] + rho0Ref[k + 1]) : 0.0;
                double rhoB = (k - 1 >= 0) ? 0.5 * (rho0Ref[k] + rho0Ref[k - 1]) : 0.0;
                double div = rhoH * ((ue - uw) / dx_ + (vn - vs) / dy_) + (rhoT * wt - rhoB * wb) / dz_;
                maxDiv = std::max(maxDiv, std::fabs(div / rho0Cell[cidx(i, j, k)]));
            }
        }
    }
    return maxDiv;
}

double WeatherModel3D::maxVelocity() const {
    double m = 0.0;
    for (double x : u) m = std::max(m, std::fabs(x));
    for (double x : v) m = std::max(m, std::fabs(x));
    for (double x : w) m = std::max(m, std::fabs(x));
    return m;
}

// ============================================================================
// 13. Conservation / energy diagnostics
// ============================================================================
double WeatherModel3D::kineticEnergyJ() const {
    const double dV = dx_ * dy_ * dz_;
    double ke = 0.0;
    int iuBegin = cfg_.periodicX ? 0 : 1;
    for (int k = 0; k < nz_; ++k) {
        for (int j = 0; j < ny_; ++j) {
            int jj = cfg_.periodicY ? wrapJ(j) : j;
            for (int iu = iuBegin; iu < nx_; ++iu) {
                if (!uFaceFluid(iu, jj, k)) continue;
                double uu = u[uidx(cfg_.periodicX ? ((iu % nx_) + nx_) % nx_ : iu, jj, k)];
                ke += 0.5 * rho0Ref[k] * uu * uu * dV;
            }
        }
    }
    int jvBegin = cfg_.periodicY ? 0 : 1;
    for (int k = 0; k < nz_; ++k) {
        for (int jv = jvBegin; jv < ny_; ++jv) {
            for (int i = 0; i < nx_; ++i) {
                if (!vFaceFluid(i, jv, k)) continue;
                double vv = v[vidx(cfg_.periodicX ? wrapI(i) : i, cfg_.periodicY ? ((jv % ny_) + ny_) % ny_ : jv, k)];
                ke += 0.5 * rho0Ref[k] * vv * vv * dV;
            }
        }
    }
    for (int k = 1; k < nz_; ++k) {
        for (int j = 0; j < ny_; ++j) {
            int jj = cfg_.periodicY ? wrapJ(j) : j;
            for (int i = 0; i < nx_; ++i) {
                if (!wFaceFluid(i, jj, k)) continue;
                int ii = cfg_.periodicX ? wrapI(i) : i;
                double wwv = w[widx(ii, jj, k)];
                double rhoF = 0.5 * (rho0Ref[k - 1] + rho0Ref[k]);
                ke += 0.5 * rhoF * wwv * wwv * dV;
            }
        }
    }
    return ke;
}

EnergyDiagnostics WeatherModel3D::energyDiagnostics() const {
    EnergyDiagnostics e;
    e.kinetic = kineticEnergyJ();
    const double dV = dx_ * dy_ * dz_;
    const double g = cfg_.gravity;
    const bool bouss = (cfg_.pressureMode == PressureMode::Boussinesq);
    for (int k = 0; k < nz_; ++k) {
        for (int j = 0; j < ny_; ++j) {
            for (int i = 0; i < nx_; ++i) {
                if (!isFluid(i, j, k)) continue;
                int c = cidx(i, j, k);
                double rho = rho0Cell[c];
                double T = theta[c] * exnerFunction(presRef[k]);
                e.internal += rho * Cpd * T * dV;
                e.latent += rho * (Lv0 * qv[c] - Lf0 * (qi[c] + qs[c])) * dV;
                double thv = virtualPotentialTemperature(theta[c], qv[c], qc[c], qi[c], qr[c], qs[c]);
                double zrel = zc[k] - z0_;
                if (bouss) {
                    e.potentialEffective += -rho * g * zrel * (thv - thetaRef[k]) / cfg_.theta0 * dV;
                } else {
                    e.potentialEffective += -rho * g * zrel * (thv - thetaRef[k]) / std::max(thetaRef[k], 1.0) * dV;
                }
            }
        }
    }
    // Frozen precipitation stored on the surface carries -Lf0 per kg relative
    // to the liquid reference, so domain moist enthalpy is invariant under fallout.
    e.precipLatent = -Lf0 * totalPrecipIceKg();
    e.mechanical = e.kinetic + e.potentialEffective;
    e.total = e.mechanical + e.internal + e.latent + e.precipLatent;
    return e;
}

double WeatherModel3D::dryMassKg() const {
    const double dV = dx_ * dy_ * dz_;
    double m = 0.0;
    for (int k = 0; k < nz_; ++k)
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i)
                if (isFluid(i, j, k)) m += rho0Cell[cidx(i, j, k)] * dV;
    return m;
}
double WeatherModel3D::totalWaterKg() const {
    const double dV = dx_ * dy_ * dz_;
    double w = 0.0;
    for (int k = 0; k < nz_; ++k)
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i) {
                if (!isFluid(i, j, k)) continue;
                int c = cidx(i, j, k);
                w += rho0Cell[c] * (qv[c] + qc[c] + qi[c] + qr[c] + qs[c]) * dV;
            }
    return w;
}
double WeatherModel3D::totalPrecipKg() const {
    double p = 0.0;
    for (double x : surfacePrecip) p += x;
    return p * dx_ * dy_;
}
double WeatherModel3D::totalPrecipIceKg() const {
    double p = 0.0;
    for (double x : surfacePrecipIce) p += x;
    return p * dx_ * dy_;
}
double WeatherModel3D::totalWaterKgInclPrecip() const { return totalWaterKg() + totalPrecipKg(); }
double WeatherModel3D::totalMoistEnthalpyJ() const {
    const double dV = dx_ * dy_ * dz_;
    double h = 0.0;
    for (int k = 0; k < nz_; ++k)
        for (int j = 0; j < ny_; ++j)
            for (int i = 0; i < nx_; ++i) {
                if (!isFluid(i, j, k)) continue;
                int c = cidx(i, j, k);
                double T = theta[c] * exnerFunction(presRef[k]);
                h += rho0Cell[c] * (Cpd * T + Lv0 * qv[c] - Lf0 * (qi[c] + qs[c])) * dV;
            }
    // Include the -Lf0 latent enthalpy of snow/cloud-ice stored on the surface,
    // so the moist enthalpy budget closes through sedimentation and fallout.
    h += -Lf0 * totalPrecipIceKg();
    return h;
}
double WeatherModel3D::totalMassKg() const { return dryMassKg() + totalWaterKgInclPrecip(); }

// ============================================================================
// 14. Bulk cloud microphysics (Kessler warm rain + simple bulk ice)
// ============================================================================
double WeatherModel3D::rainFallSpeedMps(double rhoAir, double qr) const {
    if (!(qr>1e-12 && rhoAir>0)) return 0.0;
    // Mass weighting N0 exp(-lambda D) gives a gamma density of shape 4.
    // Integrate the exponential velocity fit analytically, including its
    // lower speed floor (0.1 m/s) and 8 mm upper fit limit.
    const double slopeLength=inverseRainSlope(rhoAir*qr);
    if(!(slopeLength>0) || !std::isfinite(slopeLength)) return 0.0;
    const double lam=1.0/slopeLength;
    auto tail=[](double x){
        return x>100 ? 0.0 : std::exp(-x)*(1+x*(1+x*(0.5+x/6)));
    };
    const double lo=std::log(10.3/9.55)/600;
    constexpr double hi=0.008;
    const double ratio=lam/(lam+600);
    const double v=0.1+9.55*tail(lo*lam)-10.3*std::exp(-600*hi)*tail(hi*lam)
             -10.3*(ratio*ratio)*(ratio*ratio)*(tail(lo*(lam+600))-tail(hi*(lam+600)));
    return std::clamp(v,0.1,9.65);
}

void WeatherModel3D::stepMicrophysics(double dt) {
    if (cfg_.microphysics == MicrophysicsScheme::None || !(dt>0.0) || !std::isfinite(dt)) return;
    const bool warm = (cfg_.microphysics == MicrophysicsScheme::WarmRain ||
                       cfg_.microphysics == MicrophysicsScheme::Full);
    const bool ice = (cfg_.microphysics == MicrophysicsScheme::Full);

    // Rain evaporation rate dq_r/dt [kg/kg/s] from Maxwell diffusion over a
    // Marshall-Palmer DSD with Pruppacher-Klett (2010) ventilation:
    //   dm/dt = 2 pi D Dv rho (qv - qs) f_v,  f_v = 0.78 + 0.308 Sc^(1/3) Re^(1/2)
    auto rainRate = [&](double rho, double T, double p, double qrNow, double qvNow) -> double {
        if (qrNow < 1e-12) return 0.0;
        double scale = inverseRainSlope(rho*qrNow);
        double Dv = 2.26e-5 * std::pow(T / 273.15, 1.81) * (101325.0 / std::max(p, 1000.0));
        double nu = 1.5e-5 * std::pow(T / 293.15, 1.7);
        double Sc = nu / Dv;
        double dq = qvNow - satMixingRatio(T, p, false);
        double sum = 0.0;
        for (int ii = 0; ii < kLagN; ++ii) {
            double D = lagX_[ii] * scale;
            double Dmm = std::clamp(D * 1000.0, 0.05, 8.0);
            double vt = std::max(0.1, 9.65 - 10.3 * std::exp(-0.6 * Dmm));
            double Re = D * vt / nu;
            double fv = 0.78 + 0.308 * std::cbrt(Sc) * std::sqrt(std::max(Re, 0.0));
            sum += lagW_[ii] * lagX_[ii] * fv;
        }
        return (2.0*kPi*rainN0*Dv*dq*scale*scale)*sum;
    };
    // Monodisperse snow sublimation/deposition rate dq_s/dt [1/s] * q_s
    // (r_s = 0.5 mm, rho_i = 917 kg/m^3, v_t = 1.2 m/s).
    auto snowRate = [&](double rho, double T, double p, double qsNow, double qvNow) -> double {
        if (qsNow < 1e-12) return 0.0;
        double Dv = 2.26e-5 * std::pow(T / 273.15, 1.81) * (101325.0 / std::max(p, 1000.0));
        double nu = 1.5e-5 * std::pow(T / 293.15, 1.7);
        double r = 5.0e-4;
        double Re = (2.0 * r) * 1.2 / nu;
        double Sc = nu / Dv;
        double fv = 0.78 + 0.308 * std::cbrt(Sc) * std::sqrt(Re);
        double dq = qvNow - satMixingRatio(T, p, true);
        return 3.0 * Dv * dq * fv * rho * qsNow / (IceDensity * r * r);
    };

    for (int k = 0; k < nz_; ++k) {
        const double p = presRef[k];
        const double Pi = exnerFunction(p);
        for (int j = 0; j < ny_; ++j) {
            for (int i = 0; i < nx_; ++i) {
                if (!isFluid(i, j, k)) continue;
                int c = cidx(i, j, k);
                double rho = rho0Cell[c];
                double T = theta[c] * Pi;
                double qv_ = qv[c], qc_ = qc[c], qi_ = qi[c], qr_ = qr[c], qs_ = qs[c];

                // Phase changes stop when the available sensible energy
                // has been spent. A large snow load can survive a warm layer.
                if (T > T0C) {
                    double melt = std::min((T-T0C)*Cpd/Lf0,qi_+qs_);
                    double cloud=std::min(qi_,melt);
                    qi_-=cloud; qc_+=cloud;
                    qs_-=melt-cloud; qr_+=melt-cloud;
                    T-=Lf0*melt/Cpd;
                } else if (ice) {
                    if (T<233.15 && qc_>0) {
                        double freeze=std::min(qc_,(T0C-T)*Cpd/Lf0);
                        qc_-=freeze; qi_+=freeze; T+=Lf0*freeze/Cpd;
                    }
                    if (T<268.15 && qr_>0) {
                        double freeze=std::min(qr_,(T0C-T)*Cpd/Lf0);
                        qr_-=freeze; qs_+=freeze; T+=Lf0*freeze/Cpd;
                    }
                }

                // WarmRain contains no ice or snow reservoirs to receive
                // newly condensed water. Full permits supercooled liquid.
                if (cfg_.microphysics==MicrophysicsScheme::WarmRain || T>=T0C || qc_>1e-12)
                    saturationAdjust(T,qv_,qc_,qv_+qc_,p,false);
                else
                    saturationAdjust(T,qv_,qi_,qv_+qi_,p,true);

                double drops=0;
                if(cfg_.spectrumRain) {
                    drops=activeDrops(qc_,cloudDrops[c],rho,cfg_.cloudNumberM3);
                    double newLiquid=std::max(0.0,qc_-qc[c]);
                    if(newLiquid>0 && drops<cfg_.cloudNumberM3/rho)
                        drops=std::min(cfg_.cloudNumberM3/rho,drops+newLiquid/nucleusMass);
                    cloudDrops[c]=drops;
                }
                if (warm) {
                    if(qc_>0) {
                        const double before=qc_;
                        if (cfg_.spectrumRain) {
                            // Khairoutdinov-Kogan (2000) autoconversion.
                            // Integrate dq/dt=-A q^2.47 with N fixed over
                            // this reaction. q in kg/kg, N in cm^-3.
                            double n=std::clamp(rho*drops*1e-6,1.,1e4);
                            double loss=1350*std::pow(before,1.47)*std::pow(n,-1.79);
                            qc_*=std::pow(1+1.47*dt*loss,-1/1.47);
                        } else {
                            double f=-std::expm1(-std::max(0.,cfg_.autoRate)*dt);
                            qc_-=std::min(before,f*std::max(0.,before-cfg_.autoThreshold));
                        }
                        // Exact Kessler accretion for fixed qc+qr. This
                        // cannot transfer more than the available liquid.
                        double total=before+qr_, seed=qr_+(before-qc_);
                        if(seed>0 && qc_>0) {
                            double b=std::exp(-std::max(0.,cfg_.accretionRate)*total*dt);
                            qc_=std::min(qc_,total*(qc_*b)/(seed+qc_*b));
                        }
                        qr_+=before-qc_;
                        if(cfg_.spectrumRain) cloudDrops[c]=drops*(qc_/before);
                    }
                    // ---- rain evaporation limited by saturation deficit & energy feedback ----
                    if (qr_ > 1e-10) {
                        double qsw = satMixingRatio(T, p, false);
                        if (qv_ < qsw) {
                            double rate = -rainRate(rho, T, p, qr_, qv_); // positive evap
                            double dqs = dSatMixingRatioDT(T, p, false);
                            double dqmax = (qsw - qv_) / (1.0 + (Lv0 / Cpd) * dqs);
                            double dq = std::min({rate * dt, qr_, std::max(0.0, dqmax)});
                            qr_ -= dq; qv_ += dq; T -= Lv0 * dq / Cpd;
                        }
                    }
                }
                if (ice) {
                    // ice -> snow autoconversion
                    double autoi = -std::expm1(-std::max(0.0,cfg_.iceAutoRate)*dt) *
                                    std::max(0.0,qi_-cfg_.iceAutoThreshold);
                    autoi = std::min(autoi, qi_);
                    qi_ -= autoi; qs_ += autoi;
                    // snow sublimation / deposition
                    if (qs_ > 1e-10) {
                        double qsi = satMixingRatio(T, p, true);
                        if (qv_ < qsi) {
                            double rate = -snowRate(rho, T, p, qs_, qv_);
                            double dqs = dSatMixingRatioDT(T, p, true);
                            double dqmax = (qsi - qv_) / (1.0 + (Ls0 / Cpd) * dqs);
                            double dq = std::min({rate * dt, qs_, std::max(0.0, dqmax)});
                            qs_ -= dq; qv_ += dq; T -= Ls0 * dq / Cpd;
                        }
                    }
                }
                // ---- write back ----
                qv_ = std::max(qv_, 0.0); qc_ = std::max(qc_, 0.0); qi_ = std::max(qi_, 0.0);
                qr_ = std::max(qr_, 0.0); qs_ = std::max(qs_, 0.0);
                qv[c] = qv_; qc[c] = qc_; qi[c] = qi_; qr[c] = qr_; qs[c] = qs_;
                theta[c] = T / Pi;
            }
        }
    }

    if (cfg_.enableSedimentation && warm) stepSedimentation(dt);
}

void WeatherModel3D::stepSedimentation(double dt) {
    if (!(dt>0) || !std::isfinite(dt)) return;
    const bool ice = cfg_.microphysics==MicrophysicsScheme::Full;
    const bool cloud = cfg_.spectrumRain;
    // Work on each column independently. New precipitation in a formerly
    // clear level must get a fall speed on the next subcycle. Use the
    // analytic upper bound, then limit transfers to the donor inventory
    // even for requested intervals far beyond the 200-substep safety cap.
    for (int j=0;j<ny_;++j) for(int i=0;i<nx_;++i) {
        const int col=colidx(i,j), kb=kbot[col];
        double vmax=0;
        for(int k=kb;k<nz_;++k) {
            const int c=cidx(i,j,k);
            if(qr[c]>0) vmax=9.65;
            if(ice && qs[c]>0) vmax=std::max(vmax,1.2);
            if(ice && qi[c]>0) vmax=std::max(vmax,0.2);
            if(cloud && qc[c]>0) {
                vmax=std::max(vmax,0.25);
                cloudDrops[c]=activeDrops(qc[c],cloudDrops[c],rho0Cell[c],cfg_.cloudNumberM3);
            }
        }
        if(vmax==0) continue;
        int steps=int(std::clamp(std::ceil(dt*vmax/(0.8*dz_)),1.,200.));
        double ratio=(dt/steps)/dz_;
        for(int sub=0;sub<steps;++sub) {
            double rainIn=0,snowIn=0,iceIn=0,cloudIn=0,countIn=0;
            for(int k=nz_-1;k>=kb;--k){
                int c=cidx(i,j,k);
                const double rho=rho0Cell[c];
                // incoming and outgoing are per horizontal area.
                auto transfer=[&](double& field,double& incoming,double speed){
                    if(field==0 && incoming==0) return;
                    double sent=field*std::min(1.,speed*ratio);
                    field=(field-sent)+incoming/(rho*dz_);
                    incoming=sent*(rho*dz_);
                };
                transfer(qr[c],rainIn,rainFallSpeedMps(rho,qr[c]));
                if(ice){
                    transfer(qs[c],snowIn,1.2);
                    transfer(qi[c],iceIn,0.2);
                }
                if(cloud && (qc[c]>0 || cloudIn>0)) {
                    // Stokes settling integrated over the two gamma moments.
                    // M5/M3 weights by mass, M2/M0 weights by number.
                    double re=radiusM(qc[c],cloudDrops[c],WaterDensity,cloudShape);
                    double b=re/(cloudShape+2);
                    double coeff=2*std::max(0.,cfg_.gravity)*std::max(0.,WaterDensity-rho)*b*b/(9*1.81e-5);
                    double vMass=std::min(0.25,coeff*(cloudShape+3)*(cloudShape+4));
                    double vNum=std::min(0.25,coeff*cloudShape*(cloudShape+1));
                    transfer(qc[c],cloudIn,vMass);
                    transfer(cloudDrops[c],countIn,vNum);
                }
            }
            surfacePrecip[col]+=rainIn+cloudIn+snowIn+iceIn;
            surfacePrecipIce[col]+=snowIn+iceIn;
        }
    }
}

// ============================================================================
// 15. Surface layer: Monin-Obukhov bulk fluxes & slab skin temperature
// ============================================================================
SurfaceFluxDiagnostic WeatherModel3D::surfaceFluxColumn(int i, int j) const {
    SurfaceFluxDiagnostic d;
    int ii = cfg_.periodicX ? wrapI(i) : i;
    int jj = cfg_.periodicY ? wrapJ(j) : j;
    if (!inDomainX(ii) || !inDomainY(jj)) return d;
    int col = colidx(ii, jj);
    int kb = kbot[col];
    if (kb >= nz_) return d;
    int c = cidx(ii, jj, kb);
    double h = terrain[col];
    double z1 = std::max(zc[kb] - h, 0.5 * dz_);
    double p = presRef[kb];
    double Pi = exnerFunction(p);
    double uc = velocityUAtCell(ii, jj, kb);
    double vc = velocityVAtCell(ii, jj, kb);
    double U = std::sqrt(uc * uc + vc * vc);
    double Ueff = std::max(U, 0.1);
    double Ta = theta[c] * Pi;
    double qva = qv[c];
    double Ts = surfaceT[col];
    double qsatS = satMixingRatio(Ts, p, false);
    double thva = virtualPotentialTemperature(theta[c], qva, qc[c], qi[c], qr[c], qs[c]);
    double thvs = Ts * (1.0 + 0.608 * qsatS) / Pi;
    double z0m = (surfaceType[col] == 1) ? cfg_.z0mOcean : cfg_.z0mLand;
    double z0h = (surfaceType[col] == 1) ? cfg_.z0hOcean : cfg_.z0hLand;
    double z1m = std::max(z1, 2.0 * z0m);
    double z1h = std::max(z1, 2.0 * z0h);
    double lnm = std::log(z1m / z0m);
    double lnh = std::log(z1h / z0h);
    double Ri = cfg_.gravity * z1 * (thva - thvs) / (std::max(thva, 1.0) * Ueff * Ueff);
    Ri = std::clamp(Ri, -5.0, 2.0);

    auto psi = [](double zeta, double& psim, double& psih) {
        if (zeta < 0.0) {
            double x = std::pow(1.0 - 16.0 * std::max(zeta, -10.0), 0.25);
            psim = 2.0 * std::log((1.0 + x) / 2.0) + std::log((1.0 + x * x) / 2.0)
                   - 2.0 * std::atan(x) + 0.5 * kPi;
            psih = 2.0 * std::log((1.0 + x * x) / 2.0);
        } else {
            double zz = std::min(zeta, 2.0);
            psim = -5.0 * zz; // Businger-Dyer stable
            psih = -5.0 * zz;
        }
    };
    double zeta = 0.0;
    if (std::fabs(Ri) > 1e-9) zeta = std::clamp(Ri * lnm * lnm / std::max(lnh, 0.1), -5.0, 2.0);
    for (int it = 0; it < 40; ++it) {
        double psim, psih;
        psi(zeta, psim, psih);
        double Lm = std::max(lnm - psim, 0.1);
        double Lh = std::max(lnh - psih, 0.1);
        double f = zeta * Lh / (Lm * Lm) - Ri;
        if (std::fabs(f) < 1e-9) break;
        double eps = 1e-5;
        double z2 = std::min(zeta + eps, 2.0);
        if (z2 == zeta) z2 = zeta - eps;
        double psim2, psih2;
        psi(z2, psim2, psih2);
        double Lm2 = std::max(lnm - psim2, 0.1);
        double Lh2 = std::max(lnh - psih2, 0.1);
        double f2 = z2 * Lh2 / (Lm2 * Lm2) - Ri;
        double df = (f2 - f) / (z2 - zeta);
        if (std::fabs(df) < 1e-12) break;
        double dz = f / df;
        dz = std::clamp(dz, -0.5, 0.5);
        zeta = std::clamp(zeta - dz, -5.0, 2.0);
    }
    double psim, psih;
    psi(zeta, psim, psih);
    double Lm = std::max(lnm - psim, 0.1);
    double Lh = std::max(lnh - psih, 0.1);
    double Cd = VonKarman * VonKarman / (Lm * Lm);
    double Ch = VonKarman * VonKarman / (Lm * Lh);
    double rho = rho0Cell[c];
    double ustar = std::sqrt(Cd) * Ueff;
    d.dragCd = Cd; d.heatCh = Ch; d.moistCe = Ch;
    d.moninObukhovZeta = zeta;
    d.frictionVelocity = ustar;
    d.windSpeed = U; d.heightM = z1;
    d.tauX = rho * Cd * Ueff * uc;
    d.tauY = rho * Cd * Ueff * vc;
    d.sensibleHeatWm2 = rho * Cpd * Ch * Ueff * (Ts - Ta);
    d.evaporationKgM2S = rho * Ch * Ueff * (qsatS - qva);
    d.latentHeatWm2 = Lv0 * d.evaporationKgM2S;
    return d;
}

void WeatherModel3D::applySurfaceFluxes(double dt) {
    if (!(dt>0) || !std::isfinite(dt)) return;
    // Finite-volume surface coupling.  The surface fluxes are sources for the
    // lowest fluid cell layer of thickness dz_ (not the Monin-Obukhov reference
    // height z1 = zc[kb] - terrain, which is only the similarity-level height).
    // First pass: diagnostics, scalar sources, slab temperature and per-column
    // momentum-drag acceleration for the cell layer.
    std::vector<double> axCell(cfg_.cols(), 0.0), ayCell(cfg_.cols(), 0.0);
    for (int j = 0; j < ny_; ++j) {
        for (int i = 0; i < nx_; ++i) {
            int ii = cfg_.periodicX ? wrapI(i) : i;
            int jj = cfg_.periodicY ? wrapJ(j) : j;
            int col = colidx(ii, jj);
            int kb = kbot[col];
            if (kb >= nz_) continue;
            int c = cidx(ii, jj, kb);
            SurfaceFluxDiagnostic d = surfaceFluxColumn(ii, jj);
            double rho = rho0Cell[c];
            double Ueff = std::max(d.windSpeed, 0.1);
            double Pi = exnerFunction(presRef[kb]);

            // Effective moisture flux: limit downward (condensation/deposition)
            // flux to the vapour available in the layer so qv stays non-negative
            // and the applied latent flux equals the actual mass transfer.
            double eMass = d.evaporationKgM2S;
            if (eMass < 0.0) {
                double maxOut = qv[c] * rho * dz_ / dt;
                eMass = std::max(eMass, -maxOut);
            }
            double shf = d.sensibleHeatWm2;
            double lhf = Lv0 * eMass;
            sensHeatCol[col] = shf;
            latHeatCol[col] = lhf;

            // Layer drag acceleration [m/s^2] (stress / (rho dz)).
            double uc = velocityUAtCell(ii, jj, kb);
            double vc = velocityVAtCell(ii, jj, kb);
            axCell[col] = -d.dragCd * Ueff * uc / dz_;
            ayCell[col] = -d.dragCd * Ueff * vc / dz_;
            if (cfg_.turbulence == TurbulenceScheme::Deardorff) {
                double ust = d.frictionVelocity;
                tke[c] += dt * (ust * ust * ust) / dz_;
            }

            // Sensible heat and evaporation into the cell layer (thickness dz_).
            double dT = shf / (rho * Cpd * dz_) * dt;
            theta[c] += dT / Pi;
            double dqv = eMass / (rho * dz_) * dt;
            double Tcell = theta[c] * Pi;
            double qvNew = std::max(0.0, qv[c] + dqv);
            double qsatNow = satMixingRatio(Tcell, presRef[kb], false);
            if (qvNew > qsatNow) {
                // Condense excess vapour via saturationAdjust conserving total
                // water (qv+qc) and moist enthalpy cp*T + Lv0*qv (no silent clip).
                double qvAdj = qvNew, qcAdj = qc[c];
                saturationAdjust(Tcell, qvAdj, qcAdj, qvNew + qc[c], presRef[kb], false);
                qv[c] = qvAdj;
                qc[c] = qcAdj;
                theta[c] = Tcell / Pi;
            } else {
                qv[c] = qvNew;
            }

            // prognostic slab skin temperature: C dTs/dt = SW + LW - SHF - LHF
            if (cfg_.prognosticSkinTemp) {
                double sw = surfaceSWAbs[col];
                double lwnet = surfaceLWNet[col];
                double dTs = dt * (sw + lwnet - shf - lhf) / std::max(cfg_.skinHeatCapacity, 1.0);
                surfaceT[col] = std::max(100.0, surfaceT[col] + dTs);
            }
        }
    }

    // Second pass: distribute the layer drag to the bounding staggered faces by
    // averaging the two adjacent columns.  Every shared face is updated exactly
    // once (periodic shared faces included), so total face momentum changes by
    // sum_cells a_i and uniform flow obeys du = -Cd*Ueff*u*dt/dz exactly,
    // independent of nx/ny.
    int iuBegin = cfg_.periodicX ? 0 : 1;
    for (int k = 0; k < nz_; ++k) {
        for (int j = 0; j < ny_; ++j) {
            int jj = cfg_.periodicY ? wrapJ(j) : j;
            for (int iu = iuBegin; iu < nx_; ++iu) {
                if (!uFaceFluid(iu, jj, k)) continue;
                int right = cfg_.periodicX ? ((iu % nx_) + nx_) % nx_ : iu;
                int left = cfg_.periodicX ? (right - 1 + nx_) % nx_ : iu - 1;
                int colL = colidx(left, jj), colR = colidx(right, jj);
                double aL = (k == kbot[colL]) ? axCell[colL] : 0.0;
                double aR = (k == kbot[colR]) ? axCell[colR] : 0.0;
                u[uidx(right, jj, k)] += 0.5 * (aL + aR) * dt;
            }
        }
    }
    int jvBegin = cfg_.periodicY ? 0 : 1;
    for (int k = 0; k < nz_; ++k) {
        for (int jv = jvBegin; jv < ny_; ++jv) {
            for (int i = 0; i < nx_; ++i) {
                if (!vFaceFluid(i, jv, k)) continue;
                int ii = cfg_.periodicX ? wrapI(i) : i;
                int north = cfg_.periodicY ? ((jv % ny_) + ny_) % ny_ : jv;
                int south = cfg_.periodicY ? (north - 1 + ny_) % ny_ : jv - 1;
                int colS = colidx(ii, south), colN = colidx(ii, north);
                double aS = (k == kbot[colS]) ? ayCell[colS] : 0.0;
                double aN = (k == kbot[colN]) ? ayCell[colN] : 0.0;
                v[vidx(ii, north, k)] += 0.5 * (aS + aN) * dt;
            }
        }
    }
    enforceMasks();
}

// ============================================================================
// 16. Two-stream radiation (SW 5 bands + LW 3 bands), adding method
// ============================================================================
// Ozone mass mixing ratio profile [kg/kg]: approximate US Standard Atmosphere /
// Fortuin-Franken (1995) climatology, peak ~8 ppmv at 30-33 km, ~300 DU column.
static double ozoneMassMixingRatio(double zMeters) {
    static const double zKm[18]  = {0, 3, 6, 9, 12, 15, 18, 21, 24, 27, 30, 33, 36, 39, 42, 45, 48, 51};
    static const double ppmv[18] = {0.02, 0.02, 0.04, 0.06, 0.10, 0.20, 0.50, 1.20, 2.80,
                                    5.00, 7.50, 8.50, 6.00, 3.50, 2.00, 1.20, 0.80, 0.60};
    double zk = zMeters * 1e-3;
    if (zk <= zKm[0]) return ppmv[0] * 1e-6;
    if (zk >= zKm[17]) return ppmv[17] * 1e-6;
    int i = 0;
    while (i < 16 && zk > zKm[i + 1]) ++i;
    double t = (zk - zKm[i]) / (zKm[i + 1] - zKm[i]);
    return (ppmv[i] + t * (ppmv[i + 1] - ppmv[i])) * 1e-6;
}

struct LayerRT { double R, T; };
// Hemispheric two-stream layer reflectance/transmittance for diffuse incidence.
// Uses backscatter fraction b=(1-g)/2; gamma1 = 1 - w(1-b), gamma2 = w b,
// k^2 = gamma1^2 - gamma2^2 = (1-w)(1-w g). Stable exponential form.
static LayerRT twoStreamLayerScaled(double tau, double omega, double g) {
    LayerRT o{0.0, 1.0};
    if (tau <= 1e-14) return o;
    double w = std::clamp(omega, 0.0, 1.0 - 1e-9);
    double b = 0.5 * (1.0 - g);
    double g1 = 1.0 - w * (1.0 - b);
    double g2 = w * b;
    double k2 = std::max(g1 * g1 - g2 * g2, 0.0);
    double k = std::sqrt(k2);
    double x = k * tau;
    if (x < 1e-8) {
        // conservative / thin limit (gamma1 ~ gamma2 at w=1)
        double den = 1.0 + g1 * tau;
        o.R = g2 * tau / den;
        o.T = 1.0 / den;
    } else {
        double e2 = std::exp(-2.0 * x);
        double emx = std::exp(-x);
        double oneMinus = -std::expm1(-2.0 * x);
        double denom = k * (1.0 + e2) + g1 * oneMinus;
        o.R = g2 * oneMinus / denom;
        o.T = 2.0 * k * emx / denom;
    }
    o.R = std::clamp(o.R, 0.0, 1.0);
    o.T = std::clamp(o.T, 0.0, 1.0);
    if (o.R + o.T > 1.0) { double s = o.R + o.T; o.R /= s; o.T /= s; }
    return o;
}
struct ScaledRT { double tau, omega, g; };
static ScaledRT deltaScale(double tau, double omega, double g) {
    double f = g * g;
    double den = std::max(1.0 - omega * f, 1e-9);
    ScaledRT s;
    s.tau = (1.0 - omega * f) * tau;
    s.omega = (1.0 - f) * omega / den;
    s.g = (g - f) / std::max(1.0 - f, 1e-9);
    return s;
}

// Direct-beam sources must also pass through the cloud. Place the
// scattering source at the centre of an optically thin sublayer. Sum all
// diffuse reflections between its two halves, then double the sublayer
// thickness, attenuating the incident beam on the second copy each time.
struct SolarLayer { double R,T,up,down,direct; };
static SolarLayer solarLayer(ScaledRT s,double mu) {
    int halves=0;
    while(s.tau>0.02*mu && halves<32) { s.tau*=0.5; ++halves; }
    auto half=twoStreamLayerScaled(0.5*s.tau,s.omega,s.g);
    double d=std::exp(-s.tau/mu);
    double scatter=s.omega*(-std::expm1(-s.tau/mu));
    double back=scatter*0.5*(1-s.g), front=scatter-back;
    double t=half.T/std::max(1.e-14,1-half.R*half.R);
    double T=t*half.T, R=half.R*(1+T);
    double up=t*(back+half.R*front);
    double down=t*(front+half.R*back);
    for(int i=0;i<halves;++i) {
        t=T/std::max(1.e-14,1-R*R);
        const double su=up+t*(R*down+up*d);
        const double sd=down*d+t*(down+R*up*d);
        T*=t;
        R*=1+T;
        up=su;
        down=sd;
        d*=d;
    }
    return {R,T,up,down,d};
}

// Gauss-Legendre nodes/weights for Planck band integration (n=16)
static void gaussLegendre16(double x[16], double w[16]) {
    const int n = 16;
    for (int i = 0; i < n; ++i) {
        double z = std::cos(kPi * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int it = 0; it < 60; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2; p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z;
            z = z1 - p1 / pp;
            if (std::fabs(z - z1) < 1e-15) break;
        }
        x[i] = -z; // ascending order
        w[i] = 2.0 / ((1.0 - z * z) * pp * pp);
    }
}
static double planckCumulative(double x) {
    // fraction of blackbody flux with dimensionless variable t = C2/(lambda T) < x:
    // F(x) = (15/pi^4) int_0^x t^3/(e^t - 1) dt
    if (x <= 1e-8) return (15.0 / std::pow(kPi, 4)) * (x * x * x * x / 3.0);
    if (x > 60.0) return 1.0;
    // The nodes depend only on the quadrature order.
    struct Quadrature {
        double x[16],w[16];
        Quadrature(){gaussLegendre16(x,w);}
    };
    static const Quadrature q;
    double half = 0.5 * x, mid = half;
    double sum = 0.0;
    for (int i = 0; i < 16; ++i) {
        double t = mid + half * q.x[i];
        double et = std::exp(t);
        double f = (et > 1.0 + 1e-12) ? (t * t * t / (et - 1.0)) : (t * t);
        sum += q.w[i] * f;
    }
    sum *= half;
    return std::clamp((15.0 / std::pow(kPi, 4)) * sum, 0.0, 1.0);
}
void WeatherModel3D::planckBandFractions(double T, double frac[3]) const {
    // LW bands: 0: 0-8 um, 1: 8-12 um (window), 2: 12 um - infinity
    const double C2 = 14387.77; // hc/k [um K]
    double x8 = C2 / (8.0 * std::max(T, 50.0));
    double x12 = C2 / (12.0 * std::max(T, 50.0));
    double F8 = planckCumulative(x8);
    double F12 = planckCumulative(x12);
    frac[0] = std::max(0.0, 1.0 - F8);
    frac[1] = std::max(0.0, F8 - F12);
    frac[2] = std::max(0.0, F12);
}

// Shortwave spectral bands: fraction of TSI, band-mean mass absorption
// coefficients [m^2/kg] and Rayleigh optical depth at 550 nm (scaled by
// (lambda_eff/0.55 um)^-4.08). Fractions from the ASTM E490 solar spectrum.
struct SwBandDef { double frac, kO3, kH2O, kCO2, tauRay; };
static const SwBandDef kSwBands[5] = {
    {0.016, 120.0, 0.0,   0.0,   1.18},   // UV 0.20-0.32 um (O3 Hartley)
    {0.448, 0.30,  0.0,   0.0,   0.10},   // visible 0.32-0.75 um
    {0.286, 0.0,   0.005, 0.0,   0.0086}, // NIR 0.75-1.4 um
    {0.150, 0.0,   0.060, 0.002, 0.0008}, // NIR 1.4-2.5 um
    {0.100, 0.0,   0.200, 0.010, 0.0001}, // NIR 2.5-4.0 um
};
// Longwave spectral bands: wavelength range [um] and band-mean absorption
// coefficients [m^2/kg] for H2O, CO2 and O3.
struct LwBandDef { double lam1, lam2, kH2O, kCO2, kO3; };
static const LwBandDef kLwBands[3] = {
    {0.0,  8.0,  0.60, 0.0,  0.0}, // <8 um: strong H2O vibrational-rotational
    {8.0,  12.0, 0.020,0.0,  8.0}, // 8-12 um window, weak H2O + O3 9.6 um
    {12.0, 1e6,  1.10, 0.12, 0.0}, // >12 um: H2O rotational + CO2 15 um
};

WeatherModel3D::LayerOptics WeatherModel3D::layerOptics(int c) const {
    LayerOptics o{};
    const double rho=rho0Cell[c];
    if(qc[c]>0) {
        const double count=activeDrops(qc[c],cfg_.spectrumRain?cloudDrops[c]:0,
                                       rho,cfg_.cloudNumberM3);
        const double re=radiusM(qc[c],count,WaterDensity,cloudShape);
        o.liquid=depthOf(rho*qc[c]*dz_,WaterDensity,re);
    }
    if(qi[c]>0) {
        const double re=radiusM(rho*qi[c],cfg_.iceNumberM3,IceDensity,iceShape);
        o.ice=depthOf(rho*qi[c]*dz_,IceDensity,std::max(2e-6,re));
    }
    if(qr[c]>0) {
        // M3(D)/(2 M2(D)) of the same Marshall-Palmer diameter distribution
        // used for evaporation and terminal speed.
        o.rain=depthOf(rho*qr[c]*dz_,WaterDensity,1.5*inverseRainSlope(rho*qr[c]));
    }
    if(qs[c]>0) o.snow=depthOf(rho*qs[c]*dz_,IceDensity,5e-4);
    return o;
}

CloudOptics WeatherModel3D::summarizeOptics(int first,int end) const {
    CloudOptics result{};
    if(end<=first) return result;
    double liquid=0, ice=0, rain=0, snow=0;
    for(int col=first;col<end;++col) {
        int lower=nz_, upper=-1;
        for(int k=kbot[col];k<nz_;++k) {
            const int c=k*(nx_*ny_)+col;
            const double mass=rho0Cell[c]*dz_;
            result.liquidPathKgM2+=qc[c]*mass;
            result.icePathKgM2+=qi[c]*mass;
            result.rainPathKgM2+=qr[c]*mass;
            result.snowPathKgM2+=qs[c]*mass;
            auto o=layerOptics(c);
            liquid+=o.liquid;
            ice+=o.ice;
            rain+=o.rain;
            snow+=o.snow;
            if(o.liquid+o.ice>=0.01) {
                lower=std::min(lower,k);
                upper=k;
            }
        }
        if(upper>=lower) {
            result.cloudBaseM+=std::max(terrain[col],zf[lower]);
            result.cloudTopM+=zf[upper+1];
            result.cloudFraction+=1;
        }
    }
    if(result.cloudFraction>0){
        result.cloudBaseM/=result.cloudFraction;
        result.cloudTopM/=result.cloudFraction;
    }
    result.liquidRadiusM=radiusOf(result.liquidPathKgM2,WaterDensity,liquid);
    result.iceRadiusM=radiusOf(result.icePathKgM2,IceDensity,ice);
    result.rainRadiusM=radiusOf(result.rainPathKgM2,WaterDensity,rain);
    const double inv=1.0/(end-first);
    result.cloudFraction*=inv;
    result.opticalDepth=(liquid+ice)*inv;
    result.precipOpticalDepth=(rain+snow)*inv;
    result.liquidPathKgM2*=inv;
    result.icePathKgM2*=inv;
    result.rainPathKgM2*=inv;
    result.snowPathKgM2*=inv;
    return result;
}

CloudOptics WeatherModel3D::cloudOptics(int i,int j) const {
    if(!inDomainX(i) || !inDomainY(j)) return {};
    i=(i%nx_+nx_)%nx_;
    j=(j%ny_+ny_)%ny_;
    int col=colidx(i,j);
    return summarizeOptics(col,col+1);
}

CloudOptics WeatherModel3D::meanCloudOptics() const {
    return summarizeOptics(0,nx_*ny_);
}

double WeatherModel3D::cloudOpticalDepthSW(int i, int j, int band) const {
    return cloudOptics(i,j).opticalDepth*swCloudScale[std::clamp(band,0,4)];
}

void WeatherModel3D::swTwoStreamColumn(int i, int j, std::span<const LayerOptics> optical) {
    int ii = wrapI(i), jj = wrapJ(j);
    int col = colidx(ii, jj);
    int kb = kbot[col];
    if (kb >= nz_) return;
    double mu0 = std::clamp(cfg_.cosSolarZenith, 0.0, 1.0);
    if (mu0 <= 1e-4 || cfg_.solarConstant <= 0.0) {
        swUpToaCol[col] = 0.0; swDownSurfCol[col] = 0.0; surfaceSWAbs[col] = 0.0;
        return;
    }
    const double qco2 = cfg_.co2ppm * 1e-6 * (44.01 / 28.97);
    const double As = std::clamp(surfaceAlbedo[col], 0.0, 1.0);
    const double pSurf = std::max(cfg_.ref.surfacePressure, 1.0e4);
    double totalUpToa = 0.0, totalDownSurf = 0.0, surfAbs = 0.0;

    std::vector<double> A(nz_ + 1), B(nz_ + 1), alpha(nz_ + 1), beta(nz_ + 1);
    std::vector<double> Rk(nz_ + 1), Tk(nz_ + 1), Su(nz_ + 1), Sd(nz_ + 1);
    std::vector<double> FdTop(nz_ + 1), FdBot(nz_ + 1);
    std::vector<double> Uarr(nz_ + 1), Darr(nz_ + 1);

    for (int b = 0; b < 5; ++b) {
        const SwBandDef& bd = kSwBands[b];
        double incoming = cfg_.solarConstant * bd.frac * mu0;
        double Fd = incoming;
        for (int k = nz_ - 1; k >= kb; --k) {
            int c = cidx(ii, jj, k);
            double rho = rho0Cell[c];
            double qo3 = ozoneMassMixingRatio(zc[k]);
            double tauAbsGas = (bd.kO3 * qo3 + bd.kH2O * qv[c] + bd.kCO2 * qco2) * rho * dz_;
            double tauRay = bd.tauRay * rho * cfg_.gravity * dz_ / pSurf;
            double tauClL=(optical[k].liquid+optical[k].rain)*swCloudScale[b];
            double tauClI=(optical[k].ice+optical[k].snow)*swCloudScale[b];
            double tauCl = tauClL + tauClI;
            double wCl = (tauClL * 0.999 + tauClI * 0.995) / std::max(tauCl, 1e-30);
            double gCl = (tauClL * 0.85 + tauClI * 0.80) / std::max(tauCl, 1e-30);
            double tauExt = tauAbsGas + tauRay + tauCl;
            double tauSca = tauRay + wCl * tauCl;
            double omega = (tauExt > 1e-30) ? std::clamp(tauSca / tauExt, 0.0, 0.999999) : 0.0;
            double gEff = (tauSca > 1e-30) ? (gCl * wCl * tauCl) / tauSca : 0.0;
            ScaledRT sc = deltaScale(tauExt, omega, gEff);
            SolarLayer rt=solarLayer(sc,mu0);
            Rk[k]=rt.R; Tk[k]=rt.T;
            Su[k]=rt.up*Fd; Sd[k]=rt.down*Fd;
            FdTop[k+1]=Fd;
            Fd*=rt.direct;
            FdBot[k]=Fd;
        }
        // bottom BC at interface kb (surface reflection)
        A[kb] = As;
        B[kb] = As * FdBot[kb];
        for (int k = kb; k < nz_; ++k) {
            double denom = 1.0 - Rk[k] * A[k];
            if (denom < 1e-12) denom = 1e-12;
            alpha[k] = Tk[k] / denom;
            beta[k] = (Rk[k] * B[k] + Sd[k]) / denom;
            A[k + 1] = (Rk[k] * (1.0 - Rk[k] * A[k]) + Tk[k] * Tk[k] * A[k]) / denom;
            B[k + 1] = Tk[k] * (B[k] + A[k] * Sd[k]) / denom + Su[k];
        }
        Darr[nz_] = 0.0;
        Uarr[nz_] = B[nz_];
        for (int k = nz_ - 1; k >= kb; --k) {
            Darr[k] = alpha[k] * Darr[k + 1] + beta[k];
            Uarr[k] = A[k] * Darr[k] + B[k];
        }
        totalUpToa += Uarr[nz_];
        totalDownSurf += Darr[kb] + FdBot[kb];
        surfAbs += (1.0 - As) * (Darr[kb] + FdBot[kb]);
        for (int k = kb; k < nz_; ++k) {
            int c = cidx(ii, jj, k);
            double Fup_top = Uarr[k + 1] - Darr[k + 1] - FdTop[k + 1];
            double Fup_bot = Uarr[k] - Darr[k] - FdBot[k];
            double absorbed = Fup_bot - Fup_top;
            double rho = rho0Cell[c];
            swHeating[c] += absorbed / (rho * Cpd * dz_);
        }
    }
    swUpToaCol[col] = totalUpToa;
    swDownSurfCol[col] = totalDownSurf;
    surfaceSWAbs[col] = surfAbs;
}

void WeatherModel3D::lwTwoStreamColumn(int i, int j, std::span<const LayerOptics> optical) {
    int ii = wrapI(i), jj = wrapJ(j);
    int col = colidx(ii, jj);
    int kb = kbot[col];
    if (kb >= nz_) return;
    const double qco2 = cfg_.co2ppm * 1e-6 * (44.01 / 28.97);
    const double epsSurf = 0.97; // broadband surface longwave emissivity
    double olr = 0.0, lwDownSurf = 0.0, lwUpSurf = 0.0;

    std::vector<double> A(nz_ + 1), B(nz_ + 1), alpha(nz_ + 1), beta(nz_ + 1);
    std::vector<double> Tk(nz_ + 1), Su(nz_ + 1), Sd(nz_ + 1);
    std::vector<double> Uarr(nz_ + 1), Darr(nz_ + 1);

    // Reuse each Planck integration across the three bands.
    struct Emission { double band[3]; };
    std::vector<Emission> emission(nz_+1);
    for(int k=kb;k<=nz_;++k) {
        double T=k==nz_ ? surfaceT[col] : tempAt(ii,jj,k);
        planckBandFractions(T,emission[k].band);
        for(double& band:emission[k].band) band*=StefanBoltzmann*T*T*T*T;
    }
    for (int b = 0; b < 3; ++b) {
        const LwBandDef& bd = kLwBands[b];
        for (int k = kb; k < nz_; ++k) {
            int c = cidx(ii, jj, k);
            double rho = rho0Cell[c];
            double Bband=emission[k].band[b];
            double qo3 = ozoneMassMixingRatio(zc[k]);
            // Opaque geometric absorption cross section in the thermal
            // bands is half the extinction area including diffraction.
            const auto& o=optical[k];
            double tauCl=0.5*(o.liquid+o.ice+o.rain+o.snow);
            double tauGas = (bd.kH2O * qv[c] + bd.kCO2 * qco2 + bd.kO3 * qo3) * rho * dz_;
            double tau = std::max(tauGas + tauCl, 0.0);
            double Tr = std::exp(-tau);
            Tk[k] = Tr;
            double em = (1.0 - Tr) * Bband;
            Su[k] = em; Sd[k] = em;
        }
        // surface BC: epsilon*B(Ts) + (1-epsilon)*D at interface kb
        double Bsurf=emission[nz_].band[b];
        A[kb] = 1.0 - epsSurf;
        B[kb] = epsSurf * Bsurf;
        for (int k = kb; k < nz_; ++k) {
            double denom = 1.0; // R = 0 for absorption-only LW layers
            alpha[k] = Tk[k] / denom;
            beta[k] = Sd[k];
            A[k + 1] = Tk[k] * Tk[k] * A[k];
            B[k + 1] = Tk[k] * (B[k] + A[k] * Sd[k]) + Su[k];
        }
        Darr[nz_] = 0.0;
        Uarr[nz_] = B[nz_];
        for (int k = nz_ - 1; k >= kb; --k) {
            Darr[k] = alpha[k] * Darr[k + 1] + beta[k];
            Uarr[k] = A[k] * Darr[k] + B[k];
        }
        olr += Uarr[nz_];
        lwDownSurf += Darr[kb];
        lwUpSurf += Uarr[kb];
        for (int k = kb; k < nz_; ++k) {
            int c = cidx(ii, jj, k);
            double Fup_top = Uarr[k + 1] - Darr[k + 1];
            double Fup_bot = Uarr[k] - Darr[k];
            double absorbed = Fup_bot - Fup_top; // net energy gained by layer
            double rho = rho0Cell[c];
            lwHeating[c] += absorbed / (rho * Cpd * dz_);
        }
    }
    olrCol[col] = olr;
    lwDownSurfCol[col] = lwDownSurf;
    surfaceLWNet[col] = lwDownSurf - lwUpSurf; // net downward longwave at surface
}

void WeatherModel3D::computeRadiation() {
    std::fill(swHeating.begin(), swHeating.end(), 0.0);
    std::fill(lwHeating.begin(), lwHeating.end(), 0.0);
    std::fill(radHeating.begin(), radHeating.end(), 0.0);
    std::fill(surfaceSWAbs.begin(), surfaceSWAbs.end(), 0.0);
    std::fill(surfaceLWNet.begin(), surfaceLWNet.end(), 0.0);
    std::fill(swDownSurfCol.begin(), swDownSurfCol.end(), 0.0);
    std::fill(lwDownSurfCol.begin(), lwDownSurfCol.end(), 0.0);
    std::fill(swUpToaCol.begin(), swUpToaCol.end(), 0.0);
    std::fill(olrCol.begin(), olrCol.end(), 0.0);
    // Compute the costly spectrum moments once per layer for all bands.
    std::vector<LayerOptics> optical(nz_);
    // Reuse only identical columns. Moisture, particle number, geometry
    // and surface changes must invalidate the entire vertical solution.
    auto sameColumn=[&](int a,int b) {
        if(kbot[a]!=kbot[b] || surfaceT[a]!=surfaceT[b] ||
           surfaceAlbedo[a]!=surfaceAlbedo[b]) return false;
        for(int k=kbot[a];k<nz_;++k) {
            int x=k*nx_*ny_+a, y=k*nx_*ny_+b;
            if(theta[x]!=theta[y] || qv[x]!=qv[y] || qc[x]!=qc[y] ||
               qi[x]!=qi[y] || qr[x]!=qr[y] || qs[x]!=qs[y] ||
               rho0Cell[x]!=rho0Cell[y] || (cfg_.spectrumRain && cloudDrops[x]!=cloudDrops[y]))
                return false;
        }
        return true;
    };
    for (int j = 0; j < ny_; ++j) {
        for (int i = 0; i < nx_; ++i) {
            int col=colidx(i,j);
            if(col && sameColumn(col,col-1)){
                for(auto* field:{&surfaceSWAbs,&surfaceLWNet,&swDownSurfCol,&lwDownSurfCol,
                                 &swUpToaCol,&olrCol}) (*field)[col]=(*field)[col-1];
                for(int k=kbot[col];k<nz_;++k) {
                    int c=cidx(i,j,k);
                    swHeating[c]=swHeating[c-1];
                    lwHeating[c]=lwHeating[c-1];
                }
                continue;
            }
            for(int k=kbot[col];k<nz_;++k) optical[k]=layerOptics(cidx(i,j,k));
            swTwoStreamColumn(i,j,optical);
            lwTwoStreamColumn(i,j,optical);
        }
    }
    double sumSwDown = 0.0, sumLwDown = 0.0, sumSwUp = 0.0, sumOlr = 0.0;
    for (int k = 0; k < nz_; ++k) {
        double Pi = exnerFunction(presRef[k]);
        for (int j = 0; j < ny_; ++j) {
            for (int i = 0; i < nx_; ++i) {
                if (!isFluid(i, j, k)) continue;
                int c = cidx(i, j, k);
                radHeating[c] = (swHeating[c] + lwHeating[c]) / Pi;
            }
        }
    }
    for (size_t col = 0; col < (size_t)nx_ * ny_; ++col) {
        sumSwDown += swDownSurfCol[col];
        sumLwDown += lwDownSurfCol[col];
        sumSwUp += swUpToaCol[col];
        sumOlr += olrCol[col];
    }
    double inv = 1.0 / std::max((double)(nx_ * ny_), 1.0);
    radiationIncomingSw = cfg_.solarConstant * std::clamp(cfg_.cosSolarZenith, 0.0, 1.0);
    radiationOutgoingSw = sumSwUp * inv;
    radiationOlr = sumOlr * inv;
    radiationSwDownSurfMean = sumSwDown * inv;
    radiationLwDownSurfMean = sumLwDown * inv;
}

} // namespace tl::phys::w3d
