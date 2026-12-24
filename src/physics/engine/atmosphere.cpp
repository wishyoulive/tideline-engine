#include "physics/engine/atmosphere.h"
#include <algorithm>
#include <cmath>

namespace tl::phys {

static const double RD = 287.05;   // dry air gas constant J/kg/K
static const double RV = 461.5;    // water vapor gas constant
static const double EPS = 0.62198; // Rd/Rv
static const double LV = 2.501e6;  // latent heat vaporization J/kg
static const double CP = 1005.0;

double saturationVaporPressurePa(double tempK) {
    double Tc = tempK - 273.15;
    if(Tc >= 0.0) {
        // Buck equation over liquid water
        return 611.21 * std::exp((18.678 - Tc / 234.5) * (Tc / (257.14 + Tc)));
    }
    // Buck equation over ice
    return 611.15 * std::exp((23.036 - Tc / 333.7) * (Tc / (279.82 + Tc)));
}
double saturationMixingRatio(double tempK, double pressurePa) {
    double es = std::min(saturationVaporPressurePa(tempK), pressurePa * 0.99);
    return EPS * es / std::max(pressurePa - es, 1e-6);
}
double vaporPressureFromMixingRatio(double qv, double pressurePa) {
    double q = std::max(0.0, qv);
    return q * pressurePa / (EPS + q);
}
double relativeHumidity(double tempK, double pressurePa, double qv) {
    return std::clamp(vaporPressureFromMixingRatio(qv, pressurePa) / std::max(saturationVaporPressurePa(tempK), 1e-9), 0.0, 2.0);
}
double dewPointK(double tempK, double rh) {
    double e = std::clamp(rh, 1e-6, 1.0) * saturationVaporPressurePa(tempK);
    double lo = 120.0, hi = tempK + 1.0;
    for(int i = 0; i < 80; i++) {
        double mid = 0.5 * (lo + hi);
        if(saturationVaporPressurePa(mid) < e) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}
double dryAdiabaticLapseRateKPerM() { return Constants::g0 / CP; }
double moistAdiabaticLapseRateKPerM(double T, double P, double qv) {
    double qs = saturationMixingRatio(std::max(T, 150.0), std::max(P, 100.0));
    double num = Constants::g0 * (1.0 + LV * qs / (RD * std::max(T, 150.0)));
    double den = CP + (LV * LV * qs * EPS) / (RD * std::max(T, 150.0) * std::max(T, 150.0));
    return std::min(dryAdiabaticLapseRateKPerM(), num / std::max(den, 1.0)) + 0.0 * qv;
}
double hydrostaticScaleHeightM(double tempK) { return RD * std::max(tempK, 1.0) / Constants::g0; }
double pressureAtAltitudeIsothermal(double surfacePressurePa, double tempK, double altitudeM) {
    return surfacePressurePa * std::exp(-std::max(altitudeM, 0.0) / std::max(hydrostaticScaleHeightM(tempK), 1.0));
}
double liftingCondensationLevelM(double surfaceTempK, double surfaceDewPointK) {
    return std::max(0.0, 125.0 * (surfaceTempK - surfaceDewPointK));
}
MoistAirDerived moistAirProperties(double tempK, double pressurePa, double qv, double qc,
                                   double envTempK, double envQv, double envPressurePa, double dThetaVdz) {
    MoistAirDerived m;
    double Tv = tempK * (1.0 + 0.61 * std::max(0.0, qv) - std::max(0.0, qc));
    double TvEnv = envTempK * (1.0 + 0.61 * std::max(0.0, envQv));
    m.virtualTempK = Tv;
    m.densityKgM3 = pressurePa / (RD * std::max(Tv, 1.0));
    m.buoyancyMps2 = Constants::g0 * (Tv - TvEnv) / std::max(TvEnv, 1.0);
    double N2 = Constants::g0 / std::max(TvEnv, 1.0) * dThetaVdz;
    m.bruntVaisalaRadS = std::sqrt(std::max(0.0, N2));
    (void)envPressurePa;
    return m;
}

double saturationAdjust(ColumnState& c, double dt, double pressurePa, double latentHeatJPerKg, double cpJPerKgK) {
    if(dt <= 0.0) return 0.0;
    double total = 0.0;
    double Lv = latentHeatJPerKg;
    double cp = std::max(cpJPerKgK, 1.0);
    for(int it = 0; it < 3; it++) {
        double qs = saturationMixingRatio(c.tempK, pressurePa);
        double excess = c.qv - qs;
        if(excess > 1e-12) {
            // moist adjustment: latent heating reduces condensation; Psycrometric factor
            double denom = 1.0 + Lv * Lv * qs / (cp * RV * std::max(c.tempK, 1.0) * std::max(c.tempK, 1.0));
            double cond = excess / std::max(denom, 1.0);
            cond = std::min(cond, c.qv);
            c.qv -= cond; c.qc += cond;
            c.tempK += Lv / cp * cond;
            total += cond;
        } else if(c.qc > 0.0 && excess < -1e-12) {
            double def = -excess;
            double denom = 1.0 + Lv * Lv * qs / (cp * RV * std::max(c.tempK, 1.0) * std::max(c.tempK, 1.0));
            double evap = std::min(c.qc, def / std::max(denom, 1.0));
            c.qc -= evap; c.qv += evap;
            c.tempK -= Lv / cp * evap;
            total -= evap;
        } else break;
        c.tempK = std::max(c.tempK, 20.0);
    }
    if(std::fabs(total) > 0.0 && dt > 0.0) { /* rate applied once per call; latent energy already in T */ }
    return total;
}

double kesslerAutoconversion(ColumnState& c, double dt, double rhoAir, double autoThreshold,
                             double autoRate, double fallSpeedMps, double layerDepthM) {
    if(dt <= 0.0) return 0.0;
    // Kessler: conversion cloud -> rain once cloud water exceeds threshold
    double conv = 0.0;
    if(c.qc > autoThreshold) conv = std::min(c.qc - autoThreshold, autoRate * (c.qc - autoThreshold) * dt);
    c.qc -= conv; c.qr += conv;
    // rain fallout to surface (column removal, conserved in precipitation accumulator)
    double fallFrac = std::clamp(fallSpeedMps * dt / std::max(layerDepthM, 1.0), 0.0, 1.0);
    double fallout = c.qr * fallFrac;
    c.qr -= fallout;
    c.precipM += fallout * std::max(rhoAir, 1e-6) * std::max(layerDepthM, 1.0);
    return fallout;
}

CloudColumnOptics cloudColumnOptics(double qcKgPerKg, double rhoAir, double cloudThicknessM,
                                    double dropletNumberPerKg, double wavelengthM) {
    CloudColumnOptics o;
    double rho = std::max(rhoAir, 1e-6), H = std::max(cloudThicknessM, 1.0);
    double qc = std::max(0.0, qcKgPerKg);
    o.lwpKgM2 = qc * rho * H;
    double rhoW = 1000.0;
    double ndPerKg = std::max(dropletNumberPerKg, 1.0);
    double nCol = ndPerKg * rho * H; // droplets / m^2
    double volPerDrop = nCol > 1e-6 ? o.lwpKgM2 / (rhoW * nCol) : 4.0 / 3.0 * 3.14159265358979 * std::pow(10e-6, 3.0);
    o.effectiveRadiusM = std::cbrt(std::max(volPerDrop, 1e-24) * 3.0 / (4.0 * 3.14159265358979));
    o.effectiveRadiusM = std::clamp(o.effectiveRadiusM, 1e-6, 2e-4);
    // geometric-optics cloud extinction: tau = 3*LWP/(2*rho_w*reff)
    o.opticalDepth = 3.0 * o.lwpKgM2 / (2.0 * rhoW * o.effectiveRadiusM);
    // Spectral single-scattering medium. Cloud droplets have negligible visible absorption per
    // geometric path (bulk water absorption scaled by liquid volume fraction LWC/rho_w);
    // scattering/extinction dominates, giving conservative bright clouds.
    double lwcKgM3 = qc * rho;
    double liquidVolumeFrac = lwcKgM3 / rhoW;
    o.medium.absorptionM_inv = qc > 0.0 ? waterAbsorptionCoeff(wavelengthM) * liquidVolumeFrac : 0.0;
    o.medium.scatteringM_inv = o.opticalDepth / H;
    o.medium.g = 0.85;
    TwoStreamResult rt = twoStreamSlab(o.medium, H, 0.0);
    o.albedo = rt.reflectance;
    o.transmittance = rt.transmittance;
    return o;
}

void AtmosphereGrid2D::init(int nx_, int nz_, double x0_, double z0_, double cell_, double tempK_,
                            double pressurePa_, double initialQv) {
    nx = std::max(1, nx_); nz = std::max(1, nz_);
    x0 = x0_; z0 = z0_; cell = std::max(1e-6, cell_);
    size_t n = (size_t)nx * (size_t)nz;
    tempK.assign(n, tempK_); pressurePa.assign(n, pressurePa_);
    qv.assign(n, initialQv); qc.assign(n, 0.0); qr.assign(n, 0.0); qi.assign(n, 0.0);
    precipKgM2.assign(n, 0.0);
    simTime = 0.0;
}
void AtmosphereGrid2D::setCloudBox(double cx, double cz, double halfSizeM, double qvAdd, double qcAdd) {
    for(int j = 0; j < nz; j++) for(int i = 0; i < nx; i++) {
        double x = x0 + ((double)i + 0.5) * cell, z = z0 + ((double)j + 0.5) * cell;
        if(std::fabs(x - cx) <= halfSizeM && std::fabs(z - cz) <= halfSizeM) {
            size_t k = (size_t)j * nx + i;
            qv[k] = std::max(0.0, qv[k] + qvAdd);
            qc[k] = std::max(0.0, qc[k] + qcAdd);
        }
    }
}
double AtmosphereGrid2D::columnWaterKgPerM2() const {
    double tot = 0.0;
    for(size_t k = 0; k < qv.size(); k++) {
        double rho = pressurePa[k] / (RD * std::max(tempK[k], 1.0));
        tot += (qv[k] + qc[k] + qr[k] + qi[k]) * rho * layerThicknessM;
    }
    return tot;
}
double AtmosphereGrid2D::totalWaterKgPerM2() const {
    double p = 0.0; for(double v : precipKgM2) p += v;
    return columnWaterKgPerM2() + p;
}
static void advectAtmo(std::vector<double>& f, int nx, int nz, double cell, double wx, double wz, double dt) {
    std::vector<double> out = f;
    std::vector<double> fx((size_t)std::max(0, nx - 1) * nz, 0.0), fz((size_t)std::max(0, nz - 1) * nx, 0.0);
    for(int j = 0; j < nz; j++) for(int i = 0; i < nx - 1; i++) {
        size_t a = (size_t)j * nx + i, b = a + 1;
        fx[(size_t)j * (nx - 1) + i] = wx * (wx >= 0.0 ? f[a] : f[b]);
    }
    for(int j = 0; j < nz - 1; j++) for(int i = 0; i < nx; i++) {
        size_t a = (size_t)j * nx + i, b = a + (size_t)nx;
        fz[(size_t)j * nx + i] = wz * (wz >= 0.0 ? f[a] : f[b]);
    }
    double inv = 1.0 / cell;
    for(int j = 0; j < nz; j++) for(int i = 0; i < nx; i++) {
        size_t k = (size_t)j * nx + i;
        double div = 0.0;
        if(i > 0) div -= fx[(size_t)j * (nx - 1) + (i - 1)];
        if(i < nx - 1) div += fx[(size_t)j * (nx - 1) + i];
        if(j > 0) div -= fz[(size_t)(j - 1) * nx + i];
        if(j < nz - 1) div += fz[(size_t)j * nx + i];
        out[k] = std::max(0.0, f[k] - dt * inv * div);
    }
    f.swap(out);
}
void AtmosphereGrid2D::step(double dt, const double windVel[3], bool enableAdvection) {
    if(dt <= 0.0 || nx <= 0 || nz <= 0) return;
    if(enableAdvection && windVel && (std::fabs(windVel[0]) > 1e-9 || std::fabs(windVel[2]) > 1e-9)) {
        advectAtmo(qv, nx, nz, cell, windVel[0], windVel[2], dt);
        advectAtmo(qc, nx, nz, cell, windVel[0], windVel[2], dt);
        advectAtmo(qr, nx, nz, cell, windVel[0], windVel[2], dt);
        advectAtmo(qi, nx, nz, cell, windVel[0], windVel[2], dt);
    }
    for(size_t k = 0; k < qv.size(); k++) {
        size_t i = k % (size_t)nx, j = k / (size_t)nx;
        (void)i; (void)j;
        ColumnState c;
        c.tempK = tempK[k]; c.pressurePa = pressurePa[k];
        c.qv = qv[k]; c.qc = qc[k]; c.qr = qr[k]; c.qi = qi[k]; c.precipM = precipKgM2[k];
        double rho = pressurePa[k] / (RD * std::max(tempK[k], 1.0));
        saturationAdjust(c, dt, pressurePa[k], latentVaporJPerKg, cpJPerKgK);
        kesslerAutoconversion(c, dt, rho, autoThreshold, autoRate, rainFallSpeedMps, layerThicknessM);
        tempK[k] = c.tempK; qv[k] = c.qv; qc[k] = c.qc; qr[k] = c.qr; qi[k] = c.qi; precipKgM2[k] = c.precipM;
    }
    simTime += dt;
}

} // namespace tl::phys
