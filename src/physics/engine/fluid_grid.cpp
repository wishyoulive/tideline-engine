#include "physics/engine/fluid_grid.h"
#include <algorithm>
#include <cmath>

namespace tl::phys {

double FluidGrid2D::volume() const {
    double v = 0.0;
    for(double d : h) v += std::max(0.0, d) * area();
    return v;
}

static inline double bilinear(const std::vector<double>& a, int nx, int ny, double x0, double z0, double cell, double x, double z, bool clamp01) {
    if(a.empty() || nx <= 0 || ny <= 0) return 0.0;
    double fx = (x - x0) / cell - 0.5, fz = (z - z0) / cell - 0.5;
    fx = std::clamp(fx, 0.0, (double)(nx - 1));
    fz = std::clamp(fz, 0.0, (double)(ny - 1));
    int ix = (int)std::floor(fx), iz = (int)std::floor(fz);
    int ix1 = std::min(ix + 1, nx - 1), iz1 = std::min(iz + 1, ny - 1);
    double tx = fx - ix, tz = fz - iz;
    auto at = [&](int i, int j){ double v = a[(size_t)j * (size_t)nx + (size_t)i]; return clamp01 ? std::clamp(v, 0.0, 1.0) : v; };
    return (at(ix,iz)*(1-tx) + at(ix1,iz)*tx)*(1-tz) + (at(ix,iz1)*(1-tx) + at(ix1,iz1)*tx)*tz;
}
double FluidGrid2D::sampleH(double x, double z) const { return bilinear(h, nx, ny, x0, z0, cell, x, z, false); }
double FluidGrid2D::sampleBed(double x, double z) const { return bilinear(bed, nx, ny, x0, z0, cell, x, z, false); }
double FluidGrid2D::sampleVelX(double x, double z) const {
    double hh = sampleH(x, z);
    return hh > 1e-6 ? bilinear(qx, nx, ny, x0, z0, cell, x, z, false) / hh : 0.0;
}
double FluidGrid2D::sampleVelZ(double x, double z) const {
    double hh = sampleH(x, z);
    return hh > 1e-6 ? bilinear(qy, nx, ny, x0, z0, cell, x, z, false) / hh : 0.0;
}

void FluidGrid2D::addBox(double cx, double cz, double halfX, double halfZ, double depth) {
    for(int j = 0; j < ny; j++) for(int i = 0; i < nx; i++) {
        double x = x0 + ((double)i + 0.5) * cell, z = z0 + ((double)j + 0.5) * cell;
        if(std::fabs(x - cx) <= halfX && std::fabs(z - cz) <= halfZ) h[(size_t)j * nx + i] = std::max(0.0, depth);
    }
}

double FluidGrid2D::maxWaveSpeed() const {
    double m = 0.0;
    for(int j = 0; j < ny; j++) for(int i = 0; i < nx; i++) {
        size_t k = (size_t)j * nx + i;
        double hh = std::max(0.0, h[k]);
        double u = hh > 1e-9 ? qx[k] / hh : 0.0, v = hh > 1e-9 ? qy[k] / hh : 0.0;
        m = std::max(m, std::sqrt(u*u + v*v) + std::sqrt(gravity * std::max(hh, 0.0)));
    }
    return m;
}

double FluidGrid2D::step(double dt, const double windVel[3], double frameTime) {
    if(nx <= 0 || ny <= 0 || dt <= 0.0) return 0.0;
    double cfl = 0.42 * cell / std::max(maxWaveSpeed(), 1e-6);
    int nsub = std::max(1, (int)std::ceil(dt / std::max(cfl, 1e-6)));
    nsub = std::min(nsub, 64);
    double dtSub = dt / (double)nsub;
    const double epsH = 1e-7;
    std::vector<double> h2(h.size()), qx2(qx.size()), qy2(qy.size());
    for(int s = 0; s < nsub; s++) {
        // zero-gradient boundary via zero normal momentum flux: compute face fluxes on interior only.
        for(int j = 0; j < ny; j++) for(int i = 0; i < nx; i++) {
            size_t k = (size_t)j * nx + i;
            double hc = std::max(0.0, h[k]);
            if(hc <= epsH) { qx[k] = qy[k] = 0.0; }
        }
        // x faces
        std::vector<double> fhx((size_t)std::max(0, (nx - 1)) * (size_t)ny, 0.0);
        std::vector<double> fmxx(fhx.size(), 0.0), fmyx(fhx.size(), 0.0);
        for(int j = 0; j < ny; j++) for(int i = 0; i < nx - 1; i++) {
            size_t a = (size_t)j * nx + i, b = a + 1;
            double hL = std::max(0.0, h[a]), hR = std::max(0.0, h[b]);
            double qxL = qx[a], qxR = qx[b], qyL = qy[a], qyR = qy[b];
            double uL = hL > epsH ? qxL / hL : 0.0, uR = hR > epsH ? qxR / hR : 0.0;
            double vL = hL > epsH ? qyL / hL : 0.0, vR = hR > epsH ? qyR / hR : 0.0;
            double cL = std::sqrt(gravity * hL), cR = std::sqrt(gravity * hR);
            double smax = std::max(std::fabs(uL) + cL, std::fabs(uR) + cR);
            double FLh = qxL, FRh = qxR;
            double FLx = qxL * uL + 0.5 * gravity * hL * hL, FRx = qxR * uR + 0.5 * gravity * hR * hR;
            double FLy = qxL * vL, FRy = qxR * vR;
            size_t fi = (size_t)j * (size_t)(nx - 1) + (size_t)i;
            fhx[fi] = 0.5 * (FLh + FRh) - 0.5 * smax * (hR - hL);
            fmxx[fi] = 0.5 * (FLx + FRx) - 0.5 * smax * (qxR - qxL);
            fmyx[fi] = 0.5 * (FLy + FRy) - 0.5 * smax * (qyR - qyL);
        }
        // z faces
        std::vector<double> fhz((size_t)std::max(0, (ny - 1)) * (size_t)nx, 0.0);
        std::vector<double> fmxz(fhz.size(), 0.0), fmyz(fhz.size(), 0.0);
        for(int j = 0; j < ny - 1; j++) for(int i = 0; i < nx; i++) {
            size_t a = (size_t)j * nx + i, b = a + (size_t)nx;
            double hL = std::max(0.0, h[a]), hU = std::max(0.0, h[b]);
            double qxL = qx[a], qxU = qx[b], qyL = qy[a], qyU = qy[b];
            double uL = hL > epsH ? qxL / hL : 0.0, uU = hU > epsH ? qxU / hU : 0.0;
            double vL = hL > epsH ? qyL / hL : 0.0, vU = hU > epsH ? qyU / hU : 0.0;
            double cL = std::sqrt(gravity * hL), cU = std::sqrt(gravity * hU);
            double smax = std::max(std::fabs(vL) + cL, std::fabs(vU) + cU);
            double FLh = qyL, FRh = qyU;
            double FLx = qyL * uL, FRx = qyU * uU;
            double FLz = qyL * vL + 0.5 * gravity * hL * hL, FRz = qyU * vU + 0.5 * gravity * hU * hU;
            size_t fi = (size_t)j * (size_t)nx + (size_t)i;
            fhz[fi] = 0.5 * (FLh + FRh) - 0.5 * smax * (hU - hL);
            fmxz[fi] = 0.5 * (FLx + FRx) - 0.5 * smax * (qxU - qxL);
            fmyz[fi] = 0.5 * (FLz + FRz) - 0.5 * smax * (qyU - qyL);
        }
        double invDx = 1.0 / cell;
        for(int j = 0; j < ny; j++) for(int i = 0; i < nx; i++) {
            size_t k = (size_t)j * nx + i;
            double divh = 0.0, divqx = 0.0, divqy = 0.0;
            if(i > 0) {
                size_t fi = (size_t)j * (size_t)(nx - 1) + (size_t)(i - 1);
                divh -= fhx[fi]; divqx -= fmxx[fi]; divqy -= fmyx[fi];
            }
            if(i < nx - 1) {
                size_t fi = (size_t)j * (size_t)(nx - 1) + (size_t)i;
                divh += fhx[fi]; divqx += fmxx[fi]; divqy += fmyx[fi];
            }
            if(j > 0) {
                size_t fi = (size_t)(j - 1) * (size_t)nx + (size_t)i;
                divh -= fhz[fi]; divqx -= fmxz[fi]; divqy -= fmyz[fi];
            }
            if(j < ny - 1) {
                size_t fi = (size_t)j * (size_t)nx + (size_t)i;
                divh += fhz[fi]; divqx += fmxz[fi]; divqy += fmyz[fi];
            }
            // Wall boundaries: zero mass flux; hydrostatic pressure reaction balances interior
            // pressure flux so a lake at rest has exactly zero net force on boundary cells.
            double pWall = 0.5 * gravity * h[k] * h[k];
            if(i == 0) divqx -= pWall;
            if(i == nx - 1) divqx += pWall;
            if(j == 0) divqy -= pWall;
            if(j == ny - 1) divqy += pWall;
            double hn = std::max(0.0, h[k] - dtSub * invDx * divh);
            double qxn = qx[k] - dtSub * invDx * divqx;
            double qyn = qy[k] - dtSub * invDx * divqy;
            // wind stress (surface momentum source) and semi-implicit Manning friction
            if(hn > epsH && windVel) {
                double wmag = std::sqrt(windVel[0]*windVel[0] + windVel[1]*windVel[1] + windVel[2]*windVel[2]);
                double k = windDrag * (rhoAir / std::max(rhoWater, 1e-6)) * wmag;
                qxn += dtSub * hn * k * windVel[0];
                qyn += dtSub * hn * k * windVel[2];
            }
            if(hn > epsH) {
                double u = qxn / hn, v = qyn / hn;
                double sp = std::sqrt(u*u + v*v);
                double drag = gravity * manning * manning * sp / std::pow(hn, 4.0 / 3.0);
                double fric = 1.0 / (1.0 + dtSub * drag);
                qxn *= fric; qyn *= fric;
            } else { hn = 0.0; qxn = 0.0; qyn = 0.0; }
            h2[k] = hn; qx2[k] = qxn; qy2[k] = qyn;
        }
        h.swap(h2); qx.swap(qx2); qy.swap(qy2);
        simTime += dtSub;
    }
    return dt;
}

} // namespace tl::phys
