#include "physics/engine/fluid_grid.h"
#include "physics/engine/foam_admission.h"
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

static inline double smooth01(double a, double b, double x) {
    double t = std::clamp((x - a) / std::max(b - a, 1e-12), 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}
void FluidGrid2D::injectFoam(int i, int j, double airThicknessM, double subFraction) {
    if(i < 0 || j < 0 || i >= nx || j >= ny || airThicknessM <= 0.0) return;
    size_t k = (size_t)j * nx + i;
    double sf = subFraction >= 0.0 ? std::clamp(subFraction, 0.0, 1.0) : foamSubFrac;
    const double old = Ft[k] + Fr[k];
    const double fresh = admitFoam(Ft[k], Ns[k], (1.0-sf)*airThicknessM, foamAInjSurf, foamFTMax, foamNSMax);
    admitFoam(Gb[k], Nb[k], sf*airThicknessM, foamAInjSub, foamGBMax, foamNSMax);
    if (fresh > 0.0) foamAge[k] *= old/(old+fresh);
}
double FluidGrid2D::foamSurfaceVolumeM3() const {
    double v = 0.0; for(size_t k = 0; k < Ft.size(); k++) v += (std::max(0.0, Ft[k]) + std::max(0.0, Fr[k])) * area(); return v;
}
double FluidGrid2D::foamSubmergedVolumeM3() const {
    double v = 0.0; for(double d : Gb) v += std::max(0.0, d) * area(); return v;
}
double FluidGrid2D::foamAirVolumeM3() const { return foamSurfaceVolumeM3() + foamSubmergedVolumeM3(); }
double FluidGrid2D::foamMeanRadiusSurface() const {
    double gas = 0.0, num = 0.0;
    for(size_t k = 0; k < Ft.size(); k++) { gas += std::max(0.0, Ft[k] + Fr[k]); num += std::max(0.0, Ns[k]); }
    if(gas <= 1e-14 || num <= 1e-6) return 0.0;
    return std::cbrt(3.0 * gas / (4.0 * 3.14159265358979 * num));
}
double FluidGrid2D::foamMeanRadiusSubmerged() const {
    double gas = 0.0, num = 0.0;
    for(size_t k = 0; k < Gb.size(); k++) { gas += std::max(0.0, Gb[k]); num += std::max(0.0, Nb[k]); }
    if(gas <= 1e-14 || num <= 1e-6) return 0.0;
    return std::cbrt(3.0 * gas / (4.0 * 3.14159265358979 * num));
}
void FluidGrid2D::advectFoam(double dt, std::span<double> dx, std::span<double> dz) {
    const size_t n = size_t(nx) * ny;
    const bool labels = dx.size() == n && dz.size() == n;
    // The coastal solver calls this once per frame, which may be longer
    // than its hydro substep. Bound the sum of outgoing Courant numbers
    // by the largest speed on each axis, so a cell never gives away more
    // gas than it has, including at a flow reversal.
    double maxX = 0.0, maxZ = 0.0;
    size_t first = n, last = 0;
    for (size_t k = 0; k < n; ++k) {
        if (Ft[k] > 0 || Fr[k] > 0 || Gb[k] > 0 || Ns[k] > 0 || Nb[k] > 0) {
            first = std::min(first,k);
            last = k;
        }
        if (h[k] <= 1e-7) continue;
        const double invH = 1.0/h[k];
        maxX = std::max(maxX, std::abs(qx[k])*invH);
        maxZ = std::max(maxZ, std::abs(qy[k])*invH);
    }
    const double speed = maxX + maxZ;
    if (first == n || !(speed > 0.0)) return;
    // Match the emergency substep cap in CoastalSim. Beyond the cap
    // limit travel, preserving mass and positivity even for oversized dt.
    const int steps = int(std::clamp(std::ceil(speed*dt/cell),1.0,64.0));
    const double scale = std::min(dt/(cell*steps),1.0/speed);
    // Each internal face is evaluated exactly once. Both incident cells
    // receive the same transfer with opposite signs. dx, dz and age are
    // intensive properties, so move their first moments with the surface gas.
    enum Component { Thick, Raft, Bubbles, SubCount, SurfCount, X, Z, Age };
    auto face = [&](size_t here, size_t next, const std::vector<double>& q) {
        const double a = h[here] > 1e-7 ? q[here]/h[here] : 0.0;
        const double b = h[next] > 1e-7 ? q[next]/h[next] : 0.0;
        const double fraction = 0.5*(a+b)*scale;
        const size_t k = fraction >= 0.0 ? here : next;
        const double gas = fraction*(Ft[k]+Fr[k]);
        return FoamFlux{fraction*Ft[k], fraction*Fr[k], fraction*Gb[k],
                        fraction*Nb[k], fraction*Ns[k], labels ? gas*dx[k] : 0.0,
                        labels ? gas*dz[k] : 0.0, gas*foamAge[k]};
    };
    auto surface = [](const FoamFlux& f) { return f[Thick]+f[Raft]; };
    for (int step = 0; step < steps; ++step) {
        // An upwind step can only reach the immediately adjacent row.
        // Outside this support every transported scalar and flux is zero.
        const int j0 = std::max(0,int(first/nx)-1-step);
        const int j1 = std::min(ny,int(last/nx)+2+step);
        foamFluxRow_.assign(size_t(nx), FoamFlux{});
        for (int j = j0; j < j1; ++j) {
            FoamFlux left{};
            for (int i = 0; i < nx; ++i) {
                const size_t k = size_t(j)*nx+i;
                const FoamFlux right = i+1<nx ? face(k,k+1,qx) : FoamFlux{};
                const FoamFlux up = j+1<j1 ? face(k,k+nx,qy) : FoamFlux{};
                const FoamFlux& down = foamFluxRow_[i];
                auto change = [&](int c) { return (left[c]-right[c])+(down[c]-up[c]); };
                const double gas = Ft[k]+Fr[k];
                Ft[k] = std::max(0.0,Ft[k]+change(Thick));
                Fr[k] = std::max(0.0,Fr[k]+change(Raft));
                Gb[k] = std::max(0.0,Gb[k]+change(Bubbles));
                Nb[k] = std::max(0.0,Nb[k]+change(SubCount));
                Ns[k] = std::max(0.0,Ns[k]+change(SurfCount));
                const double moved = Ft[k]+Fr[k];
                if (moved > 1e-14) {
                    foamAge[k] = std::max(0.0,(foamAge[k]*gas+change(Age))/moved);
                    if (labels) {
                        // The incoming label was relative to its donor's
                        // origin. Shift that origin by exactly one cell.
                        const double ox = std::max(0.0,-surface(right))-std::max(0.0,surface(left));
                        const double oz = std::max(0.0,-surface(up))-std::max(0.0,surface(down));
                        dx[k] = (dx[k]*gas+change(X)+cell*ox)/moved;
                        dz[k] = (dz[k]*gas+change(Z)+cell*oz)/moved;
                    }
                }
                left = right;
                foamFluxRow_[i] = up;
            }
        }
    }
}

void FluidGrid2D::stepFoam(double dt, std::span<double> dx, std::span<double> dz, double maxAge,
                          std::span<const double> tke) {
    if (Ft.empty() || !(dt > 0.0) || !std::isfinite(dt) || !(cell > 0.0)) return;
    const size_t n = size_t(nx) * ny;
    advectFoam(dt,dx,dz);
    const double PI = 3.14159265358979;
    for(size_t k = 0; k < n; k++) {
        // Convergence or a lowered cap can overload an advected cell.
        // When excess gas vents, it takes its share of the count with it.
        if (Ft[k] > foamFTMax || Fr[k] > foamFRMax) {
            const double before = Ft[k]+Fr[k];
            Ft[k] = std::min(Ft[k], foamFTMax);
            Fr[k] = std::min(Fr[k], foamFRMax);
            Ns[k] *= (Ft[k]+Fr[k])/before;
        }
        if (Gb[k] > foamGBMax) {
            Nb[k] *= foamGBMax/Gb[k];
            Gb[k] = foamGBMax;
        }
        if (Ns[k] > foamNSMax) {
            const double keep = foamNSMax/Ns[k];
            Ft[k] *= keep; Fr[k] *= keep; Ns[k] = foamNSMax;
        }
        if (Nb[k] > foamNSMax) {
            Gb[k] *= foamNSMax/Nb[k];
            Nb[k] = foamNSMax;
        }
        const double previous = Ft[k]+Fr[k];
        const double hh = std::max(0.0,h[k]);
        // The same Froude threshold in squared momentum units. Clear
        // water needs no square roots or bubble-radius calculation.
        const double q2 = qx[k]*qx[k] + qy[k]*qy[k];
        if (foamSources && hh>0.02 && q2>0.55*0.55*gravity*hh*hh*hh) {
            const double speed = std::sqrt(q2)/hh;
            const double brk = smooth01(0.55,1.10,speed/std::sqrt(gravity*hh))*smooth01(0.02,0.06,hh);
            const double turbulent = tke.size()==n ? std::sqrt(std::max(tke[k]-0.05,0.0)) : 0.0;
            const double S_air = foamCBrk*brk*smooth01(0.07,0.24,brk)*std::min(speed/1.2,1.0)
                               + foamCTke*std::min(4.0*brk,1.0)*turbulent;
            admitFoam(Ft[k], Ns[k], (1.0-foamSubFrac)*S_air*dt, foamAInjSurf, foamFTMax, foamNSMax);
            admitFoam(Gb[k], Nb[k], foamSubFrac*S_air*dt, foamAInjSub, foamGBMax, foamNSMax);
        }
        if(Gb[k] > 1e-14 && Nb[k] > 1e-9) {
            double aB = std::clamp(std::cbrt(3.0 * Gb[k] / (4.0 * PI * Nb[k])), 5e-6, foamAMax);
            double ur = std::min(2.18e6 * aB * aB, 0.35 * std::sqrt(aB / 0.002));
            // The radius clamp affects rise speed only. Move the same fraction
            // of both measured moments and leave blocked bubbles submerged.
            const double frac = std::max(0.0, std::min({1.0, ur*dt/std::max(hh, 0.05),
                (foamFTMax-Ft[k])/Gb[k], (foamNSMax-Ns[k])/Nb[k]}));
            const double gas = frac*Gb[k], count = frac*Nb[k];
            Gb[k] -= gas; Nb[k] -= count;
            Ft[k] += gas; Ns[k] += count;
        }
        // Breaking and buoyant rise add young gas at the current position.
        if (Ft[k]+Fr[k] > previous) {
            const double keep = previous/(Ft[k]+Fr[k]);
            foamAge[k] *= keep;
            if (dx.size()==n && dz.size()==n) { dx[k] *= keep; dz[k] *= keep; }
        }
        if(Gb[k] > 1e-14 && Nb[k] > 1e-9) {
            double aB = std::clamp(std::cbrt(3.0 * Gb[k] / (4.0 * PI * Nb[k])), 5e-6, foamAMax);
            double a2 = aB * aB - foamKEp * dt;
            if(a2 <= 0.0 || std::sqrt(std::max(a2, 0.0)) < foamAMin) { Gb[k] = 0.0; Nb[k] = 0.0; }
            else { double ratio = a2 / (aB * aB); Gb[k] *= ratio * std::sqrt(ratio); }
        }
        if(Ft[k] > 1e-14) {
            double aS = std::clamp(Ns[k] > 1e-6 ? std::cbrt(3.0 * std::max(0.0, Ft[k] + Fr[k]) / (4.0 * PI * Ns[k])) : foamAInjSurf, 1e-4, foamAMax);
            double kt = foamKThick * std::pow(aS / 1.0e-3, 0.3);
            double dF = Ft[k] * (1.0 - std::exp(-kt * dt));
            // Burst removes its share of the pre-burst population. Only
            // retained gas creates the smaller daughter bubbles.
            Ns[k] *= 1.0 - dF/(Ft[k]+Fr[k]);
            Ft[k] -= dF;
            admitFoam(Fr[k], Ns[k], foamRaftYield*dF, 0.5*aS, foamFRMax, foamNSMax);
        }
        if(Fr[k] > 1e-14) {
            double dF = Fr[k] * (1.0 - std::exp(-foamKRaft * dt));
            double surf = std::max(Ft[k] + Fr[k], 1e-15);
            Fr[k] -= dF; Ns[k] = std::max(0.0, Ns[k] * (1.0 - dF / surf));
        }
        foamAge[k] = std::min(maxAge, foamAge[k] + dt);
        Ft[k] = std::clamp(Ft[k], 0.0, foamFTMax);
        Fr[k] = std::clamp(Fr[k], 0.0, foamFRMax);
        Gb[k] = std::clamp(Gb[k], 0.0, foamGBMax);
        Ns[k] = std::clamp(Ns[k], 0.0, foamNSMax);
        Nb[k] = std::clamp(Nb[k], 0.0, foamNSMax);
        if(Gb[k] <= 1e-14) { Gb[k] = 0.0; Nb[k] = 0.0; }
        foam[k] = std::clamp((Ft[k] + 0.5 * Fr[k]) / 0.010, 0.0, 1.0);
    }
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
        if(!Ft.empty()) stepFoam(dtSub);
        simTime += dtSub;
    }
    return dt;
}

} // namespace tl::phys
