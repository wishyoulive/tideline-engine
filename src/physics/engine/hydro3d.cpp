#include "physics/engine/hydro3d.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace tl::phys {

// ============================================================================================
// Small dense tridiagonal / cyclic-tridiagonal line solvers (used by ADI diffusion sweeps).
// ============================================================================================
static void thomasSolve(int n, const double* low, const double* diag, const double* up,
                        const double* rhs, double* x, double* cp, double* dp) {
    if (n <= 0) return;
    if (n == 1) {
        x[0] = rhs[0] / diag[0];
        return;
    }
    double d = diag[0];
    cp[0] = up[0] / d;
    dp[0] = rhs[0] / d;
    for (int t = 1; t < n; ++t) {
        d = diag[t] - low[t] * cp[t - 1];
        cp[t] = (t < n - 1) ? up[t] / d : 0.0;
        dp[t] = (rhs[t] - low[t] * dp[t - 1]) / d;
    }
    x[n - 1] = dp[n - 1];
    for (int t = n - 2; t >= 0; --t) x[t] = dp[t] - cp[t] * x[t + 1];
}

// Cyclic tridiagonal solve: row t has low[t]*x[(t-1+n)%n] + diag[t]*x[t] + up[t]*x[(t+1)%n] = rhs[t].
// Uses Sherman-Morrison (Numerical Recipes style) for n >= 3 and a direct 2x2 solve for n == 2.
// work must hold at least 8*n doubles.
static void cyclicSolve(int n, const double* low, const double* diag, const double* up,
                        const double* rhs, double* x, double* work) {
    if (n <= 0) return;
    if (n == 1) {
        // Both periodic neighbours are the point itself.
        x[0] = rhs[0] / (diag[0] + low[0] + up[0]);
        return;
    }
    if (n == 2) {
        double a00 = diag[0], a01 = up[0] + low[0];
        double a10 = up[1] + low[1], a11 = diag[1];
        double det = a00 * a11 - a01 * a10;
        x[0] = (a11 * rhs[0] - a01 * rhs[1]) / det;
        x[1] = (a00 * rhs[1] - a10 * rhs[0]) / det;
        return;
    }
    double alpha = up[n - 1]; // A[n-1][0]
    double beta = low[0];     // A[0][n-1]
    double gamma = -diag[0];
    double* lo = work;
    double* di = work + n;
    double* upe = work + 2 * n;
    double* cp = work + 3 * n;
    double* dp = work + 4 * n;
    double* y = work + 5 * n;
    double* z = work + 6 * n;
    double* uv = work + 7 * n;
    for (int t = 0; t < n; ++t) {
        lo[t] = low[t];
        di[t] = diag[t];
        upe[t] = up[t];
        uv[t] = 0.0;
    }
    lo[0] = 0.0;
    upe[n - 1] = 0.0;
    di[0] = diag[0] - gamma;
    di[n - 1] = diag[n - 1] - alpha * beta / gamma;
    uv[0] = gamma;
    uv[n - 1] = alpha;
    thomasSolve(n, lo, di, upe, rhs, y, cp, dp);
    thomasSolve(n, lo, di, upe, uv, z, cp, dp);
    double vy = y[0] + (beta / gamma) * y[n - 1];
    double vz = z[0] + (beta / gamma) * z[n - 1];
    double fact = vy / (1.0 + vz);
    for (int t = 0; t < n; ++t) x[t] = y[t] - fact * z[t];
}

static inline double minmod(double a, double b) {
    if (a * b <= 0.0) return 0.0;
    return (std::fabs(a) < std::fabs(b)) ? a : b;
}

// ============================================================================================
// Construction / layout
// ============================================================================================
Hydro3D::Hydro3D(const HydroConfig& config) : cfg(config) {
    nx = cfg.nx;
    ny = cfg.ny;
    nz = cfg.nz;
    if (nx < 2 || ny < 2 || nz < 2)
        throw std::invalid_argument("Hydro3D requires nx, ny, nz >= 2");
    if (!(cfg.dx > 0.0) || !(cfg.dy > 0.0) || !(cfg.dz > 0.0))
        throw std::invalid_argument("Hydro3D requires positive cell sizes");
    N[0] = nx;
    N[1] = ny;
    N[2] = nz;
    h[0] = cfg.dx;
    h[1] = cfg.dy;
    h[2] = cfg.dz;
    hasOpen_ = false;
    for (int a = 0; a < 3; ++a) {
        bool pMin = (cfg.bcMin[a] == HydroBC::Periodic);
        bool pMax = (cfg.bcMax[a] == HydroBC::Periodic);
        if (pMin || pMax) {
            cfg.bcMin[a] = HydroBC::Periodic;
            cfg.bcMax[a] = HydroBC::Periodic;
            periodic_[a] = true;
        } else {
            periodic_[a] = false;
        }
        if (cfg.bcMin[a] == HydroBC::Open || cfg.bcMax[a] == HydroBC::Open) hasOpen_ = true;
    }

    // Staggered storage with one ghost layer in the two tangential directions.
    stride_[0][0] = 1;
    stride_[0][1] = nx + 1;
    stride_[0][2] = (ptrdiff_t)(nx + 1) * (ny + 2);
    base_[0] = (size_t)(ny + 3) * (size_t)(nx + 1); // iu(0,0,0)

    stride_[1][0] = 1;
    stride_[1][1] = nx + 2;
    stride_[1][2] = (ptrdiff_t)(nx + 2) * (ny + 1);
    base_[1] = (size_t)(ny + 1) * (size_t)(nx + 2) + 1; // iv(0,0,0)

    stride_[2][0] = 1;
    stride_[2][1] = nx + 2;
    stride_[2][2] = (ptrdiff_t)(nx + 2) * (ny + 2);
    base_[2] = (size_t)(nx + 2) + 1; // iw(0,0,0)

    const size_t su = (size_t)(nx + 1) * (ny + 2) * (nz + 2);
    const size_t sv = (size_t)(nx + 2) * (ny + 1) * (nz + 2);
    const size_t sw = (size_t)(nx + 2) * (ny + 2) * (nz + 1);
    u.assign(su, 0.0);
    v.assign(sv, 0.0);
    w.assign(sw, 0.0);

    ncells_ = (size_t)nx * ny * nz;
    cellVol_ = h[0] * h[1] * h[2];
    p.assign(ncells_, 0.0);
    T.assign(ncells_, cfg.T0);

    tmpU_.assign(su, 0.0);
    tmpV_.assign(sv, 0.0);
    tmpW_.assign(sw, 0.0);
    frcU_.assign(su, 0.0);
    frcV_.assign(sv, 0.0);
    frcW_.assign(sw, 0.0);
    size_t maxSize = std::max(su, std::max(sv, sw));
    workA_.assign(maxSize, 0.0);
    workB_.assign(maxSize, 0.0);
    delta_.assign(ncells_, 0.0);
    nuT_.assign(ncells_, 0.0);
    div_.assign(ncells_, 0.0);
    rhs_.assign(ncells_, 0.0);
    pWork0_.assign(ncells_, 0.0);
    pWork1_.assign(ncells_, 0.0);
    pWork2_.assign(ncells_, 0.0);
    pWork3_.assign(ncells_, 0.0);

    // Build the diagonal of A = -Laplacian for the pressure Poisson solve.
    pDiag_.assign(ncells_, 0.0);
    const double invh2[3] = {1.0 / (h[0] * h[0]), 1.0 / (h[1] * h[1]), 1.0 / (h[2] * h[2])};
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                int id[3] = {i, j, k};
                double d = 0.0;
                for (int a = 0; a < 3; ++a) {
                    if (periodic_[a]) {
                        d += 2.0 * invh2[a];
                    } else {
                        if (id[a] == 0) {
                            if (cfg.bcMin[a] == HydroBC::Open) d += 2.0 * invh2[a];
                        } else {
                            d += invh2[a];
                        }
                        if (id[a] == N[a] - 1) {
                            if (cfg.bcMax[a] == HydroBC::Open) d += 2.0 * invh2[a];
                        } else {
                            d += invh2[a];
                        }
                    }
                }
                pDiag_[ic(i, j, k)] = d;
            }

    applyBoundary();
}

int Hydro3D::addScalar(const std::string& name, double diffusivity, double buoyancy,
                       double refValue, double initialValue) {
    HydroScalar s;
    s.name = name;
    s.c.assign(ncells_, initialValue);
    s.diffusivity = diffusivity;
    s.buoyancy = buoyancy;
    s.refValue = refValue;
    scalars.push_back(std::move(s));
    return (int)scalars.size() - 1;
}

int Hydro3D::findScalar(const std::string& name) const {
    for (size_t s = 0; s < scalars.size(); ++s)
        if (scalars[s].name == name) return (int)s;
    return -1;
}

void Hydro3D::setWallVelocity(int face, double vx, double vy, double vz) {
    if (face < 0 || face > 5) return;
    cfg.wallVel[face][0] = vx;
    cfg.wallVel[face][1] = vy;
    cfg.wallVel[face][2] = vz;
}

void Hydro3D::fillVelocity(double uu, double vv, double ww) {
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i <= nx; ++i) U(i, j, k) = uu;
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j <= ny; ++j)
            for (int i = 0; i < nx; ++i) V(i, j, k) = vv;
    for (int k = 0; k <= nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) W(i, j, k) = ww;
    applyBoundary();
}

void Hydro3D::zeroVelocity() { fillVelocity(0.0, 0.0, 0.0); }

void Hydro3D::setTemperature(double t) { std::fill(T.begin(), T.end(), t); }

void Hydro3D::setScalarConstant(int s, double value) {
    if (s < 0 || s >= (int)scalars.size()) return;
    std::fill(scalars[(size_t)s].c.begin(), scalars[(size_t)s].c.end(), value);
}

// ============================================================================================
// Boundary conditions (physical walls + ghost layers for tangential components)
// ============================================================================================
void Hydro3D::applyBoundaryComp(int c) {
    const int a1 = (c + 1) % 3;
    const int a2 = (c + 2) % 3;

    auto setVal = [&](int i, int j, int k, double val) { A(c, i, j, k) = val; };
    auto getVal = [&](int i, int j, int k) -> double { return A(c, i, j, k); };

    // 1. Normal faces on solid / Open boundaries (periodic duplicates handled after ghosts).
    if (!periodic_[c]) {
        for (int q1 = 0; q1 < N[a1]; ++q1)
            for (int q2 = 0; q2 < N[a2]; ++q2) {
                int ii[3] = {0, 0, 0};
                ii[a1] = q1;
                ii[a2] = q2;
                // Solid faces are Dirichlet (normal velocity = wall velocity). Open faces are
                // free unknowns whose flux is set by momentum transport and the p=0 projection.
                if (cfg.bcMin[c] != HydroBC::Open) {
                    int t0[3] = {ii[0], ii[1], ii[2]};
                    t0[c] = 0;
                    setVal(t0[0], t0[1], t0[2], wallComp(2 * c, c));
                }
                if (cfg.bcMax[c] != HydroBC::Open) {
                    int tN[3] = {ii[0], ii[1], ii[2]};
                    tN[c] = N[c];
                    setVal(tN[0], tN[1], tN[2], wallComp(2 * c + 1, c));
                }
            }
    }

    // 2. Tangential ghost planes.
    auto fillGhost = [&](int a, int b, int side, bool bIncludeGhosts) {
        int bLo = bIncludeGhosts ? -1 : 0;
        int bHi = bIncludeGhosts ? N[b] : N[b] - 1;
        HydroBC bc = (side == 0) ? cfg.bcMin[a] : cfg.bcMax[a];
        double Uw = wallComp(2 * a + side, c);
        for (int icn = 0; icn <= N[c]; ++icn)
            for (int ib = bLo; ib <= bHi; ++ib) {
                int idx[3] = {0, 0, 0};
                idx[c] = icn;
                idx[b] = ib;
                idx[a] = (side == 0) ? -1 : N[a];
                int adj[3] = {idx[0], idx[1], idx[2]};
                adj[a] = (side == 0) ? 0 : N[a] - 1;
                double val;
                if (periodic_[a]) {
                    int srcIdx[3] = {idx[0], idx[1], idx[2]};
                    srcIdx[a] = (side == 0) ? N[a] - 1 : 0;
                    val = getVal(srcIdx[0], srcIdx[1], srcIdx[2]);
                } else if (bc == HydroBC::SolidNoSlip) {
                    int adj2[3] = {idx[0], idx[1], idx[2]};
                    adj2[a] = (side == 0) ? 1 : N[a] - 2;
                    // 2nd-order wall ghost from quadratic fit through wall, u0, u1.
                    val = (8.0 / 3.0) * Uw - 2.0 * getVal(adj[0], adj[1], adj[2]) +
                          (1.0 / 3.0) * getVal(adj2[0], adj2[1], adj2[2]);
                } else {
                    // Free-slip / Open: zero normal derivative.
                    val = getVal(adj[0], adj[1], adj[2]);
                }
                setVal(idx[0], idx[1], idx[2], val);
            }
    };
    fillGhost(a1, a2, 0, false);
    fillGhost(a1, a2, 1, false);
    fillGhost(a2, a1, 0, true);
    fillGhost(a2, a1, 1, true);

    // 3. Periodic normal axis: duplicate face N from face 0 across the whole ghosted plane.
    if (periodic_[c]) {
        for (int q1 = -1; q1 <= N[a1]; ++q1)
            for (int q2 = -1; q2 <= N[a2]; ++q2) {
                int dst[3] = {0, 0, 0};
                dst[a1] = q1;
                dst[a2] = q2;
                dst[c] = N[c];
                int src[3] = {dst[0], dst[1], dst[2]};
                src[c] = 0;
                setVal(dst[0], dst[1], dst[2], getVal(src[0], src[1], src[2]));
            }
    }
}

void Hydro3D::applyBoundary() {
    applyBoundaryComp(0);
    applyBoundaryComp(1);
    applyBoundaryComp(2);
}

// ============================================================================================
// Sampling / interpolation
// ============================================================================================
void Hydro3D::clampPoint(double& x, double& y, double& z) const {
    double pos[3] = {x, y, z};
    for (int a = 0; a < 3; ++a) {
        if (!periodic_[a]) {
            double L = N[a] * h[a];
            pos[a] = std::clamp(pos[a], 0.0, L);
        }
    }
    x = pos[0];
    y = pos[1];
    z = pos[2];
}

// Shared trilinear stencil setup for component c at (x,y,z).
static void hydroStencil(const int* N, const double* h, const bool* periodic, int c,
                         double x, double y, double z, int t0[3], int t1[3], double fr[3]) {
    double pos[3] = {x, y, z};
    for (int a = 0; a < 3; ++a) {
        if (a == c) {
            if (periodic[a]) {
                double cc = pos[a] / h[a];
                cc -= std::floor(cc / (double)N[a]) * (double)N[a];
                int t = (int)std::floor(cc);
                if (t >= N[a]) t = N[a] - 1;
                if (t < 0) t = 0;
                t0[a] = t;
                fr[a] = cc - (double)t;
                t1[a] = t + 1; // face N is the periodic duplicate of face 0
            } else {
                double cc = std::clamp(pos[a] / h[a], 0.0, (double)N[a]);
                int t = (int)std::floor(cc);
                if (t >= N[a]) {
                    t = N[a] - 1;
                    fr[a] = 1.0;
                } else {
                    fr[a] = cc - (double)t;
                }
                t0[a] = t;
                t1[a] = t + 1;
            }
        } else {
            double cc = pos[a] / h[a] - 0.5;
            if (periodic[a]) {
                double fl = std::floor(cc);
                fr[a] = cc - fl;
                int t = (int)fl;
                t = ((t % N[a]) + N[a]) % N[a];
                t0[a] = t;
                t1[a] = (t + 1) % N[a];
            } else {
                cc = std::clamp(cc, -0.5, (double)N[a] - 0.5);
                int t = (int)std::floor(cc);
                fr[a] = cc - (double)t;
                t0[a] = t;
                t1[a] = t + 1;
            }
        }
    }
}

double Hydro3D::sampleComp(int c, const std::vector<double>& f, double x, double y, double z) const {
    int t0[3], t1[3];
    double fr[3];
    hydroStencil(N, h, periodic_, c, x, y, z, t0, t1, fr);
    auto g = [&](int a, int b, int d) { return f[coff(c, a, b, d)]; };
    double c00 = g(t0[0], t0[1], t0[2]) * (1 - fr[0]) + g(t1[0], t0[1], t0[2]) * fr[0];
    double c10 = g(t0[0], t1[1], t0[2]) * (1 - fr[0]) + g(t1[0], t1[1], t0[2]) * fr[0];
    double c01 = g(t0[0], t0[1], t1[2]) * (1 - fr[0]) + g(t1[0], t0[1], t1[2]) * fr[0];
    double c11 = g(t0[0], t1[1], t1[2]) * (1 - fr[0]) + g(t1[0], t1[1], t1[2]) * fr[0];
    double c0 = c00 * (1 - fr[1]) + c10 * fr[1];
    double c1 = c01 * (1 - fr[1]) + c11 * fr[1];
    return c0 * (1 - fr[2]) + c1 * fr[2];
}

double Hydro3D::sampleCompMinMax(int c, const std::vector<double>& f, double x, double y, double z,
                                 double& mn, double& mx) const {
    int t0[3], t1[3];
    double fr[3];
    hydroStencil(N, h, periodic_, c, x, y, z, t0, t1, fr);
    auto g = [&](int a, int b, int d) { return f[coff(c, a, b, d)]; };
    double val = 0.0;
    mn = 1e300;
    mx = -1e300;
    for (int b0 = 0; b0 < 2; ++b0) {
        int ii = b0 ? t1[0] : t0[0];
        double w0 = b0 ? fr[0] : (1.0 - fr[0]);
        for (int b1 = 0; b1 < 2; ++b1) {
            int jj = b1 ? t1[1] : t0[1];
            double w1 = b1 ? fr[1] : (1.0 - fr[1]);
            for (int b2 = 0; b2 < 2; ++b2) {
                int kk = b2 ? t1[2] : t0[2];
                double w2 = b2 ? fr[2] : (1.0 - fr[2]);
                double gv = g(ii, jj, kk);
                mn = std::min(mn, gv);
                mx = std::max(mx, gv);
                val += w0 * w1 * w2 * gv;
            }
        }
    }
    return val;
}

// Tricubic (4x4x4 Lagrange) interpolation of component c; optionally returns the 64-node min/max.
double Hydro3D::sampleCompCubic(int c, const std::vector<double>& f, double x, double y, double z,
                                double* mnOut, double* mxOut) const {
    int t0[3], t1[3];
    double fr[3];
    hydroStencil(N, h, periodic_, c, x, y, z, t0, t1, fr);
    int id[3][4];
    double wt[3][4];
    for (int a = 0; a < 3; ++a) {
        double s = fr[a];
        wt[a][0] = -s * (s - 1.0) * (s - 2.0) / 6.0;
        wt[a][1] = (s + 1.0) * (s - 1.0) * (s - 2.0) / 2.0;
        wt[a][2] = -(s + 1.0) * s * (s - 2.0) / 2.0;
        wt[a][3] = (s + 1.0) * s * (s - 1.0) / 6.0;
        int base = t0[a] - 1;
        for (int q = 0; q < 4; ++q) {
            int t = base + q;
            if (periodic_[a]) {
                t = ((t % N[a]) + N[a]) % N[a];
            } else if (a == c) {
                t = std::clamp(t, 0, N[a]);
            } else {
                t = std::clamp(t, -1, N[a]);
            }
            id[a][q] = t;
        }
    }
    double val = 0.0, mn = 1e300, mx = -1e300;
    for (int a0 = 0; a0 < 4; ++a0)
        for (int a1 = 0; a1 < 4; ++a1)
            for (int a2 = 0; a2 < 4; ++a2) {
                double gv = f[coff(c, id[0][a0], id[1][a1], id[2][a2])];
                mn = std::min(mn, gv);
                mx = std::max(mx, gv);
                val += wt[0][a0] * wt[1][a1] * wt[2][a2] * gv;
            }
    if (mnOut) *mnOut = mn;
    if (mxOut) *mxOut = mx;
    return val;
}

void Hydro3D::sampleVelocity(double x, double y, double z, double& uu, double& vv, double& ww) const {
    uu = sampleComp(0, u, x, y, z);
    vv = sampleComp(1, v, x, y, z);
    ww = sampleComp(2, w, x, y, z);
}

static double sampleCellField(const int* N, const double* h, const bool* periodic,
                              const std::vector<double>& f, const int* cellStride,
                              double x, double y, double z) {
    double pos[3] = {x, y, z};
    int t0[3], t1[3];
    double fr[3];
    for (int a = 0; a < 3; ++a) {
        double cc = pos[a] / h[a] - 0.5;
        if (periodic[a]) {
            double fl = std::floor(cc);
            fr[a] = cc - fl;
            int t = (int)fl;
            t = ((t % N[a]) + N[a]) % N[a];
            t0[a] = t;
            t1[a] = (t + 1) % N[a];
        } else {
            cc = std::clamp(cc, 0.0, (double)N[a] - 1.0);
            int t = (int)std::floor(cc);
            if (t >= N[a] - 1) {
                t = N[a] - 2;
                fr[a] = 1.0;
            } else {
                fr[a] = cc - (double)t;
            }
            t0[a] = t;
            t1[a] = t + 1;
        }
    }
    auto g = [&](int i, int j, int k) { return f[(size_t)i * cellStride[0] + (size_t)j * cellStride[1] + (size_t)k * cellStride[2]]; };
    double c00 = g(t0[0], t0[1], t0[2]) * (1 - fr[0]) + g(t1[0], t0[1], t0[2]) * fr[0];
    double c10 = g(t0[0], t1[1], t0[2]) * (1 - fr[0]) + g(t1[0], t1[1], t0[2]) * fr[0];
    double c01 = g(t0[0], t0[1], t1[2]) * (1 - fr[0]) + g(t1[0], t0[1], t1[2]) * fr[0];
    double c11 = g(t0[0], t1[1], t1[2]) * (1 - fr[0]) + g(t1[0], t1[1], t1[2]) * fr[0];
    double c0 = c00 * (1 - fr[1]) + c10 * fr[1];
    double c1 = c01 * (1 - fr[1]) + c11 * fr[1];
    return c0 * (1 - fr[2]) + c1 * fr[2];
}

double Hydro3D::sampleTemperature(double x, double y, double z) const {
    const int cs[3] = {1, nx, nx * ny};
    return sampleCellField(N, h, periodic_, T, cs, x, y, z);
}

double Hydro3D::sampleScalar(int s, double x, double y, double z) const {
    if (s < 0 || s >= (int)scalars.size()) return 0.0;
    const int cs[3] = {1, nx, nx * ny};
    return sampleCellField(N, h, periodic_, scalars[(size_t)s].c, cs, x, y, z);
}

// ============================================================================================
// Velocity advection (semi-Lagrangian RK2 / MacCormack with min-max limiter)
// ============================================================================================
void Hydro3D::advectComponent(int c, double dt) {
    std::vector<double>& f = field(c);
    std::vector<double>& tmp = (c == 0 ? tmpU_ : (c == 1 ? tmpV_ : tmpW_));
    const std::vector<double>& old = f;
    tmp = old;

    const int a1 = (c + 1) % 3;
    const int a2 = (c + 2) % 3;
    int tLo = periodic_[c] ? 0 : ((cfg.bcMin[c] == HydroBC::Open) ? 0 : 1);
    int tHi = periodic_[c] ? (N[c] - 1) : ((cfg.bcMax[c] == HydroBC::Open) ? N[c] : (N[c] - 1));
    const bool mac = (cfg.advection == HydroAdvection::MacCormack);

    for (int q1 = 0; q1 < N[a1]; ++q1)
        for (int q2 = 0; q2 < N[a2]; ++q2)
            for (int t = tLo; t <= tHi; ++t) {
                int idx[3] = {0, 0, 0};
                idx[c] = t;
                idx[a1] = q1;
                idx[a2] = q2;
                int i = idx[0], j = idx[1], k = idx[2];
                double pos[3] = {(i + 0.5) * h[0], (j + 0.5) * h[1], (k + 0.5) * h[2]};
                pos[c] = t * h[c];
                double px = pos[0], py = pos[1], pz = pos[2];

                // RK2 midpoint backtrace.
                double u0, v0, w0;
                sampleVelocity(px, py, pz, u0, v0, w0);
                double mx = px - 0.5 * dt * u0, my = py - 0.5 * dt * v0, mz = pz - 0.5 * dt * w0;
                clampPoint(mx, my, mz);
                double u1, v1, w1;
                sampleVelocity(mx, my, mz, u1, v1, w1);
                double bx = px - dt * u1, by = py - dt * v1, bz = pz - dt * w1;
                double rawPos[3] = {bx, by, bz};
                clampPoint(bx, by, bz);

                // Open boundary face: if the departure point lies outside the domain (outflow),
                // extrapolate from the adjacent interior face (zero-gradient outflow).
                if (!periodic_[c]) {
                    double L = N[c] * h[c];
                    if (t == 0 && cfg.bcMin[c] == HydroBC::Open && rawPos[c] < 0.0) {
                        int nb[3] = {i, j, k};
                        nb[c] = 1;
                        tmp[coff(c, i, j, k)] = old[coff(c, nb[0], nb[1], nb[2])];
                        continue;
                    }
                    if (t == N[c] && cfg.bcMax[c] == HydroBC::Open && rawPos[c] > L) {
                        int nb[3] = {i, j, k};
                        nb[c] = N[c] - 1;
                        tmp[coff(c, i, j, k)] = old[coff(c, nb[0], nb[1], nb[2])];
                        continue;
                    }
                }

                double mn, mxv;
                double qhat;
                if (cfg.tricubicAdvection) {
                    qhat = sampleCompCubic(c, old, bx, by, bz, &mn, &mxv);
                } else {
                    qhat = sampleCompMinMax(c, old, bx, by, bz, mn, mxv);
                }
                double val = qhat;

                if (mac) {
                    // Reverse semi-Lagrangian step for MacCormack correction (Selle et al. 2008).
                    double fpx = px + dt * u0, fpy = py + dt * v0, fpz = pz + dt * w0;
                    clampPoint(fpx, fpy, fpz);
                    double u2, v2, w2;
                    sampleVelocity(fpx, fpy, fpz, u2, v2, w2);
                    double rx = fpx - dt * u2, ry = fpy - dt * v2, rz = fpz - dt * w2;
                    clampPoint(rx, ry, rz);
                    double qplus = cfg.tricubicAdvection ? sampleCompCubic(c, old, rx, ry, rz)
                                                         : sampleComp(c, old, rx, ry, rz);
                    double oldFace = old[coff(c, i, j, k)];
                    val = qhat + 0.5 * (oldFace - qplus);
                    // Include the face's own old value in the limiter bounds so extrema are not
                    // clipped when the departure stencil is offset (standard monotonicity guard).
                    mn = std::min(mn, oldFace);
                    mxv = std::max(mxv, oldFace);
                    val = std::clamp(val, mn, mxv);
                }
                tmp[coff(c, i, j, k)] = val;
            }
    f.swap(tmp);
    applyBoundaryComp(c);
}

void Hydro3D::advectVelocity(double dt) {
    advectComponent(0, dt);
    advectComponent(1, dt);
    advectComponent(2, dt);
}

// Conservative finite-volume MUSCL (minmod) scalar transport using MAC face velocities.
void Hydro3D::advectScalarField(std::vector<double>& f, double dt) {
    std::fill(delta_.begin(), delta_.end(), 0.0);
    for (int a = 0; a < 3; ++a) {
        const std::vector<double>& vel = field(a);
        const double ha = h[a];
        const int Na = N[a];
        const int b = (a + 1) % 3;
        const int d = (a + 2) % 3;
        const bool per = periodic_[a];

        for (int qb = 0; qb < N[b]; ++qb)
            for (int qd = 0; qd < N[d]; ++qd) {
                auto cellIdx = [&](int t, int out[3]) {
                    int tt;
                    if (per) {
                        tt = ((t % Na) + Na) % Na;
                    } else {
                        tt = std::clamp(t, 0, Na - 1);
                    }
                    out[a] = tt;
                    out[b] = qb;
                    out[d] = qd;
                };
                auto cellVal = [&](int t) -> double {
                    int id[3];
                    cellIdx(t, id);
                    return f[ic(id[0], id[1], id[2])];
                };
                auto accumCell = [&](int t, double dv) -> double& {
                    int id[3];
                    cellIdx(t, id);
                    return delta_[ic(id[0], id[1], id[2])] += dv;
                };

                if (per) {
                    for (int tf = 0; tf < Na; ++tf) {
                        int fid[3] = {0, 0, 0};
                        fid[a] = tf;
                        fid[b] = qb;
                        fid[d] = qd;
                        double vf = vel[coff(a, fid[0], fid[1], fid[2])];
                        int left = (tf - 1 + Na) % Na;
                        int right = tf;
                        double cL = cellVal(left), cR = cellVal(right);
                        double cLL = cellVal(left - 1), cRR = cellVal(right + 1);
                        double cFace;
                        if (vf >= 0.0) {
                            cFace = cL + 0.5 * minmod(cL - cLL, cR - cL);
                        } else {
                            cFace = cR - 0.5 * minmod(cR - cL, cRR - cR);
                        }
                        double flux = vf * cFace;
                        double dv = dt * flux / ha;
                        accumCell(left, -dv);
                        accumCell(right, dv);
                    }
                } else {
                    for (int tf = 0; tf <= Na; ++tf) {
                        int fid[3] = {0, 0, 0};
                        fid[a] = tf;
                        fid[b] = qb;
                        fid[d] = qd;
                        double vf = vel[coff(a, fid[0], fid[1], fid[2])];
                        if (vf == 0.0) continue;
                        if (tf == 0) {
                            // Boundary face: upwind from the adjacent interior cell.
                            double c0 = f[ic(fid[0], fid[1], fid[2])];
                            double flux = vf * c0;
                            accumCell(0, dt * flux / ha);
                        } else if (tf == Na) {
                            int id[3] = {fid[0], fid[1], fid[2]};
                            id[a] = Na - 1;
                            double cN = f[ic(id[0], id[1], id[2])];
                            double flux = vf * cN;
                            accumCell(Na - 1, -dt * flux / ha);
                        } else {
                            int left = tf - 1, right = tf;
                            double cL = cellVal(left), cR = cellVal(right);
                            double cLL = cellVal(left - 1), cRR = cellVal(right + 1);
                            // No flux through solid walls; wall normal velocity is wall velocity.
                            double cFace;
                            if (vf >= 0.0) {
                                cFace = cL + 0.5 * minmod(cL - cLL, cR - cL);
                            } else {
                                cFace = cR - 0.5 * minmod(cR - cL, cRR - cR);
                            }
                            double flux = vf * cFace;
                            double dv = dt * flux / ha;
                            accumCell(left, -dv);
                            accumCell(right, dv);
                        }
                    }
                }
            }
    }
    for (size_t q = 0; q < ncells_; ++q) f[q] += delta_[q];
}

void Hydro3D::advectScalars(double dt) {
    advectScalarField(T, dt);
    for (size_t s = 0; s < scalars.size(); ++s) advectScalarField(scalars[s].c, dt);
}

// ============================================================================================
// Diffusion: factored Crank-Nicolson ADI (molecular), tridiagonal line solves
// ============================================================================================
Hydro3D::AxisInfo Hydro3D::axisInfo(int c, int a) const {
    AxisInfo ai;
    ai.N = N[a];
    ai.periodic = periodic_[a];
    ai.normal = (a == c);
    ai.bcMin = cfg.bcMin[a];
    ai.bcMax = cfg.bcMax[a];
    ai.wMin = cfg.wallVel[2 * a][c];
    ai.wMax = cfg.wallVel[2 * a + 1][c];
    ai.len = ai.normal ? N[a] + 1 : N[a];
    if (ai.normal) {
        if (ai.periodic) {
            ai.lo = 0;
            ai.hi = N[a] - 1;
        } else {
            ai.lo = (ai.bcMin == HydroBC::Open) ? 0 : 1;
            ai.hi = (ai.bcMax == HydroBC::Open) ? N[a] : N[a] - 1;
        }
    } else {
        ai.lo = 0;
        ai.hi = N[a] - 1;
    }
    return ai;
}

void Hydro3D::normalRange(int c, int& lo, int& hi) const {
    if (periodic_[c]) {
        lo = 0;
        hi = N[c] - 1;
    } else {
        lo = (cfg.bcMin[c] == HydroBC::Open) ? 0 : 1;
        hi = (cfg.bcMax[c] == HydroBC::Open) ? N[c] : N[c] - 1;
    }
}

// Computes L_a src (one-directional Laplacian including BCs) into dst (same layout as comp c).
// Only active entries are updated (normal-axis solid boundary faces and the periodic duplicate
// face are left untouched, so intermediate ADI stages never perturb Dirichlet wall values).
void Hydro3D::computeLComp(int c, int a, const std::vector<double>& src,
                           std::vector<double>& dst) const {
    std::fill(dst.begin(), dst.begin() + src.size(), 0.0);
    AxisInfo ai = axisInfo(c, a);
    const double invh2 = 1.0 / (h[a] * h[a]);
    const ptrdiff_t sa = stride_[c][a];
    const size_t base = base_[c];
    const int Na = ai.N;

    if (a != c) {
        // Tangential (cell-centred) sweep: restrict normal-axis index to its active range.
        int nLo, nHi;
        normalRange(c, nLo, nHi);
        const int r = 3 - a - c; // remaining axis
        const ptrdiff_t sr = stride_[c][r];
        for (int n = nLo; n <= nHi; ++n)
            for (int q = 0; q < N[r]; ++q) {
                const size_t off0 = base + (size_t)n * (size_t)stride_[c][c] + (size_t)q * (size_t)sr;
                if (ai.periodic) {
                    for (int t = 0; t < Na; ++t) {
                        double x = src[off0 + (size_t)t * sa];
                        double xl = src[off0 + (size_t)((t - 1 + Na) % Na) * sa];
                        double xr = src[off0 + (size_t)((t + 1) % Na) * sa];
                        dst[off0 + (size_t)t * sa] = (xl - 2.0 * x + xr) * invh2;
                    }
                } else {
                    for (int t = 0; t < Na; ++t) {
                        double x = src[off0 + (size_t)t * sa];
                        if (t == 0) {
                            double x1 = src[off0 + (size_t)1 * sa];
                            if (ai.bcMin == HydroBC::SolidNoSlip)
                                dst[off0] = ((4.0 / 3.0) * x1 - 4.0 * x + (8.0 / 3.0) * ai.wMin) * invh2;
                            else
                                dst[off0] = (x1 - x) * invh2;
                        } else if (t == Na - 1) {
                            double xm = src[off0 + (size_t)(Na - 2) * sa];
                            if (ai.bcMax == HydroBC::SolidNoSlip)
                                dst[off0 + (size_t)t * sa] =
                                    ((4.0 / 3.0) * xm - 4.0 * x + (8.0 / 3.0) * ai.wMax) * invh2;
                            else
                                dst[off0 + (size_t)t * sa] = (xm - x) * invh2;
                        } else {
                            double xl = src[off0 + (size_t)(t - 1) * sa];
                            double xr = src[off0 + (size_t)(t + 1) * sa];
                            dst[off0 + (size_t)t * sa] = (xl - 2.0 * x + xr) * invh2;
                        }
                    }
                }
            }
        return;
    }

    // Normal-axis sweep: lines span faces 0..N[c]; the other two axes are cell-centred.
    const int a1 = (c + 1) % 3, a2 = (c + 2) % 3;
    const ptrdiff_t s1 = stride_[c][a1], s2 = stride_[c][a2];
    for (int q1 = 0; q1 < N[a1]; ++q1)
        for (int q2 = 0; q2 < N[a2]; ++q2) {
            const size_t off0 = base + (size_t)q1 * (size_t)s1 + (size_t)q2 * (size_t)s2;
            if (ai.periodic) {
                for (int t = 0; t < Na; ++t) {
                    double x = src[off0 + (size_t)t * sa];
                    double xl = src[off0 + (size_t)((t - 1 + Na) % Na) * sa];
                    double xr = src[off0 + (size_t)((t + 1) % Na) * sa];
                    dst[off0 + (size_t)t * sa] = (xl - 2.0 * x + xr) * invh2;
                }
                double x = src[off0 + (size_t)Na * sa];
                double xl = src[off0 + (size_t)(Na - 1) * sa];
                double xr = src[off0 + (size_t)((Na + 1) % Na) * sa];
                dst[off0 + (size_t)Na * sa] = (xl - 2.0 * x + xr) * invh2;
            } else {
                bool openMin = (ai.bcMin == HydroBC::Open);
                bool openMax = (ai.bcMax == HydroBC::Open);
                if (openMin) {
                    double x0 = src[off0], x1 = src[off0 + (size_t)sa];
                    dst[off0] = (2.0 * x1 - 2.0 * x0) * invh2;
                }
                if (openMax) {
                    double xN = src[off0 + (size_t)Na * sa];
                    double xm = src[off0 + (size_t)(Na - 1) * sa];
                    dst[off0 + (size_t)Na * sa] = (2.0 * xm - 2.0 * xN) * invh2;
                }
                for (int t = 1; t <= Na - 1; ++t) {
                    double xl = src[off0 + (size_t)(t - 1) * sa];
                    double x = src[off0 + (size_t)t * sa];
                    double xr = src[off0 + (size_t)(t + 1) * sa];
                    dst[off0 + (size_t)t * sa] = (xl - 2.0 * x + xr) * invh2;
                }
            }
        }
}

void Hydro3D::solveImplicitComp(int c, int a, double alpha, const std::vector<double>& in,
                                std::vector<double>& out) const {
    const size_t sz = field(c).size();
    std::copy(in.begin(), in.begin() + sz, out.begin());
    AxisInfo ai = axisInfo(c, a);
    const int n = ai.hi - ai.lo + 1;
    if (n <= 0) return;
    const double invh2 = 1.0 / (h[a] * h[a]);
    const double Al = alpha * invh2;

    std::vector<double> low(n, 0.0), diag(n, 0.0), up(n, 0.0), aff(n, 0.0);
    bool leftKnown = false, rightKnown = false;
    const bool tangentialSweep = (a != c);

    if (ai.periodic) {
        for (int q = 0; q < n; ++q) {
            diag[q] = 1.0 + 2.0 * Al;
            low[q] = -Al;
            up[q] = -Al;
        }
    } else if (ai.normal) {
        bool openMin = (ai.bcMin == HydroBC::Open);
        bool openMax = (ai.bcMax == HydroBC::Open);
        for (int q = 0; q < n; ++q) {
            int t = ai.lo + q;
            if (t == 0) {
                diag[q] = 1.0 + 2.0 * Al;
                if (q + 1 < n) up[q] = -2.0 * Al;
            } else if (t == ai.N) {
                diag[q] = 1.0 + 2.0 * Al;
                if (q - 1 >= 0) low[q] = -2.0 * Al;
            } else {
                diag[q] = 1.0 + 2.0 * Al;
                if (q - 1 >= 0) low[q] = -Al;
                if (q + 1 < n) up[q] = -Al;
            }
        }
        if (!openMin && ai.lo == 1) leftKnown = true;
        if (!openMax && ai.hi == ai.N - 1) rightKnown = true;
    } else {
        for (int q = 0; q < n; ++q) {
            if (q == 0) {
                if (ai.bcMin == HydroBC::SolidNoSlip) {
                    diag[q] = 1.0 + 4.0 * Al;
                    if (q + 1 < n) up[q] = -(4.0 / 3.0) * Al;
                    aff[q] = (8.0 / 3.0) * Al * ai.wMin;
                } else {
                    diag[q] = 1.0 + Al;
                    if (q + 1 < n) up[q] = -Al;
                }
            } else if (q == n - 1) {
                if (ai.bcMax == HydroBC::SolidNoSlip) {
                    diag[q] = 1.0 + 4.0 * Al;
                    if (q - 1 >= 0) low[q] = -(4.0 / 3.0) * Al;
                    aff[q] = (8.0 / 3.0) * Al * ai.wMax;
                } else {
                    diag[q] = 1.0 + Al;
                    if (q - 1 >= 0) low[q] = -Al;
                }
            } else {
                diag[q] = 1.0 + 2.0 * Al;
                low[q] = -Al;
                up[q] = -Al;
            }
        }
    }

    std::vector<double> rel(n), sol(n), cp(n), dp(n), cyc(8 * n + 8);
    const ptrdiff_t sa = stride_[c][a];
    auto solveOneLine = [&](size_t off0) {
        for (int q = 0; q < n; ++q) rel[q] = in[off0 + (size_t)(ai.lo + q) * (size_t)sa] + aff[q];
        if (leftKnown) rel[0] += Al * in[off0];
        if (rightKnown) rel[n - 1] += Al * in[off0 + (size_t)ai.N * (size_t)sa];
        if (ai.periodic)
            cyclicSolve(n, low.data(), diag.data(), up.data(), rel.data(), sol.data(), cyc.data());
        else
            thomasSolve(n, low.data(), diag.data(), up.data(), rel.data(), sol.data(), cp.data(), dp.data());
        for (int q = 0; q < n; ++q) out[off0 + (size_t)(ai.lo + q) * (size_t)sa] = sol[q];
        if (ai.periodic && ai.normal) out[off0 + (size_t)ai.N * (size_t)sa] = out[off0];
    };

    const size_t base = base_[c];
    if (tangentialSweep) {
        int nLo, nHi;
        normalRange(c, nLo, nHi);
        const int r = 3 - a - c;
        const ptrdiff_t sr = stride_[c][r], scn = stride_[c][c];
        for (int nn = nLo; nn <= nHi; ++nn)
            for (int q = 0; q < N[r]; ++q) {
                const size_t off0 = base + (size_t)nn * (size_t)scn + (size_t)q * (size_t)sr;
                solveOneLine(off0);
            }
    } else {
        const int a1 = (c + 1) % 3, a2 = (c + 2) % 3;
        const ptrdiff_t s1 = stride_[c][a1], s2 = stride_[c][a2];
        for (int q1 = 0; q1 < N[a1]; ++q1)
            for (int q2 = 0; q2 < N[a2]; ++q2) solveOneLine(base + (size_t)q1 * (size_t)s1 + (size_t)q2 * (size_t)s2);
    }
}

void Hydro3D::diffuseComponent(int c, double nu, double dt, const std::vector<double>* forceAccel) {
    if (dt <= 0.0) return;
    std::vector<double>& f = field(c);
    std::vector<double>& tmp = (c == 0 ? tmpU_ : (c == 1 ? tmpV_ : tmpW_));
    const size_t sz = f.size();
    if (nu <= 0.0) {
        // No molecular diffusion: body force enters as a plain explicit acceleration.
        if (forceAccel) {
            for (size_t q = 0; q < sz; ++q) f[q] += dt * (*forceAccel)[q];
            applyBoundaryComp(c);
        }
        return;
    }
    const double alpha = 0.5 * nu * dt;
    tmp.assign(f.begin(), f.begin() + sz);

    // Explicit factor (I + a Dx)(I + a Dy)(I + a Dz) applied right-to-left: z, y, x.
    for (int ai = 2; ai >= 0; --ai) {
        computeLComp(c, ai, tmp, workB_);
        for (size_t q = 0; q < sz; ++q) tmp[q] += alpha * workB_[q];
    }
    // Crank-Nicolson body force term: (I - aL) u^{n+1} = (I + aL) u^n + dt F, which makes
    // stationary force-balanced states (e.g. Poiseuille) exact fixed points of the splitting.
    if (forceAccel) {
        for (size_t q = 0; q < sz; ++q) tmp[q] += dt * (*forceAccel)[q];
    }
    // Implicit factor (I - a Dx)^-1 (I - a Dy)^-1 (I - a Dz)^-1.
    solveImplicitComp(c, 0, alpha, tmp, workA_);
    solveImplicitComp(c, 1, alpha, workA_, workB_);
    solveImplicitComp(c, 2, alpha, workB_, f);
    applyBoundaryComp(c);
}

void Hydro3D::diffuseCellField(std::vector<double>& f, double D, double dt) {
    if (D <= 0.0 || dt <= 0.0) return;
    const double alpha = 0.5 * D * dt;
    const size_t sc[3] = {1, (size_t)nx, (size_t)nx * (size_t)ny};
    const size_t nc = ncells_;

    auto applyLCell = [&](int a, const std::vector<double>& src, std::vector<double>& dst) {
        std::fill(dst.begin(), dst.begin() + nc, 0.0);
        const double invh2 = 1.0 / (h[a] * h[a]);
        const int Na = N[a];
        const int b = (a + 1) % 3;
        const int d = (a + 2) % 3;
        for (int qb = 0; qb < N[b]; ++qb)
            for (int qd = 0; qd < N[d]; ++qd) {
                const size_t off0 = (size_t)qb * sc[b] + (size_t)qd * sc[d];
                if (periodic_[a]) {
                    for (int t = 0; t < Na; ++t) {
                        double x = src[off0 + (size_t)t * sc[a]];
                        double xl = src[off0 + (size_t)((t - 1 + Na) % Na) * sc[a]];
                        double xr = src[off0 + (size_t)((t + 1) % Na) * sc[a]];
                        dst[off0 + (size_t)t * sc[a]] = (xl - 2.0 * x + xr) * invh2;
                    }
                } else {
                    for (int t = 0; t < Na; ++t) {
                        double x = src[off0 + (size_t)t * sc[a]];
                        double xl = (t > 0) ? src[off0 + (size_t)(t - 1) * sc[a]] : x;
                        double xr = (t < Na - 1) ? src[off0 + (size_t)(t + 1) * sc[a]] : x;
                        dst[off0 + (size_t)t * sc[a]] = (xl - 2.0 * x + xr) * invh2;
                    }
                }
            }
    };

    auto solveCellAxis = [&](int a, const std::vector<double>& in, std::vector<double>& out) {
        std::copy(in.begin(), in.begin() + nc, out.begin());
        const double invh2 = 1.0 / (h[a] * h[a]);
        const double Al = alpha * invh2;
        const int n = N[a];
        std::vector<double> low(n, 0.0), diag(n, 0.0), up(n, 0.0);
        if (periodic_[a]) {
            for (int q = 0; q < n; ++q) {
                diag[q] = 1.0 + 2.0 * Al;
                low[q] = -Al;
                up[q] = -Al;
            }
        } else {
            for (int q = 0; q < n; ++q) {
                if (q == 0) {
                    diag[q] = 1.0 + Al;
                    up[q] = -Al;
                } else if (q == n - 1) {
                    diag[q] = 1.0 + Al;
                    low[q] = -Al;
                } else {
                    diag[q] = 1.0 + 2.0 * Al;
                    low[q] = -Al;
                    up[q] = -Al;
                }
            }
        }
        const int b = (a + 1) % 3;
        const int d = (a + 2) % 3;
        std::vector<double> rel(n), sol(n), cp(n), dp(n), cyc(8 * n + 8);
        for (int qb = 0; qb < N[b]; ++qb)
            for (int qd = 0; qd < N[d]; ++qd) {
                const size_t off0 = (size_t)qb * sc[b] + (size_t)qd * sc[d];
                for (int q = 0; q < n; ++q) rel[q] = in[off0 + (size_t)q * sc[a]];
                if (periodic_[a])
                    cyclicSolve(n, low.data(), diag.data(), up.data(), rel.data(), sol.data(), cyc.data());
                else
                    thomasSolve(n, low.data(), diag.data(), up.data(), rel.data(), sol.data(), cp.data(), dp.data());
                for (int q = 0; q < n; ++q) out[off0 + (size_t)q * sc[a]] = sol[q];
            }
    };

    std::vector<double> v0(nc), v1(nc), v2(nc);
    std::copy(f.begin(), f.begin() + nc, v0.begin());
    for (int ai = 2; ai >= 0; --ai) {
        applyLCell(ai, v0, v1);
        for (size_t q = 0; q < nc; ++q) v0[q] += alpha * v1[q];
    }
    solveCellAxis(0, v0, v1);
    solveCellAxis(1, v1, v2);
    solveCellAxis(2, v2, f);
}

void Hydro3D::diffuseScalars(double dt) {
    diffuseCellField(T, cfg.kappaT, dt);
    for (size_t s = 0; s < scalars.size(); ++s)
        diffuseCellField(scalars[s].c, scalars[s].diffusivity, dt);
}

// ============================================================================================
// Smagorinsky large-eddy closure (standard model: nu_t = (Cs Delta)^2 |S|, Lilly 1992)
// ============================================================================================
void Hydro3D::computeEddyViscosityInternal(std::vector<double>& nuT) const {
    nuT.assign(ncells_, 0.0);
    if (!cfg.smagorinsky) return;
    const double delta = std::cbrt(h[0] * h[1] * h[2]);
    const double csd = cfg.smagorinskyCs * delta;
    const double cs2 = csd * csd;
    const double dx = h[0], dy = h[1], dz = h[2];
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                // All nine velocity gradients are centred at the cell centre (i+1/2,j+1/2,k+1/2).
                // Cross derivatives use central differences between neighbour cell centres (ghost
                // layers supply the wall/periodic values) averaged over the two staggered faces
                // whose midpoint is the cell centre.
                double du_dx = (U(i + 1, j, k) - U(i, j, k)) / dx;
                double dv_dy = (V(i, j + 1, k) - V(i, j, k)) / dy;
                double dw_dz = (W(i, j, k + 1) - W(i, j, k)) / dz;
                double du_dy = 0.5 * ((U(i, j + 1, k) - U(i, j - 1, k)) +
                                      (U(i + 1, j + 1, k) - U(i + 1, j - 1, k))) / (2.0 * dy);
                double du_dz = 0.5 * ((U(i, j, k + 1) - U(i, j, k - 1)) +
                                      (U(i + 1, j, k + 1) - U(i + 1, j, k - 1))) / (2.0 * dz);
                double dv_dx = 0.5 * ((V(i + 1, j, k) - V(i - 1, j, k)) +
                                      (V(i + 1, j + 1, k) - V(i - 1, j + 1, k))) / (2.0 * dx);
                double dv_dz = 0.5 * ((V(i, j, k + 1) - V(i, j, k - 1)) +
                                      (V(i, j + 1, k + 1) - V(i, j + 1, k - 1))) / (2.0 * dz);
                double dw_dx = 0.5 * ((W(i + 1, j, k) - W(i - 1, j, k)) +
                                      (W(i + 1, j, k + 1) - W(i - 1, j, k + 1))) / (2.0 * dx);
                double dw_dy = 0.5 * ((W(i, j + 1, k) - W(i, j - 1, k)) +
                                      (W(i, j + 1, k + 1) - W(i, j - 1, k + 1))) / (2.0 * dy);
                double Sxx = du_dx, Syy = dv_dy, Szz = dw_dz;
                double Sxy = 0.5 * (du_dy + dv_dx);
                double Sxz = 0.5 * (du_dz + dw_dx);
                double Syz = 0.5 * (dv_dz + dw_dy);
                double S2 = 2.0 * (Sxx * Sxx + Syy * Syy + Szz * Szz + 2.0 * (Sxy * Sxy + Sxz * Sxz + Syz * Syz));
                nuT[ic(i, j, k)] = cs2 * std::sqrt(std::max(S2, 0.0));
            }
}

void Hydro3D::computeEddyViscosity(std::vector<double>& nuT) const {
    computeEddyViscosityInternal(nuT);
}

// Face-averaged eddy viscosity for component c at face (i,j,k).
static double nuFaceValue(const std::vector<double>& nuT, const int* N, const bool* periodic, int nx,
                          int ny, int c, int i, int j, int k) {
    int t = (c == 0) ? i : (c == 1 ? j : k);
    int Nc = N[c];
    auto cellAt = [&](int tt) -> double {
        int id[3] = {i, j, k};
        id[c] = tt;
        return nuT[((size_t)id[2] * ny + (size_t)id[1]) * nx + (size_t)id[0]];
    };
    if (periodic[c]) {
        int a = (t - 1 + Nc) % Nc;
        int b = t % Nc;
        return 0.5 * (cellAt(a) + cellAt(b));
    }
    if (t == 0) return cellAt(0);
    if (t == Nc) return cellAt(Nc - 1);
    return 0.5 * (cellAt(t - 1) + cellAt(t));
}

// Explicit turbulent diffusion div(nu_t grad u_c) at active faces of component c.
void Hydro3D::sgsDiffusionComp(int c, const std::vector<double>& nuT, const std::vector<double>& src,
                               std::vector<double>& out) const {
    const size_t sz = src.size();
    if (out.size() < sz) out.resize(sz);
    std::fill(out.begin(), out.begin() + sz, 0.0);
    if (nuT.empty()) return;
    const int a1 = (c + 1) % 3;
    const int a2 = (c + 2) % 3;
    int tLo = periodic_[c] ? 0 : 1;
    int tHi = N[c] - 1;

    auto nuAt = [&](int i, int j, int k) { return nuFaceValue(nuT, N, periodic_, nx, ny, c, i, j, k); };

    for (int q1 = 0; q1 < N[a1]; ++q1)
        for (int q2 = 0; q2 < N[a2]; ++q2)
            for (int t = tLo; t <= tHi; ++t) {
                int idx[3] = {0, 0, 0};
                idx[c] = t;
                idx[a1] = q1;
                idx[a2] = q2;
                int i = idx[0], j = idx[1], k = idx[2];
                double cur = src[coff(c, i, j, k)];
                double sum = 0.0;

                // Normal direction.
                {
                    double inv2 = 1.0 / (h[c] * h[c]);
                    int e[3] = {i, j, k}, w[3] = {i, j, k};
                    double nuE, nuW;
                    if (periodic_[c]) {
                        e[c] = (t + 1) % N[c];
                        w[c] = (t - 1 + N[c]) % N[c];
                        nuE = nuAt(e[0], e[1], e[2]);
                        nuW = nuAt(i, j, k);
                    } else {
                        e[c] = t + 1;
                        w[c] = t - 1;
                        nuE = nuAt(e[0], e[1], e[2]);
                        nuW = nuAt(i, j, k);
                    }
                    sum += (nuE * (src[coff(c, e[0], e[1], e[2])] - cur) -
                            nuW * (cur - src[coff(c, w[0], w[1], w[2])])) * inv2;
                }
                // Tangential directions.
                for (int pass = 0; pass < 2; ++pass) {
                    int aa = (pass == 0) ? a1 : a2;
                    double inv2 = 1.0 / (h[aa] * h[aa]);
                    int q = idx[aa];
                    double nuCur = nuAt(i, j, k);
                    double gradUp, gradDn, nuUp, nuDn;
                    if (periodic_[aa]) {
                        int up[3] = {i, j, k};
                        up[aa] = (q + 1) % N[aa];
                        int dn[3] = {i, j, k};
                        dn[aa] = (q - 1 + N[aa]) % N[aa];
                        gradUp = src[coff(c, up[0], up[1], up[2])] - cur;
                        gradDn = cur - src[coff(c, dn[0], dn[1], dn[2])];
                        nuUp = 0.5 * (nuCur + nuAt(up[0], up[1], up[2]));
                        nuDn = 0.5 * (nuCur + nuAt(dn[0], dn[1], dn[2]));
                    } else {
                        if (q + 1 < N[aa]) {
                            int up[3] = {i, j, k};
                            up[aa] = q + 1;
                            gradUp = src[coff(c, up[0], up[1], up[2])] - cur;
                            nuUp = 0.5 * (nuCur + nuAt(up[0], up[1], up[2]));
                        } else {
                            int gh[3] = {i, j, k};
                            gh[aa] = N[aa];
                            gradUp = src[coff(c, gh[0], gh[1], gh[2])] - cur;
                            nuUp = nuCur;
                        }
                        if (q > 0) {
                            int dn[3] = {i, j, k};
                            dn[aa] = q - 1;
                            gradDn = cur - src[coff(c, dn[0], dn[1], dn[2])];
                            nuDn = 0.5 * (nuCur + nuAt(dn[0], dn[1], dn[2]));
                        } else {
                            int gh[3] = {i, j, k};
                            gh[aa] = -1;
                            gradDn = cur - src[coff(c, gh[0], gh[1], gh[2])];
                            nuDn = nuCur;
                        }
                    }
                    sum += (nuUp * gradUp - nuDn * gradDn) * inv2;
                }
                out[coff(c, i, j, k)] = sum;
            }
    if (periodic_[c]) {
        // Duplicate normal face N mirrors face 0.
        for (int q1 = 0; q1 < N[a1]; ++q1)
            for (int q2 = 0; q2 < N[a2]; ++q2) {
                int id0[3] = {0, 0, 0}, idN[3] = {0, 0, 0};
                id0[c] = 0;
                idN[c] = N[c];
                id0[a1] = idN[a1] = q1;
                id0[a2] = idN[a2] = q2;
                out[coff(c, idN[0], idN[1], idN[2])] = out[coff(c, id0[0], id0[1], id0[2])];
            }
    }
}

// Explicit cell-centred diffusion div(coef grad f) with zero-flux walls / periodic wrap.
void Hydro3D::sgsDiffusionCell(const std::vector<double>& coef, const std::vector<double>& src,
                               std::vector<double>& out) const {
    out.assign(ncells_, 0.0);
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                const size_t cc = ic(i, j, k);
                const double cur = src[cc];
                double sum = 0.0;
                const int id[3] = {i, j, k};
                for (int a = 0; a < 3; ++a) {
                    const double inv2 = 1.0 / (h[a] * h[a]);
                    int ip[3] = {i, j, k}, im[3] = {i, j, k};
                    double cp, cm, fp, fm;
                    if (periodic_[a]) {
                        ip[a] = (id[a] + 1) % N[a];
                        im[a] = (id[a] - 1 + N[a]) % N[a];
                        cp = coef[ic(ip[0], ip[1], ip[2])];
                        cm = coef[ic(im[0], im[1], im[2])];
                        fp = src[ic(ip[0], ip[1], ip[2])];
                        fm = src[ic(im[0], im[1], im[2])];
                        double cf = coef[cc];
                        sum += ((0.5 * (cf + cp) * (fp - cur)) - (0.5 * (cf + cm) * (cur - fm))) * inv2;
                    } else {
                        double c0 = coef[cc];
                        double fluxP = 0.0, fluxM = 0.0;
                        if (id[a] + 1 < N[a]) {
                            ip[a] = id[a] + 1;
                            cp = coef[ic(ip[0], ip[1], ip[2])];
                            fp = src[ic(ip[0], ip[1], ip[2])];
                            fluxP = 0.5 * (c0 + cp) * (fp - cur);
                        }
                        if (id[a] > 0) {
                            im[a] = id[a] - 1;
                            cm = coef[ic(im[0], im[1], im[2])];
                            fm = src[ic(im[0], im[1], im[2])];
                            fluxM = 0.5 * (c0 + cm) * (cur - fm);
                        }
                        sum += (fluxP - fluxM) * inv2;
                    }
                }
                out[cc] = sum;
            }
}

void Hydro3D::applySmagorinsky(double dt) {
    if (!cfg.smagorinsky || dt <= 0.0) return;
    computeEddyViscosityInternal(nuT_);
    double numax = 0.0;
    for (double v : nuT_) numax = std::max(numax, v);
    maxEddyViscositySeen = std::max(maxEddyViscositySeen, numax);
    if (numax <= 0.0) return;

    double prt = (cfg.turbulentPrandtl > 1e-6) ? cfg.turbulentPrandtl : 1e-6;
    double Dmax = numax / prt;
    double dmax = std::max(numax, Dmax);
    double hmin = std::min(h[0], std::min(h[1], h[2]));
    // Explicit Euler diffusion stability: dt <= h^2 / (6 D). Use viscosityCfl (< 1/6) for margin.
    double dtTarget = cfg.viscosityCfl * hmin * hmin / dmax;
    int nsub = 1;
    if (dtTarget > 0.0) nsub = (int)std::ceil(dt / dtTarget);
    if (nsub < 1) nsub = 1;
    if (nsub > 100000) nsub = 100000;
    double dts = dt / (double)nsub;

    std::vector<double> coef;
    if (prt > 0.0) {
        coef.resize(ncells_);
        for (size_t q = 0; q < ncells_; ++q) coef[q] = nuT_[q] / prt;
    }
    std::vector<double> outScalar;

    for (int s = 0; s < nsub; ++s) {
        for (int c = 0; c < 3; ++c) {
            std::vector<double>& fc = field(c);
            sgsDiffusionComp(c, nuT_, fc, workB_);
            const size_t sz = fc.size();
            for (size_t q = 0; q < sz; ++q) fc[q] += dts * workB_[q];
        }
        if (prt > 0.0 && cfg.turbulentPrandtl > 0.0) {
            sgsDiffusionCell(coef, T, outScalar);
            for (size_t q = 0; q < ncells_; ++q) T[q] += dts * outScalar[q];
            for (size_t si = 0; si < scalars.size(); ++si) {
                std::vector<double>& cs = scalars[si].c;
                sgsDiffusionCell(coef, cs, outScalar);
                for (size_t q = 0; q < ncells_; ++q) cs[q] += dts * outScalar[q];
            }
        }
        applyBoundary();
    }
}

// ============================================================================================
// Body forces: Boussinesq buoyancy / constant acceleration / drag / wind / Coriolis
// ============================================================================================
double Hydro3D::buoyancyAtCell(int i, int j, int k) const {
    if (!cfg.enableBuoyancy) return 0.0;
    size_t cc = ic(i, j, k);
    double B = cfg.betaT * (T[cc] - cfg.T0);
    for (size_t s = 0; s < scalars.size(); ++s)
        B += scalars[s].buoyancy * (scalars[s].c[cc] - scalars[s].refValue);
    return B;
}

void Hydro3D::applyCoriolis(double dt) {
    if (!cfg.enableCoriolis) return;
    const double ox = cfg.coriolisOmega[0], oy = cfg.coriolisOmega[1], oz = cfg.coriolisOmega[2];
    const double om = std::sqrt(ox * ox + oy * oy + oz * oz);
    if (om <= 0.0 || dt <= 0.0) return;
    // Exact rotation of the local velocity vector by angle |rotVec| about axis rotVec/|rotVec|,
    // with rotVec = -2 Omega dt, i.e. du/dt = -2 Omega x u.
    const double rx = -2.0 * ox * dt, ry = -2.0 * oy * dt, rz = -2.0 * oz * dt;
    const double ang = std::sqrt(rx * rx + ry * ry + rz * rz);
    if (ang < 1e-300) return;
    const double kx = rx / ang, ky = ry / ang, kz = rz / ang;
    const double cs = std::cos(ang), sn = std::sin(ang), omc = 1.0 - cs;

    tmpU_ = u;
    tmpV_ = v;
    tmpW_ = w;

    for (int c = 0; c < 3; ++c) {
        const int a1 = (c + 1) % 3;
        const int a2 = (c + 2) % 3;
        int tLo = periodic_[c] ? 0 : ((cfg.bcMin[c] == HydroBC::Open) ? 0 : 1);
        int tHi = periodic_[c] ? (N[c] - 1) : ((cfg.bcMax[c] == HydroBC::Open) ? N[c] : (N[c] - 1));
        for (int q1 = 0; q1 < N[a1]; ++q1)
            for (int q2 = 0; q2 < N[a2]; ++q2)
                for (int t = tLo; t <= tHi; ++t) {
                    double pos[3];
                    pos[c] = t * h[c];
                    pos[a1] = (q1 + 0.5) * h[a1];
                    pos[a2] = (q2 + 0.5) * h[a2];
                    double uu, vv, ww;
                    sampleVelocity(pos[0], pos[1], pos[2], uu, vv, ww);
                    double kv = kx * uu + ky * vv + kz * ww;
                    double cx = ky * ww - kz * vv;
                    double cy = kz * uu - kx * ww;
                    double cz = kx * vv - ky * uu;
                    double ru = uu * cs + cx * sn + kx * kv * omc;
                    double rv = vv * cs + cy * sn + ky * kv * omc;
                    double rw = ww * cs + cz * sn + kz * kv * omc;
                    int id[3];
                    id[c] = t;
                    id[a1] = q1;
                    id[a2] = q2;
                    size_t o = coff(c, id[0], id[1], id[2]);
                    if (c == 0) tmpU_[o] = ru;
                    else if (c == 1) tmpV_[o] = rv;
                    else tmpW_[o] = rw;
                }
    }
    u.swap(tmpU_);
    v.swap(tmpV_);
    w.swap(tmpW_);
    applyBoundary();
}

void Hydro3D::computeBodyForces(int c, std::vector<double>& accel) const {
    std::fill(accel.begin(), accel.end(), 0.0);
    const std::vector<double>& fc = field(c);
    const int a1 = (c + 1) % 3;
    const int a2 = (c + 2) % 3;
    int tLo = periodic_[c] ? 0 : 1;
    int tHi = N[c] - 1;
    for (int q1 = 0; q1 < N[a1]; ++q1)
        for (int q2 = 0; q2 < N[a2]; ++q2)
            for (int t = tLo; t <= tHi; ++t) {
                int id[3];
                id[c] = t;
                id[a1] = q1;
                id[a2] = q2;
                size_t o = coff(c, id[0], id[1], id[2]);
                double B = 0.0;
                if (cfg.enableBuoyancy) {
                    int cl[3] = {id[0], id[1], id[2]}, cr[3] = {id[0], id[1], id[2]};
                    if (periodic_[c]) {
                        cl[c] = (t - 1 + N[c]) % N[c];
                        cr[c] = t;
                    } else {
                        cl[c] = t - 1;
                        cr[c] = t;
                    }
                    B = 0.5 * (buoyancyAtCell(cl[0], cl[1], cl[2]) +
                               buoyancyAtCell(cr[0], cr[1], cr[2]));
                }
                double vel = fc[o];
                double a = 0.0;
                if (cfg.enableBuoyancy) a += -B * cfg.gravity[c];
                a += cfg.bodyAccel[c];
                a -= cfg.dragCoeff * vel;
                if (cfg.enableWind && cfg.windDrag > 0.0) a += cfg.windDrag * (cfg.windVel[c] - vel);
                accel[o] = a;
            }

    // Surface wind stress on the top y layer (y is vertical). tau = rhoAir Cd |Urel| Urel,
    // acceleration = tau / (rho0 * dy).
    if (cfg.enableWind && cfg.windStress > 0.0 && (c == 0 || c == 2)) {
        const double Cd = cfg.windStress;
        const int jTop = ny - 1;
        if (c == 0) {
            int iLo = periodic_[0] ? 0 : 1;
            for (int k = 0; k < nz; ++k)
                for (int i = iLo; i <= nx - 1; ++i) {
                    double pos[3] = {i * h[0], (jTop + 0.5) * h[1], (k + 0.5) * h[2]};
                    double uu, vv, ww;
                    sampleVelocity(pos[0], pos[1], pos[2], uu, vv, ww);
                    double ru = cfg.windVel[0] - uu, rw = cfg.windVel[2] - ww;
                    double mag = std::sqrt(ru * ru + rw * rw);
                    double tau = cfg.rhoAir * Cd * mag * ru;
                    accel[coff(0, i, jTop, k)] += tau / (cfg.rho0 * h[1]);
                }
        } else {
            int kLo = periodic_[2] ? 0 : 1;
            for (int i = 0; i < nx; ++i)
                for (int k = kLo; k <= nz - 1; ++k) {
                    double pos[3] = {(i + 0.5) * h[0], (jTop + 0.5) * h[1], k * h[2]};
                    double uu, vv, ww;
                    sampleVelocity(pos[0], pos[1], pos[2], uu, vv, ww);
                    double ru = cfg.windVel[0] - uu, rw = cfg.windVel[2] - ww;
                    double mag = std::sqrt(ru * ru + rw * rw);
                    double tau = cfg.rhoAir * Cd * mag * rw;
                    accel[coff(2, i, jTop, k)] += tau / (cfg.rho0 * h[1]);
                }
        }
    }
}

// ============================================================================================
// Pressure projection (3D Poisson: PCG with Jacobi preconditioner, or SOR)
// ============================================================================================
void Hydro3D::computeDivergence(std::vector<double>& div) const {
    div.resize(ncells_);
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                double du = (U(i + 1, j, k) - U(i, j, k)) / h[0];
                double dv = (V(i, j + 1, k) - V(i, j, k)) / h[1];
                double dw = (W(i, j, k + 1) - W(i, j, k)) / h[2];
                div[ic(i, j, k)] = du + dv + dw;
            }
}

void Hydro3D::computePoissonRHS(double dt, std::vector<double>& b) {
    computeDivergence(div_);
    b.resize(ncells_);
    double scale = -cfg.rho0 / dt;
    for (size_t q = 0; q < ncells_; ++q) b[q] = scale * div_[q];
    if (!hasOpen_) {
        // Closed / periodic domain: the Laplacian has a constant nullspace, so the discrete
        // compatibility condition sum(b) = 0 is enforced explicitly (removes telescoping roundoff).
        double mean = 0.0;
        for (double v : b) mean += v;
        mean /= (double)ncells_;
        for (double& v : b) v -= mean;
    }
}

void Hydro3D::applyPoissonA(const std::vector<double>& x, std::vector<double>& y) const {
    const double i2x = 1.0 / (h[0] * h[0]);
    const double i2y = 1.0 / (h[1] * h[1]);
    const double i2z = 1.0 / (h[2] * h[2]);
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                const size_t cc = ic(i, j, k);
                double s = pDiag_[cc] * x[cc];
                if (periodic_[0]) {
                    s -= (x[ic((i + 1) % nx, j, k)] + x[ic((i - 1 + nx) % nx, j, k)]) * i2x;
                } else {
                    if (i > 0) s -= x[ic(i - 1, j, k)] * i2x;
                    if (i < nx - 1) s -= x[ic(i + 1, j, k)] * i2x;
                }
                if (periodic_[1]) {
                    s -= (x[ic(i, (j + 1) % ny, k)] + x[ic(i, (j - 1 + ny) % ny, k)]) * i2y;
                } else {
                    if (j > 0) s -= x[ic(i, j - 1, k)] * i2y;
                    if (j < ny - 1) s -= x[ic(i, j + 1, k)] * i2y;
                }
                if (periodic_[2]) {
                    s -= (x[ic(i, j, (k + 1) % nz)] + x[ic(i, j, (k - 1 + nz) % nz)]) * i2z;
                } else {
                    if (k > 0) s -= x[ic(i, j, k - 1)] * i2z;
                    if (k < nz - 1) s -= x[ic(i, j, k + 1)] * i2z;
                }
                y[cc] = s;
            }
}

int Hydro3D::solvePoissonPCG(std::vector<double>& x, const std::vector<double>& b, double& relRes) {
    double bn2 = 0.0;
    for (size_t q = 0; q < ncells_; ++q) bn2 += b[q] * b[q];
    double bn = std::sqrt(bn2);
    if (bn <= 1e-300) {
        relRes = 0.0;
        return 0;
    }
    std::vector<double>& r = pWork0_;
    std::vector<double>& z = pWork1_;
    std::vector<double>& d = pWork2_;
    std::vector<double>& Ap = pWork3_;
    applyPoissonA(x, Ap);
    for (size_t q = 0; q < ncells_; ++q) r[q] = b[q] - Ap[q];
    double rn2 = 0.0;
    for (size_t q = 0; q < ncells_; ++q) rn2 += r[q] * r[q];
    double rn = std::sqrt(rn2);
    int iter = 0;
    if (rn <= cfg.poissonTol * bn) {
        relRes = rn / bn;
        return 0;
    }
    for (size_t q = 0; q < ncells_; ++q) z[q] = r[q] / std::max(pDiag_[q], 1e-300);
    double rz = 0.0;
    for (size_t q = 0; q < ncells_; ++q) {
        d[q] = z[q];
        rz += r[q] * z[q];
    }
    while (iter < cfg.poissonMaxIter) {
        applyPoissonA(d, Ap);
        double dAp = 0.0;
        for (size_t q = 0; q < ncells_; ++q) dAp += d[q] * Ap[q];
        if (!(dAp > 1e-300)) break;
        double alpha = rz / dAp;
        for (size_t q = 0; q < ncells_; ++q) {
            x[q] += alpha * d[q];
            r[q] -= alpha * Ap[q];
        }
        ++iter;
        rn2 = 0.0;
        for (size_t q = 0; q < ncells_; ++q) rn2 += r[q] * r[q];
        rn = std::sqrt(rn2);
        if (rn <= cfg.poissonTol * bn) break;
        double rzNew = 0.0;
        for (size_t q = 0; q < ncells_; ++q) {
            z[q] = r[q] / std::max(pDiag_[q], 1e-300);
            rzNew += r[q] * z[q];
        }
        double beta = rzNew / rz;
        for (size_t q = 0; q < ncells_; ++q) d[q] = z[q] + beta * d[q];
        rz = rzNew;
    }
    relRes = rn / bn;
    return iter;
}

int Hydro3D::solvePoissonSOR(std::vector<double>& x, const std::vector<double>& b, double& relRes) {
    double bn2 = 0.0;
    for (size_t q = 0; q < ncells_; ++q) bn2 += b[q] * b[q];
    double bn = std::sqrt(bn2);
    if (bn <= 1e-300) {
        relRes = 0.0;
        return 0;
    }
    const double i2x = 1.0 / (h[0] * h[0]);
    const double i2y = 1.0 / (h[1] * h[1]);
    const double i2z = 1.0 / (h[2] * h[2]);
    const double omega = cfg.sorOmega;
    int iter = 0;
    double rn = bn;
    std::vector<double>& Ax = pWork0_;
    for (iter = 1; iter <= cfg.poissonMaxIter; ++iter) {
        for (int k = 0; k < nz; ++k)
            for (int j = 0; j < ny; ++j)
                for (int i = 0; i < nx; ++i) {
                    const size_t cc = ic(i, j, k);
                    double sum = b[cc];
                    if (periodic_[0]) {
                        sum += i2x * (x[ic((i + 1) % nx, j, k)] + x[ic((i - 1 + nx) % nx, j, k)]);
                    } else {
                        if (i > 0) sum += i2x * x[ic(i - 1, j, k)];
                        if (i < nx - 1) sum += i2x * x[ic(i + 1, j, k)];
                    }
                    if (periodic_[1]) {
                        sum += i2y * (x[ic(i, (j + 1) % ny, k)] + x[ic(i, (j - 1 + ny) % ny, k)]);
                    } else {
                        if (j > 0) sum += i2y * x[ic(i, j - 1, k)];
                        if (j < ny - 1) sum += i2y * x[ic(i, j + 1, k)];
                    }
                    if (periodic_[2]) {
                        sum += i2z * (x[ic(i, j, (k + 1) % nz)] + x[ic(i, j, (k - 1 + nz) % nz)]);
                    } else {
                        if (k > 0) sum += i2z * x[ic(i, j, k - 1)];
                        if (k < nz - 1) sum += i2z * x[ic(i, j, k + 1)];
                    }
                    double pNew = sum / std::max(pDiag_[cc], 1e-300);
                    x[cc] += omega * (pNew - x[cc]);
                }
        if ((iter % 10) == 0 || iter == cfg.poissonMaxIter) {
            applyPoissonA(x, Ax);
            double r2 = 0.0;
            for (size_t q = 0; q < ncells_; ++q) {
                double rv = b[q] - Ax[q];
                r2 += rv * rv;
            }
            rn = std::sqrt(r2);
            if (rn <= cfg.poissonTol * bn) break;
        }
    }
    relRes = rn / bn;
    return std::min(iter, cfg.poissonMaxIter);
}

void Hydro3D::correctVelocity(double dt) {
    const double fac = dt / cfg.rho0;
    // u faces (normal axis x)
    if (periodic_[0]) {
        for (int k = 0; k < nz; ++k)
            for (int j = 0; j < ny; ++j)
                for (int i = 0; i < nx; ++i) {
                    double pR = P(i, j, k), pL = P((i - 1 + nx) % nx, j, k);
                    U(i, j, k) -= fac * (pR - pL) / h[0];
                }
    } else {
        for (int k = 0; k < nz; ++k)
            for (int j = 0; j < ny; ++j) {
                for (int i = 1; i < nx; ++i) U(i, j, k) -= fac * (P(i, j, k) - P(i - 1, j, k)) / h[0];
                if (cfg.bcMin[0] == HydroBC::Open) U(0, j, k) -= fac * (P(0, j, k) - 0.0) / (0.5 * h[0]);
                if (cfg.bcMax[0] == HydroBC::Open) U(nx, j, k) -= fac * (0.0 - P(nx - 1, j, k)) / (0.5 * h[0]);
            }
    }
    // v faces (normal axis y)
    if (periodic_[1]) {
        for (int k = 0; k < nz; ++k)
            for (int j = 0; j < ny; ++j)
                for (int i = 0; i < nx; ++i) {
                    double pR = P(i, j, k), pL = P(i, (j - 1 + ny) % ny, k);
                    V(i, j, k) -= fac * (pR - pL) / h[1];
                }
    } else {
        for (int k = 0; k < nz; ++k)
            for (int i = 0; i < nx; ++i) {
                for (int j = 1; j < ny; ++j) V(i, j, k) -= fac * (P(i, j, k) - P(i, j - 1, k)) / h[1];
                if (cfg.bcMin[1] == HydroBC::Open) V(i, 0, k) -= fac * (P(i, 0, k) - 0.0) / (0.5 * h[1]);
                if (cfg.bcMax[1] == HydroBC::Open) V(i, ny, k) -= fac * (0.0 - P(i, ny - 1, k)) / (0.5 * h[1]);
            }
    }
    // w faces (normal axis z)
    if (periodic_[2]) {
        for (int k = 0; k < nz; ++k)
            for (int j = 0; j < ny; ++j)
                for (int i = 0; i < nx; ++i) {
                    double pR = P(i, j, k), pL = P(i, j, (k - 1 + nz) % nz);
                    W(i, j, k) -= fac * (pR - pL) / h[2];
                }
    } else {
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                for (int k = 1; k < nz; ++k) W(i, j, k) -= fac * (P(i, j, k) - P(i, j, k - 1)) / h[2];
                if (cfg.bcMin[2] == HydroBC::Open) W(i, j, 0) -= fac * (P(i, j, 0) - 0.0) / (0.5 * h[2]);
                if (cfg.bcMax[2] == HydroBC::Open) W(i, j, nz) -= fac * (0.0 - P(i, j, nz - 1)) / (0.5 * h[2]);
            }
    }
}

void Hydro3D::project(double dt) {
    if (dt <= 0.0) return;
    applyBoundary();
    computePoissonRHS(dt, rhs_);
    double bmax = 0.0;
    for (double v : rhs_) bmax = std::max(bmax, std::fabs(v));
    double hmin = std::min(h[0], std::min(h[1], h[2]));
    double bScale = (cfg.rho0 / dt) * (maxSpeed() / hmin + 1e-30);
    if (bmax <= 1e-10 * bScale) {
        lastPoissonIters = 0;
        lastPoissonResidual = 0.0;
        return;
    }
    double relRes = 0.0;
    int iters = 0;
    if (cfg.poisson == HydroPoisson::PCG)
        iters = solvePoissonPCG(p, rhs_, relRes);
    else
        iters = solvePoissonSOR(p, rhs_, relRes);
    if (!hasOpen_) {
        double mean = 0.0;
        for (double v : p) mean += v;
        mean /= (double)ncells_;
        for (double& v : p) v -= mean;
    }
    lastPoissonIters = iters;
    lastPoissonResidual = relRes;
    correctVelocity(dt);
    applyBoundary();
}

// ============================================================================================
// Diagnostics
// ============================================================================================
double Hydro3D::divergenceAt(int i, int j, int k) const {
    double du = (U(i + 1, j, k) - U(i, j, k)) / h[0];
    double dv = (V(i, j + 1, k) - V(i, j, k)) / h[1];
    double dw = (W(i, j, k + 1) - W(i, j, k)) / h[2];
    return du + dv + dw;
}

double Hydro3D::maxDivergence() const {
    double m = 0.0;
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) m = std::max(m, std::fabs(divergenceAt(i, j, k)));
    return m;
}

double Hydro3D::l2Divergence() const {
    double s = 0.0;
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                double d = divergenceAt(i, j, k);
                s += d * d;
            }
    return std::sqrt(s / (double)ncells_);
}

double Hydro3D::kineticEnergy() const {
    double ke = 0.0;
    const double dV = cellVol_;
    // u faces
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i <= nx; ++i) {
                if (periodic_[0] && i == nx) continue;
                double wgt = 1.0;
                if (!periodic_[0] && (i == 0 || i == nx)) wgt = 0.5;
                double uu = U(i, j, k);
                ke += 0.5 * uu * uu * wgt * dV;
            }
    // v faces
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j <= ny; ++j)
            for (int i = 0; i < nx; ++i) {
                if (periodic_[1] && j == ny) continue;
                double wgt = 1.0;
                if (!periodic_[1] && (j == 0 || j == ny)) wgt = 0.5;
                double vv = V(i, j, k);
                ke += 0.5 * vv * vv * wgt * dV;
            }
    // w faces
    for (int k = 0; k <= nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                if (periodic_[2] && k == nz) continue;
                double wgt = 1.0;
                if (!periodic_[2] && (k == 0 || k == nz)) wgt = 0.5;
                double ww = W(i, j, k);
                ke += 0.5 * ww * ww * wgt * dV;
            }
    return ke;
}

double Hydro3D::kineticEnergyJ() const { return cfg.rho0 * kineticEnergy(); }

void Hydro3D::momentum(double out[3]) const {
    double px = 0, py = 0, pz = 0;
    const double dV = cellVol_;
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i <= nx; ++i) {
                if (periodic_[0] && i == nx) continue;
                double wgt = (!periodic_[0] && (i == 0 || i == nx)) ? 0.5 : 1.0;
                px += U(i, j, k) * wgt * dV;
            }
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j <= ny; ++j)
            for (int i = 0; i < nx; ++i) {
                if (periodic_[1] && j == ny) continue;
                double wgt = (!periodic_[1] && (j == 0 || j == ny)) ? 0.5 : 1.0;
                py += V(i, j, k) * wgt * dV;
            }
    for (int k = 0; k <= nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                if (periodic_[2] && k == nz) continue;
                double wgt = (!periodic_[2] && (k == 0 || k == nz)) ? 0.5 : 1.0;
                pz += W(i, j, k) * wgt * dV;
            }
    out[0] = px;
    out[1] = py;
    out[2] = pz;
}

void Hydro3D::velocityAtCell(int i, int j, int k, double out[3]) const {
    out[0] = 0.5 * (U(i, j, k) + U(i + 1, j, k));
    out[1] = 0.5 * (V(i, j, k) + V(i, j + 1, k));
    out[2] = 0.5 * (W(i, j, k) + W(i, j, k + 1));
}

void Hydro3D::vorticityAtCell(int i, int j, int k, double out[3]) const {
    const double dx = h[0], dy = h[1], dz = h[2];
    double dwdy = (W(i, j + 1, k) - W(i, j, k)) / dy;
    double dvdz = (V(i, j, k + 1) - V(i, j, k)) / dz;
    double dudz = (U(i, j, k + 1) - U(i, j, k)) / dz;
    double dwdx = (W(i + 1, j, k) - W(i, j, k)) / dx;
    double dvdx = (V(i + 1, j, k) - V(i, j, k)) / dx;
    double dudy = (U(i, j + 1, k) - U(i, j, k)) / dy;
    out[0] = dwdy - dvdz;
    out[1] = dudz - dwdx;
    out[2] = dvdx - dudy;
}

double Hydro3D::enstrophy() const {
    double e = 0.0;
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                double w[3];
                vorticityAtCell(i, j, k, w);
                e += 0.5 * (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]) * cellVol_;
            }
    return e;
}

double Hydro3D::maxSpeed() const {
    double m = 0.0;
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                double v[3];
                velocityAtCell(i, j, k, v);
                m = std::max(m, std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]));
            }
    return m;
}

double Hydro3D::maxAbsValue(int comp) const {
    if (comp < 0 || comp > 2) return 0.0;
    double m = 0.0;
    const int a1 = (comp + 1) % 3, a2 = (comp + 2) % 3;
    int tLo = periodic_[comp] ? 0 : 0;
    for (int q1 = 0; q1 < N[a1]; ++q1)
        for (int q2 = 0; q2 < N[a2]; ++q2)
            for (int t = tLo; t <= N[comp]; ++t) {
                int id[3] = {0, 0, 0};
                id[comp] = t;
                id[a1] = q1;
                id[a2] = q2;
                m = std::max(m, std::fabs(A(comp, id[0], id[1], id[2])));
            }
    return m;
}

double Hydro3D::densityAt(int i, int j, int k) const {
    double B = 0.0;
    if (cfg.enableBuoyancy) {
        size_t cc = ic(i, j, k);
        B = cfg.betaT * (T[cc] - cfg.T0);
        for (size_t s = 0; s < scalars.size(); ++s)
            B += scalars[s].buoyancy * (scalars[s].c[cc] - scalars[s].refValue);
    }
    return cfg.rho0 * (1.0 - B);
}

double Hydro3D::totalTemperature() const {
    double s = 0.0;
    for (double v : T) s += v;
    return s * cellVol_;
}

double Hydro3D::meanTemperature() const { return totalTemperature() / (cellVol_ * (double)ncells_); }

double Hydro3D::totalScalar(int s) const {
    if (s < 0 || s >= (int)scalars.size()) return 0.0;
    double sum = 0.0;
    for (double v : scalars[(size_t)s].c) sum += v;
    return sum * cellVol_;
}

double Hydro3D::scalarMin(int s) const {
    if (s < 0 || s >= (int)scalars.size()) return 0.0;
    return *std::min_element(scalars[(size_t)s].c.begin(), scalars[(size_t)s].c.end());
}

double Hydro3D::scalarMax(int s) const {
    if (s < 0 || s >= (int)scalars.size()) return 0.0;
    return *std::max_element(scalars[(size_t)s].c.begin(), scalars[(size_t)s].c.end());
}

HydroDiagnostics Hydro3D::diagnostics() const {
    HydroDiagnostics d;
    d.time = time;
    d.kineticEnergy = kineticEnergy();
    d.kineticEnergyJ = cfg.rho0 * d.kineticEnergy;
    d.enstrophy = enstrophy();
    d.maxSpeed = maxSpeed();
    d.maxDivergence = maxDivergence();
    d.l2Divergence = l2Divergence();
    momentum(d.momentum);
    d.totalHeat = totalTemperature();
    d.meanTemperature = d.totalHeat / (cellVol_ * (double)ncells_);
    d.scalarTotals.resize(scalars.size());
    for (size_t s = 0; s < scalars.size(); ++s) d.scalarTotals[s] = totalScalar((int)s);

    // Vorticity and pressure extrema.
    double wmax = 0.0;
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                double w[3];
                vorticityAtCell(i, j, k, w);
                wmax = std::max(wmax, std::sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]));
            }
    d.maxAbsVorticity = wmax;
    if (!p.empty()) {
        d.pressureMin = *std::min_element(p.begin(), p.end());
        d.pressureMax = *std::max_element(p.begin(), p.end());
    }
    if (cfg.smagorinsky) {
        std::vector<double> nu;
        computeEddyViscosity(nu);
        double nm = 0.0;
        for (double v : nu) nm = std::max(nm, v);
        d.maxEddyViscosity = nm;
    } else {
        d.maxEddyViscosity = 0.0;
    }
    d.maxCfl = lastMaxCfl;
    d.lastSubsteps = lastSubsteps;
    d.lastPoissonIters = lastPoissonIters;
    d.lastPoissonResidual = lastPoissonResidual;
    d.lastDt = lastDtUsed;
    d.lastTruncated = lastTruncated;
    double lref = std::max(N[0] * h[0], std::max(N[1] * h[1], N[2] * h[2]));
    d.reynolds = (cfg.nu > 0.0) ? d.maxSpeed * lref / cfg.nu : 0.0;
    return d;
}

// ============================================================================================
// CFL / stepping
// ============================================================================================
double Hydro3D::cfl(double dt) const {
    double maxRate = 0.0;
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                double uL = std::fabs(U(i, j, k)), uR = std::fabs(U(i + 1, j, k));
                double vD = std::fabs(V(i, j, k)), vU = std::fabs(V(i, j + 1, k));
                double wB = std::fabs(W(i, j, k)), wF = std::fabs(W(i, j, k + 1));
                double rate = 0.5 * (uL + uR) / h[0] + 0.5 * (vD + vU) / h[1] + 0.5 * (wB + wF) / h[2];
                maxRate = std::max(maxRate, rate);
            }
    return dt * maxRate;
}

double Hydro3D::stableDt() const {
    // Convective CFL.
    double maxRate = 0.0;
    double maxSpeedAbs = 0.0;
    for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                double uL = std::fabs(U(i, j, k)), uR = std::fabs(U(i + 1, j, k));
                double vD = std::fabs(V(i, j, k)), vU = std::fabs(V(i, j + 1, k));
                double wB = std::fabs(W(i, j, k)), wF = std::fabs(W(i, j, k + 1));
                double rate = 0.5 * (uL + uR) / h[0] + 0.5 * (vD + vU) / h[1] + 0.5 * (wB + wF) / h[2];
                maxRate = std::max(maxRate, rate);
                maxSpeedAbs = std::max(maxSpeedAbs, std::max(std::max(uL, uR), std::max(std::max(vD, vU), std::max(wB, wF))));
            }
    double dtCfl = (maxRate > 0.0) ? cfg.cflMax / maxRate : 1.0e9;

    // Acceleration limit: 0.5*a*dt^2 <= cflMax * h_min.
    double hmin = std::min(h[0], std::min(h[1], h[2]));
    double amax = 0.0;
    if (cfg.enableBuoyancy || cfg.bodyAccel[0] != 0.0 || cfg.bodyAccel[1] != 0.0 || cfg.bodyAccel[2] != 0.0) {
        double Bmax = 0.0;
        for (int k = 0; k < nz; ++k)
            for (int j = 0; j < ny; ++j)
                for (int i = 0; i < nx; ++i) Bmax = std::max(Bmax, std::fabs(buoyancyAtCell(i, j, k)));
        double gn = std::sqrt(cfg.gravity[0] * cfg.gravity[0] + cfg.gravity[1] * cfg.gravity[1] +
                              cfg.gravity[2] * cfg.gravity[2]);
        double bn = std::sqrt(cfg.bodyAccel[0] * cfg.bodyAccel[0] + cfg.bodyAccel[1] * cfg.bodyAccel[1] +
                              cfg.bodyAccel[2] * cfg.bodyAccel[2]);
        amax = bn + gn * Bmax;
    }
    if (cfg.enableWind && cfg.windDrag > 0.0) {
        double wn = std::sqrt(cfg.windVel[0] * cfg.windVel[0] + cfg.windVel[1] * cfg.windVel[1] +
                              cfg.windVel[2] * cfg.windVel[2]);
        amax = std::max(amax, cfg.windDrag * (wn + maxSpeedAbs));
    }
    if (cfg.enableWind && cfg.windStress > 0.0) {
        double wn = std::sqrt(cfg.windVel[0] * cfg.windVel[0] + cfg.windVel[2] * cfg.windVel[2]);
        double aStress = cfg.rhoAir * cfg.windStress * wn * wn / std::max(cfg.rho0 * h[1], 1e-30);
        amax = std::max(amax, aStress);
    }
    double dtAccel = (amax > 1e-300) ? std::sqrt(2.0 * cfg.cflMax * hmin / amax) : 1.0e9;
    return std::min(dtCfl, dtAccel);
}

void Hydro3D::stepOnce(double dt) {
    applyBoundary();
    applyCoriolis(dt);
    advectVelocity(dt);
    applyBoundary();
    computeBodyForces(0, frcU_);
    computeBodyForces(1, frcV_);
    computeBodyForces(2, frcW_);
    diffuseComponent(0, cfg.nu, dt, &frcU_);
    diffuseComponent(1, cfg.nu, dt, &frcV_);
    diffuseComponent(2, cfg.nu, dt, &frcW_);
    if (cfg.smagorinsky) applySmagorinsky(dt);
    project(dt);
    advectScalars(dt);
    diffuseScalars(dt);
    time += dt;
    applyBoundary();
}

double Hydro3D::step(double dt) {
    lastSubsteps = 0;
    lastTruncated = false;
    lastMaxCfl = 0.0;
    lastDtUsed = 0.0;
    if (!(dt > 0.0)) return 0.0;
    double remaining = dt;
    double advanced = 0.0;
    int maxSub = cfg.autoSubstep ? std::max(1, cfg.maxSubsteps) : 1;
    for (int s = 0; s < maxSub; ++s) {
        if (remaining <= 1e-15 * dt) break;
        double dts;
        if (cfg.autoSubstep) {
            dts = std::min(remaining, stableDt());
            if (!(dts > 0.0)) break;
        } else {
            dts = remaining;
        }
        double c = cfl(dts);
        lastMaxCfl = std::max(lastMaxCfl, c);
        stepOnce(dts);
        advanced += dts;
        remaining -= dts;
        lastDtUsed = dts;
        ++lastSubsteps;
        if (!cfg.autoSubstep) break;
    }
    if (remaining > 1e-12 * dt) lastTruncated = true;
    return advanced;
}

} // namespace tl::phys
