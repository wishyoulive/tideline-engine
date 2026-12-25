#include "physics/engine/quantum_dynamics.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <numeric>

namespace tl::phys::qd {

using cd = std::complex<double>;

// ===========================================================================
// 0. Small dense linear algebra
// ===========================================================================

EigenSystem jacobiSymmetric(std::vector<double> a, int n, int maxSweeps) {
    EigenSystem out;
    out.values.assign((size_t)n, 0.0);
    out.vectors.assign((size_t)n * (size_t)n, 0.0);
    if (n <= 0) return out;
    std::vector<double> v((size_t)n * (size_t)n, 0.0);
    for (int i = 0; i < n; i++) v[(size_t)i * n + i] = 1.0;

    for (int sweep = 0; sweep < maxSweeps; sweep++) {
        double off = 0.0;
        for (int p = 0; p < n; p++)
            for (int q = p + 1; q < n; q++) {
                double apq = a[(size_t)p * n + q];
                off += apq * apq;
            }
        if (off < 1e-30) break;
        for (int p = 0; p < n; p++) {
            for (int q = p + 1; q < n; q++) {
                double apq = a[(size_t)p * n + q];
                if (std::fabs(apq) < 1e-300) continue;
                double app = a[(size_t)p * n + p];
                double aqq = a[(size_t)q * n + q];
                double theta = (aqq - app) / (2.0 * apq);
                double t = (theta >= 0.0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1.0));
                double c = 1.0 / std::sqrt(t * t + 1.0);
                double s = t * c;
                for (int k = 0; k < n; k++) {
                    double akp = a[(size_t)k * n + p], akq = a[(size_t)k * n + q];
                    a[(size_t)k * n + p] = c * akp - s * akq;
                    a[(size_t)k * n + q] = s * akp + c * akq;
                }
                for (int k = 0; k < n; k++) {
                    double apk = a[(size_t)p * n + k], aqk = a[(size_t)q * n + k];
                    a[(size_t)p * n + k] = c * apk - s * aqk;
                    a[(size_t)q * n + k] = s * apk + c * aqk;
                }
                for (int k = 0; k < n; k++) {
                    double vkp = v[(size_t)k * n + p], vkq = v[(size_t)k * n + q];
                    v[(size_t)k * n + p] = c * vkp - s * vkq;
                    v[(size_t)k * n + q] = s * vkp + c * vkq;
                }
            }
        }
    }
    std::vector<int> idx((size_t)n);
    std::iota(idx.begin(), idx.end(), 0);
    std::sort(idx.begin(), idx.end(), [&](int i, int j) {
        return a[(size_t)i * n + i] < a[(size_t)j * n + j];
    });
    for (int k = 0; k < n; k++) {
        out.values[(size_t)k] = a[(size_t)idx[(size_t)k] * n + idx[(size_t)k]];
        for (int i = 0; i < n; i++) out.vectors[(size_t)k * n + i] = v[(size_t)i * n + idx[(size_t)k]];
    }
    return out;
}

bool solveLinearSystem(std::vector<double> A, std::vector<double> b, std::vector<double>& x, int n) {
    if (n <= 0 || (int)A.size() < n * n || (int)b.size() < n) return false;
    x.assign((size_t)n, 0.0);
    for (int col = 0; col < n; col++) {
        int piv = col;
        double best = std::fabs(A[(size_t)col * n + col]);
        for (int r = col + 1; r < n; r++) {
            double v = std::fabs(A[(size_t)r * n + col]);
            if (v > best) { best = v; piv = r; }
        }
        if (best < 1e-300) return false;
        if (piv != col) {
            for (int c = 0; c < n; c++) std::swap(A[(size_t)col * n + c], A[(size_t)piv * n + c]);
            std::swap(b[(size_t)col], b[(size_t)piv]);
        }
        double d = A[(size_t)col * n + col];
        for (int r = col + 1; r < n; r++) {
            double f = A[(size_t)r * n + col] / d;
            if (f == 0.0) continue;
            for (int c = col; c < n; c++) A[(size_t)r * n + c] -= f * A[(size_t)col * n + c];
            b[(size_t)r] -= f * b[(size_t)col];
        }
    }
    for (int r = n - 1; r >= 0; r--) {
        double s = b[(size_t)r];
        for (int c = r + 1; c < n; c++) s -= A[(size_t)r * n + c] * x[(size_t)c];
        double d = A[(size_t)r * n + r];
        if (std::fabs(d) < 1e-300) return false;
        x[(size_t)r] = s / d;
    }
    return true;
}

// ===========================================================================
// 1. FFT and tridiagonal helpers
// ===========================================================================
namespace {

bool isPowerOfTwo(int n) { return n > 0 && (n & (n - 1)) == 0; }

// Forward: out[k] = sum_j a[j] exp(-2 pi i j k / n); inverse: exp(+...) / n.
void fftComplex(std::vector<cd>& a, bool inverse) {
    int n = (int)a.size();
    if (n <= 1) return;
    if (!isPowerOfTwo(n)) {
        std::vector<cd> out((size_t)n);
        double sign = inverse ? 1.0 : -1.0;
        for (int k = 0; k < n; k++) {
            cd s(0.0, 0.0);
            for (int j = 0; j < n; j++) {
                long long jk = (long long)j * (long long)k % (long long)n;
                double ang = sign * 2.0 * PI * (double)jk / (double)n;
                s += a[(size_t)j] * cd(std::cos(ang), std::sin(ang));
            }
            out[(size_t)k] = inverse ? s / (double)n : s;
        }
        a.swap(out);
        return;
    }
    for (int i = 1, j = 0; i < n; i++) {
        int bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) std::swap(a[(size_t)i], a[(size_t)j]);
    }
    for (int len = 2; len <= n; len <<= 1) {
        double ang = 2.0 * PI / (double)len * (inverse ? 1.0 : -1.0);
        cd wlen(std::cos(ang), std::sin(ang));
        for (int i = 0; i < n; i += len) {
            cd w(1.0, 0.0);
            for (int j = 0; j < len / 2; j++) {
                cd u = a[(size_t)(i + j)];
                cd v = a[(size_t)(i + j + len / 2)] * w;
                a[(size_t)(i + j)] = u + v;
                a[(size_t)(i + j + len / 2)] = u - v;
                w *= wlen;
            }
        }
    }
    if (inverse) {
        double invN = 1.0 / (double)n;
        for (int i = 0; i < n; i++) a[(size_t)i] *= invN;
    }
}

void fft2(std::vector<cd>& a, int nx, int ny, bool inverse) {
    std::vector<cd> buf;
    buf.resize((size_t)nx);
    for (int iy = 0; iy < ny; iy++) {
        for (int ix = 0; ix < nx; ix++) buf[(size_t)ix] = a[(size_t)iy * nx + ix];
        fftComplex(buf, inverse);
        for (int ix = 0; ix < nx; ix++) a[(size_t)iy * nx + ix] = buf[(size_t)ix];
    }
    buf.resize((size_t)ny);
    for (int ix = 0; ix < nx; ix++) {
        for (int iy = 0; iy < ny; iy++) buf[(size_t)iy] = a[(size_t)iy * nx + ix];
        fftComplex(buf, inverse);
        for (int iy = 0; iy < ny; iy++) a[(size_t)iy * nx + ix] = buf[(size_t)iy];
    }
}

bool tridiagonalSolve(const std::vector<cd>& lower, const std::vector<cd>& diag,
                      const std::vector<cd>& upper, const std::vector<cd>& rhs,
                      std::vector<cd>& out, int n,
                      std::vector<cd>& cp, std::vector<cd>& dp) {
    if ((int)cp.size() < n) cp.resize((size_t)n);
    if ((int)dp.size() < n) dp.resize((size_t)n);
    cd m = diag[0];
    if (std::abs(m) < 1e-300) return false;
    cp[0] = (n > 1) ? upper[0] / m : cd(0.0, 0.0);
    dp[0] = rhs[0] / m;
    for (int i = 1; i < n; i++) {
        m = diag[(size_t)i] - lower[(size_t)i] * cp[(size_t)(i - 1)];
        if (std::abs(m) < 1e-300) return false;
        cp[(size_t)i] = (i < n - 1) ? upper[(size_t)i] / m : cd(0.0, 0.0);
        dp[(size_t)i] = (rhs[(size_t)i] - lower[(size_t)i] * dp[(size_t)(i - 1)]) / m;
    }
    out[(size_t)(n - 1)] = dp[(size_t)(n - 1)];
    for (int i = n - 2; i >= 0; i--) out[(size_t)i] = dp[(size_t)i] - cp[(size_t)i] * out[(size_t)(i + 1)];
    return true;
}

} // namespace

// ===========================================================================
// 2. Analytic free-packet helpers
// ===========================================================================

double freeGaussianWidth(double sigma0, double t, double hbar, double mass) {
    double a = hbar * t / (2.0 * mass * sigma0 * sigma0);
    return sigma0 * std::sqrt(1.0 + a * a);
}

double freeGaussianEnergy(double sigma0, double k0, double hbar, double mass) {
    return hbar * hbar * k0 * k0 / (2.0 * mass) + hbar * hbar / (8.0 * mass * sigma0 * sigma0);
}

double freeGaussianDensity1D(double x, double x0, double sigma0, double k0, double t,
                             double hbar, double mass) {
    double s = freeGaussianWidth(sigma0, t, hbar, mass);
    double xc = x0 + hbar * k0 * t / mass;
    double dx = x - xc;
    return std::exp(-dx * dx / (2.0 * s * s)) / (std::sqrt(2.0 * PI) * s);
}

// ===========================================================================
// 3. TDSE1D
// ===========================================================================

void TDSE1D::init(int n, double xmin, double xmax, double hbar, double mass, double charge) {
    n_ = std::max(3, n);
    xmin_ = xmin;
    xmax_ = xmax;
    dx_ = (xmax_ - xmin_) / (double)(n_ - 1);
    hbar_ = hbar;
    mass_ = mass;
    charge_ = charge;
    V_.assign((size_t)n_, 0.0);
    A_.assign((size_t)n_, 0.0);
    W_.assign((size_t)n_, 0.0);
    psi_.assign((size_t)n_, cd(0.0, 0.0));
}

void TDSE1D::setPotential(const std::vector<double>& v) {
    V_.assign((size_t)n_, 0.0);
    int m = std::min(n_, (int)v.size());
    for (int i = 0; i < m; i++) V_[(size_t)i] = v[(size_t)i];
}

void TDSE1D::setPotential(const std::function<double(double)>& f) {
    for (int i = 0; i < n_; i++) V_[(size_t)i] = f(x(i));
}

void TDSE1D::setVectorPotential(const std::vector<double>& a) {
    A_.assign((size_t)n_, 0.0);
    int m = std::min(n_, (int)a.size());
    for (int i = 0; i < m; i++) A_[(size_t)i] = a[(size_t)i];
}

void TDSE1D::setVectorPotential(const std::function<double(double)>& f) {
    for (int i = 0; i < n_; i++) A_[(size_t)i] = f(x(i));
}

void TDSE1D::clearVectorPotential() { A_.assign((size_t)n_, 0.0); }

void TDSE1D::setAbsorbingLayer(double widthFraction, double strength) {
    W_.assign((size_t)n_, 0.0);
    if (n_ < 3 || widthFraction <= 0.0 || strength <= 0.0) return;
    double wf = std::min(0.45, widthFraction);
    int m = std::max(1, (int)std::lround(wf * (double)(n_ - 1)));
    for (int j = 0; j <= m && j < n_; j++) {
        double s = (double)(m - j) / (double)m;
        W_[(size_t)j] = strength * s * s;
    }
    for (int j = n_ - 1 - m; j < n_; j++) {
        if (j < 0) continue;
        double s = (double)(j - (n_ - 1 - m)) / (double)m;
        W_[(size_t)j] = strength * s * s;
    }
}

void TDSE1D::clearAbsorbingLayer() { W_.assign((size_t)n_, 0.0); }

void TDSE1D::normalize() {
    double nrm = norm();
    if (nrm <= 0.0) return;
    double s = 1.0 / std::sqrt(nrm);
    for (auto& v : psi_) v *= s;
}

void TDSE1D::setGaussian(double x0, double sigma, double k0) {
    double nf = std::pow(2.0 * PI * sigma * sigma, -0.25);
    for (int i = 0; i < n_; i++) {
        double xx = x(i) - x0;
        psi_[(size_t)i] = nf * std::exp(-xx * xx / (4.0 * sigma * sigma)) *
                          cd(std::cos(k0 * xx), std::sin(k0 * xx));
    }
    psi_[0] = cd(0.0, 0.0);
    psi_[(size_t)(n_ - 1)] = cd(0.0, 0.0);
    normalize();
}

void TDSE1D::setWavefunction(const std::vector<std::complex<double>>& psi) {
    psi_.assign((size_t)n_, cd(0.0, 0.0));
    int m = std::min(n_, (int)psi.size());
    for (int i = 0; i < m; i++) psi_[(size_t)i] = psi[(size_t)i];
    psi_[0] = cd(0.0, 0.0);
    psi_[(size_t)(n_ - 1)] = cd(0.0, 0.0);
}

std::vector<double> TDSE1D::probability() const {
    std::vector<double> p((size_t)n_);
    for (int i = 0; i < n_; i++) p[(size_t)i] = std::norm(psi_[(size_t)i]);
    return p;
}

double TDSE1D::norm() const {
    double s = 0.0;
    for (int i = 0; i < n_; i++) s += std::norm(psi_[(size_t)i]);
    return s * dx_;
}

double TDSE1D::expectationX() const {
    double s = 0.0;
    for (int i = 0; i < n_; i++) s += x(i) * std::norm(psi_[(size_t)i]);
    return s * dx_;
}

double TDSE1D::width() const {
    double xm = expectationX();
    double s = 0.0;
    for (int i = 0; i < n_; i++) {
        double d = x(i) - xm;
        s += d * d * std::norm(psi_[(size_t)i]);
    }
    return std::sqrt(std::max(0.0, s * dx_));
}

double TDSE1D::expectationP() const {
    double s = 0.0;
    for (int j = 1; j < n_ - 1; j++) {
        cd dp = (psi_[(size_t)(j + 1)] - psi_[(size_t)(j - 1)]) / (2.0 * dx_);
        cd val = std::conj(psi_[(size_t)j]) * cd(0.0, -hbar_) * dp;
        s += val.real();
    }
    return s * dx_;
}

double TDSE1D::expectationKineticMomentum() const {
    double s = 0.0;
    for (int j = 1; j < n_ - 1; j++) {
        double th_p = 0.5 * charge_ * (A_[(size_t)j] + A_[(size_t)(j + 1)]) * dx_ / hbar_;
        double th_m = 0.5 * charge_ * (A_[(size_t)(j - 1)] + A_[(size_t)j]) * dx_ / hbar_;
        cd hop_p = std::polar(1.0, -th_p);
        cd hop_m = std::polar(1.0, th_m);
        cd dp = (hop_p * psi_[(size_t)(j + 1)] - hop_m * psi_[(size_t)(j - 1)]) / (2.0 * dx_);
        cd val = std::conj(psi_[(size_t)j]) * cd(0.0, -hbar_) * dp;
        s += val.real();
    }
    return s * dx_;
}

double TDSE1D::kineticEnergy() const {
    if (n_ < 3) return 0.0;
    double c = hbar_ * hbar_ / (2.0 * mass_ * dx_ * dx_);
    double sum = 0.0;
    for (int j = 0; j < n_ - 1; j++) {
        double th = 0.5 * charge_ * (A_[(size_t)j] + A_[(size_t)(j + 1)]) * dx_ / hbar_;
        cd hop = std::polar(1.0, -th);
        cd d = hop * psi_[(size_t)(j + 1)] - psi_[(size_t)j];
        sum += std::norm(d);
    }
    return c * dx_ * sum;
}

double TDSE1D::potentialEnergy() const {
    double s = 0.0;
    for (int i = 0; i < n_; i++) s += V_[(size_t)i] * std::norm(psi_[(size_t)i]);
    return s * dx_;
}

double TDSE1D::totalEnergy() const { return kineticEnergy() + potentialEnergy(); }

double TDSE1D::maxAbsPsi() const {
    double m = 0.0;
    for (const auto& v : psi_) m = std::max(m, std::abs(v));
    return m;
}

void TDSE1D::stepCrankNicolson(double dt) {
    if (n_ < 3) return;
    const double c = hbar_ * hbar_ / (2.0 * mass_ * dx_ * dx_);
    const double tH = dt / (2.0 * hbar_);
    std::vector<cd> lower((size_t)n_), diag((size_t)n_), upper((size_t)n_), rhs((size_t)n_);
    for (int j = 0; j < n_; j++) {
        if (j == 0 || j == n_ - 1) {
            psi_[(size_t)j] = cd(0.0, 0.0);
            diag[(size_t)j] = cd(1.0, 0.0);
            lower[(size_t)j] = cd(0.0, 0.0);
            upper[(size_t)j] = cd(0.0, 0.0);
            rhs[(size_t)j] = cd(0.0, 0.0);
            continue;
        }
        double th_p = 0.5 * charge_ * (A_[(size_t)j] + A_[(size_t)(j + 1)]) * dx_ / hbar_;
        double th_m = 0.5 * charge_ * (A_[(size_t)(j - 1)] + A_[(size_t)j]) * dx_ / hbar_;
        cd hop_p = std::polar(1.0, -th_p);  // coefficient of psi_{j+1} in 2c - hopping
        cd hop_m = std::polar(1.0, th_m);   // coefficient of psi_{j-1}
        cd veff(V_[(size_t)j], -W_[(size_t)j]);
        cd hpsi = c * (2.0 * psi_[(size_t)j] - hop_p * psi_[(size_t)(j + 1)] - hop_m * psi_[(size_t)(j - 1)])
                + veff * psi_[(size_t)j];
        cd ii(0.0, tH);
        rhs[(size_t)j] = psi_[(size_t)j] - ii * hpsi;
        diag[(size_t)j] = cd(1.0, 0.0) + ii * (2.0 * c + veff);
        upper[(size_t)j] = ii * (-c * hop_p);
        lower[(size_t)j] = ii * (-c * hop_m);
    }
    std::vector<cd> cp, dp;
    tridiagonalSolve(lower, diag, upper, rhs, psi_, n_, cp, dp);
    psi_[0] = cd(0.0, 0.0);
    psi_[(size_t)(n_ - 1)] = cd(0.0, 0.0);
}

void TDSE1D::stepSplitOperator(double dt) {
    if (n_ < 3) return;
    // FFT kinetic step is periodic; Dirichlet endpoints are zeroed below (CN is exact
    // for the discrete Dirichlet Hamiltonian and preferred near hard walls).
    // Uniform vector potential is absorbed exactly as a momentum shift k -> k - qA/hbar.
    double a0 = A_[0];
    bool uniform = true;
    for (int j = 1; j < n_; j++)
        if (std::fabs(A_[(size_t)j] - a0) > 1e-13) { uniform = false; break; }
    double kShift = uniform ? charge_ * a0 / hbar_ : 0.0;
    auto potHalf = [&](double frac) {
        for (int j = 0; j < n_; j++) {
            psi_[(size_t)j] *= std::exp(cd(-W_[(size_t)j] * dt * frac / hbar_,
                                           -V_[(size_t)j] * dt * frac / hbar_));
        }
    };
    potHalf(0.5);
    std::vector<cd> buf(psi_.begin(), psi_.end());
    fftComplex(buf, false);
    double dk = 2.0 * PI / ((double)n_ * dx_);
    for (int m = 0; m < n_; m++) {
        double km = (double)(m < n_ / 2 ? m : m - n_) * dk - kShift;
        double ek = hbar_ * hbar_ * km * km / (2.0 * mass_);
        buf[(size_t)m] *= std::exp(cd(0.0, -ek * dt / hbar_));
    }
    fftComplex(buf, true);
    psi_.swap(buf);
    psi_[0] = cd(0.0, 0.0);
    psi_[(size_t)(n_ - 1)] = cd(0.0, 0.0);
    potHalf(0.5);
}

bool TDSE1D::stepImaginaryTime(double dtau, bool renormalize) {
    if (n_ < 3 || dtau <= 0.0) return false;
    double vmin = 0.0;
    for (double v : V_) vmin = std::min(vmin, v);
    // CN rational filter (I + tau H/2)^-1 (I - tau H/2) only grows the lowest state when
    // tau |E_min| / (2 hbar) < 1; E_min >= vmin so this is a sufficient condition.
    if (vmin < 0.0 && dtau * (-vmin) / (2.0 * hbar_) > 0.95) return false;

    const double c = hbar_ * hbar_ / (2.0 * mass_ * dx_ * dx_);
    const double tH = dtau / (2.0 * hbar_);
    std::vector<cd> lower((size_t)n_), diag((size_t)n_), upper((size_t)n_), rhs((size_t)n_);
    for (int j = 0; j < n_; j++) {
        if (j == 0 || j == n_ - 1) {
            psi_[(size_t)j] = cd(0.0, 0.0);
            diag[(size_t)j] = cd(1.0, 0.0);
            lower[(size_t)j] = cd(0.0, 0.0);
            upper[(size_t)j] = cd(0.0, 0.0);
            rhs[(size_t)j] = cd(0.0, 0.0);
            continue;
        }
        double th_p = 0.5 * charge_ * (A_[(size_t)j] + A_[(size_t)(j + 1)]) * dx_ / hbar_;
        double th_m = 0.5 * charge_ * (A_[(size_t)(j - 1)] + A_[(size_t)j]) * dx_ / hbar_;
        cd hop_p = std::polar(1.0, -th_p);
        cd hop_m = std::polar(1.0, th_m);
        cd hpsi = c * (2.0 * psi_[(size_t)j] - hop_p * psi_[(size_t)(j + 1)] - hop_m * psi_[(size_t)(j - 1)])
                + V_[(size_t)j] * psi_[(size_t)j];
        rhs[(size_t)j] = psi_[(size_t)j] - tH * hpsi;
        diag[(size_t)j] = cd(1.0 + tH * (2.0 * c + V_[(size_t)j]), 0.0);
        upper[(size_t)j] = -tH * c * hop_p;
        lower[(size_t)j] = -tH * c * hop_m;
    }
    std::vector<cd> cp, dp;
    bool ok = tridiagonalSolve(lower, diag, upper, rhs, psi_, n_, cp, dp);
    psi_[0] = cd(0.0, 0.0);
    psi_[(size_t)(n_ - 1)] = cd(0.0, 0.0);
    if (!ok) return false;
    if (renormalize) normalize();
    return true;
}

// ===========================================================================
// 4. TDSE2D
// ===========================================================================

void TDSE2D::init(int nx, int ny, double xmin, double xmax, double ymin, double ymax,
                  double hbar, double mass, double charge) {
    nx_ = std::max(3, nx);
    ny_ = std::max(3, ny);
    xmin_ = xmin; xmax_ = xmax; ymin_ = ymin; ymax_ = ymax;
    dx_ = (xmax_ - xmin_) / (double)(nx_ - 1);
    dy_ = (ymax_ - ymin_) / (double)(ny_ - 1);
    hbar_ = hbar; mass_ = mass; charge_ = charge;
    size_t sz = (size_t)nx_ * (size_t)ny_;
    V_.assign(sz, 0.0);
    Ax_.assign(sz, 0.0);
    Ay_.assign(sz, 0.0);
    W_.assign(sz, 0.0);
    psi_.assign(sz, cd(0.0, 0.0));
}

void TDSE2D::setPotential(const std::vector<double>& v) {
    size_t sz = (size_t)nx_ * (size_t)ny_;
    V_.assign(sz, 0.0);
    size_t m = std::min(sz, v.size());
    for (size_t i = 0; i < m; i++) V_[i] = v[i];
}

void TDSE2D::setPotential(const std::function<double(double, double)>& f) {
    for (int iy = 0; iy < ny_; iy++)
        for (int ix = 0; ix < nx_; ix++) V_[(size_t)iy * nx_ + ix] = f(x(ix), y(iy));
}

void TDSE2D::setVectorPotential(const std::vector<double>& ax, const std::vector<double>& ay) {
    size_t sz = (size_t)nx_ * (size_t)ny_;
    Ax_.assign(sz, 0.0);
    Ay_.assign(sz, 0.0);
    for (size_t i = 0; i < std::min(sz, ax.size()); i++) Ax_[i] = ax[i];
    for (size_t i = 0; i < std::min(sz, ay.size()); i++) Ay_[i] = ay[i];
}

void TDSE2D::clearVectorPotential() {
    Ax_.assign((size_t)nx_ * (size_t)ny_, 0.0);
    Ay_.assign((size_t)nx_ * (size_t)ny_, 0.0);
}

void TDSE2D::setAbsorbingLayer(double widthFraction, double strength) {
    W_.assign((size_t)nx_ * (size_t)ny_, 0.0);
    if (widthFraction <= 0.0 || strength <= 0.0) return;
    double wf = std::min(0.45, widthFraction);
    int mx = std::max(1, (int)std::lround(wf * (double)(nx_ - 1)));
    int my = std::max(1, (int)std::lround(wf * (double)(ny_ - 1)));
    for (int iy = 0; iy < ny_; iy++) {
        for (int ix = 0; ix < nx_; ix++) {
            double sx = 0.0, sy = 0.0;
            if (ix <= mx) sx = (double)(mx - ix) / (double)mx;
            else if (ix >= nx_ - 1 - mx) sx = (double)(ix - (nx_ - 1 - mx)) / (double)mx;
            if (iy <= my) sy = (double)(my - iy) / (double)my;
            else if (iy >= ny_ - 1 - my) sy = (double)(iy - (ny_ - 1 - my)) / (double)my;
            double s2 = std::max(sx * sx, sy * sy);
            W_[(size_t)iy * nx_ + ix] = strength * s2;
        }
    }
}

void TDSE2D::clearAbsorbingLayer() { W_.assign((size_t)nx_ * (size_t)ny_, 0.0); }

void TDSE2D::normalize() {
    double nrm = norm();
    if (nrm <= 0.0) return;
    double s = 1.0 / std::sqrt(nrm);
    for (auto& v : psi_) v *= s;
}

void TDSE2D::setGaussian(double x0, double y0, double sigma, double kx0, double ky0) {
    for (int iy = 0; iy < ny_; iy++) {
        for (int ix = 0; ix < nx_; ix++) {
            double dx = x(ix) - x0, dy = y(iy) - y0;
            double g = std::exp(-(dx * dx + dy * dy) / (4.0 * sigma * sigma));
            double ph = kx0 * dx + ky0 * dy;
            psi_[(size_t)iy * nx_ + ix] = g * cd(std::cos(ph), std::sin(ph));
        }
    }
    normalize();
}

void TDSE2D::setWavefunction(const std::vector<std::complex<double>>& psi) {
    size_t sz = (size_t)nx_ * (size_t)ny_;
    psi_.assign(sz, cd(0.0, 0.0));
    for (size_t i = 0; i < std::min(sz, psi.size()); i++) psi_[i] = psi[i];
}

std::vector<double> TDSE2D::probability() const {
    std::vector<double> p(psi_.size());
    for (size_t i = 0; i < psi_.size(); i++) p[i] = std::norm(psi_[i]);
    return p;
}

double TDSE2D::norm() const {
    double s = 0.0;
    for (const auto& v : psi_) s += std::norm(v);
    return s * dx_ * dy_;
}

double TDSE2D::expectationX() const {
    double s = 0.0;
    for (int iy = 0; iy < ny_; iy++)
        for (int ix = 0; ix < nx_; ix++) s += x(ix) * std::norm(psi_[(size_t)iy * nx_ + ix]);
    return s * dx_ * dy_;
}

double TDSE2D::expectationY() const {
    double s = 0.0;
    for (int iy = 0; iy < ny_; iy++)
        for (int ix = 0; ix < nx_; ix++) s += y(iy) * std::norm(psi_[(size_t)iy * nx_ + ix]);
    return s * dx_ * dy_;
}

double TDSE2D::widthX() const {
    double xm = expectationX();
    double s = 0.0;
    for (int iy = 0; iy < ny_; iy++)
        for (int ix = 0; ix < nx_; ix++) {
            double d = x(ix) - xm;
            s += d * d * std::norm(psi_[(size_t)iy * nx_ + ix]);
        }
    return std::sqrt(std::max(0.0, s * dx_ * dy_));
}

double TDSE2D::widthY() const {
    double ym = expectationY();
    double s = 0.0;
    for (int iy = 0; iy < ny_; iy++)
        for (int ix = 0; ix < nx_; ix++) {
            double d = y(iy) - ym;
            s += d * d * std::norm(psi_[(size_t)iy * nx_ + ix]);
        }
    return std::sqrt(std::max(0.0, s * dx_ * dy_));
}

double TDSE2D::kineticEnergy() const {
    double tx = 0.0, ty = 0.0;
    for (int iy = 0; iy < ny_; iy++) {
        for (int ix = 0; ix < nx_ - 1; ix++) {
            size_t k = (size_t)iy * nx_ + ix;
            double th = 0.5 * charge_ * (Ax_[k] + Ax_[k + 1]) * dx_ / hbar_;
            cd hop = std::polar(1.0, -th);
            cd d = hop * psi_[k + 1] - psi_[k];
            tx += std::norm(d);
        }
    }
    for (int iy = 0; iy < ny_ - 1; iy++) {
        for (int ix = 0; ix < nx_; ix++) {
            size_t k = (size_t)iy * nx_ + ix;
            size_t k2 = k + (size_t)nx_;
            double th = 0.5 * charge_ * (Ay_[k] + Ay_[k2]) * dy_ / hbar_;
            cd hop = std::polar(1.0, -th);
            cd d = hop * psi_[k2] - psi_[k];
            ty += std::norm(d);
        }
    }
    double prefX = (hbar_ * hbar_ / (2.0 * mass_)) * (dy_ / dx_);
    double prefY = (hbar_ * hbar_ / (2.0 * mass_)) * (dx_ / dy_);
    return prefX * tx + prefY * ty;
}

double TDSE2D::potentialEnergy() const {
    double s = 0.0;
    for (size_t k = 0; k < psi_.size(); k++) s += V_[k] * std::norm(psi_[k]);
    return s * dx_ * dy_;
}

double TDSE2D::totalEnergy() const { return kineticEnergy() + potentialEnergy(); }

namespace {

// Applies the CN step for a pure 1D kinetic operator along a line:
//   (I + i T tau/(2 hbar)) psi_new = (I - i T tau/(2 hbar)) psi
// with T the link-variable (Peierls) nearest-neighbour Laplacian. Dirichlet ends.
bool cnKineticLineStep(std::vector<cd>& line, int n, double dx, double tau,
                       double hbar, double mass, double charge, const std::vector<double>& A,
                       std::vector<cd>& lower, std::vector<cd>& diag, std::vector<cd>& upper,
                       std::vector<cd>& rhs, std::vector<cd>& cp, std::vector<cd>& dp) {
    const double c = hbar * hbar / (2.0 * mass * dx * dx);
    const double tH = tau / (2.0 * hbar);
    const cd ii(0.0, tH);
    for (int j = 0; j < n; j++) {
        if (j == 0 || j == n - 1) {
            line[(size_t)j] = cd(0.0, 0.0);
            diag[(size_t)j] = cd(1.0, 0.0);
            lower[(size_t)j] = cd(0.0, 0.0);
            upper[(size_t)j] = cd(0.0, 0.0);
            rhs[(size_t)j] = cd(0.0, 0.0);
            continue;
        }
        double th_p = 0.5 * charge * (A[(size_t)j] + A[(size_t)(j + 1)]) * dx / hbar;
        double th_m = 0.5 * charge * (A[(size_t)(j - 1)] + A[(size_t)j]) * dx / hbar;
        cd hop_p = std::polar(1.0, -th_p);
        cd hop_m = std::polar(1.0, th_m);
        cd tpsi = c * (2.0 * line[(size_t)j] - hop_p * line[(size_t)(j + 1)] - hop_m * line[(size_t)(j - 1)]);
        rhs[(size_t)j] = line[(size_t)j] - ii * tpsi;
        diag[(size_t)j] = cd(1.0, 0.0) + ii * (2.0 * c);
        upper[(size_t)j] = ii * (-c * hop_p);
        lower[(size_t)j] = ii * (-c * hop_m);
    }
    return tridiagonalSolve(lower, diag, upper, rhs, line, n, cp, dp);
}

} // namespace

void TDSE2D::stepCrankNicolson(double dt) {
    if (nx_ < 3 || ny_ < 3) return;
    // ---- Symmetric Strang split:  Tx(dt/2) Ty(dt/2) V(dt) Ty(dt/2) Tx(dt/2) ----
    // Each T_axis sweep is an exact unitary Crank-Nicolson solve of the tridiagonal
    // link-variable (Peierls) kinetic operator along every grid line.
    std::vector<cd> line, lower, diag, upper, rhs, cp, dp;
    std::vector<double> aline;
    auto xSweep = [&](double tau) {
        int n = nx_;
        line.resize((size_t)n); lower.resize((size_t)n); diag.resize((size_t)n);
        upper.resize((size_t)n); rhs.resize((size_t)n); aline.resize((size_t)n);
        for (int iy = 1; iy < ny_ - 1; iy++) {
            for (int ix = 0; ix < nx_; ix++) {
                size_t k = (size_t)iy * nx_ + ix;
                line[(size_t)ix] = psi_[k];
                aline[(size_t)ix] = Ax_[k];
            }
            cnKineticLineStep(line, n, dx_, tau, hbar_, mass_, charge_, aline,
                              lower, diag, upper, rhs, cp, dp);
            for (int ix = 0; ix < nx_; ix++) psi_[(size_t)iy * nx_ + ix] = line[(size_t)ix];
        }
    };
    auto ySweep = [&](double tau) {
        int n = ny_;
        line.resize((size_t)n); lower.resize((size_t)n); diag.resize((size_t)n);
        upper.resize((size_t)n); rhs.resize((size_t)n); aline.resize((size_t)n);
        for (int ix = 1; ix < nx_ - 1; ix++) {
            for (int iy = 0; iy < ny_; iy++) {
                size_t k = (size_t)iy * nx_ + ix;
                line[(size_t)iy] = psi_[k];
                aline[(size_t)iy] = Ay_[k];
            }
            cnKineticLineStep(line, n, dy_, tau, hbar_, mass_, charge_, aline,
                              lower, diag, upper, rhs, cp, dp);
            for (int iy = 0; iy < ny_; iy++) psi_[(size_t)iy * nx_ + ix] = line[(size_t)iy];
        }
    };
    xSweep(dt * 0.5);
    ySweep(dt * 0.5);
    // full potential phase exp(-i (V - i W) dt / hbar)
    for (size_t k = 0; k < psi_.size(); k++) {
        double re = -W_[k] * dt / hbar_;
        double im = -V_[k] * dt / hbar_;
        if (re < -740.0) { psi_[k] = cd(0.0, 0.0); continue; }
        psi_[k] *= cd(std::cos(im), std::sin(im)) * std::exp(re);
    }
    ySweep(dt * 0.5);
    xSweep(dt * 0.5);
    // enforce Dirichlet boundary
    for (int ix = 0; ix < nx_; ix++) {
        psi_[(size_t)ix] = cd(0.0, 0.0);
        psi_[(size_t)(ny_ - 1) * nx_ + ix] = cd(0.0, 0.0);
    }
    for (int iy = 0; iy < ny_; iy++) {
        psi_[(size_t)iy * nx_] = cd(0.0, 0.0);
        psi_[(size_t)iy * nx_ + (nx_ - 1)] = cd(0.0, 0.0);
    }
}

void TDSE2D::stepSplitOperator(double dt) {
    if (nx_ < 3 || ny_ < 3) return;
    double ax0 = Ax_[0], ay0 = Ay_[0];
    bool uniform = true;
    for (size_t k = 1; k < Ax_.size(); k++) {
        if (std::fabs(Ax_[k] - ax0) > 1e-13 || std::fabs(Ay_[k] - ay0) > 1e-13) { uniform = false; break; }
    }
    double kxShift = uniform ? charge_ * ax0 / hbar_ : 0.0;
    double kyShift = uniform ? charge_ * ay0 / hbar_ : 0.0;
    auto potHalf = [&](double frac) {
        for (size_t k = 0; k < psi_.size(); k++) {
            psi_[k] *= std::exp(cd(-W_[k] * dt * frac / hbar_, -V_[k] * dt * frac / hbar_));
        }
    };
    potHalf(0.5);
    std::vector<cd> buf = psi_;
    fft2(buf, nx_, ny_, false);
    double dkx = 2.0 * PI / ((double)nx_ * dx_);
    double dky = 2.0 * PI / ((double)ny_ * dy_);
    for (int iy = 0; iy < ny_; iy++) {
        double ky = (double)(iy < ny_ / 2 ? iy : iy - ny_) * dky - kyShift;
        for (int ix = 0; ix < nx_; ix++) {
            double kx = (double)(ix < nx_ / 2 ? ix : ix - nx_) * dkx - kxShift;
            double ek = hbar_ * hbar_ * (kx * kx + ky * ky) / (2.0 * mass_);
            buf[(size_t)iy * nx_ + ix] *= std::exp(cd(0.0, -ek * dt / hbar_));
        }
    }
    fft2(buf, nx_, ny_, true);
    psi_.swap(buf);
    potHalf(0.5);
    for (int ix = 0; ix < nx_; ix++) {
        psi_[(size_t)ix] = cd(0.0, 0.0);
        psi_[(size_t)(ny_ - 1) * nx_ + ix] = cd(0.0, 0.0);
    }
    for (int iy = 0; iy < ny_; iy++) {
        psi_[(size_t)iy * nx_] = cd(0.0, 0.0);
        psi_[(size_t)iy * nx_ + (nx_ - 1)] = cd(0.0, 0.0);
    }
}

bool TDSE2D::stepImaginaryTime(double dtau, bool renormalize) {
    if (nx_ < 3 || ny_ < 3 || dtau <= 0.0) return false;
    // Strang splitting of exp(-dtau H / hbar) for a real scalar potential V:
    //   exp(-dtau V/2h) * Kx * Ky * exp(-dtau V/2h),
    // where each 1D kinetic factor K_axis = (I + s T_axis)^{-1} (I - s T_axis) with
    // s = dtau/(2 hbar) is the Crank-Nicolson rational approximation to
    // exp(-dtau T_axis / hbar).  The sweeps use Dirichlet endpoints and Peierls link
    // phases, so the discrete ground state respects the box boundaries exactly
    // (unlike a periodic FFT kinetic step, which is only valid for vanishing
    // boundary amplitude).  |(1 - x)/(1 + x)| < 1 for every kinetic eigenvalue x > 0,
    // so the scheme is unconditionally stable; the potential factors can be large
    // and are renormalised after every step.
    auto potHalf = [&](double frac) {
        for (size_t k = 0; k < psi_.size(); k++) {
            double e = -V_[k] * dtau * frac / (2.0 * hbar_);
            if (e > 700.0) e = 700.0;
            psi_[k] *= std::exp(e);
        }
    };
    // Apply the imaginary-time CN filter along one line.
    auto imagLine = [&](std::vector<cd>& line, int n, double hstep, const std::vector<double>& A,
                        std::vector<cd>& lower, std::vector<cd>& diag, std::vector<cd>& upper,
                        std::vector<cd>& rhs, std::vector<cd>& cp, std::vector<cd>& dp) {
        const double c = hbar_ * hbar_ / (2.0 * mass_ * hstep * hstep);
        const double s = dtau / (2.0 * hbar_);
        for (int j = 0; j < n; j++) {
            if (j == 0 || j == n - 1) {
                line[(size_t)j] = cd(0.0, 0.0);
                diag[(size_t)j] = cd(1.0, 0.0);
                lower[(size_t)j] = cd(0.0, 0.0);
                upper[(size_t)j] = cd(0.0, 0.0);
                rhs[(size_t)j] = cd(0.0, 0.0);
                continue;
            }
            double th_p = 0.5 * charge_ * (A[(size_t)j] + A[(size_t)(j + 1)]) * hstep / hbar_;
            double th_m = 0.5 * charge_ * (A[(size_t)(j - 1)] + A[(size_t)j]) * hstep / hbar_;
            cd hop_p = std::polar(1.0, -th_p);
            cd hop_m = std::polar(1.0, th_m);
            cd tpsi = c * (2.0 * line[(size_t)j] - hop_p * line[(size_t)(j + 1)] - hop_m * line[(size_t)(j - 1)]);
            rhs[(size_t)j] = line[(size_t)j] - s * tpsi;
            diag[(size_t)j] = cd(1.0 + s * 2.0 * c, 0.0);
            upper[(size_t)j] = -s * c * hop_p;
            lower[(size_t)j] = -s * c * hop_m;
        }
        tridiagonalSolve(lower, diag, upper, rhs, line, n, cp, dp);
        line[0] = cd(0.0, 0.0);
        line[(size_t)(n - 1)] = cd(0.0, 0.0);
    };
    potHalf(1.0);
    std::vector<cd> line, lower, diag, upper, rhs, cp, dp;
    std::vector<double> aline;
    // x sweeps
    {
        int n = nx_;
        line.resize((size_t)n); lower.resize((size_t)n); diag.resize((size_t)n);
        upper.resize((size_t)n); rhs.resize((size_t)n); aline.resize((size_t)n);
        for (int iy = 1; iy < ny_ - 1; iy++) {
            for (int ix = 0; ix < nx_; ix++) {
                size_t k = (size_t)iy * nx_ + ix;
                line[(size_t)ix] = psi_[k];
                aline[(size_t)ix] = Ax_[k];
            }
            imagLine(line, n, dx_, aline, lower, diag, upper, rhs, cp, dp);
            for (int ix = 0; ix < nx_; ix++) psi_[(size_t)iy * nx_ + ix] = line[(size_t)ix];
        }
    }
    // y sweeps
    {
        int n = ny_;
        line.resize((size_t)n); lower.resize((size_t)n); diag.resize((size_t)n);
        upper.resize((size_t)n); rhs.resize((size_t)n); aline.resize((size_t)n);
        for (int ix = 1; ix < nx_ - 1; ix++) {
            for (int iy = 0; iy < ny_; iy++) {
                size_t k = (size_t)iy * nx_ + ix;
                line[(size_t)iy] = psi_[k];
                aline[(size_t)iy] = Ay_[k];
            }
            imagLine(line, n, dy_, aline, lower, diag, upper, rhs, cp, dp);
            for (int iy = 0; iy < ny_; iy++) psi_[(size_t)iy * nx_ + ix] = line[(size_t)iy];
        }
    }
    for (int ix = 0; ix < nx_; ix++) {
        psi_[(size_t)ix] = cd(0.0, 0.0);
        psi_[(size_t)(ny_ - 1) * nx_ + ix] = cd(0.0, 0.0);
    }
    for (int iy = 0; iy < ny_; iy++) {
        psi_[(size_t)iy * nx_] = cd(0.0, 0.0);
        psi_[(size_t)iy * nx_ + (nx_ - 1)] = cd(0.0, 0.0);
    }
    potHalf(1.0);
    if (renormalize) normalize();
    return true;
}

// ===========================================================================
// 5. Boys function + McMurchie-Davidson Hermite Gaussian integrals
// ===========================================================================

double boysFunction(int n, double T) {
    if (n < 0) return 0.0;
    if (T < 1e-12) {
        double dn = (double)n;
        return 1.0 / (2.0 * dn + 1.0) - T / (2.0 * dn + 3.0) + 0.5 * T * T / (2.0 * dn + 5.0);
    }
    if (T < 25.0) {
        // F_n(T) = exp(-T) (2n-1)!! sum_k (2T)^k / (2n+2k+1)!!  (all terms positive -> no cancellation)
        // k = 0 term is (2n-1)!!/(2n+1)!! = 1/(2n+1).
        double term = 1.0 / (2.0 * (double)n + 1.0);
        double sum = term;
        for (int k = 1; k < 4000; k++) {
            term *= (2.0 * T) / (2.0 * (double)n + 2.0 * (double)k + 1.0);
            sum += term;
            if (term < 1e-17 * sum) break;
        }
        return std::exp(-T) * sum;
    }
    // Large T: F_0 from erf (exponentially accurate), upward recurrence is stable for T >= 25.
    double eT = std::exp(-T);
    double F = 0.5 * std::sqrt(PI / T) * std::erf(std::sqrt(T));
    for (int m = 1; m <= n; m++) F = ((2.0 * (double)m - 1.0) * F - eT) / (2.0 * T);
    return F;
}

namespace {

// Hermite expansion coefficients E_t^{i,j}(a,b; A-B) for one Cartesian axis:
//   (x-A)^i (x-B)^j exp(-a(x-A)^2 - b(x-B)^2) = sum_t E_t^{i,j} d_t/dP_x^t exp(-p (x-P)^2)
// Recursion (McMurchie-Davidson 1978):
//   E_t^{i+1,j} = X_A E_t^{i,j} + (1/2p) E_{t-1}^{i,j} + (t+1) E_{t+1}^{i,j},  X_A = P - A
//   E_t^{i,j+1} = X_B E_t^{i,j} + (1/2p) E_{t-1}^{i,j} + (t+1) E_{t+1}^{i,j},  X_B = P - B
// with E_0^{0,0} = exp(-mu (A-B)^2), mu = ab/p, p = a+b.
struct ETable1D {
    int imax = 0, jmax = 0, tmax = 0;
    std::vector<double> e;
    void init(int im, int jm) {
        imax = im; jmax = jm; tmax = im + jm;
        e.assign((size_t)(im + 1) * (size_t)(jm + 1) * (size_t)(tmax + 1), 0.0);
    }
    inline double get(int i, int j, int t) const {
        if (i < 0 || j < 0 || t < 0 || t > i + j || t > tmax) return 0.0;
        return e[((size_t)i * (size_t)(jmax + 1) + (size_t)j) * (size_t)(tmax + 1) + (size_t)t];
    }
    inline void set(int i, int j, int t, double v) {
        e[((size_t)i * (size_t)(jmax + 1) + (size_t)j) * (size_t)(tmax + 1) + (size_t)t] = v;
    }
};

ETable1D makeETable(double a, double b, double xab, int imax, int jmax) {
    ETable1D t;
    t.init(imax, jmax);
    double p = a + b;
    double mu = a * b / p;
    double K = std::exp(-mu * xab * xab);
    double XA = -b * xab / p;  // P - A = b (B - A) / p
    double XB = a * xab / p;   // P - B = a (A - B) / p
    double inv2p = 1.0 / (2.0 * p);
    t.set(0, 0, 0, K);
    for (int i = 0; i < imax; i++)
        for (int tt = 0; tt <= i + 1; tt++) {
            double v = XA * t.get(i, 0, tt) + inv2p * t.get(i, 0, tt - 1) +
                       (double)(tt + 1) * t.get(i, 0, tt + 1);
            t.set(i + 1, 0, tt, v);
        }
    for (int i = 0; i <= imax; i++)
        for (int j = 0; j < jmax; j++)
            for (int tt = 0; tt <= i + j + 1; tt++) {
                double v = XB * t.get(i, j, tt) + inv2p * t.get(i, j, tt - 1) +
                           (double)(tt + 1) * t.get(i, j, tt + 1);
                t.set(i, j + 1, tt, v);
            }
    return t;
}

struct E3D {
    ETable1D ex, ey, ez;
    double p = 1.0;
    double pref = 1.0; // (pi/p)^(3/2)
};

E3D makeE3D(const int la[3], const int lb[3], double a, double b,
            const double A[3], const double B[3], int extraJ) {
    E3D t;
    t.p = a + b;
    t.pref = std::pow(PI / t.p, 1.5);
    t.ex = makeETable(a, b, A[0] - B[0], la[0], lb[0] + extraJ);
    t.ey = makeETable(a, b, A[1] - B[1], la[1], lb[1] + extraJ);
    t.ez = makeETable(a, b, A[2] - B[2], la[2], lb[2] + extraJ);
    return t;
}

inline double overlap3D(const E3D& t, const int la[3], const int lb[3]) {
    return t.pref * t.ex.get(la[0], lb[0], 0) * t.ey.get(la[1], lb[1], 0) * t.ez.get(la[2], lb[2], 0);
}

// R_{tuv}^{(n)}(alpha, R) = d^t/dR_x^t d^u/dR_y^u d^v/dR_z^v F_n(alpha |R|^2),
// with R_{000}^{(n)} = F_n, d/dR_x F_n = -2 alpha R_x F_{n+1}.
double hermiteR(int t, int u, int v, int n, double alpha, const double R[3]) {
    if (t < 0 || u < 0 || v < 0) return 0.0;
    if (t == 0 && u == 0 && v == 0)
        return boysFunction(n, alpha * (R[0] * R[0] + R[1] * R[1] + R[2] * R[2]));
    if (t > 0) {
        double r = -2.0 * alpha * R[0] * hermiteR(t - 1, u, v, n + 1, alpha, R);
        if (t > 1) r -= 2.0 * alpha * (double)(t - 1) * hermiteR(t - 2, u, v, n + 1, alpha, R);
        return r;
    }
    if (u > 0) {
        double r = -2.0 * alpha * R[1] * hermiteR(t, u - 1, v, n + 1, alpha, R);
        if (u > 1) r -= 2.0 * alpha * (double)(u - 1) * hermiteR(t, u - 2, v, n + 1, alpha, R);
        return r;
    }
    double r = -2.0 * alpha * R[2] * hermiteR(t, u, v - 1, n + 1, alpha, R);
    if (v > 1) r -= 2.0 * alpha * (double)(v - 1) * hermiteR(t, u, v - 2, n + 1, alpha, R);
    return r;
}

} // namespace

// ---- primitive integrals (unnormalised Cartesian Gaussians) ----

double primitiveOverlap(const int la[3], double alpha, const double A[3],
                        const int lb[3], double beta, const double B[3]) {
    E3D t = makeE3D(la, lb, alpha, beta, A, B, 0);
    return overlap3D(t, la, lb);
}

double primitiveKinetic(const int la[3], double alpha, const double A[3],
                        const int lb[3], double beta, const double B[3]) {
    E3D t = makeE3D(la, lb, alpha, beta, A, B, 2);
    double total = 0.0;
    for (int d = 0; d < 3; d++) {
        double s0 = overlap3D(t, la, lb);
        int plus[3] = {lb[0], lb[1], lb[2]};
        plus[d] = lb[d] + 2;
        double sPlus = overlap3D(t, la, plus);
        double sMinus = 0.0;
        if (lb[d] >= 2) {
            int minus[3] = {lb[0], lb[1], lb[2]};
            minus[d] = lb[d] - 2;
            sMinus = overlap3D(t, la, minus);
        }
        double j = (double)lb[d];
        // d^2/dx^2 [(x-B)^j e^{-b(x-B)^2}] = [j(j-1)(x-B)^{j-2} - 2b(2j+1)(x-B)^j + 4b^2 (x-B)^{j+2}] e
        double second = j * (j - 1.0) * sMinus - 2.0 * beta * (2.0 * j + 1.0) * s0 + 4.0 * beta * beta * sPlus;
        total += -0.5 * second;
    }
    return total;
}

double primitiveNuclear(const int la[3], double alpha, const double A[3],
                        const int lb[3], double beta, const double B[3],
                        const double C[3], double Z) {
    E3D t = makeE3D(la, lb, alpha, beta, A, B, 0);
    double p = alpha + beta;
    double P[3], R[3];
    for (int d = 0; d < 3; d++) {
        P[d] = (alpha * A[d] + beta * B[d]) / p;
        R[d] = P[d] - C[d];
    }
    double sum = 0.0;
    for (int tx = 0; tx <= la[0] + lb[0]; tx++)
        for (int uy = 0; uy <= la[1] + lb[1]; uy++)
            for (int vz = 0; vz <= la[2] + lb[2]; vz++) {
                double e = t.ex.get(la[0], lb[0], tx) * t.ey.get(la[1], lb[1], uy) *
                           t.ez.get(la[2], lb[2], vz);
                if (e == 0.0) continue;
                sum += e * hermiteR(tx, uy, vz, 0, p, R);
            }
    return -Z * (2.0 * PI / p) * sum;
}

double primitiveERI(const int la[3], double alpha, const double A[3],
                    const int lb[3], double beta, const double B[3],
                    const int lc[3], double gamma, const double C[3],
                    const int ld[3], double delta, const double D[3]) {
    E3D tab = makeE3D(la, lb, alpha, beta, A, B, 0);
    E3D tcd = makeE3D(lc, ld, gamma, delta, C, D, 0);
    double p = alpha + beta;
    double q = gamma + delta;
    double alpha2 = p * q / (p + q);
    double W[3];
    for (int d = 0; d < 3; d++) {
        double Px = (alpha * A[d] + beta * B[d]) / p;
        double Qx = (gamma * C[d] + delta * D[d]) / q;
        W[d] = Px - Qx;
    }
    double total = 0.0;
    for (int tx = 0; tx <= la[0] + lb[0]; tx++)
        for (int uy = 0; uy <= la[1] + lb[1]; uy++)
            for (int vz = 0; vz <= la[2] + lb[2]; vz++) {
                double e1 = tab.ex.get(la[0], lb[0], tx) * tab.ey.get(la[1], lb[1], uy) *
                            tab.ez.get(la[2], lb[2], vz);
                if (e1 == 0.0) continue;
                for (int Tx = 0; Tx <= lc[0] + ld[0]; Tx++)
                    for (int Uy = 0; Uy <= lc[1] + ld[1]; Uy++)
                        for (int Vz = 0; Vz <= lc[2] + ld[2]; Vz++) {
                            double e2 = tcd.ex.get(lc[0], ld[0], Tx) * tcd.ey.get(lc[1], ld[1], Uy) *
                                        tcd.ez.get(lc[2], ld[2], Vz);
                            if (e2 == 0.0) continue;
                            double sign = ((Tx + Uy + Vz) & 1) ? -1.0 : 1.0;
                            total += e1 * e2 * sign * hermiteR(tx + Tx, uy + Uy, vz + Vz, 0, alpha2, W);
                        }
            }
    double pref = 2.0 * std::pow(PI, 2.5) / (p * q * std::sqrt(p + q));
    return pref * total;
}

// ===========================================================================
// 6. Contracted basis functions, STO-3G table, molecules, molecular integrals
// ===========================================================================

double primitiveNorm(int lx, int ly, int lz, double alpha) {
    int L = lx + ly + lz;
    auto df = [](int nn) {
        double r = 1.0;
        for (int k = nn; k > 1; k -= 2) r *= (double)k;
        return r;
    };
    double denom = df(2 * lx - 1) * df(2 * ly - 1) * df(2 * lz - 1);
    return std::pow(2.0 * alpha / PI, 0.75) * std::sqrt(std::pow(4.0 * alpha, (double)L) / denom);
}

double overlapIntegral(const QDBasisFunction& a, const QDBasisFunction& b) {
    int la[3] = {a.lx, a.ly, a.lz};
    int lb[3] = {b.lx, b.ly, b.lz};
    double s = 0.0;
    for (const auto& pa : a.prims)
        for (const auto& pb : b.prims)
            s += pa.coeff * pb.coeff * primitiveOverlap(la, pa.alpha, a.center, lb, pb.alpha, b.center);
    return s;
}

double kineticIntegral(const QDBasisFunction& a, const QDBasisFunction& b) {
    int la[3] = {a.lx, a.ly, a.lz};
    int lb[3] = {b.lx, b.ly, b.lz};
    double s = 0.0;
    for (const auto& pa : a.prims)
        for (const auto& pb : b.prims)
            s += pa.coeff * pb.coeff * primitiveKinetic(la, pa.alpha, a.center, lb, pb.alpha, b.center);
    return s;
}

double nuclearIntegral(const QDBasisFunction& a, const QDBasisFunction& b, const double C[3], double Z) {
    int la[3] = {a.lx, a.ly, a.lz};
    int lb[3] = {b.lx, b.ly, b.lz};
    double s = 0.0;
    for (const auto& pa : a.prims)
        for (const auto& pb : b.prims)
            s += pa.coeff * pb.coeff * primitiveNuclear(la, pa.alpha, a.center, lb, pb.alpha, b.center, C, Z);
    return s;
}

double eriIntegral(const QDBasisFunction& a, const QDBasisFunction& b,
                   const QDBasisFunction& c, const QDBasisFunction& d) {
    int la[3] = {a.lx, a.ly, a.lz};
    int lb[3] = {b.lx, b.ly, b.lz};
    int lc[3] = {c.lx, c.ly, c.lz};
    int ld[3] = {d.lx, d.ly, d.lz};
    double s = 0.0;
    for (const auto& pa : a.prims)
        for (const auto& pb : b.prims)
            for (const auto& pc : c.prims)
                for (const auto& pd : d.prims)
                    s += pa.coeff * pb.coeff * pc.coeff * pd.coeff *
                         primitiveERI(la, pa.alpha, a.center, lb, pb.alpha, b.center,
                                      lc, pc.alpha, c.center, ld, pd.alpha, d.center);
    return s;
}

double dipoleIntegral(const QDBasisFunction& a, const QDBasisFunction& b, int axis) {
    int la[3] = {a.lx, a.ly, a.lz};
    int lb[3] = {b.lx, b.ly, b.lz};
    double s = 0.0;
    for (const auto& pa : a.prims)
        for (const auto& pb : b.prims) {
            double ov = primitiveOverlap(la, pa.alpha, a.center, lb, pb.alpha, b.center);
            int lap[3] = {la[0], la[1], la[2]};
            lap[axis] += 1;
            double ovp = primitiveOverlap(lap, pa.alpha, a.center, lb, pb.alpha, b.center);
            s += pa.coeff * pb.coeff * (ovp + a.center[axis] * ov);
        }
    return s;
}

void normalizeBasisFunction(QDBasisFunction& f) {
    double s = overlapIntegral(f, f);
    if (s <= 0.0) return;
    double scale = 1.0 / std::sqrt(s);
    for (auto& p : f.prims) p.coeff *= scale;
}

QDBasisFunction makeContractedBasisFunction(int lx, int ly, int lz, const double center[3],
                                            const std::vector<double>& alphas,
                                            const std::vector<double>& coeffs) {
    QDBasisFunction f;
    f.lx = lx; f.ly = ly; f.lz = lz;
    for (int d = 0; d < 3; d++) f.center[d] = center[d];
    size_t m = std::min(alphas.size(), coeffs.size());
    for (size_t k = 0; k < m; k++) {
        QDPrimitive p;
        p.alpha = alphas[k];
        p.coeff = coeffs[k] * primitiveNorm(lx, ly, lz, alphas[k]);
        f.prims.push_back(p);
    }
    normalizeBasisFunction(f);
    return f;
}

namespace {

// STO-3G shell table (Hehre, Stewart, Pople, J. Chem. Phys. 51, 2657 (1969);
// EMSL Basis Set Exchange values for H..Ne).  "sp" shells use the same three
// exponents for 2s and 2p with distinct contraction coefficients.
struct STO3GShell {
    bool sp = false;
    double alpha[3] = {0, 0, 0};
    double sCoeff[3] = {0, 0, 0};
    double pCoeff[3] = {0, 0, 0};
};
struct STO3GElement {
    const char* symbol;
    int Z;
    int nShells;
    STO3GShell shells[2];
};

const STO3GElement STO3G_TABLE[10] = {
    {"H", 1, 1, {{false, {3.42525091, 0.62391373, 0.16885540}, {0.15432897, 0.53532814, 0.44463454}, {0, 0, 0}}, {}}},
    {"He", 2, 1, {{false, {6.36242139, 1.15892300, 0.31364979}, {0.15432897, 0.53532814, 0.44463454}, {0, 0, 0}}, {}}},
    {"Li", 3, 2, {{false, {16.1195750, 2.9362007, 0.7946505}, {0.15432897, 0.53532814, 0.44463454}, {0, 0, 0}},
                  {true, {0.6362897, 0.1478601, 0.0480887}, {-0.09996723, 0.39951283, 0.70011547}, {0.15591627, 0.60768372, 0.39195739}}}},
    {"Be", 4, 2, {{false, {30.1678710, 5.4951153, 1.4871927}, {0.15432897, 0.53532814, 0.44463454}, {0, 0, 0}},
                  {true, {1.3148331, 0.3055389, 0.0993707}, {-0.09996723, 0.39951283, 0.70011547}, {0.15591627, 0.60768372, 0.39195739}}}},
    {"B", 5, 2, {{false, {48.7911130, 8.8873622, 2.4052670}, {0.15432897, 0.53532814, 0.44463454}, {0, 0, 0}},
                 {true, {2.2369561, 0.5198205, 0.1690618}, {-0.09996723, 0.39951283, 0.70011547}, {0.15591627, 0.60768372, 0.39195739}}}},
    {"C", 6, 2, {{false, {71.6168370, 13.0450960, 3.5305122}, {0.15432897, 0.53532814, 0.44463454}, {0, 0, 0}},
                 {true, {2.9412494, 0.6834831, 0.2222899}, {-0.09996723, 0.39951283, 0.70011547}, {0.15591627, 0.60768372, 0.39195739}}}},
    {"N", 7, 2, {{false, {99.1061690, 18.0523120, 4.8856602}, {0.15432897, 0.53532814, 0.44463454}, {0, 0, 0}},
                 {true, {3.7804559, 0.8784966, 0.2857144}, {-0.09996723, 0.39951283, 0.70011547}, {0.15591627, 0.60768372, 0.39195739}}}},
    {"O", 8, 2, {{false, {130.7093200, 23.8088610, 6.4436083}, {0.15432897, 0.53532814, 0.44463454}, {0, 0, 0}},
                 {true, {5.0331513, 1.1695961, 0.3803890}, {-0.09996723, 0.39951283, 0.70011547}, {0.15591627, 0.60768372, 0.39195739}}}},
    {"F", 9, 2, {{false, {166.6791300, 30.3608120, 8.2168207}, {0.15432897, 0.53532814, 0.44463454}, {0, 0, 0}},
                 {true, {6.4648032, 1.5022812, 0.4885885}, {-0.09996723, 0.39951283, 0.70011547}, {0.15591627, 0.60768372, 0.39195739}}}},
    {"Ne", 10, 2, {{false, {207.0156100, 37.7081510, 10.2052970}, {0.15432897, 0.53532814, 0.44463454}, {0, 0, 0}},
                   {true, {8.2463151, 1.9162662, 0.6232293}, {-0.09996723, 0.39951283, 0.70011547}, {0.15591627, 0.60768372, 0.39195739}}}},
};

} // namespace

QDBasisSet makeSTO3GBasis(const std::vector<QDAtom>& atoms) {
    QDBasisSet bs;
    bs.atoms = atoms;
    for (const auto& at : atoms) {
        if (at.Z < 1 || at.Z > 10) continue;
        const STO3GElement& el = STO3G_TABLE[at.Z - 1];
        for (int s = 0; s < el.nShells; s++) {
            const STO3GShell& sh = el.shells[s];
            std::vector<double> al(sh.alpha, sh.alpha + 3);
            std::vector<double> cs(sh.sCoeff, sh.sCoeff + 3);
            bs.funcs.push_back(makeContractedBasisFunction(0, 0, 0, at.pos, al, cs));
            if (sh.sp) {
                std::vector<double> cp(sh.pCoeff, sh.pCoeff + 3);
                bs.funcs.push_back(makeContractedBasisFunction(1, 0, 0, at.pos, al, cp));
                bs.funcs.push_back(makeContractedBasisFunction(0, 1, 0, at.pos, al, cp));
                bs.funcs.push_back(makeContractedBasisFunction(0, 0, 1, at.pos, al, cp));
            }
        }
    }
    return bs;
}

std::vector<QDAtom> atomsH2(double rBohr) {
    std::vector<QDAtom> a(2);
    a[0].Z = 1; a[0].pos[0] = 0.0; a[0].pos[1] = 0.0; a[0].pos[2] = 0.0;
    a[1].Z = 1; a[1].pos[0] = rBohr; a[1].pos[1] = 0.0; a[1].pos[2] = 0.0;
    return a;
}

std::vector<QDAtom> atomsLiH(double rBohr) {
    std::vector<QDAtom> a(2);
    a[0].Z = 3; a[0].pos[0] = 0.0; a[0].pos[1] = 0.0; a[0].pos[2] = 0.0;
    a[1].Z = 1; a[1].pos[0] = 0.0; a[1].pos[1] = 0.0; a[1].pos[2] = rBohr;
    return a;
}

std::vector<QDAtom> atomsH2O(double rOHBohr, double angleDeg) {
    double half = 0.5 * angleDeg * PI / 180.0;
    double s = std::sin(half), c = std::cos(half);
    std::vector<QDAtom> a(3);
    a[0].Z = 8; a[0].pos[0] = 0.0; a[0].pos[1] = 0.0; a[0].pos[2] = 0.0;
    a[1].Z = 1; a[1].pos[0] = rOHBohr * s; a[1].pos[1] = 0.0; a[1].pos[2] = rOHBohr * c;
    a[2].Z = 1; a[2].pos[0] = -rOHBohr * s; a[2].pos[1] = 0.0; a[2].pos[2] = rOHBohr * c;
    return a;
}

QDBasisSet moleculeHe() {
    std::vector<QDAtom> a(1);
    a[0].Z = 2; a[0].pos[0] = 0.0; a[0].pos[1] = 0.0; a[0].pos[2] = 0.0;
    return makeSTO3GBasis(a);
}
QDBasisSet moleculeH2(double rBohr) { return makeSTO3GBasis(atomsH2(rBohr)); }
QDBasisSet moleculeLiH(double rBohr) { return makeSTO3GBasis(atomsLiH(rBohr)); }
QDBasisSet moleculeH2O(double rOHBohr, double angleDeg) { return makeSTO3GBasis(atomsH2O(rOHBohr, angleDeg)); }
QDBasisSet moleculeH2OExperimental() { return moleculeH2O(angstromToBohr(0.9572), 104.52); }

MolecularIntegrals computeIntegrals(const QDBasisSet& bs) {
    MolecularIntegrals mi;
    int n = bs.nBasis();
    mi.n = n;
    size_t n2 = (size_t)n * (size_t)n;
    size_t n4 = n2 * n2;
    mi.S.assign(n2, 0.0);
    mi.T.assign(n2, 0.0);
    mi.Vne.assign(n2, 0.0);
    mi.Hcore.assign(n2, 0.0);
    mi.dipoleX.assign(n2, 0.0);
    mi.dipoleY.assign(n2, 0.0);
    mi.dipoleZ.assign(n2, 0.0);
    mi.ERI.assign(n4, 0.0);
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            size_t ij = (size_t)i * n + j;
            mi.S[ij] = overlapIntegral(bs.funcs[(size_t)i], bs.funcs[(size_t)j]);
            mi.T[ij] = kineticIntegral(bs.funcs[(size_t)i], bs.funcs[(size_t)j]);
            double v = 0.0;
            for (const auto& at : bs.atoms) v += nuclearIntegral(bs.funcs[(size_t)i], bs.funcs[(size_t)j], at.pos, (double)at.Z);
            mi.Vne[ij] = v;
            mi.Hcore[ij] = mi.T[ij] + v;
            mi.dipoleX[ij] = dipoleIntegral(bs.funcs[(size_t)i], bs.funcs[(size_t)j], 0);
            mi.dipoleY[ij] = dipoleIntegral(bs.funcs[(size_t)i], bs.funcs[(size_t)j], 1);
            mi.dipoleZ[ij] = dipoleIntegral(bs.funcs[(size_t)i], bs.funcs[(size_t)j], 2);
        }
    }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            for (int k = 0; k < n; k++)
                for (int l = 0; l < n; l++) {
                    size_t idx = (((size_t)i * n + j) * n + k) * n + l;
                    mi.ERI[idx] = eriIntegral(bs.funcs[(size_t)i], bs.funcs[(size_t)j],
                                              bs.funcs[(size_t)k], bs.funcs[(size_t)l]);
                }
    double enuc = 0.0;
    for (size_t A = 0; A < bs.atoms.size(); A++)
        for (size_t B = A + 1; B < bs.atoms.size(); B++) {
            double dx = bs.atoms[A].pos[0] - bs.atoms[B].pos[0];
            double dy = bs.atoms[A].pos[1] - bs.atoms[B].pos[1];
            double dz = bs.atoms[A].pos[2] - bs.atoms[B].pos[2];
            double r = std::sqrt(dx * dx + dy * dy + dz * dz);
            if (r > 1e-12) enuc += (double)bs.atoms[A].Z * (double)bs.atoms[B].Z / r;
        }
    mi.nuclearRepulsion = enuc;
    return mi;
}

// ===========================================================================
// 7. Observables from the SCF density: density, ESP, dipole, Mulliken
// ===========================================================================

double evalBasisFunction(const QDBasisFunction& f, const double r[3]) {
    double dx = r[0] - f.center[0], dy = r[1] - f.center[1], dz = r[2] - f.center[2];
    double ang = std::pow(dx, f.lx) * std::pow(dy, f.ly) * std::pow(dz, f.lz);
    double r2 = dx * dx + dy * dy + dz * dz;
    double s = 0.0;
    for (const auto& p : f.prims) s += p.coeff * std::exp(-p.alpha * r2);
    return ang * s;
}

double electronDensityAt(const QDBasisSet& bs, const std::vector<double>& density, const double r[3]) {
    int n = bs.nBasis();
    if ((int)density.size() < n * n) return 0.0;
    std::vector<double> phi((size_t)n);
    for (int i = 0; i < n; i++) phi[(size_t)i] = evalBasisFunction(bs.funcs[(size_t)i], r);
    double rho = 0.0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) rho += density[(size_t)i * n + j] * phi[(size_t)i] * phi[(size_t)j];
    return rho;
}

double electrostaticPotentialAt(const QDBasisSet& bs, const std::vector<double>& density, const double r[3]) {
    int n = bs.nBasis();
    double pot = 0.0;
    for (const auto& at : bs.atoms) {
        double dx = r[0] - at.pos[0], dy = r[1] - at.pos[1], dz = r[2] - at.pos[2];
        double d = std::sqrt(dx * dx + dy * dy + dz * dz);
        if (d > 1e-12) pot += (double)at.Z / d;
    }
    if ((int)density.size() < n * n) return pot;
    for (int mu = 0; mu < n; mu++) {
        for (int nu = 0; nu < n; nu++) {
            double pval = density[(size_t)mu * n + nu];
            if (std::fabs(pval) < 1e-18) continue;
            const QDBasisFunction& a = bs.funcs[(size_t)mu];
            const QDBasisFunction& b = bs.funcs[(size_t)nu];
            int la[3] = {a.lx, a.ly, a.lz};
            int lb[3] = {b.lx, b.ly, b.lz};
            double acc = 0.0;
            for (const auto& pa : a.prims)
                for (const auto& pb : b.prims) {
                    E3D t = makeE3D(la, lb, pa.alpha, pb.alpha, a.center, b.center, 0);
                    double p = pa.alpha + pb.alpha;
                    double P[3], R[3];
                    for (int d = 0; d < 3; d++) {
                        P[d] = (pa.alpha * a.center[d] + pb.alpha * b.center[d]) / p;
                        R[d] = P[d] - r[d];
                    }
                    double sum = 0.0;
                    for (int tx = 0; tx <= la[0] + lb[0]; tx++)
                        for (int uy = 0; uy <= la[1] + lb[1]; uy++)
                            for (int vz = 0; vz <= la[2] + lb[2]; vz++) {
                                double e = t.ex.get(la[0], lb[0], tx) * t.ey.get(la[1], lb[1], uy) *
                                           t.ez.get(la[2], lb[2], vz);
                                if (e == 0.0) continue;
                                sum += e * hermiteR(tx, uy, vz, 0, p, R);
                            }
                    acc += pa.coeff * pb.coeff * (2.0 * PI / p) * sum;
                }
            pot -= pval * acc;
        }
    }
    return pot;
}

std::vector<double> mullikenCharges(const QDBasisSet& bs, const std::vector<double>& density,
                                    const std::vector<double>& overlap) {
    int n = bs.nBasis();
    std::vector<double> q(bs.atoms.size(), 0.0);
    for (size_t A = 0; A < bs.atoms.size(); A++) q[A] = (double)bs.atoms[A].Z;
    for (int mu = 0; mu < n; mu++) {
        int atom = -1;
        for (size_t A = 0; A < bs.atoms.size(); A++) {
            double d2 = 0.0;
            for (int d = 0; d < 3; d++) {
                double v = bs.funcs[(size_t)mu].center[d] - bs.atoms[A].pos[d];
                d2 += v * v;
            }
            if (d2 < 1e-12) { atom = (int)A; break; }
        }
        if (atom < 0) continue;
        double gross = 0.0;
        for (int nu = 0; nu < n; nu++) gross += density[(size_t)mu * n + nu] * overlap[(size_t)nu * n + mu];
        q[(size_t)atom] -= gross;
    }
    return q;
}

// ===========================================================================
// 8. RHF (Roothaan-Hall) with Pulay DIIS
// ===========================================================================
namespace {

void diagonalizeFock(const std::vector<double>& F, const std::vector<double>& X, int n,
                     std::vector<double>& eps, std::vector<double>& C) {
    std::vector<double> Fp((size_t)n * n, 0.0);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double s = 0.0;
            for (int a = 0; a < n; a++) {
                double xa = X[(size_t)a * n + i];
                for (int b = 0; b < n; b++) s += xa * F[(size_t)a * n + b] * X[(size_t)b * n + j];
            }
            Fp[(size_t)i * n + j] = s;
        }
    EigenSystem es = jacobiSymmetric(Fp, n);
    eps = es.values;
    C.assign((size_t)n * n, 0.0);
    for (int k = 0; k < n; k++)
        for (int mu = 0; mu < n; mu++) {
            double s = 0.0;
            for (int a = 0; a < n; a++) s += X[(size_t)mu * n + a] * es.vectors[(size_t)k * n + a];
            C[(size_t)k * n + mu] = s;
        }
}

std::vector<double> densityFromMO(const std::vector<double>& C, int n, int nOcc) {
    std::vector<double> P((size_t)n * n, 0.0);
    for (int i = 0; i < nOcc; i++)
        for (int mu = 0; mu < n; mu++) {
            double cm = C[(size_t)i * n + mu];
            for (int nu = 0; nu < n; nu++) P[(size_t)mu * n + nu] += 2.0 * cm * C[(size_t)i * n + nu];
        }
    return P;
}

std::vector<double> fockFromDensity(const std::vector<double>& P, const std::vector<double>& Hcore,
                                    const std::vector<double>& eri, int n) {
    std::vector<double> F((size_t)n * n, 0.0);
    for (int mu = 0; mu < n; mu++)
        for (int nu = 0; nu < n; nu++) {
            double s = 0.0;
            for (int lam = 0; lam < n; lam++)
                for (int sig = 0; sig < n; sig++) {
                    double pls = P[(size_t)lam * n + sig];
                    if (pls == 0.0) continue;
                    double j = eri[(((size_t)mu * n + nu) * n + lam) * n + sig];
                    double k = eri[(((size_t)mu * n + lam) * n + nu) * n + sig];
                    s += pls * (j - 0.5 * k);
                }
            F[(size_t)mu * n + nu] = Hcore[(size_t)mu * n + nu] + s;
        }
    return F;
}

std::vector<double> commutatorFPSminusSPF(const std::vector<double>& F, const std::vector<double>& P,
                                          const std::vector<double>& S, int n) {
    std::vector<double> FP((size_t)n * n, 0.0), FPS((size_t)n * n, 0.0);
    std::vector<double> SP((size_t)n * n, 0.0), SPF((size_t)n * n, 0.0), out((size_t)n * n, 0.0);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double a = 0.0, b = 0.0;
            for (int k = 0; k < n; k++) {
                a += F[(size_t)i * n + k] * P[(size_t)k * n + j];
                b += S[(size_t)i * n + k] * P[(size_t)k * n + j];
            }
            FP[(size_t)i * n + j] = a;
            SP[(size_t)i * n + j] = b;
        }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double a = 0.0, b = 0.0;
            for (int k = 0; k < n; k++) {
                a += FP[(size_t)i * n + k] * S[(size_t)k * n + j];
                b += SP[(size_t)i * n + k] * F[(size_t)k * n + j];
            }
            out[(size_t)i * n + j] = a - b;
        }
    return out;
}

double frobeniusNorm(const std::vector<double>& a) {
    double s = 0.0;
    for (double v : a) s += v * v;
    return std::sqrt(s);
}

bool diisExtrapolate(std::vector<double>& Fext, const std::vector<std::vector<double>>& fHist,
                     const std::vector<std::vector<double>>& eHist, int n) {
    int m = (int)eHist.size();
    if (m == 0) return false;
    int dim = m + 1;
    std::vector<double> A((size_t)dim * dim, 0.0), b((size_t)dim, 0.0), x;
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++) {
            double s = 0.0;
            for (int k = 0; k < n * n; k++) s += eHist[(size_t)i][(size_t)k] * eHist[(size_t)j][(size_t)k];
            A[(size_t)i * dim + j] = s;
        }
    for (int i = 0; i < m; i++) {
        A[(size_t)i * dim + m] = -1.0;
        A[(size_t)m * dim + i] = -1.0;
    }
    b[(size_t)m] = -1.0;
    if (!solveLinearSystem(A, b, x, dim)) return false;
    Fext.assign((size_t)n * n, 0.0);
    for (int i = 0; i < m; i++)
        for (int k = 0; k < n * n; k++) Fext[(size_t)k] += x[(size_t)i] * fHist[(size_t)i][(size_t)k];
    return true;
}

} // namespace

RHFResult runRHFWithIntegrals(const MolecularIntegrals& mi, const QDBasisSet& bs, int nElectrons,
                              const RHFOptions& opt) {
    RHFResult res;
    res.basis = bs;
    const int n = mi.n;
    res.nBasis = n;
    res.nElectrons = nElectrons;
    res.nuclearRepulsion = mi.nuclearRepulsion;
    if (n <= 0 || nElectrons <= 0 || (nElectrons & 1) || nElectrons / 2 > n ||
        (int)mi.S.size() < n * n || mi.ERI.size() < (size_t)n * n * n * n) {
        res.failed = true;
        return res;
    }
    const int nOcc = nElectrons / 2;
    res.nOccupied = nOcc;
    if (opt.storeIntegrals) {
        res.S = mi.S;
        res.Hcore = mi.Hcore;
        res.ERI = mi.ERI;
    }

    // Symmetric orthogonaliser X = S^{-1/2}.
    EigenSystem es = jacobiSymmetric(mi.S, n);
    if (es.values[0] < 1e-8) {
        res.failed = true;
        return res;
    }
    std::vector<double> X((size_t)n * n, 0.0);
    for (int k = 0; k < n; k++) {
        double sc = 1.0 / std::sqrt(es.values[(size_t)k]);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                X[(size_t)i * n + j] += es.vectors[(size_t)k * n + i] * es.vectors[(size_t)k * n + j] * sc;
    }

    std::vector<double> eps, C;
    diagonalizeFock(mi.Hcore, X, n, eps, C);
    std::vector<double> P = densityFromMO(C, n, nOcc);

    std::vector<std::vector<double>> fHist, eHist;
    std::vector<double> F, Fuse, error, Pnew;
    double ePrev = 0.0;
    bool converged = false;
    int usedIter = 0;
    for (int iter = 1; iter <= opt.maxIter; iter++) {
        usedIter = iter;
        F = fockFromDensity(P, mi.Hcore, mi.ERI, n);
        double eElec = 0.0;
        for (int k = 0; k < n * n; k++) eElec += 0.5 * P[(size_t)k] * (mi.Hcore[(size_t)k] + F[(size_t)k]);
        double eTot = eElec + mi.nuclearRepulsion;
        error = commutatorFPSminusSPF(F, P, mi.S, n);
        if (opt.useDIIS) {
            fHist.push_back(F);
            eHist.push_back(error);
            int cap = std::max(2, opt.diisMaxVectors);
            while ((int)fHist.size() > cap) {
                fHist.erase(fHist.begin());
                eHist.erase(eHist.begin());
            }
        }
        if (opt.useDIIS && fHist.size() >= 2 && diisExtrapolate(Fuse, fHist, eHist, n)) {
            // Fuse holds the DIIS-extrapolated Fock matrix
        } else {
            Fuse = F;
        }
        diagonalizeFock(Fuse, X, n, eps, C);
        Pnew = densityFromMO(C, n, nOcc);
        if (opt.damping > 0.0) {
            double lam = std::min(0.95, std::max(0.0, opt.damping));
            for (int k = 0; k < n * n; k++)
                Pnew[(size_t)k] = (1.0 - lam) * Pnew[(size_t)k] + lam * P[(size_t)k];
        }
        double dP = 0.0;
        for (int k = 0; k < n * n; k++) {
            double d = Pnew[(size_t)k] - P[(size_t)k];
            dP += d * d;
        }
        dP = std::sqrt(dP / (double)(n * n));
        double dE = (iter == 1) ? std::numeric_limits<double>::max() : std::fabs(eTot - ePrev);
        P.swap(Pnew);
        ePrev = eTot;
        if (iter > 1 && dE < opt.energyTol && dP < opt.densityTol) {
            converged = true;
            break;
        }
    }

    // Final clean pass: F(P) -> C, eps -> P' -> F(P') so that all reported quantities are mutually consistent.
    F = fockFromDensity(P, mi.Hcore, mi.ERI, n);
    diagonalizeFock(F, X, n, eps, C);
    P = densityFromMO(C, n, nOcc);
    F = fockFromDensity(P, mi.Hcore, mi.ERI, n);
    error = commutatorFPSminusSPF(F, P, mi.S, n);
    double eElec = 0.0;
    for (int k = 0; k < n * n; k++) eElec += 0.5 * P[(size_t)k] * (mi.Hcore[(size_t)k] + F[(size_t)k]);

    res.iterations = usedIter;
    res.converged = converged;
    res.electronicEnergy = eElec;
    res.totalEnergy = eElec + mi.nuclearRepulsion;
    res.orbitalEnergies = eps;
    res.moCoefficients = C;
    res.density = P;
    res.fock = F;
    res.diisErrorNorm = frobeniusNorm(error);
    res.homo = eps[(size_t)(nOcc - 1)];
    res.lumo = (nOcc < n) ? eps[(size_t)nOcc] : 0.0;
    return res;
}

RHFResult runRHF(const QDBasisSet& bs, int nElectrons, const RHFOptions& opt) {
    MolecularIntegrals mi = computeIntegrals(bs);
    return runRHFWithIntegrals(mi, bs, nElectrons, opt);
}

// ---- RHFResult observable methods ----

double RHFResult::electronDensity(const double r[3]) const {
    return electronDensityAt(basis, density, r);
}

double RHFResult::electrostaticPotential(const double r[3]) const {
    return electrostaticPotentialAt(basis, density, r);
}

std::array<double, 3> RHFResult::dipoleMoment() const {
    std::array<double, 3> mu = {0.0, 0.0, 0.0};
    for (const auto& at : basis.atoms)
        for (int a = 0; a < 3; a++) mu[(size_t)a] += (double)at.Z * at.pos[a];
    const int n = nBasis;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double p = density[(size_t)i * n + j];
            if (std::fabs(p) < 1e-18) continue;
            for (int a = 0; a < 3; a++)
                mu[(size_t)a] -= p * dipoleIntegral(basis.funcs[(size_t)i], basis.funcs[(size_t)j], a);
        }
    return mu;
}

double RHFResult::dipoleDebye() const {
    auto mu = dipoleMoment();
    return std::sqrt(mu[0] * mu[0] + mu[1] * mu[1] + mu[2] * mu[2]) * AU_DIPOLE_TO_DEBYE;
}

std::vector<double> RHFResult::mullikenCharges() const {
    std::vector<double> S = this->S;
    const int n = nBasis;
    if ((int)S.size() != n * n) {
        S.assign((size_t)n * n, 0.0);
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                S[(size_t)i * n + j] = overlapIntegral(basis.funcs[(size_t)i], basis.funcs[(size_t)j]);
    }
    return qd::mullikenCharges(basis, density, S);
}

// ===========================================================================
// 9. MP2 correlation energy (closed shell)
// ===========================================================================

std::vector<double> transformERIToMO(const std::vector<double>& eriAO, const std::vector<double>& C, int n) {
    size_t n2 = (size_t)n * n, n4 = n2 * n2;
    std::vector<double> t1(n4, 0.0), t2(n4, 0.0), t3(n4, 0.0), out(n4, 0.0);
    // (p nu | lam sig) = sum_mu C[p,mu] eri[mu,nu,lam,sig]
    for (int p = 0; p < n; p++)
        for (int nu = 0; nu < n; nu++)
            for (int lam = 0; lam < n; lam++)
                for (int sig = 0; sig < n; sig++) {
                    double s = 0.0;
                    for (int mu = 0; mu < n; mu++)
                        s += C[(size_t)p * n + mu] * eriAO[(((size_t)mu * n + nu) * n + lam) * n + sig];
                    t1[(((size_t)p * n + nu) * n + lam) * n + sig] = s;
                }
    // (p q | lam sig)
    for (int p = 0; p < n; p++)
        for (int q = 0; q < n; q++)
            for (int lam = 0; lam < n; lam++)
                for (int sig = 0; sig < n; sig++) {
                    double s = 0.0;
                    for (int nu = 0; nu < n; nu++)
                        s += C[(size_t)q * n + nu] * t1[(((size_t)p * n + nu) * n + lam) * n + sig];
                    t2[(((size_t)p * n + q) * n + lam) * n + sig] = s;
                }
    // (p q | r sig)
    for (int p = 0; p < n; p++)
        for (int q = 0; q < n; q++)
            for (int r = 0; r < n; r++)
                for (int sig = 0; sig < n; sig++) {
                    double s = 0.0;
                    for (int lam = 0; lam < n; lam++)
                        s += C[(size_t)r * n + lam] * t2[(((size_t)p * n + q) * n + lam) * n + sig];
                    t3[(((size_t)p * n + q) * n + r) * n + sig] = s;
                }
    // (p q | r s)
    for (int p = 0; p < n; p++)
        for (int q = 0; q < n; q++)
            for (int r = 0; r < n; r++)
                for (int s = 0; s < n; s++) {
                    double v = 0.0;
                    for (int sig = 0; sig < n; sig++)
                        v += C[(size_t)s * n + sig] * t3[(((size_t)p * n + q) * n + r) * n + sig];
                    out[(((size_t)p * n + q) * n + r) * n + s] = v;
                }
    return out;
}

MP2Result runMP2(const RHFResult& rhf) {
    MP2Result r;
    int n = rhf.nBasis;
    int nOcc = rhf.nOccupied;
    r.nBasis = n;
    r.nOcc = nOcc;
    r.nVirt = n - nOcc;
    r.eRHF = rhf.totalEnergy;
    r.eTotal = r.eRHF;
    if (!rhf.converged || n <= 0 || (int)rhf.ERI.size() < n * n * n * n ||
        (int)rhf.moCoefficients.size() < n * n || (int)rhf.orbitalEnergies.size() < n)
        return r;
    r.ok = true;
    if (r.nVirt <= 0) return r;
    std::vector<double> mo = transformERIToMO(rhf.ERI, rhf.moCoefficients, n);
    const std::vector<double>& eps = rhf.orbitalEnergies;
    double eos = 0.0, ess = 0.0;
    int cnt = 0;
    for (int i = 0; i < nOcc; i++)
        for (int j = 0; j < nOcc; j++)
            for (int a = nOcc; a < n; a++)
                for (int b = nOcc; b < n; b++) {
                    double iajb = mo[(((size_t)i * n + a) * n + j) * n + b];
                    double ibja = mo[(((size_t)i * n + b) * n + j) * n + a];
                    double D = eps[(size_t)i] + eps[(size_t)j] - eps[(size_t)a] - eps[(size_t)b];
                    if (std::fabs(D) < 1e-10) continue;
                    eos += iajb * iajb / D;
                    ess += iajb * (iajb - ibja) / D;
                    cnt++;
                }
    r.eOppositeSpin = eos;
    r.eSameSpin = ess;
    r.eMP2 = eos + ess;
    r.eTotal = r.eRHF + r.eMP2;
    r.pairCount = cnt;
    return r;
}

// ===========================================================================
// 10. Bond-length / energy scans
// ===========================================================================

BondScanResult scanBondLength(const MoleculeBuilder& build, int nElectrons, double rMinBohr,
                              double rMaxBohr, int samples, bool withMP2, const RHFOptions& opt) {
    BondScanResult out;
    out.rMinBohr = rMinBohr;
    out.rMaxBohr = rMaxBohr;
    samples = std::max(3, samples);
    for (int k = 0; k < samples; k++) {
        double r = rMinBohr + (rMaxBohr - rMinBohr) * (double)k / (double)(samples - 1);
        QDBasisSet bs = build(r);
        RHFResult rhf = runRHF(bs, nElectrons, opt);
        BondScanPoint pt;
        pt.rBohr = r;
        pt.totalEnergy = rhf.totalEnergy;
        pt.mp2Energy = rhf.totalEnergy;
        pt.homo = rhf.homo;
        pt.lumo = rhf.lumo;
        pt.converged = rhf.converged;
        if (withMP2 && rhf.converged) {
            MP2Result mp = runMP2(rhf);
            pt.mp2Correlation = mp.eMP2;
            pt.mp2Energy = mp.eTotal;
        }
        out.points.push_back(pt);
    }
    int imin = -1;
    double emin = std::numeric_limits<double>::max();
    for (int k = 0; k < (int)out.points.size(); k++) {
        if (out.points[(size_t)k].converged && out.points[(size_t)k].totalEnergy < emin) {
            emin = out.points[(size_t)k].totalEnergy;
            imin = k;
        }
    }
    out.minimumIndex = imin;
    if (imin < 0) return out;
    out.hasMinimum = true;
    out.rEquilibriumBohr = out.points[(size_t)imin].rBohr;
    out.energyAtMinimum = out.points[(size_t)imin].totalEnergy;
    // Parabolic refinement through the neighbours of the discrete minimum.
    if (imin > 0 && imin < (int)out.points.size() - 1) {
        double x0 = out.points[(size_t)(imin - 1)].rBohr, x1 = out.points[(size_t)imin].rBohr, x2 = out.points[(size_t)(imin + 1)].rBohr;
        double y0 = out.points[(size_t)(imin - 1)].totalEnergy, y1 = out.points[(size_t)imin].totalEnergy, y2 = out.points[(size_t)(imin + 1)].totalEnergy;
        double den0 = (x0 - x1) * (x0 - x2), den1 = (x1 - x0) * (x1 - x2), den2 = (x2 - x0) * (x2 - x1);
        double a = y0 / den0 + y1 / den1 + y2 / den2;
        double b = -y0 * (x1 + x2) / den0 - y1 * (x0 + x2) / den1 - y2 * (x0 + x1) / den2;
        double c = y0 * x1 * x2 / den0 + y1 * x0 * x2 / den1 + y2 * x0 * x1 / den2;
        if (a > 0.0) {
            double xs = -b / (2.0 * a);
            if (xs > x0 && xs < x2) {
                out.rEquilibriumBohr = xs;
                out.energyAtMinimum = a * xs * xs + b * xs + c;
            }
        }
    }
    out.rEquilibriumAngstrom = bohrToAngstrom(out.rEquilibriumBohr);
    out.eSeparatedAtoms = out.points.back().totalEnergy;
    out.bindingEnergy = out.eSeparatedAtoms - out.energyAtMinimum;
    out.bindingEnergyEv = out.bindingEnergy * 27.211386245988;
    return out;
}

BondScanResult scanH2Bond(double rMinBohr, double rMaxBohr, int samples, bool withMP2) {
    BondScanResult out = scanBondLength([](double r) { return moleculeH2(r); }, 2, rMinBohr, rMaxBohr, samples, withMP2);
    std::vector<QDAtom> hAtoms(1);
    hAtoms[0].Z = 1;
    QDBasisSet hb = makeSTO3GBasis(hAtoms);
    MolecularIntegrals hmi = computeIntegrals(hb);
    out.eSeparatedAtoms = 2.0 * hmi.Hcore[0];
    out.bindingEnergy = out.eSeparatedAtoms - out.energyAtMinimum;
    out.bindingEnergyEv = out.bindingEnergy * 27.211386245988;
    return out;
}

BondScanResult scanLiHBond(double rMinBohr, double rMaxBohr, int samples, bool withMP2) {
    // Closed-shell RHF (4 electrons) is used; the generic scan reports eSeparatedAtoms as the
    // energy at rMax (approximate dissociation reference), since neutral Li (3e) + H (1e) is
    // an open-shell asymptote that a single closed-shell determinant cannot describe.
    return scanBondLength([](double r) { return moleculeLiH(r); }, 4, rMinBohr, rMaxBohr, samples, withMP2);
}

} // namespace tl::phys::qd
