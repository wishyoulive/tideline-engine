#include "physics/engine/quantum_chem.h"
#include <algorithm>
#include <cmath>

namespace tl::phys {

static double factorialD(int n) { double r = 1.0; for(int i = 2; i <= n; i++) r *= (double)i; return r; }
static double laguerre(int n, int alpha, double x) {
    if(n < 0) return 0.0;
    double L0 = 1.0;
    if(n == 0) return L0;
    double L1 = 1.0 + (double)alpha - x;
    if(n == 1) return L1;
    for(int k = 1; k < n; k++) {
        double L2 = ((2.0*k + alpha + 1.0 - x) * L1 - (k + alpha) * L0) / (double)(k + 1);
        L0 = L1; L1 = L2;
    }
    return L1;
}
double hydrogenRadialR(int n, int l, double r) {
    if(n < 1 || l < 0 || l >= n || r < 0.0) return 0.0;
    double rho = 2.0 * r / (double)n;
    double norm = std::sqrt(std::pow(2.0 / (double)n, 3.0) * factorialD(n - l - 1) /
                            (2.0 * (double)n * factorialD(n + l)));
    return norm * std::exp(-0.5 * rho) * std::pow(rho, (double)l) * laguerre(n - l - 1, 2 * l + 1, rho);
}
double hydrogenRadialProbability(int n, int l, double r) {
    double R = hydrogenRadialR(n, l, r);
    return r * r * R * R;
}
double hydrogenRadialNormalization(int n, int l) {
    // Simpson integration 0..rMax
    double rMax = 40.0 * (double)n * (double)n;
    int N = 20000;
    if(N % 2) N++;
    double h = rMax / (double)N;
    double sum = hydrogenRadialProbability(n, l, 0.0) + hydrogenRadialProbability(n, l, rMax);
    for(int i = 1; i < N; i++) sum += (i % 2 ? 4.0 : 2.0) * hydrogenRadialProbability(n, l, h * i);
    return sum * h / 3.0;
}
double hydrogenMostProbableRadiusBohr(int n, int l) {
    double bestR = 0.0, bestP = -1.0;
    double rMax = 20.0 * (double)n * (double)n;
    int N = 20000;
    for(int i = 1; i <= N; i++) {
        double r = rMax * (double)i / (double)N;
        double p = hydrogenRadialProbability(n, l, r);
        if(p > bestP) { bestP = p; bestR = r; }
    }
    return bestR;
}
double hydrogenMeanRadiusBohr(int n, int l) {
    double rMax = 40.0 * (double)n * (double)n;
    int N = 20000;
    double h = rMax / (double)N;
    double sum = 0.0;
    for(int i = 0; i <= N; i++) {
        double r = h * i;
        double w = (i == 0 || i == N) ? 1.0 : ((i % 2) ? 4.0 : 2.0);
        sum += w * r * hydrogenRadialProbability(n, l, r);
    }
    return sum * h / 3.0;
}
double hydrogenOrbitalEnergyHartree(int n, int Z) {
    n = std::max(1, n);
    return -0.5 * (double)(Z * Z) / ((double)n * (double)n);
}

// ---------------- Gaussian integrals ----------------
double boysF0(double T) {
    if(T < 1e-10) return 1.0 - T / 3.0 + T * T / 10.0;
    return 0.5 * std::sqrt(Constants::pi / T) * std::erf(std::sqrt(T));
}
double primitiveOverlapS(const GaussianShell& a, const GaussianShell& b) {
    double p = a.exponent + b.exponent;
    double dx = a.center[0] - b.center[0], dy = a.center[1] - b.center[1], dz = a.center[2] - b.center[2];
    double R2 = dx*dx + dy*dy + dz*dz;
    return std::pow(2.0 * std::sqrt(a.exponent * b.exponent) / p, 1.5) * std::exp(-a.exponent * b.exponent / p * R2);
}
double primitiveKineticT(const GaussianShell& a, const GaussianShell& b) {
    double p = a.exponent + b.exponent;
    double ab = a.exponent * b.exponent / p;
    double dx = a.center[0] - b.center[0], dy = a.center[1] - b.center[1], dz = a.center[2] - b.center[2];
    double R2 = dx*dx + dy*dy + dz*dz;
    return ab * (3.0 - 2.0 * ab * R2) * primitiveOverlapS(a, b);
}
double primitiveNuclearV(const GaussianShell& a, const GaussianShell& b, const double nucleus[3], double Z) {
    double p = a.exponent + b.exponent;
    double Na = std::pow(2.0 * a.exponent / Constants::pi, 0.75);
    double Nb = std::pow(2.0 * b.exponent / Constants::pi, 0.75);
    double dx = a.center[0] - b.center[0], dy = a.center[1] - b.center[1], dz = a.center[2] - b.center[2];
    double R2 = dx*dx + dy*dy + dz*dz;
    double P[3];
    for(int c = 0; c < 3; c++) P[c] = (a.exponent * a.center[c] + b.exponent * b.center[c]) / p;
    double pcx = P[0] - nucleus[0], pcy = P[1] - nucleus[1], pcz = P[2] - nucleus[2];
    double T = p * (pcx*pcx + pcy*pcy + pcz*pcz);
    return -Z * Na * Nb * (2.0 * Constants::pi / p) * std::exp(-a.exponent * b.exponent / p * R2) * boysF0(T);
}
double contractedOverlapS(const ContractedSBasis& a, const ContractedSBasis& b) {
    double s = 0.0;
    for(auto& pa : a.primitives) for(auto& pb : b.primitives)
        s += pa.coeff * pb.coeff * primitiveOverlapS(pa, pb);
    return s;
}
double contractedKineticT(const ContractedSBasis& a, const ContractedSBasis& b) {
    double t = 0.0;
    for(auto& pa : a.primitives) for(auto& pb : b.primitives)
        t += pa.coeff * pb.coeff * primitiveKineticT(pa, pb);
    return t;
}
double contractedNuclearV(const ContractedSBasis& a, const ContractedSBasis& b, const double nucleus[3], double Z) {
    double v = 0.0;
    for(auto& pa : a.primitives) for(auto& pb : b.primitives)
        v += pa.coeff * pb.coeff * primitiveNuclearV(pa, pb, nucleus, Z);
    return v;
}
double contractedERI(const ContractedSBasis& a, const ContractedSBasis& b,
                     const ContractedSBasis& c, const ContractedSBasis& d) {
    double eri = 0.0;
    for(auto& pa : a.primitives) for(auto& pb : b.primitives)
    for(auto& pc : c.primitives) for(auto& pd : d.primitives) {
        double p = pa.exponent + pb.exponent;
        double q = pc.exponent + pd.exponent;
        double Na = std::pow(2.0 * pa.exponent / Constants::pi, 0.75);
        double Nb = std::pow(2.0 * pb.exponent / Constants::pi, 0.75);
        double Nc = std::pow(2.0 * pc.exponent / Constants::pi, 0.75);
        double Nd = std::pow(2.0 * pd.exponent / Constants::pi, 0.75);
        double abx = pa.center[0]-pb.center[0], aby = pa.center[1]-pb.center[1], abz = pa.center[2]-pb.center[2];
        double cdx = pc.center[0]-pd.center[0], cdy = pc.center[1]-pd.center[1], cdz = pc.center[2]-pd.center[2];
        double AB2 = abx*abx + aby*aby + abz*abz;
        double CD2 = cdx*cdx + cdy*cdy + cdz*cdz;
        double P[3], Q[3];
        for(int e = 0; e < 3; e++) {
            P[e] = (pa.exponent * pa.center[e] + pb.exponent * pb.center[e]) / p;
            Q[e] = (pc.exponent * pc.center[e] + pd.exponent * pd.center[e]) / q;
        }
        double PQx = P[0]-Q[0], PQy = P[1]-Q[1], PQz = P[2]-Q[2];
        double T = (p * q / (p + q)) * (PQx*PQx + PQy*PQy + PQz*PQz);
        double val = Na * Nb * Nc * Nd * (2.0 * std::pow(Constants::pi, 2.5)) / (p * q * std::sqrt(p + q))
                   * std::exp(-pa.exponent * pb.exponent / p * AB2 - pc.exponent * pd.exponent / q * CD2) * boysF0(T);
        eri += pa.coeff * pb.coeff * pc.coeff * pd.coeff * val;
    }
    return eri;
}

ContractedSBasis hydrogenSTO3G(double x, double y, double z) {
    ContractedSBasis b;
    b.center[0] = x; b.center[1] = y; b.center[2] = z;
    const double alpha[3] = {3.42525091, 0.62391373, 0.16885540};
    const double coeff[3] = {0.15432897, 0.53532814, 0.44463454};
    for(int i = 0; i < 3; i++) {
        GaussianShell g;
        g.center[0] = x; g.center[1] = y; g.center[2] = z;
        g.exponent = alpha[i];
        g.coeff = coeff[i];
        b.primitives.push_back(g);
    }
    b.normalize();
    return b;
}
double ContractedSBasis::normalize() {
    // compute self-overlap with current coeffs, rescale coeffs by 1/sqrt(S)
    double s = 0.0;
    for(auto& pa : primitives) for(auto& pb : primitives)
        s += pa.coeff * pb.coeff * primitiveOverlapS(pa, pb);
    double scale = 1.0 / std::sqrt(std::max(s, 1e-30));
    for(auto& p : primitives) p.coeff *= scale;
    return s;
}

STO3GBasisSet buildH2STO3G(double R) {
    STO3GBasisSet bs;
    bs.nucleusCenters = {{0.0, 0.0, 0.0}, {R, 0.0, 0.0}};
    bs.nucleusZ = {1.0, 1.0};
    bs.basis.push_back(hydrogenSTO3G(0.0, 0.0, 0.0));
    bs.basis.push_back(hydrogenSTO3G(R, 0.0, 0.0));
    int n = 2;
    bs.overlapS.assign((size_t)n * n, 0.0);
    bs.hCore.assign((size_t)n * n, 0.0);
    for(int i = 0; i < n; i++) for(int j = 0; j < n; j++) {
        bs.overlapS[i*n+j] = contractedOverlapS(bs.basis[i], bs.basis[j]);
        double h = contractedKineticT(bs.basis[i], bs.basis[j]);
        for(int a = 0; a < 2; a++) {
            double nuc[3] = {bs.nucleusCenters[a][0], bs.nucleusCenters[a][1], bs.nucleusCenters[a][2]};
            h += contractedNuclearV(bs.basis[i], bs.basis[j], nuc, bs.nucleusZ[a]);
        }
        bs.hCore[i*n+j] = h;
    }
    bs.eri.assign((size_t)n*n*n*n, 0.0);
    for(int i = 0; i < n; i++) for(int j = 0; j < n; j++)
    for(int k = 0; k < n; k++) for(int l = 0; l < n; l++) {
        bs.eri[(i*n+j)*n*n + k*n + l] = contractedERI(bs.basis[i], bs.basis[j], bs.basis[k], bs.basis[l]);
    }
    return bs;
}

static void symEigen2(double a, double b, double c, double& e0, double& e1, double v0[2], double v1[2]) {
    double tr = 0.5 * (a + c), disc = std::sqrt(std::max(0.0, 0.25 * (a - c)*(a - c) + b*b));
    e0 = tr - disc; e1 = tr + disc;
    // eigenvector for e0
    double x, y;
    if(std::fabs(b) > 1e-15) { x = e0 - c; y = b; }
    else { if(a <= c) { x = 1; y = 0; } else { x = 0; y = 1; } }
    double n = std::sqrt(x*x + y*y);
    if(n < 1e-15) { x = 1; y = 0; n = 1; }
    v0[0] = x / n; v0[1] = y / n;
    v1[0] = -v0[1]; v1[1] = v0[0];
}

static double evalBasis(const ContractedSBasis& b, const double r[3]) {
    double val = 0.0;
    for(auto& p : b.primitives) {
        double dx = r[0]-p.center[0], dy = r[1]-p.center[1], dz = r[2]-p.center[2];
        double N = std::pow(2.0 * p.exponent / Constants::pi, 0.75);
        val += p.coeff * N * std::exp(-p.exponent * (dx*dx + dy*dy + dz*dz));
    }
    return val;
}
double HartreeFockResult::electronDensityAtPoint(const double rBohr[3]) const {
    int n = (int)basisCopy.size();
    if(n <= 0 || densityMatrix.size() < (size_t)n * n) return 0.0;
    std::vector<double> phi((size_t)n);
    for(int i = 0; i < n; i++) phi[(size_t)i] = evalBasis(basisCopy[(size_t)i], rBohr);
    double rho = 0.0;
    for(int i = 0; i < n; i++) for(int j = 0; j < n; j++) rho += densityMatrix[(size_t)i * n + j] * phi[(size_t)i] * phi[(size_t)j];
    return rho;
}

HartreeFockResult hartreeFockClosedShell(const STO3GBasisSet& bs, int nElectrons, int maxIter, double tol) {
    HartreeFockResult res;
    int n = bs.nBasis();
    if(n != 2 || nElectrons != 2) return res; // minimal H2 closed-shell slice
    res.electrons = nElectrons;
    res.basisCopy = bs.basis;
    double S = bs.overlapS[1];
    double h00 = bs.hCore[0], h01 = bs.hCore[1], h11 = bs.hCore[3];
    double s12 = std::sqrt(std::max(1.0 - S, 1e-12));
    double s1p = std::sqrt(std::max(1.0 + S, 1e-12));
    // Symmetric orthogonalizer X = S^-1/2 = [[a,b],[b,a]]
    double xa = 0.5 * (1.0 / s1p + 1.0 / s12);
    double xb = 0.5 * (1.0 / s1p - 1.0 / s12);
    auto ERI = [&](int i, int j, int k, int l) { return bs.eri[(i*n+j)*n*n + k*n + l]; };
    double P[4] = {0,0,0,0};
    double F[4] = {h00,h01,h01,h11};
    double C[4] = {1.0/std::sqrt(2.0*(1.0+S))*0 + xa, xb, xb, xa}; // init later
    double eps[2] = {0,0};
    bool conv = false;
    for(int it = 0; it < maxIter; it++) {
        // G(P)_{ij} = sum_kl P_kl [(ij|kl) - 0.5(ik|jl)]
        double G[4] = {0,0,0,0};
        for(int i = 0; i < 2; i++) for(int j = 0; j < 2; j++) {
            double g = 0.0;
            for(int k = 0; k < 2; k++) for(int l = 0; l < 2; l++) {
                double Pkl = P[k*2+l];
                g += Pkl * (ERI(i,j,k,l) - 0.5 * ERI(i,k,j,l));
            }
            G[i*2+j] = g;
        }
        F[0] = h00 + G[0]; F[1] = h01 + G[1]; F[2] = h01 + G[2]; F[3] = h11 + G[3];
        // F' = X^T F X
        double FX[4], Fp[4];
        for(int i = 0; i < 2; i++) for(int j = 0; j < 2; j++)
            FX[i*2+j] = F[i*2+0] * (j==0?xa:xb) + F[i*2+1] * (j==0?xb:xa);
        for(int i = 0; i < 2; i++) for(int j = 0; j < 2; j++)
            Fp[i*2+j] = (i==0?xa:xb) * FX[0*2+j] + (i==0?xb:xa) * FX[1*2+j];
        double v0[2], v1[2];
        symEigen2(Fp[0], 0.5*(Fp[1]+Fp[2]), Fp[3], eps[0], eps[1], v0, v1);
        // MO coefficients C = X * v (columns)
        double c00 = xa*v0[0] + xb*v0[1], c10 = xb*v0[0] + xa*v0[1];
        double c01 = xa*v1[0] + xb*v1[1], c11 = xb*v1[0] + xa*v1[1];
        C[0]=c00; C[1]=c01; C[2]=c10; C[3]=c11; // C[i*2+orb]
        double Pnew[4];
        for(int i = 0; i < 2; i++) for(int j = 0; j < 2; j++) Pnew[i*2+j] = 2.0 * C[i*2+0] * C[j*2+0];
        double diff = 0.0;
        for(int k = 0; k < 4; k++) diff = std::max(diff, std::fabs(Pnew[k] - P[k]));
        for(int k = 0; k < 4; k++) P[k] = Pnew[k];
        res.iterations = it + 1;
        if(diff < tol) { conv = true; break; }
    }
    res.converged = conv;
    // electronic energy = 0.5 Tr[P(Hcore + F)]
    double PHF = 0.0;
    for(int i = 0; i < 2; i++) for(int j = 0; j < 2; j++)
        PHF += P[i*2+j] * (bs.hCore[i*2+j] + F[i*2+j]);
    res.electronicEnergyHartree = 0.5 * PHF;
    double Zn = 0.0;
    for(size_t a = 0; a < bs.nucleusCenters.size(); a++) for(size_t b = a + 1; b < bs.nucleusCenters.size(); b++) {
        double dx = bs.nucleusCenters[a][0]-bs.nucleusCenters[b][0];
        double dy = bs.nucleusCenters[a][1]-bs.nucleusCenters[b][1];
        double dz = bs.nucleusCenters[a][2]-bs.nucleusCenters[b][2];
        double R = std::sqrt(dx*dx + dy*dy + dz*dz);
        Zn += bs.nucleusZ[a] * bs.nucleusZ[b] / std::max(R, 1e-9);
    }
    res.nuclearRepulsionHartree = Zn;
    res.totalEnergyHartree = res.electronicEnergyHartree + Zn;
    res.orbitalEnergiesHartree = {eps[0], eps[1]};
    res.homoHartree = eps[0]; res.lumoHartree = eps[1];
    res.moCoefficients = {C[0], C[2], C[1], C[3]}; // columns [basis][orb]
    res.densityMatrix = {P[0], P[1], P[2], P[3]};
    return res;
}

HartreeFockResult hartreeFockH2(double R) {
    STO3GBasisSet bs = buildH2STO3G(R);
    HartreeFockResult res = hartreeFockClosedShell(bs, 2, 100, 1e-10);
    res.bondLengthBohr = R;
    return res;
}
HartreeFockResult hartreeFockH2Plus(double R) {
    STO3GBasisSet bs = buildH2STO3G(R);
    HartreeFockResult res;
    res.bondLengthBohr = R;
    res.electrons = 1;
    res.basisCopy = bs.basis;
    double S = bs.overlapS[1];
    double s12 = std::sqrt(std::max(1.0 - S, 1e-12)), s1p = std::sqrt(std::max(1.0 + S, 1e-12));
    double xa = 0.5 * (1.0 / s1p + 1.0 / s12), xb = 0.5 * (1.0 / s1p - 1.0 / s12);
    double h00 = bs.hCore[0], h01 = bs.hCore[1], h11 = bs.hCore[3];
    double FX[4], Fp[4];
    for(int i = 0; i < 2; i++) for(int j = 0; j < 2; j++)
        FX[i*2+j] = (i==0?h00:h01) * (j==0?xa:xb) + (i==0?h01:h11) * (j==0?xb:xa);
    for(int i = 0; i < 2; i++) for(int j = 0; j < 2; j++)
        Fp[i*2+j] = (i==0?xa:xb) * FX[0*2+j] + (i==0?xb:xa) * FX[1*2+j];
    double e0, e1, v0[2], v1[2];
    symEigen2(Fp[0], 0.5*(Fp[1]+Fp[2]), Fp[3], e0, e1, v0, v1);
    double c00 = xa*v0[0] + xb*v0[1], c10 = xb*v0[0] + xa*v0[1];
    double P[4] = {c00*c00, c00*c10, c10*c00, c10*c10};
    res.electronicEnergyHartree = e0;
    res.nuclearRepulsionHartree = 1.0 / std::max(R, 1e-9);
    res.totalEnergyHartree = e0 + res.nuclearRepulsionHartree;
    res.orbitalEnergiesHartree = {e0, e1};
    res.homoHartree = e0; res.lumoHartree = e1;
    res.converged = true; res.iterations = 1;
    res.moCoefficients = {c00, c10, xa*v1[0]+xb*v1[1], xb*v1[0]+xa*v1[1]};
    res.densityMatrix = {P[0],P[1],P[2],P[3]};
    return res;
}
HartreeFockResult h2Equilibrium(double rMin, double rMax, int samples) {
    HartreeFockResult best;
    best.totalEnergyHartree = 1e99;
    for(int i = 0; i < samples; i++) {
        double R = rMin + (rMax - rMin) * (double)i / (double)std::max(1, samples - 1);
        HartreeFockResult r = hartreeFockH2(R);
        if(r.totalEnergyHartree < best.totalEnergyHartree) best = r;
    }
    return best;
}

} // namespace tl::phys
