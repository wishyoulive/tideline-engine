#pragma once
// =============================================================================
// quantum_dynamics.h  (engine-owned physics module; namespace tl::phys::qd)
// -----------------------------------------------------------------------------
// General quantum dynamics (time-dependent Schrodinger equation in 1D and 2D)
// and many-electron electronic structure (Gaussian-basis restricted Hartree-Fock
// with s and p STO-3G functions, DIIS, MP2, analytic density / electrostatic
// potential / dipole, bond-length scans).
//
// No renderer / geo / audio / platform / UI headers are used. Everything is
// self-contained (standard library only) so the module can be compiled and
// tested standalone or linked into PhysicsEngine.
//
// Units
// -----
// * Electronic-structure part: atomic units (Hartree, bohr, electron charge+mass,
//   hbar = 1). Positions passed to the basis builders are in bohr; helpers
//   angstromToBohr()/bohrToAngstrom() convert.
// * TDSE part: hbar, mass and charge are explicit parameters (default 1,1,1 so
//   atomic units work out of the box). The grid coordinates and potentials are
//   in the same unit system; dt is in the same time unit.
//
// Physics implemented (no placeholders / no hard-coded results):
//   TDSE 1D:
//     * Crank-Nicolson with gauge-covariant (Peierls link-variable) finite
//       differences: H = (p - qA)^2/(2m) + V, p = -i hbar d/dx.
//       Unitary for real V; second-order in dt and dx.
//     * Split-operator (FFT kinetic / real-space potential, Strang) second order,
//       exact kinetic step; supports uniform A (velocity shift). The FFT kinetic
//       step is periodic, so Dirichlet endpoints are imposed by zeroing the end
//       points each step (use Crank-Nicolson near hard walls / eigenstates).
//     * Complex absorbing potential (CAP) layers W(x) with V -> V - i W.
//     * Imaginary-time propagation (CN rational filter with renormalisation)
//       for the ground state.
//   TDSE 2D:
//     * Strang directional Crank-Nicolson: exp(-i H dt/hbar) ~
//       exp(-i Tx dt/2h) exp(-i Ty dt/2h) exp(-iV dt/h) exp(-iTy dt/2h)
//       exp(-iTx dt/2h), each T-sweep an exact unitary tridiagonal CN solve with
//       x/y link variables (supports arbitrary Ax(x,y), Ay(x,y)).
//     * 2D FFT split-operator (scalar potential or uniform A); periodic FFT
//       kinetic step with Dirichlet endpoints projected to zero after each step.
//     * 2D imaginary-time directional CN kinetic sweeps (Dirichlet boundaries,
//       gauge-covariant links) + exact potential exponential splitting.
//   Electronic structure:
//     * Boys functions F_n(T) (stable positive series + erf/downward branch).
//     * McMurchie-Davidson Hermite Gaussian integrals for arbitrary Cartesian
//       (lx,ly,lz) s/p functions: overlap, kinetic, nuclear attraction
//       (Hermite Coulomb R_{tuv}), 4-centre electron repulsion, dipole.
//     * STO-3G minimal basis for H..Ne with the standard Hehre-Stewart-Pople
//       exponents / contraction coefficients (1s shell and 2sp shell, the latter
//       with distinct s and p contraction coefficients).
//     * Roothaan-Hall closed-shell RHF with symmetric orthogonalisation
//       S^{-1/2}, core-Hamiltonian guess, Pulay DIIS (commutator error
//       e = FPS - SPF), optional damping.
//     * MP2 correlation energy (closed shell, spin-adapted) from a 4-index
//       AO->MO integral transformation.
//     * Analytic electron density, electrostatic potential (nuclei + Hermite
//       Coulomb expansion of rho), dipole moment, Mulliken charges.
//     * Diatomic bond-length / energy scans with parabolic refinement and
//       binding energy versus separated atoms.
//
// References
//   [1] W. J. Hehre, R. F. Stewart, J. A. Pople, "Self-Consistent Molecular-
//       Orbital Methods. I. Use of Gaussian Expansions of Slater-Type Atomic
//       Orbitals", J. Chem. Phys. 51, 2657 (1969)  -- STO-3G exponents/coeffs.
//   [2] E. R. Davidson, D. Feller, "Basis Set Selection for Molecular
//       Calculations", Chem. Rev. 86, 681 (1986); EMSL Basis Set Exchange
//       (STO-3G H..Ne) for the tabulated contractions.
//   [3] A. Szabo, N. S. Ostlund, "Modern Quantum Chemistry" (McGraw-Hill 1989;
//       Dover 1996), Ch. 3 (RHF, STO-3G H2O benchmark -74.9629 Ha at the
//       experimental geometry), Ch. 6 (MP2).
//   [4] L. E. McMurchie, E. R. Davidson, "One- and two-electron integrals over
//       Cartesian Gaussian functions", J. Comput. Phys. 26, 218 (1978).
//   [5] P. Pulay, "Convergence acceleration of iterative sequences. The case of
//       SCF iteration", Chem. Phys. Lett. 73, 393 (1980); DIIS review
//       P. Pulay, J. Comput. Chem. 3, 556 (1982).
//   [6] I. Levine, "Quantum Chemistry" 7th ed. (Pearson 2014) Ch. 16-17 (TDSE,
//       Crank-Nicolson, split-operator, imaginary time).
//   [7] R. Kosloff, "Propagation methods for quantum molecular dynamics",
//       Annu. Rev. Phys. Chem. 45, 145 (1994).
// =============================================================================
#include <array>
#include <complex>
#include <cstddef>
#include <functional>
#include <vector>

namespace tl::phys::qd {

// ---------------------------------------------------------------------------
// Constants (CODATA 2018)
// ---------------------------------------------------------------------------
inline constexpr double PI = 3.14159265358979323846;
inline constexpr double BOHR_M = 5.29177210903e-11;       // bohr -> m
inline constexpr double HARTREE_J = 4.3597447222071e-18;  // Eh -> J
inline constexpr double ANGSTROM_M = 1.0e-10;
inline constexpr double DEBYE_C_M = 3.3356409519815204e-30;
inline constexpr double AU_DIPOLE_TO_DEBYE = 2.541746473;  // 1 e*bohr in Debye
inline constexpr double AMU_KG = 1.66053906660e-27;
inline constexpr double ELECTRON_MASS_KG = 9.1093837015e-31;
inline constexpr double HBAR_SI = 1.054571817e-34;
inline constexpr double E_CHARGE_C = 1.602176634e-19;

inline double bohrToAngstrom(double r) { return r * BOHR_M / ANGSTROM_M; }
inline double angstromToBohr(double r) { return r * ANGSTROM_M / BOHR_M; }

// ---------------------------------------------------------------------------
// Small dense linear algebra helpers (exposed for tests / integrators)
// ---------------------------------------------------------------------------
struct EigenSystem {
    std::vector<double> values;   // eigenvalues, ascending
    std::vector<double> vectors;  // column-major: vectors[k*n + i] = component i of eigenvector k
};
// Cyclic Jacobi eigen-decomposition of a real symmetric n x n matrix (row-major input).
EigenSystem jacobiSymmetric(std::vector<double> a, int n, int maxSweeps = 100);
// Gaussian elimination with partial pivoting for a dense n x n system A x = b.
bool solveLinearSystem(std::vector<double> A, std::vector<double> b, std::vector<double>& x, int n);

// ---------------------------------------------------------------------------
// Analytic free-particle helpers (hbar, mass explicit; defaults atomic units)
// ---------------------------------------------------------------------------
// Width of a minimum-uncertainty Gaussian packet: sigma(t) = sigma0 sqrt(1 + (hbar t / (2 m sigma0^2))^2).
double freeGaussianWidth(double sigma0, double t, double hbar = 1.0, double mass = 1.0);
// Free-packet kinetic energy: <T> = hbar^2 k0^2/(2m) + hbar^2/(8 m sigma0^2).
double freeGaussianEnergy(double sigma0, double k0, double hbar = 1.0, double mass = 1.0);
// Free-packet density at (x,t) (1D).
double freeGaussianDensity1D(double x, double x0, double sigma0, double k0, double t,
                             double hbar = 1.0, double mass = 1.0);

// ---------------------------------------------------------------------------
// 1D time-dependent Schrodinger equation
// ---------------------------------------------------------------------------
class TDSE1D {
public:
    // Grid of n points on [xmin, xmax] with Dirichlet boundaries (psi = 0 at j = 0, n-1).
    void init(int n, double xmin, double xmax, double hbar = 1.0, double mass = 1.0, double charge = 1.0);

    void setPotential(const std::vector<double>& v);            // length n, at grid nodes
    void setPotential(const std::function<double(double)>& f);  // f(x)
    void setVectorPotential(const std::vector<double>& a);      // length n, A(x_j)
    void setVectorPotential(const std::function<double(double)>& f);
    void clearVectorPotential();

    // Imaginary absorbing layer V -> V - i W(x); W = strength * s^2, s in [0,1] across
    // the boundary layer of width widthFraction (fraction of the domain at each end).
    void setAbsorbingLayer(double widthFraction, double strength);
    void clearAbsorbingLayer();

    // Normalised Gaussian wave packet: psi = (2 pi sigma^2)^(-1/4) exp(-(x-x0)^2/(4 sigma^2) + i k0 x).
    void setGaussian(double x0, double sigma, double k0 = 0.0);
    void setWavefunction(const std::vector<std::complex<double>>& psi);
    void normalize();

    // Time propagation.
    void stepCrankNicolson(double dt);       // unitary CN, arbitrary V and A
    void stepSplitOperator(double dt);       // Strang FFT split-step (needs power-of-2 n for speed; non-uniform A not supported)
    bool stepImaginaryTime(double dtau, bool renormalize = true); // returns false if dtau is outside the stable N-representable regime

    // Diagnostics (grid trapezoid/rectangle sums; endpoints are zero).
    int size() const { return n_; }
    double x(int i) const { return xmin_ + dx_ * (double)i; }
    double dx() const { return dx_; }
    double hbar() const { return hbar_; }
    double mass() const { return mass_; }
    double charge() const { return charge_; }
    const std::vector<double>& potential() const { return V_; }
    const std::vector<double>& vectorPotential() const { return A_; }
    const std::vector<double>& absorbingPotential() const { return W_; }
    const std::vector<std::complex<double>>& psi() const { return psi_; }
    std::vector<double> probability() const;

    double norm() const;
    double expectationX() const;
    double expectationP() const;                // canonical momentum -i hbar d/dx (central difference)
    double expectationKineticMomentum() const;  // <p - qA> covariant central difference
    double kineticEnergy() const;
    double potentialEnergy() const;             // real part of <V - iW>; the -iW part contributes to norm loss
    double totalEnergy() const;                 // kineticEnergy() + potentialEnergy()
    double width() const;                       // sqrt(<(x-<x>)^2>)
    double maxAbsPsi() const;

private:
    int n_ = 0;
    double xmin_ = -1.0, xmax_ = 1.0, dx_ = 0.0;
    double hbar_ = 1.0, mass_ = 1.0, charge_ = 1.0;
    std::vector<double> V_, A_, W_;
    std::vector<std::complex<double>> psi_;
};

// ---------------------------------------------------------------------------
// 2D time-dependent Schrodinger equation
// ---------------------------------------------------------------------------
class TDSE2D {
public:
    // Grid nx x ny on [xmin,xmax] x [ymin,ymax]; index (ix, iy) -> iy*nx + ix.
    void init(int nx, int ny, double xmin, double xmax, double ymin, double ymax,
              double hbar = 1.0, double mass = 1.0, double charge = 1.0);

    void setPotential(const std::vector<double>& v);                         // nx*ny
    void setPotential(const std::function<double(double, double)>& f);       // f(x,y)
    void setVectorPotential(const std::vector<double>& ax, const std::vector<double>& ay); // nx*ny each
    void clearVectorPotential();
    void setAbsorbingLayer(double widthFraction, double strength);
    void clearAbsorbingLayer();

    // Normalised 2D Gaussian packet, separable: psi ~ exp(-(x-x0)^2/(4 s^2) + i kx x) * (y part).
    void setGaussian(double x0, double y0, double sigma, double kx0 = 0.0, double ky0 = 0.0);
    void setWavefunction(const std::vector<std::complex<double>>& psi);
    void normalize();

    void stepCrankNicolson(double dt);   // Strang directional CN + exact potential phase; arbitrary V, Ax, Ay
    void stepSplitOperator(double dt);   // Strang FFT split-step; scalar V + uniform A (non-uniform Ax/Ay ignored in the FFT kinetic step)
    bool stepImaginaryTime(double dtau, bool renormalize = true); // directional CN kinetic sweeps + potential split, real V (supports A)

    int nx() const { return nx_; }
    int ny() const { return ny_; }
    double dx() const { return dx_; }
    double dy() const { return dy_; }
    double x(int ix) const { return xmin_ + dx_ * (double)ix; }
    double y(int iy) const { return ymin_ + dy_ * (double)iy; }
    const std::vector<double>& potential() const { return V_; }
    const std::vector<std::complex<double>>& psi() const { return psi_; }
    std::vector<double> probability() const;

    double norm() const;
    double expectationX() const;
    double expectationY() const;
    double kineticEnergy() const;
    double potentialEnergy() const;
    double totalEnergy() const;
    double widthX() const;
    double widthY() const;

private:
    int nx_ = 0, ny_ = 0;
    double xmin_ = -1.0, xmax_ = 1.0, ymin_ = -1.0, ymax_ = 1.0, dx_ = 0.0, dy_ = 0.0;
    double hbar_ = 1.0, mass_ = 1.0, charge_ = 1.0;
    std::vector<double> V_, Ax_, Ay_, W_;
    std::vector<std::complex<double>> psi_;
};

// ---------------------------------------------------------------------------
// Gaussian basis (Cartesian s and p functions), atomic units
// ---------------------------------------------------------------------------
struct QDPrimitive {
    double alpha = 1.0;  // exponent (bohr^-2)
    double coeff = 1.0;  // contraction coefficient (includes primitive normalisation + contraction scaling)
};
struct QDBasisFunction {
    int lx = 0, ly = 0, lz = 0;        // Cartesian angular momentum (s: 0,0,0; p: one of them 1)
    double center[3] = {0.0, 0.0, 0.0}; // bohr
    std::vector<QDPrimitive> prims;     // contracted primitives (coeffs scaled so <f|f> = 1)
};
struct QDAtom {
    int Z = 1;
    double pos[3] = {0.0, 0.0, 0.0}; // bohr
};
struct QDBasisSet {
    std::vector<QDAtom> atoms;
    std::vector<QDBasisFunction> funcs;
    int nBasis() const { return (int)funcs.size(); }
};

// Primitive normalisation: N = (2 alpha/pi)^(3/4) sqrt((4 alpha)^L / ((2lx-1)!!(2ly-1)!!(2lz-1)!!)).
double primitiveNorm(int lx, int ly, int lz, double alpha);
// Normalise a contracted function so that its self-overlap is 1 (rescales all primitive coeffs).
void normalizeBasisFunction(QDBasisFunction& f);
QDBasisFunction makeContractedBasisFunction(int lx, int ly, int lz, const double center[3],
                                            const std::vector<double>& alphas,
                                            const std::vector<double>& coeffs);

// Minimal STO-3G basis for H..Ne (Z = 1..10). Shell data: Hehre-Stewart-Pople [1],
// as tabulated in the EMSL Basis Set Exchange (STO-3G).
QDBasisSet makeSTO3GBasis(const std::vector<QDAtom>& atoms);
std::vector<QDAtom> atomsH2(double rBohr);
std::vector<QDAtom> atomsLiH(double rBohr);
std::vector<QDAtom> atomsH2O(double rOHBohr, double angleDeg);
QDBasisSet moleculeHe();
QDBasisSet moleculeH2(double rBohr);
QDBasisSet moleculeLiH(double rBohr);
QDBasisSet moleculeH2O(double rOHBohr, double angleDeg);
QDBasisSet moleculeH2OExperimental(); // R_OH = 0.9572 A, angle = 104.52 deg

// Boys function F_n(T) = int_0^1 u^(2n) exp(-T u^2) du.
double boysFunction(int n, double T);

// ---- primitive (unnormalised Cartesian Gaussian) integrals ----
double primitiveOverlap(const int la[3], double alpha, const double A[3],
                        const int lb[3], double beta, const double B[3]);
double primitiveKinetic(const int la[3], double alpha, const double A[3],
                        const int lb[3], double beta, const double B[3]);
double primitiveNuclear(const int la[3], double alpha, const double A[3],
                        const int lb[3], double beta, const double B[3],
                        const double C[3], double Z);
double primitiveERI(const int la[3], double alpha, const double A[3],
                    const int lb[3], double beta, const double B[3],
                    const int lc[3], double gamma, const double C[3],
                    const int ld[3], double delta, const double D[3]);

// ---- contracted integrals (normalised functions) ----
double overlapIntegral(const QDBasisFunction& a, const QDBasisFunction& b);
double kineticIntegral(const QDBasisFunction& a, const QDBasisFunction& b);
double nuclearIntegral(const QDBasisFunction& a, const QDBasisFunction& b, const double C[3], double Z);
double eriIntegral(const QDBasisFunction& a, const QDBasisFunction& b,
                   const QDBasisFunction& c, const QDBasisFunction& d);
double dipoleIntegral(const QDBasisFunction& a, const QDBasisFunction& b, int axis); // <a| r_axis |b>

// ---- one- and two-electron integrals for a whole basis ----
struct MolecularIntegrals {
    int n = 0;
    std::vector<double> S, T, Vne, Hcore;  // n*n row-major
    std::vector<double> ERI;               // n^4: ((i*n + j)*n + k)*n + l = (ij|kl)
    double nuclearRepulsion = 0.0;
    std::vector<double> dipoleX, dipoleY, dipoleZ; // n*n each
};
MolecularIntegrals computeIntegrals(const QDBasisSet& bs);

// ---------------------------------------------------------------------------
// Restricted Hartree-Fock (closed shell) with DIIS
// ---------------------------------------------------------------------------
struct RHFOptions {
    int maxIter = 200;
    double energyTol = 1e-10;   // |dE| convergence threshold (Hartree)
    double densityTol = 1e-8;   // RMS density change threshold
    bool useDIIS = true;
    int diisMaxVectors = 8;
    double damping = 0.0;       // P_new <- (1-damping) P_new + damping P_old (0 = plain Roothaan)
    bool storeIntegrals = true; // keep S/Hcore/ERI copies inside the result (needed for MP2/ESP)
};

struct RHFResult {
    bool converged = false;
    bool failed = false;
    int nBasis = 0;
    int nElectrons = 0;
    int nOccupied = 0;
    int iterations = 0;
    double nuclearRepulsion = 0.0;
    double electronicEnergy = 0.0;
    double totalEnergy = 0.0;
    double homo = 0.0;           // highest occupied MO energy (Hartree)
    double lumo = 0.0;           // lowest unoccupied MO energy (Hartree; 0 if no virtuals)
    double diisErrorNorm = 0.0;  // ||FPS - SPF||_F at convergence
    std::vector<double> orbitalEnergies; // nBasis, ascending (Hartree)
    std::vector<double> moCoefficients;  // nBasis*nBasis, column-major: C[mo*n + ao] = coefficient of AO in MO
    std::vector<double> density;         // nBasis*nBasis, P_mu_nu = 2 sum_i^occ C_mu_i C_nu_i
    std::vector<double> fock;            // converged AO Fock matrix
    QDBasisSet basis;                    // copy of the basis set
    std::vector<double> S, Hcore, ERI;   // copies of integrals (when storeIntegrals)

    // Analytic observables in atomic units (charge in units of e, length in bohr).
    double electronDensity(const double r[3]) const;
    double electrostaticPotential(const double r[3]) const; // nuclei (positive) + electrons (negative)
    std::array<double, 3> dipoleMoment() const;             // nuclear - electronic, e*bohr
    double dipoleDebye() const;                             // magnitude in Debye
    std::vector<double> mullikenCharges() const;            // per atom, in units of e (sum = 0 for neutral)
};

double evalBasisFunction(const QDBasisFunction& f, const double r[3]);
double electronDensityAt(const QDBasisSet& bs, const std::vector<double>& density, const double r[3]);
double electrostaticPotentialAt(const QDBasisSet& bs, const std::vector<double>& density, const double r[3]);
std::vector<double> mullikenCharges(const QDBasisSet& bs, const std::vector<double>& density,
                                    const std::vector<double>& overlap);

RHFResult runRHF(const QDBasisSet& bs, int nElectrons, const RHFOptions& opt = {});
RHFResult runRHFWithIntegrals(const MolecularIntegrals& mi, const QDBasisSet& bs, int nElectrons,
                              const RHFOptions& opt = {});

// ---------------------------------------------------------------------------
// MP2 correlation energy (closed shell) from a 4-index AO -> MO transform
// ---------------------------------------------------------------------------
struct MP2Result {
    bool ok = false;
    int nBasis = 0;
    int nOcc = 0;
    int nVirt = 0;
    double eRHF = 0.0;
    double eMP2 = 0.0;           // correlation energy (Hartree, negative for normal systems)
    double eOppositeSpin = 0.0;  // E_OS = sum (ia|jb)^2 / D
    double eSameSpin = 0.0;      // E_SS = sum (ia|jb)[(ia|jb)-(ib|ja)] / D
    double eTotal = 0.0;         // eRHF + eMP2
    int pairCount = 0;           // number of (ijab) terms with |D| > 1e-12
};
// Full 4-index transform: out[p,q,r,s] = sum C[p,mu] C[q,nu] C[r,la] C[s,sg] eri[mu,nu,la,sg].
std::vector<double> transformERIToMO(const std::vector<double>& eriAO, const std::vector<double>& C, int n);
MP2Result runMP2(const RHFResult& rhf);

// ---------------------------------------------------------------------------
// Bond-length / energy scans
// ---------------------------------------------------------------------------
struct BondScanPoint {
    double rBohr = 0.0;
    double totalEnergy = 0.0;   // RHF
    double mp2Energy = 0.0;     // RHF + MP2 (when computed)
    double mp2Correlation = 0.0;
    double homo = 0.0;
    double lumo = 0.0;
    bool converged = false;
};
struct BondScanResult {
    std::vector<BondScanPoint> points;
    double rMinBohr = 0.0, rMaxBohr = 0.0;
    bool hasMinimum = false;
    int minimumIndex = -1;
    double rEquilibriumBohr = 0.0;
    double rEquilibriumAngstrom = 0.0;
    double energyAtMinimum = 0.0; // interpolated (parabolic) RHF energy at rEquilibrium
    double eSeparatedAtoms = 0.0; // separated-atom reference: exact 2*E(H) for scanH2Bond; for scanLiHBond the RHF energy at rMax (closed-shell RHF cannot represent neutral Li + H)
    double bindingEnergy = 0.0;   // eSeparatedAtoms - energyAtMinimum (Hartree)
    double bindingEnergyEv = 0.0;
};

using MoleculeBuilder = std::function<QDBasisSet(double rBohr)>;
// Scans rMin..rMax with `samples` points, runs RHF (and optionally MP2) at each point,
// refines the minimum with a parabola through the three points around the discrete minimum.
BondScanResult scanBondLength(const MoleculeBuilder& build, int nElectrons,
                              double rMinBohr, double rMaxBohr, int samples,
                              bool withMP2 = false, const RHFOptions& opt = {});
BondScanResult scanH2Bond(double rMinBohr = 0.8, double rMaxBohr = 4.0, int samples = 33, bool withMP2 = true);
// Note: the closed-shell RHF curve of LiH is not a rigorous open-shell dissociation limit;
// eSeparatedAtoms/bindingEnergy are referenced to the largest scanned separation rMax.
BondScanResult scanLiHBond(double rMinBohr = 1.8, double rMaxBohr = 6.0, int samples = 33, bool withMP2 = false);

} // namespace tl::phys::qd
