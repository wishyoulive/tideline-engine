#pragma once
// Engine-owned atomic / electronic structure + ab-initio quantum chemistry kernels (SI + atomic units).
// Honest effective/ab-initio scope: hydrogenic orbitals, Gaussian integrals, STO-3G Hartree-Fock
// for H2/H2+; not QCD/QFT or full many-electron relativistic quantum chemistry.
#include "physics/universal.h"
#include <array>
#include <vector>

namespace tl::phys {

static const double BOHR_M = 5.29177210903e-11;
static const double HARTREE_J = 4.3597447222071e-18;
static const double ANGSTROM_M = 1e-10;

// ---------------- Hydrogenic orbitals ----------------
double hydrogenRadialR(int n, int l, double rBohr); // R_nl(r) in bohr^-3/2
double hydrogenRadialProbability(int n, int l, double rBohr); // r^2 |R_nl|^2 dr probability density
double hydrogenRadialNormalization(int n, int l); // numerical integral check (~1)
double hydrogenMostProbableRadiusBohr(int n, int l);
double hydrogenMeanRadiusBohr(int n, int l);
double hydrogenOrbitalEnergyHartree(int n, int Z = 1);

// ---------------- Gaussian basis / molecular integrals (atomic units) ----------------
struct GaussianShell {
    double center[3] {0,0,0}; // bohr
    double exponent = 1.0;    // bohr^-2
    double coeff = 1.0;       // normalized primitive contraction coefficient
};
struct ContractedSBasis {
    double center[3] {0,0,0};
    std::vector<GaussianShell> primitives;
    double normalize(); // scales primitive coeffs so self-overlap = 1
};
ContractedSBasis hydrogenSTO3G(double xBohr, double yBohr = 0.0, double zBohr = 0.0);

double boysF0(double T); // F0(T) = integral_0^1 exp(-T t^2) dt
double primitiveOverlapS(const GaussianShell& a, const GaussianShell& b);
double primitiveKineticT(const GaussianShell& a, const GaussianShell& b);
double primitiveNuclearV(const GaussianShell& a, const GaussianShell& b, const double nucleus[3], double Z);
double contractedOverlapS(const ContractedSBasis& a, const ContractedSBasis& b);
double contractedKineticT(const ContractedSBasis& a, const ContractedSBasis& b);
double contractedNuclearV(const ContractedSBasis& a, const ContractedSBasis& b, const double nucleus[3], double Z);
double contractedERI(const ContractedSBasis& a, const ContractedSBasis& b,
                     const ContractedSBasis& c, const ContractedSBasis& d);

// ---------------- Hartree-Fock SCF ----------------
struct HartreeFockResult {
    int electrons = 2;
    double bondLengthBohr = 1.4;
    double nuclearRepulsionHartree = 0.0;
    double electronicEnergyHartree = 0.0;
    double totalEnergyHartree = 0.0;
    double homoHartree = 0.0;
    double lumoHartree = 0.0;
    int iterations = 0;
    bool converged = false;
    std::vector<double> orbitalEnergiesHartree;
    std::vector<double> moCoefficients; // column-major [basis][orbital]
    std::vector<ContractedSBasis> basisCopy;
    std::vector<double> densityMatrix; // P (basis x basis)
    double electronDensityAtPoint(const double rBohr[3]) const; // total density
};
struct STO3GBasisSet {
    std::vector<ContractedSBasis> basis;
    std::vector<std::array<double,3>> nucleusCenters;
    std::vector<double> nucleusZ;
    std::vector<double> overlapS; // n*n
    std::vector<double> hCore;    // n*n
    std::vector<double> eri;      // n^4 (i*n^3+j*n^2+k*n+l)
    int nBasis() const { return (int)basis.size(); }
};
STO3GBasisSet buildH2STO3G(double bondLengthBohr);
// Closed-shell RHF (H2: 2 electrons) using STO-3G; returns converged SCF result.
HartreeFockResult hartreeFockClosedShell(const STO3GBasisSet& bs, int nElectrons, int maxIter = 100, double tol = 1e-9);
HartreeFockResult hartreeFockH2(double bondLengthBohr);
// One-electron H2+ (STO-3G): lowest MO energy + nuclear repulsion.
HartreeFockResult hartreeFockH2Plus(double bondLengthBohr);
// Scan bond length for minimum total energy; returns equilibrium result.
HartreeFockResult h2Equilibrium(double rMinBohr = 0.8, double rMaxBohr = 3.0, int samples = 45);

} // namespace tl::phys
