#pragma once
// 3D incompressible Navier-Stokes continuum solver on a staggered Marker-And-Cell (MAC) grid.
// Engine-owned physics module (NO renderer / geo / audio / platform / UI headers).
//
// Layout (SI units everywhere):
//   cells   : nx * ny * nz at centres ((i+0.5)dx, (j+0.5)dy, (k+0.5)dz)  -> p, T, scalars
//   u faces : (nx+1)*ny*nz at (i*dx, (j+0.5)dy, (k+0.5)dz)               -> index U(i,j,k), i=0..nx
//   v faces : nx*(ny+1)*nz at ((i+0.5)dx, j*dy, (k+0.5)dz)               -> V(i,j,k), j=0..ny
//   w faces : nx*ny*(nz+1) at ((i+0.5)dx, (j+0.5)dy, k*dz)               -> W(i,j,k), k=0..nz
// Face arrays carry one ghost layer in the two tangential directions (for no-slip / free-slip
// interpolation and wall shear); the accessors below only expose physical entries.
//
// Governing equations (Boussinesq incompressible Navier-Stokes):
//   du/dt + (u.grad)u = -grad(p)/rho0 + div((nu + nu_t) grad u) + B * (-g_vec)
//                       - 2 Omega x u + a_body - drag*u + wind forcing
//   div u = 0
//   dT/dt + div(u T) = div(kappa_T grad T)             (advected in conservative flux form)
//   dc_s/dt + div(u c_s) = div(D_s grad c_s)
//   B = beta_T (T - T0) + sum_s beta_s (c_s - ref_s);  rho = rho0 (1 - B)
//   nu_t = (Cs * Delta)^2 |S|,  |S| = sqrt(2 S_ij S_ij),  Cs = 0.17 (Lilly 1992, standard
//   Smagorinsky closure), Delta = (dx dy dz)^(1/3).
//
// Numerics:
//   * Velocity advection: semi-Lagrangian RK2 backtrace with trilinear interpolation, or
//     MacCormack (Selle et al. 2008) with local 8-corner min/max limiter.
//   * Scalar / temperature advection: conservative finite-volume MUSCL (minmod slope limiter)
//     using the divergence-free MAC face velocities; closed/periodic domains conserve total mass
//     to round-off.
//   * Viscous / diffusive term: factored Crank-Nicolson ADI (approximate factorization
//     (I-aDx)(I-aDy)(I-aDz) u^{n+1} = (I+aDx)(I+aDy)(I+aDz) u^n, a = nu dt / 2) with tridiagonal
//     (cyclic Sherman-Morrison for periodic axes) line solves; second-order no-slip wall ghost
//     g = (8/3)Uw - 2u0 + (1/3)u1; free-slip/Open zero normal gradient. Smagorinsky eddy
//     viscosity is added explicitly with automatic viscous sub-cycling.
//   * Pressure projection: 7-point 3D Poisson solved by matrix-free PCG (Jacobi preconditioner,
//     warm-started) or red-black-free lexicographic SOR; Neumann (dp/dn=0) at solid walls,
//     p=0 Dirichlet at Open boundaries, periodic wrap otherwise. After projection the discrete
//     divergence is driven to ~poissonTol * ||div||_2.
//   * Coriolis: exact Rodrigues rotation of the face-centred velocity vector by -2 Omega dt
//     (conserves kinetic energy, unconditional).
//   * Body forces: Boussinesq buoyancy (gravity is hydrostatic and only the density anomaly
//     drives flow), constant body acceleration, linear drag, volumetric wind drag, and a
//     surface wind stress applied to the top (y = ny*dy) cell layer (y is vertical).
//   * Time step: CFL cflMax (convective) + acceleration bound; step(dt) auto-subdivides up to
//     maxSubsteps; if the budget is exhausted it returns the time actually advanced and sets
//     lastTruncated = true (CFL is never deliberately violated).
//
// Boundary condition conventions: cfg.bcMin[a] / cfg.bcMax[a] for axis a = 0(x),1(y),2(z).
// A periodic axis must be Periodic on both ends (Periodic on one end is promoted in ctor).
// cfg.wallVel[face][component], face = 0:xmin, 1:xmax, 2:ymin, 3:ymax, 4:zmin, 5:zmax.
// Solid walls always enforce zero normal penetration using wallVel[face][normal]; tangential
// velocity uses NoSlip (wallVel tangential, 2nd-order ghost) or FreeSlip (zero shear).
// Open boundaries keep the normal face velocity as a free unknown: outflow is extrapolated in
// advection, diffusion uses zero normal gradient, and the projection imposes p = 0 on the face
// (Dirichlet) so the flux can adjust to keep the interior divergence-free.

#include <cstddef>
#include <string>
#include <vector>

namespace tl::phys {

enum class HydroBC : unsigned char {
    SolidNoSlip = 0,
    SolidFreeSlip = 1,
    Open = 2,       // zero-gradient velocity (normal), p = 0 Dirichlet on the face
    Periodic = 3
};

enum class HydroAdvection : unsigned char {
    SemiLagrangian = 0,
    MacCormack = 1
};

enum class HydroPoisson : unsigned char {
    PCG = 0,
    SOR = 1
};

struct HydroConfig {
    int nx = 16, ny = 16, nz = 16;
    double dx = 0.1, dy = 0.1, dz = 0.1;

    // Fluid properties
    double nu = 1.0e-3;          // kinematic molecular viscosity [m^2/s]
    double kappaT = 0.0;         // thermal diffusivity [m^2/s]
    double rho0 = 1000.0;        // reference density [kg/m^3]
    double betaT = 0.0;          // thermal expansion coefficient [1/K] (Boussinesq)
    double T0 = 293.15;          // reference temperature [K]

    // Body forcing
    double gravity[3] = {0.0, -9.81, 0.0};        // gravitational acceleration vector [m/s^2]
    double bodyAccel[3] = {0.0, 0.0, 0.0};        // constant body acceleration [m/s^2]
    double coriolisOmega[3] = {0.0, 0.0, 0.0};    // frame rotation vector [rad/s]
    double dragCoeff = 0.0;                       // linear bulk drag [1/s]
    bool enableBuoyancy = true;
    bool enableCoriolis = true;

    // Wind forcing (y is vertical; surface stress acts on the top y layer)
    bool enableWind = false;
    double windVel[3] = {0.0, 0.0, 0.0};          // wind velocity [m/s]
    double windDrag = 0.0;                        // volumetric exchange coefficient [1/s]
    double windStress = 0.0;                      // surface drag coefficient Cd [-]
    double rhoAir = 1.225;                        // air density [kg/m^3]

    // Turbulence closure (Smagorinsky)
    bool smagorinsky = false;
    double smagorinskyCs = 0.17;                  // standard Lilly (1992) value
    double turbulentPrandtl = 0.85;               // turbulent Prandtl/Schmidt number

    // Numerics
    HydroAdvection advection = HydroAdvection::MacCormack;
    bool tricubicAdvection = true; // 4^3 Lagrange interpolation for velocity advection (2nd+ order low-dissipation; set false for cheaper trilinear)
    HydroPoisson poisson = HydroPoisson::PCG;
    double cflMax = 0.5;
    double poissonTol = 1.0e-9;
    int poissonMaxIter = 400;
    double sorOmega = 1.85;
    int maxSubsteps = 32;
    bool autoSubstep = true;
    double viscosityCfl = 0.15;                   // explicit SGS diffusion stability target

    // Boundary conditions per axis [x,y,z] and per face wall velocity [6][3]
    HydroBC bcMin[3] = {HydroBC::SolidNoSlip, HydroBC::SolidNoSlip, HydroBC::SolidNoSlip};
    HydroBC bcMax[3] = {HydroBC::SolidNoSlip, HydroBC::SolidNoSlip, HydroBC::SolidNoSlip};
    double wallVel[6][3] = {};
};

// Passive scalar (species / density anomaly) field transported on the cell grid.
struct HydroScalar {
    std::string name;
    std::vector<double> c;     // cell-centred concentration
    double diffusivity = 0.0;  // molecular diffusivity [m^2/s]
    double buoyancy = 0.0;     // density anomaly coefficient: rho = rho0(1 - buoyancy*(c-ref))
    double refValue = 0.0;
};

struct HydroDiagnostics {
    double time = 0.0;
    double kineticEnergy = 0.0;    // (1/2) integral |u|^2 dV  [m^5/s^2]
    double kineticEnergyJ = 0.0;   // (rho0/2) integral |u|^2 dV [J]
    double enstrophy = 0.0;        // (1/2) integral |curl u|^2 dV [m^5/s^4]
    double maxSpeed = 0.0;
    double maxAbsVorticity = 0.0;
    double maxDivergence = 0.0;
    double l2Divergence = 0.0;
    double momentum[3] = {0.0, 0.0, 0.0}; // integral u dV [m^4/s]
    double meanTemperature = 0.0;
    double totalHeat = 0.0;        // integral T dV [K m^3]
    std::vector<double> scalarTotals; // integral c_s dV
    double maxEddyViscosity = 0.0;
    double maxCfl = 0.0;           // max convective CFL actually used over the last step()
    double pressureMin = 0.0, pressureMax = 0.0;
    double reynolds = 0.0;         // U_ref L_ref / nu with U_ref = maxSpeed, L_ref = max domain extent
    int lastSubsteps = 0;
    int lastPoissonIters = 0;
    double lastPoissonResidual = 0.0;
    double lastDt = 0.0;
    bool lastTruncated = false;
};

class Hydro3D {
public:
    HydroConfig cfg;
    int nx = 0, ny = 0, nz = 0;
    int N[3] = {0, 0, 0};
    double h[3] = {0.0, 0.0, 0.0};
    double time = 0.0;

    // Staggered face fields (ghost-padded) and cell-centred fields.
    std::vector<double> u, v, w;
    std::vector<double> p, T;
    std::vector<HydroScalar> scalars;

    // Step statistics.
    int lastSubsteps = 0;
    double lastDtUsed = 0.0;
    double lastMaxCfl = 0.0;
    double lastPoissonResidual = 0.0;
    int lastPoissonIters = 0;
    bool lastTruncated = false;
    double maxEddyViscositySeen = 0.0;

    explicit Hydro3D(const HydroConfig& config);

    // ---- indexing / element access (physical indices only; see top-of-file layout) ----
    size_t iu(int i, int j, int k) const {
        return ((size_t)(k + 1) * (size_t)(ny + 2) + (size_t)(j + 1)) * (size_t)(nx + 1) + (size_t)i;
    }
    size_t iv(int i, int j, int k) const {
        return ((size_t)(k + 1) * (size_t)(ny + 1) + (size_t)j) * (size_t)(nx + 2) + (size_t)(i + 1);
    }
    size_t iw(int i, int j, int k) const {
        return ((size_t)k * (size_t)(ny + 2) + (size_t)(j + 1)) * (size_t)(nx + 2) + (size_t)(i + 1);
    }
    size_t ic(int i, int j, int k) const {
        return ((size_t)k * (size_t)ny + (size_t)j) * (size_t)nx + (size_t)i;
    }
    double& U(int i, int j, int k) { return u[iu(i, j, k)]; }
    double& V(int i, int j, int k) { return v[iv(i, j, k)]; }
    double& W(int i, int j, int k) { return w[iw(i, j, k)]; }
    double& P(int i, int j, int k) { return p[ic(i, j, k)]; }
    double& Temp(int i, int j, int k) { return T[ic(i, j, k)]; }
    double U(int i, int j, int k) const { return u[iu(i, j, k)]; }
    double V(int i, int j, int k) const { return v[iv(i, j, k)]; }
    double W(int i, int j, int k) const { return w[iw(i, j, k)]; }
    double P(int i, int j, int k) const { return p[ic(i, j, k)]; }
    double Temp(int i, int j, int k) const { return T[ic(i, j, k)]; }
    double Scal(int s, int i, int j, int k) const { return scalars[(size_t)s].c[ic(i, j, k)]; }
    double& Scal(int s, int i, int j, int k) { return scalars[(size_t)s].c[ic(i, j, k)]; }

    // ---- setup / state helpers ----
    int addScalar(const std::string& name, double diffusivity, double buoyancy,
                  double refValue, double initialValue = 0.0);
    int findScalar(const std::string& name) const;
    void setWallVelocity(int face, double vx, double vy, double vz);
    void fillVelocity(double uu, double vv, double ww);
    void setTemperature(double t);
    void setScalarConstant(int s, double value);
    void zeroVelocity();
    void applyBoundary();

    // ---- sampling (physical coordinates) ----
    void sampleVelocity(double x, double y, double z, double& uu, double& vv, double& ww) const;
    double sampleTemperature(double x, double y, double z) const;
    double sampleScalar(int s, double x, double y, double z) const;

    // ---- diagnostics ----
    double divergenceAt(int i, int j, int k) const;
    double maxDivergence() const;
    double l2Divergence() const;
    double kineticEnergy() const;
    double kineticEnergyJ() const;
    void momentum(double out[3]) const;
    double enstrophy() const;
    double maxSpeed() const;
    void velocityAtCell(int i, int j, int k, double out[3]) const;
    void vorticityAtCell(int i, int j, int k, double out[3]) const;
    double densityAt(int i, int j, int k) const;
    double totalTemperature() const;
    double meanTemperature() const;
    double totalScalar(int s) const;
    double scalarMin(int s) const;
    double scalarMax(int s) const;
    double maxAbsValue(int comp) const; // comp 0/1/2 -> max |u|,|v|,|w| over active faces
    HydroDiagnostics diagnostics() const;

    // ---- time stepping ----
    double cfl(double dt) const;       // convective CFL for a trial dt
    double stableDt() const;           // largest dt satisfying convective + acceleration limits
    double step(double dt);            // advances up to dt (auto CFL substeps); returns actual dt
    void stepOnce(double dt);
    void project(double dt);           // pressure projection (public for tests / coupling)
    void computeEddyViscosity(std::vector<double>& nuT) const;

private:
    // ---- layout ----
    size_t base_[3] = {0, 0, 0};
    ptrdiff_t stride_[3][3] = {{0}};
    bool periodic_[3] = {false, false, false};
    bool hasOpen_ = false;
    size_t ncells_ = 0;
    double cellVol_ = 0.0;

    // ---- Poisson operator ----
    std::vector<double> pDiag_;
    std::vector<double> rhs_, div_, pWork0_, pWork1_, pWork2_, pWork3_;

    // ---- scratch ----
    std::vector<double> tmpU_, tmpV_, tmpW_, workA_, workB_;
    std::vector<double> frcU_, frcV_, frcW_;
    std::vector<double> delta_;
    std::vector<double> nuT_;

    // ---- access ----
    inline double& A(int c, int i, int j, int k) {
        return (c == 0 ? u : (c == 1 ? v : w))[base_[c] + (size_t)i * (size_t)stride_[c][0] +
                                                   (size_t)j * (size_t)stride_[c][1] +
                                                   (size_t)k * (size_t)stride_[c][2]];
    }
    inline double A(int c, int i, int j, int k) const {
        return (c == 0 ? u : (c == 1 ? v : w))[base_[c] + (size_t)i * (size_t)stride_[c][0] +
                                              (size_t)j * (size_t)stride_[c][1] +
                                              (size_t)k * (size_t)stride_[c][2]];
    }
    inline std::vector<double>& field(int c) { return c == 0 ? u : (c == 1 ? v : w); }
    inline const std::vector<double>& field(int c) const { return c == 0 ? u : (c == 1 ? v : w); }
    inline size_t coff(int c, int i, int j, int k) const {
        return base_[c] + (size_t)i * (size_t)stride_[c][0] + (size_t)j * (size_t)stride_[c][1] +
               (size_t)k * (size_t)stride_[c][2];
    }

    // ---- boundary ----
    void applyBoundaryComp(int c);
    double wallComp(int face, int c) const { return cfg.wallVel[face][c]; }

    // ---- advection ----
    void advectVelocity(double dt);
    void advectComponent(int c, double dt);
    double sampleComp(int c, const std::vector<double>& f, double x, double y, double z) const;
    double sampleCompMinMax(int c, const std::vector<double>& f, double x, double y, double z,
                            double& mn, double& mx) const;
    double sampleCompCubic(int c, const std::vector<double>& f, double x, double y, double z,
                           double* mnOut = nullptr, double* mxOut = nullptr) const;
    void clampPoint(double& x, double& y, double& z) const;
    void advectScalarField(std::vector<double>& f, double dt);
    void advectScalars(double dt);

    // ---- diffusion ----
    struct AxisInfo {
        int N = 0;
        int len = 0;
        bool periodic = false;
        bool normal = false;
        HydroBC bcMin = HydroBC::SolidNoSlip, bcMax = HydroBC::SolidNoSlip;
        double wMin = 0.0, wMax = 0.0;
        int lo = 0, hi = 0;
    };
    AxisInfo axisInfo(int c, int a) const;
    void computeLComp(int c, int a, const std::vector<double>& src, std::vector<double>& dst) const;
    void solveImplicitComp(int c, int a, double alpha, const std::vector<double>& in,
                           std::vector<double>& out) const;
    void diffuseComponent(int c, double nu, double dt, const std::vector<double>* forceAccel = nullptr);
    void diffuseCellField(std::vector<double>& f, double D, double dt);
    void diffuseScalars(double dt);
    void applySmagorinsky(double dt);
    void sgsDiffusionComp(int c, const std::vector<double>& nuT, const std::vector<double>& src,
                          std::vector<double>& out) const;
    void sgsDiffusionCell(const std::vector<double>& coef, const std::vector<double>& src,
                          std::vector<double>& out) const;

    // ---- forces / projection ----
    void applyCoriolis(double dt);
    void computeBodyForces(int c, std::vector<double>& accel) const;
    void computeDivergence(std::vector<double>& div) const;
    void computePoissonRHS(double dt, std::vector<double>& b);
    void applyPoissonA(const std::vector<double>& x, std::vector<double>& y) const;
    int solvePoissonPCG(std::vector<double>& x, const std::vector<double>& b, double& relRes);
    int solvePoissonSOR(std::vector<double>& x, const std::vector<double>& b, double& relRes);
    void normalRange(int c, int& lo, int& hi) const;
    void correctVelocity(double dt);
    double buoyancyAtCell(int i, int j, int k) const;
    void computeEddyViscosityInternal(std::vector<double>& nuT) const;
};

} // namespace tl::phys
