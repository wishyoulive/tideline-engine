// Full 3D vector Maxwell solver on a staggered Yee grid.
// Engine-owned physics module: STL only, no renderer/audio/platform/UI dependencies.
//
// Field placement (cell indices i=0..nx-1, j=0..ny-1, k=0..nz-1):
//   Ex (i+1/2, j,   k  )     Hx (i,     j+1/2, k+1/2)
//   Ey (i,   j+1/2, k  )     Hy (i+1/2, j,     k+1/2)
//   Ez (i,   j,   k+1/2)     Hz (i+1/2, j+1/2, k  )
// Spatial units: metres. Time: seconds. SI constants CODATA 2018.
// Constitutive model:
//   D = eps0 * (epsR * E + sum P_osc)
//   H = B / (mu0 * muR)
//   dJ_osc/dt + gamma J_osc + omega0^2 P_osc = eps0 * strength * E,  J_osc = dP_osc/dt
//   (Drude: omega0=0, strength=omegaP^2; Lorentz: strength=deltaEps*omega0^2)
//   J_free = sigma * E + J_source,  M_free = sigmaM * H + M_source
// CPML is the Roden-Gedney convolutional PML (psi recursive convolution)
// applied to every spatial derivative of the curl operators.
#pragma once

#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

namespace tl::phys {

struct MaxwellVec3 {
    double x = 0.0, y = 0.0, z = 0.0;
    MaxwellVec3() = default;
    MaxwellVec3(double X, double Y, double Z) : x(X), y(Y), z(Z) {}
    MaxwellVec3 operator+(const MaxwellVec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    MaxwellVec3 operator-(const MaxwellVec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    MaxwellVec3 operator*(double s) const { return {x * s, y * s, z * s}; }
    MaxwellVec3 operator/(double s) const { return {x / s, y / s, z / s}; }
    MaxwellVec3& operator+=(const MaxwellVec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    double dot(const MaxwellVec3& o) const { return x * o.x + y * o.y + z * o.z; }
    MaxwellVec3 cross(const MaxwellVec3& o) const {
        return {y * o.z - z * o.y, z * o.x - x * o.z, x * o.y - y * o.x};
    }
    double norm2() const { return x * x + y * y + z * z; }
    double norm() const { return std::sqrt(norm2()); }
};

inline MaxwellVec3 operator*(double s, const MaxwellVec3& v) { return v * s; }

struct MaxwellOscillator {
    double omega0 = 0.0;   // resonance angular frequency [rad/s]; 0 for Drude
    double gamma = 0.0;    // damping rate [1/s]
    double strength = 0.0; // omegaP^2 for Drude, deltaEps*omega0^2 for Lorentz [rad^2/s^2]
};

struct MaxwellMaterial {
    std::string name;
    double epsR = 1.0;      // high-frequency relative permittivity
    double muR = 1.0;       // relative permeability
    double sigma = 0.0;     // electric conductivity [S/m]
    double sigmaM = 0.0;    // magnetic conductivity [Ohm/m] (lossy magnetic medium)
    std::vector<MaxwellOscillator> oscillators;
};

enum class MaxwellBoundary { PEC, PMC };

struct MaxwellConfig {
    int nx = 32, ny = 32, nz = 32;
    double dx = 1.0e-3, dy = 1.0e-3, dz = 1.0e-3;
    double dt = 0.0;        // <=0 => automatic 3D CFL time step in vacuum
    double cfl = 0.95;      // used when dt <= 0
    bool cpmlEnabled = true;
    int cpmlCells = 8;
    int cpmlOrder = 3;
    int cpmlAxes = 7;       // bit 0=x, 1=y, 2=z
    double cpmlR0 = 1.0e-8; // target reflection amplitude at outer boundary
    double cpmlKappaMax = 1.0;
    double cpmlAlphaMax = 0.0; // CFS alpha at outer boundary [S/m]
    MaxwellBoundary bcXMin = MaxwellBoundary::PEC;
    MaxwellBoundary bcXMax = MaxwellBoundary::PEC;
    MaxwellBoundary bcYMin = MaxwellBoundary::PEC;
    MaxwellBoundary bcYMax = MaxwellBoundary::PEC;
    MaxwellBoundary bcZMin = MaxwellBoundary::PEC;
    MaxwellBoundary bcZMax = MaxwellBoundary::PEC;
};

class MaxwellSolver {
public:
    static constexpr double eps0 = 8.8541878128e-12; // CODATA 2018 [F/m]
    static constexpr double mu0 = 1.25663706212e-6;  // CODATA 2018 [N/A^2]
    static constexpr double c0 = 299792458.0;        // [m/s]

    explicit MaxwellSolver(const MaxwellConfig& cfg = MaxwellConfig());

    // ---- configuration -------------------------------------------------
    const MaxwellConfig& config() const { return cfg_; }
    void setConfig(const MaxwellConfig& cfg);
    void setBoundary(MaxwellBoundary bc);
    void setBoundaryFaces(MaxwellBoundary xMin, MaxwellBoundary xMax,
                          MaxwellBoundary yMin, MaxwellBoundary yMax,
                          MaxwellBoundary zMin, MaxwellBoundary zMax);
    double timeStep() const { return dt_; }
    int nx() const { return cfg_.nx; }
    int ny() const { return cfg_.ny; }
    int nz() const { return cfg_.nz; }

    // ---- materials -----------------------------------------------------
    // Material 0 is initially vacuum/air. Cell material IDs index addMaterial().
    int addMaterial(const MaxwellMaterial& m);
    int findMaterial(const std::string& name) const;
    const MaxwellMaterial& material(int id) const;
    int materialCount() const { return static_cast<int>(materials_.size()); }
    void fillMaterial(int id);
    void setMaterialBox(int x0, int x1, int y0, int y1, int z0, int z1, int id);
    int cellMaterial(int i, int j, int k) const;
    void rebuildMaterialMaps();

    // ---- field access (Yee locations; see header comment) --------------
    // Ex: i in [0,nx), j in [0,ny], k in [0,nz]
    double& Ex(int i, int j, int k);
    double Ex(int i, int j, int k) const;
    // Ey: i in [0,nx], j in [0,ny), k in [0,nz]
    double& Ey(int i, int j, int k);
    double Ey(int i, int j, int k) const;
    // Ez: i in [0,nx], j in [0,ny], k in [0,nz)
    double& Ez(int i, int j, int k);
    double Ez(int i, int j, int k) const;
    // Hx: i in [0,nx], j in [0,ny), k in [0,nz)
    double& Hx(int i, int j, int k);
    double Hx(int i, int j, int k) const;
    // Hy: i in [0,nx), j in [0,ny], k in [0,nz)
    double& Hy(int i, int j, int k);
    double Hy(int i, int j, int k) const;
    // Hz: i in [0,nx), j in [0,ny), k in [0,nz]
    double& Hz(int i, int j, int k);
    double Hz(int i, int j, int k) const;

    // ---- sources / charge ---------------------------------------------
    // Source current densities live at the same staggered locations as E.
    // Magnetic source currents live at the H locations.
    void clearSources();
    void addJx(int i, int j, int k, double value);
    void addJy(int i, int j, int k, double value);
    void addJz(int i, int j, int k, double value);
    void addMx(int i, int j, int k, double value);
    void addMy(int i, int j, int k, double value);
    void addMz(int i, int j, int k, double value);
    double& Jx(int i, int j, int k);
    double& Jy(int i, int j, int k);
    double& Jz(int i, int j, int k);
    double& Mx(int i, int j, int k);
    double& My(int i, int j, int k);
    double& Mz(int i, int j, int k);
    double Jx(int i, int j, int k) const;
    double Jy(int i, int j, int k) const;
    double Jz(int i, int j, int k) const;
    double Mx(int i, int j, int k) const;
    double My(int i, int j, int k) const;
    double Mz(int i, int j, int k) const;

    // Charge density at grid nodes: (nx+1)*(ny+1)*(nz+1). q [C/m^3].
    double& charge(int i, int j, int k);
    double charge(int i, int j, int k) const;
    double totalCharge() const;

    // ---- stepping ------------------------------------------------------
    void resetFields();
    void resetAll();              // fields + sources + charge + polarization
    void step();
    void run(int steps);
    long long stepCount() const { return step_; }
    double simTime() const { return step_ * dt_; }

    // ---- interpolation / probes ---------------------------------------
    MaxwellVec3 sampleE(double x, double y, double z) const;
    MaxwellVec3 sampleH(double x, double y, double z) const;
    MaxwellVec3 poyntingAt(double x, double y, double z) const;

    // ---- diagnostics ---------------------------------------------------
    double electricEnergy() const;
    double magneticEnergy() const;
    double totalEnergy() const;
    // Time-centred symplectic invariant for the leapfrog fields: 0.5*int eps E^{n+1}.E^n + mu H^{n+1/2}.H^{n+1/2} dV.
    double conservedEnergy() const;
    double maxAbsE() const;
    double maxAbsH() const;
    double maxDivergenceE() const; // max |div E| at interior/valid nodes
    double maxGaussError() const;  // max |div E - rho/eps0|
    double maxContinuityResidual() const;
    void computeDivergenceE(std::vector<double>& divOut) const;
    void computeDivergenceJ(std::vector<double>& divOut) const;
    void computeCurlE(MaxwellVec3& c, int i, int j, int k) const;
    // Oscillator auxiliary fields (diagnostic): sum polarization current at Ex/Ey/Ez.
    MaxwellVec3 polarizationCurrentAt(double x, double y, double z) const;

private:
    // field sizes
    size_t nEx() const { return static_cast<size_t>(cfg_.nx) * (cfg_.ny + 1) * (cfg_.nz + 1); }
    size_t nEy() const { return static_cast<size_t>(cfg_.nx + 1) * cfg_.ny * (cfg_.nz + 1); }
    size_t nEz() const { return static_cast<size_t>(cfg_.nx + 1) * (cfg_.ny + 1) * cfg_.nz; }
    size_t nHx() const { return static_cast<size_t>(cfg_.nx + 1) * cfg_.ny * cfg_.nz; }
    size_t nHy() const { return static_cast<size_t>(cfg_.nx) * (cfg_.ny + 1) * cfg_.nz; }
    size_t nHz() const { return static_cast<size_t>(cfg_.nx) * cfg_.ny * (cfg_.nz + 1); }
    size_t nNodes() const { return static_cast<size_t>(cfg_.nx + 1) * (cfg_.ny + 1) * (cfg_.nz + 1); }
    size_t nCells() const { return static_cast<size_t>(cfg_.nx) * cfg_.ny * cfg_.nz; }

    size_t ixEx(int i, int j, int k) const { return (static_cast<size_t>(i) * (cfg_.ny + 1) + j) * (cfg_.nz + 1) + k; }
    size_t ixEy(int i, int j, int k) const { return (static_cast<size_t>(i) * cfg_.ny + j) * (cfg_.nz + 1) + k; }
    size_t ixEz(int i, int j, int k) const { return (static_cast<size_t>(i) * (cfg_.ny + 1) + j) * cfg_.nz + k; }
    size_t ixHx(int i, int j, int k) const { return (static_cast<size_t>(i) * cfg_.ny + j) * cfg_.nz + k; }
    size_t ixHy(int i, int j, int k) const { return (static_cast<size_t>(i) * (cfg_.ny + 1) + j) * cfg_.nz + k; }
    size_t ixHz(int i, int j, int k) const { return (static_cast<size_t>(i) * cfg_.ny + j) * (cfg_.nz + 1) + k; }
    size_t ixCell(int i, int j, int k) const { return (static_cast<size_t>(i) * cfg_.ny + j) * cfg_.nz + k; }
    size_t ixNode(int i, int j, int k) const { return (static_cast<size_t>(i) * (cfg_.ny + 1) + j) * (cfg_.nz + 1) + k; }

    struct CpmlCoef {
        double kappa = 1.0;
        double sigma = 0.0;
        double alpha = 0.0;
        double b = 1.0;
        double c = 0.0;
    };

    void allocateAll();
    void computeTimeStep();
    void buildCpml1D(int n, double h, double len, int axisBit, std::vector<CpmlCoef>& nodes,
                     std::vector<CpmlCoef>& halves) const;
    void ensureMaterialMaps();
    void applyBoundaryE();
    void updateChargeFromCurrent();

    MaxwellConfig cfg_;
    double dt_ = 0.0;
    long long step_ = 0;
    bool mapsDirty_ = true;

    std::vector<MaxwellMaterial> materials_;
    std::vector<int> cellMat_;

    // fields
    std::vector<double> ex_, ey_, ez_, hx_, hy_, hz_;
    std::vector<double> exPrev_, eyPrev_, ezPrev_;
    // source current densities and magnetic currents
    std::vector<double> jsx_, jsy_, jsz_, msx_, msy_, msz_;
    // node charge
    std::vector<double> rho_;
    // total free-current density evaluated for continuity updates (C/m^3 residual)
    std::vector<double> divJLast_;

    // material maps at field locations
    std::vector<double> epsEx_, epsEy_, epsEz_;     // eps0*epsR_eff [F/m]
    std::vector<double> sigEx_, sigEy_, sigEz_;     // [S/m]
    std::vector<double> muHx_, muHy_, muHz_;       // mu0*muR_eff [H/m]
    std::vector<double> invMuHx_, invMuHy_, invMuHz_;
    std::vector<double> sigMHx_, sigMHy_, sigMHz_; // magnetic loss [Ohm/m]
    std::vector<double> oscW0Ex_, oscGamEx_, oscStrEx_;
    std::vector<double> oscW0Ey_, oscGamEy_, oscStrEy_;
    std::vector<double> oscW0Ez_, oscGamEz_, oscStrEz_;
    int maxOsc_ = 0;

    // dispersive auxiliary fields: [slot * N + loc]
    std::vector<double> pEx_, jEx_, pEy_, jEy_, pEz_, jEz_;

    // CPML 1D coefficient tables (nodes and half positions)
    std::vector<CpmlCoef> cpXNode_, cpXHalf_, cpYNode_, cpYHalf_, cpZNode_, cpZHalf_;
    // CPML psi fields: derivative directions for each target component
    std::vector<double> psiExY_, psiExZ_;
    std::vector<double> psiEyZ_, psiEyX_;
    std::vector<double> psiEzX_, psiEzY_;
    std::vector<double> psiHxY_, psiHxZ_;
    std::vector<double> psiHyZ_, psiHyX_;
    std::vector<double> psiHzX_, psiHzY_;
};

} // namespace tl::phys
