#pragma once
// Engine-owned 3D finite-element solid mechanics (SI units; no renderer/geo/audio/platform/UI deps).
//
// Formulation
//   * 4-node linear tetrahedra (TET4, constant strain), isotropic linear elasticity with Young's
//     modulus E and Poisson ratio nu (Lame lambda/mu), exact element volume and B-matrix.
//   * Consistent and row-sum lumped mass matrices; global CSR sparse assembly with Dirichlet
//     elimination (free-DOF map) and Jacobi-preconditioned conjugate gradients.
//   * Explicit velocity-Verlet (kick-drift-kick) dynamics with lumped mass, per-element exact
//     generalized eigenvalue stability bound, Rayleigh damping C = alpha M + beta K, gravity,
//     consistent surface tractions/pressure and nodal loads.
//   * Implicit Newmark-beta (gamma = 1/2, beta = 1/4, average acceleration, unconditionally stable)
//     sparse dynamic step; linear static solve; nonlinear static Newton solve with J2 plasticity
//     and consistent algorithmic tangent.
//   * J2 (von Mises) small-strain plasticity with isotropic linear hardening: radial return
//     mapping + consistent tangent (Simo & Hughes, Computational Inelasticity, 1998, ch. 3).
//   * Fracture: von Mises / maximum principal tensile / minimum principal compressive / equivalent
//     plastic strain criteria with either element deletion + global re-assembly, or scalar
//     stiffness degradation D = 1 - exp(-(F-1)/s) (standard exponential softening damage closure,
//     e.g. Lemaitre & Chaboche; documented closure, energy dissipation is not regularised by a
//     crack-band length).
//   * Stress/strain recovery: strain, nominal/effective stress (Voigt), von Mises, principal
//     stresses (Jacobi eigen-solver), elastic stored energy, plastic dissipation, fracture events.
//   * Deterministic tetrahedral mesh builders: box/bar/beam/plate/cube (6-tet conforming Kuhn
//     split) and 1->8 midpoint refinement with shortest-diagonal octahedron split.
//
// References for standard formulations: Bathe, Finite Element Procedures (1996); Hughes, The
// Finite Element Method (1987); Zienkiewicz & Taylor, The Finite Element Method Vol. 2 (2000).
// Material values are measured/reference constants; source tables are cited next to each entry
// in fem.cpp (standardMaterials()).
#include <array>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

namespace tl::phys::fem {

// ---------------------------------------------------------------------------------------------
// Small vector type (nested namespace avoids collisions with other engine modules' Vec3).
// ---------------------------------------------------------------------------------------------
struct Vec3 {
    double x = 0.0, y = 0.0, z = 0.0;
};
inline Vec3 operator+(const Vec3& a, const Vec3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Vec3 operator-(const Vec3& a, const Vec3& b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Vec3 operator-(const Vec3& a) { return {-a.x, -a.y, -a.z}; }
inline Vec3 operator*(const Vec3& a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline Vec3 operator*(double s, const Vec3& a) { return {a.x * s, a.y * s, a.z * s}; }
inline Vec3 operator/(const Vec3& a, double s) { return {a.x / s, a.y / s, a.z / s}; }
inline Vec3& operator+=(Vec3& a, const Vec3& b) { a.x += b.x; a.y += b.y; a.z += b.z; return a; }
inline Vec3& operator-=(Vec3& a, const Vec3& b) { a.x -= b.x; a.y -= b.y; a.z -= b.z; return a; }
inline Vec3& operator*=(Vec3& a, double s) { a.x *= s; a.y *= s; a.z *= s; return a; }
inline double dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double normSquared(const Vec3& a) { return dot(a, a); }
inline double norm(const Vec3& a) { return std::sqrt(dot(a, a)); }
inline Vec3 normalized(const Vec3& a) {
    double n = norm(a);
    return n > 0.0 ? a / n : Vec3{0.0, 0.0, 0.0};
}
inline double component(const Vec3& a, int i) { return i == 0 ? a.x : (i == 1 ? a.y : a.z); }
inline void setComponent(Vec3& a, int i, double v) {
    if (i == 0) a.x = v; else if (i == 1) a.y = v; else a.z = v;
}
inline int dofIndex(int node, int comp) { return node * 3 + comp; }

// ---------------------------------------------------------------------------------------------
// Material: isotropic small-strain linear elasticity + optional J2 plasticity + failure thresholds.
// Strength thresholds <= 0 are disabled. Fracture uses whichever criteria are enabled in
// FractureOptions and have a positive threshold here.
// ---------------------------------------------------------------------------------------------
struct Material {
    std::string name = "custom";
    double youngsModulusPa = 200.0e9;   // E [Pa]
    double poissonRatio = 0.30;         // nu [-], -1 < nu < 0.5
    double densityKgM3 = 7850.0;        // rho [kg/m^3]
    double yieldStressPa = 0.0;         // J2 yield stress sigma_y0 [Pa]; <= 0 => elastic
    double hardeningModulusPa = 0.0;    // isotropic hardening slope H = d(sigma_y)/d(eps_p) [Pa]
    double tensileStrengthPa = 0.0;     // max principal failure stress [Pa]
    double compressiveStrengthPa = 0.0; // -min principal failure stress [Pa]
    double ultimateVonMisesPa = 0.0;    // von Mises failure stress [Pa]
    double fracturePlasticStrain = 0.0; // equivalent plastic strain failure [-]
};

double lameLambda(const Material& m);           // lambda = E nu / ((1+nu)(1-2nu)) [Pa]
double lameMu(const Material& m);               // mu = E / (2(1+nu)) [Pa]
double bulkModulus(const Material& m);          // K = E / (3(1-2nu)) [Pa]
double longitudinalWaveSpeed(const Material& m); // c_p = sqrt((lambda+2mu)/rho) [m/s]
double shearWaveSpeed(const Material& m);       // c_s = sqrt(mu/rho) [m/s]

// Measured/reference material library (values in SI; citations in fem.cpp). Includes structural
// steel, stainless steel, aluminium, copper, titanium, brass, magnesium, granite, basalt,
// limestone, concrete, soda-lime glass, white oak (along grain), PMMA, cortical bone, alumina,
// ice and diamond.
const std::vector<Material>& standardMaterials();
const Material* findStandardMaterial(const std::string& name);

// ---------------------------------------------------------------------------------------------
// Tetrahedral mesh and deterministic builders.
// ---------------------------------------------------------------------------------------------
struct TetMesh {
    std::vector<Vec3> nodes;                  // node coordinates [m]
    std::vector<std::array<int, 4>> tets;     // 4 node indices per TET4
    void clear() { nodes.clear(); tets.clear(); }
    bool empty() const { return nodes.empty() || tets.empty(); }
    double signedTetVolume(int t) const;
    double totalVolume() const;
    void orientPositive();                    // swap nodes 2,3 for negative-volume tets
    bool validate(std::string* reason = nullptr) const;
};

// Structured box spanning [0, sx] x [0, sy] x [0, sz] with nx*ny*nz hexahedral cells, each split
// into 6 conforming Kuhn tetrahedra (positive orientation, consistent face diagonals).
TetMesh makeBoxMesh(double sx, double sy, double sz, int nx, int ny, int nz);
// Bar/beam along +x: [0, length] x [0, width] x [0, height].
TetMesh makeBarMesh(double length, double width, double height, int nx, int ny, int nz);
TetMesh makeBeamMesh(double length, double width, double height, int nx, int ny, int nz);
// Plate in x-y with thickness along z: [0, width] x [0, height] x [0, thickness].
TetMesh makePlateMesh(double width, double height, double thickness, int nx, int ny, int nz = 1);
// Cube [0, side]^3 with n cells per edge (n^3 * 6 tets).
TetMesh makeCubeMesh(double side, int n);
// Deterministic conforming 1->8 midpoint refinement; volume preserved. Each parent tet produces 4
// corner tets plus 4 octahedron tets around the shortest interior diagonal (deterministic ties).
TetMesh refineUniform(const TetMesh& mesh);

struct BoundaryFace {
    std::array<int, 3> nodes {};
    Vec3 outwardNormal {};
    double area = 0.0;
};
std::vector<BoundaryFace> extractBoundaryFaces(const TetMesh& mesh);
std::vector<int> selectNodesOnPlane(const TetMesh& mesh, int axis, double coordinate, double tol = 1e-9);
std::vector<int> selectNodesInBox(const TetMesh& mesh, const Vec3& lo, const Vec3& hi, double tol = 1e-9);

// Element kinematics (constant over a TET4).
struct TetGeometry {
    double volume = 0.0;
    Vec3 centroid {};
    Vec3 gradN[4] {}; // shape function gradients dN_a/dx [1/m]
};

// ---------------------------------------------------------------------------------------------
// Element state, fracture options and events.
// ---------------------------------------------------------------------------------------------
enum class FractureMode {
    ElementDeletion,       // remove elements with failure index F > 1 and re-assemble the system
    StiffnessDegradation   // scalar damage D in [0,1], stiffness scaled by max(1-D, residual)
};

struct FractureOptions {
    bool enabled = false;
    FractureMode mode = FractureMode::ElementDeletion;
    bool useTensilePrincipal = true;
    bool useCompressivePrincipal = true;
    bool useVonMises = true;
    bool usePlasticStrain = true;
    // Degrade mode exponential softening: D = 1 - exp(-(F-1)/damageSoftening) for F > 1.
    double damageSoftening = 0.2;
    double residualStiffnessFraction = 1e-4; // stiffness floor in Degrade mode
    bool deleteFullyDamaged = false;         // Degrade mode: delete when 1-D <= residual
};

struct ElementState {
    bool active = true;
    double damage = 0.0;                 // scalar stiffness degradation D in [0,1]
    double vonMisesStressPa = 0.0;       // effective (undamaged) von Mises stress [Pa]
    double maxPrincipalStressPa = 0.0;   // effective principal stress max [Pa]
    double minPrincipalStressPa = 0.0;   // effective principal stress min [Pa]
    double failureIndex = 0.0;           // max criterion ratio (1.0 = failure onset)
    double equivPlasticStrain = 0.0;     // accumulated equivalent plastic strain [-]
    double plasticWorkJ = 0.0;           // dissipated plastic work [J]
    double strainEnergyJ = 0.0;          // stored elastic energy (incl. damage factor) [J]
    std::array<double, 6> strain {};         // total engineering strain (xx,yy,zz,gxy,gyz,gzx)
    std::array<double, 6> stress {};         // nominal Cauchy stress (xx,yy,zz,txy,tyz,tzx) [Pa]
    std::array<double, 6> plasticStrain {};  // engineering plastic strain (same Voigt order)
};

struct FractureEvent {
    int element = -1;
    double time = 0.0;
    double failureIndex = 1.0;
    double vonMisesPa = 0.0;
    double maxPrincipalPa = 0.0;
    double equivPlasticStrain = 0.0;
    Vec3 centroid {};
};

// ---------------------------------------------------------------------------------------------
// Sparse CSR matrix and PCG solver.
// ---------------------------------------------------------------------------------------------
struct SparseMatrixCSR {
    int n = 0;
    std::vector<int> rowPtr; // size n+1
    std::vector<int> colIdx; // size nnz
    std::vector<double> values; // size nnz
    int nonZeros() const { return static_cast<int>(values.size()); }
    void multiply(const std::vector<double>& x, std::vector<double>& y) const;
    double get(int i, int j) const; // linear/binary search; returns 0 if absent
    bool isSymmetric(double tolerance = 1e-9) const;
    double frobeniusNorm() const;
};

struct SolverOptions {
    int maxIterations = 4000;
    double relativeTolerance = 1e-10;
    double absoluteTolerance = 1e-12;
};

struct SolverStats {
    bool converged = false;
    int iterations = 0;
    double initialResidual = 0.0;
    double finalResidual = 0.0;
    double relativeResidual = 0.0;
};

// Jacobi-preconditioned conjugate gradients for SPD CSR systems.
SolverStats solvePCG(const SparseMatrixCSR& A, const std::vector<double>& b,
                     std::vector<double>& x, const SolverOptions& opt = {});

// ---------------------------------------------------------------------------------------------
// FEMBody: owns mesh, material, nodal/element state, sparse system and solvers.
// ---------------------------------------------------------------------------------------------
class FEMBody {
public:
    // ---- configuration / input ----
    TetMesh mesh;
    Material material;
    FractureOptions fracture;
    bool enablePlasticity = true;
    bool useConsistentMass = true; // implicit Newmark / mass matrix; explicit always uses lumped
    double rayleighAlpha = 0.0;    // 1/s, C += alpha * M
    double rayleighBeta = 0.0;     // s,   C += beta * K (damaged elastic stiffness)
    Vec3 gravity {0.0, 0.0, 0.0};  // m/s^2

    // ---- nodal state (size == mesh.nodes.size()) ----
    std::vector<Vec3> displacement;
    std::vector<Vec3> velocity;
    std::vector<Vec3> acceleration;
    std::vector<Vec3> internalForce;
    std::vector<Vec3> nodalLoads;   // persistent applied loads (traction/pressure/point)
    std::vector<double> nodeMass;   // row-sum lumped nodal mass from active elements [kg]

    // ---- per-DOF Dirichlet constraints (size == 3 * nodes) ----
    std::vector<char> fixedDof;
    std::vector<double> fixedValue;

    // ---- element state / cached kinematics ----
    std::vector<ElementState> elements;
    std::vector<TetGeometry> geometry;
    std::vector<std::array<double, 72>> elemB;   // 6x12 B matrix (row-major)
    std::vector<std::array<double, 72>> elemDB;  // 6x12 D*B
    std::vector<std::array<double, 144>> elemK;  // 12x12 elastic element stiffness
    std::array<double, 36> Dmat {};              // 6x6 elasticity matrix

    // ---- diagnostics ----
    std::vector<FractureEvent> fractureEvents;
    int deletedElementCount = 0;
    double simTime = 0.0;
    int stepCount = 0;

    // ---- reduced-system internals (public for introspection/tests) ----
    std::vector<int> eqOfDof;                  // -1 for fixed/inactive DOFs
    std::vector<int> dofOfEq;
    int freeDofs = 0;
    std::vector<std::array<int, 12>> elemEq;    // local -> equation index or -1
    std::vector<std::array<int, 144>> elemPos;  // local (i,j) -> CSR value index or -1
    std::vector<int> patternRowPtr;
    std::vector<int> patternColIdx;
    bool systemDirty = true;
    bool accelReady = false;
    std::vector<double> elemMaxEigenvalueCache;

    FEMBody() = default;
    FEMBody(const TetMesh& mesh_, const Material& material_);

    // Build kinematics, stiffness, element states, lumped mass and reduced system.
    void build();
    void setMesh(const TetMesh& mesh_);
    void setMaterial(const Material& material_);

    int nodeCount() const { return static_cast<int>(mesh.nodes.size()); }
    int tetCount() const { return static_cast<int>(mesh.tets.size()); }
    int activeElementCount() const;

    // ---- constraints ----
    void clearBCs();
    void fixNode(int node);
    void fixNodeValue(int node, const Vec3& value);
    void fixDof(int node, int comp, double value = 0.0);
    void fixPlane(int axis, double coordinate, double tol = 1e-9);
    void setNodeDisplacement(int node, const Vec3& value); // fixes all 3 comps at value

    // ---- loads ----
    void clearNodalLoads();
    void addNodalForce(int node, const Vec3& force);
    // Consistent traction on boundary faces on the plane x_axis = coordinate whose outward normal
    // points toward side * e_axis (side = +1 or -1). Adds traction*area/3 per face node.
    void applySurfaceTraction(int axis, int side, double coordinate, const Vec3& traction, double tol = 1e-9);
    // Pressure p >= 0 pushes inward: traction = -p * outward normal.
    void applyPressure(int axis, int side, double coordinate, double pressurePa, double tol = 1e-9);

    // ---- element/state operations ----
    void assembleInternalForces();          // from current displacement + plastic/damage state
    void applyStiffness(const std::vector<Vec3>& x, std::vector<Vec3>& y) const; // y = K x (damaged)
    void applyMass(const std::vector<Vec3>& x, std::vector<Vec3>& y) const;      // y = M x
    void recoverAll();                      // recompute strain/stress diagnostics, no plastic update
    // Full step-end update: radial return plasticity, damage/fracture. Returns true if elements
    // were deleted (system/mass marked dirty).
    bool updateElementStates();
    bool deactivateElement(int e);          // manual element failure/deletion + re-assembly mark

    // ---- matrix/system ----
    void rebuildSystem();                   // rebuild free-DOF map, CSR pattern and element positions
    void ensureSystem();                    // rebuildSystem() if dirty
    // Reduced (free-DOF) matrix: A = stiffnessCoeff * K_damaged + massCoeff * M
    // (M is consistent if useConsistentMass, else lumped; K uses current damage factors).
    SparseMatrixCSR assembleMatrix(double stiffnessCoeff, double massCoeff);

    // ---- explicit dynamics ----
    double elementMaxEigenvalue(int e) const; // exact max eigenvalue of Ke vs element lumped mass
    void refreshElementEigenvalues();
    double criticalTimeStep() const;          // 2 / sqrt(max_e lambda_max * stiffnessFactor)
    double suggestedTimeStep(double safety = 0.8) const;
    void computeAcceleration();               // f = f_ext - f_int - C v, a = M_lumped^{-1} f
    void initializeExplicit();                // computeAcceleration() + accelReady = true
    // Velocity-Verlet kick-drift-kick with lumped mass; updates plasticity/damage/fracture.
    void stepExplicit(double dt);

    // ---- implicit dynamics ----
    // Linear Newmark average-acceleration step (constant damaged stiffness; no plastic update).
    SolverStats stepImplicitNewmark(double dt, const SolverOptions& opt = {});

    // ---- statics ----
    // Linear elastic static solve with current damaged stiffness (Dirichlet values included).
    SolverStats solveStatic(const SolverOptions& opt = {});
    // Nonlinear static Newton solve for J2 plasticity + stiffness degradation (+ deletion cycles
    // after converged states if deletion mode fails). Consistent tangent for J2.
    SolverStats solveStaticNonlinear(const SolverOptions& opt = {});

    // ---- diagnostics ----
    double damageFactor(int e) const;
    double totalVolume(bool activeOnly = true) const;
    double totalMassKg() const;
    Vec3 centerOfMass() const;
    double kineticEnergyJ() const;
    double strainEnergyJ() const;
    double plasticDissipationJ() const;
    double gravitationalPotentialChangeJ() const; // -sum m_i g . u_i (relative PE change)
    double totalEnergyJ() const;                  // KE + strain + relative gravitational PE
    Vec3 externalForceSum() const;
    Vec3 internalForceSum() const;
    int damagedElementCount(double threshold = 0.0) const;

private:
    double lambda_ = 0.0, mu_ = 0.0, bulk_ = 0.0;
    void computeMaterialMatrix();
    void computeKinematics();
    void rebuildLumpedMass();
    void applyPrescribedStiffnessCorrection(std::vector<double>& rhsFree) const;
    void assembleExternalLoadsFull(std::vector<Vec3>& f) const;
    double damageFactorForState(double damage) const;
    double failureIndexFor(double maxPrincipal, double minPrincipal, double vonMises, double equivPlastic) const;
    void initializeImplicitAcceleration(const SolverOptions& opt);
    // Evaluate element response at nodal displacement ue (12 values). st is in/out: committed
    // plastic strain/equiv/damage are inputs, updated values returned. wantTangent fills 6x6
    // algorithmic tangent (Voigt, row-major) including damage stiffness factor.
    void evaluateElement(int e, const double* ue, ElementState& st, bool plasticUpdate,
                         bool damageUpdate, bool wantTangent, double* tangentOut) const;
};

} // namespace tl::phys::fem
