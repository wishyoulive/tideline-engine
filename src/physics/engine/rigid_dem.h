#pragma once
// Engine-owned rigid-body + granular discrete-element (DEM) physics module.
// SI units throughout. No renderer / geo / audio / platform / UI includes.
//
// Rigid bodies:
//   * arbitrary convex shape (sphere, box/OBB, capsule, convex hull from vertices+triangles)
//   * full 3x3 body inertia tensor, quaternion orientation
//   * angular momentum (world L) state with Lie-Poisson / Euler gyroscopic torque-free update
//     (dq/dt = 1/2 [0, omega(q)] * q, omega = R I_body^-1 R^T L), integrated with RK4 so
//     torque-free angular momentum and energy are conserved to high order.
//   * narrowphase: analytic sphere-sphere / sphere-box / sphere-capsule / capsule-capsule,
//     SAT OBB-OBB with reference-face clipping contact manifold, GJK distance + EPA
//     penetration for arbitrary convex support mappings (convex hull, capsule-box, ...)
//   * broadphase: brute force (reference), sweep-and-prune, uniform spatial hash
//   * sequential-impulse contact solver with warm starting, Coulomb friction with
//     static/dynamic coefficients, restitution, Baumgarte velocity bias and a
//     position-level (pseudo-impulse) projection pass.
//
// Granular DEM:
//   * Hertz-Mindlin normal + incremental Cundall-Strack tangential contact with
//     Tsuji (1992) normal/tangential damping, Coulomb sliding clamp, rolling resistance
//   * polydisperse spheres, plane walls, uniform spatial-hash neighbour search
//   * material table with measured / handbook constants (steel, granite rock, quartz sand, ...)
//
// References (data tables + standard closure models):
//   * Densities: CRC Handbook of Chemistry and Physics, 97th ed., "Density of Solids".
//   * Friction coefficients: Engineering ToolBox, "Coefficient of Friction" (dry clean pairs);
//     Bowden & Tabor, The Friction and Lubrication of Solids (1950).
//   * Restitution coefficients: Beer, Johnston & DeWolf, Vector Mechanics for Engineers:
//     Dynamics, appendix table "Coefficients of Restitution".
//   * Elastic constants: Callister, Materials Science and Engineering, 7th ed., Table 6.1 /
//     Ashby, Materials Selection in Mechanical Design, 4th ed.
//   * DEM: Cundall & Strack (1979) Geotechnique 29(1):47-65; Mindlin (1949) J. Appl. Mech.;
//     Tsuji, Tanaka & Ishida (1992) Powder Technology 71:239-250; Di Renzo & Di Maio (2004)
//     Chem. Eng. Sci. 59:525-541; Li, Xu & Thornton (2005) Powder Technology 160:219-228
//     (Rayleigh time step); Zhou et al. (1999) Physica A 269:536-553 (rolling resistance).
//
// All functions are deterministic (no hidden global state, no RNG).

#include <cstdint>
#include <cstddef>
#include <cmath>
#include <vector>
#include <utility>
#include <span>
#include <unordered_map>

namespace tl::phys::rd {

inline constexpr double kPi = 3.14159265358979323846;
inline constexpr double kG0 = 9.80665;

// =====================================================================================
// Math: Vec3, Mat3 (row-major), Quat (w,x,y,z), AABB
// =====================================================================================
struct Vec3 {
    double x = 0.0, y = 0.0, z = 0.0;
    constexpr Vec3() = default;
    constexpr Vec3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}
    double& operator[](int i) { return i == 0 ? x : (i == 1 ? y : z); }
    double operator[](int i) const { return i == 0 ? x : (i == 1 ? y : z); }
    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator-() const { return {-x, -y, -z}; }
    Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
    Vec3 operator/(double s) const { return {x / s, y / s, z / s}; }
    Vec3& operator+=(const Vec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    Vec3& operator-=(const Vec3& o) { x -= o.x; y -= o.y; z -= o.z; return *this; }
    Vec3& operator*=(double s) { x *= s; y *= s; z *= s; return *this; }
};
inline Vec3 operator*(double s, const Vec3& v) { return v * s; }
inline double dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double lengthSq(const Vec3& v) { return dot(v, v); }
inline double length(const Vec3& v) { return std::sqrt(dot(v, v)); }
inline Vec3 normalized(const Vec3& v) {
    double l = length(v);
    return l > 0.0 ? v / l : Vec3(0.0, 1.0, 0.0);
}
inline Vec3 safeNormalized(const Vec3& v, const Vec3& fallback) {
    double l = length(v);
    return l > 1e-30 ? v / l : fallback;
}
inline Vec3 componentMin(const Vec3& a, const Vec3& b) {
    return {a.x < b.x ? a.x : b.x, a.y < b.y ? a.y : b.y, a.z < b.z ? a.z : b.z};
}
inline Vec3 componentMax(const Vec3& a, const Vec3& b) {
    return {a.x > b.x ? a.x : b.x, a.y > b.y ? a.y : b.y, a.z > b.z ? a.z : b.z};
}
inline Vec3 componentAbs(const Vec3& a) {
    return {std::fabs(a.x), std::fabs(a.y), std::fabs(a.z)};
}

struct Mat3 {
    // m[row][col]
    double m[3][3];
    Mat3() { for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) m[i][j] = 0.0; }
    static Mat3 identity() {
        Mat3 r;
        r.m[0][0] = r.m[1][1] = r.m[2][2] = 1.0;
        return r;
    }
    static Mat3 zero() { return Mat3(); }
    static Mat3 diagonal(const Vec3& d) {
        Mat3 r;
        r.m[0][0] = d.x; r.m[1][1] = d.y; r.m[2][2] = d.z;
        return r;
    }
    static Mat3 fromRows(const Vec3& r0, const Vec3& r1, const Vec3& r2) {
        Mat3 r;
        r.m[0][0] = r0.x; r.m[0][1] = r0.y; r.m[0][2] = r0.z;
        r.m[1][0] = r1.x; r.m[1][1] = r1.y; r.m[1][2] = r1.z;
        r.m[2][0] = r2.x; r.m[2][1] = r2.y; r.m[2][2] = r2.z;
        return r;
    }
    static Mat3 skew(const Vec3& v) {
        Mat3 r;
        r.m[0][1] = -v.z; r.m[0][2] = v.y;
        r.m[1][0] = v.z;  r.m[1][2] = -v.x;
        r.m[2][0] = -v.y; r.m[2][1] = v.x;
        return r;
    }
    static Mat3 outer(const Vec3& a, const Vec3& b) {
        Mat3 r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) r.m[i][j] = a[i] * b[j];
        return r;
    }
    Mat3 transpose() const {
        Mat3 r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) r.m[i][j] = m[j][i];
        return r;
    }
    Mat3 operator+(const Mat3& o) const {
        Mat3 r;
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) r.m[i][j] = m[i][j] + o.m[i][j];
        return r;
    }
    Mat3 operator-(const Mat3& o) const {
        Mat3 r;
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) r.m[i][j] = m[i][j] - o.m[i][j];
        return r;
    }
    Mat3 operator*(double s) const {
        Mat3 r;
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) r.m[i][j] = m[i][j] * s;
        return r;
    }
    Mat3 operator*(const Mat3& o) const {
        Mat3 r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                double s = 0.0;
                for (int k = 0; k < 3; ++k) s += m[i][k] * o.m[k][j];
                r.m[i][j] = s;
            }
        return r;
    }
    Vec3 operator*(const Vec3& v) const {
        return {m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z,
                m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z,
                m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z};
    }
    double trace() const { return m[0][0] + m[1][1] + m[2][2]; }
    double det() const {
        return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
             - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
             + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    }
    Mat3 inverse() const {
        double d = det();
        Mat3 r;
        if (std::fabs(d) < 1e-300) return r; // caller must guard singular inertia
        double id = 1.0 / d;
        r.m[0][0] = (m[1][1] * m[2][2] - m[1][2] * m[2][1]) * id;
        r.m[0][1] = (m[0][2] * m[2][1] - m[0][1] * m[2][2]) * id;
        r.m[0][2] = (m[0][1] * m[1][2] - m[0][2] * m[1][1]) * id;
        r.m[1][0] = (m[1][2] * m[2][0] - m[1][0] * m[2][2]) * id;
        r.m[1][1] = (m[0][0] * m[2][2] - m[0][2] * m[2][0]) * id;
        r.m[1][2] = (m[0][2] * m[1][0] - m[0][0] * m[1][2]) * id;
        r.m[2][0] = (m[1][0] * m[2][1] - m[1][1] * m[2][0]) * id;
        r.m[2][1] = (m[0][1] * m[2][0] - m[0][0] * m[2][1]) * id;
        r.m[2][2] = (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * id;
        return r;
    }
    Mat3 symmetrized() const {
        Mat3 r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) r.m[i][j] = 0.5 * (m[i][j] + m[j][i]);
        return r;
    }
    Vec3 diagonalVector() const { return {m[0][0], m[1][1], m[2][2]}; }
};

struct Quat {
    double w = 1.0, x = 0.0, y = 0.0, z = 0.0;
    constexpr Quat() = default;
    constexpr Quat(double w_, double x_, double y_, double z_) : w(w_), x(x_), y(y_), z(z_) {}
    static Quat identity() { return Quat(1.0, 0.0, 0.0, 0.0); }
    static Quat fromAxisAngle(const Vec3& axis, double angleRad) {
        double al = std::sqrt(axis.x * axis.x + axis.y * axis.y + axis.z * axis.z);
        Vec3 a = al > 1e-300 ? axis / al : Vec3(0.0, 1.0, 0.0);
        double h = 0.5 * angleRad;
        double s = std::sin(h);
        return Quat(std::cos(h), a.x * s, a.y * s, a.z * s);
    }
    // Exponential map: rotation vector magnitude = angle, direction = axis.
    static Quat fromRotationVector(const Vec3& rotVec) {
        double angle = length(rotVec);
        if (angle < 1e-12) {
            return Quat(1.0, 0.5 * rotVec.x, 0.5 * rotVec.y, 0.5 * rotVec.z).normalized();
        }
        return fromAxisAngle(rotVec / angle, angle);
    }
    Quat conjugate() const { return Quat(w, -x, -y, -z); }
    Quat operator*(const Quat& o) const {
        return Quat(w * o.w - x * o.x - y * o.y - z * o.z,
                    w * o.x + x * o.w + y * o.z - z * o.y,
                    w * o.y - x * o.z + y * o.w + z * o.x,
                    w * o.z + x * o.y - y * o.x + z * o.w);
    }
    Quat operator+(const Quat& o) const { return Quat(w + o.w, x + o.x, y + o.y, z + o.z); }
    Quat operator*(double s) const { return Quat(w * s, x * s, y * s, z * s); }
    double norm() const { return std::sqrt(w * w + x * x + y * y + z * z); }
    Quat normalized() const {
        double n = norm();
        if (n < 1e-300) return Quat::identity();
        double inv = 1.0 / n;
        return Quat(w * inv, x * inv, y * inv, z * inv);
    }
    void normalize() { *this = normalized(); }
    Vec3 rotate(const Vec3& v) const {
        // v' = v + 2 w (q_v x v) + 2 q_v x (q_v x v)
        Vec3 qv(x, y, z);
        Vec3 t = cross(qv, v) * 2.0;
        return v + t * w + cross(qv, t);
    }
    Vec3 invRotate(const Vec3& v) const {
        Vec3 qv(-x, -y, -z);
        Vec3 t = cross(qv, v) * 2.0;
        return v + t * w + cross(qv, t);
    }
    Mat3 toMat3() const {
        Quat q = normalized();
        double xx = q.x * q.x, yy = q.y * q.y, zz = q.z * q.z;
        double xy = q.x * q.y, xz = q.x * q.z, yz = q.y * q.z;
        double wx = q.w * q.x, wy = q.w * q.y, wz = q.w * q.z;
        Mat3 r;
        r.m[0][0] = 1.0 - 2.0 * (yy + zz);
        r.m[0][1] = 2.0 * (xy - wz);
        r.m[0][2] = 2.0 * (xz + wy);
        r.m[1][0] = 2.0 * (xy + wz);
        r.m[1][1] = 1.0 - 2.0 * (xx + zz);
        r.m[1][2] = 2.0 * (yz - wx);
        r.m[2][0] = 2.0 * (xz - wy);
        r.m[2][1] = 2.0 * (yz + wx);
        r.m[2][2] = 1.0 - 2.0 * (xx + yy);
        return r;
    }
    double angle() const {
        double ww = w < -1.0 ? -1.0 : (w > 1.0 ? 1.0 : w);
        return 2.0 * std::acos(ww);
    }
};

struct AABB {
    Vec3 min{0, 0, 0};
    Vec3 max{0, 0, 0};
    bool overlaps(const AABB& o) const {
        return min.x <= o.max.x && max.x >= o.min.x &&
               min.y <= o.max.y && max.y >= o.min.y &&
               min.z <= o.max.z && max.z >= o.min.z;
    }
    void expand(const Vec3& p) {
        min = componentMin(min, p);
        max = componentMax(max, p);
    }
    void expand(const AABB& a) {
        min = componentMin(min, a.min);
        max = componentMax(max, a.max);
    }
    Vec3 center() const { return (min + max) * 0.5; }
    Vec3 extents() const { return (max - min) * 0.5; }
    double surfaceArea() const {
        Vec3 e = max - min;
        return 2.0 * (e.x * e.y + e.y * e.z + e.z * e.x);
    }
};

// =====================================================================================
// Convex shapes
// =====================================================================================
enum class ShapeType : uint8_t { Sphere = 0, Box = 1, Capsule = 2, ConvexHull = 3 };

struct Shape {
    ShapeType type = ShapeType::Sphere;
    double radius = 0.5;                 // sphere, capsule
    Vec3 halfExtents{0.5, 0.5, 0.5};     // box (local axes)
    double halfHeight = 0.0;             // capsule segment half-length along local Y (total half = halfHeight + radius)
    std::vector<Vec3> vertices;          // ConvexHull (recentred to hull centroid)
    std::vector<uint32_t> faces;         // ConvexHull triangle indices (3 per face)
    // cached convex-hull mass properties (about local origin == hull centroid)
    double hullVolume = 0.0;
    Mat3 hullUnitInertia;                // inertia tensor for unit mass about origin

    static Shape sphere(double radius);
    static Shape box(const Vec3& halfExtents);
    static Shape boxDims(const Vec3& fullExtents);
    // totalHalfLength = halfHeight + radius (capsule total extent along local Y is 2*totalHalfLength)
    static Shape capsule(double radius, double totalHalfLength);
    // vertices + triangulated outward-agnostic faces; vertices are recentred to the centroid
    static Shape convexHull(std::vector<Vec3> verts, std::vector<uint32_t> tris);

    double volume() const;
    Vec3 supportLocal(const Vec3& dir) const;
    Mat3 inertiaForMass(double mass) const;   // full 3x3 about local origin (COM)
    Vec3 centroidLocal() const;               // for primitives (0,0,0)
    AABB computeAABB(const Vec3& pos, const Quat& rot) const;
    double boundingRadius() const;
};

// =====================================================================================
// Material tables (measured / handbook values; see header references)
// =====================================================================================
enum RigidMaterialId : int {
    RIGID_STEEL = 0,     // mild steel AISI 1018
    RIGID_ALUMINUM,      // 6061-T6
    RIGID_GRANITE,       // granite rock
    RIGID_BASALT,        // basalt rock
    RIGID_SAND,          // quartz sand grain
    RIGID_GLASS,         // soda-lime glass
    RIGID_RUBBER,        // vulcanized rubber
    RIGID_ICE,           // pure ice
    RIGID_OAK,           // oak wood
    RIGID_CONCRETE,      // concrete
    RIGID_COPPER,        // copper
    RIGID_MATERIAL_COUNT
};

struct RigidMaterial {
    const char* name;
    double densityKgM3;
    double youngsModulusPa;
    double poissonRatio;
    double restitution;       // self-pair coefficient of restitution
    double staticFriction;    // self-pair static friction coefficient
    double dynamicFriction;   // self-pair kinetic friction coefficient
    double rollingFriction;   // dimensionless DEM rolling-resistance coefficient
};

const RigidMaterial* rigidMaterialTable(int& count);
int rigidMaterialIndex(const char* name);
inline double mixRestitution(double a, double b) { return std::sqrt(a * b); }
inline double mixFriction(double a, double b) { return std::sqrt(a * b); }

// =====================================================================================
// Rigid body (world angular momentum state, full 3x3 inertia)
// =====================================================================================
struct RigidBody {
    int id = -1;
    Shape shape;
    int materialId = 0;
    Vec3 pos{0, 0, 0};
    Quat orient = Quat::identity();
    Vec3 linVel{0, 0, 0};       // linear velocity of COM [m/s]
    Vec3 angMom{0, 0, 0};       // world angular momentum L [kg m^2 s^-1]
    Vec3 force{0, 0, 0};        // external force accumulator [N]
    Vec3 torque{0, 0, 0};       // external torque accumulator about COM [N m]
    double mass = 1.0;
    double invMass = 1.0;
    Mat3 inertiaBody;           // full 3x3 inertia tensor about COM in body frame
    Mat3 invInertiaBody;        // inverse of inertiaBody
    double staticFriction = 0.5;
    double dynamicFriction = 0.4;
    double restitution = 0.3;
    double linearDamping = 0.0;  // 1/s (exponential)
    double angularDamping = 0.0; // 1/s (exponential)
    bool isStatic = false;
    // Terrain/mesh proxies supply manifolds directly, without a second convex shape.
    bool externalShape = false;

    Mat3 rotationMatrix() const { return orient.toMat3(); }
    Mat3 worldInertia() const;         // R I_body R^T
    Mat3 worldInvInertia() const;      // R I_body^-1 R^T
    Vec3 angularVelocity() const;      // I_world^-1 * L
    void setAngularVelocity(const Vec3& omega);
    void setInertiaTensor(const Mat3& inertiaAboutComBody);
    void applyForceAtPoint(const Vec3& f, const Vec3& worldPoint); // F and torque r x F
    void applyForce(const Vec3& f);
    void applyTorque(const Vec3& t);
    void applyImpulseAtPoint(const Vec3& impulse, const Vec3& worldPoint);
    void clearForces();
    double kineticEnergy() const;
    double translationalEnergy() const;
    double rotationalEnergy() const;   // 0.5 * omega . L
    bool isFinite() const;
};

RigidBody makeDynamicBody(const Shape& shape, int materialId, double massOverride = -1.0);
RigidBody makeStaticBody(const Shape& shape, int materialId = RIGID_STEEL);

// =====================================================================================
// Contacts, narrowphase, GJK/EPA, SAT
// =====================================================================================
struct ContactPoint {
    Vec3 pointA{0, 0, 0};        // surface point on body A (world)
    Vec3 pointB{0, 0, 0};        // surface point on body B (world)
    Vec3 point{0, 0, 0};         // midpoint
    Vec3 rALocal{0, 0, 0};       // pointA - posA in A's body frame
    Vec3 rBLocal{0, 0, 0};       // pointB - posB in B's body frame
    double penetration = 0.0;    // positive overlap = -dot(pointB - pointA, normal)
    uint32_t featureId = 0;
    // solver state
    double normalImpulse = 0.0;
    Vec3 tangentImpulse{0, 0, 0}; // world, in tangent plane
    double normalMass = 0.0;
    double tangentMass1 = 0.0, tangentMass2 = 0.0;
    Vec3 ra{0, 0, 0}, rb{0, 0, 0}; // solver lever arms (midpoint - COM)
    double initialVn = 0.0;
    double restitutionBias = 0.0;
    double baumgarteBias = 0.0;
    double effectiveMuStatic = 0.0, effectiveMuDynamic = 0.0;
    double preStepTangentialSpeed = 0.0; // contact tangential speed before this step's gravity/forces
    double activeMu = 0.0;        // friction coefficient actually applied by the cone in the last iteration
    double effectiveRestitution = 0.0;
};

struct ContactManifold {
    int bodyA = -1;
    int bodyB = -1;
    Vec3 normal{0, 1, 0};        // unit normal from A to B
    int count = 0;
    ContactPoint points[8];
};

struct GJKResult {
    bool intersecting = false;
    double distance = 0.0;
    Vec3 pointA, pointB;         // closest witness points (world)
    Vec3 normal{0, 0, 0};        // unit from A to B when separated
    int iterations = 0;
};

struct EPAResult {
    bool valid = false;
    double depth = 0.0;
    Vec3 normal{0, 0, 0};        // unit from A to B
    Vec3 pointA, pointB;
    Vec3 point;
    int iterations = 0;
};

struct SATResult {
    bool separated = false;
    double overlap = 0.0;        // signed overlap on the chosen (contact) axis (negative => gap)
    double minOverlap = 0.0;     // signed raw minimal overlap over all 15 axes (negative => gap)
    Vec3 minNormal{0, 0, 0};     // normal (A->B) of the raw minimal-overlap axis
    Vec3 normal{0, 0, 0};        // unit from A to B along the best axis
    int axisType = 0;            // 0 = face of A, 1 = face of B, 2 = edge-edge
    int axisA = 0, axisB = 0;    // face/edge axis indices
};

// Convex distance via GJK (support mappings). If shapes overlap returns intersecting=true, distance=0.
GJKResult gjkDistance(const Shape& a, const Vec3& posA, const Quat& rotA,
                      const Shape& b, const Vec3& posB, const Quat& rotB,
                      int maxIterations = 64, double tolerance = 1e-10);
// Convex penetration depth + normal via EPA. Requires overlapping shapes.
EPAResult epaPenetration(const Shape& a, const Vec3& posA, const Quat& rotA,
                         const Shape& b, const Vec3& posB, const Quat& rotB,
                         int maxIterations = 96, double tolerance = 1e-7);
// Separating-axis test for two OBBs. overlap is the signed minimal overlap (negative if separated).
SATResult satBoxBox(const Vec3& posA, const Quat& rotA, const Vec3& halfA,
                    const Vec3& posB, const Quat& rotB, const Vec3& halfB);
// Full narrowphase dispatch. out.normal is from A to B; out.bodyA/bodyB are left as -1.
// Returns true if at least one contact point was generated. maxPoints <= 8.
bool collideShapes(const Shape& a, const Vec3& posA, const Quat& rotA,
                   const Shape& b, const Vec3& posB, const Quat& rotB,
                   ContactManifold& out, int maxPoints = 8, bool* usedEPA = nullptr);
// Closest points between two segments (used for capsule-capsule and edge-edge contacts).
void closestPointsSegments(const Vec3& p1, const Vec3& q1, const Vec3& p2, const Vec3& q2,
                           Vec3& c1, Vec3& c2);

// =====================================================================================
// Broadphase
// =====================================================================================
// All return sorted unique pairs (a < b), excluding static-static pairs.
std::vector<std::pair<int, int>> broadphaseBruteForce(const std::vector<RigidBody>& bodies);
std::vector<std::pair<int, int>> broadphaseSweepAndPrune(const std::vector<RigidBody>& bodies);
std::vector<std::pair<int, int>> broadphaseSpatialHash(const std::vector<RigidBody>& bodies, double cellSize);

// =====================================================================================
// Rigid world + sequential impulse solver
// =====================================================================================
struct RigidSolverConfig {
    double dt = 1.0 / 240.0;              // solver step [s]
    // Iterations for the final velocity pass. When slow contacts are present one extra
    // unclamped tangential feasibility pass (same iteration count) is run first to decide
    // static vs kinetic friction; see frictionVelocityThreshold.
    int velocityIterations = 16;
    int positionIterations = 6;
    double baumgarte = 0.2;               // velocity-level penetration bias fraction
    double positionCorrection = 0.6;      // fraction of residual penetration removed per position iteration
    double penetrationSlop = 1e-3;        // [m] allowed overlap before bias/correction
    double restitutionVelocityThreshold = 0.25; // [m/s] below this no bounce
    // [m/s] Timestep-independent friction classification. The comparison uses the contact
    // tangential speed at the END of the previous step (captured before this step's gravity
    // /force integration, never the post-gravity velocity increment). Slower contacts are
    // tested by an unclamped (high-mu) tangential feasibility pass: for each contact manifold
    // the net stick-friction impulse |sum Jt| required for zero slip is compared with
    // mu_s * sum Jn using a relative tolerance (5e-5). Manifolds whose demand exceeds the
    // static cone are solved with mu_k; the others are solved with mu_s and warm-started
    // from the feasibility impulses. Faster contacts use mu_k directly. This avoids
    // timestep-dependent velocity thresholds and avoids using the Gauss-Seidel residual
    // velocity as a slip test. On the box-on-incline regression it holds down to within
    // ~0.1 deg below atan(mu_s) at dt=1/240, 1/480 and 1/120, and switches to kinetic
    // sliding immediately above atan(mu_s) to within the 5e-5 static-cone tolerance (a very
    // narrow band right at the limit can still creep because the static cone is marginal).
    double frictionVelocityThreshold = 0.02;
    double warmStartFactor = 0.9;
    double maxBiasVelocity = 5.0;         // [m/s] cap on Baumgarte bias
    double maxPositionCorrection = 0.2;   // [m] cap per position iteration
    double broadphaseCellSize = 1.0;      // [m] spatial hash cell
    bool enableWarmStarting = true;
    bool enablePositionSolver = true;
};

struct RigidStepStats {
    int broadphasePairs = 0;
    int manifolds = 0;
    int contacts = 0;
    int velocityIterations = 0;
    int positionIterations = 0;
    int epaCalls = 0;      // actual epaPenetration() invocations (not generic-pair attempts)
    int epaFailures = 0;   // EPA invocations that returned no valid positive-depth result
    double maxPenetration = 0.0;
    double totalKineticEnergy = 0.0;
};

class RigidWorld {
public:
    Vec3 gravity{0.0, -kG0, 0.0};
    RigidSolverConfig solver;
    std::vector<RigidBody> bodies;
    std::vector<ContactManifold> manifolds;
    RigidStepStats stats;

    int addBody(const RigidBody& body); // returns index; assigns id if -1
    void clear();
    // Reordering owner records or replacing a shape invalidates pair keys.
    void clearContactCache() { cache_.clear(); manifolds.clear(); }

    // Narrowphase at current positions (also updates stats.broadphasePairs/manifolds/contacts/maxPenetration).
    void updateContacts(std::span<const ContactManifold> external = {});
    void step(std::span<const ContactManifold> external = {});
    int advance(double timeSeconds);    // splits into substeps of solver.dt; returns number of steps

    Vec3 totalLinearMomentum() const;
    Vec3 totalAngularMomentum() const;  // about world origin
    double totalKineticEnergy() const;
    double totalPotentialEnergy() const; // gravity potential relative to y = 0
    double maxPenetration() const;

    // solution diagnostics (iterations include the feasibility pass when one is run)
    int lastSolverIterations = 0;
    double lastSolverResidual = 0.0;

private:
    double remainder_ = 0;
    struct CachedImpulse { double jn = 0.0; Vec3 jt{0, 0, 0}; };
    std::unordered_map<uint64_t, CachedImpulse> cache_;

    void solveVelocities(double dt);
    void integratePositions(double dt);
    void solvePositions();
    void integrateOrientation(RigidBody& b, double dt);
};

// =====================================================================================
// Granular DEM: Hertz-Mindlin spheres with damping, friction, rolling resistance, walls
// =====================================================================================
enum DEMMaterialId : int {
    DEM_SAND = 0,       // natural quartz sand grain
    DEM_GLASS_BEAD,     // soda-lime glass bead
    DEM_STEEL,          // steel sphere
    DEM_ROCK,           // crushed granite rock
    DEM_MATERIAL_COUNT
};

struct DEMMaterial {
    const char* name;
    double densityKgM3;
    double youngsModulusPa;
    double poissonRatio;
    double restitution;
    double friction;         // particle-particle sliding friction
    double rollingFriction;  // dimensionless rolling resistance coefficient
    double wallFriction;     // particle-wall sliding friction (mixed with wall.friction by geometric mean)
    double wallRestitution;  // particle-wall restitution (mixed with wall.restitution by geometric mean)
};

const DEMMaterial* demMaterialTable(int& count);
int demMaterialIndex(const char* name);

struct DEMParticle {
    int id = 0;
    int materialId = DEM_SAND;
    Vec3 pos{0, 0, 0};
    Vec3 vel{0, 0, 0};
    Vec3 angVel{0, 0, 0};
    Quat orient = Quat::identity();
    double radius = 1e-3;
    double mass = 0.0;
    double invMass = 0.0;
    double inertia = 0.0;     // 2/5 m r^2
    double invInertia = 0.0;
    double restitution = 0.5;
    double friction = 0.5;
    double rollingFriction = 0.05;
    double wallFriction = 0.5;     // per-particle wall friction; effective value = sqrt(wallFriction * wall.friction)
    double wallRestitution = 0.5;  // per-particle wall restitution; effective value = sqrt(wallRestitution * wall.restitution)
    double youngsModulusPa = 70e9;
    double poissonRatio = 0.17;
    Vec3 force{0, 0, 0};
    Vec3 torque{0, 0, 0};
};

struct DEMWall {
    Vec3 normal{0, 1, 0};   // unit normal pointing from the wall into the allowed domain
    double offset = 0.0;    // plane: dot(normal, p) = offset; allowed side dot(normal, p) >= offset
    double restitution = 0.5;     // wall material restitution (geometric-mean mixed with particle.wallRestitution)
    double friction = 0.5;        // wall material friction (geometric-mean mixed with particle.wallFriction)
    double youngsModulusPa = 0.0; // 0 -> rigid wall (infinite stiffness)
    double poissonRatio = 0.0;
};

struct DEMContact {
    int i = -1;              // particle index
    int j = -1;              // particle index, or -1 for a wall contact
    int wall = -1;           // wall index if j < 0
    Vec3 normal{0, 1, 0};    // from i to j (particle-particle) / from wall into domain (wall)
    Vec3 point{0, 0, 0};
    double overlap = 0.0;    // normal overlap delta_n [m]
    double normalForce = 0.0;     // total normal force magnitude (elastic + damping) [N]
    double normalElasticForce = 0.0;
    double tangentialForce = 0.0; // |F_t| [N]
};

struct DEMConfig {
    double dt = 5e-5;                 // integration step [s]
    Vec3 gravity{0.0, -kG0, 0.0};
    double modulusScale = 1.0;        // multiplies Hertz stiffness/moduli (DEM speed-up; set < 1 with dt scaled)
    double restitutionMin = 0.01;     // clamp used in damping coefficient beta (ln e)
    bool useSpatialHash = true;
    double globalDamping = 0.0;       // 1/s velocity damping (default zero: dissipation comes from contacts)
    double rollingFrictionScale = 1.0;
    double maxOverlapFraction = 0.95; // safety clamp on contact overlap relative to radius
    bool computeContacts = true;      // fill contacts vector; when false contacts is still cleared each computeForces()
};

class DEMSystem {
public:
    DEMConfig config;
    std::vector<DEMParticle> particles;
    std::vector<DEMWall> walls;
    std::vector<DEMContact> contacts;

    int addParticle(const Vec3& pos, const Vec3& vel, double radius, int materialId);
    int addWall(const Vec3& inwardNormal, double offset, int materialId);
    void addBoxWalls(const Vec3& minCorner, const Vec3& maxCorner, int materialId);
    void clear();

    void step();                      // one step of config.dt
    int advance(double timeSeconds);  // ceil(time/dt) steps
    void computeForces();

    double totalKineticEnergy() const;
    double translationalKineticEnergy() const;
    double rotationalKineticEnergy() const;
    Vec3 totalLinearMomentum() const;
    double totalMass() const;
    double maxParticleSpeed() const;

    // Rayleigh time step criterion (Li, Xu & Thornton 2005):
    //   dt_R = pi * r * sqrt(rho / G) / (0.1631 * nu + 0.8766)
    double rayleighTimeStep() const;
    // Recommended stable step: safetyFactor * Rayleigh time (capped per contact time).
    double recommendedTimeStep(double safetyFactor = 0.2) const;

    // diagnostics from the last computeForces()/step()
    long long lastCandidatePairs = 0;      // overlapping particle pairs handed to contact resolution (pairs.size())
    long long lastContactCount = 0;        // contacts actually generated (particle-particle + particle-wall)
    long long lastNeighborComparisons = 0; // particle-particle distance comparisons performed by the broadphase
                                           // (brute force: N(N-1)/2; spatial hash: neighbor-cell pairs tested;
                                           //  wall tests are O(N*W) and not included)

private:
    // tangential spring displacement per persistent contact (world frame)
    double remainder_ = 0;
    std::unordered_map<uint64_t, Vec3> tangentialDisp_;
    struct RollingContact { int i,j; double limit; };
    std::vector<RollingContact> rolling_;
    std::vector<Vec3> rollingTorque_;
    void integrate(double dt);
    long long buildContactsSpatialHash(std::vector<std::pair<int, int>>& pairs) const;
    long long buildContactsBruteForce(std::vector<std::pair<int, int>>& pairs) const;
    void resolveParticleContact(const std::pair<int, int>& p, double dt,
                                std::unordered_map<uint64_t, Vec3>& nextDisp);
    void resolveWallContact(int pi, int wi, double dt,
                            std::unordered_map<uint64_t, Vec3>& nextDisp);
};

} // namespace tl::phys::rd
