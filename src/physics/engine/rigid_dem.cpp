#include "physics/engine/timestep.h"
// Rigid-body + granular DEM implementation. See rigid_dem.h for references and model notes.
#include "physics/engine/rigid_dem.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <unordered_map>
#include <string>

namespace tl::phys::rd {

// =====================================================================================
// Material tables
// =====================================================================================
// Static table of measured / handbook constants. Self-pair contact properties are used
// directly; unlike pairs are combined with the geometric mean (standard engineering
// approximation used by most DEM/rigid contact models for friction and restitution).
//   density: CRC Handbook of Chemistry and Physics, 97th ed., "Density of Solids"
//   friction: Engineering ToolBox "Coefficient of Friction" (dry, clean pairs):
//             steel/steel 0.74 static, 0.57 kinetic; aluminium/aluminium 0.61 / 0.47;
//             glass/glass 0.40 / 0.20; rubber/rubber 1.0 / 0.8; oak/oak 0.5 / 0.4;
//             ice/ice 0.10 / 0.03; copper/copper 0.60 / 0.45.
//   restitution: Beer, Johnston & DeWolf, Vector Mechanics for Engineers: Dynamics
//             (coeff. of restitution table): steel-steel 0.6-0.8 (0.60 used),
//             aluminium-aluminium ~0.5, glass-glass ~0.66, rubber-rubber ~0.8,
//             ice-ice ~0.1, wood-wood ~0.35, rock/rock ~0.3-0.4.
//   E, nu: Callister, Materials Science & Engineering, 7th ed., Table 6.1 and
//          Ashby, Materials Selection in Mechanical Design, 4th ed.
static const RigidMaterial kRigidMaterials[RIGID_MATERIAL_COUNT] = {
    // name           rho     E [Pa]      nu    e     mu_s  mu_k  mu_roll
    {"steel",        7870.0, 205.0e9,  0.29, 0.60, 0.74, 0.57, 0.005},
    {"aluminum",     2700.0,  69.0e9,  0.33, 0.50, 0.61, 0.47, 0.005},
    {"granite",      2700.0,  55.0e9,  0.25, 0.35, 0.60, 0.50, 0.050},
    {"basalt",       2900.0,  60.0e9,  0.25, 0.30, 0.70, 0.55, 0.050},
    {"quartz_sand",  2650.0,  70.0e9,  0.17, 0.50, 0.60, 0.50, 0.050},
    {"glass",        2500.0,  70.0e9,  0.22, 0.66, 0.40, 0.20, 0.010},
    {"rubber",       1100.0,   1.0e7,  0.49, 0.80, 1.00, 0.80, 0.010},
    {"ice",           917.0,   9.0e9,  0.33, 0.10, 0.10, 0.03, 0.005},
    {"oak",           700.0,  11.0e9,  0.35, 0.35, 0.50, 0.40, 0.020},
    {"concrete",     2400.0,  30.0e9,  0.20, 0.30, 0.60, 0.50, 0.030},
    {"copper",       8960.0, 117.0e9,  0.34, 0.60, 0.60, 0.45, 0.005},
};

const RigidMaterial* rigidMaterialTable(int& count) {
    count = RIGID_MATERIAL_COUNT;
    return kRigidMaterials;
}

int rigidMaterialIndex(const char* name) {
    if (!name) return -1;
    for (int i = 0; i < RIGID_MATERIAL_COUNT; ++i) {
        if (std::string(kRigidMaterials[i].name) == name) return i;
    }
    return -1;
}

// DEM materials. Sand/glass/steel/rock from the same handbook sources above.
// Rolling resistance coefficients are DEM calibration values for the Zhou et al. (1999)
// model M = -mu_r R* |Fn| w_rel/|w_rel|: smooth spheres have small mu_r (steel 0.005,
// glass bead 0.01); angular sand/rock use mu_r ~ 0.35-0.40 to represent shape
// interlocking, calibrated so the simulated dry-sand heap forms the measured angle of
// repose of ~30-34 deg (USGS/geotechnical tables; Wensrich & Katterfeld 2012,
// Powder Technology 223:65-71). With the R* = r/2 effective radius convention the
// rolling limit alone is atan(mu_r/2), combined with sliding friction.
static const DEMMaterial kDEMMaterials[DEM_MATERIAL_COUNT] = {
    // name          rho      E [Pa]      nu    e     mu    mu_roll wall_mu wall_e
    {"sand",        2650.0, 70.0e9,  0.17, 0.50, 0.55, 0.400, 0.55, 0.50},
    {"glass_bead",  2500.0, 70.0e9,  0.22, 0.90, 0.30, 0.010, 0.30, 0.90},
    {"steel",       7870.0, 205.0e9, 0.29, 0.60, 0.40, 0.005, 0.40, 0.60},
    {"rock",        2700.0, 55.0e9,  0.25, 0.35, 0.65, 0.350, 0.60, 0.35},
};

const DEMMaterial* demMaterialTable(int& count) {
    count = DEM_MATERIAL_COUNT;
    return kDEMMaterials;
}

int demMaterialIndex(const char* name) {
    if (!name) return -1;
    for (int i = 0; i < DEM_MATERIAL_COUNT; ++i) {
        if (std::string(kDEMMaterials[i].name) == name) return i;
    }
    return -1;
}

// =====================================================================================
// Shape
// =====================================================================================
Shape Shape::sphere(double radius) {
    Shape s;
    s.type = ShapeType::Sphere;
    s.radius = radius;
    return s;
}

Shape Shape::box(const Vec3& halfExtents) {
    Shape s;
    s.type = ShapeType::Box;
    s.halfExtents = halfExtents;
    return s;
}

Shape Shape::boxDims(const Vec3& fullExtents) {
    return box(fullExtents * 0.5);
}

Shape Shape::capsule(double radius, double totalHalfLength) {
    Shape s;
    s.type = ShapeType::Capsule;
    s.radius = radius;
    s.halfHeight = totalHalfLength > radius ? totalHalfLength - radius : 0.0;
    return s;
}

Shape Shape::convexHull(std::vector<Vec3> verts, std::vector<uint32_t> tris) {
    Shape s;
    s.type = ShapeType::ConvexHull;
    s.vertices = std::move(verts);
    s.faces = std::move(tris);
    const size_t nv = s.vertices.size();
    if (nv < 4 || s.faces.size() < 12 || (s.faces.size() % 3) != 0) {
        // Degenerate input: treat as tiny sphere to remain well-defined.
        s.type = ShapeType::Sphere;
        s.radius = 1e-3;
        s.vertices.clear();
        s.faces.clear();
        return s;
    }
    // interior reference point = vertex average
    Vec3 r0{0, 0, 0};
    for (const Vec3& v : s.vertices) r0 += v;
    r0 = r0 / (double)nv;

    Mat3 secondMoment; // integral of x x^T dV (density 1) about global origin
    Vec3 firstMoment{0, 0, 0};
    double volume = 0.0;
    const size_t nf = s.faces.size() / 3;
    for (size_t f = 0; f < nf; ++f) {
        uint32_t i0 = s.faces[f * 3 + 0], i1 = s.faces[f * 3 + 1], i2 = s.faces[f * 3 + 2];
        if (i0 >= nv || i1 >= nv || i2 >= nv) continue;
        Vec3 a = s.vertices[i0], b = s.vertices[i1], c = s.vertices[i2];
        Vec3 nrm = cross(b - a, c - a);
        if (lengthSq(nrm) < 1e-30) continue;
        // orient face outward relative to interior point r0
        if (dot(nrm, a - r0) < 0.0) {
            std::swap(i1, i2);
            std::swap(b, c);
        }
        Vec3 a0 = a - r0, b0 = b - r0, c0 = c - r0;
        double vol6 = dot(a0, cross(b0, c0));
        double V = vol6 / 6.0;
        if (V <= 0.0) continue;
        Vec3 p[4] = {r0, a, b, c};
        Vec3 S = p[0] + p[1] + p[2] + p[3];
        Mat3 M;
        for (int k = 0; k < 4; ++k) M = M + Mat3::outer(p[k], p[k]);
        M = M + Mat3::outer(S, S);
        secondMoment = secondMoment + M * (V / 20.0);
        firstMoment += (p[0] + p[1] + p[2] + p[3]) * (V * 0.25);
        volume += V;
    }
    if (volume <= 1e-30) {
        s.type = ShapeType::Sphere;
        s.radius = 1e-3;
        s.vertices.clear();
        s.faces.clear();
        return s;
    }
    Vec3 centroid = firstMoment / volume;
    Mat3 Iorigin = Mat3::identity() * secondMoment.trace() - secondMoment;
    Mat3 shift = Mat3::identity() * dot(centroid, centroid) - Mat3::outer(centroid, centroid);
    Mat3 Icentroid = Iorigin - shift * volume;
    // recentre vertices at centroid so body local origin is the COM
    for (Vec3& v : s.vertices) v = v - centroid;
    s.hullVolume = volume;
    s.hullUnitInertia = Icentroid * (1.0 / volume);
    return s;
}

double Shape::volume() const {
    switch (type) {
        case ShapeType::Sphere:
            return (4.0 / 3.0) * kPi * radius * radius * radius;
        case ShapeType::Box:
            return 8.0 * halfExtents.x * halfExtents.y * halfExtents.z;
        case ShapeType::Capsule:
            return kPi * radius * radius * (2.0 * halfHeight) + (4.0 / 3.0) * kPi * radius * radius * radius;
        case ShapeType::ConvexHull:
            return hullVolume;
    }
    return 0.0;
}

Vec3 Shape::supportLocal(const Vec3& dir) const {
    switch (type) {
        case ShapeType::Sphere: {
            double l = length(dir);
            if (l < 1e-300) return Vec3(radius, 0.0, 0.0);
            return dir * (radius / l);
        }
        case ShapeType::Box:
            return {dir.x >= 0.0 ? halfExtents.x : -halfExtents.x,
                    dir.y >= 0.0 ? halfExtents.y : -halfExtents.y,
                    dir.z >= 0.0 ? halfExtents.z : -halfExtents.z};
        case ShapeType::Capsule: {
            double l = length(dir);
            Vec3 cap = l < 1e-300 ? Vec3(0.0, 0.0, 0.0) : dir * (radius / l);
            double y = dir.y >= 0.0 ? halfHeight : -halfHeight;
            return cap + Vec3(0.0, y, 0.0);
        }
        case ShapeType::ConvexHull: {
            double best = -std::numeric_limits<double>::infinity();
            Vec3 bestV{0, 0, 0};
            for (const Vec3& v : vertices) {
                double d = dot(v, dir);
                if (d > best) { best = d; bestV = v; }
            }
            return bestV;
        }
    }
    return Vec3(0, 0, 0);
}

Mat3 Shape::inertiaForMass(double mass) const {
    switch (type) {
        case ShapeType::Sphere: {
            double I = 0.4 * mass * radius * radius;
            return Mat3::diagonal(Vec3(I, I, I));
        }
        case ShapeType::Box: {
            double hx = halfExtents.x, hy = halfExtents.y, hz = halfExtents.z;
            double Ix = mass * (hy * hy + hz * hz) / 3.0;
            double Iy = mass * (hx * hx + hz * hz) / 3.0;
            double Iz = mass * (hx * hx + hy * hy) / 3.0;
            return Mat3::diagonal(Vec3(Ix, Iy, Iz));
        }
        case ShapeType::Capsule: {
            // Capsule = cylinder (length 2h, radius r) + two hemispheres = sphere of
            // radius r whose mass is split between the two hemispherical caps.
            double r = radius, h = halfHeight;
            double Vc = kPi * r * r * (2.0 * h);
            double Vs = (4.0 / 3.0) * kPi * r * r * r;
            double mc = Vc + Vs > 0.0 ? mass * Vc / (Vc + Vs) : 0.0;
            double ms = mass - mc;
            // cylinder about transverse axis through centre: m(3r^2 + L^2)/12, L = 2h
            double IcylT = mc * (3.0 * r * r + 4.0 * h * h) / 12.0;
            double IcylY = 0.5 * mc * r * r;
            // two hemispheres (total mass ms): about centre, each hemisphere at offset
            // (h + 3r/8) with intrinsic inertia (2/5 r^2 - (3r/8)^2) per hemisphere.
            double IhemiY = 0.4 * ms * r * r;
            double IhemiT = ms * ((83.0 / 320.0) * r * r + (h + 0.375 * r) * (h + 0.375 * r));
            return Mat3::diagonal(Vec3(IcylT + IhemiT, IcylY + IhemiY, IcylT + IhemiT));
        }
        case ShapeType::ConvexHull:
            return hullUnitInertia * mass;
    }
    return Mat3::identity();
}

Vec3 Shape::centroidLocal() const {
    // convex hull vertices were recentred in the factory; all primitives are symmetric
    return Vec3(0, 0, 0);
}

AABB Shape::computeAABB(const Vec3& pos, const Quat& rot) const {
    AABB box;
    switch (type) {
        case ShapeType::Sphere:
            box.min = pos - Vec3(radius, radius, radius);
            box.max = pos + Vec3(radius, radius, radius);
            break;
        case ShapeType::Box: {
            Mat3 R = rot.toMat3();
            Vec3 e;
            for (int i = 0; i < 3; ++i) {
                e[i] = std::fabs(R.m[i][0]) * halfExtents.x +
                       std::fabs(R.m[i][1]) * halfExtents.y +
                       std::fabs(R.m[i][2]) * halfExtents.z;
            }
            box.min = pos - e;
            box.max = pos + e;
            break;
        }
        case ShapeType::Capsule: {
            Vec3 axis = rot.rotate(Vec3(0.0, halfHeight, 0.0));
            Vec3 a = pos + axis, b = pos - axis;
            box.min = componentMin(a, b) - Vec3(radius, radius, radius);
            box.max = componentMax(a, b) + Vec3(radius, radius, radius);
            break;
        }
        case ShapeType::ConvexHull: {
            bool first = true;
            for (const Vec3& v : vertices) {
                Vec3 w = pos + rot.rotate(v);
                if (first) { box.min = w; box.max = w; first = false; }
                else box.expand(w);
            }
            if (first) { box.min = pos; box.max = pos; }
            break;
        }
    }
    return box;
}

double Shape::boundingRadius() const {
    switch (type) {
        case ShapeType::Sphere:
            return radius;
        case ShapeType::Box:
            return length(halfExtents);
        case ShapeType::Capsule:
            return halfHeight + radius;
        case ShapeType::ConvexHull: {
            double m = 0.0;
            for (const Vec3& v : vertices) m = std::max(m, length(v));
            return m;
        }
    }
    return 0.0;
}

// =====================================================================================
// RigidBody
// =====================================================================================
Mat3 RigidBody::worldInertia() const {
    Mat3 R = orient.toMat3();
    return R * inertiaBody * R.transpose();
}

Mat3 RigidBody::worldInvInertia() const {
    if (isStatic) return Mat3::zero();
    Mat3 R = orient.toMat3();
    return R * invInertiaBody * R.transpose();
}

Vec3 RigidBody::angularVelocity() const {
    if (isStatic) return Vec3(0, 0, 0);
    return worldInvInertia() * angMom;
}

void RigidBody::setAngularVelocity(const Vec3& omega) {
    if (isStatic) return;
    angMom = worldInertia() * omega;
}

void RigidBody::setInertiaTensor(const Mat3& inertiaAboutComBody) {
    inertiaBody = inertiaAboutComBody.symmetrized();
    double d = inertiaBody.det();
    if (std::fabs(d) > 1e-30) {
        invInertiaBody = inertiaBody.inverse();
    } else {
        // numerically singular: fall back to isotropic inertia with strictly positive entries
        double iso = 0.0;
        for (int i = 0; i < 3; ++i) iso += std::max(inertiaBody.m[i][i], 1e-9);
        iso = std::max(iso / 3.0, 1e-9);
        inertiaBody = Mat3::diagonal(Vec3(iso, iso, iso));
        invInertiaBody = Mat3::diagonal(Vec3(1.0 / iso, 1.0 / iso, 1.0 / iso));
    }
}

void RigidBody::applyForceAtPoint(const Vec3& f, const Vec3& worldPoint) {
    if (isStatic) return;
    force += f;
    torque += cross(worldPoint - pos, f);
}

void RigidBody::applyForce(const Vec3& f) {
    if (isStatic) return;
    force += f;
}

void RigidBody::applyTorque(const Vec3& t) {
    if (isStatic) return;
    torque += t;
}

void RigidBody::applyImpulseAtPoint(const Vec3& impulse, const Vec3& worldPoint) {
    if (isStatic) return;
    linVel += impulse * invMass;
    angMom += cross(worldPoint - pos, impulse);
}

void RigidBody::clearForces() {
    force = Vec3(0, 0, 0);
    torque = Vec3(0, 0, 0);
}

double RigidBody::translationalEnergy() const {
    return 0.5 * mass * dot(linVel, linVel);
}

double RigidBody::rotationalEnergy() const {
    if (isStatic) return 0.0;
    Vec3 w = angularVelocity();
    return 0.5 * dot(w, angMom);
}

double RigidBody::kineticEnergy() const {
    return translationalEnergy() + rotationalEnergy();
}

bool RigidBody::isFinite() const {
    auto fin = [](const Vec3& v) {
        return std::isfinite(v.x) && std::isfinite(v.y) && std::isfinite(v.z);
    };
    return fin(pos) && fin(linVel) && fin(angMom) && std::isfinite(orient.w) &&
           std::isfinite(orient.x) && std::isfinite(orient.y) && std::isfinite(orient.z);
}

RigidBody makeDynamicBody(const Shape& shape, int materialId, double massOverride) {
    if (materialId < 0 || materialId >= RIGID_MATERIAL_COUNT) materialId = RIGID_STEEL;
    const RigidMaterial& mat = kRigidMaterials[materialId];
    RigidBody b;
    b.shape = shape;
    b.materialId = materialId;
    b.mass = massOverride > 0.0 ? massOverride : mat.densityKgM3 * shape.volume();
    if (b.mass <= 0.0) b.mass = 1.0;
    b.invMass = 1.0 / b.mass;
    b.setInertiaTensor(shape.inertiaForMass(b.mass));
    b.restitution = mat.restitution;
    b.staticFriction = mat.staticFriction;
    b.dynamicFriction = mat.dynamicFriction;
    b.isStatic = false;
    return b;
}

RigidBody makeStaticBody(const Shape& shape, int materialId) {
    if (materialId < 0 || materialId >= RIGID_MATERIAL_COUNT) materialId = RIGID_STEEL;
    const RigidMaterial& mat = kRigidMaterials[materialId];
    RigidBody b;
    b.shape = shape;
    b.materialId = materialId;
    b.mass = 0.0;
    b.invMass = 0.0;
    b.inertiaBody = Mat3::zero();
    b.invInertiaBody = Mat3::zero();
    b.restitution = mat.restitution;
    b.staticFriction = mat.staticFriction;
    b.dynamicFriction = mat.dynamicFriction;
    b.isStatic = true;
    return b;
}

// =====================================================================================
// Broadphase
// =====================================================================================
// At adjacent centres such as 3*0.2 and 4*0.2 the subtraction can exceed
// the exact diameter by a few units in the last place. Keep the tolerance
// proportional to the coordinates and scale it down for microscopic scenes.
static double sphereTolerance(Vec3 p,double radius) {
    return 8*std::numeric_limits<double>::epsilon()*
           std::max({std::abs(p.x),std::abs(p.y),std::abs(p.z),radius});
}

static void computeBodyAABBs(const std::vector<RigidBody>& bodies, std::vector<AABB>& aabbs) {
    aabbs.resize(bodies.size());
    for (size_t i = 0; i < bodies.size(); ++i) {
        aabbs[i] = bodies[i].shape.computeAABB(bodies[i].pos, bodies[i].orient);
        if(bodies[i].shape.type==ShapeType::Sphere){
            const double e=sphereTolerance(bodies[i].pos,bodies[i].shape.radius);
            aabbs[i].min-=Vec3{e,e,e};
            aabbs[i].max+=Vec3{e,e,e};
        }
    }
}

static void sortUniquePairs(std::vector<std::pair<int, int>>& pairs) {
    for (auto& p : pairs) if (p.first > p.second) std::swap(p.first, p.second);
    std::sort(pairs.begin(), pairs.end());
    pairs.erase(std::unique(pairs.begin(), pairs.end()), pairs.end());
}

std::vector<std::pair<int, int>> broadphaseBruteForce(const std::vector<RigidBody>& bodies) {
    std::vector<AABB> boxes;
    computeBodyAABBs(bodies, boxes);
    std::vector<std::pair<int, int>> pairs;
    const int n = (int)bodies.size();
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            if (bodies[i].externalShape || bodies[j].externalShape || (bodies[i].isStatic && bodies[j].isStatic)) continue;
            if (boxes[i].overlaps(boxes[j])) pairs.emplace_back(i, j);
        }
    }
    sortUniquePairs(pairs);
    return pairs;
}

std::vector<std::pair<int, int>> broadphaseSweepAndPrune(const std::vector<RigidBody>& bodies) {
    std::vector<AABB> boxes;
    computeBodyAABBs(bodies, boxes);
    const int n = (int)bodies.size();
    std::vector<int> order(n);
    for (int i = 0; i < n; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        if (boxes[a].min.x != boxes[b].min.x) return boxes[a].min.x < boxes[b].min.x;
        return a < b;
    });
    std::vector<std::pair<int, int>> pairs;
    for (int ii = 0; ii < n; ++ii) {
        int i = order[ii];
        for (int jj = ii + 1; jj < n; ++jj) {
            int j = order[jj];
            if (boxes[j].min.x > boxes[i].max.x) break;
            if (bodies[i].externalShape || bodies[j].externalShape || (bodies[i].isStatic && bodies[j].isStatic)) continue;
            if (boxes[i].overlaps(boxes[j])) pairs.emplace_back(i, j);
        }
    }
    sortUniquePairs(pairs);
    return pairs;
}

static inline uint64_t cellKey(int ix, int iy, int iz) {
    const uint64_t bias = 1ull << 20;
    uint64_t ux = (uint64_t)((int64_t)ix + (int64_t)bias) & 0x1FFFFF;
    uint64_t uy = (uint64_t)((int64_t)iy + (int64_t)bias) & 0x1FFFFF;
    uint64_t uz = (uint64_t)((int64_t)iz + (int64_t)bias) & 0x1FFFFF;
    return (ux << 42) | (uy << 21) | uz;
}

std::vector<std::pair<int, int>> broadphaseSpatialHash(const std::vector<RigidBody>& bodies, double cellSize) {
    if (!(cellSize > 0.0)) cellSize = 1.0;
    std::vector<AABB> boxes;
    computeBodyAABBs(bodies, boxes);
    const int n = (int)bodies.size();
    std::vector<std::pair<int, int>> pairs;
    if (n < 2) return pairs;

    std::unordered_map<uint64_t, std::vector<int>> grid;
    grid.reserve((size_t)n * 2 + 8);
    std::vector<int> large;
    const double inv = 1.0 / cellSize;
    for (int i = 0; i < n; ++i) {
        if (bodies[i].externalShape) continue;
        int x0 = (int)std::floor(boxes[i].min.x * inv);
        int y0 = (int)std::floor(boxes[i].min.y * inv);
        int z0 = (int)std::floor(boxes[i].min.z * inv);
        int x1 = (int)std::floor(boxes[i].max.x * inv);
        int y1 = (int)std::floor(boxes[i].max.y * inv);
        int z1 = (int)std::floor(boxes[i].max.z * inv);
        // guard against absurd coordinates
        x0 = std::max(-1000000, std::min(1000000, x0));
        y0 = std::max(-1000000, std::min(1000000, y0));
        z0 = std::max(-1000000, std::min(1000000, z0));
        x1 = std::max(-1000000, std::min(1000000, x1));
        y1 = std::max(-1000000, std::min(1000000, y1));
        z1 = std::max(-1000000, std::min(1000000, z1));
        long long nx = (long long)x1 - x0 + 1;
        long long ny = (long long)y1 - y0 + 1;
        long long nz = (long long)z1 - z0 + 1;
        if (nx * ny * nz > 64) {
            large.push_back(i);
            continue;
        }
        for (int x = x0; x <= x1; ++x)
            for (int y = y0; y <= y1; ++y)
                for (int z = z0; z <= z1; ++z)
                    grid[cellKey(x, y, z)].push_back(i);
    }
    // pairs inside grid cells
    for (auto& kv : grid) {
        const std::vector<int>& cell = kv.second;
        for (size_t a = 0; a < cell.size(); ++a) {
            for (size_t b = a + 1; b < cell.size(); ++b) {
                int i = cell[a], j = cell[b];
                if (bodies[i].externalShape || bodies[j].externalShape || (bodies[i].isStatic && bodies[j].isStatic)) continue;
                if (boxes[i].overlaps(boxes[j])) pairs.emplace_back(i, j);
            }
        }
    }
    // large objects against everything
    for (int li : large) {
        for (int j = 0; j < n; ++j) {
            if (li == j || bodies[j].externalShape) continue;
            if (bodies[li].isStatic && bodies[j].isStatic) continue;
            if (boxes[li].overlaps(boxes[j])) pairs.emplace_back(li, j);
        }
    }
    sortUniquePairs(pairs);
    return pairs;
}

// =====================================================================================
// Convex support mappings, GJK distance, EPA penetration
// =====================================================================================
namespace {

struct SimplexVertex {
    Vec3 p; // Minkowski point a - b
    Vec3 a; // support point on shape A
    Vec3 b; // support point on shape B
};

struct Simplex {
    SimplexVertex v[4];
    int n = 0;
};

struct SimplexClosest {
    Vec3 p;
    double w[4] = {0, 0, 0, 0};
    bool inside = false;
};

inline Vec3 supportWorld(const Shape& s, const Vec3& pos, const Quat& q, const Vec3& dir) {
    Vec3 dl = q.invRotate(dir);
    Vec3 pl = s.supportLocal(dl);
    return pos + q.rotate(pl);
}

inline SimplexVertex minkSupport(const Shape& A, const Vec3& posA, const Quat& rotA,
                                 const Shape& B, const Vec3& posB, const Quat& rotB,
                                 const Vec3& dir) {
    SimplexVertex v;
    v.a = supportWorld(A, posA, rotA, dir);
    v.b = supportWorld(B, posB, rotB, -dir);
    v.p = v.a - v.b;
    return v;
}

// Ericson, Real-Time Collision Detection, ClosestPtPointTriangle (P = origin here).
Vec3 closestPtPointTriangle(const Vec3& p, const Vec3& a, const Vec3& b, const Vec3& c,
                            double& u, double& v, double& w) {
    Vec3 ab = b - a, ac = c - a, ap = p - a;
    double d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0.0 && d2 <= 0.0) { u = 1.0; v = 0.0; w = 0.0; return a; }
    Vec3 bp = p - b;
    double d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0.0 && d4 <= d3) { u = 0.0; v = 1.0; w = 0.0; return b; }
    double vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
        double t = d1 / (d1 - d3);
        u = 1.0 - t; v = t; w = 0.0;
        return a + ab * t;
    }
    Vec3 cp = p - c;
    double d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0.0 && d5 <= d6) { u = 0.0; v = 0.0; w = 1.0; return c; }
    double vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
        double t = d2 / (d2 - d6);
        u = 1.0 - t; v = 0.0; w = t;
        return a + ac * t;
    }
    double va = d3 * d6 - d5 * d4;
    if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
        double t = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        u = 0.0; v = 1.0 - t; w = t;
        return b + (c - b) * t;
    }
    double denom = 1.0 / (va + vb + vc);
    v = vb * denom;
    w = vc * denom;
    u = 1.0 - v - w;
    return a + ab * v + ac * w;
}

// Barycentric coordinates of point p inside tetrahedron (p0,p1,p2,p3).
bool tetraBarycentric(const Vec3& p0, const Vec3& p1, const Vec3& p2, const Vec3& p3,
                      const Vec3& p, double& l0, double& l1, double& l2, double& l3,
                      double& detOut) {
    Vec3 e1 = p1 - p0, e2 = p2 - p0, e3 = p3 - p0;
    Mat3 M;
    for (int r = 0; r < 3; ++r) {
        M.m[r][0] = e1[r];
        M.m[r][1] = e2[r];
        M.m[r][2] = e3[r];
    }
    double det = M.det();
    detOut = det;
    if (std::fabs(det) < 1e-24) return false;
    Vec3 sol = M.inverse() * (p - p0);
    l1 = sol.x; l2 = sol.y; l3 = sol.z;
    l0 = 1.0 - l1 - l2 - l3;
    return true;
}

// Closest point to the origin on the convex hull of up to 4 simplex vertices.
// Brute force over all faces (vertices, edges, triangles) + tetrahedron containment.
SimplexClosest closestOnSimplex(const Simplex& s) {
    SimplexClosest r;
    r.p = Vec3(0, 0, 0);
    if (s.n <= 0) return r;
    double bestD2 = std::numeric_limits<double>::infinity();
    int bestCount = 99;
    double bestW[4] = {0, 0, 0, 0};

    auto consider = [&](const Vec3& p, int count, const double w[4]) {
        double d2 = lengthSq(p);
        double eps = 1e-20 * std::max(1.0, std::isfinite(bestD2) ? bestD2 : 1.0);
        if (d2 < bestD2 - eps || (d2 <= bestD2 + eps && count < bestCount)) {
            bestD2 = d2;
            bestCount = count;
            for (int k = 0; k < 4; ++k) bestW[k] = w[k];
            r.p = p;
        }
    };

    if (s.n >= 4) {
        double l0, l1, l2, l3, det;
        if (tetraBarycentric(s.v[0].p, s.v[1].p, s.v[2].p, s.v[3].p, Vec3(0, 0, 0),
                             l0, l1, l2, l3, det)) {
            if (l0 >= -1e-11 && l1 >= -1e-11 && l2 >= -1e-11 && l3 >= -1e-11) {
                r.inside = true;
                r.p = Vec3(0, 0, 0);
                r.w[0] = std::max(0.0, l0);
                r.w[1] = std::max(0.0, l1);
                r.w[2] = std::max(0.0, l2);
                r.w[3] = std::max(0.0, l3);
                return r;
            }
        }
    }
    // vertices
    for (int i = 0; i < s.n; ++i) {
        double w[4] = {0, 0, 0, 0};
        w[i] = 1.0;
        consider(s.v[i].p, 1, w);
    }
    // edges
    for (int i = 0; i < s.n; ++i) {
        for (int j = i + 1; j < s.n; ++j) {
            Vec3 e = s.v[j].p - s.v[i].p;
            double ee = dot(e, e);
            if (ee < 1e-30) continue;
            double t = -dot(s.v[i].p, e) / ee;
            if (t < 0.0) t = 0.0;
            if (t > 1.0) t = 1.0;
            Vec3 p = s.v[i].p + e * t;
            double w[4] = {0, 0, 0, 0};
            w[i] = 1.0 - t;
            w[j] = t;
            int cnt = (w[i] > 1e-13 ? 1 : 0) + (w[j] > 1e-13 ? 1 : 0);
            consider(p, cnt > 0 ? cnt : 1, w);
        }
    }
    // triangles
    for (int i = 0; i < s.n; ++i) {
        for (int j = i + 1; j < s.n; ++j) {
            for (int k = j + 1; k < s.n; ++k) {
                double u, v, ww;
                Vec3 p = closestPtPointTriangle(Vec3(0, 0, 0), s.v[i].p, s.v[j].p, s.v[k].p, u, v, ww);
                double w[4] = {0, 0, 0, 0};
                w[i] = u; w[j] = v; w[k] = ww;
                int cnt = (u > 1e-13 ? 1 : 0) + (v > 1e-13 ? 1 : 0) + (ww > 1e-13 ? 1 : 0);
                consider(p, cnt > 0 ? cnt : 1, w);
            }
        }
    }
    for (int k = 0; k < 4; ++k) r.w[k] = bestW[k];
    return r;
}

GJKResult gjkCore(const Shape& a, const Vec3& posA, const Quat& rotA,
                  const Shape& b, const Vec3& posB, const Quat& rotB,
                  int maxIterations, double tolerance, Simplex* outSimplex) {
    GJKResult res;
    Simplex s;
    Vec3 d0 = posB - posA;
    if (lengthSq(d0) < 1e-24) d0 = Vec3(1, 0, 0);
    s.n = 1;
    s.v[0] = minkSupport(a, posA, rotA, b, posB, rotB, d0);
    int iter = 0;
    for (; iter < maxIterations; ++iter) {
        SimplexClosest c = closestOnSimplex(s);
        if (c.inside) {
            res.intersecting = true;
            res.distance = 0.0;
            res.iterations = iter;
            if (outSimplex) *outSimplex = s;
            return res;
        }
        double vv = lengthSq(c.p);
        if (vv < 1e-28) {
            res.intersecting = true;
            res.distance = 0.0;
            res.iterations = iter;
            if (outSimplex) *outSimplex = s;
            return res;
        }
        Vec3 pointA{0, 0, 0}, pointB{0, 0, 0};
        for (int i = 0; i < s.n; ++i) {
            if (c.w[i] > 0.0) {
                pointA += s.v[i].a * c.w[i];
                pointB += s.v[i].b * c.w[i];
            }
        }
        auto fillSeparated = [&]() {
            res.intersecting = false;
            res.distance = std::sqrt(vv);
            res.pointA = pointA;
            res.pointB = pointB;
            Vec3 nrm = pointB - pointA;
            double nl = length(nrm);
            res.normal = nl > 1e-30 ? nrm / nl : Vec3(0, 1, 0);
            res.iterations = iter;
        };
        Vec3 d = -c.p;
        SimplexVertex w = minkSupport(a, posA, rotA, b, posB, rotB, d);
        double vw = dot(c.p, w.p);
        if (vv - vw <= tolerance * std::max(1.0, std::sqrt(vv))) {
            fillSeparated();
            return res;
        }
        bool dup = false;
        for (int i = 0; i < s.n; ++i) {
            if (lengthSq(s.v[i].p - w.p) < 1e-28) { dup = true; break; }
        }
        if (dup) {
            fillSeparated();
            return res;
        }
        Simplex ns;
        ns.n =
        0;
        for (int i = 0; i < s.n; ++i) {
            if (c.w[i] > 1e-12 && ns.n < 4) ns.v[ns.n++] = s.v[i];
        }
        if (ns.n == 0) { ns.v[0] = s.v[0]; ns.n = 1; }
        if (ns.n >= 4) {
            res.intersecting = true;
            res.distance = 0.0;
            res.iterations = iter;
            if (outSimplex) *outSimplex = ns;
            return res;
        }
        ns.v[ns.n++] = w;
        s = ns;
    }
    SimplexClosest c = closestOnSimplex(s);
    if (c.inside) {
        res.intersecting = true;
        res.distance = 0.0;
        res.iterations = maxIterations;
        if (outSimplex) *outSimplex = s;
        return res;
    }
    Vec3 pointA{0, 0, 0}, pointB{0, 0, 0};
    for (int i = 0; i < s.n; ++i) {
        if (c.w[i] > 0.0) {
            pointA += s.v[i].a * c.w[i];
            pointB += s.v[i].b * c.w[i];
        }
    }
    res.intersecting = false;
    res.distance = length(c.p);
    res.pointA = pointA;
    res.pointB = pointB;
    Vec3 nrm = pointB - pointA;
    double nl = length(nrm);
    res.normal = nl > 1e-30 ? nrm / nl : Vec3(0, 1, 0);
    res.iterations = maxIterations;
    if (outSimplex) *outSimplex = s;
    return res;
}

struct EPAFace {
    int a = 0, b = 0, c = 0;
    Vec3 n{0, 0, 0};
    double d = 0.0;
    bool alive = true;
};

bool findContainingTetra(const std::vector<SimplexVertex>& pts, SimplexVertex tet[4]) {
    const int n = (int)pts.size();
    if (n < 4) return false;
    double bestScore = 1e-12;
    bool found = false;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            for (int k = j + 1; k < n; ++k) {
                for (int l = k + 1; l < n; ++l) {
                    double l0, l1, l2, l3, det;
                    if (!tetraBarycentric(pts[i].p, pts[j].p, pts[k].p, pts[l].p,
                                          Vec3(0, 0, 0), l0, l1, l2, l3, det)) continue;
                    if (std::fabs(det) < 1e-16) continue;
                    double mn = std::min(std::min(l0, l1), std::min(l2, l3));
                    if (mn > bestScore) {
                        bestScore = mn;
                        tet[0] = pts[i]; tet[1] = pts[j]; tet[2] = pts[k]; tet[3] = pts[l];
                        found = true;
                    }
                }
            }
        }
    }
    return found;
}

} // namespace

GJKResult gjkDistance(const Shape& a, const Vec3& posA, const Quat& rotA,
                      const Shape& b, const Vec3& posB, const Quat& rotB,
                      int maxIterations, double tolerance) {
    return gjkCore(a, posA, rotA, b, posB, rotB, maxIterations, tolerance, nullptr);
}

EPAResult epaPenetration(const Shape& a, const Vec3& posA, const Quat& rotA,
                         const Shape& b, const Vec3& posB, const Quat& rotB,
                         int maxIterations, double tolerance) {
    EPAResult res;
    Simplex simplex;
    GJKResult g = gjkCore(a, posA, rotA, b, posB, rotB, 64, 1e-12, &simplex);
    if (!g.intersecting) return res;

    // Candidate support points: GJK simplex + 14 directions. Find a tetrahedron
    // containing the origin (the Minkowski difference contains the origin).
    std::vector<SimplexVertex> candidates;
    auto addCandidate = [&](const SimplexVertex& v) {
        for (const SimplexVertex& e : candidates) {
            if (lengthSq(e.p - v.p) < 1e-20) return;
        }
        candidates.push_back(v);
    };
    for (int i = 0; i < simplex.n; ++i) addCandidate(simplex.v[i]);
    static const Vec3 dirs[14] = {
        {1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1},
        {1, 1, 1}, {1, 1, -1}, {1, -1, 1}, {-1, 1, 1},
        {-1, -1, 1}, {-1, 1, -1}, {1, -1, -1}, {-1, -1, -1}};
    for (int i = 0; i < 14; ++i) {
        addCandidate(minkSupport(a, posA, rotA, b, posB, rotB, dirs[i]));
    }
    SimplexVertex tetra[4];
    if (!findContainingTetra(candidates, tetra)) return res;

    std::vector<SimplexVertex> verts(tetra, tetra + 4);
    std::vector<EPAFace> faces;
    const int initIdx[4][3] = {{0, 1, 2}, {0, 3, 1}, {0, 2, 3}, {1, 3, 2}};
    auto makeFace = [&](int ia, int ib, int ic) -> EPAFace {
        EPAFace f;
        f.a = ia; f.b = ib; f.c = ic;
        Vec3 pa = verts[ia].p, pb = verts[ib].p, pc = verts[ic].p;
        Vec3 n = cross(pb - pa, pc - pa);
        double nl = length(n);
        if (nl < 1e-18) { f.alive = false; f.n = Vec3(0, 0, 0); f.d = 0.0; return f; }
        n = n / nl;
        if (dot(n, pa) < 0.0) {
            std::swap(f.b, f.c);
            n = -n;
        }
        f.n = n;
        f.d = dot(n, verts[f.a].p);
        if (f.d < 0.0) f.alive = false;
        return f;
    };
    for (int i = 0; i < 4; ++i) faces.push_back(makeFace(initIdx[i][0], initIdx[i][1], initIdx[i][2]));

    int bestFace = -1;
    int iter = 0;
    bool converged = false;
    for (iter = 0; iter < maxIterations; ++iter) {
        bestFace = -1;
        double bestD = std::numeric_limits<double>::infinity();
        for (int i = 0; i < (int)faces.size(); ++i) {
            if (!faces[i].alive) continue;
            if (faces[i].d < bestD) { bestD = faces[i].d; bestFace = i; }
        }
        if (bestFace < 0) break;
        const Vec3 n = faces[bestFace].n;
        SimplexVertex w = minkSupport(a, posA, rotA, b, posB, rotB, n);
        double dw = dot(w.p, n);
        if (dw - bestD < tolerance) { converged = true; break; }
        if ((int)verts.size() > 512) { converged = true; break; }
        // remove all faces visible from w
        std::vector<int> removed;
        for (int i = 0; i < (int)faces.size(); ++i) {
            if (!faces[i].alive) continue;
            if (dot(faces[i].n, w.p - verts[faces[i].a].p) > 1e-13) {
                faces[i].alive = false;
                removed.push_back(i);
            }
        }
        if (removed.empty()) { converged = true; break; }
        // horizon edges (directed edges with opposite pairs cancelled)
        std::unordered_map<uint64_t, std::pair<int, int>> edges;
        edges.reserve(removed.size() * 4 + 8);
        auto addEdge = [&](int u, int v) {
            uint64_t key = ((uint64_t)(uint32_t)u << 32) | (uint32_t)v;
            uint64_t rev = ((uint64_t)(uint32_t)v << 32) | (uint32_t)u;
            auto it = edges.find(rev);
            if (it != edges.end()) edges.erase(it);
            else edges[key] = {u, v};
        };
        for (int idx : removed) {
            const EPAFace& f = faces[idx];
            addEdge(f.a, f.b);
            addEdge(f.b, f.c);
            addEdge(f.c, f.a);
        }
        int newIdx = (int)verts.size();
        verts.push_back(w);
        for (const auto& kv : edges) {
            EPAFace nf = makeFace(kv.second.first, kv.second.second, newIdx);
            if (nf.alive) faces.push_back(nf);
        }
    }
    if (bestFace < 0) return res;
    if (!converged) {
        // pick current closest face
        double bestD = std::numeric_limits<double>::infinity();
        for (int i = 0; i < (int)faces.size(); ++i) {
            if (!faces[i].alive) continue;
            if (faces[i].d < bestD) { bestD = faces[i].d; bestFace = i; }
        }
    }
    const EPAFace& f = faces[bestFace];
    Vec3 n = f.n;
    double depth = f.d;
    Vec3 va = verts[f.a].p, vb = verts[f.b].p, vc = verts[f.c].p;
    Vec3 p0 = n * depth;
    Vec3 e0 = vb - va, e1 = vc - va, e2 = p0 - va;
    double d00 = dot(e0, e0), d01 = dot(e0, e1), d11 = dot(e1, e1);
    double d20 = dot(e2, e0), d21 = dot(e2, e1);
    double denom = d00 * d11 - d01 * d01;
    double bv = 0.3333333333333333, bw = 0.3333333333333333;
    if (std::fabs(denom) > 1e-30) {
        bv = (d11 * d20 - d01 * d21) / denom;
        bw = (d00 * d21 - d01 * d20) / denom;
    }
    double bu = 1.0 - bv - bw;
    bu = std::max(0.0, bu); bv = std::max(0.0, bv); bw = std::max(0.0, bw);
    double sum = bu + bv + bw;
    if (sum < 1e-30) { bu = bv = bw = 1.0 / 3.0; sum = 1.0; }
    bu /= sum; bv /= sum; bw /= sum;
    res.pointA = verts[f.a].a * bu + verts[f.b].a * bv + verts[f.c].a * bw;
    res.pointB = verts[f.a].b * bu + verts[f.b].b * bv + verts[f.c].b * bw;
    res.point = (res.pointA + res.pointB) * 0.5;
    res.normal = n;
    res.depth = depth;
    res.valid = depth >= -1e-9;
    res.iterations = iter;
    return res;
}
// =====================================================================================
// SAT OBB-OBB, analytic primitives, box-box clipping manifold, narrowphase dispatch
// =====================================================================================
void closestPointsSegments(const Vec3& p1, const Vec3& q1, const Vec3& p2, const Vec3& q2,
                           Vec3& c1, Vec3& c2) {
    Vec3 d1 = q1 - p1, d2 = q2 - p2, r = p1 - p2;
    double a = dot(d1, d1), e = dot(d2, d2), f = dot(d2, r);
    double s = 0.0, t = 0.0;
    if (a <= 1e-30 && e <= 1e-30) { c1 = p1; c2 = p2; return; }
    if (a <= 1e-30) {
        s = 0.0;
        t = f / e;
        t = std::max(0.0, std::min(1.0, t));
    } else {
        double c = dot(d1, r);
        if (e <= 1e-30) {
            t = 0.0;
            s = std::max(0.0, std::min(1.0, -c / a));
        } else {
            double b = dot(d1, d2);
            double denom = a * e - b * b;
            if (denom > 1e-30) s = std::max(0.0, std::min(1.0, (b * f - c * e) / denom));
            else s = 0.0;
            t = (b * s + f) / e;
            if (t < 0.0) {
                t = 0.0;
                s = std::max(0.0, std::min(1.0, -c / a));
            } else if (t > 1.0) {
                t = 1.0;
                s = std::max(0.0, std::min(1.0, (b - c) / a));
            }
        }
    }
    c1 = p1 + d1 * s;
    c2 = p2 + d2 * t;
}

SATResult satBoxBox(const Vec3& posA, const Quat& rotA, const Vec3& halfA,
                    const Vec3& posB, const Quat& rotB, const Vec3& halfB) {
    Vec3 axA[3] = {rotA.rotate(Vec3(1, 0, 0)), rotA.rotate(Vec3(0, 1, 0)), rotA.rotate(Vec3(0, 0, 1))};
    Vec3 axB[3] = {rotB.rotate(Vec3(1, 0, 0)), rotB.rotate(Vec3(0, 1, 0)), rotB.rotate(Vec3(0, 0, 1))};
    double ha[3] = {halfA.x, halfA.y, halfA.z};
    double hb[3] = {halfB.x, halfB.y, halfB.z};
    Vec3 d = posB - posA;

    double rawBest = std::numeric_limits<double>::infinity();
    Vec3 rawAxis{1, 0, 0};
    int rawType = 0, rawA = 0, rawB = 0;

    double faceBest = std::numeric_limits<double>::infinity();
    Vec3 faceAxis{1, 0, 0};
    int faceType = 0, faceA = 0, faceB = 0;

    double edgeBest = std::numeric_limits<double>::infinity();
    Vec3 edgeAxis{1, 0, 0};
    int edgeA = 0, edgeB = 0;

    auto considerFace = [&](Vec3 axis, double overlap, int type, int ia, int ib) {
        if (dot(d, axis) < 0.0) axis = -axis;
        if (overlap < rawBest) {
            rawBest = overlap; rawAxis = axis; rawType = type; rawA = ia; rawB = ib;
        }
        if (overlap < faceBest) {
            faceBest = overlap; faceAxis = axis; faceType = type; faceA = ia; faceB = ib;
        }
    };
    auto considerEdge = [&](Vec3 axis, double overlap, int ia, int ib) {
        if (dot(d, axis) < 0.0) axis = -axis;
        if (overlap < rawBest) {
            rawBest = overlap; rawAxis = axis; rawType = 2; rawA = ia; rawB = ib;
        }
        if (overlap < edgeBest) {
            edgeBest = overlap; edgeAxis = axis; edgeA = ia; edgeB = ib;
        }
    };

    for (int i = 0; i < 3; ++i) {
        double rB = 0.0;
        for (int j = 0; j < 3; ++j) rB += hb[j] * std::fabs(dot(axA[i], axB[j]));
        double overlap = ha[i] + rB - std::fabs(dot(d, axA[i]));
        considerFace(axA[i], overlap, 0, i, -1);
    }
    for (int j = 0; j < 3; ++j) {
        double rA = 0.0;
        for (int i = 0; i < 3; ++i) rA += ha[i] * std::fabs(dot(axA[i], axB[j]));
        double overlap = rA + hb[j] - std::fabs(dot(d, axB[j]));
        considerFace(axB[j], overlap, 1, -1, j);
    }
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            Vec3 axis = cross(axA[i], axB[j]);
            double len = length(axis);
            if (len < 1e-9) continue;
            axis = axis / len;
            double rA = 0.0, rB = 0.0;
            for (int k = 0; k < 3; ++k) {
                rA += ha[k] * std::fabs(dot(axA[k], axis));
                rB += hb[k] * std::fabs(dot(axB[k], axis));
            }
            double overlap = rA + rB - std::fabs(dot(d, axis));
            considerEdge(axis, overlap, i, j);
        }
    }

    SATResult res;
    res.minOverlap = rawBest;
    res.minNormal = rawAxis;
    // Strictly negative overlap is separated; rawBest == 0 is face/edge touching and is
    // treated as a zero-penetration contact so resting bodies are supported from step 1.
    if (rawBest < 0.0) {
        res.separated = true;
        res.overlap = rawBest;
        res.normal = rawAxis;
        res.axisType = rawType; res.axisA = rawA; res.axisB = rawB;
        return res;
    }
    res.separated = false;
    // Prefer face axes unless an edge-edge axis reduces penetration by > 5%.
    if (edgeBest < faceBest * 0.95) {
        res.overlap = edgeBest;
        res.normal = edgeAxis;
        res.axisType = 2; res.axisA = edgeA; res.axisB = edgeB;
    } else {
        res.overlap = faceBest;
        res.normal = faceAxis;
        res.axisType = faceType; res.axisA = faceA; res.axisB = faceB;
    }
    return res;
}

namespace {

inline void addContact(ContactManifold& out, int maxPoints, const Vec3& pA, const Vec3& pB,
                       double pen, uint32_t feature) {
    if (out.count >= maxPoints || out.count >= 8) return;
    ContactPoint& cp = out.points[out.count++];
    cp = ContactPoint();
    cp.pointA = pA;
    cp.pointB = pB;
    cp.point = (pA + pB) * 0.5;
    cp.penetration = pen;
    cp.featureId = feature;
}

inline void copyFlipped(ContactManifold& dst, const ContactManifold& src) {
    dst = ContactManifold();
    dst.normal = -src.normal;
    dst.count = src.count;
    for (int i = 0; i < src.count; ++i) {
        dst.points[i] = src.points[i];
        std::swap(dst.points[i].pointA, dst.points[i].pointB);
    }
}

bool collideSphereSphere(const Vec3& cA, double rA, const Vec3& cB, double rB,
                         ContactManifold& out, int maxPoints) {
    Vec3 d = cB - cA;
    double dist = length(d);
    double sum = rA + rB;
    if (dist > sum + sphereTolerance(cA,rA) + sphereTolerance(cB,rB)) return false;
    Vec3 n = dist > 1e-14 ? d / dist : Vec3(0, 1, 0);
    double pen = std::max(0.0,sum - dist);
    Vec3 pA = cA + n * rA;
    Vec3 pB = cB - n * rB;
    out.normal = n;
    addContact(out, maxPoints, pA, pB, pen, 0);
    return true;
}

// Normal from box (A) to sphere (B).
bool collideBoxSphere(const Vec3& boxPos, const Quat& boxRot, const Vec3& half,
                      const Vec3& sphereCenter, double r, ContactManifold& out, int maxPoints) {
    Vec3 local = boxRot.invRotate(sphereCenter - boxPos);
    Vec3 clamped{std::max(-half.x, std::min(half.x, local.x)),
                 std::max(-half.y, std::min(half.y, local.y)),
                 std::max(-half.z, std::min(half.z, local.z))};
    Vec3 diff = local - clamped;
    double d2 = lengthSq(diff);
    if (d2 > 1e-24) {
        double dist = std::sqrt(d2);
        if (dist >= r) return false;
        Vec3 nLocal = diff / dist;
        Vec3 n = boxRot.rotate(nLocal);
        Vec3 qWorld = boxPos + boxRot.rotate(clamped);
        double pen = r - dist;
        Vec3 pA = qWorld;
        Vec3 pB = sphereCenter - n * r;
        out.normal = n;
        addContact(out, maxPoints, pA, pB, pen, 1);
        return true;
    }
    // sphere center inside the box: push out through the nearest face
    double bestDist = std::numeric_limits<double>::infinity();
    int axis = 0;
    double sign = 1.0;
    double h[3] = {half.x, half.y, half.z};
    for (int i = 0; i < 3; ++i) {
        double s = local[i] >= 0.0 ? 1.0 : -1.0;
        double dist = h[i] - s * local[i];
        if (dist < bestDist) { bestDist = dist; axis = i; sign = s; }
    }
    Vec3 nLocal(0, 0, 0);
    nLocal[axis] = sign;
    Vec3 n = boxRot.rotate(nLocal);
    Vec3 faceLocal = local;
    faceLocal[axis] = sign * h[axis];
    Vec3 pA = boxPos + boxRot.rotate(faceLocal);
    Vec3 pB = sphereCenter - n * r;
    double pen = r + bestDist;
    out.normal = n;
    addContact(out, maxPoints, pA, pB, pen, 2);
    return true;
}

// Normal from sphere (A) to capsule (B).
bool collideSphereCapsule(const Vec3& sphereCenter, double rS,
                          const Vec3& capPos, const Quat& capRot, double rC, double halfH,
                          ContactManifold& out, int maxPoints) {
    Vec3 a = capPos + capRot.rotate(Vec3(0, -halfH, 0));
    Vec3 b = capPos + capRot.rotate(Vec3(0, halfH, 0));
    Vec3 ab = b - a;
    double len2 = dot(ab, ab);
    double t = len2 > 1e-30 ? std::max(0.0, std::min(1.0, dot(sphereCenter - a, ab) / len2)) : 0.0;
    Vec3 seg = a + ab * t;
    Vec3 d = seg - sphereCenter;
    double dist = length(d);
    double sum = rS + rC;
    if (dist >= sum) return false;
    Vec3 n;
    if (dist > 1e-14) {
        n = d / dist;
    } else {
        Vec3 axis = normalized(capRot.rotate(Vec3(0, 1, 0)));
        Vec3 ref = std::fabs(axis.x) < 0.9 ? Vec3(1, 0, 0) : Vec3(0, 0, 1);
        n = normalized(cross(axis, ref));
    }
    double pen = sum - dist;
    Vec3 pA = sphereCenter + n * rS;
    Vec3 pB = seg - n * rC;
    out.normal = n;
    addContact(out, maxPoints, pA, pB, pen, 3);
    return true;
}

bool collideCapsuleCapsule(const Vec3& posA, const Quat& rotA, double rA, double hA,
                           const Vec3& posB, const Quat& rotB, double rB, double hB,
                           ContactManifold& out, int maxPoints) {
    Vec3 a0 = posA + rotA.rotate(Vec3(0, -hA, 0));
    Vec3 a1 = posA + rotA.rotate(Vec3(0, hA, 0));
    Vec3 b0 = posB + rotB.rotate(Vec3(0, -hB, 0));
    Vec3 b1 = posB + rotB.rotate(Vec3(0, hB, 0));
    Vec3 sA, sB;
    closestPointsSegments(a0, a1, b0, b1, sA, sB);
    Vec3 d = sB - sA;
    double dist = length(d);
    double sum = rA + rB;
    if (dist >= sum) return false;
    Vec3 n = dist > 1e-14 ? d / dist : Vec3(0, 1, 0);
    double pen = sum - dist;
    Vec3 pA = sA + n * rA;
    Vec3 pB = sB - n * rB;
    out.normal = n;
    addContact(out, maxPoints, pA, pB, pen, 4);
    return true;
}

struct ClipVert {
    Vec3 p;
    uint32_t tag = 0;
};

// Sutherland-Hodgman polygon clip keeping points with dot(n, p) <= offset.
void clipPolygon(std::vector<ClipVert>& poly, const Vec3& n, double offset, uint32_t planeIndex) {
    if (poly.empty()) return;
    std::vector<ClipVert> out;
    out.reserve(poly.size() + 2);
    const size_t m = poly.size();
    for (size_t i = 0; i < m; ++i) {
        const ClipVert& cur = poly[i];
        const ClipVert& nxt = poly[(i + 1) % m];
        double d1 = dot(n, cur.p) - offset;
        double d2 = dot(n, nxt.p) - offset;
        bool in1 = d1 <= 0.0, in2 = d2 <= 0.0;
        if (in1 && in2) {
            out.push_back(nxt);
        } else if (in1 && !in2) {
            double t = d1 / (d1 - d2);
            ClipVert v;
            v.p = cur.p + (nxt.p - cur.p) * t;
            v.tag = (0x100u << (planeIndex & 3u)) | (cur.tag & 0x3Fu);
            out.push_back(v);
        } else if (!in1 && in2) {
            double t = d1 / (d1 - d2);
            ClipVert v;
            v.p = cur.p + (nxt.p - cur.p) * t;
            v.tag = (0x100u << (planeIndex & 3u)) | (cur.tag & 0x3Fu);
            out.push_back(v);
            out.push_back(nxt);
        }
    }
    poly.swap(out);
}

bool collideBoxBox(const Vec3& posA, const Quat& rotA, const Vec3& halfA,
                   const Vec3& posB, const Quat& rotB, const Vec3& halfB,
                   ContactManifold& out, int maxPoints) {
    SATResult sat = satBoxBox(posA, rotA, halfA, posB, rotB, halfB);
    if (sat.separated) return false;

    Vec3 axA[3] = {rotA.rotate(Vec3(1, 0, 0)), rotA.rotate(Vec3(0, 1, 0)), rotA.rotate(Vec3(0, 0, 1))};
    Vec3 axB[3] = {rotB.rotate(Vec3(1, 0, 0)), rotB.rotate(Vec3(0, 1, 0)), rotB.rotate(Vec3(0, 0, 1))};
    double ha[3] = {halfA.x, halfA.y, halfA.z};
    double hb[3] = {halfB.x, halfB.y, halfB.z};

    if (sat.axisType == 2) {
        // Edge-edge contact (SAT axisA = axis of A, axisB = axis of B)
        int ia = sat.axisA, ib = sat.axisB;
        Vec3 d = posB - posA;
        Vec3 eA = axA[ia], eB = axB[ib];
        Vec3 cAedge = posA, cBedge = posB;
        for (int k = 0; k < 3; ++k) {
            if (k != ia) {
                double s = dot(d, axA[k]) >= 0.0 ? 1.0 : -1.0;
                cAedge += axA[k] * (s * ha[k]);
            }
            if (k != ib) {
                double s = dot(d, axB[k]) >= 0.0 ? -1.0 : 1.0;
                cBedge += axB[k] * (s * hb[k]);
            }
        }
        Vec3 qA0 = cAedge - eA * ha[ia], qA1 = cAedge + eA * ha[ia];
        Vec3 qB0 = cBedge - eB * hb[ib], qB1 = cBedge + eB * hb[ib];
        Vec3 c1, c2;
        closestPointsSegments(qA0, qA1, qB0, qB1, c1, c2);
        double pen = std::max(sat.overlap, 0.0);
        Vec3 n = sat.normal;
        Vec3 pA = c1;
        Vec3 pB = c1 - n * pen;
        out.normal = n;
        uint32_t feature = 0xE000u + (uint32_t)(ia * 4 + ib);
        addContact(out, maxPoints, pA, pB, pen, feature);
        return true;
    }

    // Face contact: reference box -> incident box
    const bool refIsA = (sat.axisType == 0);
    const Vec3& refPos = refIsA ? posA : posB;
    const Vec3& incPos = refIsA ? posB : posA;
    const Vec3* refAxes = refIsA ? axA : axB;
    const Vec3* incAxes = refIsA ? axB : axA;
    const double* rh = refIsA ? ha : hb;
    const double* ih = refIsA ? hb : ha;
    Vec3 nr = refIsA ? sat.normal : -sat.normal; // from reference toward incident

    int ri = 0;
    double bestAbs = -1.0, bestDot = 0.0;
    for (int i = 0; i < 3; ++i) {
        double dd = dot(refAxes[i], nr);
        if (std::fabs(dd) > bestAbs) { bestAbs = std::fabs(dd); ri = i; bestDot = dd; }
    }
    double signRef = bestDot >= 0.0 ? 1.0 : -1.0;
    Vec3 nrFace = refAxes[ri] * signRef;
    Vec3 refFaceCenter = refPos + nrFace * rh[ri];
    int rj = (ri + 1) % 3, rk = (ri + 2) % 3;

    // incident face: the face whose normal is most anti-parallel to nrFace
    int ii = 0;
    double bestAbsDot = -1.0, bestSigned = 1.0;
    for (int i = 0; i < 3; ++i) {
        double dd = dot(incAxes[i], nrFace);
        if (std::fabs(dd) > bestAbsDot) { bestAbsDot = std::fabs(dd); ii = i; bestSigned = dd; }
    }
    double signInc = bestSigned > 0.0 ? -1.0 : 1.0;
    Vec3 incFaceNormal = incAxes[ii] * signInc;
    Vec3 incFaceCenter = incPos + incFaceNormal * ih[ii];
    int ij = (ii + 1) % 3, ik = (ii + 2) % 3;
    Vec3 u = incAxes[ij], v = incAxes[ik];
    double hu = ih[ij], hv = ih[ik];

    std::vector<ClipVert> poly;
    poly.push_back({incFaceCenter - u * hu - v * hv, 0});
    poly.push_back({incFaceCenter + u * hu - v * hv, 1});
    poly.push_back({incFaceCenter + u * hu + v * hv, 2});
    poly.push_back({incFaceCenter - u * hu + v * hv, 3});

    // side planes of the reference face
    {
        Vec3 s1 = refAxes[rj];
        double c1 = dot(refPos, s1);
        clipPolygon(poly, s1, c1 + rh[rj], 0);
        clipPolygon(poly, s1 * -1.0, -c1 + rh[rj], 1);
        Vec3 s2 = refAxes[rk];
        double c2 = dot(refPos, s2);
        clipPolygon(poly, s2, c2 + rh[rk], 2);
        clipPolygon(poly, s2 * -1.0, -c2 + rh[rk], 3);
    }

    int refFaceId = ri + (signRef > 0.0 ? 0 : 3);
    int incFaceId = ii + (signInc > 0.0 ? 0 : 3);
    int kept = 0;
    // Keep nearly-coplanar incident-face vertices as speculative contacts (zero penetration)
    // within a small margin. Without the margin a tiny rigid-body tilt drops two corners of
    // a face manifold and the remaining edge contact makes the resting face rock.
    const double kFaceContactMargin = 3e-4; // [m]
    for (const ClipVert& cv : poly) {
        double sep = dot(cv.p - refFaceCenter, nrFace);
        double pen = -sep;
        if (pen < -kFaceContactMargin) continue;
        if (pen < 0.0) pen = 0.0;
        Vec3 pRef = cv.p + nrFace * pen;
        Vec3 pA, pB;
        if (refIsA) { pA = pRef; pB = cv.p; }
        else { pA = cv.p; pB = pRef; }
        uint32_t feature = ((uint32_t)refFaceId << 16) | ((uint32_t)incFaceId << 12) | (cv.tag & 0xFFFu);
        addContact(out, maxPoints, pA, pB, pen, feature);
        ++kept;
    }
    Vec3 normalAB = refIsA ? nrFace : -nrFace;
    out.normal = normalAB;
    if (kept == 0) {
        // numerical fallback: deepest point of the incident face
        Vec3 p = incFaceCenter;
        double pen = std::max(sat.overlap, 0.0);
        Vec3 pRef = p + nrFace * pen;
        Vec3 pA = refIsA ? pRef : p;
        Vec3 pB = refIsA ? p : pRef;
        uint32_t feature = ((uint32_t)refFaceId << 16) | ((uint32_t)incFaceId << 12);
        addContact(out, maxPoints, pA, pB, pen, feature);
    }
    return out.count > 0;
}

} // namespace

bool collideShapes(const Shape& a, const Vec3& posA, const Quat& rotA,
                   const Shape& b, const Vec3& posB, const Quat& rotB,
                   ContactManifold& out, int maxPoints, bool* usedEPA) {
    out = ContactManifold();
    out.bodyA = -1;
    out.bodyB = -1;
    if (usedEPA) *usedEPA = false;
    if (maxPoints > 8) maxPoints = 8;
    if (maxPoints <= 0) return false;

    ShapeType ta = a.type, tb = b.type;
    bool hit = false;

    if (ta == ShapeType::Sphere && tb == ShapeType::Sphere) {
        hit = collideSphereSphere(posA, a.radius, posB, b.radius, out, maxPoints);
    } else if (ta == ShapeType::Box && tb == ShapeType::Sphere) {
        hit = collideBoxSphere(posA, rotA, a.halfExtents, posB, b.radius, out, maxPoints);
    } else if (ta == ShapeType::Sphere && tb == ShapeType::Box) {
        ContactManifold tmp;
        hit = collideBoxSphere(posB, rotB, b.halfExtents, posA, a.radius, tmp, maxPoints);
        if (hit) copyFlipped(out, tmp);
    } else if (ta == ShapeType::Box && tb == ShapeType::Box) {
        hit = collideBoxBox(posA, rotA, a.halfExtents, posB, rotB, b.halfExtents, out, maxPoints);
    } else if (ta == ShapeType::Capsule && tb == ShapeType::Capsule) {
        hit = collideCapsuleCapsule(posA, rotA, a.radius, a.halfHeight,
                                    posB, rotB, b.radius, b.halfHeight, out, maxPoints);
    } else if (ta == ShapeType::Sphere && tb == ShapeType::Capsule) {
        hit = collideSphereCapsule(posA, a.radius, posB, rotB, b.radius, b.halfHeight, out, maxPoints);
    } else if (ta == ShapeType::Capsule && tb == ShapeType::Sphere) {
        ContactManifold tmp;
        hit = collideSphereCapsule(posB, b.radius, posA, rotA, a.radius, a.halfHeight, tmp, maxPoints);
        if (hit) copyFlipped(out, tmp);
    } else {
        // generic convex pair: GJK distance then EPA penetration only if GJK overlaps
        GJKResult g = gjkDistance(a, posA, rotA, b, posB, rotB, 64, 1e-11);
        if (!g.intersecting && g.distance > 1e-8) return false;
        if (usedEPA) *usedEPA = true; // actual EPA invocation (counted in RigidStepStats::epaCalls)
        EPAResult e = epaPenetration(a, posA, rotA, b, posB, rotB, 128, 1e-7);
        if (!e.valid || e.depth <= 0.0) return false;
        out.normal = e.normal;
        addContact(out, maxPoints, e.pointA, e.pointB, e.depth, 0xEE000001u);
        hit = true;
    }
    if (!hit) out.count = 0;
    return hit;
}
// =====================================================================================
// RigidWorld: broadphase + narrowphase cache + sequential impulse solver
// =====================================================================================
namespace {
inline uint64_t contactCacheKey(int bodyA, int bodyB, uint32_t featureId) {
    return ((uint64_t)(uint32_t)bodyA << 40) ^ ((uint64_t)(uint32_t)bodyB << 16) ^ (uint64_t)(featureId & 0xFFFFu);
}
inline void tangentBasis(const Vec3& n, Vec3& t1, Vec3& t2) {
    Vec3 ref = std::fabs(n.x) > 0.5773502691896258 ? Vec3(0, 1, 0) : Vec3(1, 0, 0);
    t1 = normalized(cross(n, ref));
    t2 = cross(n, t1);
}
} // namespace

int RigidWorld::addBody(const RigidBody& body) {
    RigidBody b = body;
    if (b.id < 0) b.id = (int)bodies.size();
    bodies.push_back(b);
    return (int)bodies.size() - 1;
}

void RigidWorld::clear() {
    remainder_ = 0;
    bodies.clear();
    manifolds.clear();
    cache_.clear();
    stats = RigidStepStats();
    lastSolverIterations = 0;
    lastSolverResidual = 0.0;
}

void RigidWorld::updateContacts(std::span<const ContactManifold> external) {
    stats = RigidStepStats();
    auto pairs = bodies.size() <= 12 ? broadphaseBruteForce(bodies) : broadphaseSpatialHash(bodies, solver.broadphaseCellSize);
    stats.broadphasePairs = (int)pairs.size();
    manifolds.clear();
    for (const auto& pr : pairs) {
        int i = pr.first, j = pr.second;
        ContactManifold m;
        bool usedEpa = false;
        bool hit = collideShapes(bodies[i].shape, bodies[i].pos, bodies[i].orient,
                                 bodies[j].shape, bodies[j].pos, bodies[j].orient,
                                 m, 8, &usedEpa);
        if (usedEpa) {
            ++stats.epaCalls;
            if (!hit) ++stats.epaFailures;
        }
        if (!hit) continue;
        m.bodyA = i;
        m.bodyB = j;
        manifolds.push_back(m);
    }
    for (const auto& m : external) {
        if (m.count > 0 && m.count <= 8 && m.bodyA != m.bodyB &&
            size_t(m.bodyA) < bodies.size() && size_t(m.bodyB) < bodies.size())
            manifolds.push_back(m);
    }
    for (auto& m : manifolds) {
        int i = m.bodyA, j = m.bodyB;
        m.normal = safeNormalized(m.normal, Vec3(0, 1, 0));
        const RigidBody& A = bodies[i];
        const RigidBody& B = bodies[j];
        int kept = 0;
        for (int k = 0; k < m.count; ++k) {
            ContactPoint& cp = m.points[k];
            cp.rALocal = A.orient.invRotate(cp.pointA - A.pos);
            cp.rBLocal = B.orient.invRotate(cp.pointB - B.pos);
            double pen = -dot(cp.pointB - cp.pointA, m.normal);
            cp.penetration = pen > 0.0 ? pen : 0.0;
            cp.point = (cp.pointA + cp.pointB) * 0.5;
            if (k != kept) m.points[kept] = cp;
            ++kept;
        }
        m.count = kept;
        if (m.count <= 0) continue;
        for (int k = 0; k < m.count; ++k) {
            if (m.points[k].penetration > stats.maxPenetration) stats.maxPenetration = m.points[k].penetration;
        }
        stats.contacts += m.count;
    }
    stats.manifolds = (int)manifolds.size();
}

void RigidWorld::solveVelocities(double dt) {
    lastSolverIterations = 0;
    lastSolverResidual = 0.0;
    if (manifolds.empty() || solver.velocityIterations <= 0) { cache_.clear(); return; }
    const int n = (int)bodies.size();
    std::vector<Mat3> invI(n);
    std::vector<Vec3> omg(n);
    for (int i = 0; i < n; ++i) {
        invI[i] = bodies[i].worldInvInertia();
        omg[i] = invI[i] * bodies[i].angMom;
    }
    auto applyImp = [&](int idx, const Vec3& imp, const Vec3& r) {
        RigidBody& b = bodies[idx];
        if (b.isStatic) return;
        b.linVel += imp * b.invMass;
        Vec3 dL = cross(r, imp);
        b.angMom += dL;
        omg[idx] += invI[idx] * dL;
    };
    auto relVel = [&](int ia, int ib, const Vec3& ra, const Vec3& rb) -> Vec3 {
        Vec3 vA = bodies[ia].linVel + cross(omg[ia], ra);
        Vec3 vB = bodies[ib].linVel + cross(omg[ib], rb);
        return vB - vA;
    };

    // Precompute contact data + warm start
    struct ContactPrep {
        int ia = -1, ib = -1;
        int mi = -1, ci = -1;
        double invNormalMass = 0.0;
        double invTangentMass1 = 0.0, invTangentMass2 = 0.0;
        Vec3 t1, t2;
        Vec3 raMid, rbMid;
    };
    std::vector<ContactPrep> preps;
    preps.reserve((size_t)stats.contacts + 8);

    for (int mi = 0; mi < (int)manifolds.size(); ++mi) {
        ContactManifold& m = manifolds[mi];
        int ia = m.bodyA, ib = m.bodyB;
        RigidBody& A = bodies[ia];
        RigidBody& B = bodies[ib];
        const Vec3 n = m.normal;
        const double e = mixRestitution(A.restitution, B.restitution);
        const double muS = mixFriction(A.staticFriction, B.staticFriction);
        const double muD = mixFriction(A.dynamicFriction, B.dynamicFriction);
        Vec3 t1, t2;
        tangentBasis(n, t1, t2);
        for (int ci = 0; ci < m.count; ++ci) {
            ContactPoint& cp = m.points[ci];
            Vec3 rA = A.orient.rotate(cp.rALocal);
            Vec3 rB = B.orient.rotate(cp.rBLocal);
            Vec3 pA = A.pos + rA;
            Vec3 pB = B.pos + rB;
            Vec3 mid = (pA + pB) * 0.5;
            cp.ra = mid - A.pos;
            cp.rb = mid - B.pos;
            cp.penetration = std::max(0.0, -dot(pB - pA, n));
            // effective masses
            auto effMass = [&](const Vec3& dir) -> double {
                Vec3 raxn = cross(cp.ra, dir);
                Vec3 rbxn = cross(cp.rb, dir);
                double k = A.invMass + B.invMass + dot(raxn, invI[ia] * raxn) + dot(rbxn, invI[ib] * rbxn);
                return k > 1e-30 ? 1.0 / k : 0.0;
            };
            cp.normalMass = effMass(n);
            cp.tangentMass1 = effMass(t1);
            cp.tangentMass2 = effMass(t2);
            cp.effectiveRestitution = e;
            cp.effectiveMuStatic = muS;
            cp.effectiveMuDynamic = muD;
            Vec3 vrel0 = relVel(ia, ib, cp.ra, cp.rb);
            cp.initialVn = dot(vrel0, n);
            // Static/kinetic classification from the pre-force tangential speed captured in
            // step() before gravity was integrated (timestep-independent; see RigidSolverConfig).
            cp.activeMu = cp.preStepTangentialSpeed < solver.frictionVelocityThreshold ? muS : muD;
            cp.restitutionBias = (cp.initialVn < -solver.restitutionVelocityThreshold) ? -e * cp.initialVn : 0.0;
            double pen = cp.penetration;
            double bias = solver.baumgarte * std::max(0.0, pen - solver.penetrationSlop) / dt;
            cp.baumgarteBias = std::min(bias, solver.maxBiasVelocity);
            cp.normalImpulse = 0.0;
            cp.tangentImpulse = Vec3(0, 0, 0);
            ContactPrep pr;
            pr.ia = ia; pr.ib = ib; pr.mi = mi; pr.ci = ci;
            pr.invNormalMass = cp.normalMass;
            pr.invTangentMass1 = cp.tangentMass1;
            pr.invTangentMass2 = cp.tangentMass2;
            pr.t1 = t1; pr.t2 = t2;
            pr.raMid = cp.ra; pr.rbMid = cp.rb;
            preps.push_back(pr);
        }
    }

    // Static/kinetic Coulomb friction selection by an unclamped tangential feasibility
    // pass. Pass 0 classifies contacts from the pre-force tangential speed captured in
    // step() (timestep independent) and then solves the slow contacts with effectively
    // infinite friction (unclamped tangential problem) to measure the friction impulse
    // required for sticking. For each manifold the net required tangential impulse
    // |sum Jt| is compared with the static cone mu_s * sum Jn using a relative tolerance.
    // Manifolds whose required stick friction exceeds the mu_s cone are switched to the
    // kinetic cone mu_k for the final solve. This avoids using the Gauss-Seidel residual
    // velocity (which contains solver/rocking noise) as a slip criterion.
    std::vector<unsigned char> sliding(preps.size(), 0);
    bool anySlow = false;
    for (size_t k = 0; k < preps.size(); ++k) {
        const ContactPoint& cp = manifolds[preps[k].mi].points[preps[k].ci];
        sliding[k] = (cp.preStepTangentialSpeed >= solver.frictionVelocityThreshold) ? 1 : 0;
        if (!sliding[k]) anySlow = true;
    }
    std::vector<Vec3> baseLin(n), baseAngMom(n);
    for (int i = 0; i < n; ++i) {
        baseLin[i] = bodies[i].linVel;
        baseAngMom[i] = bodies[i].angMom;
    }
    const double kFeasibilityMu = 1.0e6; // effectively unclamped tangential test
    std::vector<double> feasJn(preps.size(), 0.0);
    std::vector<Vec3> feasJt(preps.size(), Vec3(0, 0, 0));
    bool haveFeas = false;
    auto resetAndWarmStart = [&](bool feasibilityPass) {
        for (int i = 0; i < n; ++i) {
            bodies[i].linVel = baseLin[i];
            bodies[i].angMom = baseAngMom[i];
            omg[i] = invI[i] * bodies[i].angMom;
        }
        for (size_t k = 0; k < preps.size(); ++k) {
            const ContactPrep& pr = preps[k];
            ContactManifold& m = manifolds[pr.mi];
            ContactPoint& cp = m.points[pr.ci];
            cp.normalImpulse = 0.0;
            cp.tangentImpulse = Vec3(0, 0, 0);
            if (sliding[k]) cp.activeMu = cp.effectiveMuDynamic;
            else if (feasibilityPass) cp.activeMu = (cp.effectiveMuStatic > 0.0 ? kFeasibilityMu : 0.0);
            else cp.activeMu = cp.effectiveMuStatic;
            double jn = 0.0;
            Vec3 jt(0, 0, 0);
            if (!feasibilityPass && haveFeas) {
                jn = feasJn[k];
                jt = feasJt[k];
            } else if (solver.enableWarmStarting && cp.initialVn < 0.0) {
                auto it = cache_.find(contactCacheKey(pr.ia, pr.ib, cp.featureId));
                if (it != cache_.end()) {
                    jn = it->second.jn * solver.warmStartFactor;
                    jt = it->second.jt * solver.warmStartFactor;
                }
            }
            if (jn > 0.0) {
                jt -= m.normal * dot(jt, m.normal);
                double maxF = cp.activeMu * jn;
                double mag = length(jt);
                if (mag > maxF && mag > 1e-30) jt = jt * (maxF / mag);
                cp.normalImpulse = jn;
                cp.tangentImpulse = jt;
                Vec3 P = m.normal * jn + jt;
                applyImp(pr.ib, P, pr.rbMid);
                applyImp(pr.ia, -P, pr.raMid);
            }
        }
    };
    auto runVelocityIterations = [&]() {
        for (int iter = 0; iter < solver.velocityIterations; ++iter) {
            for (const ContactPrep& pr : preps) {
                ContactManifold& m = manifolds[pr.mi];
                ContactPoint& cp = m.points[pr.ci];
                const Vec3 n = m.normal;
                const Vec3& ra = pr.raMid;
                const Vec3& rb = pr.rbMid;

                // --- normal impulse ---
                Vec3 vrel = relVel(pr.ia, pr.ib, ra, rb);
                double vn = dot(vrel, n);
                double target = std::max(cp.restitutionBias, cp.baumgarteBias);
                double dLambda = (target - vn) * pr.invNormalMass;
                double newImpulse = std::max(cp.normalImpulse + dLambda, 0.0);
                double dJ = newImpulse - cp.normalImpulse;
                cp.normalImpulse = newImpulse;
                if (dJ != 0.0) {
                    Vec3 P = n * dJ;
                    applyImp(pr.ib, P, rb);
                    applyImp(pr.ia, -P, ra);
                }

                // --- Coulomb friction clamp to the active cone (mu_active * Jn) ---
                vrel = relVel(pr.ia, pr.ib, ra, rb);
                double dL1 = -dot(vrel, pr.t1) * pr.invTangentMass1;
                double dL2 = -dot(vrel, pr.t2) * pr.invTangentMass2;
                Vec3 trialJt = cp.tangentImpulse + pr.t1 * dL1 + pr.t2 * dL2;
                double magTrial = length(trialJt);
                double maxF = cp.activeMu * cp.normalImpulse;
                Vec3 newJt = trialJt;
                if (magTrial > maxF && magTrial > 1e-30) newJt = trialJt * (maxF / magTrial);
                Vec3 dJt = newJt - cp.tangentImpulse;
                cp.tangentImpulse = newJt;
                if (lengthSq(dJt) > 0.0) {
                    applyImp(pr.ib, dJt, rb);
                    applyImp(pr.ia, -dJt, ra);
                }
            }
        }
    };

    // Relative tolerance for the unclamped tangential demand vs the static cone. The
    // unclamped pass determines tan(theta)/mu_s to ~1e-5 relative accuracy; 5e-5 keeps
    // sub-threshold cases (e.g. 36.4 deg: ratio 0.99635) static and switches above-limit
    // cases (e.g. 36.55 deg: ratio 1.00178) to kinetic on the very first step.
    const double feasibilityTolerance = 5.0e-5;
    int totalVelocityIterations = 0;
    if (anySlow) {
        resetAndWarmStart(true);
        runVelocityIterations();
        totalVelocityIterations += solver.velocityIterations;

        std::vector<Vec3> jtNet(manifolds.size(), Vec3(0, 0, 0));
        std::vector<double> jnSum(manifolds.size(), 0.0);
        std::vector<double> muStaticSum(manifolds.size(), 0.0);
        std::vector<int> slowCount(manifolds.size(), 0);
        for (size_t k = 0; k < preps.size(); ++k) {
            if (sliding[k]) continue;
            const ContactPrep& pr = preps[k];
            const ContactPoint& cp = manifolds[pr.mi].points[pr.ci];
            jtNet[pr.mi] += cp.tangentImpulse;
            jnSum[pr.mi] += cp.normalImpulse;
            muStaticSum[pr.mi] += cp.effectiveMuStatic;
            slowCount[pr.mi] += 1;
        }
        std::vector<unsigned char> manifoldSliding(manifolds.size(), 0);
        for (int mi = 0; mi < (int)manifolds.size(); ++mi) {
            if (slowCount[mi] <= 0) continue;
            double muS = muStaticSum[mi] / (double)slowCount[mi];
            double req = length(jtNet[mi]);
            double cap = muS * jnSum[mi];
            bool infeasible = (muS > 0.0) ? (req > cap * (1.0 + feasibilityTolerance))
                                          : (req > 1e-12);
            if (infeasible) manifoldSliding[mi] = 1;
        }
        for (size_t k = 0; k < preps.size(); ++k) {
            if (!sliding[k] && manifoldSliding[preps[k].mi]) sliding[k] = 1;
        }
        for (size_t k = 0; k < preps.size(); ++k) {
            const ContactPrep& pr = preps[k];
            const ContactPoint& cp = manifolds[pr.mi].points[pr.ci];
            feasJn[k] = cp.normalImpulse;
            feasJt[k] = cp.tangentImpulse;
        }
        haveFeas = true;
    }

    // Final pass with the selected static/kinetic cones.
    resetAndWarmStart(false);
    runVelocityIterations();
    totalVelocityIterations += solver.velocityIterations;

    // Residual + cache update
    double residual = 0.0;
    std::unordered_map<uint64_t, CachedImpulse> newCache;
    newCache.reserve(preps.size() * 2 + 8);
    for (const ContactPrep& pr : preps) {
        ContactManifold& m = manifolds[pr.mi];
        ContactPoint& cp = m.points[pr.ci];
        Vec3 vrel = relVel(pr.ia, pr.ib, pr.raMid, pr.rbMid);
        double vn = dot(vrel, m.normal);
        double target = std::max(cp.restitutionBias, cp.baumgarteBias);
        double res = std::fabs(vn - target);
        if (cp.normalImpulse > 0.0 && res > residual) residual = res;
        CachedImpulse c;
        c.jn = cp.normalImpulse;
        c.jt = cp.tangentImpulse;
        newCache[contactCacheKey(pr.ia, pr.ib, cp.featureId)] = c;
    }
    cache_.swap(newCache);
    lastSolverIterations = totalVelocityIterations;
    lastSolverResidual = residual;
}

void RigidWorld::integrateOrientation(RigidBody& b, double dt) {
    if (b.isStatic) return;
    if (lengthSq(b.angMom) < 1e-36) return;
    auto f = [&](const Quat& q) -> Quat {
        Mat3 R = q.toMat3();
        Mat3 Iw = R * b.invInertiaBody * R.transpose();
        Vec3 w = Iw * b.angMom;
        return Quat(0.0, w.x, w.y, w.z) * q * 0.5;
    };
    Quat q0 = b.orient.normalized();
    Quat k1 = f(q0);
    Quat k2 = f((q0 + k1 * (0.5 * dt)).normalized());
    Quat k3 = f((q0 + k2 * (0.5 * dt)).normalized());
    Quat k4 = f((q0 + k3 * dt).normalized());
    Quat q1 = q0 + (k1 + k2 * 2.0 + k3 * 2.0 + k4) * (dt / 6.0);
    b.orient = q1.normalized();
}

void RigidWorld::integratePositions(double dt) {
    for (RigidBody& b : bodies) {
        if (b.isStatic) continue;
        b.pos += b.linVel * dt;
        integrateOrientation(b, dt);
    }
}

void RigidWorld::solvePositions() {
    if (solver.positionIterations <= 0) return;
    const int n = (int)bodies.size();
    std::vector<Mat3> invI(n);
    for (int i = 0; i < n; ++i) invI[i] = bodies[i].worldInvInertia();
    for (int iter = 0; iter < solver.positionIterations; ++iter) {
        for (ContactManifold& m : manifolds) {
            RigidBody& A = bodies[m.bodyA];
            RigidBody& B = bodies[m.bodyB];
            const Vec3 nrm = m.normal;
            for (int ci = 0; ci < m.count; ++ci) {
                ContactPoint& cp = m.points[ci];
                Vec3 ra = A.orient.rotate(cp.rALocal);
                Vec3 rb = B.orient.rotate(cp.rBLocal);
                Vec3 pA = A.pos + ra;
                Vec3 pB = B.pos + rb;
                double pen = -dot(pB - pA, nrm);
                if (pen <= solver.penetrationSlop) continue;
                double C = std::min(solver.positionCorrection * (pen - solver.penetrationSlop),
                                    solver.maxPositionCorrection);
                Vec3 raxn = cross(ra, nrm);
                Vec3 rbxn = cross(rb, nrm);
                double k = A.invMass + B.invMass + dot(raxn, invI[m.bodyA] * raxn) + dot(rbxn, invI[m.bodyB] * rbxn);
                if (k <= 1e-30) continue;
                double lambda = C / k;
                if (!A.isStatic) {
                    A.pos -= nrm * (A.invMass * lambda);
                    Vec3 dThetaA = (invI[m.bodyA] * raxn) * (-lambda);
                    A.orient = (Quat::fromRotationVector(dThetaA) * A.orient).normalized();
                }
                if (!B.isStatic) {
                    B.pos += nrm * (B.invMass * lambda);
                    Vec3 dThetaB = (invI[m.bodyB] * rbxn) * lambda;
                    B.orient = (Quat::fromRotationVector(dThetaB) * B.orient).normalized();
                }
                // refresh invI for the body we just rotated (small update)
                if (!A.isStatic) invI[m.bodyA] = A.worldInvInertia();
                if (!B.isStatic) invI[m.bodyB] = B.worldInvInertia();
            }
        }
    }
    stats.positionIterations = solver.positionIterations;
}

void RigidWorld::step(std::span<const ContactManifold> external) {
    const double dt = solver.dt;
    if (!(dt > 0) || !std::isfinite(dt)) return;
    updateContacts(external);
    // Capture each contact's tangential velocity at the end of the previous step (before
    // this step's gravity/force integration). Used for timestep-independent static/dynamic
    // friction classification in solveVelocities().
    {
        const int n = (int)bodies.size();
        std::vector<Vec3> omega(n);
        for (int i = 0; i < n; ++i) omega[i] = bodies[i].isStatic ? Vec3(0, 0, 0) : bodies[i].angularVelocity();
        for (ContactManifold& m : manifolds) {
            const RigidBody& A = bodies[m.bodyA];
            const RigidBody& B = bodies[m.bodyB];
            for (int ci = 0; ci < m.count; ++ci) {
                ContactPoint& cp = m.points[ci];
                Vec3 rA = A.orient.rotate(cp.rALocal);
                Vec3 rB = B.orient.rotate(cp.rBLocal);
                Vec3 vA = A.linVel + cross(omega[m.bodyA], rA);
                Vec3 vB = B.linVel + cross(omega[m.bodyB], rB);
                Vec3 vr = vB - vA;
                Vec3 vt = vr - m.normal * dot(vr, m.normal);
                cp.preStepTangentialSpeed = length(vt);
            }
        }
    }
    for (RigidBody& b : bodies) {
        if (b.isStatic) continue;
        Vec3 acc = gravity + b.force * b.invMass;
        b.linVel += acc * dt;
        b.angMom += b.torque * dt;
        if (b.linearDamping > 0.0) b.linVel *= std::exp(-b.linearDamping * dt);
        if (b.angularDamping > 0.0) b.angMom *= std::exp(-b.angularDamping * dt);
        b.force = Vec3(0, 0, 0);
        b.torque = Vec3(0, 0, 0);
    }
    solveVelocities(dt);
    integratePositions(dt);
    if (solver.enablePositionSolver) solvePositions();
    stats.totalKineticEnergy = totalKineticEnergy();
}

int RigidWorld::advance(double timeSeconds) {
    const int steps = consumeTicks(remainder_, timeSeconds, solver.dt, std::numeric_limits<int>::max());
    for (int i = 0; i < steps; ++i) step();
    return steps;
}

Vec3 RigidWorld::totalLinearMomentum() const {
    Vec3 p(0, 0, 0);
    for (const RigidBody& b : bodies) {
        if (!b.isStatic) p += b.linVel * b.mass;
    }
    return p;
}

Vec3 RigidWorld::totalAngularMomentum() const {
    Vec3 L(0, 0, 0);
    for (const RigidBody& b : bodies) {
        if (b.isStatic) continue;
        L += cross(b.pos, b.linVel * b.mass) + b.angMom;
    }
    return L;
}

double RigidWorld::totalKineticEnergy() const {
    double e = 0.0;
    for (const RigidBody& b : bodies) {
        if (!b.isStatic) e += b.kineticEnergy();
    }
    return e;
}

double RigidWorld::totalPotentialEnergy() const {
    double u = 0.0;
    for (const RigidBody& b : bodies) {
        if (!b.isStatic) u += -b.mass * dot(gravity, b.pos);
    }
    return u;
}

double RigidWorld::maxPenetration() const {
    double mp = 0.0;
    for (const ContactManifold& m : manifolds) {
        for (int i = 0; i < m.count; ++i) {
            if (m.points[i].penetration > mp) mp = m.points[i].penetration;
        }
    }
    return mp;
}
// =====================================================================================
// Granular DEM: Hertz-Mindlin contacts, damping, friction, rolling resistance, walls
// =====================================================================================
namespace {
inline uint64_t demPairKey(int i, int j) {
    if (i > j) std::swap(i, j);
    return ((uint64_t)(uint32_t)i << 32) | (uint64_t)(uint32_t)j;
}
inline double clampd(double v, double lo, double hi) {
    return v < lo ? lo : (v > hi ? hi : v);
}
// Tsuji et al. (1992) damping coefficient magnitude beta = -ln(e)/sqrt(ln^2(e)+pi^2)
// (standard DEM damping closure; calibrated against head-on sphere collisions it
// reproduces e to ~1% at e=0.9 and ~5% absolute at e=0.5 because the Hertzian contact
// is only approximately a linear dashpot).
inline double dampingBetaMagnitude(double e) {
    if (e >= 0.999999) return 0.0;
    double le = std::log(e);
    return -le / std::sqrt(le * le + kPi * kPi);
}
} // namespace

int DEMSystem::addParticle(const Vec3& pos, const Vec3& vel, double radius, int materialId) {
    if (materialId < 0 || materialId >= DEM_MATERIAL_COUNT) materialId = DEM_SAND;
    const DEMMaterial& mat = kDEMMaterials[materialId];
    DEMParticle p;
    p.id = (int)particles.size();
    p.materialId = materialId;
    p.pos = pos;
    p.vel = vel;
    p.radius = radius;
    p.mass = mat.densityKgM3 * (4.0 / 3.0) * kPi * radius * radius * radius;
    p.invMass = 1.0 / p.mass;
    p.inertia = 0.4 * p.mass * radius * radius;
    p.invInertia = 1.0 / p.inertia;
    p.restitution = mat.restitution;
    p.friction = mat.friction;
    p.rollingFriction = mat.rollingFriction;
    p.wallFriction = mat.wallFriction;
    p.wallRestitution = mat.wallRestitution;
    p.youngsModulusPa = mat.youngsModulusPa;
    p.poissonRatio = mat.poissonRatio;
    particles.push_back(p);
    return p.id;
}

int DEMSystem::addWall(const Vec3& inwardNormal, double offset, int materialId) {
    if (materialId < 0 || materialId >= DEM_MATERIAL_COUNT) materialId = DEM_SAND;
    const DEMMaterial& mat = kDEMMaterials[materialId];
    DEMWall w;
    w.normal = normalized(inwardNormal);
    w.offset = offset;
    w.restitution = mat.wallRestitution;
    w.friction = mat.wallFriction;
    w.youngsModulusPa = 0.0; // rigid wall
    w.poissonRatio = 0.0;
    walls.push_back(w);
    return (int)walls.size() - 1;
}

void DEMSystem::addBoxWalls(const Vec3& minCorner, const Vec3& maxCorner, int materialId) {
    addWall(Vec3(0, 1, 0), minCorner.y, materialId);
    addWall(Vec3(0, -1, 0), -maxCorner.y, materialId);
    addWall(Vec3(1, 0, 0), minCorner.x, materialId);
    addWall(Vec3(-1, 0, 0), -maxCorner.x, materialId);
    addWall(Vec3(0, 0, 1), minCorner.z, materialId);
    addWall(Vec3(0, 0, -1), -maxCorner.z, materialId);
}

void DEMSystem::clear() {
    remainder_ = 0;
    particles.clear();
    walls.clear();
    contacts.clear();
    tangentialDisp_.clear();
    rolling_.clear();
    rollingTorque_.clear();
    lastCandidatePairs = 0;
    lastContactCount = 0;
    lastNeighborComparisons = 0;
}

long long DEMSystem::buildContactsSpatialHash(std::vector<std::pair<int, int>>& pairs) const {
    const int n = (int)particles.size();
    if (n < 2) return 0;
    double maxR = 0.0;
    for (const DEMParticle& p : particles) maxR = std::max(maxR, p.radius);
    if (maxR <= 0.0) return 0;
    const double cell = 2.0 * maxR * 1.0001;
    const double inv = 1.0 / cell;
    std::unordered_map<uint64_t, std::vector<int>> grid;
    grid.reserve((size_t)n * 2 + 8);
    for (int i = 0; i < n; ++i) {
        const Vec3& p = particles[i].pos;
        int ix = (int)std::floor(p.x * inv);
        int iy = (int)std::floor(p.y * inv);
        int iz = (int)std::floor(p.z * inv);
        grid[cellKey(ix, iy, iz)].push_back(i);
    }
    long long comparisons = 0;
    for (int i = 0; i < n; ++i) {
        const Vec3& p = particles[i].pos;
        int ix = (int)std::floor(p.x * inv);
        int iy = (int)std::floor(p.y * inv);
        int iz = (int)std::floor(p.z * inv);
        for (int dx = -1; dx <= 1; ++dx) {
            for (int dy = -1; dy <= 1; ++dy) {
                for (int dz = -1; dz <= 1; ++dz) {
                    auto it = grid.find(cellKey(ix + dx, iy + dy, iz + dz));
                    if (it == grid.end()) continue;
                    for (int j : it->second) {
                        if (j <= i) continue;
                        ++comparisons; // actual neighbor distance test
                        double sum = particles[i].radius + particles[j].radius;
                        if (lengthSq(particles[j].pos - particles[i].pos) < sum * sum) {
                            pairs.emplace_back(i, j);
                        }
                    }
                }
            }
        }
    }
    return comparisons;
}

long long DEMSystem::buildContactsBruteForce(std::vector<std::pair<int, int>>& pairs) const {
    const int n = (int)particles.size();
    long long comparisons = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            ++comparisons; // all-pairs neighbor comparison
            double sum = particles[i].radius + particles[j].radius;
            if (lengthSq(particles[j].pos - particles[i].pos) < sum * sum) pairs.emplace_back(i, j);
        }
    }
    return comparisons;
}

void DEMSystem::resolveParticleContact(const std::pair<int, int>& pr, double dt,
                                       std::unordered_map<uint64_t, Vec3>& nextDisp) {
    const int i = pr.first, j = pr.second;
    DEMParticle& pi = particles[i];
    DEMParticle& pj = particles[j];
    Vec3 d = pj.pos - pi.pos;
    double dist2 = lengthSq(d);
    double sumR = pi.radius + pj.radius;
    if (dist2 >= sumR * sumR) return;
    double dist = std::sqrt(dist2);
    Vec3 n = dist > 1e-15 ? d / dist : Vec3(1, 0, 0);
    double overlap = sumR - dist;
    double maxOv = config.maxOverlapFraction * sumR;
    if (overlap > maxOv) overlap = maxOv;
    if (overlap <= 0.0) return;

    double nui = pi.poissonRatio, nuj = pj.poissonRatio;
    double Ei = pi.youngsModulusPa * config.modulusScale;
    double Ej = pj.youngsModulusPa * config.modulusScale;
    if (Ei <= 0.0 || Ej <= 0.0) return;
    double invE = (1.0 - nui * nui) / Ei + (1.0 - nuj * nuj) / Ej;
    double Eeff = 1.0 / invE;
    double invG = 2.0 * (2.0 - nui) * (1.0 + nui) / Ei + 2.0 * (2.0 - nuj) * (1.0 + nuj) / Ej;
    double Geff = 1.0 / invG;
    double Reff = pi.radius * pj.radius / sumR;
    double meff = pi.mass * pj.mass / (pi.mass + pj.mass);
    double sqrtR = std::sqrt(Reff);
    double sqrtOv = std::sqrt(overlap);

    // Hertz normal force: Fn_el = (4/3) E* sqrt(R*) delta^(3/2)
    double FnEl = (4.0 / 3.0) * Eeff * sqrtR * overlap * sqrtOv;
    double Sn = 2.0 * Eeff * sqrtR * sqrtOv;
    double e = std::sqrt(clampd(pi.restitution, config.restitutionMin, 1.0) *
                         clampd(pj.restitution, config.restitutionMin, 1.0));
    double betaMag = dampingBetaMagnitude(e);
    double gammaN = 2.0 * std::sqrt(5.0 / 6.0) * betaMag * std::sqrt(Sn * meff);

    Vec3 riVec = n * pi.radius;
    Vec3 rjVec = n * (-pj.radius);
    Vec3 vci = pi.vel + cross(pi.angVel, riVec);
    Vec3 vcj = pj.vel + cross(pj.angVel, rjVec);
    Vec3 vrel = vcj - vci;
    double vn = dot(vrel, n);
    Vec3 vt = vrel - n * vn;
    double Fn = FnEl - gammaN * vn;
    if (Fn < 0.0) Fn = 0.0;

    // Mindlin tangential stiffness / incremental Cundall-Strack spring with damping
    double St = 8.0 * Geff * sqrtR * sqrtOv;
    double gammaT = 2.0 * std::sqrt(5.0 / 6.0) * betaMag * std::sqrt(St * meff);
    uint64_t key = demPairKey(i, j);
    Vec3 disp(0, 0, 0);
    auto it = tangentialDisp_.find(key);
    if (it != tangentialDisp_.end()) disp = it->second;
    disp -= n * dot(disp, n);
    disp += vt * dt;
    Vec3 Ft = disp * (-St) - vt * gammaT;
    double mu = std::sqrt(std::max(0.0, pi.friction) * std::max(0.0, pj.friction));
    double limit = mu * FnEl;
    double ftm = length(Ft);
    if (ftm > limit) {
        if (ftm > 1e-30) Ft = Ft * (limit / ftm);
        else Ft = Vec3(0, 0, 0);
        if (St > 1e-30) disp = (Ft + vt * gammaT) * (-1.0 / St);
    }
    nextDisp[key] = disp;

    Vec3 Ftot = n * Fn + Ft;
    pj.force += Ftot;
    pi.force -= Ftot;
    pi.torque += cross(riVec, -Ftot);
    pj.torque += cross(rjVec, Ftot);

    // Rolling resistance (Zhou et al. 1999): M = -mu_r R* |Fn| w_rel / |w_rel|
    double mur = std::sqrt(std::max(0.0, pi.rollingFriction) * std::max(0.0, pj.rollingFriction)) *
                 config.rollingFrictionScale;
    if (mur > 0.0 && FnEl > 0.0) {
        rolling_.push_back({i,j,mur*Reff*FnEl});
        Vec3 wrel = pj.angVel - pi.angVel;
        double wm = length(wrel);
        if (wm > 1e-12) {
            Vec3 tau = wrel * (-(mur * Reff * FnEl) / wm);
            rollingTorque_[j] += tau;
            rollingTorque_[i] -= tau;
            pj.torque += tau;
            pi.torque -= tau;
        }
    }

    if (config.computeContacts) {
        DEMContact c;
        c.i = i;
        c.j = j;
        c.normal = n;
        c.point = (pi.pos + riVec + pj.pos + rjVec) * 0.5;
        c.overlap = overlap;
        c.normalForce = Fn;
        c.normalElasticForce = FnEl;
        c.tangentialForce = length(Ft);
        contacts.push_back(c);
    }
    ++lastContactCount;
}

void DEMSystem::resolveWallContact(int piIdx, int wi, double dt,
                                   std::unordered_map<uint64_t, Vec3>& nextDisp) {
    DEMParticle& p = particles[piIdx];
    const DEMWall& w = walls[wi];
    const Vec3 n = w.normal;
    double s = dot(n, p.pos) - w.offset;
    double overlap = p.radius - s;
    if (overlap <= 0.0) return;
    if (overlap > 2.0 * p.radius) overlap = 2.0 * p.radius; // safety clamp for deeply tunnelled particles

    double nui = p.poissonRatio;
    double Ei = p.youngsModulusPa * config.modulusScale;
    if (Ei <= 0.0) return;
    double invE = (1.0 - nui * nui) / Ei;
    double invG = 2.0 * (2.0 - nui) * (1.0 + nui) / Ei;
    if (w.youngsModulusPa > 0.0) {
        double Ew = w.youngsModulusPa * config.modulusScale;
        double nuw = w.poissonRatio;
        invE += (1.0 - nuw * nuw) / Ew;
        invG += 2.0 * (2.0 - nuw) * (1.0 + nuw) / Ew;
    }
    double Eeff = 1.0 / invE;
    double Geff = 1.0 / invG;
    double Reff = p.radius;
    double meff = p.mass;
    double sqrtR = std::sqrt(Reff);
    double sqrtOv = std::sqrt(overlap);
    double FnEl = (4.0 / 3.0) * Eeff * sqrtR * overlap * sqrtOv;
    double Sn = 2.0 * Eeff * sqrtR * sqrtOv;
    // Mixed particle-wall properties: geometric mean of the particle's wall material
    // properties (DEMParticle::wallRestitution/wallFriction, initialized from the particle
    // material table and overridable per particle) and the wall's material properties
    // (DEMWall::restitution/friction, initialized from the wall material table). This is the
    // same geometric-mean mixing rule used for particle-particle contacts.
    double eMix = std::sqrt(clampd(p.wallRestitution, config.restitutionMin, 1.0) *
                            clampd(w.restitution, config.restitutionMin, 1.0));
    double e = clampd(eMix, config.restitutionMin, 1.0);
    double betaMag = dampingBetaMagnitude(e);
    double gammaN = 2.0 * std::sqrt(5.0 / 6.0) * betaMag * std::sqrt(Sn * meff);

    Vec3 rc = n * (-p.radius); // from COM to contact point on the particle
    Vec3 vc = p.vel + cross(p.angVel, rc);
    double vn = dot(vc, n);
    Vec3 vt = vc - n * vn;
    double Fn = FnEl - gammaN * vn;
    if (Fn < 0.0) Fn = 0.0;

    double St = 8.0 * Geff * sqrtR * sqrtOv;
    double gammaT = 2.0 * std::sqrt(5.0 / 6.0) * betaMag * std::sqrt(St * meff);
    uint64_t key = (1ull << 63) | ((uint64_t)(uint32_t)piIdx << 32) | (uint64_t)(uint32_t)wi;
    Vec3 disp(0, 0, 0);
    auto it = tangentialDisp_.find(key);
    if (it != tangentialDisp_.end()) disp = it->second;
    disp -= n * dot(disp, n);
    disp += vt * dt;
    Vec3 Ft = disp * (-St) - vt * gammaT;
    double muWall = std::sqrt(std::max(0.0, p.wallFriction) * std::max(0.0, w.friction));
    double limit = muWall * FnEl;
    double ftm = length(Ft);
    if (ftm > limit) {
        if (ftm > 1e-30) Ft = Ft * (limit / ftm);
        else Ft = Vec3(0, 0, 0);
        if (St > 1e-30) disp = (Ft + vt * gammaT) * (-1.0 / St);
    }
    nextDisp[key] = disp;

    Vec3 Ftot = n * Fn + Ft;
    p.force += Ftot;
    p.torque += cross(rc, Ftot);

    double mur = p.rollingFriction * config.rollingFrictionScale;
    if (mur > 0.0 && FnEl > 0.0) {
        rolling_.push_back({piIdx,-1,mur*Reff*FnEl});
        double wm = length(p.angVel);
        if (wm > 1e-12) {
            Vec3 tau = p.angVel * (-(mur * Reff * FnEl) / wm);
            p.torque += tau;
            rollingTorque_[piIdx] += tau;
        }
    }

    if (config.computeContacts) {
        DEMContact c;
        c.i = piIdx;
        c.j = -1;
        c.wall = wi;
        c.normal = n;
        c.point = p.pos + rc;
        c.overlap = overlap;
        c.normalForce = Fn;
        c.normalElasticForce = FnEl;
        c.tangentialForce = length(Ft);
        contacts.push_back(c);
    }
    ++lastContactCount;
}

void DEMSystem::computeForces() {
    rolling_.clear();
    rollingTorque_.assign(particles.size(),Vec3{});
    for (DEMParticle& p : particles) {
        p.force = config.gravity * p.mass;
        p.torque = Vec3(0, 0, 0);
    }
    std::vector<std::pair<int, int>> pairs;
    long long comparisons = 0;
    if (config.useSpatialHash) comparisons = buildContactsSpatialHash(pairs);
    else comparisons = buildContactsBruteForce(pairs);
    lastCandidatePairs = (long long)pairs.size();
    lastNeighborComparisons = comparisons;
    lastContactCount = 0;
    contacts.clear(); // never leave stale contacts when computeContacts == false
    std::unordered_map<uint64_t, Vec3> nextDisp;
    nextDisp.reserve(pairs.size() * 2 + 32);
    for (const auto& pr : pairs) resolveParticleContact(pr, config.dt, nextDisp);
    for (int pi = 0; pi < (int)particles.size(); ++pi) {
        for (int wi = 0; wi < (int)walls.size(); ++wi) {
            resolveWallContact(pi, wi, config.dt, nextDisp);
        }
    }
    tangentialDisp_.swap(nextDisp);
}

void DEMSystem::integrate(double dt) {
    // Preserve instantaneous torque for diagnostics. Integrate rolling separately
    // so even several contacts at once cannot drive relative spin through zero.
    for (size_t i=0; i<particles.size(); ++i) {
        auto& p = particles[i];
        p.vel += p.force * (p.invMass * dt);
        p.angVel += (p.torque-rollingTorque_[i]) * (p.invInertia * dt);
    }
    auto roll = [&](const RollingContact& c) {
        auto& a = particles[c.i];
        auto* b = c.j < 0 ? nullptr : &particles[c.j];
        Vec3 w = a.angVel - (b ? b->angVel : Vec3{});
        double inv = a.invInertia + (b ? b->invInertia : 0);
        double speed = length(w);
        if (speed <= 1e-15 || inv <= 0) return;
        Vec3 impulse = w * std::min(c.limit*0.5*dt/speed,1.0/inv);
        a.angVel -= impulse*a.invInertia;
        if (b) b->angVel += impulse*b->invInertia;
    };
    // Symmetric sweeps limit dependence on the ordering of grains in a stack.
    for (auto& c : rolling_) roll(c);
    for (auto it=rolling_.rbegin(); it!=rolling_.rend(); ++it) roll(*it);
    for (auto& p : particles) {
        if (config.globalDamping > 0.0) {
            double f = std::exp(-config.globalDamping * dt);
            p.vel *= f;
            p.angVel *= f;
        }
        p.pos += p.vel * dt;
        if (lengthSq(p.angVel) > 1e-24) {
            p.orient = (Quat::fromRotationVector(p.angVel * dt) * p.orient).normalized();
        }
    }
}

void DEMSystem::step() {
    computeForces();
    integrate(config.dt);
}

int DEMSystem::advance(double timeSeconds) {
    const int steps = consumeTicks(remainder_, timeSeconds, config.dt, std::numeric_limits<int>::max());
    for (int i = 0; i < steps; ++i) step();
    return steps;
}

double DEMSystem::totalKineticEnergy() const {
    return translationalKineticEnergy() + rotationalKineticEnergy();
}

double DEMSystem::translationalKineticEnergy() const {
    double e = 0.0;
    for (const DEMParticle& p : particles) e += 0.5 * p.mass * dot(p.vel, p.vel);
    return e;
}

double DEMSystem::rotationalKineticEnergy() const {
    double e = 0.0;
    for (const DEMParticle& p : particles) e += 0.5 * p.inertia * dot(p.angVel, p.angVel);
    return e;
}

Vec3 DEMSystem::totalLinearMomentum() const {
    Vec3 mom(0, 0, 0);
    for (const DEMParticle& p : particles) mom += p.vel * p.mass;
    return mom;
}

double DEMSystem::totalMass() const {
    double m = 0.0;
    for (const DEMParticle& p : particles) m += p.mass;
    return m;
}

double DEMSystem::maxParticleSpeed() const {
    double s = 0.0;
    for (const DEMParticle& p : particles) s = std::max(s, length(p.vel));
    return s;
}

double DEMSystem::rayleighTimeStep() const {
    double best = std::numeric_limits<double>::infinity();
    for (const DEMParticle& p : particles) {
        double E = p.youngsModulusPa * config.modulusScale;
        if (E <= 0.0) continue;
        double rho = kDEMMaterials[p.materialId].densityKgM3;
        double G = E / (2.0 * (1.0 + p.poissonRatio));
        if (G <= 0.0) continue;
        double tR = kPi * p.radius * std::sqrt(rho / G) / (0.1631 * p.poissonRatio + 0.8766);
        if (tR < best) best = tR;
    }
    return std::isfinite(best) ? best : 0.0;
}

double DEMSystem::recommendedTimeStep(double safetyFactor) const {
    return safetyFactor * rayleighTimeStep();
}

} // namespace tl::phys::rd
