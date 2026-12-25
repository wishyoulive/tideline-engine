// Verification suite for rigid-body + granular DEM module (rigid_dem.h/.cpp).
// Every check compares against an analytic result, a conservation law, or a measured
// reference value; all numeric outputs are printed for inspection.
#include "physics/engine/rigid_dem.h"
#include <cstdio>
#include <cstdarg>
#include <cmath>
#include <cstring>
#include <vector>
#include <algorithm>
#include <chrono>

using namespace tl::phys::rd;

static int passes = 0;
static int fails = 0;
static void ck(bool ok, const char* name, const char* detail = "") {
    printf("[%s] %s%s%s\n", ok ? "PASS" : "FAIL", name, detail[0] ? " | " : "", detail);
    if (ok) ++passes; else ++fails;
}
static void pr(const char* fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    vprintf(fmt, ap);
    va_end(ap);
}
static bool rel(double a, double b, double tol) {
    return std::fabs(a - b) <= std::fabs(b) * tol + 1e-15;
}
static double clampT(double v, double lo, double hi) { return v < lo ? lo : (v > hi ? hi : v); }

struct Rng {
    uint64_t s = 0x123456789ABCDEF0ULL;
    uint64_t next() {
        s = s * 6364136223846793005ULL + 1442695040888963407ULL;
        return s;
    }
    double uni() { return (double)(next() >> 11) * (1.0 / 9007199254740992.0); }
    double range(double a, double b) { return a + (b - a) * uni(); }
};
static Quat randomQuat(Rng& r) {
    return Quat(r.range(-1, 1), r.range(-1, 1), r.range(-1, 1), r.range(-1, 1)).normalized();
}

static double analyticSphereBoxGap(const Vec3& boxPos, const Quat& boxRot, const Vec3& half,
                                   const Vec3& sc, double r) {
    Vec3 l = boxRot.invRotate(sc - boxPos);
    Vec3 c(clampT(l.x, -half.x, half.x), clampT(l.y, -half.y, half.y), clampT(l.z, -half.z, half.z));
    return length(l - c) - r;
}

int main() {
    // =================================================================================
    // 1. Material tables, shape mass properties, convex hull inertia
    // =================================================================================
    {
        int n = 0;
        const RigidMaterial* mt = rigidMaterialTable(n);
        ck(n == RIGID_MATERIAL_COUNT, "rigid_material_table_count", "");
        ck(rigidMaterialIndex("steel") == RIGID_STEEL, "rigid_material_lookup", "");
        ck(rigidMaterialIndex("granite") == RIGID_GRANITE, "rigid_material_lookup_rock", "");
        ck(std::fabs(mt[RIGID_STEEL].densityKgM3 - 7870.0) < 1e-9 &&
           std::fabs(mt[RIGID_STEEL].youngsModulusPa - 205e9) < 1e6, "steel_material_constants", "");
        ck(std::fabs(mt[RIGID_SAND].densityKgM3 - 2650.0) < 1e-9, "sand_density_2650", "");
        int dn = 0;
        const DEMMaterial* dm = demMaterialTable(dn);
        ck(dn == DEM_MATERIAL_COUNT && demMaterialIndex("sand") == DEM_SAND, "dem_material_table", "");
        ck(std::fabs(dm[DEM_SAND].densityKgM3 - 2650.0) < 1e-9 &&
           std::fabs(dm[DEM_SAND].friction - 0.55) < 1e-12, "dem_sand_constants", "");
        pr("[mat] steel rho=%.0f E=%.3e mu_s=%.2f mu_k=%.2f e=%.2f | sand rho=%.0f mu=%.2f\n",
           mt[RIGID_STEEL].densityKgM3, mt[RIGID_STEEL].youngsModulusPa,
           mt[RIGID_STEEL].staticFriction, mt[RIGID_STEEL].dynamicFriction,
           mt[RIGID_STEEL].restitution, mt[RIGID_SAND].densityKgM3, mt[RIGID_SAND].staticFriction);

        Shape sph = Shape::sphere(0.5);
        double m = 2.0;
        Mat3 Is = sph.inertiaForMass(m);
        double Iexp = 0.4 * m * 0.25;
        ck(rel(Is.m[0][0], Iexp, 1e-12) && rel(Is.m[1][1], Iexp, 1e-12), "sphere_inertia", "");
        Shape bx = Shape::box(Vec3(0.3, 0.2, 0.1));
        Mat3 Ib = bx.inertiaForMass(m);
        ck(rel(Ib.m[0][0], m * (0.04 + 0.01) / 3.0, 1e-12) &&
           rel(Ib.m[1][1], m * (0.09 + 0.01) / 3.0, 1e-12) &&
           rel(Ib.m[2][2], m * (0.09 + 0.04) / 3.0, 1e-12), "box_inertia", "");
        // capsule: h -> 0 must reduce to a sphere (2/5 m r^2)
        Shape cap0 = Shape::capsule(0.25, 0.25);
        Mat3 Ic0 = cap0.inertiaForMass(m);
        ck(rel(Ic0.m[0][0], 0.4 * m * 0.0625, 1e-12) && rel(Ic0.m[1][1], 0.4 * m * 0.0625, 1e-12),
           "capsule_sphere_limit_inertia", "");
        Shape cap = Shape::capsule(0.1, 0.4); // r=0.1, halfHeight=0.3
        Mat3 Ic = cap.inertiaForMass(m);
        double r = 0.1, h = 0.3;
        double Vc = kPi * r * r * 2 * h, Vs = 4.0 / 3.0 * kPi * r * r * r;
        double mc = m * Vc / (Vc + Vs), ms = m - mc;
        double Iyy = 0.5 * mc * r * r + 0.4 * ms * r * r;
        double Ixx = mc * (3 * r * r + 4 * h * h) / 12.0 + ms * ((83.0 / 320.0) * r * r + (h + 0.375 * r) * (h + 0.375 * r));
        ck(rel(Ic.m[0][0], Ixx, 1e-12) && rel(Ic.m[1][1], Iyy, 1e-12), "capsule_inertia_cylinder_hemispheres", "");

        // convex hull cube from 8 vertices + 12 triangles must reproduce the box properties
        double hc = 0.5;
        std::vector<Vec3> verts = {
            {-hc, -hc, -hc}, {hc, -hc, -hc}, {hc, hc, -hc}, {-hc, hc, -hc},
            {-hc, -hc, hc}, {hc, -hc, hc}, {hc, hc, hc}, {-hc, hc, hc}};
        std::vector<uint32_t> tris = {
            0, 2, 1, 0, 3, 2,   // -z
            4, 5, 6, 4, 6, 7,   // +z
            0, 1, 5, 0, 5, 4,   // -y
            3, 7, 6, 3, 6, 2,   // +y
            0, 4, 7, 0, 7, 3,   // -x
            1, 2, 6, 1, 6, 5};  // +x
        Shape hull = Shape::convexHull(verts, tris);
        double hullVol = hull.volume();
        Mat3 Ih = hull.inertiaForMass(1.0);
        double IboxUnit = (2.0 / 3.0) * hc * hc;
        char buf[256];
        snprintf(buf, sizeof(buf), "vol=%.9f (expect 1) Ixx=%.9f (expect %.9f)",
                 hullVol, Ih.m[0][0], IboxUnit);
        ck(rel(hullVol, 1.0, 1e-9) && rel(Ih.m[0][0], IboxUnit, 1e-9) &&
           rel(Ih.m[1][1], IboxUnit, 1e-9) && rel(Ih.m[2][2], IboxUnit, 1e-9) &&
           std::fabs(Ih.m[0][1]) < 1e-12, "convex_hull_cube_mass_properties", buf);
    }

    // =================================================================================
    // 2. GJK / EPA / SAT narrowphase vs analytic
    // =================================================================================
    {
        Shape box = Shape::box(Vec3(1.0, 1.0, 1.0));
        Shape sphere = Shape::sphere(0.5);
        Quat qid = Quat::identity();
        Vec3 pA(0, 0, 0), pB(2.0, 0, 0);
        GJKResult g = gjkDistance(box, pA, qid, sphere, pB, qid);
        char buf[256];
        snprintf(buf, sizeof(buf), "dist=%.9f normal=(%.4f,%.4f,%.4f) pA=(%.4f,%.4f,%.4f) pB=(%.4f,%.4f,%.4f)",
                 g.distance, g.normal.x, g.normal.y, g.normal.z,
                 g.pointA.x, g.pointA.y, g.pointA.z, g.pointB.x, g.pointB.y, g.pointB.z);
        ck(!g.intersecting && rel(g.distance, 0.5, 1e-8) &&
           rel(g.pointA.x, 1.0, 1e-8) && rel(g.pointB.x, 1.5, 1e-8) &&
           rel(g.normal.x, 1.0, 1e-8), "gjk_sphere_box_distance_0.5", buf);

        // rotated sphere-box distance vs analytic local clamp
        Quat qbox = Quat::fromAxisAngle(Vec3(0.2, 0.3, 0.9), 0.6);
        Vec3 boxPos(0.2, -0.1, 0.05);
        Vec3 half(0.5, 1.0, 0.3);
        Shape box2 = Shape::box(half);
        Vec3 sc(2.5, 0.7, 0.4);
        Shape sph2 = Shape::sphere(0.25);
        double gapAnalytic = analyticSphereBoxGap(boxPos, qbox, half, sc, 0.25);
        GJKResult g2 = gjkDistance(box2, boxPos, qbox, sph2, sc, qid);
        snprintf(buf, sizeof(buf), "gjk=%.9f analytic=%.9f", g2.distance, gapAnalytic);
        ck(!g2.intersecting && rel(g2.distance, gapAnalytic, 1e-7), "gjk_rotated_sphere_box_vs_analytic", buf);

        // capsule-capsule distance vs analytic segment distance
        Shape capA = Shape::capsule(0.2, 0.7); // halfHeight 0.5
        Shape capB = Shape::capsule(0.15, 0.5); // halfHeight 0.35
        Quat rotB = Quat::fromAxisAngle(Vec3(0, 0, 1), kPi * 0.5);
        Vec3 cApos(0, 0, 0), cBpos(1.0, 0.1, 0.0);
        Vec3 c1, c2;
        closestPointsSegments(Vec3(0, -0.5, 0), Vec3(0, 0.5, 0),
                              cBpos + rotB.rotate(Vec3(0, -0.35, 0)), cBpos + rotB.rotate(Vec3(0, 0.35, 0)), c1, c2);
        double segGap = length(c2 - c1) - 0.2 - 0.15;
        GJKResult g3 = gjkDistance(capA, cApos, qid, capB, cBpos, rotB);
        snprintf(buf, sizeof(buf), "gjk=%.9f analytic=%.9f", g3.distance, segGap);
        ck(!g3.intersecting && rel(g3.distance, segGap, 1e-7), "gjk_capsule_capsule_vs_analytic", buf);

        // convex hull cube vs sphere distance
        double hc = 0.5;
        std::vector<Vec3> verts = {
            {-hc, -hc, -hc}, {hc, -hc, -hc}, {hc, hc, -hc}, {-hc, hc, -hc},
            {-hc, -hc, hc}, {hc, -hc, hc}, {hc, hc, hc}, {-hc, hc, hc}};
        std::vector<uint32_t> tris = {
            0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4,
            3, 7, 6, 3, 6, 2, 0, 4, 7, 0, 7, 3, 1, 2, 6, 1, 6, 5};
        Shape hull = Shape::convexHull(verts, tris);
        Shape s2 = Shape::sphere(0.2);
        Vec3 hs(1.2, 0.1, 0);
        GJKResult g4 = gjkDistance(hull, Vec3(0, 0, 0), qid, s2, hs, qid);
        snprintf(buf, sizeof(buf), "gjk_hull_sphere=%.9f analytic=0.5", g4.distance);
        ck(!g4.intersecting && rel(g4.distance, 0.5, 1e-7), "gjk_convex_hull_sphere_distance", buf);

        // EPA sphere-box penetration: box half=1, sphere r=0.5 at (1.2,0,0) -> depth 0.3 along +x
        Shape s3 = Shape::sphere(0.5);
        EPAResult e1 = epaPenetration(box, Vec3(0, 0, 0), qid, s3, Vec3(1.2, 0, 0), qid, 128, 1e-7);
        snprintf(buf, sizeof(buf), "depth=%.8f normal=(%.5f,%.5f,%.5f) iters=%d valid=%d",
                 e1.depth, e1.normal.x, e1.normal.y, e1.normal.z, e1.iterations, (int)e1.valid);
        ck(e1.valid && rel(e1.depth, 0.3, 1e-4) && e1.normal.x > 0.9999, "epa_sphere_box_depth_0.3", buf);

        // rotated sphere-box EPA vs analytic
        Vec3 localC(0.65, 0.05, 0.0); // half.x=0.5, sphere r=0.4 -> overlap 0.25
        Vec3 worldC = boxPos + qbox.rotate(localC);
        Shape s4 = Shape::sphere(0.4);
        EPAResult e2 = epaPenetration(box2, boxPos, qbox, s4, worldC, qid, 128, 1e-7);
        Vec3 nExpected = qbox.rotate(Vec3(1, 0, 0));
        snprintf(buf, sizeof(buf), "depth=%.8f (analytic 0.25) dot(n,expected)=%.6f",
                 e2.depth, dot(e2.normal, nExpected));
        ck(e2.valid && rel(e2.depth, 0.25, 1e-3) && dot(e2.normal, nExpected) > 0.999, "epa_rotated_sphere_box", buf);

        // EPA box-box vs SAT overlap (random overlapping OBB pairs)
        Rng rng;
        double maxDepthErr = 0.0, minNormalDot = 1.0;
        int tested = 0;
        for (int it = 0; it < 25; ++it) {
            Vec3 hA(rng.range(0.2, 0.7), rng.range(0.2, 0.7), rng.range(0.2, 0.7));
            Vec3 hB(rng.range(0.2, 0.7), rng.range(0.2, 0.7), rng.range(0.2, 0.7));
            Quat qA = randomQuat(rng), qB = randomQuat(rng);
            Vec3 posA(rng.range(-0.5, 0.5), rng.range(-0.5, 0.5), rng.range(-0.5, 0.5));
            Vec3 posB = posA + Vec3(rng.range(-0.25, 0.25), rng.range(-0.25, 0.25), rng.range(-0.25, 0.25));
            Shape bA = Shape::box(hA), bB = Shape::box(hB);
            SATResult sat = satBoxBox(posA, qA, hA, posB, qB, hB);
            if (sat.separated || sat.overlap < 0.01) continue;
            EPAResult e = epaPenetration(bA, posA, qA, bB, posB, qB, 160, 1e-8);
            if (!e.valid) continue;
            double err = std::fabs(e.depth - sat.minOverlap);
            maxDepthErr = std::max(maxDepthErr, err);
            double nd = dot(e.normal, sat.minNormal);
            if (nd < 0) nd = -nd;
            minNormalDot = std::min(minNormalDot, nd);
            ++tested;
        }
        snprintf(buf, sizeof(buf), "tested=%d maxDepthErr=%.2e minNormalDot=%.6f", tested, maxDepthErr, minNormalDot);
        ck(tested >= 15 && maxDepthErr < 5e-4 && minNormalDot > 0.995, "epa_box_box_vs_sat_overlap", buf);

        // EPA hull-box overlap (cube hull half 0.5 vs box half 0.5 at x=0.8 -> depth 0.2)
        Shape boxHalf = Shape::box(Vec3(0.5, 0.5, 0.5));
        EPAResult e3 = epaPenetration(hull, Vec3(0, 0, 0), qid, boxHalf, Vec3(0.8, 0, 0), qid, 128, 1e-8);
        snprintf(buf, sizeof(buf), "depth=%.8f normal.x=%.6f", e3.depth, e3.normal.x);
        ck(e3.valid && rel(e3.depth, 0.2, 1e-5) && e3.normal.x > 0.9999, "epa_convex_hull_box_depth", buf);

        // SAT separation vs GJK distance for random separated OBB pairs:
        // 15-axis SAT gap is a lower bound on the Euclidean distance (equal unless the
        // closest features are vertex-vertex / vertex-edge, where the distance direction
        // is not among the 15 axes).
        int sepTested = 0;
        double maxViolation = 0.0, maxGapDiff = 0.0;
        for (int it = 0; it < 200 && sepTested < 30; ++it) {
            Vec3 hA(rng.range(0.2, 0.8), rng.range(0.2, 0.8), rng.range(0.2, 0.8));
            Vec3 hB(rng.range(0.2, 0.8), rng.range(0.2, 0.8), rng.range(0.2, 0.8));
            Quat qA = randomQuat(rng), qB = randomQuat(rng);
            Vec3 posA(0, 0, 0);
            Vec3 posB(rng.range(-2.5, 2.5), rng.range(-2.5, 2.5), rng.range(-2.5, 2.5));
            SATResult sat = satBoxBox(posA, qA, hA, posB, qB, hB);
            if (!sat.separated || sat.overlap > -0.02) continue;
            Shape bA = Shape::box(hA), bB = Shape::box(hB);
            GJKResult gs = gjkDistance(bA, posA, qA, bB, posB, qB, 96, 1e-12);
            if (gs.intersecting) continue;
            double gap = -sat.overlap;
            // SAT gap must never exceed true distance
            maxViolation = std::max(maxViolation, gap - gs.distance);
            maxGapDiff = std::max(maxGapDiff, gs.distance - gap);
            ++sepTested;
        }
        snprintf(buf, sizeof(buf), "tested=%d max(satGap-gjk)=%.2e max(gjk-satGap)=%.3f", sepTested, maxViolation, maxGapDiff);
        ck(sepTested >= 25 && maxViolation < 1e-6 && maxGapDiff > 1e-3, "sat_gap_is_lower_bound_on_gjk_distance", buf);

        // face-axis separation: aligned boxes separated along a face normal => SAT gap == GJK distance
        {
            Quat qA = randomQuat(rng);
            Quat qB = qA;
            Vec3 hA(0.4, 0.3, 0.2), hB(0.25, 0.5, 0.35);
            Vec3 nrm = qA.rotate(Vec3(1, 0, 0));
            Vec3 posA(0.3, -0.2, 0.4);
            // tangential offset small enough that y/z projections still overlap
            Vec3 posB = posA + nrm * (hA.x + hB.x + 0.17) + qA.rotate(Vec3(0.05, -0.03, 0.02));
            SATResult sat = satBoxBox(posA, qA, hA, posB, qB, hB);
            Shape bA = Shape::box(hA), bB = Shape::box(hB);
            GJKResult gs = gjkDistance(bA, posA, qA, bB, posB, qB, 96, 1e-12);
            double err = std::fabs((-sat.overlap) - gs.distance);
            snprintf(buf, sizeof(buf), "satGap=%.9f gjkDist=%.9f err=%.2e normalDot=%.9f",
                     -sat.overlap, gs.distance, err, dot(sat.normal, gs.normal));
            ck(sat.separated && err < 1e-6 && dot(sat.normal, gs.normal) > 0.999999,
               "sat_face_separation_equals_gjk_distance", buf);
        }

        // collideShapes analytic sphere-box and box-box manifold
        ContactManifold m;
        bool hit = collideShapes(box, Vec3(0, 0, 0), qid, s3, Vec3(1.2, 0, 0), qid, m);
        ck(hit && m.count == 1 && rel(m.points[0].penetration, 0.3, 1e-9) &&
           rel(m.normal.x, 1.0, 1e-9) && rel(m.points[0].pointA.x, 1.0, 1e-9) &&
           rel(m.points[0].pointB.x, 0.7, 1e-9), "collide_shapes_sphere_box_analytic", "");

        Shape cubeA = Shape::box(Vec3(0.5, 0.5, 0.5));
        Shape cubeB = Shape::box(Vec3(0.5, 0.5, 0.5));
        ContactManifold mb;
        hit = collideShapes(cubeA, Vec3(0, 0, 0), qid, cubeB, Vec3(0.95, 0, 0), qid, mb);
        double maxPen = 0.0;
        for (int i = 0; i < mb.count; ++i) maxPen = std::max(maxPen, mb.points[i].penetration);
        snprintf(buf, sizeof(buf), "manifold points=%d maxPen=%.6f normal.x=%.3f", mb.count, maxPen, mb.normal.x);
        ck(hit && mb.count == 4 && rel(maxPen, 0.05, 1e-9) && rel(mb.normal.x, 1.0, 1e-9), "box_box_sat_manifold_4points", buf);

        // ---- stats.epaCalls counts actual EPA invocations, not generic convex-pair attempts ----
        {
            auto makeHullCube = [](double h) {
                double c = h;
                std::vector<Vec3> v = {
                    {-c, -c, -c}, {c, -c, -c}, {c, c, -c}, {-c, c, -c},
                    {-c, -c, c}, {c, -c, c}, {c, c, c}, {-c, c, c}};
                std::vector<uint32_t> t = {
                    0, 2, 1, 0, 3, 2, 4, 5, 6, 4, 6, 7, 0, 1, 5, 0, 5, 4,
                    3, 7, 6, 3, 6, 2, 0, 4, 7, 0, 7, 3, 1, 2, 6, 1, 6, 5};
                return Shape::convexHull(v, t);
            };
            RigidWorld w;
            w.gravity = Vec3(0, 0, 0);
            w.solver.broadphaseCellSize = 1.0;
            RigidBody A = makeStaticBody(makeHullCube(0.3), RIGID_STEEL);
            A.orient = Quat::fromAxisAngle(Vec3(0, 0, 1), kPi * 0.25);
            RigidBody B = makeDynamicBody(makeHullCube(0.2), RIGID_STEEL, 1.0);
            B.pos = Vec3(0.5, 0.5, 0.0); // AABBs overlap (broadphase pair), actual hulls separated
            w.addBody(A);
            w.addBody(B);
            w.updateContacts();
            int sepPairs = w.stats.broadphasePairs;
            int sepCalls = w.stats.epaCalls;
            int sepFailures = w.stats.epaFailures;
            bool sepEmpty = w.manifolds.empty();
            w.bodies[1].pos = Vec3(0.1, 0.1, 0.0); // hulls overlap -> GJK intersects, EPA runs
            w.updateContacts();
            int ovCalls = w.stats.epaCalls;
            int ovFailures = w.stats.epaFailures;
            int ovManifolds = w.stats.manifolds;
            int ovContacts = w.stats.contacts;
            snprintf(buf, sizeof(buf),
                     "separated: pairs=%d epaCalls=%d manifoldsEmpty=%d | overlap: epaCalls=%d failures=%d manifolds=%d contacts=%d",
                     sepPairs, sepCalls, (int)sepEmpty, ovCalls, ovFailures, ovManifolds, ovContacts);
            ck(sepPairs == 1 && sepCalls == 0 && sepFailures == 0 && sepEmpty &&
               ovCalls == 1 && ovFailures == 0 && ovManifolds == 1 && ovContacts == 1,
               "epa_calls_counts_only_actual_epa_invocations", buf);
        }
    }

    // =================================================================================
    // 3. Broadphase consistency (brute force == sweep-and-prune == spatial hash)
    // =================================================================================
    {
        Rng rng;
        std::vector<RigidBody> bodies;
        for (int i = 0; i < 45; ++i) {
            Shape s;
            int k = i % 3;
            if (k == 0) s = Shape::sphere(rng.range(0.2, 0.6));
            else if (k == 1) s = Shape::box(Vec3(rng.range(0.2, 0.7), rng.range(0.2, 0.7), rng.range(0.2, 0.7)));
            else s = Shape::capsule(rng.range(0.15, 0.4), rng.range(0.4, 0.9));
            RigidBody b = makeDynamicBody(s, RIGID_STEEL, 1.0);
            b.pos = Vec3(rng.range(-3, 3), rng.range(-3, 3), rng.range(-3, 3));
            b.orient = randomQuat(rng);
            bodies.push_back(b);
        }
        // large static ground slab to exercise the "large object" spatial-hash path
        RigidBody ground = makeStaticBody(Shape::box(Vec3(20.0, 0.5, 20.0)), RIGID_CONCRETE);
        ground.pos = Vec3(0, -4.0, 0);
        bodies.push_back(ground);
        // static-static pair must be excluded
        RigidBody ground2 = makeStaticBody(Shape::box(Vec3(20.0, 0.5, 20.0)), RIGID_CONCRETE);
        ground2.pos = Vec3(0, -8.0, 0);
        bodies.push_back(ground2);

        auto p1 = broadphaseBruteForce(bodies);
        auto p2 = broadphaseSweepAndPrune(bodies);
        auto p3 = broadphaseSpatialHash(bodies, 1.0);
        auto p4 = broadphaseSpatialHash(bodies, 2.7);
        char buf[256];
        snprintf(buf, sizeof(buf), "pairs brute=%zu sap=%zu hash1=%zu hash2.7=%zu",
                 p1.size(), p2.size(), p3.size(), p4.size());
        ck(p1 == p2 && p1 == p3 && p1 == p4 && !p1.empty(), "broadphase_three_implementations_agree", buf);
    }

    // =================================================================================
    // 4. Rigid impacts: momentum, angular momentum, restitution, friction
    // =================================================================================
    {
        // ---- (a) elastic head-on collision: conservation + analytic 1-D restitution ----
        RigidWorld w;
        w.gravity = Vec3(0, 0, 0);
        w.solver.dt = 1.0 / 2000.0;
        w.solver.baumgarte = 0.0;
        w.solver.enablePositionSolver = false;
        RigidBody b1 = makeDynamicBody(Shape::sphere(0.2), RIGID_STEEL);
        RigidBody b2 = makeDynamicBody(Shape::sphere(0.3), RIGID_ALUMINUM);
        b1.pos = Vec3(-1.0, 0, 0); b1.linVel = Vec3(2.0, 0, 0);
        b2.pos = Vec3(1.0, 0, 0); b2.linVel = Vec3(-1.0, 0, 0);
        b1.restitution = 1.0; b2.restitution = 1.0;
        b1.staticFriction = b1.dynamicFriction = 0.0;
        b2.staticFriction = b2.dynamicFriction = 0.0;
        w.addBody(b1);
        w.addBody(b2);
        double m1 = b1.mass, m2 = b2.mass;
        Vec3 P0 = w.totalLinearMomentum(), L0 = w.totalAngularMomentum();
        double E0 = w.totalKineticEnergy();
        w.advance(0.75);
        Vec3 P1 = w.totalLinearMomentum(), L1 = w.totalAngularMomentum();
        double E1 = w.totalKineticEnergy();
        double v1exp = ((m1 - m2) * 2.0 + 2.0 * m2 * (-1.0)) / (m1 + m2);
        double v2exp = (2.0 * m1 * 2.0 + (m2 - m1) * (-1.0)) / (m1 + m2);
        char buf[300];
        snprintf(buf, sizeof(buf), "|P1-P0|=%.3e rel=%.3e |L1-L0|=%.3e (|P0|=%.3f)",
                 length(P1 - P0), length(P1 - P0) / length(P0), length(L1 - L0), length(P0));
        ck(rel(length(P1), length(P0), 1e-9) && length(L1 - L0) < 1e-8,
           "elastic_collision_momentum_conserved", buf);
        ck(rel(E1, E0, 1e-5), "elastic_collision_energy_conserved", "");
        snprintf(buf, sizeof(buf), "v1=%.6f exp=%.6f v2=%.6f exp=%.6f", w.bodies[0].linVel.x, v1exp,
                 w.bodies[1].linVel.x, v2exp);
        ck(std::fabs(w.bodies[0].linVel.x - v1exp) < 2e-3 && std::fabs(w.bodies[1].linVel.x - v2exp) < 2e-3,
           "elastic_1d_analytic_velocities", buf);

        // ---- (b) inelastic off-centre impact with friction: full angular momentum ----
        RigidWorld w2;
        w2.gravity = Vec3(0, 0, 0);
        w2.solver.dt = 1.0 / 2000.0;
        w2.solver.baumgarte = 0.0;
        w2.solver.enablePositionSolver = false;
        RigidBody box = makeDynamicBody(Shape::box(Vec3(0.3, 0.3, 0.3)), RIGID_STEEL);
        box.pos = Vec3(0, 0, 0);
        box.restitution = 0.35;
        box.staticFriction = 0.4;
        box.dynamicFriction = 0.3;
        RigidBody ball = makeDynamicBody(Shape::sphere(0.15), RIGID_STEEL);
        ball.pos = Vec3(1.0, 0.22, 0.05);
        ball.linVel = Vec3(-3.0, 0.5, 0.0);
        ball.restitution = 0.35;
        ball.staticFriction = 0.4;
        ball.dynamicFriction = 0.3;
        w2.addBody(box);
        w2.addBody(ball);
        Vec3 P0b = w2.totalLinearMomentum(), L0b = w2.totalAngularMomentum();
        double E0b = w2.totalKineticEnergy();
        w2.advance(0.75);
        Vec3 P1b = w2.totalLinearMomentum(), L1b = w2.totalAngularMomentum();
        double E1b = w2.totalKineticEnergy();
        snprintf(buf, sizeof(buf), "|P drift|=%.2e |L drift|/|L|=%.2e E %.4f->%.4f box|omega|=%.4f",
                 length(P1b - P0b), length(L1b - L0b) / std::max(1e-12, length(L0b)), E0b, E1b,
                 length(w2.bodies[0].angularVelocity()));
        ck(length(P1b - P0b) < 1e-8 && length(L1b - L0b) < 1e-7 * std::max(1.0, length(L0b)),
           "offcentre_impact_momentum_angular_momentum_conserved", buf);
        ck(E1b < E0b * 0.98 && length(w2.bodies[0].angularVelocity()) > 0.01,
           "offcentre_inelastic_energy_lost_and_spin_generated", "");

        // ---- (c) restitution measurement: sphere dropped onto static ground ----
        for (double eTarget : {0.6, 0.9}) {
            RigidWorld wb;
            wb.gravity = Vec3(0, -kG0, 0);
            wb.solver.dt = 1.0 / 2000.0;
            wb.solver.baumgarte = 0.0;
            wb.solver.penetrationSlop = 1e-4;
            wb.solver.restitutionVelocityThreshold = 0.05;
            RigidBody ground = makeStaticBody(Shape::box(Vec3(5.0, 0.5, 5.0)), RIGID_STEEL);
            ground.pos = Vec3(0, -0.5, 0);
            ground.restitution = eTarget;
            ground.staticFriction = ground.dynamicFriction = 0.0;
            RigidBody sp = makeDynamicBody(Shape::sphere(0.1), RIGID_STEEL, 1.0);
            sp.pos = Vec3(0, 0.1 + 1.0, 0);
            sp.restitution = eTarget;
            sp.staticFriction = sp.dynamicFriction = 0.0;
            wb.addBody(ground);
            wb.addBody(sp);
            double vIn = 0.0, vOut = 0.0;
            bool bounced = false;
            for (int s = 0; s < 1600; ++s) {
                wb.step();
                double vy = wb.bodies[1].linVel.y;
                if (vy < 0.0 && !bounced) vIn = std::max(vIn, -vy);
                if (vIn > 0.5 && vy > 0.0) { bounced = true; vOut = std::max(vOut, vy); }
            }
            double eMeas = vIn > 0 ? vOut / vIn : 0.0;
            snprintf(buf, sizeof(buf), "e_target=%.2f v_in=%.4f v_out=%.4f e_meas=%.4f", eTarget, vIn, vOut, eMeas);
            ck(std::fabs(eMeas - eTarget) < 0.015, "restitution_drop_sphere", buf);
        }
        // e = 0 sphere settles on the ground and stops
        {
            RigidWorld wb;
            wb.gravity = Vec3(0, -kG0, 0);
            wb.solver.dt = 1.0 / 1000.0;
            RigidBody ground = makeStaticBody(Shape::box(Vec3(5.0, 0.5, 5.0)), RIGID_STEEL);
            ground.pos = Vec3(0, -0.5, 0);
            ground.restitution = 0.0;
            ground.staticFriction = ground.dynamicFriction = 0.0;
            RigidBody sp = makeDynamicBody(Shape::sphere(0.1), RIGID_STEEL, 1.0);
            sp.pos = Vec3(0, 0.1 + 0.5, 0);
            sp.restitution = 0.0;
            sp.staticFriction = sp.dynamicFriction = 0.0;
            wb.addBody(ground);
            wb.addBody(sp);
            wb.advance(1.0);
            double y = wb.bodies[1].pos.y;
            double speed = length(wb.bodies[1].linVel);
            snprintf(buf, sizeof(buf), "final y=%.5f (expect ~0.1) speed=%.5f", y, speed);
            ck(std::fabs(y - 0.1) < 5e-3 && speed < 0.02, "inelastic_e0_sphere_rests", buf);
        }
    }

    // =================================================================================
    // 5. Gyroscopic torque-free rotation: conservation + stability + Dzhanibekov flip
    // =================================================================================
    {
        Shape boxShape = Shape::box(Vec3(0.4, 0.2, 0.08));
        char buf[300];
        // (a) rotation about minimum inertia axis (stable)
        {
            RigidWorld w;
            w.gravity = Vec3(0, 0, 0);
            w.solver.dt = 1.0 / 240.0;
            RigidBody b = makeDynamicBody(boxShape, RIGID_STEEL, 1.0);
            b.setAngularVelocity(Vec3(10.0, 0.01, 0.02));
            w.addBody(b);
            Vec3 L0 = w.bodies[0].angMom;
            double E0 = w.bodies[0].rotationalEnergy();
            double maxTransverse = 0.0;
            for (int s = 0; s < 1200; ++s) {
                w.step();
                Vec3 om = w.bodies[0].angularVelocity();
                maxTransverse = std::max(maxTransverse, std::sqrt(om.y * om.y + om.z * om.z));
            }
            Vec3 L1 = w.bodies[0].angMom;
            double E1 = w.bodies[0].rotationalEnergy();
            snprintf(buf, sizeof(buf), "|dL|/|L|=%.2e dE/E=%.2e maxTransverse=%.5f rad/s",
                     length(L1 - L0) / length(L0), std::fabs(E1 - E0) / E0, maxTransverse);
            ck(length(L1 - L0) / length(L0) < 1e-10 && std::fabs(E1 - E0) / E0 < 1e-7 && maxTransverse < 0.2,
               "gyroscopic_min_axis_stable", buf);
        }
        // (b) rotation about intermediate inertia axis (unstable: Dzhanibekov effect)
        {
            RigidWorld w;
            w.gravity = Vec3(0, 0, 0);
            w.solver.dt = 1.0 / 240.0;
            RigidBody b = makeDynamicBody(boxShape, RIGID_STEEL, 1.0);
            b.setAngularVelocity(Vec3(0.001, 10.0, 0.001));
            w.addBody(b);
            Vec3 L0 = w.bodies[0].angMom;
            double E0 = w.bodies[0].rotationalEnergy();
            double maxTransverse = 0.0;
            for (int s = 0; s < 1200; ++s) {
                w.step();
                Vec3 om = w.bodies[0].angularVelocity();
                maxTransverse = std::max(maxTransverse, std::sqrt(om.x * om.x + om.z * om.z));
            }
            Vec3 L1 = w.bodies[0].angMom;
            double E1 = w.bodies[0].rotationalEnergy();
            snprintf(buf, sizeof(buf), "|dL|/|L|=%.2e dE/E=%.2e maxTransverse=%.4f rad/s",
                     length(L1 - L0) / length(L0), std::fabs(E1 - E0) / E0, maxTransverse);
            ck(length(L1 - L0) / length(L0) < 1e-10 && std::fabs(E1 - E0) / E0 < 1e-7 && maxTransverse > 1.0,
               "gyroscopic_intermediate_axis_tumbles", buf);
        }
        // (c) full non-diagonal inertia tensor + independent fine-step reference integration
        {
            Vec3 principal(0.02, 0.05, 0.08);
            Mat3 Rr = Quat::fromAxisAngle(normalized(Vec3(1, 2, 3)), 0.7).toMat3();
            Mat3 Ibody = Rr * Mat3::diagonal(principal) * Rr.transpose();
            RigidWorld w;
            w.gravity = Vec3(0, 0, 0);
            w.solver.dt = 1.0 / 240.0;
            RigidBody b = makeDynamicBody(boxShape, RIGID_STEEL, 1.0);
            b.setInertiaTensor(Ibody);
            b.setAngularVelocity(Vec3(0.5, 1.2, -0.8));
            w.addBody(b);
            Vec3 L0 = w.bodies[0].angMom;
            double E0 = w.bodies[0].rotationalEnergy();
            Quat q0 = w.bodies[0].orient;

            // independent fine-step reference (40 substeps, exponential map with constant L)
            Quat qRef = q0;
            double dtRef = w.solver.dt / 40.0;
            for (int s = 0; s < 720; ++s) {
                for (int k = 0; k < 40; ++k) {
                    Mat3 R = qRef.toMat3();
                    Vec3 om = R * (Ibody.inverse() * (R.transpose() * L0));
                    qRef = (Quat::fromRotationVector(om * dtRef) * qRef).normalized();
                }
            }
            w.advance(3.0);
            Vec3 L1 = w.bodies[0].angMom;
            double E1 = w.bodies[0].rotationalEnergy();
            Quat q1 = w.bodies[0].orient;
            double dotq = std::fabs(q1.w * qRef.w + q1.x * qRef.x + q1.y * qRef.y + q1.z * qRef.z);
            dotq = std::min(1.0, dotq);
            double angErr = 2.0 * std::acos(dotq);
            snprintf(buf, sizeof(buf), "|dL|/|L|=%.2e dE/E=%.2e orientation err vs fine ref=%.2e rad",
                     length(L1 - L0) / length(L0), std::fabs(E1 - E0) / E0, angErr);
            ck(length(L1 - L0) / length(L0) < 1e-10 && std::fabs(E1 - E0) / E0 < 1e-6 && angErr < 2e-3,
               "gyroscopic_nondiagonal_inertia_vs_reference", buf);
        }
    }

    // =================================================================================
    // 6. Friction: box on incline static/dynamic threshold (default RigidSolverConfig
    //    dt=1/240, frictionVelocityThreshold=0.02; regression for timestep dependence)
    // =================================================================================
    {
        const double muS = 0.74, muK = 0.57; // steel/steel from material table
        const double thAtan = std::atan(muS) * 180.0 / kPi;
        char buf[400];
        // Uses RigidSolverConfig defaults (dt=1/240, 16 velocity / 6 position iterations,
        // threshold=0.02); only dt is varied by the caller. Box starts resting on the plane.
        auto runIncline = [&](double thetaRad, double dt, double tSim,
                              double& drift, double& vx, double& aMeas) {
            RigidWorld w; // default RigidSolverConfig
            w.solver.dt = dt;
            w.gravity = Vec3(kG0 * std::sin(thetaRad), -kG0 * std::cos(thetaRad), 0.0);
            RigidBody ground = makeStaticBody(Shape::box(Vec3(20.0, 0.5, 20.0)), RIGID_STEEL);
            ground.pos = Vec3(0, -0.5, 0);
            ground.restitution = 0.0;
            RigidBody box = makeDynamicBody(Shape::box(Vec3(0.25, 0.25, 0.25)), RIGID_STEEL, 1.0);
            box.pos = Vec3(0, 0.25, 0);
            box.restitution = 0.0;
            w.addBody(ground);
            w.addBody(box);
            int steps = (int)std::ceil(tSim / dt - 1e-9);
            int segSteps = std::max(1, (int)std::llround(0.2 / dt));
            std::vector<double> ts, vs;
            for (int s = 1; s <= steps; ++s) {
                w.step();
                if (s % segSteps == 0) {
                    ts.push_back(s * dt);
                    vs.push_back(w.bodies[1].linVel.x);
                }
            }
            drift = w.bodies[1].pos.x;
            vx = w.bodies[1].linVel.x;
            aMeas = 0.0;
            if (ts.size() >= 2) {
                size_t m = ts.size();
                double dts = ts[m - 1] - ts[m - 2];
                if (dts > 0.0) aMeas = (vs[m - 1] - vs[m - 2]) / dts;
            }
        };

        // (a) Exact critic regression: steel box on 33.5 deg incline at DEFAULT config.
        // Before the fix: drift 1.461467 m, speed 1.480234 m/s (classified kinetic after
        // one gravity step g*sin(theta)*dt=0.02255 > threshold 0.02). After the fix:
        // static friction holds (drift ~1e-6 m, speed ~0).
        {
            double drift = 0.0, vx = 0.0, aM = 0.0;
            runIncline(33.5 * kPi / 180.0, 1.0 / 240.0, 2.0, drift, vx, aM);
            snprintf(buf, sizeof(buf),
                     "theta=33.50 deg (atan(mu_s)=%.2f deg) dt=1/240 threshold=0.02 drift=%.6f m final v=%.6f m/s",
                     thAtan, drift, vx);
            ck(std::fabs(drift) < 1e-3 && std::fabs(vx) < 1e-3 && std::fabs(aM) < 1e-3,
               "incline_33.5deg_static_holds_default_config", buf);
        }
        // (b) Static hold below atan(mu_s) at two timesteps (35.0 deg, tan=0.700 < 0.74)
        {
            double d1 = 0.0, v1 = 0.0, a1 = 0.0, d2 = 0.0, v2 = 0.0, a2 = 0.0;
            runIncline(35.0 * kPi / 180.0, 1.0 / 240.0, 2.0, d1, v1, a1);
            runIncline(35.0 * kPi / 180.0, 1.0 / 480.0, 2.0, d2, v2, a2);
            snprintf(buf, sizeof(buf),
                     "theta=35.00 deg (< atan(mu_s)=%.2f): dt=1/240 drift=%.6f m v=%.6f m/s | dt=1/480 drift=%.6f m v=%.6f m/s",
                     thAtan, d1, v1, d2, v2);
            ck(std::fabs(d1) < 1e-3 && std::fabs(v1) < 1e-3 && std::fabs(a1) < 1e-3 &&
               std::fabs(d2) < 1e-3 && std::fabs(v2) < 1e-3 && std::fabs(a2) < 1e-3,
               "incline_static_below_atan_mu_s_two_timesteps", buf);
        }
        // (c) Dynamic sliding above atan(mu_s) at default config (40.0 deg, tan=0.839 > 0.74)
        {
            const double th = 40.0 * kPi / 180.0;
            const double aAnal = kG0 * (std::sin(th) - muK * std::cos(th));
            double drift = 0.0, vx = 0.0, aM = 0.0;
            runIncline(th, 1.0 / 240.0, 2.0, drift, vx, aM);
            double vAnal = aAnal * 2.0;
            double xAnal = 0.5 * aAnal * 4.0;
            snprintf(buf, sizeof(buf),
                     "theta=40.00 deg (> %.2f) dt=1/240 a_meas=%.5f a_analytic=%.5f relerr=%.4f%% v=%.5f (a*t=%.5f) drift=%.5f (0.5at^2=%.5f)",
                     thAtan, aM, aAnal, 100.0 * std::fabs(aM - aAnal) / aAnal, vx, vAnal, drift, xAnal);
            ck(std::fabs(aM - aAnal) / aAnal < 0.005 &&
               std::fabs(vx - vAnal) / vAnal < 0.01 &&
               std::fabs(drift - xAnal) / xAnal < 0.01,
               "incline_40deg_sliding_kinetic_acceleration_default_config", buf);
        }
        // (d) Timestep independence above atan(mu_s): 40.0 deg at dt=1/240 and 1/480
        {
            const double th = 40.0 * kPi / 180.0;
            const double aAnal = kG0 * (std::sin(th) - muK * std::cos(th));
            double drift1 = 0.0, vx1 = 0.0, aM1 = 0.0, drift2 = 0.0, vx2 = 0.0, aM2 = 0.0;
            runIncline(th, 1.0 / 240.0, 2.0, drift1, vx1, aM1);
            runIncline(th, 1.0 / 480.0, 2.0, drift2, vx2, aM2);
            double vAnal = aAnal * 2.0;
            snprintf(buf, sizeof(buf),
                     "40 deg: a(1/240)=%.5f a(1/480)=%.5f analytic=%.5f relerrs=%.3f%%/%.3f%% v=%.5f/%.5f (a*t=%.5f)",
                     aM1, aM2, aAnal, 100.0 * std::fabs(aM1 - aAnal) / aAnal,
                     100.0 * std::fabs(aM2 - aAnal) / aAnal, vx1, vx2, vAnal);
            ck(std::fabs(aM1 - aAnal) / aAnal < 0.005 &&
               std::fabs(aM2 - aAnal) / aAnal < 0.005 &&
               std::fabs(aM1 - aM2) / aAnal < 1e-3 &&
               std::fabs(vx1 - vAnal) / vAnal < 0.01 &&
               std::fabs(vx2 - vAnal) / vAnal < 0.01,
               "incline_sliding_dynamic_friction_two_timesteps", buf);
        }
        // (e) Near-limit static hold: 36.4 deg (tan=0.7373 < mu_s=0.74, 0.10 deg below
        // atan(mu_s)=36.5014 deg) for 5 s at default dt=1/240, dt=1/480 and dt=1/120.
        // This is the critic regression that previously broke at t=1.875 s (default dt) and
        // slid to 6.47 m by 5 s; with feasibility-pass classification + warm start it must
        // remain static (drift << 1 mm) at every timestep.
        {
            const double th = 36.4 * kPi / 180.0;
            double d1 = 0.0, v1 = 0.0, a1 = 0.0, d2 = 0.0, v2 = 0.0, a2 = 0.0;
            double d3 = 0.0, v3 = 0.0, a3 = 0.0;
            runIncline(th, 1.0 / 240.0, 5.0, d1, v1, a1);
            runIncline(th, 1.0 / 480.0, 5.0, d2, v2, a2);
            runIncline(th, 1.0 / 120.0, 5.0, d3, v3, a3);
            snprintf(buf, sizeof(buf),
                     "theta=36.40 deg (0.10 deg below atan(mu_s)=%.3f): dt=1/240 drift=%.6f m v=%.6f m/s | dt=1/480 drift=%.6f m v=%.6f m/s | dt=1/120 drift=%.6f m v=%.6f m/s",
                     std::atan(muS) * 180.0 / kPi, d1, v1, d2, v2, d3, v3);
            ck(std::fabs(d1) < 1e-3 && std::fabs(v1) < 1e-3 && std::fabs(a1) < 1e-3 &&
               std::fabs(d2) < 1e-3 && std::fabs(v2) < 1e-3 && std::fabs(a2) < 1e-3 &&
               std::fabs(d3) < 1e-3 && std::fabs(v3) < 1e-3 && std::fabs(a3) < 1e-3,
               "incline_36.4deg_static_holds_5s_two_timesteps", buf);
        }
        // (f) Near-limit sliding finite-time response above atan(mu_s): 36.55 deg (0.05 deg
        // above the limit), 37.0 deg and 40.0 deg. The kinetic cone must be selected from
        // step 1 (no static-limited creep interval), so v(t) = a_k*t at t=2 s to high accuracy.
        {
            const double aTol = 0.005, vTol = 0.005;
            struct NearCase { double deg; double dt; };
            const NearCase cases[3] = {{36.55, 1.0 / 240.0}, {36.55, 1.0 / 480.0}, {37.0, 1.0 / 240.0}};
            bool allOk = true;
            double worstVErr = 0.0, worstAErr = 0.0;
            char details[3][220];
            for (int k = 0; k < 3; ++k) {
                const double th = cases[k].deg * kPi / 180.0;
                const double aK = kG0 * (std::sin(th) - muK * std::cos(th));
                double drift = 0.0, vx = 0.0, aM = 0.0;
                runIncline(th, cases[k].dt, 2.0, drift, vx, aM);
                const double vAnal = aK * 2.0;
                const double vErr = std::fabs(vx - vAnal) / vAnal;
                const double aErr = std::fabs(aM - aK) / aK;
                worstVErr = std::max(worstVErr, vErr);
                worstAErr = std::max(worstAErr, aErr);
                if (!(vErr < vTol && aErr < aTol)) allOk = false;
                snprintf(details[k], sizeof(details[k]),
                         "%.2f deg dt=1/%.0f: v=%.5f (a_k*t=%.5f, err=%.3f%%) a=%.5f (err=%.3f%%)",
                         cases[k].deg, 1.0 / cases[k].dt, vx, vAnal, 100.0 * vErr, aM, 100.0 * aErr);
            }
            snprintf(buf, sizeof(buf), "%s | %s | %s | worst vErr=%.3f%% aErr=%.3f%%",
                     details[0], details[1], details[2], 100.0 * worstVErr, 100.0 * worstAErr);
            ck(allOk, "incline_near_threshold_sliding_finite_time", buf);
        }
    }

    // =================================================================================
    // 7. Box stack: stability, no penetration, at rest
    // =================================================================================
    {
        RigidWorld w;
        w.solver.dt = 1.0 / 240.0;
        w.solver.velocityIterations = 20;
        w.solver.positionIterations = 10;
        w.solver.baumgarte = 0.2;
        w.solver.penetrationSlop = 0.001;
        w.solver.restitutionVelocityThreshold = 0.25;
        w.solver.maxBiasVelocity = 2.0;
        RigidBody ground = makeStaticBody(Shape::box(Vec3(10.0, 0.5, 10.0)), RIGID_STEEL);
        ground.pos = Vec3(0, -0.5, 0);
        ground.restitution = 0.0;
        w.addBody(ground);
        const int N = 5;
        const double h = 0.25;
        for (int i = 0; i < N; ++i) {
            RigidBody b = makeDynamicBody(Shape::box(Vec3(h, h, h)), RIGID_STEEL, 1.0);
            b.pos = Vec3(0.0, h + i * 2.0 * h, 0.0);
            b.restitution = 0.0;
            w.addBody(b);
        }
        w.advance(4.0);
        w.updateContacts();
        double maxPen = w.maxPenetration();
        double maxSpeed = 0.0, maxDrift = 0.0;
        for (int i = 1; i <= N; ++i) {
            maxSpeed = std::max(maxSpeed, length(w.bodies[i].linVel));
            maxDrift = std::max(maxDrift, std::sqrt(w.bodies[i].pos.x * w.bodies[i].pos.x +
                                                      w.bodies[i].pos.z * w.bodies[i].pos.z));
        }
        double topY = w.bodies[N].pos.y;
        double expectedTop = h + (N - 1) * 2.0 * h;
        char buf[300];
        snprintf(buf, sizeof(buf), "maxPen=%.5f m maxSpeed=%.5f m/s maxDrift=%.5f m topY=%.5f (expect %.5f)",
                 maxPen, maxSpeed, maxDrift, topY, expectedTop);
        ck(maxPen < 5e-3 && maxSpeed < 0.02 && maxDrift < 0.02 &&
           std::fabs(topY - expectedTop) < 0.01, "box_stack_stable_no_penetration_at_rest", buf);
    }

    // =================================================================================
    // 8. DEM Hertz-Mindlin: analytic force, scaling, restitution, Coulomb, rolling
    // =================================================================================
    {
        char buf[300];
        // ---- Hertz normal force + delta^(3/2) scaling ----
        {
            DEMSystem sys;
            sys.config.gravity = Vec3(0, 0, 0);
            sys.config.dt = 1e-6;
            sys.config.modulusScale = 1.0;
            sys.addParticle(Vec3(0, 0, 0), Vec3(0, 0, 0), 1e-3, DEM_SAND);
            int j = sys.addParticle(Vec3(2e-3 - 1e-5, 0, 0), Vec3(0, 0, 0), 1e-3, DEM_SAND);
            sys.computeForces();
            double E = 70e9, nu = 0.17;
            double Eeff = 1.0 / (2.0 * (1.0 - nu * nu) / E);
            double Geff = 1.0 / (2.0 * (2.0 * (2.0 - nu) * (1.0 + nu) / E));
            double Reff = 0.5e-3;
            double ov = 1e-5;
            double FnExp = (4.0 / 3.0) * Eeff * std::sqrt(Reff) * std::pow(ov, 1.5);
            (void)Geff;
            snprintf(buf, sizeof(buf), "contacts=%zu Fn=%.9f exp=%.9f rel=%.2e",
                     sys.contacts.size(),
                     sys.contacts.empty() ? 0.0 : sys.contacts[0].normalElasticForce, FnExp,
                     sys.contacts.empty() ? 1.0 : std::fabs(sys.contacts[0].normalElasticForce - FnExp) / FnExp);
            ck(sys.contacts.size() == 1 && rel(sys.contacts[0].normalElasticForce, FnExp, 1e-12) &&
               rel(sys.contacts[0].normalForce, FnExp, 1e-12) &&
               std::fabs(sys.contacts[0].tangentialForce) < 1e-12,
               "dem_hertz_normal_force_analytic", buf);
            // 4x overlap -> 8x force
            sys.particles[j].pos = Vec3(2e-3 - 4e-5, 0, 0);
            sys.computeForces();
            double FnExp4 = (4.0 / 3.0) * Eeff * std::sqrt(Reff) * std::pow(4.0 * ov, 1.5);
            snprintf(buf, sizeof(buf), "Fn(4delta)=%.9f exp=%.9f ratio=%.6f (expect 8)",
                     sys.contacts[0].normalElasticForce, FnExp4, sys.contacts[0].normalElasticForce / FnExp);
            ck(rel(sys.contacts[0].normalElasticForce, FnExp4, 1e-12), "dem_hertz_overlap_3_2_scaling", buf);
            (void)Geff;
        }
        // ---- restitution calibration: head-on collision of two equal spheres ----
        auto measureDEMRestitution = [&](int matId, double eTarget, double modulusScale, double dt) {
            DEMSystem sys;
            sys.config.gravity = Vec3(0, 0, 0);
            sys.config.dt = dt;
            sys.config.modulusScale = modulusScale;
            sys.config.rollingFrictionScale = 0.0;
            int i = sys.addParticle(Vec3(-1.0e-3, 0, 0), Vec3(0.5, 0, 0), 1.0e-3, matId);
            int j = sys.addParticle(Vec3(1.0e-3, 0, 0), Vec3(-0.5, 0, 0), 1.0e-3, matId);
            sys.particles[i].restitution = eTarget;
            sys.particles[j].restitution = eTarget;
            double vApproach = 1.0;
            double minDist = 1e9, relMax = -1e9;
            int steps = (int)(0.004 / dt);
            for (int s = 0; s < steps; ++s) {
                sys.step();
                double relV = sys.particles[j].vel.x - sys.particles[i].vel.x;
                double dist = sys.particles[j].pos.x - sys.particles[i].pos.x;
                minDist = std::min(minDist, dist);
                if (relV > relMax) relMax = relV;
            }
            return std::make_pair(relMax / vApproach, minDist);
        };
        {
            auto rGlass = measureDEMRestitution(DEM_GLASS_BEAD, 0.9, 1e-5, 2e-5);
            snprintf(buf, sizeof(buf), "glass e_target=0.90 e_measured=%.5f minDist=%.3e", rGlass.first, rGlass.second);
            ck(std::fabs(rGlass.first - 0.9) < 0.02 && rGlass.second < 2.0e-3,
               "dem_restitution_glass_bead_0.9", buf);
            auto rSand = measureDEMRestitution(DEM_SAND, 0.5, 1e-5, 2e-5);
            snprintf(buf, sizeof(buf), "sand e_target=0.50 e_measured=%.5f", rSand.first);
            ck(std::fabs(rSand.first - 0.5) < 0.065, "dem_restitution_sand_0.5", buf);
        }
        // ---- Coulomb sliding clamp under tangential relative velocity ----
        {
            DEMSystem sys;
            sys.config.gravity = Vec3(0, 0, 0);
            sys.config.dt = 1e-6;
            sys.config.modulusScale = 1.0;
            int i = sys.addParticle(Vec3(0, 0, 0), Vec3(0, 0, 0), 1e-3, DEM_SAND);
            sys.addParticle(Vec3(2e-3 - 1e-5, 0, 0), Vec3(0, 10.0, 0), 1e-3, DEM_SAND);
            sys.computeForces();
            double FnEl = sys.contacts[0].normalElasticForce;
            double mu = 0.55;
            snprintf(buf, sizeof(buf), "Ft=%.9f limit=mu*Fn=%.9f ratio=%.6f",
                     sys.contacts[0].tangentialForce, mu * FnEl,
                     sys.contacts[0].tangentialForce / (mu * FnEl));
            ck(rel(sys.contacts[0].tangentialForce, mu * FnEl, 1e-9), "dem_coulomb_tangential_clamp", buf);
            (void)i;
        }
        // ---- Mindlin tangential stiffness (small displacement, no sliding) ----
        {
            DEMSystem sys;
            sys.config.gravity = Vec3(0, 0, 0);
            sys.config.dt = 1e-9; // tiny step -> no sliding saturation
            sys.config.modulusScale = 1.0;
            int i = sys.addParticle(Vec3(0, 0, 0), Vec3(0, 0, 0), 1e-3, DEM_SAND);
            int j = sys.addParticle(Vec3(2e-3 - 1e-5, 0, 0), Vec3(0, 1e-3, 0), 1e-3, DEM_SAND);
            sys.computeForces();
            double E = 70e9, nu = 0.17, ov = 1e-5;
            double Geff = 1.0 / (2.0 * (2.0 * (2.0 - nu) * (1.0 + nu) / E));
            double Rstar = 0.5e-3;
            double St = 8.0 * Geff * std::sqrt(Rstar) * std::sqrt(ov);
            double vt = 1e-3, dt = 1e-9;
            double m = sys.particles[i].mass, meff = m * 0.5;
            double beta = -std::log(0.5) / std::sqrt(std::log(0.5) * std::log(0.5) + kPi * kPi);
            double gammaT = 2.0 * std::sqrt(5.0 / 6.0) * beta * std::sqrt(St * meff);
            double FtExp = St * vt * dt + gammaT * vt;
            snprintf(buf, sizeof(buf), "Ft=%.9e expected St*ds+gt*vt=%.9e ratio=%.6f",
                     sys.contacts[0].tangentialForce, FtExp, sys.contacts[0].tangentialForce / FtExp);
            ck(rel(sys.contacts[0].tangentialForce, FtExp, 5e-3), "dem_mindlin_tangential_stiffness", buf);
            (void)i; (void)j;
        }
        // ---- wall Hertz force + rolling resistance torque ----
        {
            DEMSystem sys;
            sys.config.gravity = Vec3(0, 0, 0);
            sys.config.dt = 1e-6;
            sys.config.modulusScale = 1.0;
            sys.addWall(Vec3(0, 1, 0), 0.0, DEM_SAND);
            int i = sys.addParticle(Vec3(0, 1e-3 - 1e-5, 0), Vec3(0, 0, 0), 1e-3, DEM_SAND);
            sys.particles[i].angVel = Vec3(0, 0, 10.0);
            sys.walls[0].friction = 0.0; // isolate rolling-resistance torque
            sys.computeForces();
            double E = 70e9, nu = 0.17, ov = 1e-5, r = 1e-3;
            double EeffWall = E / (1.0 - nu * nu);
            double FnExp = (4.0 / 3.0) * EeffWall * std::sqrt(r) * std::pow(ov, 1.5);
            int dmCount = 0;
            const DEMMaterial* dmTab = demMaterialTable(dmCount);
            double muRoll = dmTab[DEM_SAND].rollingFriction * sys.config.rollingFrictionScale;
            double tauExp = -muRoll * r * FnExp;
            snprintf(buf, sizeof(buf), "Fn=%.9f exp=%.9f tau_z=%.9e exp=%.9e",
                     sys.contacts[0].normalElasticForce, FnExp, sys.particles[i].torque.z, tauExp);
            ck(rel(sys.contacts[0].normalElasticForce, FnExp, 1e-12) &&
               rel(sys.particles[i].torque.z, tauExp, 1e-6),
               "dem_wall_hertz_and_rolling_resistance", buf);
        }
        // ---- mixed particle-wall material: geometric-mean friction and restitution ----
        {
            DEMSystem sys;
            sys.config.gravity = Vec3(0, 0, 0);
            sys.config.dt = 1e-6;
            sys.config.modulusScale = 1.0;
            int wi = sys.addWall(Vec3(0, 1, 0), 0.0, DEM_STEEL); // wall_friction=0.40, wall_restitution=0.60
            int i = sys.addParticle(Vec3(0, 1e-3 - 1e-5, 0), Vec3(10.0, 0.0, 0.0), 1e-3, DEM_SAND);
            // sand particle wall properties: 0.55 friction / 0.50 restitution from table
            sys.computeForces();
            double E = 70e9, nu = 0.17, ov = 1e-5, r = 1e-3;
            double Eeff = E / (1.0 - nu * nu);
            double FnEl = (4.0 / 3.0) * Eeff * std::sqrt(r) * std::pow(ov, 1.5);
            double muMix = std::sqrt(sys.particles[i].wallFriction * sys.walls[wi].friction);
            double muExp = std::sqrt(0.55 * 0.40);
            double Ft = sys.contacts.empty() ? 0.0 : sys.contacts[0].tangentialForce;
            snprintf(buf, sizeof(buf),
                     "sand(wall_mu=%.2f) x steel(wall_mu=%.2f): mu_mix=%.5f exp=%.5f Ft=%.6f lim=%.6f (wall-only=%.6f)",
                     sys.particles[i].wallFriction, sys.walls[wi].friction, muMix, muExp, Ft,
                     muExp * FnEl, 0.40 * FnEl);
            ck(rel(muMix, muExp, 1e-12) &&
               sys.contacts.size() == 1 && rel(sys.contacts[0].normalElasticForce, FnEl, 1e-12) &&
               rel(Ft, muExp * FnEl, 1e-9) && std::fabs(Ft - 0.40 * FnEl) > 0.05 * FnEl,
               "dem_mixed_particle_wall_friction_geometric_mean", buf);
        }
        {
            DEMSystem sys;
            sys.config.gravity = Vec3(0, 0, 0);
            sys.config.dt = 1e-6;
            sys.config.modulusScale = 1.0;
            int wi = sys.addWall(Vec3(0, 1, 0), 0.0, DEM_STEEL); // wall_restitution=0.60
            int i = sys.addParticle(Vec3(0, 1e-3 - 1e-5, 0), Vec3(0.0, -1.0, 0.0), 1e-3, DEM_SAND);
            // sand particle wall_restitution=0.50; normal relative speed vn=-1 m/s (approaching)
            sys.computeForces();
            double E = 70e9, nu = 0.17, ov = 1e-5, r = 1e-3;
            double Eeff = E / (1.0 - nu * nu);
            double FnEl = (4.0 / 3.0) * Eeff * std::sqrt(r) * std::pow(ov, 1.5);
            double Sn = 2.0 * Eeff * std::sqrt(r) * std::sqrt(ov);
            double eMix = std::sqrt(sys.particles[i].wallRestitution * sys.walls[wi].restitution);
            double eExp = std::sqrt(0.50 * 0.60);
            double le = std::log(eMix);
            double beta = -le / std::sqrt(le * le + kPi * kPi);
            double gammaN = 2.0 * std::sqrt(5.0 / 6.0) * beta * std::sqrt(Sn * sys.particles[i].mass);
            double FnExp = FnEl - gammaN * (-1.0);
            double Fn = sys.contacts.empty() ? 0.0 : sys.contacts[0].normalForce;
            double leW = std::log(0.60);
            double betaW = -leW / std::sqrt(leW * leW + kPi * kPi);
            double gammaNW = 2.0 * std::sqrt(5.0 / 6.0) * betaW * std::sqrt(Sn * sys.particles[i].mass);
            double FnWallOnly = FnEl + gammaNW;
            snprintf(buf, sizeof(buf),
                     "sand(wall_e=%.2f) x steel(wall_e=%.2f): e_mix=%.5f exp=%.5f Fn=%.9f exp=%.9f (wall-only=%.9f)",
                     sys.particles[i].wallRestitution, sys.walls[wi].restitution, eMix, eExp, Fn, FnExp, FnWallOnly);
            ck(rel(eMix, eExp, 1e-12) &&
               sys.contacts.size() == 1 && rel(Fn, FnExp, 1e-9) &&
               std::fabs(Fn - FnWallOnly) > 1e-3 * FnExp,
               "dem_mixed_particle_wall_restitution_geometric_mean", buf);
        }
    }

    // =================================================================================
    // 9. DEM spatial hash == brute force; polydisperse settling, KE decay, wall support
    // =================================================================================
    {
        char buf[300];
        Rng rng;
        std::vector<Vec3> pos0, vel0;
        std::vector<double> rad;
        for (int ix = 0; ix < 4; ++ix)
            for (int iy = 0; iy < 4; ++iy)
                for (int iz = 0; iz < 4; ++iz) {
                    double spacing = 2.0e-3;
                    pos0.push_back(Vec3(ix * spacing, iy * spacing, iz * spacing));
                    vel0.push_back(Vec3(rng.range(-0.05, 0.05), rng.range(-0.05, 0.05), rng.range(-0.05, 0.05)));
                    rad.push_back(rng.range(0.95e-3, 1.05e-3));
                }
        auto runDEM = [&](bool useHash, std::vector<long long>& contactCounts, Vec3& P, double& KE) {
            DEMSystem sys;
            sys.config.gravity = Vec3(0, 0, 0);
            sys.config.dt = 1e-5;
            sys.config.modulusScale = 1e-5;
            sys.config.useSpatialHash = useHash;
            sys.config.computeContacts = false;
            for (size_t i = 0; i < pos0.size(); ++i) sys.addParticle(pos0[i], vel0[i], rad[i], DEM_SAND);
            for (int s = 0; s < 8; ++s) {
                sys.step();
                contactCounts.push_back(sys.lastContactCount);
            }
            P = sys.totalLinearMomentum();
            KE = sys.totalKineticEnergy();
            return sys;
        };
        std::vector<long long> cHash, cBrute;
        Vec3 Ph, Pb;
        double KEh, KEb;
        DEMSystem sysHash = runDEM(true, cHash, Ph, KEh);
        DEMSystem sysBrute = runDEM(false, cBrute, Pb, KEb);
        long long sumH = 0, sumB = 0;
        for (auto c : cHash) sumH += c;
        for (auto c : cBrute) sumB += c;
        bool sameCounts = (cHash == cBrute);
        snprintf(buf, sizeof(buf), "contacts hash=%lld brute=%lld samePerStep=%d |P diff|=%.2e KE rel diff=%.2e",
                 sumH, sumB, (int)sameCounts, length(Ph - Pb), std::fabs(KEh - KEb) / std::max(1e-30, KEb));
        ck(sameCounts && sumH > 0 && length(Ph - Pb) < 1e-12 &&
           std::fabs(KEh - KEb) < 1e-9 * std::max(1.0, KEb), "dem_spatial_hash_matches_brute_force", buf);

        // ---- diagnostics: contacts cleared when disabled; actual neighbor comparison counts ----
        {
            DEMSystem ds;
            ds.config.gravity = Vec3(0, 0, 0);
            ds.config.dt = 1e-6;
            ds.config.modulusScale = 1.0;
            ds.config.useSpatialHash = true;
            ds.config.computeContacts = true;
            ds.addParticle(Vec3(0, 0, 0), Vec3(0, 0, 0), 1e-3, DEM_SAND);
            ds.addParticle(Vec3(1.5e-3, 0, 0), Vec3(0, 0, 0), 1e-3, DEM_SAND);
            ds.computeForces();
            bool filled = ds.contacts.size() == 1 && ds.lastContactCount == 1 &&
                          ds.lastCandidatePairs == 1 && ds.lastNeighborComparisons == 1;
            ds.config.computeContacts = false;
            ds.computeForces();
            bool cleared = ds.contacts.empty() && ds.lastContactCount == 1 &&
                           ds.lastCandidatePairs == 1 && ds.lastNeighborComparisons == 1;
            snprintf(buf, sizeof(buf),
                     "filled=%d after computeContacts=false: contacts=%zu lastContact=%lld pairs=%lld comparisons=%lld",
                     (int)filled, ds.contacts.size(), ds.lastContactCount, ds.lastCandidatePairs,
                     ds.lastNeighborComparisons);
            ck(filled && cleared, "dem_contacts_cleared_when_computeContacts_false", buf);
        }
        {
            DEMSystem sB, sH;
            DEMSystem* systems[2] = {&sB, &sH};
            for (DEMSystem* sp : systems) {
                sp->config.gravity = Vec3(0, 0, 0);
                sp->config.dt = 1e-6;
                sp->config.modulusScale = 1.0;
                sp->config.computeContacts = true;
                for (int k = 0; k < 8; ++k)
                    // spacing 2.1 mm: no overlap (radii sum 2.0 mm), but consecutive particles
                    // occupy neighboring 2.0002 mm grid cells -> 7 hash cell-neighbor comparisons
                    sp->addParticle(Vec3(k * 0.0021, 0, 0), Vec3(0, 0, 0), 1e-3, DEM_SAND);
            }
            sB.config.useSpatialHash = false;
            sH.config.useSpatialHash = true;
            sB.computeForces();
            sH.computeForces();
            snprintf(buf, sizeof(buf),
                     "N=8 no overlap: brute comparisons=%lld pairs=%lld contacts=%zu | hash comparisons=%lld pairs=%lld contacts=%zu (all-pairs=28, hash neighbor-cell pairs=7)",
                     sB.lastNeighborComparisons, sB.lastCandidatePairs, sB.contacts.size(),
                     sH.lastNeighborComparisons, sH.lastCandidatePairs, sH.contacts.size());
            ck(sB.lastNeighborComparisons == 28 && sB.lastCandidatePairs == 0 &&
               sB.lastContactCount == 0 && sB.contacts.empty() &&
               sH.lastNeighborComparisons == 7 && sH.lastCandidatePairs == 0 &&
               sH.lastContactCount == 0 && sH.contacts.empty(),
               "dem_neighbor_comparison_count_is_actual", buf);
        }

        // ---- polydisperse drop into a box: settle, KE decay, floor supports weight ----
        DEMSystem sys;
        sys.config.gravity = Vec3(0, -kG0, 0);
        sys.config.dt = 2e-5;
        sys.config.modulusScale = 1e-5;
        sys.config.computeContacts = true;
        sys.addBoxWalls(Vec3(-0.02, 0.0, -0.02), Vec3(0.02, 0.06, 0.02), DEM_SAND);
        Rng rs;
        rs.s = 77;
        int count = 0;
        for (int iy = 0; iy < 4; ++iy)
            for (int ix = 0; ix < 5; ++ix)
                for (int iz = 0; iz < 3; ++iz) {
                    double r = rs.range(0.8e-3, 1.4e-3);
                    Vec3 p(-0.012 + ix * 0.006 + rs.range(-2e-4, 2e-4),
                           0.006 + iy * 0.005 + rs.range(-2e-4, 2e-4),
                           -0.008 + iz * 0.008 + rs.range(-2e-4, 2e-4));
                    sys.addParticle(p, Vec3(0, 0, 0), r, DEM_SAND);
                    ++count;
                }
        double peakKE = 1e-30;
        double floorForceAccum = 0.0;
        int floorSamples = 0;
        int steps = (int)(0.35 / sys.config.dt);
        for (int s = 1; s <= steps; ++s) {
            sys.step();
            peakKE = std::max(peakKE, sys.totalKineticEnergy());
            if (s > steps - 150) {
                double ff = 0.0;
                for (const DEMContact& c : sys.contacts) {
                    if (c.j < 0 && c.wall == 0) ff += c.normalForce;
                }
                floorForceAccum += ff;
                ++floorSamples;
            }
        }
        double finalKE = sys.totalKineticEnergy();
        double maxSpeed = sys.maxParticleSpeed();
        double minYRatio = 1e9;
        bool inBox = true;
        for (const DEMParticle& p : sys.particles) {
            minYRatio = std::min(minYRatio, p.pos.y / p.radius);
            if (p.pos.x < -0.02 - 1e-4 || p.pos.x > 0.02 + 1e-4 ||
                p.pos.z < -0.02 - 1e-4 || p.pos.z > 0.02 + 1e-4 ||
                p.pos.y > 0.06 + 1e-4 || p.pos.y < -1e-4) inBox = false;
        }
        double weight = sys.totalMass() * kG0;
        double avgFloor = floorSamples > 0 ? floorForceAccum / floorSamples : 0.0;
        snprintf(buf, sizeof(buf),
                 "N=%d peakKE=%.3e finalKE=%.3e ratio=%.2e maxSpeed=%.4f minY/r=%.3f floor/mg=%.4f inBox=%d",
                 count, peakKE, finalKE, finalKE / peakKE, maxSpeed, minYRatio, avgFloor / weight, (int)inBox);
        ck(inBox && minYRatio > 0.85 && finalKE < 0.01 * peakKE && maxSpeed < 0.03 &&
           std::fabs(avgFloor / weight - 1.0) < 0.05,
           "dem_polydisperse_drop_settles_ke_decay_weight_support", buf);
    }

    // =================================================================================
    // 10. DEM angle of repose by low-height pouring + kinetic energy decay
    // =================================================================================
    {
        // Polydisperse quartz sand grains poured slowly onto a frictional floor (quasi-2D slab).
        // The heap forms at the material angle of repose; kinetic energy decays to ~0.
        auto runPile = [&](double mu, double roll, int total, double& angleOut, double& angleLeft,
                           double& angleRight, double& peakKE, double& finalKE, double& maxSpeedOut,
                           double& baseWidthOut) {
            DEMSystem sys;
            const double r0 = 0.002;
            const double halfX = 0.16, halfZ = 0.008;
            const double dt = 1.0e-4;
            sys.config.dt = dt;
            sys.config.modulusScale = 1e-5;
            sys.config.gravity = Vec3(0, -kG0, 0);
            sys.config.computeContacts = false;
            sys.addWall(Vec3(0, 1, 0), 0.0, DEM_SAND);
            sys.addWall(Vec3(1, 0, 0), -halfX, DEM_SAND);
            sys.addWall(Vec3(-1, 0, 0), -halfX, DEM_SAND);
            sys.addWall(Vec3(0, 0, 1), -halfZ, DEM_SAND);
            sys.addWall(Vec3(0, 0, -1), -halfZ, DEM_SAND);
            for (int wi = 1; wi < (int)sys.walls.size(); ++wi) sys.walls[wi].friction = 0.0;
            sys.walls[0].friction = mu;
            Rng rr;
            rr.s = 0x1234ABCDULL;
            const int spawnInterval = 40; // steps between grains (4 ms)
            const int ncols = 6;
            int spawned = 0;
            peakKE = 0.0;
            int totalSteps = total * spawnInterval + (int)(0.35 / dt);
            for (int step = 1; step <= totalSteps; ++step) {
                if (spawned < total && (step % spawnInterval) == 0) {
                    int q = spawned;
                    int col = q % ncols;
                    int layer = (q / ncols) % 2;
                    double r = r0 * (0.95 + 0.10 * rr.uni());
                    double x = (col - (ncols - 1) * 0.5) * 0.0047 + rr.range(-0.0004, 0.0004);
                    double z = (layer == 0 ? -1.0 : 1.0) * 0.0022 + rr.range(-0.0002, 0.0002);
                    double y = 0.034 + rr.range(-0.001, 0.001); // low pour height (few grain diameters)
                    int idx = sys.addParticle(Vec3(x, y, z), Vec3(0, -0.05, 0), r, DEM_SAND);
                    sys.particles[idx].friction = mu;
                    sys.particles[idx].rollingFriction = roll;
                    sys.particles[idx].wallFriction = mu;
                    ++spawned;
                }
                sys.step();
                if (step % 10 == 0) peakKE = std::max(peakKE, sys.totalKineticEnergy());
            }
            finalKE = sys.totalKineticEnergy();
            maxSpeedOut = sys.maxParticleSpeed();
            const double binW = 4.0 * r0;
            const int nb = 120;
            const double x0 = -0.20;
            std::vector<double> h(nb, 0.0);
            for (const DEMParticle& p : sys.particles) {
                int bi = (int)std::floor((p.pos.x - x0) / binW);
                if (bi >= 0 && bi < nb) h[bi] = std::max(h[bi], p.pos.y + p.radius);
            }
            int first = -1, last = -1, peak = -1;
            double hmax = 0.0;
            for (int b = 0; b < nb; ++b) {
                if (h[b] > 1.2 * r0) {
                    if (first < 0) first = b;
                    last = b;
                }
                if (h[b] > hmax) { hmax = h[b]; peak = b; }
            }
            auto fitSlope = [&](int b0, int b1) -> double {
                double sx = 0, sy = 0, sxx = 0, sxy = 0;
                int n = 0;
                for (int b = b0; b <= b1; ++b) {
                    if (h[b] < 1.2 * r0) continue;
                    double x = x0 + (b + 0.5) * binW;
                    sx += x; sy += h[b]; sxx += x * x; sxy += x * h[b];
                    ++n;
                }
                if (n < 2) return 0.0;
                double den = n * sxx - sx * sx;
                if (std::fabs(den) < 1e-18) return 0.0;
                return (n * sxy - sx * sy) / den;
            };
            double slopeL = fitSlope(first, peak - 1);
            double slopeR = fitSlope(peak + 1, last);
            angleLeft = std::atan(std::fabs(slopeL));
            angleRight = std::atan(std::fabs(slopeR));
            angleOut = 0.5 * (angleLeft + angleRight);
            baseWidthOut = (first >= 0 && last >= 0) ? (last - first + 1) * binW : 0.0;
        };
        char buf[400];
        double angle, aL, aR, peakKE, finalKE, maxSpeed, baseWidth;
        auto t0 = std::chrono::steady_clock::now();
        runPile(0.55, 0.40, 180, angle, aL, aR, peakKE, finalKE, maxSpeed, baseWidth);
        auto t1 = std::chrono::steady_clock::now();
        double sec = std::chrono::duration<double>(t1 - t0).count();
        snprintf(buf, sizeof(buf),
                 "sand mu=0.55 roll=0.4 N=180 angle=%.2f deg (L=%.2f R=%.2f) base=%.3f m peakKE=%.2e finalKE=%.2e maxSpeed=%.4f time=%.2fs",
                 angle * 180.0 / kPi, aL * 180.0 / kPi, aR * 180.0 / kPi, baseWidth, peakKE, finalKE, maxSpeed, sec);
        ck(angle * 180.0 / kPi > 24.0 && angle * 180.0 / kPi < 38.0 &&
           std::fabs(aL - aR) * 180.0 / kPi < 8.0 &&
           baseWidth > 0.05 && baseWidth < 0.14 &&
           finalKE < 1e-3 * peakKE && maxSpeed < 0.02,
           "dem_angle_of_repose_sand_and_ke_decay", buf);
        pr("[pile] dry sand (mu=0.55, mu_roll=0.4): angle of repose = %.2f deg (L=%.2f, R=%.2f), t=%.2fs\n",
           angle * 180.0 / kPi, aL * 180.0 / kPi, aR * 180.0 / kPi, sec);

        // low-friction comparison: angle of repose must decrease with inter-particle friction
        double angleL, aLl, aRl, pkL, fkL, msL, bwL;
        runPile(0.15, 0.40, 180, angleL, aLl, aRl, pkL, fkL, msL, bwL);
        snprintf(buf, sizeof(buf), "mu=0.15 angle=%.2f deg (L=%.2f R=%.2f) vs mu=0.55 angle=%.2f deg",
                 angleL * 180.0 / kPi, aLl * 180.0 / kPi, aRl * 180.0 / kPi, angle * 180.0 / kPi);
        ck(angleL * 180.0 / kPi > 4.0 && angleL * 180.0 / kPi < 35.0 &&
           angleL < angle - 2.0 * kPi / 180.0, "dem_angle_of_repose_increases_with_friction", buf);
    }

    // =================================================================================
    // 11. DEM performance: 1000+ particles, spatial hash, timing
    // =================================================================================
    {
        DEMSystem sys;
        sys.config.gravity = Vec3(0, -kG0, 0);
        sys.config.dt = 5e-5;
        sys.config.modulusScale = 1e-5;
        sys.config.computeContacts = false;
        sys.config.useSpatialHash = true;
        sys.addWall(Vec3(0, 1, 0), 0.0, DEM_SAND);
        const double r0 = 0.0015;
        const double s = 2.0 * r0 * 1.001;
        Rng rp;
        rp.s = 424242;
        int np = 0;
        for (int j = 0; j < 10; ++j) {
            for (int i = 0; i < 12; ++i) {
                for (int k = 0; k < 10; ++k) {
                    Vec3 p((i - 5.5) * s, r0 * 1.002 + j * s, (k - 4.5) * s);
                    Vec3 v(rp.range(-0.01, 0.01), rp.range(-0.01, 0.01), rp.range(-0.01, 0.01));
                    sys.addParticle(p, v, r0, DEM_SAND);
                    ++np;
                }
            }
        }
        sys.rayleighTimeStep();
        double tR = sys.rayleighTimeStep();
        double rec = sys.recommendedTimeStep(0.2);
        const int perfSteps = 200;
        auto t0 = std::chrono::steady_clock::now();
        long long contactSum = 0, pairSum = 0;
        for (int st = 0; st < perfSteps; ++st) {
            sys.step();
            contactSum += sys.lastContactCount;
            pairSum += sys.lastCandidatePairs;
        }
        auto t1 = std::chrono::steady_clock::now();
        double sec = std::chrono::duration<double>(t1 - t0).count();
        double msPerStep = 1000.0 * sec / perfSteps;
        double maxSpeed = sys.maxParticleSpeed();
        double ke = sys.totalKineticEnergy();
        bool finite = std::isfinite(ke) && std::isfinite(maxSpeed) && std::isfinite(sys.particles[0].pos.y);
        char buf[400];
        snprintf(buf, sizeof(buf),
                 "N=%d steps=%d ms/step=%.3f avgContacts=%.1f avgPairs=%.1f maxSpeed=%.3f KE=%.4e tR=%.3e s recDt=%.3e s",
                 np, perfSteps, msPerStep, (double)contactSum / perfSteps, (double)pairSum / perfSteps,
                 maxSpeed, ke, tR, rec);
        ck(np >= 1000 && finite && contactSum > 0 && msPerStep < 50.0 && sec < 5.0 &&
           tR > 1e-4 && tR < 1e-3 && rel(rec, 0.2 * tR, 1e-12),
           "dem_1000plus_particles_performance", buf);
        pr("[perf] %d DEM particles: %.3f ms/step (%.0f steps/s), avg %lld contacts, tR=%.2e s\n",
           np, msPerStep, perfSteps / sec, contactSum / perfSteps, tR);
    }

    printf("\n==== rigid_dem_test: %s (%d passed, %d failed) ====\n",
           fails == 0 ? "ALL PASS" : "FAILURES", passes, fails);
    return fails == 0 ? 0 : 1;
}
