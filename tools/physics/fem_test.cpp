// Verification suite for src/physics/engine/fem.{h,cpp}
// Quantitative checks: material constants, tetrahedral mesh topology/refinement, TET4 kinematics
// and patch tests, uniaxial bar under traction/gravity/pressure, cantilever bending vs
// Euler-Bernoulli/Timoshenko and mesh convergence, free vibration vs analytic bar frequency,
// explicit energy conservation/damping/CFL, implicit Newmark-beta, J2 plasticity vs closed-form
// radial return (loading and elastic unloading), fracture element deletion / stiffness degradation,
// and sparse CSR/PCG solver sanity.
#include "physics/engine/fem.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

using namespace tl::phys::fem;

static int gPass = 0;
static int gFail = 0;

static void ck(bool ok, const char* name, const char* detail = "") {
    if (ok) ++gPass;
    else ++gFail;
    std::printf("[%s] %-42s | %s\n", ok ? "PASS" : "FAIL", name, detail);
}

static bool rel(double a, double b, double tol, double absFloor = 1e-15) {
    return std::fabs(a - b) <= std::fabs(b) * tol + absFloor;
}

static int findNode(const TetMesh& mesh, const Vec3& p, double tol = 1e-7) {
    int best = -1;
    double bestD = tol;
    for (int i = 0; i < static_cast<int>(mesh.nodes.size()); ++i) {
        double d = norm(mesh.nodes[i] - p);
        if (d <= bestD) {
            bestD = d;
            best = i;
        }
    }
    return best;
}

// Fix a bar aligned with +x for a homogeneous uniaxial-stress state: ux = 0 on x=0, optional
// prescribed ux on x=L, and minimal lateral constraints at three coners of the x=0 face that
// are compatible with free Poisson contraction (no artificial lateral restraint).
static void applyUniaxialBarBC(FEMBody& body, double L, double width, double height, bool fixRight,
                               double rightUx = 0.0) {
    for (int node : selectNodesOnPlane(body.mesh, 0, 0.0, 1e-9)) body.fixDof(node, 0, 0.0);
    if (fixRight) {
        for (int node : selectNodesOnPlane(body.mesh, 0, L, 1e-9)) body.fixDof(node, 0, rightUx);
    }
    int n00 = findNode(body.mesh, Vec3{0.0, 0.0, 0.0});
    int nw = findNode(body.mesh, Vec3{0.0, width, 0.0});
    int nh = findNode(body.mesh, Vec3{0.0, 0.0, height});
    if (n00 >= 0) {
        body.fixDof(n00, 1, 0.0);
        body.fixDof(n00, 2, 0.0);
    }
    if (nw >= 0) body.fixDof(nw, 2, 0.0);
    if (nh >= 0) body.fixDof(nh, 1, 0.0);
}

static double estimateFrequencyFromZeroCrossings(const std::vector<double>& t,
                                                 const std::vector<double>& y) {
    std::vector<double> crossings;
    for (size_t i = 1; i < y.size(); ++i) {
        bool cross = (y[i - 1] > 0.0 && y[i] <= 0.0) || (y[i - 1] < 0.0 && y[i] >= 0.0);
        if (!cross) continue;
        double denom = y[i - 1] - y[i];
        double frac = std::fabs(denom) > 1e-300 ? y[i - 1] / denom : 0.5;
        crossings.push_back(t[i - 1] + frac * (t[i] - t[i - 1]));
    }
    if (crossings.size() < 3) return 0.0;
    double sum = 0.0;
    int count = 0;
    for (size_t i = 1; i < crossings.size(); ++i) {
        sum += crossings[i] - crossings[i - 1];
        ++count;
    }
    double halfPeriod = sum / count;
    return halfPeriod > 0.0 ? 0.5 / halfPeriod : 0.0;
}

// =============================================================================================
// 1. Material constants and reference table
// =============================================================================================
static void testMaterials() {
    std::printf("\n=== 1. Material constants, Lame parameters, wave speeds, table ===\n");
    const Material* steel = findStandardMaterial("structural_steel_A36");
    ck(steel != nullptr, "steel_A36_present", steel ? steel->name.c_str() : "null");
    if (!steel) return;
    Material m = *steel;
    char buf[320];
    double lam = lameLambda(m);
    double mu = lameMu(m);
    double K = bulkModulus(m);
    double lamRef = m.youngsModulusPa * m.poissonRatio /
                    ((1.0 + m.poissonRatio) * (1.0 - 2.0 * m.poissonRatio));
    double muRef = m.youngsModulusPa / (2.0 * (1.0 + m.poissonRatio));
    double KRef = m.youngsModulusPa / (3.0 * (1.0 - 2.0 * m.poissonRatio));
    std::snprintf(buf, sizeof(buf), "lambda=%.6f GPa mu=%.6f GPa K=%.6f GPa",
                  lam / 1e9, mu / 1e9, K / 1e9);
    ck(rel(lam, lamRef, 1e-12) && rel(mu, muRef, 1e-12) && rel(K, KRef, 1e-12) &&
           rel(lam, 115.3846153846e9, 1e-9) && rel(mu, 76.9230769231e9, 1e-9) &&
           rel(K, 166.6666666667e9, 1e-9),
       "lame_steel_exact", buf);
    double cp = longitudinalWaveSpeed(m);
    double cs = shearWaveSpeed(m);
    double cpRef = std::sqrt(m.youngsModulusPa * (1.0 - m.poissonRatio) /
                             (m.densityKgM3 * (1.0 + m.poissonRatio) * (1.0 - 2.0 * m.poissonRatio)));
    double csRef = std::sqrt(m.youngsModulusPa / (2.0 * (1.0 + m.poissonRatio) * m.densityKgM3));
    std::snprintf(buf, sizeof(buf), "c_p=%.4f m/s (ref %.4f) c_s=%.4f m/s (ref %.4f)",
                  cp, cpRef, cs, csRef);
    ck(rel(cp, cpRef, 1e-12) && rel(cs, csRef, 1e-12) && rel(cp, 5856.365, 1e-3) &&
           rel(cs, 3130.336, 1e-3),
       "wave_speeds_steel", buf);

    const auto& mats = standardMaterials();
    bool allValid = mats.size() >= 18;
    bool orderedWaves = true;
    for (const Material& x : mats) {
        if (!(x.youngsModulusPa > 0.0) || !(x.densityKgM3 > 0.0) || !(x.poissonRatio > -1.0) ||
            !(x.poissonRatio < 0.5)) {
            allValid = false;
        }
        if (!(longitudinalWaveSpeed(x) > shearWaveSpeed(x))) orderedWaves = false;
    }
    std::snprintf(buf, sizeof(buf), "count=%zu", mats.size());
    ck(allValid && orderedWaves, "material_table_valid_cp_gt_cs", buf);

    const Material* alu = findStandardMaterial("aluminium_6061_T6");
    const Material* oak = findStandardMaterial("white_oak_along_grain");
    const Material* granite = findStandardMaterial("granite");
    const Material* concrete = findStandardMaterial("concrete_C30");
    const Material* diamond = findStandardMaterial("diamond");
    bool tableVals = alu && rel(alu->youngsModulusPa, 68.9e9, 1e-12) &&
                     rel(alu->densityKgM3, 2700.0, 1e-12) && oak &&
                     rel(oak->youngsModulusPa, 12.3e9, 1e-12) && rel(oak->densityKgM3, 770.0, 1e-12) &&
                     granite && rel(granite->tensileStrengthPa, 10.0e6, 1e-12) &&
                     rel(granite->compressiveStrengthPa, 150.0e6, 1e-12) && concrete &&
                     rel(concrete->youngsModulusPa, 30.0e9, 1e-12) && diamond &&
                     rel(diamond->youngsModulusPa, 1140.0e9, 1e-12);
    std::snprintf(buf, sizeof(buf), "alu E=%.1f GPa oak E=%.2f GPa granite ft=%.1f MPa",
                  alu ? alu->youngsModulusPa / 1e9 : 0.0, oak ? oak->youngsModulusPa / 1e9 : 0.0,
                  granite ? granite->tensileStrengthPa / 1e6 : 0.0);
    ck(tableVals, "table_reference_values", buf);
    ck(findStandardMaterial("does_not_exist") == nullptr, "missing_material_returns_null", "");
}

// =============================================================================================
// 2. Mesh builders, orientation, validation, refinement and boundary extraction
// =============================================================================================
static void testMeshes() {
    std::printf("\n=== 2. Tetrahedral mesh builders, refinement, boundary topology ===\n");
    char buf[320];
    TetMesh cube = makeCubeMesh(1.0, 2);
    std::string reason;
    bool valid = cube.validate(&reason);
    std::snprintf(buf, sizeof(buf), "nodes=%zu tets=%zu V=%.12f", cube.nodes.size(), cube.tets.size(),
                  cube.totalVolume());
    ck(valid && cube.nodes.size() == 27 && cube.tets.size() == 48 &&
           rel(cube.totalVolume(), 1.0, 1e-12),
       "cube_n2_counts_volume_validate", buf);
    bool positive = true;
    for (int t = 0; t < static_cast<int>(cube.tets.size()); ++t) {
        if (!(cube.signedTetVolume(t) > 0.0)) positive = false;
    }
    ck(positive, "cube_all_tets_positive", "");

    TetMesh box = makeBoxMesh(2.0, 1.0, 0.5, 2, 1, 1);
    std::snprintf(buf, sizeof(buf), "nodes=%zu tets=%zu V=%.12f", box.nodes.size(), box.tets.size(),
                  box.totalVolume());
    ck(box.nodes.size() == 12 && box.tets.size() == 12 && rel(box.totalVolume(), 1.0, 1e-12),
       "box_2x1x1_counts_volume", buf);
    std::vector<BoundaryFace> faces = extractBoundaryFaces(box);
    double area = 0.0;
    Vec3 normalIntegral{};
    bool unitNormals = true;
    for (const BoundaryFace& f : faces) {
        area += f.area;
        normalIntegral += f.outwardNormal * f.area;
        if (std::fabs(norm(f.outwardNormal) - 1.0) > 1e-12) unitNormals = false;
    }
    double areaRef = 2.0 * (2.0 * 1.0 + 2.0 * 0.5 + 1.0 * 0.5);
    std::snprintf(buf, sizeof(buf), "faces=%zu area=%.12f (ref %.12f) |sum n dA|=%.3e",
                  faces.size(), area, areaRef, norm(normalIntegral));
    ck(faces.size() == 20 && rel(area, areaRef, 1e-12) && unitNormals && norm(normalIntegral) < 1e-12,
       "box_boundary_faces_area_normals", buf);

    TetMesh bar = makeBarMesh(3.0, 0.2, 0.1, 3, 1, 1);
    TetMesh beam = makeBeamMesh(3.0, 0.2, 0.1, 3, 1, 1);
    TetMesh plate = makePlateMesh(2.0, 1.0, 0.1, 2, 2, 1);
    ck(bar.tets.size() == 18 && beam.tets.size() == 18 && rel(bar.totalVolume(), 0.06, 1e-12) &&
           rel(plate.totalVolume(), 0.2, 1e-12) && rel(plate.totalVolume(), 0.2, 1e-12),
       "bar_beam_plate_builders", "bar V=0.06, plate V=0.2");

    TetMesh cube1 = makeCubeMesh(1.0, 1);
    TetMesh ref1 = refineUniform(cube1);
    TetMesh ref2 = refineUniform(ref1);
    double dv1 = ref1.totalVolume() - cube1.totalVolume();
    double dv2 = ref2.totalVolume() - ref1.totalVolume();
    std::snprintf(buf, sizeof(buf), "n1=%zu t1=%zu V=%.12f; n2=%zu t2=%zu V=%.12f",
                  ref1.nodes.size(), ref1.tets.size(), ref1.totalVolume(), ref2.nodes.size(),
                  ref2.tets.size(), ref2.totalVolume());
    ck(ref1.tets.size() == 48 && ref2.tets.size() == 384 && std::fabs(dv1) < 1e-12 &&
           std::fabs(dv2) < 1e-12 && ref1.validate(nullptr) && ref2.validate(nullptr),
       "refine_uniform_volume_and_conformity", buf);
    std::vector<BoundaryFace> refFaces = extractBoundaryFaces(ref1);
    double refArea = 0.0;
    for (const BoundaryFace& f : refFaces) refArea += f.area;
    ck(refFaces.size() == 48 && rel(refArea, 6.0, 1e-12), "refined_cube_boundary",
       "48 triangular boundary faces, area 6");

    std::vector<int> x0 = selectNodesOnPlane(cube, 0, 0.0);
    std::vector<int> x1 = selectNodesOnPlane(cube, 0, 1.0);
    std::vector<int> ymid = selectNodesOnPlane(cube, 1, 0.5);
    std::vector<int> boxSel = selectNodesInBox(cube, Vec3{0.5, 0.5, 0.5}, Vec3{1.0, 1.0, 1.0});
    std::snprintf(buf, sizeof(buf), "x0=%zu x1=%zu ymid=%zu box=%zu", x0.size(), x1.size(),
                  ymid.size(), boxSel.size());
    ck(x0.size() == 9 && x1.size() == 9 && ymid.size() == 9 && boxSel.size() == 8,
       "node_selection_planes_box", buf);

    TetMesh bad;
    bad.nodes = {{0, 0, 0}, {1, 0, 0}, {2, 0, 0}, {3, 0, 0}};
    bad.tets = {{0, 1, 2, 3}};
    std::string why;
    ck(!bad.validate(&why) && !why.empty(), "validate_rejects_degenerate_tet", why.c_str());
    TetMesh bad2 = cube;
    bad2.tets[0][0] = 999;
    ck(!bad2.validate(nullptr), "validate_rejects_bad_index", "");
}

// =============================================================================================
// 3. TET4 element kinematics, patch tests, rigid-body nullspace and stiffness symmetry
// =============================================================================================
static void testElementKinematics() {
    std::printf("\n=== 3. TET4 element kinematics, patch tests, rigid modes ===\n");
    char buf[320];
    TetMesh mesh;
    mesh.nodes = {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
    mesh.tets = {{0, 1, 2, 3}};
    ck(rel(mesh.signedTetVolume(0), 1.0 / 6.0, 1e-14) && mesh.validate(nullptr), "reference_tet_volume",
       "V=1/6");

    Material steel = *findStandardMaterial("structural_steel_A36");
    FEMBody body(mesh, steel);
    double E = steel.youngsModulusPa, nu = steel.poissonRatio;
    double mu = lameMu(steel);
    double K = bulkModulus(steel);
    double V = body.geometry[0].volume;
    Vec3 gsum = body.geometry[0].gradN[0] + body.geometry[0].gradN[1] + body.geometry[0].gradN[2] +
                body.geometry[0].gradN[3];
    std::snprintf(buf, sizeof(buf), "V=%.12f centroid=(%.2f,%.2f,%.2f) |sum gradN|=%.2e", V,
                  body.geometry[0].centroid.x, body.geometry[0].centroid.y,
                  body.geometry[0].centroid.z, norm(gsum));
    ck(rel(V, 1.0 / 6.0, 1e-14) && rel(body.geometry[0].centroid.x, 0.25, 1e-14) &&
           rel(body.geometry[0].centroid.y, 0.25, 1e-14) &&
           rel(body.geometry[0].centroid.z, 0.25, 1e-14) && norm(gsum) < 1e-14,
       "tet_geometry_centroid_gradients", buf);

    // Uniaxial stress affine field: u = (eps x, -nu eps y, -nu eps z), sigma_xx = S = E eps.
    double S = 100.0e6;
    double exx = S / E;
    auto setAffine = [&](FEMBody& b, double exxVal, double eyyVal, double ezzVal) {
        for (size_t i = 0; i < b.mesh.nodes.size(); ++i) {
            const Vec3& p = b.mesh.nodes[i];
            b.displacement[i] = Vec3{exxVal * p.x, eyyVal * p.y, ezzVal * p.z};
        }
    };
    setAffine(body, exx, -nu * exx, -nu * exx);
    body.recoverAll();
    const ElementState& st = body.elements[0];
    double energy = 0.5 * S * exx * V;
    std::snprintf(buf, sizeof(buf), "sxx=%.6e (ref %.6e) vm=%.6e E=%.6e J (ref %.6e)",
                  st.stress[0], S, st.vonMisesStressPa, st.strainEnergyJ, energy);
    ck(rel(st.strain[0], exx, 1e-12) && rel(st.stress[0], S, 1e-12) &&
           std::fabs(st.stress[1]) < 1e-3 && std::fabs(st.stress[2]) < 1e-3 &&
           rel(st.vonMisesStressPa, S, 1e-12) && rel(st.maxPrincipalStressPa, S, 1e-12) &&
           std::fabs(st.minPrincipalStressPa) < 1e-3 && rel(st.strainEnergyJ, energy, 1e-12),
       "single_tet_uniaxial_stress_recovery", buf);

    // Pure engineering shear gamma_xy = 1e-4 via u = (gamma*y, 0, 0)
    double gamma = 1.0e-4;
    body.displacement.assign(4, Vec3{});
    for (size_t i = 0; i < 4; ++i) body.displacement[i] = Vec3{gamma * mesh.nodes[i].y, 0.0, 0.0};
    body.recoverAll();
    double tau = mu * gamma;
    double vmShear = std::sqrt(3.0) * tau;
    std::snprintf(buf, sizeof(buf), "txy=%.8e (ref %.8e) vm=%.8e (ref %.8e) p1=%.6e p3=%.6e",
                  body.elements[0].stress[3], tau, body.elements[0].vonMisesStressPa, vmShear,
                  body.elements[0].maxPrincipalStressPa, body.elements[0].minPrincipalStressPa);
    ck(rel(body.elements[0].strain[3], gamma, 1e-12) &&
           rel(body.elements[0].stress[3], tau, 1e-12) &&
           rel(body.elements[0].vonMisesStressPa, vmShear, 1e-12) &&
           rel(body.elements[0].maxPrincipalStressPa, tau, 1e-12) &&
           rel(body.elements[0].minPrincipalStressPa, -tau, 1e-12),
       "single_tet_pure_shear_principals", buf);

    // Hydrostatic strain eps*I -> stress = 3K eps * I, zero von Mises
    double eh = 1.0e-4;
    for (size_t i = 0; i < 4; ++i) body.displacement[i] = body.mesh.nodes[i] * eh;
    body.recoverAll();
    double sigH = 3.0 * K * eh;
    std::snprintf(buf, sizeof(buf), "sxx=%.8e (ref %.8e) vm=%.3e", body.elements[0].stress[0], sigH,
                  body.elements[0].vonMisesStressPa);
    ck(rel(body.elements[0].stress[0], sigH, 1e-12) &&
           rel(body.elements[0].stress[2], sigH, 1e-12) &&
           std::fabs(body.elements[0].vonMisesStressPa) < 1e-6 &&
           rel(body.elements[0].maxPrincipalStressPa, sigH, 1e-12),
       "single_tet_hydrostatic_stress", buf);

    // Energy identity 0.5 u^T K u == strain energy
    setAffine(body, exx, -nu * exx, -nu * exx);
    std::vector<Vec3> u = body.displacement;
    std::vector<Vec3> Ku;
    body.applyStiffness(u, Ku);
    double uKu = 0.0;
    for (size_t i = 0; i < u.size(); ++i) uKu += dot(u[i], Ku[i]);
    body.recoverAll();
    std::snprintf(buf, sizeof(buf), "0.5 uKu=%.9e J vs strainEnergy=%.9e J", 0.5 * uKu,
                  body.elements[0].strainEnergyJ);
    ck(rel(0.5 * uKu, body.elements[0].strainEnergyJ, 1e-11), "element_energy_identity", buf);

    // Distorted tet patch test: same affine strain field must give identical uniform stress
    TetMesh dist;
    dist.nodes = {{0.10, -0.20, 0.30}, {1.20, 0.10, -0.10}, {-0.20, 1.10, 0.40}, {0.30, 0.20, 1.30}};
    dist.tets = {{0, 1, 2, 3}};
    dist.orientPositive();
    FEMBody dbody(dist, steel);
    for (size_t i = 0; i < dist.nodes.size(); ++i) {
        const Vec3& p = dist.nodes[i];
        dbody.displacement[i] = Vec3{exx * p.x, -nu * exx * p.y, -nu * exx * p.z};
    }
    dbody.recoverAll();
    double maxErr = std::fabs(dbody.elements[0].stress[0] - S);
    for (int i = 1; i < 6; ++i) maxErr = std::max(maxErr, std::fabs(dbody.elements[0].stress[i]));
    std::snprintf(buf, sizeof(buf), "V=%.8f sxx=%.8e (ref %.8e) max|err|=%.3e", dbody.geometry[0].volume,
                  dbody.elements[0].stress[0], S, maxErr);
    ck(dbody.geometry[0].volume > 0.0 && rel(dbody.elements[0].stress[0], S, 1e-10) &&
           maxErr < 1e-2 && rel(dbody.elements[0].vonMisesStressPa, S, 1e-10),
       "distorted_tet_patch_test", buf);

    // Rigid-body modes (3 translations + 3 rotations) must have zero internal force
    FEMBody rbody(mesh, steel);
    std::vector<std::vector<Vec3>> modes(6, std::vector<Vec3>(4));
    for (int i = 0; i < 4; ++i) {
        const Vec3& p = mesh.nodes[i];
        modes[0][i] = {1, 0, 0};
        modes[1][i] = {0, 1, 0};
        modes[2][i] = {0, 0, 1};
        modes[3][i] = {0, -p.z, p.y};
        modes[4][i] = {p.z, 0, -p.x};
        modes[5][i] = {-p.y, p.x, 0};
    }
    double maxRigid = 0.0, maxRigidRel = 0.0;
    double kScale = rbody.elemK[0][0];
    for (int m = 0; m < 6; ++m) {
        std::vector<Vec3> f;
        rbody.applyStiffness(modes[m], f);
        double forceNorm = 0.0, modeNorm = 0.0;
        for (int i = 0; i < 4; ++i) modeNorm += normSquared(modes[m][i]);
        for (const Vec3& v : f) {
            forceNorm += normSquared(v);
            maxRigid = std::max(maxRigid, norm(v));
        }
        maxRigidRel = std::max(maxRigidRel, std::sqrt(forceNorm) /
                                                (std::fabs(kScale) * std::sqrt(modeNorm) + 1e-300));
    }
    std::snprintf(buf, sizeof(buf), "max |K r|=%.3e N relative=%.2e", maxRigid, maxRigidRel);
    ck(maxRigidRel < 1e-14, "rigid_body_modes_zero_force", buf);

    SparseMatrixCSR Kel = rbody.assembleMatrix(1.0, 0.0);
    std::snprintf(buf, sizeof(buf), "n=%d nnz=%d ||K||=%.6e", Kel.n, Kel.nonZeros(),
                  Kel.frobeniusNorm());
    ck(Kel.n == 12 && Kel.isSymmetric(1e-12) && Kel.frobeniusNorm() > 1.0, "element_stiffness_csr_symmetric",
       buf);
}

// =============================================================================================
// 4. Static uniaxial bar: exact affine field, traction, reaction, energy, pressure
// =============================================================================================
static void testStaticUniaxialBar() {
    std::printf("\n=== 4. Static bar: traction, stress, displacement, reaction, energy ===\n");
    const Material steel = *findStandardMaterial("structural_steel_A36");
    const double L = 1.0, W = 0.05, H = 0.04;
    TetMesh bar = makeBarMesh(L, W, H, 4, 1, 1);
    FEMBody body(bar, steel);
    const double Vexact = L * W * H;
    const double Mexact = steel.densityKgM3 * Vexact;
    char buf[360];
    Vec3 com = body.centerOfMass();
    std::snprintf(buf, sizeof(buf), "V=%.9f mass=%.6f kg COM=(%.4f,%.4f,%.4f)", body.totalVolume(),
                  body.totalMassKg(), com.x, com.y, com.z);
    ck(rel(body.totalVolume(), Vexact, 1e-12) && rel(body.totalMassKg(), Mexact, 1e-12) &&
           rel(com.x, L * 0.5, 1e-12) && rel(com.y, W * 0.5, 1e-12) && rel(com.z, H * 0.5, 1e-12),
       "bar_mass_volume_center_of_mass", buf);

    applyUniaxialBarBC(body, L, W, H, false);
    const double T = 100.0e6;
    body.applySurfaceTraction(0, 1, L, Vec3{T, 0.0, 0.0});
    Vec3 fext = body.externalForceSum();
    std::snprintf(buf, sizeof(buf), "external=(%.3f,%.3f,%.3f) N (ref %.3f,0,0)", fext.x, fext.y, fext.z,
                  T * W * H);
    ck(rel(fext.x, T * W * H, 1e-12) && std::fabs(fext.y) < 1e-9 && std::fabs(fext.z) < 1e-9,
       "traction_resultant_exact", buf);

    SolverOptions opt;
    opt.relativeTolerance = 1e-12;
    opt.maxIterations = 5000;
    SolverStats s = body.solveStatic(opt);
    const double exx = T / steel.youngsModulusPa;
    double maxDispErr = 0.0;
    for (size_t i = 0; i < bar.nodes.size(); ++i) {
        const Vec3& p = bar.nodes[i];
        Vec3 exact{exx * p.x, -steel.poissonRatio * exx * p.y, -steel.poissonRatio * exx * p.z};
        maxDispErr = std::max(maxDispErr, norm(body.displacement[i] - exact));
    }
    std::snprintf(buf, sizeof(buf), "conv=%d it=%d rel=%.2e maxDispErr=%.3e m (tip %.6e m)",
                  s.converged ? 1 : 0, s.iterations, s.relativeResidual, maxDispErr, exx * L);
    ck(s.converged && rel(body.displacement[findNode(bar, Vec3{L, 0.0, 0.0})].x, exx * L, 1e-7) &&
           maxDispErr < 1e-9,
       "bar_uniaxial_affine_displacement", buf);

    double react = 0.0;
    for (int node : selectNodesOnPlane(bar, 0, 0.0, 1e-9)) react += body.internalForce[node].x;
    std::snprintf(buf, sizeof(buf), "R=%.6f N (ref %.6f N)", react, -T * W * H);
    ck(rel(react, -T * W * H, 1e-8), "bar_reaction_force", buf);

    double maxStressErr = 0.0;
    for (const ElementState& st : body.elements) {
        maxStressErr = std::max(maxStressErr, std::fabs(st.stress[0] - T));
        for (int k = 1; k < 6; ++k) maxStressErr = std::max(maxStressErr, std::fabs(st.stress[k]));
    }
    double energyExact = 0.5 * T * T / steel.youngsModulusPa * Vexact;
    std::snprintf(buf, sizeof(buf), "maxStressErr=%.3e Pa vm=%.1f MPa strainE=%.6f J (ref %.6f J)",
                  maxStressErr, body.elements[0].vonMisesStressPa / 1e6, body.strainEnergyJ(), energyExact);
    ck(maxStressErr < 1e-2 && rel(body.elements[0].vonMisesStressPa, T, 1e-7) &&
           rel(body.strainEnergyJ(), energyExact, 1e-7),
       "bar_uniform_stress_and_energy", buf);

    double freeRes2 = 0.0, fext2 = 0.0;
    for (int i = 0; i < body.nodeCount(); ++i) {
        for (int c = 0; c < 3; ++c) {
            int dof = dofIndex(i, c);
            double fint = component(body.internalForce[i], c);
            double fex = component(body.nodalLoads[i], c);
            if (!body.fixedDof[dof]) {
                double d = fint - fex;
                freeRes2 += d * d;
                fext2 += fex * fex;
            }
        }
    }
    Vec3 intTotal = body.internalForceSum();
    std::snprintf(buf, sizeof(buf), "free residual=%.3e (ratio %.2e) sum int=(%.2e,%.2e,%.2e)",
                  std::sqrt(freeRes2), std::sqrt(freeRes2) / std::sqrt(fext2), intTotal.x, intTotal.y,
                  intTotal.z);
    ck(std::sqrt(freeRes2) / std::sqrt(fext2) < 1e-8 && norm(intTotal) < 1e-3,
       "bar_force_equilibrium_residual", buf);

    // Pressure loading: p > 0 pushes inward -> traction = -p e_x on the +x face.
    TetMesh bar2 = makeBarMesh(L, W, H, 4, 1, 1);
    FEMBody pbody(bar2, steel);
    applyUniaxialBarBC(pbody, L, W, H, false);
    const double p = 5.0e6;
    pbody.applyPressure(0, 1, L, p);
    SolverStats ps = pbody.solveStatic(opt);
    double tipUx = pbody.displacement[findNode(bar2, Vec3{L, 0.0, 0.0})].x;
    std::snprintf(buf, sizeof(buf), "sigma_xx=%.4f MPa (ref -5) tipUx=%.6e (ref %.6e)",
                  pbody.elements[0].stress[0] / 1e6, tipUx, -p * L / steel.youngsModulusPa);
    ck(ps.converged && rel(pbody.elements[0].stress[0], -p, 1e-7) &&
           rel(tipUx, -p * L / steel.youngsModulusPa, 1e-7),
       "pressure_load_sign_and_magnitude", buf);
    pbody.clearNodalLoads();
    ck(norm(pbody.externalForceSum()) == 0.0, "clear_nodal_loads_zero", "");
}

// =============================================================================================
// 5. Gravity body force, static equilibrium and work-energy identity
// =============================================================================================
static void testGravityBar() {
    std::printf("\n=== 5. Gravity body force and work-energy equilibrium ===\n");
    const Material steel = *findStandardMaterial("structural_steel_A36");
    const double L = 1.0, W = 0.05, H = 0.04;
    TetMesh bar = makeBarMesh(L, W, H, 8, 1, 1);
    FEMBody body(bar, steel);
    applyUniaxialBarBC(body, L, W, H, false);
    body.gravity = Vec3{9.81, 0.0, 0.0};
    SolverOptions opt;
    opt.relativeTolerance = 1e-12;
    opt.maxIterations = 8000;
    SolverStats s = body.solveStatic(opt);
    double mass = body.totalMassKg();
    double weight = mass * 9.81;
    Vec3 fext = body.externalForceSum();
    double react = 0.0;
    for (int node : selectNodesOnPlane(bar, 0, 0.0, 1e-9)) {
        react += body.internalForce[node].x - body.nodalLoads[node].x - body.nodeMass[node] * 9.81;
    }
    double tipUx = 0.0;
    int tipCount = 0;
    for (int node : selectNodesOnPlane(bar, 0, L, 1e-9)) {
        tipUx += body.displacement[node].x;
        ++tipCount;
    }
    tipUx /= std::max(1, tipCount);
    double tipExact = steel.densityKgM3 * 9.81 * L * L / (2.0 * steel.youngsModulusPa);
    double pe = body.gravitationalPotentialChangeJ();
    double se = body.strainEnergyJ();
    char buf[360];
    std::snprintf(buf, sizeof(buf), "W=%.6f N (ref %.6f) R=%.6f N", fext.x, weight, react);
    ck(s.converged && rel(fext.x, weight, 1e-12) && rel(react, -weight, 1e-8),
       "gravity_total_force_reaction", buf);
    std::snprintf(buf, sizeof(buf), "tipUx=%.8e m (ref %.8e m, err %.3f%%)", tipUx, tipExact,
                  100.0 * std::fabs(tipUx - tipExact) / tipExact);
    ck(std::fabs(tipUx - tipExact) / tipExact < 0.02, "gravity_bar_tip_displacement", buf);
    std::snprintf(buf, sizeof(buf), "strainE=%.9f J PEchange=%.9f J ratio=%.9f", se, pe,
                  se / (-0.5 * pe));
    ck(se > 0.0 && rel(se, -0.5 * pe, 1e-6), "gravity_work_energy_identity", buf);
}

// =============================================================================================
// 6. Cantilever bending: Euler-Bernoulli + Timoshenko and mesh convergence
// =============================================================================================
struct BeamResult {
    double tipDeflection = 0.0;
    double energyRelErr = 0.0;
    double stressMax = 0.0;
    double stressMin = 0.0;
    int iterations = 0;
    bool converged = false;
};

static BeamResult solveCantilever(int nx, int ny, int nz, const Material& mat, double L, double W,
                                  double H, double P) {
    BeamResult r;
    TetMesh beam = makeBarMesh(L, W, H, nx, ny, nz);
    FEMBody body(beam, mat);
    body.fixPlane(0, 0.0);
    int tipNode = findNode(beam, Vec3{L, W * 0.5, H * 0.5});
    body.addNodalForce(tipNode, Vec3{0.0, -P, 0.0});
    SolverOptions opt;
    opt.relativeTolerance = 1e-10;
    opt.maxIterations = 12000;
    SolverStats s = body.solveStatic(opt);
    r.tipDeflection = -body.displacement[tipNode].y;
    double work = 0.5 * P * r.tipDeflection;
    r.energyRelErr = std::fabs(body.strainEnergyJ() - work) / work;
    r.stressMax = -1e300;
    r.stressMin = 1e300;
    for (const ElementState& st : body.elements) {
        r.stressMax = std::max(r.stressMax, st.maxPrincipalStressPa);
        r.stressMin = std::min(r.stressMin, st.minPrincipalStressPa);
    }
    r.iterations = s.iterations;
    r.converged = s.converged;
    return r;
}

static void testCantileverBending() {
    std::printf("\n=== 6. Cantilever bending vs Euler-Bernoulli/Timoshenko + convergence ===\n");
    const Material steel = *findStandardMaterial("structural_steel_A36");
    const double L = 0.5, W = 0.05, H = 0.05, P = 100.0;
    const double E = steel.youngsModulusPa, nu = steel.poissonRatio, G = E / (2.0 * (1.0 + nu));
    const double A = W * H;
    const double I = H * W * W * W / 12.0;
    const double kappa = 5.0 / 6.0;
    const double dEB = P * L * L * L / (3.0 * E * I);
    const double dTimo = dEB + P * L / (kappa * G * A);
    char buf[400];
    std::snprintf(buf, sizeof(buf), "EB=%.6e m Timoshenko=%.6e m (shear %.2f%%)", dEB, dTimo,
                  100.0 * (dTimo - dEB) / dEB);
    ck(true, "beam_theory_reference", buf);

    BeamResult r4 = solveCantilever(16, 4, 4, steel, L, W, H, P);
    BeamResult r8 = solveCantilever(32, 6, 6, steel, L, W, H, P);
    BeamResult r12 = solveCantilever(48, 8, 8, steel, L, W, H, P);
    auto errOf = [&](const BeamResult& r) { return std::fabs(r.tipDeflection - dTimo) / dTimo; };
    double e4 = errOf(r4), e8 = errOf(r8), e12 = errOf(r12);
    std::snprintf(buf, sizeof(buf), "mesh 16x4x4: %.6e (err %.2f%%) it=%d conv=%d", r4.tipDeflection,
                  100.0 * e4, r4.iterations, r4.converged ? 1 : 0);
    ck(r4.converged && r4.energyRelErr < 1e-6 && r4.stressMax > 1.0e6 && r4.stressMin < -1.0e6,
       "cantilever_coarse_solve_energy_stress", buf);
    std::snprintf(buf, sizeof(buf), "mesh 32x6x6: %.6e (err %.2f%%) it=%d conv=%d", r8.tipDeflection,
                  100.0 * e8, r8.iterations, r8.converged ? 1 : 0);
    ck(r8.converged && r8.energyRelErr < 1e-6 && e8 < e4, "cantilever_medium_improves", buf);
    std::snprintf(buf, sizeof(buf), "mesh 48x8x8: %.6e (err %.2f%%) it=%d conv=%d", r12.tipDeflection,
                  100.0 * e12, r12.iterations, r12.converged ? 1 : 0);
    ck(r12.converged && r12.energyRelErr < 1e-6 && e12 < e8 && e12 < 0.12,
       "cantilever_fine_accuracy_convergence", buf);
    std::snprintf(buf, sizeof(buf), "stress range [%.3f, %.3f] MPa (root bending ~ +/-2.4 MPa)",
                  r12.stressMin / 1e6, r12.stressMax / 1e6);
    ck(r12.stressMax > 1.0e6 && r12.stressMin < -1.0e6, "cantilever_bending_stress_signs", buf);
}

// =============================================================================================
// 7. Free vibration: fixed-free axial bar frequency, explicit energy conservation, damping
// =============================================================================================
static void testExplicitVibrationAndEnergy() {
    std::printf("\n=== 7. Free vibration (explicit), energy conservation, CFL, Rayleigh damping ===\n");
    const Material steel = *findStandardMaterial("structural_steel_A36");
    const double L = 1.0, W = 0.02, H = 0.02;
    TetMesh bar = makeBarMesh(L, W, H, 16, 1, 1);
    FEMBody body(bar, steel);
    applyUniaxialBarBC(body, L, W, H, false);
    const double A = 1.0e-5;
    const double kMode = 0.5 * 3.14159265358979323846 / L;
    for (int i = 0; i < body.nodeCount(); ++i) {
        const Vec3& p = bar.nodes[i];
        double exxInit = A * kMode * std::cos(kMode * p.x);
        body.displacement[i] = Vec3{A * std::sin(kMode * p.x), -steel.poissonRatio * exxInit * p.y,
                                    -steel.poissonRatio * exxInit * p.z};
    }
    body.initializeExplicit();
    double E0 = body.totalEnergyJ();
    double dt = body.suggestedTimeStep(0.35);
    double dtCrit = body.criticalTimeStep();
    int candTip = findNode(bar, Vec3{L, W * 0.5, H * 0.5});
    if (candTip < 0) candTip = findNode(bar, Vec3{L, 0.0, 0.0});
    double Tend = 0.0045;
    int nsteps = static_cast<int>(std::ceil(Tend / dt));
    std::vector<double> ts, ys;
    ts.reserve(static_cast<size_t>(nsteps) + 1);
    ys.reserve(static_cast<size_t>(nsteps) + 1);
    ts.push_back(0.0);
    ys.push_back(body.displacement[candTip].x);
    double maxKE = 0.0, minKE = 1e300, maxDrift = 0.0;
    for (int step = 0; step < nsteps; ++step) {
        body.stepExplicit(dt);
        double ke = body.kineticEnergyJ();
        maxKE = std::max(maxKE, ke);
        minKE = std::min(minKE, ke);
        double E = body.totalEnergyJ();
        maxDrift = std::max(maxDrift, std::fabs(E - E0) / E0);
        ts.push_back(body.simTime);
        ys.push_back(body.displacement[candTip].x);
    }
    double freq = estimateFrequencyFromZeroCrossings(ts, ys);
    double cBar = std::sqrt(steel.youngsModulusPa / steel.densityKgM3);
    double fAnalytic = cBar / (4.0 * L);
    char buf[400];
    std::snprintf(buf, sizeof(buf), "dt=%.4e dtcrit=%.4e steps=%d freq=%.3f Hz (ref %.3f Hz, err %.3f%%)",
                  dt, dtCrit, nsteps, freq, fAnalytic, 100.0 * std::fabs(freq - fAnalytic) / fAnalytic);
    ck(freq > 0.0 && std::fabs(freq - fAnalytic) / fAnalytic < 0.02,
       "explicit_bar_frequency_vs_analytic", buf);
    std::snprintf(buf, sizeof(buf), "E0=%.6e J maxKE/E0=%.4f minKE/E0=%.4f maxDrift=%.3e", E0,
                  maxKE / E0, minKE / E0, maxDrift);
    ck(maxDrift < 1e-4 && maxKE > 0.8 * E0 && minKE < 0.2 * E0,
       "explicit_undamped_energy_conservation", buf);

    // Rayleigh mass-proportional damping: small alpha should decay energy as exp(-alpha t).
    FEMBody dbody(bar, steel);
    applyUniaxialBarBC(dbody, L, W, H, false);
    for (int i = 0; i < dbody.nodeCount(); ++i) {
        const Vec3& p = bar.nodes[i];
        double exxInit = A * kMode * std::cos(kMode * p.x);
        dbody.displacement[i] = Vec3{A * std::sin(kMode * p.x), -steel.poissonRatio * exxInit * p.y,
                                     -steel.poissonRatio * exxInit * p.z};
    }
    dbody.rayleighAlpha = 10.0;
    dbody.initializeExplicit();
    double dE0 = dbody.totalEnergyJ();
    double ddt = dbody.suggestedTimeStep(0.35);
    double dTend = 0.004;
    int dsteps = static_cast<int>(std::ceil(dTend / ddt));
    for (int step = 0; step < dsteps; ++step) dbody.stepExplicit(ddt);
    double ratio = dbody.totalEnergyJ() / dE0;
    double expected = std::exp(-dbody.rayleighAlpha * dbody.simTime);
    std::snprintf(buf, sizeof(buf), "E/E0=%.5f exp(-alpha t)=%.5f alpha=%.1f t=%.4f s", ratio,
                  expected, dbody.rayleighAlpha, dbody.simTime);
    ck(ratio > 0.0 && ratio < 1.0 && std::fabs(ratio - expected) < 0.015,
       "explicit_rayleigh_damping_energy_decay", buf);
}

// =============================================================================================
// 8. Implicit Newmark-beta: frequency, energy, consistent/lumped mass identities
// =============================================================================================
static void testImplicitNewmark() {
    std::printf("\n=== 8. Implicit Newmark-beta dynamics and mass matrix identities ===\n");
    const Material steel = *findStandardMaterial("structural_steel_A36");
    const double L = 1.0, W = 0.02, H = 0.02;
    TetMesh bar = makeBarMesh(L, W, H, 12, 1, 1);
    FEMBody body(bar, steel);
    applyUniaxialBarBC(body, L, W, H, false);
    char buf[400];
    // Consistent and lumped mass row sums must both equal the lumped nodal masses.
    std::vector<Vec3> ones(static_cast<size_t>(body.nodeCount()), Vec3{1.0, 0.0, 0.0});
    std::vector<Vec3> yCons, yLump;
    body.useConsistentMass = true;
    body.applyMass(ones, yCons);
    body.useConsistentMass = false;
    body.applyMass(ones, yLump);
    double maxMassErr = 0.0;
    for (int i = 0; i < body.nodeCount(); ++i) {
        maxMassErr = std::max(maxMassErr, std::fabs(yCons[i].x - body.nodeMass[i]));
        maxMassErr = std::max(maxMassErr, std::fabs(yLump[i].x - body.nodeMass[i]));
    }
    std::snprintf(buf, sizeof(buf), "max|M*1 - nodeMass|=%.3e kg total=%.6f kg", maxMassErr,
                  body.totalMassKg());
    ck(maxMassErr < 1e-12 && rel(body.totalMassKg(), steel.densityKgM3 * L * W * H, 1e-12),
       "mass_matrix_row_sum_identity", buf);

    body.useConsistentMass = false;
    const double A = 1.0e-5;
    for (int i = 0; i < body.nodeCount(); ++i) {
        double x = bar.nodes[i].x;
        body.displacement[i] = Vec3{A * std::sin(0.5 * 3.14159265358979323846 * x / L), 0.0, 0.0};
    }
    body.recoverAll();
    double E0 = body.totalEnergyJ();
    double cBar = std::sqrt(steel.youngsModulusPa / steel.densityKgM3);
    double fAnalytic = cBar / (4.0 * L);
    double dt = 1.0 / (fAnalytic * 40.0);
    int nsteps = static_cast<int>(std::ceil(4.0 / fAnalytic / dt));
    int candTip = findNode(bar, Vec3{L, W * 0.5, H * 0.5});
    if (candTip < 0) candTip = findNode(bar, Vec3{L, 0.0, 0.0});
    SolverOptions opt;
    opt.relativeTolerance = 1e-11;
    opt.maxIterations = 4000;
    std::vector<double> ts, ys;
    ts.reserve(static_cast<size_t>(nsteps) + 1);
    ys.reserve(static_cast<size_t>(nsteps) + 1);
    ts.push_back(0.0);
    ys.push_back(body.displacement[candTip].x);
    bool allConverged = true;
    int maxIters = 0;
    double maxDrift = 0.0;
    for (int step = 0; step < nsteps; ++step) {
        SolverStats s = body.stepImplicitNewmark(dt, opt);
        if (!s.converged) allConverged = false;
        maxIters = std::max(maxIters, s.iterations);
        maxDrift = std::max(maxDrift, std::fabs(body.totalEnergyJ() - E0) / E0);
        ts.push_back(body.simTime);
        ys.push_back(body.displacement[candTip].x);
    }
    double freq = estimateFrequencyFromZeroCrossings(ts, ys);
    std::snprintf(buf, sizeof(buf), "steps=%d conv=%d maxIters=%d freq=%.3f (ref %.3f, err %.3f%%)",
                  nsteps, allConverged ? 1 : 0, maxIters, freq, fAnalytic,
                  100.0 * std::fabs(freq - fAnalytic) / fAnalytic);
    ck(allConverged && freq > 0.0 && std::fabs(freq - fAnalytic) / fAnalytic < 0.02,
       "implicit_newmark_frequency", buf);
    std::snprintf(buf, sizeof(buf), "lumped mass Newmark max |dE|/E0=%.3e (dt=T/40)", maxDrift);
    ck(maxDrift < 2e-3, "implicit_newmark_energy_conservation", buf);

    // Consistent mass implicit step must also converge and give a nearby frequency.
    FEMBody cbody(bar, steel);
    applyUniaxialBarBC(cbody, L, W, H, false);
    cbody.useConsistentMass = true;
    for (int i = 0; i < cbody.nodeCount(); ++i) {
        double x = bar.nodes[i].x;
        cbody.displacement[i] = Vec3{A * std::sin(0.5 * 3.14159265358979323846 * x / L), 0.0, 0.0};
    }
    cbody.recoverAll();
    double dtC = 1.0 / (fAnalytic * 25.0);
    int nc = static_cast<int>(std::ceil(3.0 / fAnalytic / dtC));
    std::vector<double> tc, yc;
    tc.reserve(static_cast<size_t>(nc) + 1);
    yc.reserve(static_cast<size_t>(nc) + 1);
    tc.push_back(0.0);
    yc.push_back(cbody.displacement[candTip].x);
    bool cConv = true;
    for (int step = 0; step < nc; ++step) {
        SolverStats s = cbody.stepImplicitNewmark(dtC, opt);
        if (!s.converged) cConv = false;
        tc.push_back(cbody.simTime);
        yc.push_back(cbody.displacement[candTip].x);
    }
    double freqC = estimateFrequencyFromZeroCrossings(tc, yc);
    std::snprintf(buf, sizeof(buf), "consistent mass steps=%d conv=%d freq=%.3f (ref %.3f, err %.3f%%)",
                  nc, cConv ? 1 : 0, freqC, fAnalytic,
                  100.0 * std::fabs(freqC - fAnalytic) / fAnalytic);
    ck(cConv && freqC > 0.0 && std::fabs(freqC - fAnalytic) / fAnalytic < 0.02,
       "implicit_consistent_mass_frequency", buf);
}

// =============================================================================================
// 9. J2 plasticity: radial return vs closed-form, plastic work, elastic unloading
// =============================================================================================
static void testPlasticity() {
    std::printf("\n=== 9. J2 plasticity: radial return, hardening, plastic work, unloading ===\n");
    Material mat;
    mat.name = "plastic_steel";
    mat.youngsModulusPa = 200.0e9;
    mat.poissonRatio = 0.30;
    mat.densityKgM3 = 7850.0;
    mat.yieldStressPa = 250.0e6;
    mat.hardeningModulusPa = 1.0e9;
    mat.ultimateVonMisesPa = 400.0e6;
    const double L = 1.0, W = 0.02, H = 0.02;
    const double E = mat.youngsModulusPa, nu = mat.poissonRatio;
    const double sy = mat.yieldStressPa, h = mat.hardeningModulusPa;
    TetMesh bar = makeBarMesh(L, W, H, 4, 1, 1);
    FEMBody body(bar, mat);
    const double eps1 = 0.003;
    applyUniaxialBarBC(body, L, W, H, true, eps1 * L);
    SolverOptions opt;
    opt.relativeTolerance = 1e-10;
    opt.maxIterations = 4000;
    SolverStats s1 = body.solveStaticNonlinear(opt);
    double sig1 = E * (sy + h * eps1) / (E + h);
    double ep1 = eps1 - sig1 / E;
    double eyy1 = -nu * sig1 / E - 0.5 * ep1;
    double Vtot = body.totalVolume();
    double maxDispErr = 0.0;
    for (size_t i = 0; i < bar.nodes.size(); ++i) {
        const Vec3& p = bar.nodes[i];
        Vec3 exact{eps1 * p.x, eyy1 * p.y, eyy1 * p.z};
        maxDispErr = std::max(maxDispErr, norm(body.displacement[i] - exact));
    }
    char buf[400];
    std::snprintf(buf, sizeof(buf), "conv=%d it=%d sig=%.4f MPa (ref %.4f) ep=%.6f (ref %.6f) maxDispErr=%.2e",
                  s1.converged ? 1 : 0, s1.iterations, body.elements[0].stress[0] / 1e6, sig1 / 1e6,
                  body.elements[0].equivPlasticStrain, ep1, maxDispErr);
    ck(s1.converged && s1.iterations <= 15 && rel(body.elements[0].stress[0], sig1, 1e-6) &&
           rel(body.elements[0].equivPlasticStrain, ep1, 1e-6) && maxDispErr < 1e-7,
       "plastic_bar_uniaxial_closed_form", buf);
    double wPlasticExact = Vtot * (sy * ep1 + 0.5 * h * ep1 * ep1);
    double eElasticExact = 0.5 * sig1 * sig1 / E * Vtot;
    double maxStressSpread = 0.0;
    bool uniformEp = true;
    for (const ElementState& st : body.elements) {
        maxStressSpread = std::max(maxStressSpread, std::fabs(st.stress[0] - sig1));
        if (std::fabs(st.equivPlasticStrain - ep1) > 1e-6 * ep1) uniformEp = false;
    }
    std::snprintf(buf, sizeof(buf), "plasticW=%.6f J (ref %.6f) elasticE=%.6f J (ref %.6f) spread=%.3e Pa",
                  body.plasticDissipationJ(), wPlasticExact, body.strainEnergyJ(), eElasticExact,
                  maxStressSpread);
    ck(uniformEp && maxStressSpread < 1e-2 && rel(body.plasticDissipationJ(), wPlasticExact, 1e-5) &&
           rel(body.strainEnergyJ(), eElasticExact, 1e-5) &&
           rel(body.elements[0].failureIndex, sig1 / mat.ultimateVonMisesPa, 1e-5),
       "plastic_work_energy_uniformity", buf);

    // Elastic unloading to eps2 < yield strain: stress drops to E (eps2 - ep1), ep unchanged.
    const double eps2 = 0.0025;
    for (int node : selectNodesOnPlane(bar, 0, L, 1e-9)) body.fixDof(node, 0, eps2 * L);
    SolverStats s2 = body.solveStaticNonlinear(opt);
    double sig2 = E * (eps2 - ep1);
    double eyy2 = -nu * sig2 / E - 0.5 * ep1;
    double maxErr2 = 0.0;
    for (size_t i = 0; i < bar.nodes.size(); ++i) {
        const Vec3& p = bar.nodes[i];
        Vec3 exact{eps2 * p.x, eyy2 * p.y, eyy2 * p.z};
        maxErr2 = std::max(maxErr2, norm(body.displacement[i] - exact));
    }
    std::snprintf(buf, sizeof(buf), "conv=%d it=%d sig2=%.4f MPa (ref %.4f) ep=%.6f (ref %.6f)",
                  s2.converged ? 1 : 0, s2.iterations, body.elements[0].stress[0] / 1e6, sig2 / 1e6,
                  body.elements[0].equivPlasticStrain, ep1);
    ck(s2.converged && rel(body.elements[0].stress[0], sig2, 1e-6) &&
           rel(body.elements[0].equivPlasticStrain, ep1, 1e-6) && maxErr2 < 1e-7 &&
           rel(body.plasticDissipationJ(), wPlasticExact, 1e-5),
       "plastic_bar_elastic_unloading", buf);

    // Plasticity disabled: same prescribed strain stays linear elastic (no plastic dissipation).
    FEMBody ebody(bar, mat);
    ebody.enablePlasticity = false;
    applyUniaxialBarBC(ebody, L, W, H, true, eps1 * L);
    SolverStats se = ebody.solveStaticNonlinear(opt);
    double sigEl = E * eps1;
    std::snprintf(buf, sizeof(buf), "conv=%d it=%d sig=%.4f MPa (ref %.4f) ep=%.2e", se.converged ? 1 : 0,
                  se.iterations, ebody.elements[0].stress[0] / 1e6, sigEl / 1e6,
                  ebody.elements[0].equivPlasticStrain);
    ck(se.converged && rel(ebody.elements[0].stress[0], sigEl, 1e-7) &&
           ebody.elements[0].equivPlasticStrain == 0.0 && ebody.plasticDissipationJ() == 0.0,
       "plasticity_disabled_linear_elastic", buf);
}

// =============================================================================================
// 10. Fracture: element deletion, partial deletion, stiffness degradation, manual deletion
// =============================================================================================
static void testFracture() {
    std::printf("\n=== 10. Fracture criteria: element deletion and stiffness degradation ===\n");
    const Material concrete = *findStandardMaterial("concrete_C30");
    const double L = 1.0, W = 0.05, H = 0.04;
    char buf[400];

    // (A) Whole bar over tensile strength -> all elements deleted.
    {
        TetMesh bar = makeBarMesh(L, W, H, 2, 1, 1);
        FEMBody body(bar, concrete);
        applyUniaxialBarBC(body, L, W, H, false);
        body.fracture.enabled = true;
        body.fracture.mode = FractureMode::ElementDeletion;
        const double T = 4.0e6;
        body.applySurfaceTraction(0, 1, L, Vec3{T, 0.0, 0.0});
        SolverOptions opt;
        opt.relativeTolerance = 1e-11;
        SolverStats s = body.solveStatic(opt);
        double Vbefore = body.totalVolume(true);
        int activeBefore = body.activeElementCount();
        double Fexpected = T / concrete.tensileStrengthPa;
        bool del = body.updateElementStates();
        double eventErr = 0.0;
        for (const FractureEvent& ev : body.fractureEvents) {
            eventErr = std::max(eventErr, std::fabs(ev.failureIndex - Fexpected));
            eventErr = std::max(eventErr, std::fabs(ev.vonMisesPa - T) / T);
            eventErr = std::max(eventErr, std::fabs(ev.maxPrincipalPa - T) / T);
        }
        std::snprintf(buf, sizeof(buf), "active %d->%d deleted=%d events=%zu F=%.4f (ref %.4f) eventErr=%.2e",
                      activeBefore, body.activeElementCount(), body.deletedElementCount,
                      body.fractureEvents.size(), body.fractureEvents.empty() ? 0.0 : body.fractureEvents[0].failureIndex,
                      Fexpected, eventErr);
        ck(s.converged && del && activeBefore == 12 && body.activeElementCount() == 0 &&
               body.deletedElementCount == 12 && body.fractureEvents.size() == 12 &&
               eventErr < 1e-6 && rel(Vbefore, concrete.densityKgM3 > 0 ? L * W * H : 0.0, 1e-12) &&
               body.totalVolume(true) == 0.0 && rel(body.totalVolume(false), Vbefore, 1e-12) &&
               body.totalMassKg() == 0.0 && body.strainEnergyJ() == 0.0,
           "overstress_bar_all_elements_deleted", buf);
        body.ensureSystem();
        SparseMatrixCSR A = body.assembleMatrix(1.0, 0.0);
        ck(body.systemDirty == false && A.frobeniusNorm() == 0.0,
           "deletion_reassembly_empty_stiffness", "K=0 after all elements deleted");
    }

    // (B) Sub-threshold tensile load must not fail.
    {
        TetMesh bar = makeBarMesh(L, W, H, 2, 1, 1);
        FEMBody body(bar, concrete);
        applyUniaxialBarBC(body, L, W, H, false);
        body.fracture.enabled = true;
        body.fracture.mode = FractureMode::ElementDeletion;
        const double T = 2.0e6;
        body.applySurfaceTraction(0, 1, L, Vec3{T, 0.0, 0.0});
        SolverOptions opt;
        opt.relativeTolerance = 1e-11;
        body.solveStatic(opt);
        bool del = body.updateElementStates();
        std::snprintf(buf, sizeof(buf), "F=%.4f (ref %.4f) active=%d events=%zu",
                      body.elements[0].failureIndex, T / concrete.tensileStrengthPa,
                      body.activeElementCount(), body.fractureEvents.size());
        ck(!del && body.activeElementCount() == 12 && body.fractureEvents.empty() &&
               rel(body.elements[0].failureIndex, T / concrete.tensileStrengthPa, 1e-6),
           "subthreshold_load_no_failure", buf);
    }

    // (C) Partial deletion in cantilever bending: stress-concentrated root elements fail while
    // remaining elements keep the body active. Threshold is selected from the elastic probe.
    {
        const double Lb = 1.0, Wb = 0.05, Hb = 0.05, P = 1000.0;
        TetMesh beam = makeBarMesh(Lb, Wb, Hb, 6, 2, 2);
        FEMBody body(beam, concrete);
        body.fixPlane(0, 0.0);
        int tip = findNode(beam, Vec3{Lb, Wb * 0.5, Hb * 0.5});
        body.addNodalForce(tip, Vec3{0.0, -P, 0.0});
        SolverOptions opt;
        opt.relativeTolerance = 1e-10;
        opt.maxIterations = 12000;
        body.solveStatic(opt);
        double maxP = 0.0;
        for (const ElementState& st : body.elements) maxP = std::max(maxP, st.maxPrincipalStressPa);
        Material brittle = concrete;
        brittle.name = "brittle_probe_threshold";
        brittle.tensileStrengthPa = 0.70 * maxP;
        brittle.compressiveStrengthPa = 0.0;
        brittle.ultimateVonMisesPa = 0.0;
        brittle.fracturePlasticStrain = 0.0;
        body.setMaterial(brittle);  // preserves constraints and nodal loads; resets state
        body.fracture.enabled = true;
        body.fracture.mode = FractureMode::ElementDeletion;
        SolverStats s = body.solveStatic(opt);
        int predicted = 0;
        for (const ElementState& st : body.elements) if (st.failureIndex > 1.0) ++predicted;
        double Vbefore = body.totalVolume(true);
        double mBefore = body.totalMassKg();
        int total = body.tetCount();
        bool del = body.updateElementStates();
        double Vafter = body.totalVolume(true);
        double mAfter = body.totalMassKg();
        std::snprintf(buf, sizeof(buf), "maxP=%.2f MPa thr=%.2f MPa predicted=%d deleted=%d active=%d/%d V %.6f->%.6f",
                      maxP / 1e6, brittle.tensileStrengthPa / 1e6, predicted, body.deletedElementCount,
                      body.activeElementCount(), total, Vbefore, Vafter);
        ck(s.converged && maxP > 0.0 && predicted >= 1 && predicted < total && del &&
               body.deletedElementCount == predicted && body.activeElementCount() == total - predicted &&
               body.fractureEvents.size() == static_cast<size_t>(predicted) && Vafter < Vbefore &&
               mAfter < mBefore && rel(mAfter, mBefore - brittle.densityKgM3 * (Vbefore - Vafter), 1e-10),
           "cantilever_partial_element_deletion", buf);
        body.ensureSystem();
        SparseMatrixCSR A = body.assembleMatrix(1.0, 0.0);
        ck(A.n == body.freeDofs && A.isSymmetric(1e-9) && A.frobeniusNorm() > 0.0,
           "partial_deletion_reassembled_system", "remaining active stiffness symmetric SPD");
    }

    // (D) Stiffness degradation mode: damage D = 1 - exp(-(F-1)/s), stress/energy scaled.
    {
        Material conc = concrete;
        TetMesh bar = makeBarMesh(L, W, H, 2, 1, 1);
        FEMBody body(bar, conc);
        applyUniaxialBarBC(body, L, W, H, false);
        body.fracture.enabled = true;
        body.fracture.mode = FractureMode::StiffnessDegradation;
        body.fracture.damageSoftening = 0.2;
        const double T = 4.0e6;
        body.applySurfaceTraction(0, 1, L, Vec3{T, 0.0, 0.0});
        SolverOptions opt;
        opt.relativeTolerance = 1e-11;
        body.solveStatic(opt);
        double seBefore = body.strainEnergyJ();
        double F = T / conc.tensileStrengthPa;
        double Dexp = 1.0 - std::exp(-(F - 1.0) / 0.2);
        double factorExp = std::max(1.0 - Dexp, body.fracture.residualStiffnessFraction);
        bool del1 = body.updateElementStates();
        bool del2 = body.updateElementStates();
        double maxDErr = 0.0, maxStressErr = 0.0, maxFactorErr = 0.0;
        for (int e = 0; e < body.tetCount(); ++e) {
            maxDErr = std::max(maxDErr, std::fabs(body.elements[e].damage - Dexp));
            maxStressErr = std::max(maxStressErr, std::fabs(body.elements[e].stress[0] - factorExp * T));
            maxFactorErr = std::max(maxFactorErr, std::fabs(body.damageFactor(e) - factorExp));
        }
        std::snprintf(buf, sizeof(buf), "D=%.6f (ref %.6f) factor=%.6f stress=%.4f MPa (ref %.4f) E=%.5f J (ref %.5f)",
                      body.elements[0].damage, Dexp, body.damageFactor(0),
                      body.elements[0].stress[0] / 1e6, factorExp * T / 1e6, body.strainEnergyJ(),
                      factorExp * seBefore);
        ck(!del1 && !del2 && body.activeElementCount() == 12 && body.fractureEvents.empty() &&
               body.damagedElementCount(0.0) == 12 && maxDErr < 1e-9 && maxStressErr < 1e-2 &&
               maxFactorErr < 1e-9 && rel(body.strainEnergyJ(), factorExp * seBefore, 1e-9),
           "stiffness_degradation_exponential_softening", buf);
        double beforeD = body.elements[0].damage;
        body.updateElementStates();
        ck(rel(body.elements[0].damage, beforeD, 1e-12), "degradation_damage_monotonic_idempotent", "");
    }

    // (E) Manual single-element deactivation updates volume, mass and events.
    {
        TetMesh cube = makeCubeMesh(0.1, 1);
        FEMBody body(cube, concrete);
        double V0 = body.geometry[0].volume;
        double Vtot = body.totalVolume(false);
        double m0 = body.totalMassKg();
        bool d1 = body.deactivateElement(0);
        bool d2 = body.deactivateElement(0);
        std::snprintf(buf, sizeof(buf), "V %.8f -> %.8f (dV=%.8f) m %.6f -> %.6f events=%zu", Vtot,
                      body.totalVolume(true), V0, m0, body.totalMassKg(), body.fractureEvents.size());
        ck(d1 && !d2 && body.activeElementCount() == 5 && body.deletedElementCount == 1 &&
               body.fractureEvents.size() == 1 && body.fractureEvents[0].element == 0 &&
               rel(body.totalVolume(true), Vtot - V0, 1e-12) && rel(body.totalMassKg(), m0 - concrete.densityKgM3 * V0, 1e-12),
           "manual_element_deactivation_bookkeeping", buf);
    }

    // (F) Compressive principal criterion: uniaxial compression of concrete at -200 MPa.
    {
        TetMesh bar = makeBarMesh(L, W, H, 2, 1, 1);
        FEMBody body(bar, concrete);
        applyUniaxialBarBC(body, L, W, H, false);
        body.fracture.enabled = true;
        body.fracture.mode = FractureMode::ElementDeletion;
        const double Tc = -200.0e6;
        body.applySurfaceTraction(0, 1, L, Vec3{Tc, 0.0, 0.0});
        SolverOptions opt;
        opt.relativeTolerance = 1e-11;
        body.solveStatic(opt);
        double Fexp = 200.0e6 / concrete.compressiveStrengthPa;
        bool del = body.updateElementStates();
        std::snprintf(buf, sizeof(buf), "F=%.4f (ref %.4f) deleted=%d events=%zu",
                      body.fractureEvents.empty() ? 0.0 : body.fractureEvents[0].failureIndex, Fexp,
                      body.deletedElementCount, body.fractureEvents.size());
        ck(del && body.activeElementCount() == 0 && body.deletedElementCount == 12 &&
               body.fractureEvents.size() == 12 &&
               rel(body.fractureEvents[0].failureIndex, Fexp, 1e-6),
           "compressive_principal_failure_criterion", buf);
    }

    // (G) von Mises criterion and combined plastic-strain criterion.
    {
        TetMesh bar = makeBarMesh(L, W, H, 2, 1, 1);
        Material vmMat = concrete;
        vmMat.tensileStrengthPa = 0.0;
        vmMat.compressiveStrengthPa = 0.0;
        vmMat.ultimateVonMisesPa = 100.0e6;
        FEMBody body(bar, vmMat);
        applyUniaxialBarBC(body, L, W, H, false);
        body.fracture.enabled = true;
        body.fracture.mode = FractureMode::ElementDeletion;
        const double T = 120.0e6;
        body.applySurfaceTraction(0, 1, L, Vec3{T, 0.0, 0.0});
        SolverOptions opt;
        opt.relativeTolerance = 1e-11;
        body.solveStatic(opt);
        bool del = body.updateElementStates();
        std::snprintf(buf, sizeof(buf), "vm=%.2f MPa F=%.3f (ref 1.2) deleted=%d",
                      body.fractureEvents.empty() ? 0.0 : body.fractureEvents[0].vonMisesPa / 1e6,
                      body.fractureEvents.empty() ? 0.0 : body.fractureEvents[0].failureIndex,
                      body.deletedElementCount);
        ck(del && body.activeElementCount() == 0 && body.fractureEvents.size() == 12 &&
               rel(body.fractureEvents[0].failureIndex, 1.2, 1e-6),
           "von_mises_failure_criterion", buf);

        Material psMat;
        psMat.name = "plastic_fracture";
        psMat.youngsModulusPa = 200.0e9;
        psMat.poissonRatio = 0.30;
        psMat.densityKgM3 = 7850.0;
        psMat.yieldStressPa = 250.0e6;
        psMat.hardeningModulusPa = 1.0e9;
        psMat.fracturePlasticStrain = 0.001;
        TetMesh bar2 = makeBarMesh(L, W, H, 2, 1, 1);
        FEMBody pbody(bar2, psMat);
        pbody.fracture.enabled = true;
        pbody.fracture.mode = FractureMode::ElementDeletion;
        pbody.fracture.useTensilePrincipal = false;
        pbody.fracture.useCompressivePrincipal = false;
        pbody.fracture.useVonMises = false;
        pbody.fracture.usePlasticStrain = true;
        applyUniaxialBarBC(pbody, L, W, H, true, 0.003 * L);
        SolverStats pst = pbody.solveStaticNonlinear(opt);
        double sigP = 200e9 * (250e6 + 1e9 * 0.003) / (200e9 + 1e9);
        double epP = 0.003 - sigP / 200e9;
        std::snprintf(buf, sizeof(buf), "conv=%d deleted=%d events=%zu ep=%.6f (ref %.6f) F=%.4f",
                      pst.converged ? 1 : 0, pbody.deletedElementCount, pbody.fractureEvents.size(),
                      pbody.fractureEvents.empty() ? 0.0 : pbody.fractureEvents[0].equivPlasticStrain, epP,
                      pbody.fractureEvents.empty() ? 0.0 : pbody.fractureEvents[0].failureIndex);
        ck(pst.converged && pbody.activeElementCount() == 0 && pbody.deletedElementCount == 12 &&
               pbody.fractureEvents.size() == 12 &&
               rel(pbody.fractureEvents[0].equivPlasticStrain, epP, 1e-5) &&
               rel(pbody.fractureEvents[0].failureIndex, epP / 0.001, 1e-5),
           "plastic_strain_failure_deletion_cycle", buf);
    }

    // (H) Stiffness degradation with deleteFullyDamaged removes fully softened elements.
    {
        TetMesh bar = makeBarMesh(L, W, H, 2, 1, 1);
        FEMBody body(bar, concrete);
        applyUniaxialBarBC(body, L, W, H, false);
        body.fracture.enabled = true;
        body.fracture.mode = FractureMode::StiffnessDegradation;
        body.fracture.damageSoftening = 1e-6;
        body.fracture.deleteFullyDamaged = true;
        body.applySurfaceTraction(0, 1, L, Vec3{4.0e6, 0.0, 0.0});
        SolverOptions opt;
        opt.relativeTolerance = 1e-11;
        body.solveStatic(opt);
        double factorBefore = body.damageFactor(0);
        bool del = body.updateElementStates();
        std::snprintf(buf, sizeof(buf), "factorBefore=%.6f (floor %.1e) deleted=%d", factorBefore,
                      body.fracture.residualStiffnessFraction, body.deletedElementCount);
        ck(del && body.activeElementCount() == 0 && body.deletedElementCount == 12 &&
               body.fractureEvents.size() == 12 && factorBefore > 0.0,
           "degrade_mode_delete_fully_damaged", buf);
    }
}

// =============================================================================================
// 11. Critical time step, element eigenvalue and explicit CFL stability limit
// =============================================================================================
static void testCfl() {
    std::printf("\n=== 11. Element eigenvalue, critical time step and CFL stability ===\n");
    const Material steel = *findStandardMaterial("structural_steel_A36");
    TetMesh c1 = makeCubeMesh(0.1, 1);
    TetMesh c2 = makeCubeMesh(0.1, 2);
    FEMBody b1(c1, steel), b2(c2, steel);
    double dt1 = b1.criticalTimeStep();
    double dt2 = b2.criticalTimeStep();
    char buf[400];
    std::snprintf(buf, sizeof(buf), "dt1=%.6e s dt2=%.6e s ratio=%.9f (ref 2)", dt1, dt2, dt1 / dt2);
    ck(dt1 > 0.0 && std::isfinite(dt1) && rel(dt1 / dt2, 2.0, 1e-8), "critical_step_scales_with_h", buf);
    b1.refreshElementEigenvalues();
    bool allPos = b1.elemMaxEigenvalueCache.size() == 6;
    for (double v : b1.elemMaxEigenvalueCache) if (!(v > 0.0)) allPos = false;
    std::snprintf(buf, sizeof(buf), "lambda_max=%.6e 1/s^2 dtcrit=%.4e s suggested(0.5)=%.4e s",
                  b1.elementMaxEigenvalue(0), dt1, b1.suggestedTimeStep(0.5));
    ck(allPos && rel(b1.suggestedTimeStep(0.5), 0.5 * dt1, 1e-12), "element_eigenvalue_cache", buf);

    // Stable explicit integration at 0.5 dt_crit with fixed node 0.
    auto run = [&](double safety, int steps, double& ratioOut) {
        FEMBody sb(c1, steel);
        sb.fixNode(0);
        for (int i = 0; i < sb.nodeCount(); ++i) {
            sb.displacement[i] = Vec3{1.0e-6 * c1.nodes[i].x / 0.1, 0.0, 0.0};
        }
        sb.recoverAll();
        double E0 = sb.totalEnergyJ();
        double dt = safety * sb.criticalTimeStep();
        for (int step = 0; step < steps; ++step) sb.stepExplicit(dt);
        double E = sb.totalEnergyJ();
        ratioOut = std::isfinite(E) && E0 > 0.0 ? E / E0 : std::numeric_limits<double>::infinity();
    };
    double ratioStable = 0.0, ratioUnstable = 0.0;
    run(0.25, 400, ratioStable);
    run(1.5, 400, ratioUnstable);
    std::snprintf(buf, sizeof(buf), "stable(0.25 dtcr, 400 steps) E/E0=%.6f; unstable(1.5 dtcr) E/E0=%.3e",
                  ratioStable, ratioUnstable);
    ck(std::isfinite(ratioStable) && std::fabs(ratioStable - 1.0) < 0.05 &&
           (!std::isfinite(ratioUnstable) || ratioUnstable > 1e3),
       "explicit_cfl_stable_vs_unstable", buf);
}

// =============================================================================================
// 12. Sparse CSR/PCG sanity and BC/assembly operator consistency
// =============================================================================================
static void testSparseAndApi() {
    std::printf("\n=== 12. Sparse CSR, PCG, BC API and operator consistency ===\n");
    SparseMatrixCSR A;
    A.n = 4;
    A.rowPtr = {0, 2, 5, 8, 10};
    A.colIdx = {0, 1, 0, 1, 2, 1, 2, 3, 2, 3};
    A.values = {4, -1, -1, 4, -1, -1, 4, -1, -1, 4};
    std::vector<double> x = {1, 2, 3, 4}, y;
    A.multiply(x, y);
    char buf[400];
    bool multOk = std::fabs(y[0] - 2.0) < 1e-14 && std::fabs(y[1] - 4.0) < 1e-14 &&
                  std::fabs(y[2] - 6.0) < 1e-14 && std::fabs(y[3] - 13.0) < 1e-14;
    std::snprintf(buf, sizeof(buf), "y=(%.1f,%.1f,%.1f,%.1f) ||A||=%.6f (ref %.6f)", y[0], y[1], y[2],
                  y[3], A.frobeniusNorm(), std::sqrt(70.0));
    ck(multOk && rel(A.frobeniusNorm(), std::sqrt(70.0), 1e-12) && A.isSymmetric(1e-12) &&
           std::fabs(A.get(1, 2) + 1.0) < 1e-15 && A.get(2, 0) == 0.0,
       "csr_multiply_get_symmetry_frobenius", buf);
    SparseMatrixCSR An = A;
    An.values[1] = -2.0;
    ck(!An.isSymmetric(1e-12), "csr_detects_asymmetry", "");
    std::vector<double> b = {2.0, 4.0, 6.0, 13.0};  // A * (1,2,3,4)
    std::vector<double> xs(4, 0.0);
    SolverOptions opt;
    opt.relativeTolerance = 1e-13;
    SolverStats st = solvePCG(A, b, xs, opt);
    double err = 0.0;
    for (int i = 0; i < 4; ++i) err = std::max(err, std::fabs(xs[i] - x[i]));
    std::snprintf(buf, sizeof(buf), "it=%d rel=%.2e err=%.2e conv=%d", st.iterations, st.relativeResidual,
                  err, st.converged ? 1 : 0);
    ck(st.converged && err < 1e-10 && st.relativeResidual < 1e-12, "pcg_recovers_exact_solution", buf);
    std::vector<double> zeroB(4, 0.0), xz(4, 0.0);
    SolverStats szt = solvePCG(A, zeroB, xz, opt);
    ck(szt.converged && szt.iterations == 0, "pcg_zero_rhs", "");

    const Material steel = *findStandardMaterial("structural_steel_A36");
    TetMesh cube = makeCubeMesh(0.1, 1);
    FEMBody body(cube, steel);
    body.ensureSystem();
    int free0 = body.freeDofs;
    body.fixPlane(0, 0.0);
    body.ensureSystem();
    int freePlane = body.freeDofs;
    body.clearBCs();
    body.ensureSystem();
    int freeCleared = body.freeDofs;
    body.fixNode(0);
    body.setNodeDisplacement(1, Vec3{1e-4, -2e-4, 3e-4});
    body.ensureSystem();
    int freeMixed = body.freeDofs;
    Vec3 u1 = body.displacement[1];
    body.clearBCs();
    body.ensureSystem();
    std::snprintf(buf, sizeof(buf), "free %d -> plane %d -> cleared %d -> mixed %d; u1=(%.1e,%.1e,%.1e)",
                  free0, freePlane, freeCleared, freeMixed, u1.x, u1.y, u1.z);
    ck(free0 == 24 && freePlane == 12 && freeCleared == 24 && freeMixed == 18 &&
           std::fabs(u1.x - 1e-4) < 1e-15 && std::fabs(u1.z - 3e-4) < 1e-15,
       "dirichlet_api_free_dof_counts", buf);

    // Assemble CSR K and compare with matrix-free applyStiffness; same for consistent mass.
    std::vector<Vec3> xv(static_cast<size_t>(body.nodeCount()));
    for (int i = 0; i < body.nodeCount(); ++i) {
        double t = 0.1 + 0.01 * i;
        xv[i] = Vec3{std::sin(t), std::cos(1.3 * t), std::sin(0.7 * t) + 0.2};
    }
    std::vector<Vec3> yK, yM;
    body.applyStiffness(xv, yK);
    body.useConsistentMass = true;
    body.applyMass(xv, yM);
    SparseMatrixCSR K = body.assembleMatrix(1.0, 0.0);
    SparseMatrixCSR M = body.assembleMatrix(0.0, 1.0);
    std::vector<double> xf(3 * body.nodeCount()), yKc, yMc;
    for (int i = 0; i < body.nodeCount(); ++i) {
        xf[3 * i + 0] = xv[i].x;
        xf[3 * i + 1] = xv[i].y;
        xf[3 * i + 2] = xv[i].z;
    }
    // freeDofs order is dof 0..3n-1 because all DOFs are free here.
    K.multiply(xf, yKc);
    M.multiply(xf, yMc);
    double errK = 0.0, errM = 0.0;
    for (int i = 0; i < body.nodeCount(); ++i) {
        errK = std::max(errK, std::fabs(yK[i].x - yKc[3 * i + 0]));
        errK = std::max(errK, std::fabs(yK[i].y - yKc[3 * i + 1]));
        errK = std::max(errK, std::fabs(yK[i].z - yKc[3 * i + 2]));
        errM = std::max(errM, std::fabs(yM[i].x - yMc[3 * i + 0]));
        errM = std::max(errM, std::fabs(yM[i].y - yMc[3 * i + 1]));
        errM = std::max(errM, std::fabs(yM[i].z - yMc[3 * i + 2]));
    }
    std::snprintf(buf, sizeof(buf), "K symmetric=%d ||K||=%.3e nnz=%d max|Kx-CSR|=%.2e max|Mx-CSR|=%.2e",
                  K.isSymmetric(1e-12) ? 1 : 0, K.frobeniusNorm(), K.nonZeros(), errK, errM);
    ck(K.isSymmetric(1e-12) && K.n == 24 && errK < 1e-3 && errM < 1e-12 && M.isSymmetric(1e-12),
       "sparse_assembly_matches_matrix_free_operators", buf);
}

int main() {
    auto t0 = std::chrono::steady_clock::now();
    testMaterials();
    testMeshes();
    testElementKinematics();
    testStaticUniaxialBar();
    testGravityBar();
    testCantileverBending();
    testExplicitVibrationAndEnergy();
    testImplicitNewmark();
    testPlasticity();
    testFracture();
    testCfl();
    testSparseAndApi();
    auto t1 = std::chrono::steady_clock::now();
    double secs = std::chrono::duration<double>(t1 - t0).count();
    std::printf("\n==== SUMMARY: %d passed, %d failed, %.3f s ====\n", gPass, gFail, secs);
    return gFail == 0 ? 0 : 1;
}
