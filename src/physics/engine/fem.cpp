// Engine-owned 3D finite-element solid mechanics implementation (SI; standard C++ only).
#include "physics/engine/fem.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <utility>

namespace tl::phys::fem {

// =============================================================================================
// Material constants
// =============================================================================================
double lameLambda(const Material& m) {
    return m.youngsModulusPa * m.poissonRatio /
           ((1.0 + m.poissonRatio) * (1.0 - 2.0 * m.poissonRatio));
}
double lameMu(const Material& m) {
    return m.youngsModulusPa / (2.0 * (1.0 + m.poissonRatio));
}
double bulkModulus(const Material& m) {
    return m.youngsModulusPa / (3.0 * (1.0 - 2.0 * m.poissonRatio));
}
double longitudinalWaveSpeed(const Material& m) {
    return std::sqrt((lameLambda(m) + 2.0 * lameMu(m)) / m.densityKgM3);
}
double shearWaveSpeed(const Material& m) {
    return std::sqrt(lameMu(m) / m.densityKgM3);
}

// Reference-table material constants. Sources:
//  [Callister] W.D. Callister, Materials Science and Engineering: An Introduction, 9th ed.
//              (Wiley, 2014), Tables 6.1 / 7.1 (moduli, Poisson ratios, densities, yield/UTS).
//  [ASM]       ASM Handbook Vol. 2: Properties and Selection: Nonferrous Alloys and Special-
//              Purpose Materials (ASM International, 1990) typical room-temperature values.
//  [Toolbox]   Engineering ToolBox "Young's Modulus - Tensile and Yield Strength for common
//              Materials" / "Density of Metals" (typical handbook values, accessed 2024).
//  [FPL]       Forest Products Laboratory, Wood Handbook: Wood as an Engineering Material,
//              FPL-GTR-190 (2010), Ch. 5, Tables 5-1/5-2: white oak MOE 1.78e6 psi = 12.3 GPa,
//              density 47 lb/ft3 = 753-770 kg/m3, UTS parallel to grain ~ 15,000 psi = 103 MPa.
//  [Goodman]   R.E. Goodman, Introduction to Rock Mechanics, 2nd ed. (Wiley, 1989), Ch. 5:
//              granite E ~ 50 GPa, nu ~ 0.25, compressive strength ~ 130-200 MPa, tensile
//              ~ 7-15 MPa; basalt E ~ 60 GPa, limestone E ~ 35 GPa (typical ranges).
//  [Concrete]  Mindess, Young & Darwin, Concrete, 2nd ed. (Prentice Hall, 2003): C30 normal-
//              weight concrete E ~ 30 GPa, nu ~ 0.2, f'c = 30 MPa, f_t ~ 3 MPa.
//  [Ashby]     M.F. Ashby, Materials Selection in Mechanical Design, 4th ed. (Butterworth-
//              Heinemann, 2011), material property charts: soda-lime glass E ~ 70 GPa,
//              nu 0.22, tensile strength 40-70 MPa; PMMA E ~ 3.1 GPa, nu 0.37, rho 1190;
//              cortical bone E ~ 18 GPa, tensile ~ 130 MPa; alumina E 380 GPa, nu 0.26;
//              ice E 9.3 GPa, nu 0.33, tensile ~ 2 MPa; diamond E 1140 GPa, nu 0.07.
const std::vector<Material>& standardMaterials() {
    static const std::vector<Material> mats = [] {
        std::vector<Material> v;
        auto add = [&](const char* name, double E, double nu, double rho,
                       double yield, double H, double st, double sc, double su, double ef) {
            Material m;
            m.name = name;
            m.youngsModulusPa = E;
            m.poissonRatio = nu;
            m.densityKgM3 = rho;
            m.yieldStressPa = yield;
            m.hardeningModulusPa = H;
            m.tensileStrengthPa = st;
            m.compressiveStrengthPa = sc;
            m.ultimateVonMisesPa = su;
            m.fracturePlasticStrain = ef;
            v.push_back(m);
        };
        // Ductile metals (Callister / ASM / Engineering ToolBox typical room-temperature values)
        // A36 structural steel: E=200 GPa, nu=0.30, rho=7850, Sy=250 MPa, Su=400-450 MPa;
        // hardening slope ~1 GPa over the 250->450 MPa plastic range.
        add("structural_steel_A36", 200.0e9, 0.30, 7850.0, 250.0e6, 1.0e9, 450.0e6, 0.0, 450.0e6, 0.20);
        // 304 stainless steel: E=193 GPa, nu=0.29, rho=8000, Sy=215 MPa, Su=505 MPa.
        add("stainless_steel_304", 193.0e9, 0.29, 8000.0, 215.0e6, 1.2e9, 505.0e6, 0.0, 505.0e6, 0.40);
        // 6061-T6 aluminium: E=68.9 GPa, nu=0.33, rho=2700, Sy=276 MPa, Su=310 MPa.
        add("aluminium_6061_T6", 68.9e9, 0.33, 2700.0, 276.0e6, 0.5e9, 310.0e6, 0.0, 310.0e6, 0.12);
        // C11000 copper (annealed): E=110 GPa, nu=0.34, rho=8960, Sy=70 MPa, Su=220 MPa.
        add("copper_C110", 110.0e9, 0.34, 8960.0, 70.0e6, 0.4e9, 220.0e6, 0.0, 220.0e6, 0.35);
        // Ti-6Al-4V: E=113.8 GPa, nu=0.342, rho=4430, Sy=880 MPa, Su=950 MPa.
        add("titanium_Ti6Al4V", 113.8e9, 0.342, 4430.0, 880.0e6, 1.5e9, 950.0e6, 0.0, 950.0e6, 0.14);
        // C36000 free-cutting brass: E=100 GPa, nu=0.34, rho=8500, Sy=124 MPa, Su=338 MPa.
        add("brass_C360", 100.0e9, 0.34, 8500.0, 124.0e6, 0.8e9, 338.0e6, 0.0, 338.0e6, 0.25);
        // AZ31B magnesium: E=45 GPa, nu=0.29, rho=1770, Sy=200 MPa, Su=262 MPa.
        add("magnesium_AZ31", 45.0e9, 0.29, 1770.0, 200.0e6, 0.6e9, 262.0e6, 0.0, 262.0e6, 0.10);
        // Brittle rocks / ceramics / glasses (Goodman; Ashby) - failure by principal stress.
        add("granite", 50.0e9, 0.25, 2700.0, 0.0, 0.0, 10.0e6, 150.0e6, 0.0, 0.0);
        add("basalt", 60.0e9, 0.25, 2900.0, 0.0, 0.0, 15.0e6, 200.0e6, 0.0, 0.0);
        add("limestone", 35.0e9, 0.28, 2500.0, 0.0, 0.0, 7.0e6, 100.0e6, 0.0, 0.0);
        add("concrete_C30", 30.0e9, 0.20, 2400.0, 0.0, 0.0, 3.0e6, 30.0e6, 0.0, 0.0);
        add("soda_lime_glass", 70.0e9, 0.22, 2500.0, 0.0, 0.0, 50.0e6, 1000.0e6, 0.0, 0.0);
        add("white_oak_along_grain", 12.3e9, 0.35, 770.0, 0.0, 0.0, 95.0e6, 50.0e6, 0.0, 0.0);
        add("PMMA_acrylic", 3.1e9, 0.37, 1190.0, 0.0, 0.0, 70.0e6, 110.0e6, 0.0, 0.0);
        add("cortical_bone", 18.0e9, 0.30, 1900.0, 0.0, 0.0, 130.0e6, 190.0e6, 0.0, 0.0);
        add("alumina_ceramic", 380.0e9, 0.26, 3950.0, 0.0, 0.0, 250.0e6, 2500.0e6, 0.0, 0.0);
        add("ice_0C", 9.3e9, 0.33, 917.0, 0.0, 0.0, 2.0e6, 5.0e6, 0.0, 0.0);
        add("diamond", 1140.0e9, 0.07, 3515.0, 0.0, 0.0, 1200.0e6, 7000.0e6, 0.0, 0.0);
        return v;
    }();
    return mats;
}

const Material* findStandardMaterial(const std::string& name) {
    for (const Material& m : standardMaterials()) {
        if (m.name == name) return &m;
    }
    return nullptr;
}

// =============================================================================================
// Symmetric eigenvalue helper (cyclic Jacobi; deterministic)
// =============================================================================================
static void jacobiEigenSymmetric(double* A, int n, double* eig) {
    for (int sweep = 0; sweep < 70; ++sweep) {
        double off = 0.0;
        double diag = 0.0;
        for (int i = 0; i < n; ++i) {
            diag += A[i * n + i] * A[i * n + i];
            for (int j = i + 1; j < n; ++j) off += A[i * n + j] * A[i * n + j];
        }
        if (off <= 1e-28 * (diag + 1e-300) || off < 1e-300) break;
        for (int p = 0; p < n - 1; ++p) {
            for (int q = p + 1; q < n; ++q) {
                double apq = A[p * n + q];
                if (std::fabs(apq) < 1e-300) continue;
                double app = A[p * n + p];
                double aqq = A[q * n + q];
                double tau = (aqq - app) / (2.0 * apq);
                double t = (tau >= 0.0 ? 1.0 : -1.0) / (std::fabs(tau) + std::sqrt(1.0 + tau * tau));
                double c = 1.0 / std::sqrt(1.0 + t * t);
                double s = t * c;
                for (int k = 0; k < n; ++k) {
                    if (k == p || k == q) continue;
                    double akp = A[k * n + p];
                    double akq = A[k * n + q];
                    double nkp = c * akp - s * akq;
                    double nkq = s * akp + c * akq;
                    A[k * n + p] = nkp;
                    A[k * n + q] = nkq;
                    A[p * n + k] = nkp;
                    A[q * n + k] = nkq;
                }
                A[p * n + p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
                A[q * n + q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
                A[p * n + q] = 0.0;
                A[q * n + p] = 0.0;
            }
        }
    }
    for (int i = 0; i < n; ++i) eig[i] = A[i * n + i];
}

// =============================================================================================
// Tetrahedral mesh geometry, builders and boundary topology
// =============================================================================================
static TetGeometry computeTetGeometryImpl(const TetMesh& mesh, int e) {
    TetGeometry g;
    if (e < 0 || e >= static_cast<int>(mesh.tets.size())) return g;
    const auto& t = mesh.tets[e];
    const Vec3& x0 = mesh.nodes[t[0]];
    const Vec3& x1 = mesh.nodes[t[1]];
    const Vec3& x2 = mesh.nodes[t[2]];
    const Vec3& x3 = mesh.nodes[t[3]];
    g.centroid = (x0 + x1 + x2 + x3) * 0.25;
    Vec3 e1 = x1 - x0, e2 = x2 - x0, e3 = x3 - x0;
    double det = dot(e1, cross(e2, e3));
    g.volume = det / 6.0;
    if (std::fabs(det) < 1e-300) {
        g.volume = 0.0;
        for (int a = 0; a < 4; ++a) g.gradN[a] = {};
        return g;
    }
    // J has columns e1, e2, e3; rows of J^{-1} are grad(xi), grad(eta), grad(zeta).
    double j00 = e1.x, j01 = e2.x, j02 = e3.x;
    double j10 = e1.y, j11 = e2.y, j12 = e3.y;
    double j20 = e1.z, j21 = e2.z, j22 = e3.z;
    double invDet = 1.0 / det;
    Vec3 g1{(j11 * j22 - j12 * j21) * invDet,
            (j02 * j21 - j01 * j22) * invDet,
            (j01 * j12 - j02 * j11) * invDet};
    Vec3 g2{(j12 * j20 - j10 * j22) * invDet,
            (j00 * j22 - j02 * j20) * invDet,
            (j02 * j10 - j00 * j12) * invDet};
    Vec3 g3{(j10 * j21 - j11 * j20) * invDet,
            (j01 * j20 - j00 * j21) * invDet,
            (j00 * j11 - j01 * j10) * invDet};
    g.gradN[0] = -(g1 + g2 + g3);
    g.gradN[1] = g1;
    g.gradN[2] = g2;
    g.gradN[3] = g3;
    return g;
}

double TetMesh::signedTetVolume(int t) const {
    if (t < 0 || t >= static_cast<int>(tets.size())) return 0.0;
    const auto& tet = tets[t];
    for (int a = 0; a < 4; ++a) {
        if (tet[a] < 0 || tet[a] >= static_cast<int>(nodes.size())) return 0.0;
    }
    const Vec3& x0 = nodes[tet[0]];
    return dot(nodes[tet[1]] - x0, cross(nodes[tet[2]] - x0, nodes[tet[3]] - x0)) / 6.0;
}

double TetMesh::totalVolume() const {
    double v = 0.0;
    for (int t = 0; t < static_cast<int>(tets.size()); ++t) v += signedTetVolume(t);
    return v;
}

void TetMesh::orientPositive() {
    for (int t = 0; t < static_cast<int>(tets.size()); ++t) {
        if (signedTetVolume(t) < 0.0) std::swap(tets[t][2], tets[t][3]);
    }
}

bool TetMesh::validate(std::string* reason) const {
    auto fail = [&](const char* msg) {
        if (reason) *reason = msg;
        return false;
    };
    if (nodes.empty() || tets.empty()) return fail("mesh has no nodes or no tetrahedra");
    for (const Vec3& p : nodes) {
        if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z))
            return fail("non-finite node coordinate");
    }
    const int nNodes = static_cast<int>(nodes.size());
    for (int t = 0; t < static_cast<int>(tets.size()); ++t) {
        const auto& tet = tets[t];
        for (int a = 0; a < 4; ++a) {
            if (tet[a] < 0 || tet[a] >= nNodes) return fail("tetrahedron node index out of range");
            for (int b = a + 1; b < 4; ++b) {
                if (tet[a] == tet[b]) return fail("tetrahedron has repeated node");
            }
        }
        if (!(signedTetVolume(t) > 1e-18)) return fail("tetrahedron has non-positive volume");
    }
    if (reason) reason->clear();
    return true;
}

TetMesh makeBoxMesh(double sx, double sy, double sz, int nx, int ny, int nz) {
    if (nx < 1) nx = 1;
    if (ny < 1) ny = 1;
    if (nz < 1) nz = 1;
    TetMesh mesh;
    const int px = nx + 1, py = ny + 1, pz = nz + 1;
    mesh.nodes.reserve(static_cast<size_t>(px) * py * pz);
    auto nodeIndex = [px, py](int i, int j, int k) { return i + px * (j + py * k); };
    for (int k = 0; k < pz; ++k) {
        for (int j = 0; j < py; ++j) {
            for (int i = 0; i < px; ++i) {
                mesh.nodes.push_back({sx * static_cast<double>(i) / nx,
                                      sy * static_cast<double>(j) / ny,
                                      sz * static_cast<double>(k) / nz});
            }
        }
    }
    mesh.tets.reserve(static_cast<size_t>(6) * nx * ny * nz);
    for (int k = 0; k < nz; ++k) {
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                int v000 = nodeIndex(i, j, k);
                int v100 = nodeIndex(i + 1, j, k);
                int v010 = nodeIndex(i, j + 1, k);
                int v110 = nodeIndex(i + 1, j + 1, k);
                int v001 = nodeIndex(i, j, k + 1);
                int v101 = nodeIndex(i + 1, j, k + 1);
                int v011 = nodeIndex(i, j + 1, k + 1);
                int v111 = nodeIndex(i + 1, j + 1, k + 1);
                // Conforming 6-tet Freudenthal/Kuhn split around cell diagonal 000-111.
                mesh.tets.push_back({v000, v100, v110, v111});
                mesh.tets.push_back({v000, v110, v010, v111});
                mesh.tets.push_back({v000, v010, v011, v111});
                mesh.tets.push_back({v000, v011, v001, v111});
                mesh.tets.push_back({v000, v001, v101, v111});
                mesh.tets.push_back({v000, v101, v100, v111});
            }
        }
    }
    mesh.orientPositive();
    return mesh;
}

TetMesh makeBarMesh(double length, double width, double height, int nx, int ny, int nz) {
    return makeBoxMesh(length, width, height, nx, ny, nz);
}

TetMesh makeBeamMesh(double length, double width, double height, int nx, int ny, int nz) {
    return makeBoxMesh(length, width, height, nx, ny, nz);
}

TetMesh makePlateMesh(double width, double height, double thickness, int nx, int ny, int nz) {
    return makeBoxMesh(width, height, thickness, nx, ny, nz);
}

TetMesh makeCubeMesh(double side, int n) {
    return makeBoxMesh(side, side, side, n, n, n);
}

TetMesh refineUniform(const TetMesh& mesh) {
    TetMesh out;
    out.nodes = mesh.nodes;
    out.tets.reserve(mesh.tets.size() * 8);
    std::map<std::pair<int, int>, int> edgeMid;
    auto midpoint = [&](int a, int b) {
        std::pair<int, int> key = a < b ? std::make_pair(a, b) : std::make_pair(b, a);
        auto it = edgeMid.find(key);
        if (it != edgeMid.end()) return it->second;
        int idx = static_cast<int>(out.nodes.size());
        out.nodes.push_back((mesh.nodes[a] + mesh.nodes[b]) * 0.5);
        edgeMid.emplace(key, idx);
        return idx;
    };
    const int ea[6] = {0, 0, 0, 1, 1, 2};
    const int eb[6] = {1, 2, 3, 2, 3, 3};
    auto sharesVertex = [&](int e1, int e2) {
        return ea[e1] == ea[e2] || ea[e1] == eb[e2] || eb[e1] == ea[e2] || eb[e1] == eb[e2];
    };
    for (const auto& tet : mesh.tets) {
        int n[4] = {tet[0], tet[1], tet[2], tet[3]};
        int m[6];
        for (int k = 0; k < 6; ++k) m[k] = midpoint(n[ea[k]], n[eb[k]]);
        // 4 corner tetrahedra
        out.tets.push_back({n[0], m[0], m[1], m[2]});
        out.tets.push_back({n[1], m[0], m[3], m[4]});
        out.tets.push_back({n[2], m[1], m[3], m[5]});
        out.tets.push_back({n[3], m[2], m[4], m[5]});
        // Central octahedron split around its shortest diagonal (deterministic tie break).
        const int pairs[3][2] = {{0, 5}, {1, 4}, {2, 3}};
        int bestK = 0;
        double bestLen2 = std::numeric_limits<double>::infinity();
        for (int k = 0; k < 3; ++k) {
            Vec3 d = out.nodes[m[pairs[k][0]]] - out.nodes[m[pairs[k][1]]];
            double len2 = normSquared(d);
            if (k == 0 || len2 < bestLen2 - 1e-12 * (1.0 + bestLen2)) {
                bestLen2 = len2;
                bestK = k;
            }
        }
        int u = m[pairs[bestK][0]], v = m[pairs[bestK][1]];
        int rem[4];
        int cnt = 0;
        for (int k = 0; k < 6; ++k) {
            if (k == pairs[bestK][0] || k == pairs[bestK][1]) continue;
            rem[cnt++] = k;
        }
        int w = rem[0];
        int y = 5 - w;
        int other[2];
        int oc = 0;
        for (int idx = 0; idx < 4; ++idx) {
            int k = rem[idx];
            if (k != w && k != y) other[oc++] = k;
        }
        int x = sharesVertex(w, other[0]) ? other[0] : other[1];
        int z = (x == other[0]) ? other[1] : other[0];
        out.tets.push_back({u, v, m[w], m[x]});
        out.tets.push_back({u, v, m[x], m[y]});
        out.tets.push_back({u, v, m[y], m[z]});
        out.tets.push_back({u, v, m[z], m[w]});
    }
    out.orientPositive();
    return out;
}

std::vector<BoundaryFace> extractBoundaryFaces(const TetMesh& mesh) {
    struct FaceRecord {
        int count = 0;
        BoundaryFace face;
    };
    std::map<std::array<int, 3>, FaceRecord> faces;
    const int nTets = static_cast<int>(mesh.tets.size());
    for (int e = 0; e < nTets; ++e) {
        const auto& tet = mesh.tets[e];
        Vec3 tetCentroid = (mesh.nodes[tet[0]] + mesh.nodes[tet[1]] + mesh.nodes[tet[2]] + mesh.nodes[tet[3]]) * 0.25;
        for (int opp = 0; opp < 4; ++opp) {
            int ids[3];
            int c = 0;
            for (int a = 0; a < 4; ++a) if (a != opp) ids[c++] = tet[a];
            Vec3 p0 = mesh.nodes[ids[0]], p1 = mesh.nodes[ids[1]], p2 = mesh.nodes[ids[2]];
            Vec3 cr = cross(p1 - p0, p2 - p0);
            double twiceArea = norm(cr);
            if (twiceArea <= 1e-300) continue;
            Vec3 faceCentroid = (p0 + p1 + p2) / 3.0;
            if (dot(cr, faceCentroid - tetCentroid) < 0.0) {
                std::swap(ids[1], ids[2]);
                cr = -cr;
            }
            std::array<int, 3> key = {ids[0], ids[1], ids[2]};
            std::array<int, 3> sorted = key;
            std::sort(sorted.begin(), sorted.end());
            auto it = faces.find(sorted);
            if (it == faces.end()) {
                FaceRecord rec;
                rec.count = 1;
                rec.face.nodes = key;
                rec.face.outwardNormal = cr / twiceArea;
                rec.face.area = 0.5 * twiceArea;
                faces.emplace(sorted, rec);
            } else {
                it->second.count++;
            }
        }
    }
    std::vector<BoundaryFace> result;
    for (const auto& kv : faces) {
        if (kv.second.count == 1) result.push_back(kv.second.face);
    }
    return result;
}

std::vector<int> selectNodesOnPlane(const TetMesh& mesh, int axis, double coordinate, double tol) {
    std::vector<int> out;
    if (axis < 0 || axis > 2) return out;
    for (int i = 0; i < static_cast<int>(mesh.nodes.size()); ++i) {
        if (std::fabs(component(mesh.nodes[i], axis) - coordinate) <= tol) out.push_back(i);
    }
    return out;
}

std::vector<int> selectNodesInBox(const TetMesh& mesh, const Vec3& lo, const Vec3& hi, double tol) {
    std::vector<int> out;
    for (int i = 0; i < static_cast<int>(mesh.nodes.size()); ++i) {
        const Vec3& p = mesh.nodes[i];
        if (p.x >= lo.x - tol && p.x <= hi.x + tol && p.y >= lo.y - tol && p.y <= hi.y + tol &&
            p.z >= lo.z - tol && p.z <= hi.z + tol) {
            out.push_back(i);
        }
    }
    return out;
}

// =============================================================================================
// Sparse CSR matrix and Jacobi-preconditioned conjugate gradients
// =============================================================================================
void SparseMatrixCSR::multiply(const std::vector<double>& x, std::vector<double>& y) const {
    y.assign(static_cast<size_t>(n), 0.0);
    if (static_cast<int>(x.size()) < n) return;
    for (int i = 0; i < n; ++i) {
        double sum = 0.0;
        for (int k = rowPtr[i]; k < rowPtr[i + 1]; ++k) sum += values[k] * x[colIdx[k]];
        y[i] = sum;
    }
}

double SparseMatrixCSR::get(int i, int j) const {
    if (i < 0 || i >= n) return 0.0;
    auto begin = colIdx.begin() + rowPtr[i];
    auto end = colIdx.begin() + rowPtr[i + 1];
    auto it = std::lower_bound(begin, end, j);
    if (it != end && *it == j) return values[static_cast<size_t>(it - colIdx.begin())];
    return 0.0;
}

bool SparseMatrixCSR::isSymmetric(double tolerance) const {
    for (int i = 0; i < n; ++i) {
        for (int k = rowPtr[i]; k < rowPtr[i + 1]; ++k) {
            int j = colIdx[k];
            if (j < 0 || j >= n) return false;
            double a = values[k];
            double b = get(j, i);
            double scale = std::max(1.0, std::max(std::fabs(a), std::fabs(b)));
            if (std::fabs(a - b) > tolerance * scale) return false;
        }
    }
    return true;
}

double SparseMatrixCSR::frobeniusNorm() const {
    double s = 0.0;
    for (double v : values) s += v * v;
    return std::sqrt(s);
}

SolverStats solvePCG(const SparseMatrixCSR& A, const std::vector<double>& b,
                     std::vector<double>& x, const SolverOptions& opt) {
    SolverStats stats;
    const int n = A.n;
    if (n < 0 || static_cast<int>(b.size()) != n) return stats;
    if (static_cast<int>(x.size()) != n) x.assign(static_cast<size_t>(n), 0.0);
    if (n == 0) {
        stats.converged = true;
        return stats;
    }
    auto dotProd = [](const std::vector<double>& a, const std::vector<double>& c) {
        double s = 0.0;
        for (size_t i = 0; i < a.size(); ++i) s += a[i] * c[i];
        return s;
    };
    std::vector<double> r(static_cast<size_t>(n), 0.0), z(static_cast<size_t>(n), 0.0);
    std::vector<double> p(static_cast<size_t>(n), 0.0), Ap(static_cast<size_t>(n), 0.0);
    A.multiply(x, Ap);
    double bNorm2 = 0.0, rNorm2 = 0.0;
    for (int i = 0; i < n; ++i) {
        r[i] = b[i] - Ap[i];
        bNorm2 += b[i] * b[i];
        rNorm2 += r[i] * r[i];
    }
    double bNorm = std::sqrt(bNorm2);
    double rNorm = std::sqrt(rNorm2);
    stats.initialResidual = rNorm;
    stats.finalResidual = rNorm;
    stats.relativeResidual = bNorm > 0.0 ? rNorm / bNorm : rNorm;
    double target = std::max(opt.absoluteTolerance, opt.relativeTolerance * bNorm);
    if (bNorm == 0.0) target = opt.absoluteTolerance;
    if (rNorm <= target) {
        stats.converged = true;
        return stats;
    }
    std::vector<double> invDiag(static_cast<size_t>(n), 1.0);
    for (int i = 0; i < n; ++i) {
        double diag = 0.0;
        for (int k = A.rowPtr[i]; k < A.rowPtr[i + 1]; ++k) {
            if (A.colIdx[k] == i) {
                diag = A.values[k];
                break;
            }
        }
        if (diag > 0.0 && std::isfinite(diag)) invDiag[i] = 1.0 / diag;
    }
    for (int i = 0; i < n; ++i) {
        z[i] = r[i] * invDiag[i];
        p[i] = z[i];
    }
    double rz = dotProd(r, z);
    int iter = 0;
    for (iter = 1; iter <= opt.maxIterations; ++iter) {
        A.multiply(p, Ap);
        double pAp = dotProd(p, Ap);
        if (!(pAp > 0.0) || !std::isfinite(pAp)) break;
        double alpha = rz / pAp;
        double newRNorm2 = 0.0;
        for (int i = 0; i < n; ++i) {
            x[i] += alpha * p[i];
            r[i] -= alpha * Ap[i];
            newRNorm2 += r[i] * r[i];
        }
        rNorm = std::sqrt(newRNorm2);
        if (rNorm <= target) {
            stats.converged = true;
            stats.iterations = iter;
            break;
        }
        for (int i = 0; i < n; ++i) z[i] = r[i] * invDiag[i];
        double rzNew = dotProd(r, z);
        if (rz == 0.0 || !std::isfinite(rzNew)) break;
        double beta = rzNew / rz;
        for (int i = 0; i < n; ++i) p[i] = z[i] + beta * p[i];
        rz = rzNew;
    }
    stats.iterations = iter > opt.maxIterations ? opt.maxIterations : iter;
    stats.finalResidual = rNorm;
    stats.relativeResidual = bNorm > 0.0 ? rNorm / bNorm : rNorm;
    return stats;
}

// =============================================================================================
// FEMBody: setup, kinematics, mass, constraints, loads and sparse assembly
// =============================================================================================
static void gatherElementDisplacement(const TetMesh& mesh, const std::vector<Vec3>& u, int e, double* ue) {
    const auto& tet = mesh.tets[e];
    for (int a = 0; a < 4; ++a) {
        const Vec3& p = u[tet[a]];
        ue[3 * a + 0] = p.x;
        ue[3 * a + 1] = p.y;
        ue[3 * a + 2] = p.z;
    }
}

FEMBody::FEMBody(const TetMesh& mesh_, const Material& material_) : mesh(mesh_), material(material_) {
    build();
}

void FEMBody::computeMaterialMatrix() {
    lambda_ = lameLambda(material);
    mu_ = lameMu(material);
    bulk_ = bulkModulus(material);
    Dmat.fill(0.0);
    auto at = [&](int r, int c) -> double& { return Dmat[static_cast<size_t>(r * 6 + c)]; };
    at(0, 0) = at(1, 1) = at(2, 2) = lambda_ + 2.0 * mu_;
    at(0, 1) = at(1, 0) = at(0, 2) = at(2, 0) = at(1, 2) = at(2, 1) = lambda_;
    at(3, 3) = at(4, 4) = at(5, 5) = mu_;
}

void FEMBody::computeKinematics() {
    const int nt = static_cast<int>(mesh.tets.size());
    geometry.assign(static_cast<size_t>(nt), TetGeometry{});
    elemB.assign(static_cast<size_t>(nt), std::array<double, 72>{});
    elemDB.assign(static_cast<size_t>(nt), std::array<double, 72>{});
    elemK.assign(static_cast<size_t>(nt), std::array<double, 144>{});
    for (int e = 0; e < nt; ++e) {
        TetGeometry g = computeTetGeometryImpl(mesh, e);
        geometry[e] = g;
        std::array<double, 72> B{};
        for (int a = 0; a < 4; ++a) {
            double gx = g.gradN[a].x, gy = g.gradN[a].y, gz = g.gradN[a].z;
            int c = 3 * a;
            B[static_cast<size_t>(0 * 12 + c + 0)] = gx;
            B[static_cast<size_t>(1 * 12 + c + 1)] = gy;
            B[static_cast<size_t>(2 * 12 + c + 2)] = gz;
            B[static_cast<size_t>(3 * 12 + c + 0)] = gy;
            B[static_cast<size_t>(3 * 12 + c + 1)] = gx;
            B[static_cast<size_t>(4 * 12 + c + 1)] = gz;
            B[static_cast<size_t>(4 * 12 + c + 2)] = gy;
            B[static_cast<size_t>(5 * 12 + c + 0)] = gz;
            B[static_cast<size_t>(5 * 12 + c + 2)] = gx;
        }
        elemB[e] = B;
        std::array<double, 72> DB{};
        for (int r = 0; r < 6; ++r) {
            for (int c = 0; c < 12; ++c) {
                double s = 0.0;
                for (int k = 0; k < 6; ++k) s += Dmat[static_cast<size_t>(r * 6 + k)] * B[static_cast<size_t>(k * 12 + c)];
                DB[static_cast<size_t>(r * 12 + c)] = s;
            }
        }
        elemDB[e] = DB;
        std::array<double, 144> K{};
        double V = g.volume;
        for (int i = 0; i < 12; ++i) {
            for (int j = 0; j < 12; ++j) {
                double s = 0.0;
                for (int r = 0; r < 6; ++r) {
                    s += DB[static_cast<size_t>(r * 12 + i)] * B[static_cast<size_t>(r * 12 + j)];
                }
                K[static_cast<size_t>(i * 12 + j)] = s * V;
            }
        }
        for (int i = 0; i < 12; ++i) {
            for (int j = i + 1; j < 12; ++j) {
                double avg = 0.5 * (K[static_cast<size_t>(i * 12 + j)] + K[static_cast<size_t>(j * 12 + i)]);
                K[static_cast<size_t>(i * 12 + j)] = avg;
                K[static_cast<size_t>(j * 12 + i)] = avg;
            }
        }
        elemK[e] = K;
    }
}

void FEMBody::rebuildLumpedMass() {
    const int n = static_cast<int>(mesh.nodes.size());
    nodeMass.assign(static_cast<size_t>(n), 0.0);
    const int nt = static_cast<int>(mesh.tets.size());
    for (int e = 0; e < nt; ++e) {
        if (e >= static_cast<int>(elements.size()) || !elements[e].active) continue;
        double nodalMass = material.densityKgM3 * geometry[e].volume * 0.25;
        for (int a = 0; a < 4; ++a) nodeMass[static_cast<size_t>(mesh.tets[e][a])] += nodalMass;
    }
}

void FEMBody::build() {
    if (!mesh.empty()) mesh.orientPositive();
    computeMaterialMatrix();
    const int n = static_cast<int>(mesh.nodes.size());
    const int nt = static_cast<int>(mesh.tets.size());
    const int ndof = 3 * n;
    if (static_cast<int>(fixedDof.size()) != ndof) {
        fixedDof.assign(static_cast<size_t>(ndof), 0);
        fixedValue.assign(static_cast<size_t>(ndof), 0.0);
    }
    if (static_cast<int>(nodalLoads.size()) != n) nodalLoads.assign(static_cast<size_t>(n), Vec3{});
    displacement.assign(static_cast<size_t>(n), Vec3{});
    velocity.assign(static_cast<size_t>(n), Vec3{});
    acceleration.assign(static_cast<size_t>(n), Vec3{});
    internalForce.assign(static_cast<size_t>(n), Vec3{});
    nodeMass.assign(static_cast<size_t>(n), 0.0);
    elements.assign(static_cast<size_t>(nt), ElementState{});
    fractureEvents.clear();
    deletedElementCount = 0;
    simTime = 0.0;
    stepCount = 0;
    accelReady = false;
    systemDirty = true;
    elemMaxEigenvalueCache.clear();
    computeKinematics();
    rebuildLumpedMass();
    rebuildSystem();
}

void FEMBody::setMesh(const TetMesh& mesh_) {
    mesh = mesh_;
    fixedDof.clear();
    fixedValue.clear();
    nodalLoads.clear();
    build();
}

void FEMBody::setMaterial(const Material& material_) {
    material = material_;
    if (!mesh.empty()) build();
    else computeMaterialMatrix();
}

int FEMBody::activeElementCount() const {
    int c = 0;
    for (const ElementState& st : elements) if (st.active) ++c;
    return c;
}

void FEMBody::clearBCs() {
    fixedDof.assign(static_cast<size_t>(3 * nodeCount()), 0);
    fixedValue.assign(static_cast<size_t>(3 * nodeCount()), 0.0);
    systemDirty = true;
    accelReady = false;
}

void FEMBody::fixDof(int node, int comp, double value) {
    if (node < 0 || node >= nodeCount() || comp < 0 || comp > 2) return;
    int dof = dofIndex(node, comp);
    if (static_cast<int>(fixedDof.size()) != 3 * nodeCount()) {
        fixedDof.assign(static_cast<size_t>(3 * nodeCount()), 0);
        fixedValue.assign(static_cast<size_t>(3 * nodeCount()), 0.0);
    }
    fixedDof[static_cast<size_t>(dof)] = 1;
    fixedValue[static_cast<size_t>(dof)] = value;
    if (displacement.size() == mesh.nodes.size()) setComponent(displacement[static_cast<size_t>(node)], comp, value);
    if (velocity.size() == mesh.nodes.size()) setComponent(velocity[static_cast<size_t>(node)], comp, 0.0);
    if (acceleration.size() == mesh.nodes.size()) setComponent(acceleration[static_cast<size_t>(node)], comp, 0.0);
    systemDirty = true;
    accelReady = false;
}

void FEMBody::fixNode(int node) { fixNodeValue(node, Vec3{0.0, 0.0, 0.0}); }

void FEMBody::fixNodeValue(int node, const Vec3& value) {
    for (int c = 0; c < 3; ++c) fixDof(node, c, component(value, c));
}

void FEMBody::fixPlane(int axis, double coordinate, double tol) {
    if (axis < 0 || axis > 2) return;
    for (int node : selectNodesOnPlane(mesh, axis, coordinate, tol)) fixNode(node);
}

void FEMBody::setNodeDisplacement(int node, const Vec3& value) { fixNodeValue(node, value); }

void FEMBody::clearNodalLoads() {
    nodalLoads.assign(static_cast<size_t>(nodeCount()), Vec3{});
    accelReady = false;
}

void FEMBody::addNodalForce(int node, const Vec3& force) {
    if (node < 0 || node >= nodeCount()) return;
    if (static_cast<int>(nodalLoads.size()) != nodeCount()) nodalLoads.assign(static_cast<size_t>(nodeCount()), Vec3{});
    nodalLoads[static_cast<size_t>(node)] += force;
    accelReady = false;
}

void FEMBody::applySurfaceTraction(int axis, int side, double coordinate, const Vec3& traction, double tol) {
    if (axis < 0 || axis > 2 || (side != 1 && side != -1)) return;
    Vec3 dir{};
    setComponent(dir, axis, static_cast<double>(side));
    std::vector<BoundaryFace> faces = extractBoundaryFaces(mesh);
    if (static_cast<int>(nodalLoads.size()) != nodeCount()) nodalLoads.assign(static_cast<size_t>(nodeCount()), Vec3{});
    for (const BoundaryFace& f : faces) {
        bool onPlane = true;
        for (int k = 0; k < 3; ++k) {
            if (std::fabs(component(mesh.nodes[static_cast<size_t>(f.nodes[k])], axis) - coordinate) > tol) {
                onPlane = false;
                break;
            }
        }
        if (!onPlane) continue;
        if (dot(f.outwardNormal, dir) < 0.5) continue;
        Vec3 loadPerNode = traction * (f.area / 3.0);
        for (int k = 0; k < 3; ++k) nodalLoads[static_cast<size_t>(f.nodes[k])] += loadPerNode;
    }
    accelReady = false;
}

void FEMBody::applyPressure(int axis, int side, double coordinate, double pressurePa, double tol) {
    if (axis < 0 || axis > 2 || (side != 1 && side != -1)) return;
    Vec3 normal{};
    setComponent(normal, axis, static_cast<double>(side));
    Vec3 traction = normal * (-pressurePa);
    applySurfaceTraction(axis, side, coordinate, traction, tol);
}

void FEMBody::rebuildSystem() {
    const int n = nodeCount();
    const int ndof = 3 * n;
    eqOfDof.assign(static_cast<size_t>(ndof), -1);
    dofOfEq.clear();
    if (static_cast<int>(fixedDof.size()) != ndof) {
        fixedDof.assign(static_cast<size_t>(ndof), 0);
        fixedValue.assign(static_cast<size_t>(ndof), 0.0);
    }
    for (int dof = 0; dof < ndof; ++dof) {
        if (!fixedDof[static_cast<size_t>(dof)]) {
            eqOfDof[static_cast<size_t>(dof)] = static_cast<int>(dofOfEq.size());
            dofOfEq.push_back(dof);
        }
    }
    freeDofs = static_cast<int>(dofOfEq.size());
    const int nt = static_cast<int>(mesh.tets.size());
    elemEq.assign(static_cast<size_t>(nt), std::array<int, 12>{});
    elemPos.assign(static_cast<size_t>(nt), std::array<int, 144>{});
    for (int e = 0; e < nt; ++e) {
        elemEq[e].fill(-1);
        elemPos[e].fill(-1);
        if (e >= static_cast<int>(elements.size()) || !elements[e].active) continue;
        for (int a = 0; a < 4; ++a) {
            int node = mesh.tets[e][a];
            for (int c = 0; c < 3; ++c) {
                int dof = dofIndex(node, c);
                elemEq[e][static_cast<size_t>(3 * a + c)] = eqOfDof[static_cast<size_t>(dof)];
            }
        }
    }
    std::vector<std::vector<int>> rows(static_cast<size_t>(freeDofs));
    for (int e = 0; e < nt; ++e) {
        if (!elements.empty() && !elements[e].active) continue;
        for (int i = 0; i < 12; ++i) {
            int eqi = elemEq[e][static_cast<size_t>(i)];
            if (eqi < 0) continue;
            for (int j = 0; j < 12; ++j) {
                int eqj = elemEq[e][static_cast<size_t>(j)];
                if (eqj >= 0) rows[static_cast<size_t>(eqi)].push_back(eqj);
            }
        }
    }
    patternRowPtr.assign(static_cast<size_t>(freeDofs) + 1, 0);
    patternColIdx.clear();
    for (int r = 0; r < freeDofs; ++r) {
        auto& row = rows[static_cast<size_t>(r)];
        std::sort(row.begin(), row.end());
        row.erase(std::unique(row.begin(), row.end()), row.end());
        patternRowPtr[static_cast<size_t>(r)] = static_cast<int>(patternColIdx.size());
        patternColIdx.insert(patternColIdx.end(), row.begin(), row.end());
    }
    patternRowPtr[static_cast<size_t>(freeDofs)] = static_cast<int>(patternColIdx.size());
    for (int e = 0; e < nt; ++e) {
        if (!elements.empty() && !elements[e].active) continue;
        for (int i = 0; i < 12; ++i) {
            int eqi = elemEq[e][static_cast<size_t>(i)];
            if (eqi < 0) continue;
            auto begin = patternColIdx.begin() + patternRowPtr[static_cast<size_t>(eqi)];
            auto end = patternColIdx.begin() + patternRowPtr[static_cast<size_t>(eqi + 1)];
            for (int j = 0; j < 12; ++j) {
                int eqj = elemEq[e][static_cast<size_t>(j)];
                if (eqj < 0) continue;
                auto it = std::lower_bound(begin, end, eqj);
                if (it != end && *it == eqj) {
                    elemPos[e][static_cast<size_t>(i * 12 + j)] =
                        static_cast<int>(it - patternColIdx.begin());
                }
            }
        }
    }
    systemDirty = false;
}

void FEMBody::ensureSystem() {
    if (systemDirty) rebuildSystem();
}

SparseMatrixCSR FEMBody::assembleMatrix(double stiffnessCoeff, double massCoeff) {
    ensureSystem();
    SparseMatrixCSR A;
    A.n = freeDofs;
    A.rowPtr = patternRowPtr;
    A.colIdx = patternColIdx;
    A.values.assign(patternColIdx.size(), 0.0);
    const int nt = static_cast<int>(mesh.tets.size());
    for (int e = 0; e < nt; ++e) {
        if (e >= static_cast<int>(elements.size()) || !elements[e].active) continue;
        double V = geometry[e].volume;
        double factor = damageFactor(e);
        if (stiffnessCoeff != 0.0) {
            for (int i = 0; i < 12; ++i) {
                if (elemEq[e][static_cast<size_t>(i)] < 0) continue;
                for (int j = 0; j < 12; ++j) {
                    if (elemEq[e][static_cast<size_t>(j)] < 0) continue;
                    int pos = elemPos[e][static_cast<size_t>(i * 12 + j)];
                    if (pos >= 0) {
                        A.values[static_cast<size_t>(pos)] +=
                            stiffnessCoeff * factor * elemK[e][static_cast<size_t>(i * 12 + j)];
                    }
                }
            }
        }
        if (massCoeff != 0.0) {
            if (useConsistentMass) {
                double rhoV20 = material.densityKgM3 * V / 20.0;
                for (int a = 0; a < 4; ++a) {
                    for (int b = 0; b < 4; ++b) {
                        double mab = rhoV20 * (a == b ? 2.0 : 1.0);
                        for (int c = 0; c < 3; ++c) {
                            int i = 3 * a + c, j = 3 * b + c;
                            if (elemEq[e][static_cast<size_t>(i)] < 0 || elemEq[e][static_cast<size_t>(j)] < 0) continue;
                            int pos = elemPos[e][static_cast<size_t>(i * 12 + j)];
                            if (pos >= 0) A.values[static_cast<size_t>(pos)] += massCoeff * mab;
                        }
                    }
                }
            } else {
                double nodalMass = material.densityKgM3 * V * 0.25;
                for (int i = 0; i < 12; ++i) {
                    if (elemEq[e][static_cast<size_t>(i)] < 0) continue;
                    int pos = elemPos[e][static_cast<size_t>(i * 12 + i)];
                    if (pos >= 0) A.values[static_cast<size_t>(pos)] += massCoeff * nodalMass;
                }
            }
        }
    }
    return A;
}

void FEMBody::applyStiffness(const std::vector<Vec3>& x, std::vector<Vec3>& y) const {
    const int n = nodeCount();
    y.assign(static_cast<size_t>(n), Vec3{});
    if (static_cast<int>(x.size()) < n) return;
    const int nt = static_cast<int>(mesh.tets.size());
    for (int e = 0; e < nt; ++e) {
        if (e >= static_cast<int>(elements.size()) || !elements[e].active) continue;
        double factor = damageFactor(e);
        double xl[12];
        for (int a = 0; a < 4; ++a) {
            const Vec3& p = x[static_cast<size_t>(mesh.tets[e][a])];
            xl[3 * a + 0] = p.x;
            xl[3 * a + 1] = p.y;
            xl[3 * a + 2] = p.z;
        }
        double fl[12];
        for (int i = 0; i < 12; ++i) {
            double s = 0.0;
            for (int j = 0; j < 12; ++j) s += elemK[e][static_cast<size_t>(i * 12 + j)] * xl[j];
            fl[i] = factor * s;
        }
        for (int a = 0; a < 4; ++a) {
            Vec3& out = y[static_cast<size_t>(mesh.tets[e][a])];
            out.x += fl[3 * a + 0];
            out.y += fl[3 * a + 1];
            out.z += fl[3 * a + 2];
        }
    }
}

void FEMBody::applyMass(const std::vector<Vec3>& x, std::vector<Vec3>& y) const {
    const int n = nodeCount();
    y.assign(static_cast<size_t>(n), Vec3{});
    if (static_cast<int>(x.size()) < n) return;
    const int nt = static_cast<int>(mesh.tets.size());
    for (int e = 0; e < nt; ++e) {
        if (e >= static_cast<int>(elements.size()) || !elements[e].active) continue;
        double V = geometry[e].volume;
        if (useConsistentMass) {
            double rhoV20 = material.densityKgM3 * V / 20.0;
            for (int a = 0; a < 4; ++a) {
                Vec3 acc{};
                for (int b = 0; b < 4; ++b) {
                    double coef = rhoV20 * (a == b ? 2.0 : 1.0);
                    acc += x[static_cast<size_t>(mesh.tets[e][b])] * coef;
                }
                y[static_cast<size_t>(mesh.tets[e][a])] += acc;
            }
        } else {
            double nodalMass = material.densityKgM3 * V * 0.25;
            for (int a = 0; a < 4; ++a) {
                y[static_cast<size_t>(mesh.tets[e][a])] +=
                    x[static_cast<size_t>(mesh.tets[e][a])] * nodalMass;
            }
        }
    }
}

// =============================================================================================
// Element constitutive update: linear elasticity, J2 radial return, damage and failure
// =============================================================================================
double FEMBody::damageFactorForState(double damage) const {
    double d = std::clamp(damage, 0.0, 1.0);
    double residual = std::clamp(fracture.residualStiffnessFraction, 0.0, 1.0);
    return std::max(1.0 - d, residual);
}

double FEMBody::failureIndexFor(double maxPrincipal, double minPrincipal, double vonMises,
                                double equivPlastic) const {
    double F = 0.0;
    if (fracture.useTensilePrincipal && material.tensileStrengthPa > 0.0 && maxPrincipal > 0.0) {
        F = std::max(F, maxPrincipal / material.tensileStrengthPa);
    }
    if (fracture.useCompressivePrincipal && material.compressiveStrengthPa > 0.0 && minPrincipal < 0.0) {
        F = std::max(F, -minPrincipal / material.compressiveStrengthPa);
    }
    if (fracture.useVonMises && material.ultimateVonMisesPa > 0.0) {
        F = std::max(F, vonMises / material.ultimateVonMisesPa);
    }
    if (fracture.usePlasticStrain && material.fracturePlasticStrain > 0.0) {
        F = std::max(F, equivPlastic / material.fracturePlasticStrain);
    }
    return F;
}

void FEMBody::evaluateElement(int e, const double* ue, ElementState& st, bool plasticUpdate,
                              bool damageUpdate, bool wantTangent, double* tangentOut) const {
    const auto& B = elemB[static_cast<size_t>(e)];
    double strain[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    for (int r = 0; r < 6; ++r) {
        double s = 0.0;
        for (int c = 0; c < 12; ++c) s += B[static_cast<size_t>(r * 12 + c)] * ue[c];
        strain[r] = s;
    }
    for (int i = 0; i < 6; ++i) st.strain[static_cast<size_t>(i)] = strain[i];
    auto multiplyD = [&](const double* eps, double* sig) {
        for (int r = 0; r < 6; ++r) {
            double s = 0.0;
            for (int c = 0; c < 6; ++c) s += Dmat[static_cast<size_t>(r * 6 + c)] * eps[c];
            sig[r] = s;
        }
    };
    auto vonMisesOf = [](const double* s) {
        double d0 = s[0] - s[1];
        double d1 = s[1] - s[2];
        double d2 = s[2] - s[0];
        return std::sqrt(0.5 * (d0 * d0 + d1 * d1 + d2 * d2) +
                         3.0 * (s[3] * s[3] + s[4] * s[4] + s[5] * s[5]));
    };
    double elasticStrain[6];
    for (int i = 0; i < 6; ++i) elasticStrain[i] = strain[i] - st.plasticStrain[static_cast<size_t>(i)];
    double effStress[6];
    multiplyD(elasticStrain, effStress);
    double pressure = (effStress[0] + effStress[1] + effStress[2]) / 3.0;
    double sDev[6] = {effStress[0] - pressure, effStress[1] - pressure, effStress[2] - pressure,
                      effStress[3], effStress[4], effStress[5]};
    double qTrial = std::sqrt(1.5 * (sDev[0] * sDev[0] + sDev[1] * sDev[1] + sDev[2] * sDev[2] +
                                    2.0 * (sDev[3] * sDev[3] + sDev[4] * sDev[4] + sDev[5] * sDev[5])));
    bool plasticOccurred = false;
    double tangentA = 0.0;
    double uDir[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    const double H = std::max(0.0, material.hardeningModulusPa);
    if (plasticUpdate && enablePlasticity && material.yieldStressPa > 0.0 && qTrial > 0.0) {
        double yieldCurrent = material.yieldStressPa + H * st.equivPlasticStrain;
        if (qTrial > yieldCurrent) {
            double dLambda = (qTrial - yieldCurrent) / (3.0 * mu_ + H);
            if (dLambda > 0.0) {
                double invQ = 1.0 / qTrial;
                for (int i = 0; i < 6; ++i) uDir[i] = sDev[i] * invQ;
                double beta = 1.0 - 3.0 * mu_ * dLambda * invQ;
                for (int i = 0; i < 3; ++i) effStress[i] = pressure + beta * sDev[i];
                for (int i = 3; i < 6; ++i) effStress[i] = beta * sDev[i];
                for (int i = 0; i < 3; ++i) st.plasticStrain[static_cast<size_t>(i)] += 1.5 * dLambda * uDir[i];
                for (int i = 3; i < 6; ++i) st.plasticStrain[static_cast<size_t>(i)] += 3.0 * dLambda * uDir[i];
                for (int i = 0; i < 6; ++i) elasticStrain[i] = strain[i] - st.plasticStrain[static_cast<size_t>(i)];
                multiplyD(elasticStrain, effStress);
                double V = geometry[static_cast<size_t>(e)].volume;
                st.plasticWorkJ += (yieldCurrent + 0.5 * H * dLambda) * dLambda * V;
                st.equivPlasticStrain += dLambda;
                tangentA = 3.0 * mu_ * dLambda * invQ;
                plasticOccurred = true;
            }
        }
    }
    double vonMises = vonMisesOf(effStress);
    double T[9] = {effStress[0], effStress[3], effStress[5],
                   effStress[3], effStress[1], effStress[4],
                   effStress[5], effStress[4], effStress[2]};
    double eig[3];
    jacobiEigenSymmetric(T, 3, eig);
    double maxP = std::max(eig[0], std::max(eig[1], eig[2]));
    double minP = std::min(eig[0], std::min(eig[1], eig[2]));
    double F = failureIndexFor(maxP, minP, vonMises, st.equivPlasticStrain);
    st.failureIndex = F;
    if (damageUpdate && fracture.enabled && fracture.mode == FractureMode::StiffnessDegradation && F > 1.0) {
        double soft = std::max(fracture.damageSoftening, 1e-9);
        double dNew = 1.0 - std::exp(-(F - 1.0) / soft);
        dNew = std::clamp(dNew, 0.0, 1.0);
        if (dNew > st.damage) st.damage = dNew;
    }
    double factor = damageFactorForState(st.damage);
    st.vonMisesStressPa = vonMises;
    st.maxPrincipalStressPa = maxP;
    st.minPrincipalStressPa = minP;
    for (int i = 0; i < 6; ++i) st.stress[static_cast<size_t>(i)] = factor * effStress[i];
    double energyDensity = 0.0;
    for (int i = 0; i < 6; ++i) energyDensity += 0.5 * factor * effStress[i] * elasticStrain[i];
    st.strainEnergyJ = energyDensity * geometry[static_cast<size_t>(e)].volume;
    if (wantTangent && tangentOut != nullptr) {
        if (plasticOccurred) {
            double base = 2.0 * mu_ * (1.0 - tangentA);
            double coeff = 3.0 * mu_ * (3.0 * mu_ / (3.0 * mu_ + H) - tangentA);
            for (int i = 0; i < 6; ++i) {
                for (int j = 0; j < 6; ++j) {
                    double val = 0.0;
                    if (i < 3 && j < 3) {
                        val = bulk_ + base * ((i == j ? 1.0 : 0.0) - 1.0 / 3.0);
                    } else if (i == j) {
                        val = base * 0.5;
                    }
                    val -= coeff * uDir[i] * uDir[j];
                    tangentOut[static_cast<size_t>(i * 6 + j)] = val * factor;
                }
            }
        } else {
            for (int i = 0; i < 36; ++i) tangentOut[i] = Dmat[static_cast<size_t>(i)] * factor;
        }
    }
}

void FEMBody::recoverAll() {
    const int nt = static_cast<int>(mesh.tets.size());
    for (int e = 0; e < nt; ++e) {
        ElementState& st = elements[static_cast<size_t>(e)];
        if (!st.active) {
            st.strain = {};
            st.stress = {};
            st.vonMisesStressPa = 0.0;
            st.maxPrincipalStressPa = 0.0;
            st.minPrincipalStressPa = 0.0;
            st.strainEnergyJ = 0.0;
            continue;
        }
        double ue[12];
        gatherElementDisplacement(mesh, displacement, e, ue);
        ElementState tmp = st;
        evaluateElement(e, ue, tmp, false, false, false, nullptr);
        elements[static_cast<size_t>(e)] = tmp;
    }
}

void FEMBody::assembleInternalForces() {
    const int n = nodeCount();
    internalForce.assign(static_cast<size_t>(n), Vec3{});
    const int nt = static_cast<int>(mesh.tets.size());
    for (int e = 0; e < nt; ++e) {
        if (e >= static_cast<int>(elements.size()) || !elements[e].active) continue;
        double ue[12];
        gatherElementDisplacement(mesh, displacement, e, ue);
        ElementState tmp = elements[static_cast<size_t>(e)];
        evaluateElement(e, ue, tmp, false, false, false, nullptr);
        const auto& B = elemB[static_cast<size_t>(e)];
        double V = geometry[static_cast<size_t>(e)].volume;
        double fe[12];
        for (int i = 0; i < 12; ++i) {
            double s = 0.0;
            for (int r = 0; r < 6; ++r) s += B[static_cast<size_t>(r * 12 + i)] * tmp.stress[static_cast<size_t>(r)];
            fe[i] = s * V;
        }
        for (int a = 0; a < 4; ++a) {
            Vec3& out = internalForce[static_cast<size_t>(mesh.tets[e][a])];
            out.x += fe[3 * a + 0];
            out.y += fe[3 * a + 1];
            out.z += fe[3 * a + 2];
        }
    }
}

bool FEMBody::updateElementStates() {
    if (mesh.empty()) return false;
    const int nt = static_cast<int>(mesh.tets.size());
    std::vector<int> pendingDelete;
    for (int e = 0; e < nt; ++e) {
        ElementState& st = elements[static_cast<size_t>(e)];
        if (!st.active) continue;
        double ue[12];
        gatherElementDisplacement(mesh, displacement, e, ue);
        ElementState tmp = st;
        evaluateElement(e, ue, tmp, enablePlasticity, fracture.enabled, false, nullptr);
        st = tmp;
        if (fracture.enabled) {
            if (fracture.mode == FractureMode::ElementDeletion && st.failureIndex > 1.0) {
                pendingDelete.push_back(e);
            } else if (fracture.mode == FractureMode::StiffnessDegradation && fracture.deleteFullyDamaged) {
                double residual = std::clamp(fracture.residualStiffnessFraction, 0.0, 1.0);
                if ((1.0 - st.damage) <= residual * (1.0 + 1e-12)) pendingDelete.push_back(e);
            }
        }
    }
    bool deletedAny = false;
    for (int e : pendingDelete) {
        if (deactivateElement(e)) deletedAny = true;
    }
    return deletedAny;
}

bool FEMBody::deactivateElement(int e) {
    if (e < 0 || e >= tetCount() || e >= static_cast<int>(elements.size())) return false;
    ElementState& st = elements[static_cast<size_t>(e)];
    if (!st.active) return false;
    FractureEvent ev;
    ev.element = e;
    ev.time = simTime;
    ev.failureIndex = st.failureIndex;
    ev.vonMisesPa = st.vonMisesStressPa;
    ev.maxPrincipalPa = st.maxPrincipalStressPa;
    ev.equivPlasticStrain = st.equivPlasticStrain;
    ev.centroid = geometry[static_cast<size_t>(e)].centroid;
    fractureEvents.push_back(ev);
    st.active = false;
    st.strain = {};
    st.stress = {};
    st.vonMisesStressPa = 0.0;
    st.maxPrincipalStressPa = 0.0;
    st.minPrincipalStressPa = 0.0;
    st.strainEnergyJ = 0.0;
    ++deletedElementCount;
    systemDirty = true;
    accelReady = false;
    rebuildLumpedMass();
    return true;
}

double FEMBody::damageFactor(int e) const {
    if (e < 0 || e >= static_cast<int>(elements.size()) || !elements[static_cast<size_t>(e)].active) return 0.0;
    return damageFactorForState(elements[static_cast<size_t>(e)].damage);
}

double FEMBody::totalVolume(bool activeOnly) const {
    double v = 0.0;
    const int nt = static_cast<int>(geometry.size());
    for (int e = 0; e < nt; ++e) {
        if (activeOnly && e < static_cast<int>(elements.size()) && !elements[static_cast<size_t>(e)].active) continue;
        v += geometry[static_cast<size_t>(e)].volume;
    }
    return v;
}

double FEMBody::totalMassKg() const {
    double m = 0.0;
    for (double x : nodeMass) m += x;
    return m;
}

Vec3 FEMBody::centerOfMass() const {
    double mTot = 0.0;
    Vec3 sum{};
    const int n = nodeCount();
    for (int i = 0; i < n; ++i) {
        double m = i < static_cast<int>(nodeMass.size()) ? nodeMass[static_cast<size_t>(i)] : 0.0;
        if (m == 0.0) continue;
        Vec3 pos = mesh.nodes[static_cast<size_t>(i)];
        if (i < static_cast<int>(displacement.size())) pos += displacement[static_cast<size_t>(i)];
        sum += pos * m;
        mTot += m;
    }
    return mTot > 0.0 ? sum / mTot : Vec3{};
}

double FEMBody::kineticEnergyJ() const {
    double e = 0.0;
    const int n = nodeCount();
    for (int i = 0; i < n; ++i) {
        if (i >= static_cast<int>(velocity.size()) || i >= static_cast<int>(nodeMass.size())) break;
        e += 0.5 * nodeMass[static_cast<size_t>(i)] * normSquared(velocity[static_cast<size_t>(i)]);
    }
    return e;
}

double FEMBody::strainEnergyJ() const {
    double e = 0.0;
    for (const ElementState& st : elements) if (st.active) e += st.strainEnergyJ;
    return e;
}

double FEMBody::plasticDissipationJ() const {
    double e = 0.0;
    for (const ElementState& st : elements) e += st.plasticWorkJ;
    return e;
}

double FEMBody::gravitationalPotentialChangeJ() const {
    double pe = 0.0;
    const int n = nodeCount();
    for (int i = 0; i < n; ++i) {
        if (i >= static_cast<int>(displacement.size()) || i >= static_cast<int>(nodeMass.size())) break;
        pe -= nodeMass[static_cast<size_t>(i)] * dot(gravity, displacement[static_cast<size_t>(i)]);
    }
    return pe;
}

double FEMBody::totalEnergyJ() const {
    return kineticEnergyJ() + strainEnergyJ() + gravitationalPotentialChangeJ();
}

Vec3 FEMBody::externalForceSum() const {
    std::vector<Vec3> f;
    assembleExternalLoadsFull(f);
    Vec3 sum{};
    for (const Vec3& v : f) sum += v;
    return sum;
}

Vec3 FEMBody::internalForceSum() const {
    Vec3 sum{};
    for (const Vec3& v : internalForce) sum += v;
    return sum;
}

int FEMBody::damagedElementCount(double threshold) const {
    int c = 0;
    for (const ElementState& st : elements) {
        if (st.active && st.damage > threshold) ++c;
    }
    return c;
}

void FEMBody::assembleExternalLoadsFull(std::vector<Vec3>& f) const {
    const int n = nodeCount();
    f.assign(static_cast<size_t>(n), Vec3{});
    for (int i = 0; i < n; ++i) {
        Vec3 v{};
        if (i < static_cast<int>(nodalLoads.size())) v = nodalLoads[static_cast<size_t>(i)];
        if (i < static_cast<int>(nodeMass.size())) v += gravity * nodeMass[static_cast<size_t>(i)];
        f[static_cast<size_t>(i)] = v;
    }
}

void FEMBody::applyPrescribedStiffnessCorrection(std::vector<double>& rhsFree) const {
    const int n = nodeCount();
    std::vector<Vec3> uC(static_cast<size_t>(n), Vec3{});
    const int ndof = 3 * n;
    for (int dof = 0; dof < ndof; ++dof) {
        if (dof < static_cast<int>(fixedDof.size()) && fixedDof[static_cast<size_t>(dof)]) {
            setComponent(uC[static_cast<size_t>(dof / 3)], dof % 3, fixedValue[static_cast<size_t>(dof)]);
        }
    }
    std::vector<Vec3> kUc;
    applyStiffness(uC, kUc);
    for (int eq = 0; eq < freeDofs && eq < static_cast<int>(rhsFree.size()); ++eq) {
        int dof = dofOfEq[static_cast<size_t>(eq)];
        rhsFree[static_cast<size_t>(eq)] -= component(kUc[static_cast<size_t>(dof / 3)], dof % 3);
    }
}

// =============================================================================================
// Explicit velocity-Verlet dynamics and implicit Newmark-beta dynamics
// =============================================================================================
double FEMBody::elementMaxEigenvalue(int e) const {
    if (e < 0 || e >= static_cast<int>(elemK.size())) return 0.0;
    double V = geometry[static_cast<size_t>(e)].volume;
    double rho = material.densityKgM3;
    if (!(V > 0.0) || !(rho > 0.0)) return 0.0;
    double m = rho * V * 0.25;
    double A[144];
    for (int i = 0; i < 144; ++i) A[i] = elemK[static_cast<size_t>(e)][static_cast<size_t>(i)];
    double eig[12];
    jacobiEigenSymmetric(A, 12, eig);
    double maxEig = eig[0];
    for (int i = 1; i < 12; ++i) maxEig = std::max(maxEig, eig[i]);
    if (!(maxEig > 0.0)) return 0.0;
    return maxEig / m;
}

void FEMBody::refreshElementEigenvalues() {
    const int nt = tetCount();
    elemMaxEigenvalueCache.assign(static_cast<size_t>(nt), 0.0);
    for (int e = 0; e < nt; ++e) {
        if (e < static_cast<int>(elements.size()) && elements[static_cast<size_t>(e)].active) {
            elemMaxEigenvalueCache[static_cast<size_t>(e)] = elementMaxEigenvalue(e);
        }
    }
}

double FEMBody::criticalTimeStep() const {
    const int nt = tetCount();
    const bool cacheReady = static_cast<int>(elemMaxEigenvalueCache.size()) == nt;
    double maxLambda = 0.0;
    for (int e = 0; e < nt; ++e) {
        if (e >= static_cast<int>(elements.size()) || !elements[static_cast<size_t>(e)].active) continue;
        double lamEig = cacheReady ? elemMaxEigenvalueCache[static_cast<size_t>(e)] : elementMaxEigenvalue(e);
        double lam = lamEig * damageFactor(e);
        if (lam > maxLambda) maxLambda = lam;
    }
    if (!(maxLambda > 0.0)) return std::numeric_limits<double>::infinity();
    return 2.0 / std::sqrt(maxLambda);
}

double FEMBody::suggestedTimeStep(double safety) const {
    return safety * criticalTimeStep();
}

void FEMBody::computeAcceleration() {
    const int n = nodeCount();
    if (static_cast<int>(acceleration.size()) != n) acceleration.assign(static_cast<size_t>(n), Vec3{});
    if (static_cast<int>(velocity.size()) != n) velocity.assign(static_cast<size_t>(n), Vec3{});
    assembleInternalForces();
    std::vector<Vec3> fext;
    assembleExternalLoadsFull(fext);
    std::vector<Vec3> kv;
    if (rayleighBeta != 0.0) applyStiffness(velocity, kv);
    else kv.assign(static_cast<size_t>(n), Vec3{});
    for (int i = 0; i < n; ++i) {
        double m = i < static_cast<int>(nodeMass.size()) ? nodeMass[static_cast<size_t>(i)] : 0.0;
        for (int c = 0; c < 3; ++c) {
            int dof = dofIndex(i, c);
            double a = 0.0;
            bool fixed = dof < static_cast<int>(fixedDof.size()) && fixedDof[static_cast<size_t>(dof)];
            if (!fixed && m > 1e-30) {
                double f = component(fext[static_cast<size_t>(i)], c) -
                           component(internalForce[static_cast<size_t>(i)], c) -
                           rayleighAlpha * m * component(velocity[static_cast<size_t>(i)], c) -
                           rayleighBeta * component(kv[static_cast<size_t>(i)], c);
                a = f / m;
            }
            setComponent(acceleration[static_cast<size_t>(i)], c, a);
        }
    }
}

void FEMBody::initializeExplicit() {
    recoverAll();
    computeAcceleration();
    accelReady = true;
}

void FEMBody::stepExplicit(double dt) {
    if (mesh.empty() || !(dt > 0.0)) return;
    if (!accelReady) initializeExplicit();
    const int n = nodeCount();
    const int ndof = 3 * n;
    for (int dof = 0; dof < ndof; ++dof) {
        if (dof < static_cast<int>(fixedDof.size()) && fixedDof[static_cast<size_t>(dof)]) {
            int node = dof / 3, c = dof % 3;
            setComponent(displacement[static_cast<size_t>(node)], c, fixedValue[static_cast<size_t>(dof)]);
            setComponent(velocity[static_cast<size_t>(node)], c, 0.0);
            setComponent(acceleration[static_cast<size_t>(node)], c, 0.0);
        }
    }
    std::vector<Vec3> vHalf(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        for (int c = 0; c < 3; ++c) {
            int dof = dofIndex(i, c);
            bool fixed = dof < static_cast<int>(fixedDof.size()) && fixedDof[static_cast<size_t>(dof)];
            double vh = component(velocity[static_cast<size_t>(i)], c);
            if (!fixed) vh += 0.5 * dt * component(acceleration[static_cast<size_t>(i)], c);
            setComponent(vHalf[static_cast<size_t>(i)], c, vh);
        }
    }
    for (int i = 0; i < n; ++i) {
        for (int c = 0; c < 3; ++c) {
            int dof = dofIndex(i, c);
            bool fixed = dof < static_cast<int>(fixedDof.size()) && fixedDof[static_cast<size_t>(dof)];
            double u = component(displacement[static_cast<size_t>(i)], c);
            if (fixed) u = fixedValue[static_cast<size_t>(dof)];
            else u += dt * component(vHalf[static_cast<size_t>(i)], c);
            setComponent(displacement[static_cast<size_t>(i)], c, u);
        }
    }
    updateElementStates();
    assembleInternalForces();
    std::vector<Vec3> fext;
    assembleExternalLoadsFull(fext);
    std::vector<Vec3> kv;
    if (rayleighBeta != 0.0) applyStiffness(vHalf, kv);
    else kv.assign(static_cast<size_t>(n), Vec3{});
    std::vector<Vec3> aNew(static_cast<size_t>(n), Vec3{});
    for (int i = 0; i < n; ++i) {
        double m = i < static_cast<int>(nodeMass.size()) ? nodeMass[static_cast<size_t>(i)] : 0.0;
        for (int c = 0; c < 3; ++c) {
            int dof = dofIndex(i, c);
            double a = 0.0;
            bool fixed = dof < static_cast<int>(fixedDof.size()) && fixedDof[static_cast<size_t>(dof)];
            if (!fixed && m > 1e-30) {
                double f = component(fext[static_cast<size_t>(i)], c) -
                           component(internalForce[static_cast<size_t>(i)], c) -
                           rayleighAlpha * m * component(vHalf[static_cast<size_t>(i)], c) -
                           rayleighBeta * component(kv[static_cast<size_t>(i)], c);
                a = f / m;
            }
            setComponent(aNew[static_cast<size_t>(i)], c, a);
        }
    }
    for (int i = 0; i < n; ++i) {
        for (int c = 0; c < 3; ++c) {
            int dof = dofIndex(i, c);
            bool fixed = dof < static_cast<int>(fixedDof.size()) && fixedDof[static_cast<size_t>(dof)];
            double v = 0.0;
            if (!fixed) {
                v = component(vHalf[static_cast<size_t>(i)], c) +
                    0.5 * dt * component(aNew[static_cast<size_t>(i)], c);
            }
            setComponent(velocity[static_cast<size_t>(i)], c, v);
        }
    }
    acceleration = aNew;
    simTime += dt;
    ++stepCount;
    accelReady = true;
}

void FEMBody::initializeImplicitAcceleration(const SolverOptions& opt) {
    ensureSystem();
    const int n = nodeCount();
    if (static_cast<int>(acceleration.size()) != n) acceleration.assign(static_cast<size_t>(n), Vec3{});
    assembleInternalForces();
    std::vector<Vec3> fext;
    assembleExternalLoadsFull(fext);
    std::vector<Vec3> mv, kv;
    applyMass(velocity, mv);
    if (rayleighBeta != 0.0) applyStiffness(velocity, kv);
    else kv.assign(static_cast<size_t>(n), Vec3{});
    std::vector<double> rhsFree(static_cast<size_t>(freeDofs), 0.0);
    for (int eq = 0; eq < freeDofs; ++eq) {
        int dof = dofOfEq[static_cast<size_t>(eq)];
        int node = dof / 3, c = dof % 3;
        rhsFree[static_cast<size_t>(eq)] = component(fext[static_cast<size_t>(node)], c) -
                                           component(internalForce[static_cast<size_t>(node)], c) -
                                           rayleighAlpha * component(mv[static_cast<size_t>(node)], c) -
                                           rayleighBeta * component(kv[static_cast<size_t>(node)], c);
    }
    SparseMatrixCSR M = assembleMatrix(0.0, 1.0);
    std::vector<double> afree(static_cast<size_t>(freeDofs), 0.0);
    solvePCG(M, rhsFree, afree, opt);
    acceleration.assign(static_cast<size_t>(n), Vec3{});
    for (int eq = 0; eq < freeDofs; ++eq) {
        int dof = dofOfEq[static_cast<size_t>(eq)];
        setComponent(acceleration[static_cast<size_t>(dof / 3)], dof % 3, afree[static_cast<size_t>(eq)]);
    }
    accelReady = true;
}

SolverStats FEMBody::stepImplicitNewmark(double dt, const SolverOptions& opt) {
    SolverStats stats;
    if (mesh.empty() || !(dt > 0.0)) return stats;
    ensureSystem();
    if (!accelReady) initializeImplicitAcceleration(opt);
    const int n = nodeCount();
    const int ndof = 3 * n;
    const double gammaN = 0.5;
    const double betaN = 0.25;
    std::vector<Vec3> uPred(static_cast<size_t>(n), Vec3{});
    std::vector<Vec3> vPred(static_cast<size_t>(n), Vec3{});
    for (int dof = 0; dof < ndof; ++dof) {
        int node = dof / 3, c = dof % 3;
        bool fixed = dof < static_cast<int>(fixedDof.size()) && fixedDof[static_cast<size_t>(dof)];
        double up = 0.0, vp = 0.0;
        if (fixed) {
            up = fixedValue[static_cast<size_t>(dof)];
            setComponent(displacement[static_cast<size_t>(node)], c, up);
        } else {
            double u = component(displacement[static_cast<size_t>(node)], c);
            double v = component(velocity[static_cast<size_t>(node)], c);
            double a = component(acceleration[static_cast<size_t>(node)], c);
            up = u + dt * v + dt * dt * (0.5 - betaN) * a;
            vp = v + dt * (1.0 - gammaN) * a;
        }
        setComponent(uPred[static_cast<size_t>(node)], c, up);
        setComponent(vPred[static_cast<size_t>(node)], c, vp);
    }
    std::vector<Vec3> fext, mv, ku, kv;
    assembleExternalLoadsFull(fext);
    applyMass(vPred, mv);
    applyStiffness(uPred, ku);
    if (rayleighBeta != 0.0) applyStiffness(vPred, kv);
    else kv.assign(static_cast<size_t>(n), Vec3{});
    std::vector<double> rhsFree(static_cast<size_t>(freeDofs), 0.0);
    for (int eq = 0; eq < freeDofs; ++eq) {
        int dof = dofOfEq[static_cast<size_t>(eq)];
        int node = dof / 3, c = dof % 3;
        rhsFree[static_cast<size_t>(eq)] = component(fext[static_cast<size_t>(node)], c) -
                                           component(ku[static_cast<size_t>(node)], c) -
                                           rayleighAlpha * component(mv[static_cast<size_t>(node)], c) -
                                           rayleighBeta * component(kv[static_cast<size_t>(node)], c);
    }
    double massCoeff = 1.0 + gammaN * dt * rayleighAlpha;
    double stiffCoeff = betaN * dt * dt + gammaN * dt * rayleighBeta;
    SparseMatrixCSR A = assembleMatrix(stiffCoeff, massCoeff);
    std::vector<double> afree(static_cast<size_t>(freeDofs), 0.0);
    for (int eq = 0; eq < freeDofs; ++eq) {
        int dof = dofOfEq[static_cast<size_t>(eq)];
        afree[static_cast<size_t>(eq)] = component(acceleration[static_cast<size_t>(dof / 3)], dof % 3);
    }
    stats = solvePCG(A, rhsFree, afree, opt);
    for (int eq = 0; eq < freeDofs; ++eq) {
        int dof = dofOfEq[static_cast<size_t>(eq)];
        int node = dof / 3, c = dof % 3;
        double aNew = afree[static_cast<size_t>(eq)];
        double uNew = component(uPred[static_cast<size_t>(node)], c) + betaN * dt * dt * aNew;
        double vNew = component(vPred[static_cast<size_t>(node)], c) + gammaN * dt * aNew;
        setComponent(displacement[static_cast<size_t>(node)], c, uNew);
        setComponent(velocity[static_cast<size_t>(node)], c, vNew);
        setComponent(acceleration[static_cast<size_t>(node)], c, aNew);
    }
    for (int dof = 0; dof < ndof; ++dof) {
        if (dof < static_cast<int>(fixedDof.size()) && fixedDof[static_cast<size_t>(dof)]) {
            int node = dof / 3, c = dof % 3;
            setComponent(displacement[static_cast<size_t>(node)], c, fixedValue[static_cast<size_t>(dof)]);
            setComponent(velocity[static_cast<size_t>(node)], c, 0.0);
            setComponent(acceleration[static_cast<size_t>(node)], c, 0.0);
        }
    }
    simTime += dt;
    ++stepCount;
    recoverAll();
    assembleInternalForces();
    accelReady = true;
    return stats;
}

// =============================================================================================
// Static solvers: linear elastic and nonlinear Newton (J2 plasticity + fracture deletion)
// =============================================================================================
SolverStats FEMBody::solveStatic(const SolverOptions& opt) {
    SolverStats stats;
    if (mesh.empty()) {
        stats.converged = true;
        return stats;
    }
    ensureSystem();
    const int n = nodeCount();
    const int ndof = 3 * n;
    for (int dof = 0; dof < ndof; ++dof) {
        if (dof < static_cast<int>(fixedDof.size()) && fixedDof[static_cast<size_t>(dof)]) {
            setComponent(displacement[static_cast<size_t>(dof / 3)], dof % 3, fixedValue[static_cast<size_t>(dof)]);
        }
    }
    std::vector<Vec3> fext;
    assembleExternalLoadsFull(fext);
    std::vector<double> rhsFree(static_cast<size_t>(freeDofs), 0.0);
    for (int eq = 0; eq < freeDofs; ++eq) {
        int dof = dofOfEq[static_cast<size_t>(eq)];
        rhsFree[static_cast<size_t>(eq)] = component(fext[static_cast<size_t>(dof / 3)], dof % 3);
    }
    applyPrescribedStiffnessCorrection(rhsFree);
    SparseMatrixCSR A = assembleMatrix(1.0, 0.0);
    std::vector<double> xfree(static_cast<size_t>(freeDofs), 0.0);
    for (int eq = 0; eq < freeDofs; ++eq) {
        int dof = dofOfEq[static_cast<size_t>(eq)];
        xfree[static_cast<size_t>(eq)] = component(displacement[static_cast<size_t>(dof / 3)], dof % 3);
    }
    stats = solvePCG(A, rhsFree, xfree, opt);
    for (int eq = 0; eq < freeDofs; ++eq) {
        int dof = dofOfEq[static_cast<size_t>(eq)];
        setComponent(displacement[static_cast<size_t>(dof / 3)], dof % 3, xfree[static_cast<size_t>(eq)]);
    }
    for (int dof = 0; dof < ndof; ++dof) {
        if (dof < static_cast<int>(fixedDof.size()) && fixedDof[static_cast<size_t>(dof)]) {
            setComponent(displacement[static_cast<size_t>(dof / 3)], dof % 3, fixedValue[static_cast<size_t>(dof)]);
        }
    }
    velocity.assign(static_cast<size_t>(n), Vec3{});
    acceleration.assign(static_cast<size_t>(n), Vec3{});
    recoverAll();
    assembleInternalForces();
    accelReady = false;
    return stats;
}

SolverStats FEMBody::solveStaticNonlinear(const SolverOptions& opt) {
    SolverStats stats;
    if (mesh.empty()) {
        stats.converged = true;
        return stats;
    }
    ensureSystem();
    const int n = nodeCount();
    const int ndof = 3 * n;
    for (int dof = 0; dof < ndof; ++dof) {
        if (dof < static_cast<int>(fixedDof.size()) && fixedDof[static_cast<size_t>(dof)]) {
            setComponent(displacement[static_cast<size_t>(dof / 3)], dof % 3, fixedValue[static_cast<size_t>(dof)]);
        }
    }
    velocity.assign(static_cast<size_t>(n), Vec3{});
    acceleration.assign(static_cast<size_t>(n), Vec3{});
    bool finalConverged = false;
    double globalInitial = 0.0, globalFinal = 0.0;
    bool globalSet = false;
    int totalIters = 0;
    const int maxCycles = std::min(std::max(1, tetCount()), 60);
    for (int cycle = 0; cycle < maxCycles; ++cycle) {
        ensureSystem();
        const int nfree = freeDofs;
        if (activeElementCount() == 0) {
            finalConverged = true;
            break;
        }
        std::vector<ElementState> committed = elements;
        std::vector<ElementState> trial = elements;
        bool converged = false;
        double initialRes = 0.0, finalRes = 0.0, forceScale = 0.0;
        const int maxNewton = 40;
        for (int nit = 0; nit < maxNewton; ++nit) {
            std::vector<Vec3> fext;
            assembleExternalLoadsFull(fext);
            std::vector<double> rhsFree(static_cast<size_t>(nfree), 0.0);
            for (int eq = 0; eq < nfree; ++eq) {
                int dof = dofOfEq[static_cast<size_t>(eq)];
                rhsFree[static_cast<size_t>(eq)] = component(fext[static_cast<size_t>(dof / 3)], dof % 3);
            }
            SparseMatrixCSR Kt;
            Kt.n = nfree;
            Kt.rowPtr = patternRowPtr;
            Kt.colIdx = patternColIdx;
            Kt.values.assign(patternColIdx.size(), 0.0);
            double internalMag2 = 0.0;
            for (int e = 0; e < tetCount(); ++e) {
                if (!elements[static_cast<size_t>(e)].active) continue;
                double ue[12];
                gatherElementDisplacement(mesh, displacement, e, ue);
                ElementState st = committed[static_cast<size_t>(e)];
                double Dt[36];
                evaluateElement(e, ue, st, enablePlasticity, fracture.enabled, true, Dt);
                trial[static_cast<size_t>(e)] = st;
                double V = geometry[static_cast<size_t>(e)].volume;
                const auto& B = elemB[static_cast<size_t>(e)];
                double fe[12];
                for (int i = 0; i < 12; ++i) {
                    double s = 0.0;
                    for (int r = 0; r < 6; ++r) s += B[static_cast<size_t>(r * 12 + i)] * st.stress[static_cast<size_t>(r)];
                    fe[i] = s * V;
                    internalMag2 += fe[i] * fe[i];
                }
                for (int i = 0; i < 12; ++i) {
                    int eqi = elemEq[static_cast<size_t>(e)][static_cast<size_t>(i)];
                    if (eqi >= 0) rhsFree[static_cast<size_t>(eqi)] -= fe[i];
                }
                double DBt[72];
                for (int r = 0; r < 6; ++r) {
                    for (int j = 0; j < 12; ++j) {
                        double s = 0.0;
                        for (int k = 0; k < 6; ++k) s += Dt[r * 6 + k] * B[static_cast<size_t>(k * 12 + j)];
                        DBt[r * 12 + j] = s;
                    }
                }
                for (int i = 0; i < 12; ++i) {
                    int eqi = elemEq[static_cast<size_t>(e)][static_cast<size_t>(i)];
                    if (eqi < 0) continue;
                    for (int j = 0; j < 12; ++j) {
                        int eqj = elemEq[static_cast<size_t>(e)][static_cast<size_t>(j)];
                        if (eqj < 0) continue;
                        double s = 0.0;
                        for (int r = 0; r < 6; ++r) {
                            s += B[static_cast<size_t>(r * 12 + i)] * DBt[r * 12 + j];
                        }
                        int pos = elemPos[static_cast<size_t>(e)][static_cast<size_t>(i * 12 + j)];
                        if (pos >= 0) Kt.values[static_cast<size_t>(pos)] += s * V;
                    }
                }
            }
            double resNorm2 = 0.0;
            for (int eq = 0; eq < nfree; ++eq) resNorm2 += rhsFree[static_cast<size_t>(eq)] * rhsFree[static_cast<size_t>(eq)];
            double resNorm = std::sqrt(resNorm2);
            if (nit == 0) {
                initialRes = resNorm;
                forceScale = std::max(resNorm, std::sqrt(internalMag2));
            }
            finalRes = resNorm;
            ++totalIters;
            double threshold = std::max(opt.absoluteTolerance, opt.relativeTolerance * std::max(forceScale, 1e-30));
            if (resNorm <= threshold) {
                converged = true;
                break;
            }
            std::vector<double> delta(static_cast<size_t>(nfree), 0.0);
            SolverStats lin = solvePCG(Kt, rhsFree, delta, opt);
            if (!lin.converged && lin.finalResidual > std::max(threshold, resNorm * 0.5)) {
                converged = false;
                break;
            }
            for (int eq = 0; eq < nfree; ++eq) {
                int dof = dofOfEq[static_cast<size_t>(eq)];
                int node = dof / 3, c = dof % 3;
                double val = component(displacement[static_cast<size_t>(node)], c) + delta[static_cast<size_t>(eq)];
                setComponent(displacement[static_cast<size_t>(node)], c, val);
            }
        }
        if (converged) {
            for (int e = 0; e < tetCount(); ++e) {
                if (elements[static_cast<size_t>(e)].active) elements[static_cast<size_t>(e)] = trial[static_cast<size_t>(e)];
            }
            if (!globalSet) {
                globalInitial = initialRes;
                globalSet = true;
            }
            globalFinal = finalRes;
            finalConverged = true;
        } else {
            for (int e = 0; e < tetCount(); ++e) {
                if (elements[static_cast<size_t>(e)].active) elements[static_cast<size_t>(e)] = trial[static_cast<size_t>(e)];
            }
            if (!globalSet) {
                globalInitial = initialRes;
                globalSet = true;
            }
            globalFinal = finalRes;
            finalConverged = false;
            break;
        }
        if (fracture.enabled && fracture.mode == FractureMode::ElementDeletion) {
            std::vector<int> failed;
            for (int e = 0; e < tetCount(); ++e) {
                if (elements[static_cast<size_t>(e)].active && elements[static_cast<size_t>(e)].failureIndex > 1.0) {
                    failed.push_back(e);
                }
            }
            if (!failed.empty()) {
                for (int e : failed) deactivateElement(e);
                accelReady = false;
                continue;
            }
        }
        break;
    }
    assembleInternalForces();
    stats.converged = finalConverged;
    stats.iterations = totalIters;
    stats.initialResidual = globalInitial;
    stats.finalResidual = globalFinal;
    stats.relativeResidual = globalInitial > 0.0 ? globalFinal / globalInitial : globalFinal;
    accelReady = false;
    return stats;
}

} // namespace tl::phys::fem

