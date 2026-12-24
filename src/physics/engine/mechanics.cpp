#include "physics/engine/mechanics.h"
#include "physics/engine/physics_engine.h"
#include <algorithm>
#include <cmath>

namespace tl::phys {

double youngsModulusPa(const SubstanceSpec& s) {
    std::string n = s.name;
    if(n.find("water") != std::string::npos) return 2.2e9;
    if(n.find("ice") != std::string::npos) return 9.0e9;
    if(n.find("quartz") != std::string::npos || n.find("sand") != std::string::npos || n.find("silica") != std::string::npos) return 70.0e9;
    if(n.find("granite") != std::string::npos) return 50.0e9;
    if(n.find("wood") != std::string::npos || n.find("timber") != std::string::npos) return 12.0e9;
    if(n.find("steel") != std::string::npos || n.find("iron") != std::string::npos) return 200.0e9;
    // derived from surface-energy cohesive strength scale; porous/cemented solids are softer
    double E = 180.0 * std::max(s.cohesiveStrengthPa, 1.0);
    double solidFrac = 1.0 - std::clamp(s.porosity, 0.0, 0.95);
    E *= solidFrac * solidFrac;
    return std::clamp(E, 1.0e8, 2.0e11);
}
double tensileStrengthPa(const SubstanceSpec& s) {
    std::string n = s.name;
    if(n.find("wood") != std::string::npos) return 8.0e7;
    if(n.find("steel") != std::string::npos) return 5.0e8;
    if(n.find("quartz") != std::string::npos || n.find("sand") != std::string::npos) return 3.0e7;
    double ts = 0.06 * std::max(s.cohesiveStrengthPa, 1.0);
    return std::clamp(ts, 1.0e5, 1.5e9);
}
double fractureStrain(const SubstanceSpec& s) {
    return std::clamp(tensileStrengthPa(s) / std::max(youngsModulusPa(s), 1.0), 1.0e-4, 0.25);
}

SoftBody SoftBody::createRod(const SubstanceSpec& mat, double lengthM, double radiusM, int segments,
                             double nodeMassKg, double dampingRatio) {
    SoftBody sb;
    sb.name = mat.name + "_rod";
    int n = std::max(2, segments + 1);
    double E = youngsModulusPa(mat);
    double area = Constants::pi * radiusM * radiusM;
    double L = std::max(lengthM, 1e-9);
    double seg = L / (double)(n - 1);
    for(int i = 0; i < n; i++) {
        SoftNode nd;
        nd.pos[0] = seg * (double)i;
        nd.massKg = std::max(nodeMassKg, 1e-9);
        sb.nodes.push_back(nd);
    }
    double k = E * area / seg;
    double c = 2.0 * dampingRatio * std::sqrt(std::max(k * nodeMassKg, 0.0));
    double bs = fractureStrain(mat);
    for(int i = 0; i < n - 1; i++) {
        SoftBond b;
        b.a = i; b.b = i + 1; b.restLengthM = seg; b.stiffnessNpm = k; b.dampingNs = c; b.breakStrain = bs;
        sb.bonds.push_back(b);
    }
    return sb;
}
SoftBody SoftBody::createPlate(const SubstanceSpec& mat, double widthM, double heightM, double thicknessM,
                               int nx, int ny, double nodeMassKg, double dampingRatio) {
    SoftBody sb;
    sb.name = mat.name + "_plate";
    nx = std::max(2, nx); ny = std::max(2, ny);
    double dx = std::max(widthM, 1e-9) / (double)(nx - 1);
    double dy = std::max(heightM, 1e-9) / (double)(ny - 1);
    double E = youngsModulusPa(mat), t = std::max(thicknessM, 1e-4);
    double bs = fractureStrain(mat);
    auto id = [&](int i, int j){ return j * nx + i; };
    for(int j = 0; j < ny; j++) for(int i = 0; i < nx; i++) {
        SoftNode nd; nd.pos[0] = dx * i; nd.pos[1] = dy * j; nd.massKg = std::max(nodeMassKg, 1e-9);
        sb.nodes.push_back(nd);
    }
    auto addBond = [&](int a, int b, double L0, double area) {
        SoftBond bd; bd.a = a; bd.b = b; bd.restLengthM = L0;
        bd.stiffnessNpm = E * area / std::max(L0, 1e-9);
        bd.dampingNs = 2.0 * dampingRatio * std::sqrt(std::max(bd.stiffnessNpm * nodeMassKg, 0.0));
        bd.breakStrain = bs; sb.bonds.push_back(bd);
    };
    for(int j = 0; j < ny; j++) for(int i = 0; i < nx; i++) {
        if(i < nx - 1) addBond(id(i,j), id(i+1,j), dx, t * dy);
        if(j < ny - 1) addBond(id(i,j), id(i,j+1), dy, t * dx);
        if(i < nx - 1 && j < ny - 1) addBond(id(i,j), id(i+1,j+1), std::sqrt(dx*dx + dy*dy), t * dx * 0.5);
    }
    return sb;
}

void SoftBody::computeForces(const double gravityAccel[3]) {
    for(auto& n : nodes) {
        n.force[0] = n.force[1] = n.force[2] = 0.0;
        if(gravityAccel && !n.fixed)
            for(int c = 0; c < 3; c++) n.force[c] += n.massKg * gravityAccel[c];
    }
    for(auto& b : bonds) {
        if(b.broken) continue;
        SoftNode& A = nodes[(size_t)b.a];
        SoftNode& B = nodes[(size_t)b.b];
        double d[3] = { B.pos[0]-A.pos[0], B.pos[1]-A.pos[1], B.pos[2]-A.pos[2] };
        double L = std::sqrt(d[0]*d[0] + d[1]*d[1] + d[2]*d[2]);
        if(L < 1e-15) continue;
        double nx = d[0]/L, ny = d[1]/L, nz = d[2]/L;
        double strain = (L - b.restLengthM) / std::max(b.restLengthM, 1e-15);
        if(std::fabs(strain) > b.breakStrain) {
            b.broken = true;
            fractureEventCount++;
            double dL = L - b.restLengthM;
            lastReleasedEnergyJ += 0.5 * b.stiffnessNpm * dL * dL;
            continue;
        }
        double vrel[3] = { B.vel[0]-A.vel[0], B.vel[1]-A.vel[1], B.vel[2]-A.vel[2] };
        double vn = vrel[0]*nx + vrel[1]*ny + vrel[2]*nz;
        double f = b.stiffnessNpm * (L - b.restLengthM) + b.dampingNs * vn;
        // force on A toward B for tension (f>0); on B opposite
        for(int c = 0; c < 3; c++) {
            double fc = (c == 0 ? nx : (c == 1 ? ny : nz)) * f;
            if(!A.fixed) A.force[c] += fc;
            if(!B.fixed) B.force[c] -= fc;
        }
    }
}
void SoftBody::step(double dt, const double gravityAccel[3]) {
    if(dt <= 0.0) return;
    computeForces(gravityAccel);
    for(auto& n : nodes) {
        if(n.fixed) { n.vel[0] = n.vel[1] = n.vel[2] = 0.0; continue; }
        double invM = 1.0 / std::max(n.massKg, 1e-12);
        for(int c = 0; c < 3; c++) {
            n.vel[c] += n.force[c] * invM * dt;
            n.pos[c] += n.vel[c] * dt;
        }
    }
}
double SoftBody::totalMassKg() const { double m = 0; for(auto& n : nodes) m += n.massKg; return m; }
double SoftBody::kineticEnergyJ() const {
    double e = 0; for(auto& n : nodes) e += 0.5 * n.massKg * (n.vel[0]*n.vel[0] + n.vel[1]*n.vel[1] + n.vel[2]*n.vel[2]); return e;
}
double SoftBody::totalMomentum(double out[3]) const {
    out[0] = out[1] = out[2] = 0.0;
    for(auto& n : nodes) for(int c = 0; c < 3; c++) out[c] += n.massKg * n.vel[c];
    return std::sqrt(out[0]*out[0] + out[1]*out[1] + out[2]*out[2]);
}
int SoftBody::intactBondCount() const { int c = 0; for(auto& b : bonds) if(!b.broken) c++; return c; }

void GranularBed2D::init(int nx_, int nz_, double x0_, double z0_, double cell_, const SubstanceSpec& mat,
                         double initialHeightM, double angleOfReposeRad) {
    nx = std::max(1, nx_); nz = std::max(1, nz_);
    x0 = x0_; z0 = z0_; cell = std::max(1e-6, cell_);
    material = mat;
    angleOfReposeRad = std::clamp(angleOfReposeRad, 0.05, 1.4);
    cohesionPa = std::clamp(5.0e-6 * std::max(mat.cohesiveStrengthPa, 1.0), 50.0, 5000.0);
    heightM.assign((size_t)nx * (size_t)nz, std::max(0.0, initialHeightM));
}
double GranularBed2D::bulkDensityKgM3() const {
    return std::max(1.0, material.solidDensity * (1.0 - std::clamp(material.porosity, 0.0, 0.999)));
}
double GranularBed2D::totalMassKg() const {
    double hsum = 0; for(double h : heightM) hsum += std::max(0.0, h);
    return hsum * cell * cell * bulkDensityKgM3();
}
double GranularBed2D::sampleHeight(double x, double z) const {
    if(heightM.empty()) return 0.0;
    double fx = std::clamp((x - x0) / cell - 0.5, 0.0, (double)(nx - 1));
    double fz = std::clamp((z - z0) / cell - 0.5, 0.0, (double)(nz - 1));
    int ix = (int)std::floor(fx), iz = (int)std::floor(fz);
    int ix1 = std::min(ix + 1, nx - 1), iz1 = std::min(iz + 1, nz - 1);
    double tx = fx - ix, tz = fz - iz;
    auto at = [&](int i, int j){ return heightM[(size_t)j * nx + i]; };
    return (at(ix,iz)*(1-tx) + at(ix1,iz)*tx)*(1-tz) + (at(ix,iz1)*(1-tx) + at(ix1,iz1)*tx)*tz;
}
double GranularBed2D::surfaceElevationM(double x, double z) const { return baseElevationM + sampleHeight(x, z); }

ExcavationResult GranularBed2D::excavate(double cx, double cz, double radiusM, double forceN, double toolAreaM2,
                                         double removedFraction) {
    ExcavationResult r;
    if(heightM.empty() || radiusM <= 0.0) return r;
    double stress = std::max(0.0, forceN) / std::max(toolAreaM2, 1e-9);
    if(stress < cohesionPa) { r.toolFailed = true; return r; }
    double penetration = std::clamp((stress - cohesionPa) / std::max(cohesionPa, 1.0), 0.0, 1.0);
    double depthMax = penetration * std::clamp(removedFraction, 0.0, 1.0) * radiusM;
    double rho = bulkDensityKgM3();
    double removedH = 0.0;
    for(int j = 0; j < nz; j++) for(int i = 0; i < nx; i++) {
        double x = x0 + ((double)i + 0.5) * cell, z = z0 + ((double)j + 0.5) * cell;
        double rr = std::sqrt((x - cx)*(x - cx) + (z - cz)*(z - cz));
        if(rr > radiusM) continue;
        double w = 1.0 - std::pow(rr / radiusM, 2.0);
        size_t k = (size_t)j * nx + i;
        double cut = std::min(heightM[k], depthMax * (0.35 + 0.65 * w));
        if(cut > 0.0) { heightM[k] -= cut; removedH += cut; r.cellsAffected++; }
    }
    r.removedVolumeM3 = removedH * cell * cell;
    r.removedMassKg = r.removedVolumeM3 * rho;
    return r;
}

double GranularBed2D::relaxAvalanches(int maxIterations) {
    if(nx <= 1 || nz <= 1 || heightM.empty()) return 0.0;
    double tanTheta = std::tan(angleOfReposeRad);
    double maxSlope = 0.0;
    for(int iter = 0; iter < maxIterations; iter++) {
        double maxExcess = 0.0;
        for(int j = 0; j < nz; j++) for(int i = 0; i < nx; i++) {
            size_t k = (size_t)j * nx + i;
            double h = heightM[k];
            const int di[4] = {1, -1, 0, 0}, dj[4] = {0, 0, 1, -1};
            for(int d = 0; d < 4; d++) {
                int ni = i + di[d], nj = j + dj[d];
                if(ni < 0 || nj < 0 || ni >= nx || nj >= nz) continue;
                size_t nk = (size_t)nj * nx + ni;
                double dh = heightM[k] - heightM[nk];
                double excess = dh - cell * tanTheta;
                if(excess > 1e-9) {
                    double move = 0.25 * excess; // explicit under-relaxed conservative transfer
                    heightM[k] -= move;
                    heightM[nk] += move;
                    maxExcess = std::max(maxExcess, excess);
                }
            }
        }
        if(maxExcess < 1e-7) break;
    }
    // final max slope
    for(int j = 0; j < nz; j++) for(int i = 0; i < nx; i++) {
        size_t k = (size_t)j * nx + i;
        if(i + 1 < nx) maxSlope = std::max(maxSlope, std::fabs(heightM[k] - heightM[(size_t)j*nx+i+1]) / cell);
        if(j + 1 < nz) maxSlope = std::max(maxSlope, std::fabs(heightM[k] - heightM[(size_t)(j+1)*nx+i]) / cell);
    }
    return maxSlope;
}

} // namespace tl::phys
