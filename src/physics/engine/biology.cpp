#include "physics/engine/biology.h"
#include <algorithm>
#include <cmath>

namespace tl::phys {

CellGenome CellGenome::defaultHeterotroph() {
    CellGenome g;
    g.g = {2.0, 0.50, 0.002, 2.0e-12, 1000.0, 293.15, 15.0, 1e-3, 0.0, 0.01};
    return g;
}
CellGenome CellGenome::defaultPhototroph() {
    CellGenome g;
    g.g = {0.4, 0.45, 0.0005, 2.0e-12, 1200.0, 293.15, 18.0, 1e-3, 0.8, 0.01};
    return g;
}
double cellVolumeM3(double massKg) { return std::max(0.0, massKg) / 1000.0; }
double cellRadiusM(double massKg) {
    double v = cellVolumeM3(massKg);
    return std::cbrt(3.0 * v / (4.0 * 3.141592653589793));
}
double Cell::radiusM() const { return cellRadiusM(massKg); }
double metabolicTempFactor(double tempK, double tempOptK, double tempTolK, double q10, double refTempK) {
    double tol = std::max(tempTolK, 1.0);
    double shape = std::exp(-std::pow((tempK - tempOptK) / tol, 2.0));
    double q = std::pow(std::max(q10, 0.1), (tempK - refTempK) / 10.0);
    return std::clamp(shape * std::min(q, 4.0), 0.0, 5.0);
}
double monodUptakeRate(double uptakeMax, double halfSat, double nutrientKgM2, double massKg) {
    double n = std::max(0.0, nutrientKgM2);
    double k = std::max(halfSat, 1e-9);
    return std::max(0.0, uptakeMax) * std::max(0.0, massKg) * n / (k + n);
}

void Ecosystem2D::init(int nx_, int nz_, double x0_, double z0_, double cellSize_, const EcosystemParams& p,
                       double initialNutrient, double initialOxygen) {
    nx = std::max(1, nx_); nz = std::max(1, nz_);
    x0 = x0_; z0 = z0_; cellSize = std::max(1e-6, cellSize_);
    params = p;
    rngState = p.rngSeed;
    size_t n = (size_t)nx * (size_t)nz;
    nutrientKgM2.assign(n, std::max(0.0, initialNutrient));
    oxygenKgM2.assign(n, std::max(0.0, initialOxygen));
    toxinKgM2.assign(n, 0.0);
    detritusKgM2.assign(n, 0.0);
    cells.clear(); simTime = 0.0;
}
double Ecosystem2D::randU() {
    uint64_t z = (rngState += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    z ^= z >> 31;
    return (double)(z >> 11) * (1.0 / 9007199254740992.0);
}
double Ecosystem2D::randGauss() {
    double u1 = std::max(randU(), 1e-300), u2 = randU();
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * Constants::pi * u2);
}
int Ecosystem2D::sampleIndex(double x, double z, int& ix, int& iz) const {
    ix = std::clamp((int)std::floor((x - x0) / cellSize), 0, nx - 1);
    iz = std::clamp((int)std::floor((z - z0) / cellSize), 0, nz - 1);
    return iz * nx + ix;
}
double Ecosystem2D::sampleField(const std::vector<double>& f, double x, double z) const {
    if(f.empty()) return 0.0;
    double fx = std::clamp((x - x0) / cellSize - 0.5, 0.0, (double)(nx - 1));
    double fz = std::clamp((z - z0) / cellSize - 0.5, 0.0, (double)(nz - 1));
    int ix = (int)std::floor(fx), iz = (int)std::floor(fz);
    int ix1 = std::min(ix + 1, nx - 1), iz1 = std::min(iz + 1, nz - 1);
    double tx = fx - ix, tz = fz - iz;
    auto at = [&](int i, int j){ return f[(size_t)j * nx + i]; };
    return (at(ix,iz)*(1-tx) + at(ix1,iz)*tx)*(1-tz) + (at(ix,iz1)*(1-tx) + at(ix1,iz1)*tx)*tz;
}
void Ecosystem2D::addToField(std::vector<double>& f, double x, double z, double deltaKgM2) {
    if(f.empty()) return;
    double fx = std::clamp((x - x0) / cellSize - 0.5, 0.0, (double)(nx - 1));
    double fz = std::clamp((z - z0) / cellSize - 0.5, 0.0, (double)(nz - 1));
    int ix = (int)std::floor(fx), iz = (int)std::floor(fz);
    int ix1 = std::min(ix + 1, nx - 1), iz1 = std::min(iz + 1, nz - 1);
    double tx = fx - ix, tz = fz - iz;
    // distribute conservatively over 4 bilinear neighbours (weights sum to 1)
    auto add = [&](int i, int j, double w) {
        size_t k = (size_t)j * nx + i;
        f[k] = std::max(0.0, f[k] + deltaKgM2 * w);
    };
    add(ix,iz,(1-tx)*(1-tz)); add(ix1,iz,tx*(1-tz)); add(ix,iz1,(1-tx)*tz); add(ix1,iz1,tx*tz);
}
void Ecosystem2D::addNutrientBox(double cx, double cz, double halfSizeM, double addKgM2) {
    for(int j = 0; j < nz; j++) for(int i = 0; i < nx; i++) {
        double x = x0 + ((double)i + 0.5) * cellSize, z = z0 + ((double)j + 0.5) * cellSize;
        if(std::fabs(x - cx) <= halfSizeM && std::fabs(z - cz) <= halfSizeM)
            nutrientKgM2[(size_t)j * nx + i] += std::max(0.0, addKgM2);
    }
}
void Ecosystem2D::addUniformNutrient(double kgM2) {
    for(auto& v : nutrientKgM2) v = std::max(0.0, v + kgM2);
}
uint64_t Ecosystem2D::addCell(double x, double z, const CellGenome& genome, double massKg, double energyJ, int lineage, int generation) {
    Cell c;
    c.id = nextId++;
    c.pos[0] = x; c.pos[1] = z;
    c.massKg = std::max(1e-18, massKg);
    c.energyJ = energyJ;
    c.genome = genome;
    c.lineage = lineage;
    c.generation = generation;
    cells.push_back(c);
    return c.id;
}
static double sumVec(const std::vector<double>& v) { double s = 0; for(double x : v) s += x; return s; }
double Ecosystem2D::totalNutrientKgM2() const { return sumVec(nutrientKgM2); }
double Ecosystem2D::totalDetritusKgM2() const { return sumVec(detritusKgM2); }
double Ecosystem2D::totalBiomassKgM2() const {
    double totalArea = (double)nx * (double)nz * cellSize * cellSize;
    double m = 0; for(const auto& c : cells) if(c.alive) m += c.massKg;
    return totalArea > 0 ? m / totalArea : 0.0;
}
double Ecosystem2D::totalConservedMassKgM2() const {
    double N = (double)(nx * nz);
    double fields = (sumVec(nutrientKgM2) + sumVec(detritusKgM2)) / std::max(N, 1.0);
    return fields + totalBiomassKgM2();
}
int Ecosystem2D::aliveCellCount() const { int c = 0; for(auto& x : cells) if(x.alive) c++; return c; }
double Ecosystem2D::meanGene(int gene, int lineageFilter) const {
    if(gene < 0 || gene >= GENOME_GENES) return 0.0;
    double s = 0; int n = 0;
    for(auto& c : cells) if(c.alive && (lineageFilter < 0 || c.lineage == lineageFilter)) { s += c.genome.g[(size_t)gene]; n++; }
    return n ? s / (double)n : 0.0;
}
CellGenome Ecosystem2D::mutate(const CellGenome& parent) {
    CellGenome g = parent;
    if(!params.enableMutation) return g;
    double rate = std::clamp(parent.g[7], 0.0, 1.0);
    // mutation sigma scales with mutationRate gene; each gene gets Gaussian noise
    for(int j = 0; j < GENOME_GENES; j++) {
        if(j == 7) continue;
        double sigma = rate * std::max(std::fabs(parent.g[(size_t)j]), 1e-6) * 0.5 + 1e-5;
        if(randU() < std::clamp(rate * 10.0, 0.0, 1.0)) g.g[(size_t)j] += randGauss() * sigma;
    }
    g.g[0] = std::clamp(g.g[0], 0.01, 50.0);
    g.g[1] = std::clamp(g.g[1], 0.05, 0.95);
    g.g[2] = std::clamp(g.g[2], 0.0, 0.05);
    g.g[3] = std::clamp(g.g[3], 2e-13, 1e-9);
    g.g[4] = std::clamp(g.g[4], 10.0, 1e6);
    g.g[5] = std::clamp(g.g[5], 250.0, 350.0);
    g.g[6] = std::clamp(g.g[6], 2.0, 80.0);
    g.g[7] = std::clamp(g.g[7], 1e-8, 0.5);
    g.g[8] = std::clamp(g.g[8], 0.0, 1.0);
    g.g[9] = std::clamp(g.g[9], 1e-5, 10.0);
    return g;
}
void Ecosystem2D::diffuseField(std::vector<double>& f, double D, double dt) {
    if(D <= 0.0 || dt <= 0.0 || f.empty()) return;
    double k = std::min(D * dt / (cellSize * cellSize), 0.2);
    std::vector<double> out = f;
    for(int j = 0; j < nz; j++) for(int i = 0; i < nx; i++) {
        size_t c = (size_t)j * nx + i;
        double lap = 0.0;
        if(i > 0) lap += f[c - 1] - f[c];
        if(i < nx - 1) lap += f[c + 1] - f[c];
        if(j > 0) lap += f[c - (size_t)nx] - f[c];
        if(j < nz - 1) lap += f[c + (size_t)nx] - f[c];
        out[c] = std::max(0.0, f[c] + k * lap);
    }
    f.swap(out);
}
void Ecosystem2D::advectField(std::vector<double>& f, const FluidGrid2D& fluid, double dt) {
    if(f.empty() || fluid.nx <= 0 || fluid.ny <= 0) return;
    // map fluid cell centers (same grid if dimensions match); simple bilinear velocity sampling
    std::vector<double> out = f;
    auto velAt = [&](double x, double z, double& u, double& v) {
        double h = fluid.sampleH(x, z);
        u = h > 1e-6 ? fluid.sampleVelX(x, z) : 0.0;
        v = h > 1e-6 ? fluid.sampleVelZ(x, z) : 0.0;
    };
    // upwind flux on our grid using velocity at faces
    double inv = 1.0 / cellSize;
    std::vector<double> fx((size_t)std::max(0, nx - 1) * nz, 0.0), fz((size_t)std::max(0, nz - 1) * nx, 0.0);
    for(int j = 0; j < nz; j++) for(int i = 0; i < nx - 1; i++) {
        double x = x0 + ((double)i + 1.0) * cellSize, z = z0 + ((double)j + 0.5) * cellSize;
        double u, v; velAt(x, z, u, v);
        size_t a = (size_t)j * nx + i, b = a + 1;
        fx[(size_t)j * (nx - 1) + i] = u * (u >= 0.0 ? f[a] : f[b]);
    }
    for(int j = 0; j < nz - 1; j++) for(int i = 0; i < nx; i++) {
        double x = x0 + ((double)i + 0.5) * cellSize, z = z0 + ((double)j + 1.0) * cellSize;
        double u, v; velAt(x, z, u, v);
        size_t a = (size_t)j * nx + i, b = a + (size_t)nx;
        fz[(size_t)j * nx + i] = v * (v >= 0.0 ? f[a] : f[b]);
    }
    for(int j = 0; j < nz; j++) for(int i = 0; i < nx; i++) {
        size_t k = (size_t)j * nx + i;
        double div = 0.0;
        if(i > 0) div -= fx[(size_t)j * (nx - 1) + (i - 1)];
        if(i < nx - 1) div += fx[(size_t)j * (nx - 1) + i];
        if(j > 0) div -= fz[(size_t)(j - 1) * nx + i];
        if(j < nz - 1) div += fz[(size_t)j * nx + i];
        out[k] = std::max(0.0, f[k] - dt * inv * div);
    }
    f.swap(out);
}

void Ecosystem2D::step(double dt, const FluidGrid2D* fluid) {
    if(dt <= 0.0 || nx <= 0 || nz <= 0) return;
    const double cellArea = cellSize * cellSize;
    // 1) environment transport: diffusion, advection, decay, oxygen supply
    diffuseField(nutrientKgM2, params.nutrientDiffusion, dt);
    diffuseField(oxygenKgM2, params.nutrientDiffusion * 2.0, dt);
    diffuseField(toxinKgM2, params.nutrientDiffusion, dt);
    if(fluid && fluid->nx > 0 && fluid->ny > 0) {
        advectField(nutrientKgM2, *fluid, dt);
        advectField(oxygenKgM2, *fluid, dt);
        advectField(toxinKgM2, *fluid, dt);
        advectField(detritusKgM2, *fluid, dt);
    }
    for(size_t k = 0; k < nutrientKgM2.size(); k++) {
        // nutrient decay -> detritus (mass conserved); detritus remineralises -> nutrient
        double lost = std::max(0.0, nutrientKgM2[k]) * std::clamp(params.nutrientDecayRate, 0.0, 1.0) * dt;
        nutrientKgM2[k] = std::max(0.0, nutrientKgM2[k] - lost);
        detritusKgM2[k] += lost;
        double remin = std::max(0.0, detritusKgM2[k]) * std::clamp(1.0e-5 * dt, 0.0, 1.0);
        detritusKgM2[k] = std::max(0.0, detritusKgM2[k] - remin);
        nutrientKgM2[k] += remin;
        oxygenKgM2[k] = std::max(0.0, oxygenKgM2[k] + params.oxygenSupplyRate * dt);
        toxinKgM2[k] = std::max(0.0, toxinKgM2[k] * std::exp(-0.01 * dt));
    }
    // 2) cell metabolism / growth / division / death
    std::vector<Cell> newborns;
    const int maxCells = 4000;
    for(auto& c : cells) {
        if(!c.alive) continue;
        c.ageS += dt;
        double tempF = metabolicTempFactor(params.tempK, c.genome.g[5], c.genome.g[6], params.q10);
        double nutrient = sampleField(nutrientKgM2, c.pos[0], c.pos[1]);
        double oxygen = sampleField(oxygenKgM2, c.pos[0], c.pos[1]);
        double toxin = sampleField(toxinKgM2, c.pos[0], c.pos[1]);
        double oxFactor = oxygen / (0.005 + oxygen);
        double uptakeRate = monodUptakeRate(c.genome.g[0], c.genome.g[9], nutrient, c.massKg)
                          * tempF * oxFactor * (1.0 + 0.5 * c.genome.g[8] * params.lightWm2 * 1e-3);
        double take = std::min(uptakeRate * dt, nutrient * cellArea * 0.25);
        // energy & biomass gain
        double yield = std::clamp(c.genome.g[1], 0.05, 0.95);
        double dMass = take * yield;
        c.massKg += dMass;
        c.energyJ += take * 1.5e7; // biochemical energy released per kg nutrient oxidised
        // maintenance burn (biomass -> energy, respired to detritus to conserve mass)
        double maintEnergy = params.maintenanceRateWPerKg * c.massKg / std::max(tempF, 0.05) * dt;
        c.energyJ -= maintEnergy;
        if(c.energyJ < 0.0) {
            double burnMass = std::min(c.massKg * 0.9, -c.energyJ / 1.5e7);
            c.massKg -= burnMass;
            c.energyJ = 0.0;
            addToField(detritusKgM2, c.pos[0], c.pos[1], burnMass / cellArea);
            // burning consumes oxygen
            addToField(oxygenKgM2, c.pos[0], c.pos[1], -std::min(oxygen * 0.5, burnMass * 2.0 / cellArea));
        }
        // nutrient removal + waste detritus (conserves mass: take = biomass gain + waste)
        addToField(nutrientKgM2, c.pos[0], c.pos[1], -take / cellArea);
        double waste = std::max(0.0, take - dMass);
        if(waste > 0.0) addToField(detritusKgM2, c.pos[0], c.pos[1], waste / cellArea);
        // toxin mortality
        if(params.enableDeathDecay && toxin > 0.0 && randU() < std::min(1.0, toxin * 1e-3 * dt)) c.alive = false;
        if(c.ageS > c.genome.g[4]) c.alive = false;
        if(c.massKg < 1e-17) c.alive = false;
        // chemotaxis + motility + Brownian jitter
        double dx = 0.0, dz = 0.0;
        double nL = sampleField(nutrientKgM2, c.pos[0] - cellSize, c.pos[1]);
        double nR = sampleField(nutrientKgM2, c.pos[0] + cellSize, c.pos[1]);
        double nD = sampleField(nutrientKgM2, c.pos[0], c.pos[1] - cellSize);
        double nU = sampleField(nutrientKgM2, c.pos[0], c.pos[1] + cellSize);
        double gx = nR - nL, gz = nU - nD;
        double gl = std::sqrt(gx*gx + gz*gz);
        if(gl > 1e-12) { gx /= gl; gz /= gl; }
        double mot = c.genome.g[2];
        c.vel[0] = (c.vel[0] + gx * mot * dt * 0.5) * std::exp(-2.0 * dt) + mot * 0.05 * randGauss() * std::sqrt(std::max(dt, 1e-12));
        c.vel[1] = (c.vel[1] + gz * mot * dt * 0.5) * std::exp(-2.0 * dt) + mot * 0.05 * randGauss() * std::sqrt(std::max(dt, 1e-12));
        c.pos[0] = std::clamp(c.pos[0] + c.vel[0] * dt, x0, x0 + nx * cellSize);
        c.pos[1] = std::clamp(c.pos[1] + c.vel[1] * dt, z0, z0 + nz * cellSize);
        // division
        if(params.enableDivision && c.alive && c.massKg >= c.genome.g[3] && c.ageS > 1.0 && c.energyJ > 0.0
           && (int)(cells.size() + newborns.size()) < maxCells) {
            double daughterMass = c.massKg * 0.5;
            c.massKg = daughterMass * 0.98; // 2% division cost released as detritus
            double divCost = daughterMass * 0.04;
            addToField(detritusKgM2, c.pos[0], c.pos[1], divCost / cellArea);
            Cell child = c;
            child.id = nextId++;
            child.massKg = daughterMass * 0.98;
            child.energyJ = c.energyJ * 0.5;
            c.energyJ *= 0.5;
            child.ageS = 0.0;
            child.generation = c.generation + 1;
            child.genome = mutate(c.genome);
            double ang = randU() * 2.0 * Constants::pi;
            double off = cellRadiusM(daughterMass) * 1.5;
            child.pos[0] = std::clamp(c.pos[0] + std::cos(ang) * off, x0, x0 + nx * cellSize);
            child.pos[1] = std::clamp(c.pos[1] + std::sin(ang) * off, z0, z0 + nz * cellSize);
            child.vel[0] = c.vel[0]; child.vel[1] = c.vel[1];
            newborns.push_back(child);
        }
    }
    // dead cells -> detritus (mass conserved)
    for(auto& c : cells) {
        if(!c.alive && params.enableDeathDecay) {
            addToField(detritusKgM2, c.pos[0], c.pos[1], std::max(0.0, c.massKg) / cellArea);
            c.massKg = 0.0;
        }
    }
    cells.erase(std::remove_if(cells.begin(), cells.end(), [](const Cell& c){ return !c.alive; }), cells.end());
    for(auto& nb : newborns) cells.push_back(nb);
    simTime += dt;
}

} // namespace tl::phys
