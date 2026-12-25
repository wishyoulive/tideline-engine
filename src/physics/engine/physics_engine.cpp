#include "physics/engine/physics_engine.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>

namespace tl::phys {

static inline double v3len(const double v[3]) { return std::sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]); }

int PhysicsEngine::addMaterial(const std::string& name, const std::vector<Component>& comp,
                               double solidDensity, double porosity, double surfaceTension) {
    return materials.add(makeSubstance(name, comp, solidDensity, porosity, surfaceTension));
}

void PhysicsEngine::addGravitySource(const std::string& name, double x, double y, double z, double massKg) {
    GravSource s;
    s.name = name; s.pos[0] = x; s.pos[1] = y; s.pos[2] = z; s.massKg = massKg;
    gravSources_.push_back(s);
}

void PhysicsEngine::addDefaultSolarSystemSources() {
    addGravitySource("Sun", Constants::au, 0.0, 0.0, Constants::sunMass);
    addGravitySource("Earth", 0.0, -6.371e6, 0.0, Constants::earthMass);
    addGravitySource("Moon", 0.0, 3.844e8, 0.0, Constants::moonMass);
}

uint64_t PhysicsEngine::spawnSphere(int materialId, double x, double y, double z, double radiusM, EntityKind kind) {
    Entity e;
    e.id = nextId++;
    e.materialId = materialId;
    e.kind = kind;
    e.pos[0] = x; e.pos[1] = y; e.pos[2] = z;
    e.radiusM = std::max(radiusM, 1e-9);
    const SubstanceSpec& m = materials.get(materialId);
    double bulk = std::max(1.0, m.solidDensity * (1.0 - std::clamp(m.porosity, 0.0, 0.999)));
    e.massKg = bulk * (4.0 / 3.0 * Constants::pi * e.radiusM * e.radiusM * e.radiusM);
    e.tempK = m.tempK;
    e.friction = std::clamp(m.friction, 0.0, 2.0);
    e.restitution = std::clamp(m.restitution, 0.0, 1.0);
    bodies_.push_back(e);
    return e.id;
}

uint64_t PhysicsEngine::spawnCustom(const Entity& in) {
    Entity e = in;
    if (e.id == 0) e.id = nextId++;
    if (e.id >= nextId) nextId = e.id + 1;
    if (e.massKg <= 0.0 && !materials.materials.empty()) {
        const SubstanceSpec& m = materials.get(e.materialId);
        double bulk = std::max(1.0, m.solidDensity * (1.0 - std::clamp(m.porosity, 0.0, 0.999)));
        e.massKg = bulk * (4.0 / 3.0 * Constants::pi * std::pow(std::max(e.radiusM, 1e-9), 3.0));
    }
    bodies_.push_back(e);
    return e.id;
}

static Entity* findById(std::vector<Entity>& v, uint64_t id) {
    for(auto& e : v) if(e.id == id) return &e;
    return nullptr;
}
Entity* PhysicsEngine::findBody(uint64_t id) { return findById(bodies_, id); }
const Entity* PhysicsEngine::findBody(uint64_t id) const { return findById(const_cast<std::vector<Entity>&>(bodies_), id); }
bool PhysicsEngine::removeBody(uint64_t id) {
    auto it = std::remove_if(bodies_.begin(), bodies_.end(), [&](const Entity& e){ return e.id == id; });
    if(it == bodies_.end()) return false;
    bodies_.erase(it, bodies_.end());
    return true;
}
bool PhysicsEngine::setBodyPosition(uint64_t id, double x, double y, double z) {
    Entity* e = findBody(id); if(!e) return false; e->pos[0]=x; e->pos[1]=y; e->pos[2]=z; return true;
}
bool PhysicsEngine::applyImpulse(uint64_t id, double jx, double jy, double jz) {
    Entity* e = findBody(id); if(!e || e->fixed || e->massKg <= 0.0) return false;
    e->vel[0] += jx / e->massKg; e->vel[1] += jy / e->massKg; e->vel[2] += jz / e->massKg;
    return true;
}
bool PhysicsEngine::applyImpulseAtPoint(uint64_t id, double jx, double jy, double jz, double px, double py, double pz) {
    Entity* e = findBody(id); if(!e || e->fixed || e->massKg <= 0.0) return false;
    e->vel[0] += jx / e->massKg; e->vel[1] += jy / e->massKg; e->vel[2] += jz / e->massKg;
    double I = e->inertiaKgM2 > 0.0 ? e->inertiaKgM2 : 0.4 * e->massKg * e->radiusM * e->radiusM;
    double rx = px - e->pos[0], ry = py - e->pos[1], rz = pz - e->pos[2];
    double tx = ry * jz - rz * jy, ty = rz * jx - rx * jz, tz = rx * jy - ry * jx;
    if(I > 1e-30) { e->angularVel[0] += tx / I; e->angularVel[1] += ty / I; e->angularVel[2] += tz / I; }
    return true;
}
int PhysicsEngine::fractureBody(uint64_t id, int fragments, double burstSpeedMps) {
    fragments = std::clamp(fragments, 2, 64);
    auto it = std::find_if(bodies_.begin(), bodies_.end(), [&](const Entity& e){ return e.id == id; });
    if(it == bodies_.end() || it->massKg <= 0.0 || it->radiusM <= 0.0) return 0;
    Entity parent = *it;
    double fragR = parent.radiusM / std::cbrt((double)fragments);
    double fragMass = parent.massKg / (double)fragments;
    bodies_.erase(it);
    // deterministic Fibonacci-sphere directions with zero mean (momentum-conserving burst)
    std::vector<double> dirs((size_t)fragments * 3, 0.0);
    for(int k = 0; k < fragments; k++) {
        double z = 1.0 - 2.0 * ((double)k + 0.5) / (double)fragments;
        double rad = std::sqrt(std::max(0.0, 1.0 - z*z));
        double phi = 2.0 * Constants::pi * (double)k * 0.618033988749895;
        dirs[(size_t)k*3+0] = rad * std::cos(phi);
        dirs[(size_t)k*3+1] = rad * std::sin(phi);
        dirs[(size_t)k*3+2] = z;
    }
    double mean[3] = {0,0,0};
    for(int k = 0; k < fragments; k++) for(int c = 0; c < 3; c++) mean[c] += dirs[(size_t)k*3+c];
    for(int c = 0; c < 3; c++) mean[c] /= (double)fragments;
    for(int k = 0; k < fragments; k++) for(int c = 0; c < 3; c++) dirs[(size_t)k*3+c] -= mean[c];
    double offset = 0.5 * std::max(0.0, parent.radiusM - fragR);
    double released = 0.0;
    for(int k = 0; k < fragments; k++) {
        Entity e = parent;
        e.id = 0;
        e.radiusM = fragR;
        e.massKg = fragMass;
        for(int c = 0; c < 3; c++) {
            e.pos[c] = parent.pos[c] + dirs[(size_t)k*3+c] * offset;
            e.vel[c] = parent.vel[c] + dirs[(size_t)k*3+c] * burstSpeedMps;
        }
        spawnCustom(e);
        released += 0.5 * fragMass * burstSpeedMps * burstSpeedMps;
    }
    FractureEvent ev;
    ev.bodyId = id; ev.materialId = parent.materialId; ev.fragments = fragments; ev.releasedEnergyJ = released;
    fractureEvents_.push_back(ev);
    return fragments;
}

static uint64_t splitmix64(uint64_t& st) {
    uint64_t z = (st += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
double PhysicsEngine::randUniform() { return (double)(splitmix64(rngState_) >> 11) * (1.0 / 9007199254740992.0); }
double PhysicsEngine::randGauss() {
    double u1 = std::max(randUniform(), 1e-300), u2 = randUniform();
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * Constants::pi * u2);
}
bool PhysicsEngine::setBodyFixed(uint64_t id, bool fixed) {
    Entity* e = findBody(id); if(!e) return false; e->fixed = fixed; return true;
}
bool PhysicsEngine::setLiquidBridge(uint64_t id, double fraction) {
    Entity* e = findBody(id); if(!e) return false; e->liquidBridgeFraction = std::clamp(fraction, 0.0, 1.0); return true;
}

int PhysicsEngine::addFluidGrid(int nx, int nz, double x0, double z0, double cell, double gravity) {
    FluidGrid2D g;
    g.nx = std::max(1, nx); g.ny = std::max(1, nz);
    g.x0 = x0; g.z0 = z0; g.cell = std::max(1e-6, cell); g.gravity = gravity;
    size_t n = (size_t)g.nx * (size_t)g.ny;
    g.bed.assign(n, 0.0); g.h.assign(n, 0.0); g.qx.assign(n, 0.0); g.qy.assign(n, 0.0); g.foam.assign(n, 0.0);
    g.Ft.assign(n, 0.0); g.Fr.assign(n, 0.0); g.Gb.assign(n, 0.0); g.Nb.assign(n, 0.0); g.Ns.assign(n, 0.0); g.foamAge.assign(n, 0.0);
    fluids_.push_back(std::move(g));
    return (int)fluids_.size() - 1;
}
FluidGrid2D* PhysicsEngine::fluidGrid(int index) {
    return (index >= 0 && index < (int)fluids_.size()) ? &fluids_[(size_t)index] : nullptr;
}
const FluidGrid2D* PhysicsEngine::fluidGrid(int index) const {
    return (index >= 0 && index < (int)fluids_.size()) ? &fluids_[(size_t)index] : nullptr;
}

int PhysicsEngine::addThermoGrid(int nx, int nz, double x0, double z0, double cell, const ThermoMaterial& mat,
                                 double initialTempK) {
    ThermoChemGrid2D g;
    g.init(nx, nz, x0, z0, cell, mat, &chemistry, (int)chemistry.species.size(), initialTempK);
    thermos_.push_back(std::move(g));
    return (int)thermos_.size() - 1;
}
ThermoChemGrid2D* PhysicsEngine::thermoGrid(int index) {
    return (index >= 0 && index < (int)thermos_.size()) ? &thermos_[(size_t)index] : nullptr;
}
const ThermoChemGrid2D* PhysicsEngine::thermoGrid(int index) const {
    return (index >= 0 && index < (int)thermos_.size()) ? &thermos_[(size_t)index] : nullptr;
}

int PhysicsEngine::addAtmosphereGrid(int nx, int nz, double x0, double z0, double cell, double tempK, double pressurePa, double initialQv) {
    AtmosphereGrid2D g;
    g.init(nx, nz, x0, z0, cell, tempK, pressurePa, initialQv);
    atmospheres_.push_back(std::move(g));
    return (int)atmospheres_.size() - 1;
}
AtmosphereGrid2D* PhysicsEngine::atmosphereGrid(int index) {
    return (index >= 0 && index < (int)atmospheres_.size()) ? &atmospheres_[(size_t)index] : nullptr;
}
const AtmosphereGrid2D* PhysicsEngine::atmosphereGrid(int index) const {
    return (index >= 0 && index < (int)atmospheres_.size()) ? &atmospheres_[(size_t)index] : nullptr;
}

int PhysicsEngine::addEMGrid(int nx, int ny, double dx, double courant) {
    FDTDGrid2D g;
    g.init(nx, ny, dx, courant);
    emGrids_.push_back(std::move(g));
    return (int)emGrids_.size() - 1;
}
FDTDGrid2D* PhysicsEngine::emGrid(int index) {
    return (index >= 0 && index < (int)emGrids_.size()) ? &emGrids_[(size_t)index] : nullptr;
}
const FDTDGrid2D* PhysicsEngine::emGrid(int index) const {
    return (index >= 0 && index < (int)emGrids_.size()) ? &emGrids_[(size_t)index] : nullptr;
}

int PhysicsEngine::addEcosystem(int nx, int nz, double x0, double z0, double cellSize, const EcosystemParams& params,
                                double initialNutrient, double initialOxygen) {
    Ecosystem2D e;
    e.init(nx, nz, x0, z0, cellSize, params, initialNutrient, initialOxygen);
    ecosystems_.push_back(std::move(e));
    return (int)ecosystems_.size() - 1;
}
Ecosystem2D* PhysicsEngine::ecosystem(int index) {
    return (index >= 0 && index < (int)ecosystems_.size()) ? &ecosystems_[(size_t)index] : nullptr;
}
const Ecosystem2D* PhysicsEngine::ecosystem(int index) const {
    return (index >= 0 && index < (int)ecosystems_.size()) ? &ecosystems_[(size_t)index] : nullptr;
}

int PhysicsEngine::addField(const std::string& name, int nx, int ny, double x0, double y0, double cell, double initial) {
    ScalarField2D f;
    f.name = name; f.nx = std::max(1, nx); f.ny = std::max(1, ny);
    f.x0 = x0; f.y0 = y0; f.cell = std::max(1e-9, cell);
    f.values.assign((size_t)f.nx * (size_t)f.ny, initial);
    fields_.push_back(std::move(f));
    return (int)fields_.size() - 1;
}
ScalarField2D* PhysicsEngine::field(const std::string& name) {
    for(auto& f : fields_) if(f.name == name) return &f;
    return nullptr;
}
const ScalarField2D* PhysicsEngine::field(const std::string& name) const {
    for(auto& f : fields_) if(f.name == name) return &f;
    return nullptr;
}
double ScalarField2D::sample(double x, double y) const {
    if(values.empty() || nx <= 0 || ny <= 0) return 0.0;
    double fx = (x - x0) / cell, fy = (y - y0) / cell;
    fx = std::clamp(fx, 0.0, (double)(nx - 1));
    fy = std::clamp(fy, 0.0, (double)(ny - 1));
    int ix = (int)std::floor(fx), iy = (int)std::floor(fy);
    int ix1 = std::min(ix + 1, nx - 1), iy1 = std::min(iy + 1, ny - 1);
    double tx = fx - ix, ty = fy - iy;
    auto at = [&](int a, int b){ return values[(size_t)b * (size_t)nx + (size_t)a]; };
    return (at(ix,iy)*(1-tx) + at(ix1,iy)*tx)*(1-ty) + (at(ix,iy1)*(1-tx) + at(ix1,iy1)*tx)*ty;
}
double PhysicsEngine::sampleField(const std::string& name, double x, double y) const {
    const ScalarField2D* f = field(name);
    return f ? f->sample(x, y) : 0.0;
}
void PhysicsEngine::stepFieldDiffusion(ScalarField2D& f, double dt, double k) {
    if(f.nx <= 0 || f.ny <= 0 || k <= 0.0) return;
    double maxK = 0.2 * f.cell * f.cell / std::max(dt, 1e-12);
    double kk = std::min(k, maxK);
    std::vector<double> out = f.values;
    for(int y = 0; y < f.ny; y++) for(int x = 0; x < f.nx; x++) {
        auto at = [&](int a, int b){ a = std::clamp(a, 0, f.nx - 1); b = std::clamp(b, 0, f.ny - 1); return f.values[(size_t)b * (size_t)f.nx + (size_t)a]; };
        double c = at(x, y);
        double lap = at(x+1,y) + at(x-1,y) + at(x,y+1) + at(x,y-1) - 4.0*c;
        out[(size_t)y * (size_t)f.nx + (size_t)x] = c + dt * kk * lap / (f.cell * f.cell);
    }
    f.values.swap(out);
}

void PhysicsEngine::accumulateExternalGravity(ForceAccum& acc, const Entity& e, double f[3]) const {
    f[0] = f[1] = f[2] = 0.0;
    if(!config.enableExternalGravity) return;
    for(const auto& s : gravSources_) {
        double d[3] = { s.pos[0] - e.pos[0], s.pos[1] - e.pos[1], s.pos[2] - e.pos[2] };
        double r2 = d[0]*d[0] + d[1]*d[1] + d[2]*d[2];
        double r = std::sqrt(std::max(r2, 1e-18));
        double a = Constants::G * s.massKg / std::max(r2, 1e-18);
        double mag = a * e.massKg;
        f[0] += d[0] / r * mag; f[1] += d[1] / r * mag; f[2] += d[2] / r * mag;
    }
    for(int c = 0; c < 3; c++) acc.gravity[c] += f[c];
}

void PhysicsEngine::applyMediumForces(ForceAccum& acc, const Entity& e, double dt) {
    if(config.fluidDensityKgM3 <= 0.0 || e.kind == EntityKind::PointMass) return;
    double rho = config.fluidDensityKgM3;
    double mu = std::max(config.fluidViscosityPas, 1e-12);
    double wind[3] = { config.windVelocity[0], config.windVelocity[1], config.windVelocity[2] };
    for(const auto& fg : fluids_) {
        if(fg.inDomain(e.pos[0], e.pos[2]) && fg.nx > 0 && fg.ny > 0) {
            double eta = fg.sampleBed(e.pos[0], e.pos[2]) + fg.sampleH(e.pos[0], e.pos[2]);
            double r = std::max(e.radiusM, 1e-9);
            double frac = std::clamp((eta - (e.pos[1] - r)) / (2.0 * r), 0.0, 1.0);
            if(frac > 0.0) {
                rho = fg.rhoWater;
                mu = std::max(mu * 55.0, 1e-4);
                wind[0] = fg.sampleVelX(e.pos[0], e.pos[2]);
                wind[1] = 0.0;
                wind[2] = fg.sampleVelZ(e.pos[0], e.pos[2]);
                break;
            }
        }
    }
    if(config.enableDrag) {
        double vrel[3] = { wind[0] - e.vel[0], wind[1] - e.vel[1], wind[2] - e.vel[2] };
        double sp = v3len(vrel);
        if(sp > 1e-12) {
            double rr = std::max(e.radiusM, 1e-9);
            double Re = rho * sp * (2.0 * rr) / mu;
            double fmag;
            if(Re < 1.0) fmag = 6.0 * Constants::pi * mu * rr * sp;
            else fmag = 0.5 * rho * config.dragCd * Constants::pi * rr * rr * sp * sp;
            for(int c=0;c<3;c++) acc.fluidDrag[c] += vrel[c] / sp * fmag;
        }
    }
    if(config.enableBuoyancy) {
        double gext[3];
        if(config.enableExternalGravity) {
            gext[0]=gext[1]=gext[2]=0.0;
            for(const auto& s : gravSources_) {
                double d[3] = { s.pos[0]-e.pos[0], s.pos[1]-e.pos[1], s.pos[2]-e.pos[2] };
                double r2 = std::max(d[0]*d[0]+d[1]*d[1]+d[2]*d[2], 1e-18);
                double r = std::sqrt(r2);
                double a = Constants::G * s.massKg / r2;
                gext[0]+=d[0]/r*a; gext[1]+=d[1]/r*a; gext[2]+=d[2]/r*a;
            }
            double vol = 4.0 / 3.0 * Constants::pi * std::pow(std::max(e.radiusM, 1e-9), 3.0);
            for(int c=0;c<3;c++) acc.buoyancy[c] += -rho * vol * gext[c];
        }
    }
    if(config.enableBrownian && dt > 0.0 && e.tempK > 0.0) {
        // Fluctuation-dissipation: stochastic force variance 2*gamma*kB*T/dt (sphere Stokes drag gamma)
        double rr = std::max(e.radiusM, 1e-9);
        double gamma = 6.0 * Constants::pi * mu * rr;
        double sigma = std::sqrt(2.0 * gamma * Constants::kB * e.tempK / dt);
        if(std::isfinite(sigma))
            for(int c=0;c<3;c++) acc.thermal[c] += sigma * randGauss();
    }
}

void PhysicsEngine::computeForces(double dt) {
    ForceConfig fc;
    fc.gravity = config.enableMutualGravity;
    fc.electrostatics = config.enableElectrostatics;
    fc.dispersion = config.enableShortRange;
    fc.capillary = config.enableShortRange;
    fc.contact = config.enableShortRange;
    fc.thermal = config.enableThermal;
    fc.contactGapM = config.contactGapM;
    fc.debyeLengthM = config.debyeLengthM;
    accumulateSystem(bodies_, materials, fc, accum_);
    for(size_t i = 0; i < bodies_.size(); i++) {
        Entity& e = bodies_[i];
        double gext[3];
        accumulateExternalGravity(accum_[i], e, gext);
        applyMediumForces(accum_[i], e, dt);
        accum_[i].integrateAccum();
    }
}

void PhysicsEngine::integrate(double dt) {
    for(size_t i = 0; i < bodies_.size(); i++) {
        Entity& e = bodies_[i];
        if(e.fixed || e.massKg <= 0.0) continue;
        double invM = 1.0 / e.massKg;
        for(int c = 0; c < 3; c++) {
            double a = accum_[i].linear[c] * invM;
            e.vel[c] += a * dt;
            e.pos[c] += e.vel[c] * dt;
        }
        if(config.enableRotation) {
            double I = e.inertiaKgM2 > 0.0 ? e.inertiaKgM2 : 0.4 * e.massKg * e.radiusM * e.radiusM;
            if(I > 1e-30) {
                for(int c = 0; c < 3; c++) {
                    e.angularVel[c] += (accum_[i].torque[c] / I) * dt;
                    e.angularVel[c] /= (1.0 + std::max(config.angularDamping, 0.0) * dt);
                }
                // quaternion update: dq/dt = 0.5 * (0, omega) * q
                double w = e.orientation[0], x = e.orientation[1], y = e.orientation[2], z = e.orientation[3];
                double ox = e.angularVel[0], oy = e.angularVel[1], oz = e.angularVel[2];
                double dw = -0.5 * (ox*x + oy*y + oz*z);
                double dx =  0.5 * (ox*w + oy*z - oz*y);
                double dy =  0.5 * (oy*w + oz*x - ox*z);
                double dz =  0.5 * (oz*w + ox*y - oy*x);
                w += dw*dt; x += dx*dt; y += dy*dt; z += dz*dt;
                double n = std::sqrt(w*w + x*x + y*y + z*z);
                if(n > 1e-20) { e.orientation[0]=w/n; e.orientation[1]=x/n; e.orientation[2]=y/n; e.orientation[3]=z/n; }
            }
        }
    }
}

void PhysicsEngine::stepOnce(double dt) {
    if(tick_ == 0) rngState_ = config.rngSeed;
    auto t0 = std::chrono::high_resolution_clock::now();
    if(dt > 0.0) {
        for(auto& fg : fluids_) {
            if(fg.nx > 0 && fg.ny > 0) fg.step(dt, config.windVelocity, (double)tick_ * dt);
        }
        if(config.enableThermo) {
            const FluidGrid2D* fptr = fluids_.empty() ? nullptr : &fluids_[0];
            for(auto& tg : thermos_) {
                if(tg.nx > 0 && tg.ny > 0)
                    tg.step(dt, &chemistry, config.sunIrradianceWm2, config.ambientTempK, fptr, true, true);
            }
        }
        if(config.enableAtmosphere) {
            for(auto& ag : atmospheres_) {
                if(ag.nx > 0 && ag.nz > 0) ag.step(dt, config.windVelocity, true);
            }
        }
        for(auto& eg : emGrids_) {
            // Maxwell substeps: take ceil(dt / eg.dt) bounded steps to respect EM CFL
            if(eg.nx > 0 && eg.ny > 0 && eg.dt > 0.0) {
                int n = std::clamp((int)std::ceil(dt / eg.dt), 1, 64);
                for(int s = 0; s < n; s++) eg.step();
            }
        }
        if(config.enableBiology) {
            const FluidGrid2D* fptr = fluids_.empty() ? nullptr : &fluids_[0];
            for(auto& ec : ecosystems_) {
                if(ec.nx > 0 && ec.nz > 0) ec.step(dt, fptr);
            }
        }
        computeForces(dt);
        integrate(dt);
        simTime_ += dt;
        ++tick_;
        stats_.tick = tick_;
        stats_.simTime = simTime_;
    }
    auto t1 = std::chrono::high_resolution_clock::now();
    stats_.lastStepMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
}

void PhysicsEngine::step(double frameDt) {
    if(!(config.fixedDt > 0.0)) return;
    double dt = std::clamp(frameDt, 0.0, config.maxFrameDt);
    accumulator += dt;
    int n = 0;
    auto t0 = std::chrono::high_resolution_clock::now();
    while(accumulator >= config.fixedDt && n < std::max(1, config.maxSubsteps)) {
        stepOnce(config.fixedDt);
        accumulator -= config.fixedDt;
        ++n;
    }
    if(accumulator >= config.fixedDt) {
        uint64_t dropped = (uint64_t)std::floor(accumulator / config.fixedDt);
        accumulator -= (double)dropped * config.fixedDt;
        stats_.droppedSubsteps += dropped;
    }
    auto t1 = std::chrono::high_resolution_clock::now();
    stats_.lastSubsteps = n;
    stats_.lastStepMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
    stats_.tick = tick_;
    stats_.simTime = simTime_;
}

std::vector<BodySnapshot> PhysicsEngine::snapshot() const {
    std::vector<BodySnapshot> out;
    out.reserve(bodies_.size());
    for(size_t i = 0; i < bodies_.size(); i++) {
        const Entity& e = bodies_[i];
        BodySnapshot s;
        s.id = e.id; s.materialId = e.materialId; s.kind = e.kind;
        for(int c=0;c<3;c++){ s.pos[c]=e.pos[c]; s.vel[c]=e.vel[c]; s.totalForce[c]=(i<accum_.size()?accum_[i].linear[c]:0.0); }
        s.radiusM=e.radiusM; s.massKg=e.massKg; s.chargeC=e.chargeC; s.tempK=e.tempK; s.fixed=e.fixed;
        for(int c=0;c<4;c++) s.orientation[c]=e.orientation[c];
        for(int c=0;c<3;c++) s.angularVel[c]=e.angularVel[c];
        if(i < accum_.size()) {
            s.dominantForce = accum_[i].dominant(&s.dominantForceMagnitude);
            for(int c=0;c<3;c++) s.torque[c]=accum_[i].torque[c];
        }
        out.push_back(s);
    }
    return out;
}

} // namespace tl::phys
