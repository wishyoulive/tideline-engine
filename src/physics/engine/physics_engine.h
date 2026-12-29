#pragma once
// New physics-engine core (engine-owned simulation state; NO renderer/geo/audio/platform includes).
// Consumers submit intents/read immutable snapshots. See docs/PHYSICS_ENGINE_OVERHAUL.md.
#include "physics/universal.h"
#include "physics/advanced.h"
#include "physics/engine/fluid_grid.h"
#include "physics/engine/thermo_chem.h"
#include "physics/engine/mechanics.h"
#include "physics/engine/atmosphere.h"
#include "physics/engine/electromagnetism.h"
#include "physics/engine/biology.h"
#include <cstdint>
#include <string>
#include <vector>

namespace tl::phys {

struct GravSource {
    double pos[3] {0, 0, 0};
    double massKg = 0.0;
    std::string name;
};

struct PhysicsConfig {
    double fixedDt = 1.0 / 120.0;
    int maxSubsteps = 8;
    double maxFrameDt = 0.25;
    double contactGapM = 4.0e-10;
    double debyeLengthM = 1.0e9;
    // ambient medium for drag/buoyancy (physics-owned; water/air regions can be supplied by fields later)
    double fluidDensityKgM3 = 1.225;
    double fluidViscosityPas = 1.81e-5;
    double windVelocity[3] {0, 0, 0};
    bool enableDrag = true;
    bool enableBuoyancy = true;
    bool enableMutualGravity = true;
    bool enableExternalGravity = true;
    bool enableShortRange = true;
    bool enableElectrostatics = true;
    bool enableThermal = true;
    double dragCd = 0.47;
    double fluidLevelY = -1.0e30;
    bool enableBrownian = true;   // fluctuation-dissipation thermal kicks
    bool enableRotation = true;
    double angularDamping = 0.02; // 1/s ambient rotational drag
    uint64_t rngSeed = 0x9E3779B97F4A7C15ULL;
    double sunIrradianceWm2 = 0.0;
    double ambientTempK = 288.15;
    bool enableThermo = true;
    bool enableAtmosphere = true;
    bool enableBiology = true;
};

struct BodySnapshot {
    uint64_t id = 0;
    int materialId = 0;
    EntityKind kind = EntityKind::Sphere;
    double pos[3] {0, 0, 0};
    double vel[3] {0, 0, 0};
    double radiusM = 0.0;
    double massKg = 0.0;
    double chargeC = 0.0;
    double tempK = 0.0;
    double totalForce[3] {0, 0, 0};
    double dominantForceMagnitude = 0.0;
    ForceType dominantForce = ForceType::Gravity;
    double orientation[4] {1.0, 0.0, 0.0, 0.0};
    double angularVel[3] {0.0, 0.0, 0.0};
    double torque[3] {0.0, 0.0, 0.0};
    bool fixed = false;
};

struct ScalarField2D {
    std::string name;
    int nx = 0, ny = 0;
    double x0 = 0.0, y0 = 0.0, cell = 1.0;
    std::vector<double> values;
    double sample(double x, double y) const;
};

struct StepStats {
    uint64_t tick = 0;
    double simTime = 0.0;
    double lastSubsteps = 0;
    double lastStepMs = 0.0;
    uint64_t droppedSubsteps = 0;
};

class PhysicsEngine {
public:
    PhysicsConfig config;
    MaterialRegistry materials;
    ChemistryRegistry chemistry;

    PhysicsEngine() = default;
    explicit PhysicsEngine(const PhysicsConfig& cfg) : config(cfg) {}

    // ---- material / entity creation ----
    int addMaterial(const std::string& name, const std::vector<Component>& comp,
                    double solidDensity, double porosity, double surfaceTension = 0.072);
    void addGravitySource(const std::string& name, double x, double y, double z, double massKg);
    void addDefaultSolarSystemSources(); // Sun at +x AU, Earth below origin (surface), Moon etc optional

    // Spawn by material ID: mass/volume/charge derive from material; no per-object physics needed.
    uint64_t spawnSphere(int materialId, double x, double y, double z, double radiusM,
                         EntityKind kind = EntityKind::Sphere);
    uint64_t spawnCustom(const Entity& e);
    bool removeBody(uint64_t id);
    bool setBodyPosition(uint64_t id, double x, double y, double z);
    bool applyImpulse(uint64_t id, double jx, double jy, double jz);
    bool applyImpulseAtPoint(uint64_t id, double jx, double jy, double jz, double px, double py, double pz);
    // Break a body into fragments conserving mass, volume and total momentum (material-derived).
    int fractureBody(uint64_t id, int fragments, double burstSpeedMps = 0.5);
    const std::vector<FractureEvent>& fractureEvents() const { return fractureEvents_; }
    bool setBodyFixed(uint64_t id, bool fixed);
    bool setLiquidBridge(uint64_t id, double fraction);
    Entity* findBody(uint64_t id);
    const Entity* findBody(uint64_t id) const;

    // ---- fluid grids (conserved shallow-water fields owned by physics) ----
    int addFluidGrid(int nx, int nz, double x0, double z0, double cell, double gravity = 9.81);
    FluidGrid2D* fluidGrid(int index = 0);
    const FluidGrid2D* fluidGrid(int index = 0) const;
    int fluidGridCount() const { return (int)fluids_.size(); }
    // ---- thermodynamics / chemistry fields owned by physics ----
    int addThermoGrid(int nx, int nz, double x0, double z0, double cell, const ThermoMaterial& mat,
                      double initialTempK = 288.15);
    ThermoChemGrid2D* thermoGrid(int index = 0);
    const ThermoChemGrid2D* thermoGrid(int index = 0) const;
    int thermoGridCount() const { return (int)thermos_.size(); }
    // ---- atmospheric / cloud microphysics layers owned by physics ----
    int addAtmosphereGrid(int nx, int nz, double x0, double z0, double cell, double tempK, double pressurePa, double initialQv);
    AtmosphereGrid2D* atmosphereGrid(int index = 0);
    const AtmosphereGrid2D* atmosphereGrid(int index = 0) const;
    int atmosphereGridCount() const { return (int)atmospheres_.size(); }
    // ---- Maxwell FDTD electromagnetic grids owned by physics ----
    int addEMGrid(int nx, int ny, double dx, double courant = 0.5);
    FDTDGrid2D* emGrid(int index = 0);
    const FDTDGrid2D* emGrid(int index = 0) const;
    int emGridCount() const { return (int)emGrids_.size(); }
    // ---- ecosystems (cellular metabolism/genetics/evolution) owned by physics ----
    int addEcosystem(int nx, int nz, double x0, double z0, double cellSize, const EcosystemParams& params,
                     double initialNutrient = 0.0, double initialOxygen = 0.0);
    Ecosystem2D* ecosystem(int index = 0);
    const Ecosystem2D* ecosystem(int index = 0) const;
    int ecosystemCount() const { return (int)ecosystems_.size(); }

    // ---- scalar fields (physics-owned state; renderer samples snapshots) ----
    int addField(const std::string& name, int nx, int ny, double x0, double y0, double cell,
                 double initialValue = 0.0);
    ScalarField2D* field(const std::string& name);
    const ScalarField2D* field(const std::string& name) const;
    double sampleField(const std::string& name, double x, double y) const;
    void stepFieldDiffusion(ScalarField2D& f, double dt, double diffusivity);

    // ---- stepping ----
    void step(double frameDt);        // real-time accumulator -> fixed substeps (clamped)
    void stepOnce(double dt);         // deterministic single explicit substep (tests/tools)
    void resetClock() { simTime_ = 0.0; tick_ = 0; accumulator = 0.0; stats_ = {}; }

    // ---- read-only consumers ----
    std::vector<BodySnapshot> snapshot() const;
    const std::vector<Entity>& bodies() const { return bodies_; }
    const std::vector<ForceAccum>& accumulators() const { return accum_; }
    double interpolationAlpha() const { return config.fixedDt > 0 ? accumulator / config.fixedDt : 0.0; }
    const StepStats& stats() const { return stats_; }
    double simTime() const { return simTime_; }
    uint64_t tick() const { return tick_; }

private:
    std::vector<Entity> bodies_;
    std::vector<ForceAccum> accum_;
    std::vector<GravSource> gravSources_;
    std::vector<ScalarField2D> fields_;
    std::vector<FluidGrid2D> fluids_;
    std::vector<ThermoChemGrid2D> thermos_;
    std::vector<FractureEvent> fractureEvents_;
    std::vector<AtmosphereGrid2D> atmospheres_;
    std::vector<FDTDGrid2D> emGrids_;
    std::vector<Ecosystem2D> ecosystems_;
    double simTime_ = 0.0;
    double accumulator = 0.0;
    uint64_t tick_ = 0;
    uint64_t nextId = 1;
    uint64_t rngState_ = 0x9E3779B97F4A7C15ULL;
    StepStats stats_;

    void computeForces(double dt);
    void integrate(double dt);
    void accumulateExternalGravity(ForceAccum& acc, const Entity& e, double f[3]) const;
    void applyMediumForces(ForceAccum& acc, const Entity& e, double dt, const double gravityForce[3]);
    double randUniform();
    double randGauss();
};

} // namespace tl::phys
