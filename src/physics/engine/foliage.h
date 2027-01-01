#pragma once
// Engine-owned procedural foliage generator and plant physiology.
// STL-only physics module: no renderer/audio/world/platform dependencies.
//
// Plants are built from explicit cells (meristem, xylem, phloem, bark, palisade, spongy,
// epidermis, root, root-hair) grouped into tissues. Cell division at meristems drives
// architectural growth (internodes, branches, leaves, roots); tissue aggregates produce
// mechanical stiffness, turgor, chlorophyll/optics and carbon/water budgets. Live weather
// (wind, rain, temperature, humidity, cloud, sun, salt, soil moisture) acts through the
// same cell/tissue state. Consumers read immutable snapshots (node transforms + plant state).
#include "physics/engine/scene_motion.h"
#include "physics/engine/ecology.h"
#include "core/detail.h"
#include <array>
#include <cstdint>
#include <vector>

namespace tl::phys {
class RangeWorkers;
namespace fol {

enum class Species : uint8_t { DuneGrass = 0, BeachShrub = 1, CoconutPalm = 2, CoastalPine = 3,
                               RiverSedge = 4 };
constexpr bool herbaceous(Species s){ return s==Species::DuneGrass || s==Species::RiverSedge; }
enum class CellType : uint8_t {
    Meristem = 0, Xylem = 1, Phloem = 2, Bark = 3,
    Palisade = 4, Spongy = 5, Epidermis = 6, Root = 7, RootHair = 8,
    Petal = 9, Fruit = 10
};
enum class NodeKind : uint8_t { Stem = 0, Branch = 1, Root = 2, Leaf = 3 };
enum class LeafShape : uint8_t { GrassBlade = 0, BroadLeaf = 1, PalmFrond = 2, PineCluster = 3,
    FlowerCluster = 4, SeedHead = 5, CoconutCluster = 6, PineCone = 7, SedgeSpike = 8 };

struct FoliageWeather : SceneQuery {
    double windSpeed = 4.5;        // m/s at 10 m
    double windDirRad = 0.0;       // direction wind blows toward (rad)
    double airTempC = 20.0;
    double humidity = 0.60;        // relative humidity 0..1
    double rainRate = 0.0;         // surface rain rate kg/m^2/s (0 .. ~0.02)
    double cloudCover = 0.16;      // 0..1
    double sunElevationRad = 0.25; // radians above horizon
    double sunAzimuthRad = 0.0;    // sun azimuth (rad)
    double sunIntensity = 1.0;     // relative solar irradiance
    double soilMoisture = 0.62;    // 0..1 root-zone water availability
    double saltSpray = 0.10;       // 0..1 airborne salt deposition rate
    double time = 0.0;
    double playerX = 0.0, playerZ = 0.0, playerRadius = 0.0, playerPush = 0.0;
};

// A detached harvestable organ (flower, seed head, coconut cluster, cone) simulated as a
// rigid ballistic body with wind drag, angular motion, gravity, ground/water contact.
struct DetachedPart : RoundBody {
    uint32_t plant = 0, node = 0, leaf = 0;
    uint8_t shape = 0;
    // Retain enough geometry for an organ to outlive its source sector.
    bool transported = false;
    double length = 0.2, width = 0.08;
    double centerLocal[3] = {0,0,0};
    // The storage tissue belongs to this object even after dropping it. Salt is
    // included in the wet mass. Consumed dry matter excludes structural fibre.
    double waterKg = 0, dryFoodKg = 0, saltKg = 0;
    double originalMassKg = 0, spoilage = 0;
    uint32_t surfaceSeed = 0; // original plant and leaf, independent of region slots
    double film = 0;         // coverage of the cuticle by external water
    double servingKg() const { return waterKg + dryFoodKg; }
};

// Optional per-plant local environment sampled from the live coastal solver (tile readback):
// root-zone wetness, bed elevation change (sand burial/erosion), local salt multiplier.
struct FoliageLocalEnv {
    double soilMoisture = -1.0; // <0 = use global weather soil moisture
    double burialDelta = 0.0;   // m (positive = sand deposition burying base)
    double saltMul = 1.0;       // local salt/spray multiplier
    double wetness = -1.0;
    // Hard allocation for this call. A negative value supplies water from
    // the weather model. A deferred plant reserves nothing for future calls.
    double availableWaterKg = -1.0;
    // Wetland forcing, separate from airborne spray. These do not grant
    // additional water beyond the shared root allocation.
    double floodM = 0, salinityGkg = 0;
};

// Integrated amounts from the last stepPlant / stepPlants call. A deferred
// plant reports zero until its accumulated forcing is actually integrated.
struct PlantExchange {
    double uptakeKg = 0, transpiredKg = 0, shedWaterKg = 0;
    double fixedCarbonKg = 0, respiredCarbonKg = 0, growthCarbonKg = 0, shedCarbonKg = 0;
    double latentJ = 0;
};

struct PlantPlacement {
    Species species = Species::DuneGrass;
    double x = 0.0, y = 0.0, z = 0.0;
    double yaw = 0.0;
    uint32_t seed = 1;
    double ageDays = -1.0;         // <0 = mature default
};

struct PlantCell {
    CellType type = CellType::Meristem;
    uint32_t node = 0;
    uint32_t leaf = 0xFFFFFFFFu;
    double volume = 1e-12;         // m^3
    double targetVolume = 1e-12;
    double wall = 0.4;             // relative secondary wall / stiffness 0..1
    double turgorPa = 0.0;
    double water = 0.8;            // relative water content 0..1
    double carbon = 0.0;           // soluble reserve in cell [kg C]
    double waterCapKg = 0;         // water at full hydration
    double sugarShare = 0;         // compartment share within this organ
    double chlorophyll = 0.0;      // 0..1 (photosynthetic cells)
    double health = 1.0;
    double age = 0.0;              // s
    uint32_t divisions = 0;
    uint8_t alive = 1;
};

struct SkeletonNode {
    int parent = -1;
    NodeKind kind = NodeKind::Stem;
    uint32_t leafIndex = 0xFFFFFFFFu; // valid for kind==Leaf
    double length = 0.2;           // segment length along local +Y
    double radiusBase = 0.02, radiusTip = 0.015;
    double attach[3] = {0.0, 0.0, 0.0}; // rest position in parent-local frame (root: plant anchor)
    double restQuat[4] = {0.0, 0.0, 0.0, 1.0}; // local rest orientation (x,y,z,w)
    // live biomechanics
    double bendX = 0.0, bendZ = 0.0;
    double bendVX = 0.0, bendVZ = 0.0;
    double stiffness = 1.0, damping = 0.15;
    double massKg = 0.1, dragArea = 0.05;
    double effectiveDrag = 0.05;   // subtree leaf+wood drag area
    double stress = 0.0, maxStress = 1.0;
    double woodFrac = 0.4, turgor = 1.0, health = 1.0;
    double leafArea = 0.0;
    bool broken = false;
    // A cut hydraulic link may retain living tissue. A fully separated
    // segment leaves an empty slot so saved organ and mesh IDs stay valid.
    bool separated() const { return broken && massKg==0; }
    uint32_t firstCell = 0, cellCount = 0;
    // cached world transform (recomputed each step / snapshot)
    double worldPos[3] = {0.0, 0.0, 0.0};
    double worldQuat[4] = {0.0, 0.0, 0.0, 1.0};
};

struct Leaf {
    int node = -1;
    LeafShape shape = LeafShape::BroadLeaf;
    double length = 0.2, width = 0.08, thickness = 0.001;
    double restPitch = 0.5;        // phototropic rest pitch (updated slowly)
    double restYaw = 0.0;
    double area = 0.01;            // one-sided area m^2
    double droop = 0.0;            // dynamic pitch droop 0..1
    double turgor = 0.8, chlorophyll = 0.75, senescence = 0.05, saltBurn = 0.0;
    double wetness = 0.0, health = 1.0;
    double light = 0.0;            // intercepted PAR proxy this step
    double carbon = 0.0;           // soluble reserve [kg C]
    double temperatureC = 20.0;
    double stomata = 0.0;          // fraction of maximum exchange conductance
    double saltLoad = 0.0;
    double flutterPhase = 0.0;
    double damage = 0.0;
    bool alive = true;
    bool abscised = false;
    uint32_t firstCell = 0, cellCount = 0;
};

// One storage compartment per skeleton node. Its cells share a pressure
// and contribute their own volume, wall material and reserve fractions.
struct Tissue {
    double waterKg = 0, waterCapKg = 0;
    double sugarKg = 0, biomassKg = 0;
    double xylem = 0, phloem = 0; // conductance to parent, kg/s per unit fraction
    double rootArea = 0;           // absorbing root and hair area in m^2
    double head = 1;               // hydrostatic fraction at this elevation
};

// Neighbour light is sampled on the slow stand clock. The gradient is
// in inverse metres and lets opposite sides of one crown compete for
// different amounts of light. History stays with a reused habitat slot.
struct StandState {
    float transmission=1, gradientX=0, gradientZ=0;
    double suppression=0, deadYears=0;
    double litterCarbonKg=0, litterWaterKg=0;
    uint32_t replacements=0, originSeed=0;
    Species originSpecies=Species::DuneGrass;
    double originX=0, originZ=0;
    bool operator==(const StandState&) const = default;
};

struct Plant {
    Species species = Species::DuneGrass;
    uint32_t seed = 1;
    double x = 0.0, y = 0.0, z = 0.0;
    double yaw = 0.0;
    double ageS = 0.0;
    std::vector<SkeletonNode> nodes;
    std::vector<Leaf> leaves;
    std::vector<PlantCell> cells;
    std::vector<Tissue> tissues;
    PlantExchange exchange;

    // aggregate physiology / budgets
    double waterKg = 0.0, waterCapKg = 0.0;
    // carbonKg is a compatibility mirror of the soluble reserve sugarKg.
    // Both are in kg C. Structural carbon is 45% of dry biomass.
    double carbonKg = 0.0, sugarKg = 0.0, biomassKg = 0.0;
    double turgor = 1.0, waterStress = 0.0;
    double saltBurn = 0.0, saltLoad = 0.0;
    double temperatureStress = 0.0;
    double windStress = 0.0;
    double leafArea = 0.0, rootArea = 0.0, height = 0.0;
    double crownArea = 0.0;
    double carbonFixedKg = 0.0, respiredKg = 0.0, transpiredKg = 0.0, waterUptakeKg = 0.0;
    double biomassGrowthKg = 0.0;
    double growthBudget = 0.0;
    uint32_t meristemDivisions = 0;
    uint32_t growthEvents = 0;
    uint32_t deadLeaves = 0;
    double burialDepth = 0.0;
    double soilMoistureLocal = 0.62;
    double health = 1.0;
    bool dead = false;
    bool construction = false;
    bool looseOrgan = false;
    bool animal = false;
    bool isShorebird() const { return animal && nodes.size()==Shorebird::joints; }
    double fallAngle = 0, fallYaw = 0;
    float ember = 0;
    StandState stand;
};

// One connected part of the original skeleton, in source order. The stored
// positions and rotations are local to the branch centre of mass.
struct BranchPiece {
    uint32_t node = 0;
    double massKg = 0;
    rd::Vec3 offset;
    rd::Quat rotation;
};
struct ShedBranch : RoundBody {
    uint32_t plant = 0, root = 0;
    double waterKg = 0, biomassKg = 0, sugarKg = 0, carbonKg = 0;
    double extent = 0; // conservative culling radius, separate from displacement volume
    rd::Vec3 origin{}; // centre of mass at release
    rd::Vec3 impulse{}, angularImpulse{}; // release momentum about the centre of mass
    rd::Mat3 inertia;
    std::vector<BranchPiece> pieces;
    std::vector<SupportSphere> supports;
    // Rebuild mass properties and contact samples from the frozen source
    // skeleton without changing a saved dynamic pose.
    bool rebuildGeometry(const Plant& source);
};

// Device snapshot structs (must match shaders/foliage.slang)
struct FoliageGpuNode {
    float pos[3]; float scale; // magnitude is size, negative marks rigid motion
    float quat[4];
    uint32_t optics[2]; // UNORM8x4, leaf chemistry and water, then condition and mechanics
    float sizeM[2];     // blade length/width, or (root + 1, 0) on separated wood
};
static_assert(sizeof(FoliageGpuNode)==48);
struct FoliageGpuPlant {
    float a[4]; // chlorophyll, senescence, wetness, saltBurn
    float b[4]; // health, woodWet, backlight, tint
};

struct FoliageSnapshot {
    std::vector<FoliageGpuNode> nodes;
    std::vector<FoliageGpuPlant> plants;
    std::vector<uint32_t> plantNodeBase; // first snapshot node per plant
    std::vector<uint32_t> nodePlant; // plant index per node (for mesh association, optional)
    uint64_t structureVersion = 0;
    uint64_t revision = 0; // changes on every full refresh, even if topology is unchanged
};

// Deterministic seeded construction. geometryVersion increments when node/leaf topology changes.
bool initPlant(Plant& p, const PlantPlacement& place, const FoliageWeather& env);
void stepPlant(Plant& p, double dt, const FoliageWeather& env, double growthScale = 1.0,
               const FoliageLocalEnv* local = nullptr);
void computeTransforms(Plant& p);
void updateLeafColors(Plant& p, const FoliageWeather& env);

struct FoliageSystem {
    std::vector<Plant> plants;
    uint64_t structureVersion = 1;
    FoliageSnapshot snapshot;
    // Averages only slow forcing. Gusts, damage and physical contact wake
    // the whole affected plant before processing that tick.
    struct PlantWork {
        detail::Clock clock;
        FoliageWeather mean;
        double growth=1;
        FoliageLocalEnv ground;
        uint32_t seed=0; // prevents deferred intervals following an index after insertion
    };
    std::vector<PlantWork> work;
    uint64_t plantTick=0;
    unsigned advancedPlants=0, deferredPlants=0;

    void clear();
    void initialize(const std::vector<PlantPlacement>& placements, const FoliageWeather& env);
    std::vector<DetachedPart> detached; // harvested organs in free rigid motion
    std::vector<ShedBranch> branches;
    // World-space impulse at a point on the selected organ. Returns true
    // when the load ruptures a supporting shoot. Lighter strikes flex it.
    bool strikeBranch(uint32_t plant, uint32_t node, rd::Vec3 worldPoint,
                      rd::Vec3 impulseNs, double durationS);
    void step(double dt, const FoliageWeather& env, double growthScale = 1.0,
              const std::vector<FoliageLocalEnv>* locals = nullptr);
    SceneMotion motion;
    std::vector<Crab> crabs;
    std::vector<Shorebird> shorebirds;
    void seedWildlife(uint32_t seed, const SceneQuery& scene);
    void seedShorebirds(uint32_t seed, const SceneQuery& scene);
    void stepShorebirds(double dt, const FoliageWeather& env);
    void restoreWildlife(const std::vector<Crab>& state);
    void stepWildlife(double dt, const FoliageWeather& env);
    void stepPlants(double dt, const FoliageWeather& env, double growthScale,
                    const std::vector<FoliageLocalEnv>* locals, const detail::View* view=nullptr,
                    RangeWorkers* workers=nullptr);
    void stepDetached(double dt, const FoliageWeather& env, std::span<RoundBody> debris={});
    // Detach the nearest reachable flower / seed head / coconut cluster / cone around (x,z).
    // Returns leaf shape value (4..8) on success, -1 if nothing is in reach.
    int harvestNearest(double x, double z, double vx, double vz);
    void updateSnapshot();
    void updateDetachedTransforms(std::vector<uint32_t>* moved=nullptr);
    uint32_t totalCells() const;
    uint32_t totalLeaves() const;
    uint32_t totalNodes() const;
};

double speciesDefaultHeight(Species s);

} // namespace fol
} // namespace tl::phys
