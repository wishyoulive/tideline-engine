#pragma once
// Engine-owned cellular biology / metabolism / genetics / evolution layer (SI; no renderer/audio).
#include "physics/universal.h"
#include "physics/engine/fluid_grid.h"
#include <array>
#include <cstdint>
#include <vector>

namespace tl::phys {

static const int GENOME_GENES = 10;
// Gene indices for CellGenome:
// 0 maxUptakeRate [1/s], 1 growthYield [kg biomass/kg nutrient], 2 motility [m/s],
// 3 divisionMassKg [kg], 4 lifespanS [s], 5 tempOptK [K], 6 tempTolK [K],
// 7 mutationRate [1/gene/division], 8 photosyntheticFraction [0..1], 9 uptakeHalfSat [kg/m^2]
struct CellGenome {
    std::array<double, GENOME_GENES> g{};
    static CellGenome defaultHeterotroph();
    static CellGenome defaultPhototroph();
};

struct Cell {
    uint64_t id = 0;
    double pos[2] {0.0, 0.0};      // world x,z
    double vel[2] {0.0, 0.0};
    double massKg = 1.0e-12;
    double energyJ = 0.0;
    double ageS = 0.0;
    int generation = 0;
    int lineage = 0;              // lineage tag for selection tests
    bool alive = true;
    CellGenome genome;
    double radiusM() const;       // sphere-equivalent radius from mass (cell density ~1000)
};

struct EcosystemParams {
    double tempK = 293.15;
    double nutrientDecayRate = 1.0e-4;   // 1/s
    double nutrientDiffusion = 1.0e-8;   // m^2/s
    double oxygenSupplyRate = 1.0e-5;    // kg/m^2/s
    double lightWm2 = 0.0;
    double q10 = 2.0;
    double maintenanceRateWPerKg = 2.0e-3; // W/kg basal metabolism
    bool enableMutation = true;
    bool enableDivision = true;
    bool enableDeathDecay = true;
    uint64_t rngSeed = 0x123456789ABCDEFULL;
};

class Ecosystem2D {
public:
    int nx = 0, nz = 0;
    double x0 = 0.0, z0 = 0.0, cellSize = 1.0;
    EcosystemParams params;
    std::vector<double> nutrientKgM2; // dissolved nutrient column density
    std::vector<double> oxygenKgM2;
    std::vector<double> toxinKgM2;
    std::vector<double> detritusKgM2; // dead organic mass waiting remineralisation
    std::vector<Cell> cells;
    double simTime = 0.0;

    void init(int nx_, int nz_, double x0_, double z0_, double cellSize_, const EcosystemParams& p,
              double initialNutrient = 0.0, double initialOxygen = 0.0);
    void addNutrientBox(double cx, double cz, double halfSizeM, double addKgM2);
    void addUniformNutrient(double kgM2);
    uint64_t addCell(double x, double z, const CellGenome& genome, double massKg, double energyJ = 0.0,
                     int lineage = 0, int generation = 0);
    double sampleField(const std::vector<double>& f, double x, double z) const;
    void addToField(std::vector<double>& f, double x, double z, double deltaKgM2);
    double totalNutrientKgM2() const;
    double totalBiomassKgM2() const;   // integrated cell mass / area
    double totalDetritusKgM2() const;
    double totalConservedMassKgM2() const;   // nutrient + oxygen carbon? nutrient + biomass + detritus
    int aliveCellCount() const;
    double meanGene(int gene, int lineageFilter = -1) const;
    // Advance cells + environment fields by dt; optional fluid advection/mixing.
    void step(double dt, const FluidGrid2D* fluid = nullptr);
private:
    uint64_t nextId = 1;
    uint64_t rngState = 0x123456789ABCDEFULL;

    double randU();
    double randGauss();
    CellGenome mutate(const CellGenome& parent);
    int sampleIndex(double x, double z, int& ix, int& iz) const;
    void diffuseField(std::vector<double>& f, double D, double dt);
    void advectField(std::vector<double>& f, const FluidGrid2D& fluid, double dt);
};

// Pure phenotype helpers derivable without simulation (used by tests/tools).
double cellVolumeM3(double massKg);
double cellRadiusM(double massKg);
double metabolicTempFactor(double tempK, double tempOptK, double tempTolK, double q10, double refTempK = 293.15);
double monodUptakeRate(double uptakeMax, double halfSat, double nutrientKgM2, double massKg);

} // namespace tl::phys
