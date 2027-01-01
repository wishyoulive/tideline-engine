#pragma once
// Engine-owned coastal shallow-water + morphodynamic + foam physics.
// STL-only physics module: no renderer/audio/world/platform dependencies.
//
// State lives in th::phys::FluidGrid2D owned by PhysicsEngine (h, qx, qy, bed, foam population)
// plus this module's conservative shore/sediment fields. Consumers read snapshots; they never
// write simulation state.
#include "physics/engine/foam_admission.h"
#include "physics/engine/physics_engine.h"
#include "physics/engine/water_impulse.h"
#include "physics/engine/river_inlet.h"
#include <cstddef>
#include <memory>
#include <vector>

namespace tl::phys {

struct CoastalMaterial {
    double manningMul = 1.0;
    double infiltrationMul = 1.0;
    double d50 = 2.5e-4;
    bool rock = false;
    bool erodible = true;
    bool gravel = false;
    bool obstacle = false; // raised boulder in the flow bed (MF_OBSTACLE)
};

struct CoastalWaveComponent {
    double amp = 0.0;
    double k0 = 0.0;
    double kx = 0.0, kz = 0.0;
    double omega = 0.0;
    double phase = 0.0;
    int flags = 0; // >=3.5 normal-only short wave
};

struct CoastalWaveForcing {
    bool enabled = false;
    int count = 0;
    CoastalWaveComponent comp[10];
    double chop = 0.0;
    double seaLevel = 0.0;
    double inflowMean = 0.0;
};

// Canonical surface film evolves as wetness * retention + gain each substep.
struct ShoreFilmStep { double retention, gain; };
ShoreFilmStep shoreFilmStep(double dt, double dryTau, double rainFlux);

struct CoastalParams {
    RiverInlet river;
    double friction = 0.025;
    double infiltration = 2.0e-4;
    double evaporation = 5.0e-4;
    double drainage = 2.0e-3;
    double foamGen = 0.25;
    double foamDecay = 0.65;
    double foamStrand = 0.5;
    double foamMinDepth = 0.02;
    double foamMax = 1.0;
    double sedimentErode = 0.02;
    double sedimentDeposit = 0.02;
    double minDepth = 1.0e-4;
    double maxSpeed = 20.0;
    double substeps = 3.0;
    double turbCs = 0.12;
    double turbDamp = 0.2;
    double shieldsCrit = 0.045;
    double settling = 0.01;
    double windDrag = 0.0012;
    double windSpeed = 4.5;
    double windAngle = 0.0;
    // shore / canonical Exner
    int canonical = 1;
    double capillary = 0.2;
    double exnerErode = 6.0e-5;
    double exnerDeposit = 120.0;
    double shoreShieldsCrit = 0.04;
    double rhoBulk = 1643.0;
    double mobileDepth = 0.06;
    double armourRate = 0.5;
    double compactRate = 0.02;
    double maxDz = 0.06;
    double dryTau = 45.0;
    double rainFlux = 0.0; // liquid precipitation [kg/m^2/s]
    // foam population controls (passed to FluidGrid2D)
    bool foamPopulation = true;
    double foamKThick0 = 1.4;
    double foamKRaft = 0.30;
    double foamRaftYield = 0.012;
    double foamSubFrac = 0.35;
    double foamCBrk = coastalBreakerRate;
    double foamCTke = 0.010;
    double foamAInjSub = 1.5e-4;
    double foamAInjSurf = 5.0e-4;
    double foamKEp = 2.0e-12;
    double foamAMin = 5.0e-6;
    double foamFTMax = 0.003;
    double foamFRMax = 0.00012;
    double foamGBMax = 0.0002;
    double foamNsMax = 1.0e12;
    double foamStrandScale = 0.02;
    double foamKStrandMul = 0.5;
    double foamCWind = 0.25;
    double foamCRock = 1.0; // multiplier of wake aeration from resolved drag loss
    double foamAdvMax = 32.0;
    double foamAgeMax = 600.0;
    double foamInitFt = 0.0;
    double foamInitFr = 0.0;
    double foamInitGb = 0.0;
    double foamInitAb = 1.5e-4;
    double foamInitAs = 5.0e-4;
    double foamInitAge = 0.0;
    // live player wading coupling (zero/disabled in headless deterministic tests)
    bool wadeActive = false;
    double playerX = 0.0, playerZ = 0.0;
    double playerVX = 0.0, playerVZ = 0.0;
    double playerRadius = 0.36;
    double footImpulse = 0.0;
    // World-space drag reaction, consumed once per frame. Units are metres and N s.
    using Reaction = WaterImpulse;
    std::vector<Reaction> reactions;
    // On a planetary chart, seawater can cross any submerged perimeter face.
    bool oceanEdges = false;
};

class RangeWorkers;

class CoastalSim {
public:
    PhysicsEngine engine;
    CoastalParams params;
    CoastalWaveForcing waves;

    int nx = 0, ny = 0;
    double x0 = 0.0, z0 = 0.0, cell = 0.5, gravity = 9.81, seaLevel = 0.0;
    FluidGrid2D* grid = nullptr;

    // Engine-owned physics fields (read-only snapshot for consumers).
    std::vector<double> baseElev;    // static terrain + rock obstacle top [m]
    std::vector<double> wetness;     // canonical wetness [0..1]
    std::vector<double> sediment;    // suspended sediment [kg/m^2]
    std::vector<double> stranded;    // stranded foam inventory [legacy units]
    std::vector<double> tke;         // depth-averaged TKE [m^2/s^2]
    std::vector<double> compaction;  // [0..1]
    std::vector<double> armour;      // [0..1]
    std::vector<double> foamDx, foamDz; // advected foam material-coordinate displacement [m]
    std::vector<CoastalMaterial> material;

    CoastalSim();
    ~CoastalSim();
    CoastalSim(const CoastalSim&) = delete;
    CoastalSim& operator=(const CoastalSim&) = delete;

    bool init(int nxIn, int nyIn, double x0In, double z0In, double cellIn, double gravityIn,
              const std::vector<double>& elev, const std::vector<CoastalMaterial>& mats,
              double seaLevelIn);
    void setInitialState(int mode, double seaLevelIn, double capillary);
    void superposeIncidentWaves(const CoastalWaveForcing& wf, double time);
    void step(double frameDt, double time);
    bool restoreClock(double seconds) {
        if(!grid || !(seconds>=0 && seconds<1e14)) return false;
        grid->simTime=simTime_=seconds;
        return true;
    }
    double volume() const;
    double maxDepth() const;
    double maxSpeed() const;
    int wetCells() const;
    double foamAirVolume() const;
    double initialVolume = 0.0;
    uint64_t stabilityClamps = 0;

private:
    std::unique_ptr<RangeWorkers> pool_;
    // per-substep work buffers
    std::vector<double> h2, qx2, qy2, sed2;
    std::vector<double> slopeEta, slopeU, slopeV;
    std::vector<double> fhx, fxmxx, fymxx, fhxR, fxmxxR, fymxxR; // x faces (nx+1)*ny
    std::vector<double> fhz, fmxzz, fmyzz, fhzR, fmxzzR, fmyzzR; // z faces nx*(ny+1)
    std::vector<double> strain_, nuT_, breakInt_, theta_, ux_, vz_;
    std::vector<double> wakeGas_; // gas column [m] accumulated across hydraulic substeps
    double simTime_ = 0.0;

    struct Cell {
        double h = 0.0, qx = 0.0, qy = 0.0, z = 0.0, eta = 0.0, u = 0.0, v = 0.0;
    };
    struct Slope { double de = 0.0, du = 0.0, dv = 0.0; };
    struct Face {
        double fh = 0.0, fn = 0.0, ft = 0.0, hLf = 0.0, hRf = 0.0, hLs = 0.0, hRs = 0.0, zf = 0.0;
    };

    Cell cellAt(int i, int j, double waveTime) const;
    Cell mirrorGhost(int i, int j, int di, int dj) const;
    Cell boundaryGhost(int i, int j, int inwardX, int inwardZ, double waveTime) const;
    Slope slopeAt(int i, int j, int stride) const;
    Face hllcFace(const Cell& L, const Slope& sL, const Cell& R, const Slope& sR) const;
    void substep(double dt, double time, int substepIndex, double dtSub);
    void updateFoamAndStranding(double dt);
    void initWork();
};

} // namespace tl::phys
