#pragma once
// Engine-owned deformable solid + granular bed mechanics (SI; independent of renderer/geo/audio).
#include "physics/universal.h"
#include <vector>

namespace tl::phys {

// ---------------- Material mechanical properties derived from composition ----------------
double youngsModulusPa(const SubstanceSpec& s);    // effective E [Pa]
double tensileStrengthPa(const SubstanceSpec& s);  // ultimate tensile stress [Pa]
double fractureStrain(const SubstanceSpec& s);     // tensileStrength / E (clamped physically)

// ---------------- Soft bodies: nodes + breakable Hookean bonds ----------------
struct SoftNode {
    double pos[3] {0,0,0};
    double vel[3] {0,0,0};
    double force[3] {0,0,0};
    double massKg = 1.0;
    bool fixed = false;
};

struct SoftBond {
    int a = 0, b = 0;
    double restLengthM = 1.0;
    double stiffnessNpm = 0.0; // k = E*A/L0
    double dampingNs = 0.0;    // axial dashpot c
    double breakStrain = 0.05; // tensile/compressive break threshold
    double breakDampingNs = 0.0;
    bool broken = false;
};

struct FractureEvent {
    uint64_t bodyId = 0;
    int materialId = 0;
    int fragments = 0;
    double releasedEnergyJ = 0.0;
};

class SoftBody {
public:
    std::string name;
    std::vector<SoftNode> nodes;
    std::vector<SoftBond> bonds;
    int fractureEventCount = 0;
    double lastReleasedEnergyJ = 0.0;

    // Create a 1D rod/beam along +X with n nodes; radius cross-section derived from area.
    static SoftBody createRod(const SubstanceSpec& mat, double lengthM, double radiusM, int segments,
                              double nodeMassKg = 0.01, double dampingRatio = 0.05);
    // Create a rectangular grid membrane/plate (nx by ny nodes) with structural bonds.
    static SoftBody createPlate(const SubstanceSpec& mat, double widthM, double heightM, double thicknessM,
                                int nx, int ny, double nodeMassKg = 0.01, double dampingRatio = 0.05);
    void computeForces(const double gravityAccel[3] = nullptr);
    void step(double dt, const double gravityAccel[3] = nullptr);
    double totalMassKg() const;
    double kineticEnergyJ() const;
    double totalMomentum(double out[3]) const;
    int intactBondCount() const;
};

// ---------------- Granular bed: excavation + avalanching ----------------
struct ExcavationResult {
    double removedVolumeM3 = 0.0;
    double removedMassKg = 0.0;
    int cellsAffected = 0;
    bool toolFailed = false;
};

struct GranularBed2D {
    int nx = 0, nz = 0;
    double x0 = 0.0, z0 = 0.0, cell = 1.0;
    SubstanceSpec material;         // bulk material (porosity defines bulk density)
    double angleOfReposeRad = 0.58; // ~33 deg dry sand
    double cohesionPa = 0.0;        // effective cohesion (from material cohesive strength * factor)
    std::vector<double> heightM;    // bed thickness per cell above base
    double baseElevationM = 0.0;

    void init(int nx_, int nz_, double x0_, double z0_, double cell_, const SubstanceSpec& mat,
              double initialHeightM, double angleOfReposeRad = 0.58);
    double bulkDensityKgM3() const;
    double totalMassKg() const;
    double sampleHeight(double x, double z) const;
    double surfaceElevationM(double x, double z) const;
    // Excavate a circular region if tool stress exceeds material cohesion; removes material
    // cleanly (mass return for spawning loose grains elsewhere).
    ExcavationResult excavate(double cx, double cz, double radiusM, double forceN, double toolAreaM2,
                              double removedFraction = 0.8);
    // Conservative sandpile relaxation until slopes <= tan(repose angle) or maxIter reached.
    double relaxAvalanches(int maxIterations = 10000);
};

} // namespace tl::phys
