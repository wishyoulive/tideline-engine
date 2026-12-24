#pragma once
// Universal physics core (foundation; SI units, deterministic double reference kernels).
// Every entity references a material/composition ID; forces are derived from element/isotope
// data + shared laws. No per-scene or per-object gameplay force rules. See docs/UNIVERSAL_PHYSICS.md.
#include <cstdint>
#include <string>
#include <vector>

namespace tl::phys {

// ---- CODATA / SI exact or measured constants (double precision reference layer) ----
struct Constants {
    static constexpr double pi        = 3.14159265358979323846;
    static constexpr double c         = 299792458.0;              // m/s
    static constexpr double G         = 6.67430e-11;              // m^3 kg^-1 s^-2
    static constexpr double hbar      = 1.054571817e-34;          // J s
    static constexpr double hPlanck   = 6.62607015e-34;           // J s
    static constexpr double kB        = 1.380649e-23;             // J/K
    static constexpr double eCharge   = 1.602176634e-19;          // C
    static constexpr double eps0      = 8.8541878128e-12;         // F/m
    static constexpr double mu0       = 1.25663706212e-6;         // N/A^2
    static constexpr double NA        = 6.02214076e23;            // 1/mol
    static constexpr double uMass     = 1.66053906660e-27;        // kg
    static constexpr double me        = 9.1093837015e-31;         // kg
    static constexpr double mp        = 1.67262192369e-27;        // kg
    static constexpr double alphaFS   = 7.2973525693e-3;          // fine structure
    static constexpr double bohr      = 5.29177210903e-11;        // m
    static constexpr double hartree   = 4.3597447222071e-18;      // J
    static constexpr double eV        = 1.602176634e-19;          // J
    static constexpr double sigmaSB   = 5.670374419e-8;           // W m^-2 K^-4
    static constexpr double kCoulomb  = 1.0 / (4.0 * pi * eps0);  // N m^2 / C^2
    static constexpr double sunMass   = 1.98847e30;               // kg
    static constexpr double earthMass = 5.9722e24;                // kg
    static constexpr double moonMass  = 7.342e22;                 // kg
    static constexpr double au        = 1.495978707e11;           // m
    static constexpr double g0        = 9.80665;                  // m/s^2 standard gravity
};

// ---- element / isotope effective data ----
struct ElementRec {
    const char* symbol;
    const char* name;
    int Z;
    double molarMassKg;      // kg/mol (natural dominant isotope / standard atomic weight)
    double ionizationEv;     // first ionization energy [eV]
    double polarizabilityA3; // static dipole polarizability volume [A^3]
    double vdwRadiusPm;      // neutral vdW radius [pm] (Pauli/excluded-volume proxy)
    double electronegativity;// Pauling
    double bindingMeVPerNuc; // average nuclear binding energy per nucleon [MeV]
    int dominantMassNumber;
    bool radioactive;        // true for unstable reference isotope (effective weak-force hook)
};

const ElementRec* elementTable(int& count);
int elementIndexByZ(int Z);
int elementIndexBySymbol(const char* sym);

// ---- substance / material derived from elemental composition ----
struct Component { int element; double massFraction; };
struct SubstanceSpec {
    std::string name;
    std::vector<Component> composition; // mass fractions normalised
    double solidDensity = 2650.0;       // kg/m^3 (bulk, packed)
    double porosity = 0.35;             // 0..1
    double tempK = 288.15;
    double surfaceTensionNpm = 0.072;   // liquid cohesion (water default)
    double friction = 0.45;
    double restitution = 0.15;
    // derived from element table by deriveSubstance()
    double molarMassKg = 0, numberDensity = 0, polarizabilityA3 = 0, ionizationEv = 0;
    double C6 = 0;              // J m^6 (London dispersion pair coefficient)
    double ljSigma = 0;         // m (LJ zero-crossing distance)
    double ljEpsilon = 0;       // J (pair well depth)
    double hamakerJ = 0;        // J (condensed-phase Hamaker constant)
    double surfaceEnergyJm2 = 0;// J/m^2 cohesive surface energy
    double cohesiveStrengthPa = 0; // effective tensile strength proxy
    double debyeLengthM = 1.0e9; // electrolyte screening length (1e9 = no free ions / unscreened)
    int valenceElectrons = 0;
    double nuclearBindingJPerKg = 0; // strong-force mass-defect proxy
};

SubstanceSpec makeSubstance(const std::string& name, const std::vector<Component>& comp,
                            double solidDensity, double porosity, double surfaceTension = 0.072);
void deriveSubstance(SubstanceSpec& s);

struct MaterialRegistry {
    std::vector<SubstanceSpec> materials;
    int add(const SubstanceSpec& s);
    const SubstanceSpec& get(int id) const;
    int find(const std::string& name) const;
};

// ---- world entities ----
enum class EntityKind : uint8_t { PointMass, Sphere, SandGrain, FluidParcel, Rock, Plant, Tool, Creature, Planet, Star };
enum class ForceType : uint8_t { Gravity, Electrostatic, Dispersion, LJRepulsion, Capillary, Contact, Drag, Buoyancy, ThermalRadiation, NuclearBinding, NumTypes };

struct Entity {
    uint64_t id = 0;
    int materialId = 0;
    EntityKind kind = EntityKind::Sphere;
    double pos[3] {0,0,0};
    double vel[3] {0,0,0};
    double massKg = 1.0;
    double radiusM = 0.05;
    double chargeC = 0.0;
    double tempK = 288.15;
    double liquidBridgeFraction = 0.0; // 0 dry .. 1 fully wet (capillary adhesion)
    bool fixed = false;
    int isotopeElement = -1;           // optional nuclear species
    int isotopeA = 0;
    // rigid/granular rotational state (sphere reference; arbitrary inertia override supported)
    double orientation[4] {1.0, 0.0, 0.0, 0.0}; // quaternion w,x,y,z
    double angularVel[3] {0.0, 0.0, 0.0};       // rad/s
    double inertiaKgM2 = 0.0;                   // 0 -> derive 2/5 m r^2 for sphere
    double friction = 0.5;                      // Coulomb coefficient (from material)
    double restitution = 0.2;                   // contact restitution (material)
    double rollingFriction = 0.02;              // rolling resistance torque coefficient
};

// Per-entity accumulated forces, every term tracked separately for mandatory comparison.
struct ForceAccum {
    double linear[3] {0,0,0};
    double gravity[3] {0,0,0};
    double electrostatic[3] {0,0,0};
    double dispersion[3] {0,0,0};
    double capillary[3] {0,0,0};
    double contact[3] {0,0,0};
    double fluidDrag[3] {0,0,0};
    double buoyancy[3] {0,0,0};
    double thermal[3] {0,0,0};
    double torque[3] {0,0,0};
    double magnitudeOf(const double f[3]) const;
    ForceType dominant(double* outMagnitude = nullptr) const;
    void integrateAccum();
};

struct ForceConfig {
    bool gravity = true;
    bool electrostatics = true;
    bool dispersion = true;
    bool capillary = true;
    bool contact = true;
    bool fluid = true;
    bool thermal = true;
    double contactGapM = 4.0e-10;     // surface separation cutoff for vdW contact
    double debyeLengthM = 1.0e9;      // effective electrolyte screening (1e9 = unscreened)
};

// Pairwise force on a due to b; symmetric Newton 3rd law helper returns force on a.
double pairForce(Entity& a, Entity& b, const std::vector<SubstanceSpec>& mats,
                 const ForceConfig& cfg, ForceType* dominantType = nullptr);

// Build accumulator for entity i from all other entities (O(N^2) reference kernel; spatial
// hashing/BVH later must preserve bit-comparable force terms).
void accumulateSystem(std::vector<Entity>& ents, const MaterialRegistry& reg,
                      const ForceConfig& cfg, std::vector<ForceAccum>& out);

// Effective four-force / nuclear helpers from isotope tables.
double semiEmpiricalBindingMeVPerNucleon(int Z, int A);
double nuclearMassDefectJ(const ElementRec& el);
double radioactiveDecayRatePerSec(const ElementRec& el);
double gravitationalAcceleration(double massKg, double distanceM);
double sunGravityAcceleration(double distanceM);
double earthGravityAcceleration(double distanceM);

// Diagnostics: add a substance and entity by material name/ID; all derived automatically.
int spawnMaterial(MaterialRegistry& reg, const std::string& name, const std::vector<Component>& comp,
                  double density, double porosity, double surfaceTension = 0.072);

} // namespace tl::phys
