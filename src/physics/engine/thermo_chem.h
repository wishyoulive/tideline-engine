#pragma once
// Engine-owned thermodynamics + chemistry field solver (CPU reference; SI).
// Conserved enthalpy/energy, phase changes (latent heat), species mass conservation,
// arbitrary stoichiometric reaction networks with Arrhenius kinetics, grid conduction/radiation,
// optional advection by a FluidGrid2D.
#include "physics/universal.h"
#include "physics/engine/fluid_grid.h"
#include <string>
#include <vector>

namespace tl::phys {

struct SpeciesRec {
    std::string name;              // "H2O", "NaCl", "CO2", "C6H12O6"...
    std::vector<Component> elements; // elemental composition (mass fractions)
    double molarMassKgPerMol = 0.018;
    double enthalpyFormationJPerMol = 0.0; // standard formation enthalpy (negative exothermic)
    double cpJPerKgK = 4184.0;
    double molarVolumeM3PerMol = 1.8e-5;
};

class ChemistryRegistry {
public:
    std::vector<SpeciesRec> species;
    struct Reaction {
        std::string name;
        std::vector<std::pair<int, double>> reactants; // (species index, stoichiometric moles)
        std::vector<std::pair<int, double>> products;
        double activationJPerMol = 50000.0;
        double preExponential = 1e6; // rate prefactor (depends on units/order)
        double enthalpyJPerMol = 0.0; // products - reactants
    };
    std::vector<Reaction> reactions;

    int addSpecies(const std::string& name, const std::vector<Component>& elems,
                   double molarMassKgPerMol, double hfJPerMol, double cpJPerKgK, double molarVolume = 1.8e-5);
    int findSpecies(const std::string& name) const;
    int addReaction(const std::string& name,
                    const std::vector<std::pair<std::string, double>>& reactants,
                    const std::vector<std::pair<std::string, double>>& products,
                    double activationJPerMol, double preExponential, double enthalpyJPerMol, bool deriveEnthalpy = true);
    void validate() const; // mass/charge elementary balance check (mass only here; charge via species element data)
};

struct ThermoMaterial {
    double densityKgM3 = 1000.0;
    double cpJPerKgK = 4184.0;
    double thermalConductivityWmK = 0.6;
    double emissivity = 0.95;
    double meltingK = 273.15;
    double boilingK = 373.15;
    double latentFusionJPerKg = 333500.0;
    double latentVaporJPerKg = 2257000.0;
    double columnThicknessM = 0.1; // effective depth/mass per area
};

ThermoMaterial deriveThermoMaterial(const SubstanceSpec& s, double columnThicknessM = 0.1);

struct ThermoChemGrid2D {
    int nx = 0, ny = 0;
    double x0 = 0.0, z0 = 0.0, cell = 1.0;
    ThermoMaterial mat;
    // thermal state per cell:
    std::vector<double> energyJPerM2; // total internal enthalpy per m^2 (relative to 0 K solid)
    std::vector<double> massKgPerM2;  // total condensed mass per m^2
    std::vector<double> tempK;
    std::vector<double> liquidFrac;
    std::vector<double> vaporFrac;
    // chemistry per cell: species column density [mol/m^2]
    std::vector<std::vector<double>> speciesMolPerM2; // [species][cell]
    double simTime = 0.0;

    void init(int nx_, int ny_, double x0_, double z0_, double cell_, const ThermoMaterial& m,
              const ChemistryRegistry* chem = nullptr, int nSpecies = 0, double initialTempK = 288.15);
    double totalEnergyJ() const;
    double totalSpeciesMol(int s) const;
    void setTemp(int i, int j, double tempK);
    void setSpecies(int s, int i, int j, double molPerM2);
    double energyForTemp(double mass, double T) const; // enthalpy(T) solid/liquid/gas incl latent
    void enthalpyToState(double energy, double mass, double& T, double& liq, double& vap) const;
    // advance: conduction + radiation exchange to air/sky + optional fluid advection + reactions.
    void step(double dt, const ChemistryRegistry* chem, double sunIrradianceWm2, double ambientTempK,
              const FluidGrid2D* fluid = nullptr, bool enableConduction = true, bool enableRadiation = false);
};

} // namespace tl::phys
