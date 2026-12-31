#pragma once
// Aqueous carbonate, exposed calcite grains and optional finite CO2 headspace.
// Inventories and fluxes are per horizontal square metre. See docs/CARBONATE.md.
namespace tl::phys {

struct CarbonateState {
    // Persist these inventories as doubles. Dissolved inorganic carbon,
    // total alkalinity (mol charge), dissolved Ca, solid CaCO3 and gaseous CO2.
    double dic=0, alkalinity=0, calcium=0, calcite=0, gas=0; // mol/m²
    double oxygen=0; // dissolved molecular O₂, mol/m²

    // Advect dissolved material with a well-mixed parcel of liquid. The donor
    // retains mineral and headspace. No solute leaves with water vapour or ice.
    CarbonateState takeDissolved(double fraction) noexcept;
    void addDissolved(const CarbonateState& parcel) noexcept;
};

struct CarbonateForcing {
    double waterKgM2=0, salinity=0; // solvent mass, g dissolved salts/kg solution
    double tempC=15, capacityJm2K=0; // zero capacity selects an isothermal bath
    double grainDiameterM=0.00025; // effective exposed diameter, zero disables mineral exchange
    double gasTransferMs=0; // water-side transfer velocity, zero seals the air interface
    double airDepthM=0; // positive for finite, well-mixed gas box at water temperature
    double co2Pa=42; // external partial pressure for open air (airDepthM == 0)
    double respired=0; // mol C/m² oxidized during this step, consumes the same amount of O₂
};

struct CarbonateSpeciation {
    bool valid=false, wet=false, limited=false;
    double pH=0, co2=0, bicarbonate=0, carbonate=0; // total pH, mol/kg solution
    double hydroxide=0, borate=0, hydrogen=0, hf=0; // mol/kg solution, total H and HF
    double omega=0, pCO2Pa=0; // calcite saturation, dissolved CO2 equilibrium pressure
    double chargeError=0; // signed alkalinity residual, mol charge/m²
};

struct CarbonateFlux {
    CarbonateSpeciation water{};
    double dissolved=0, absorbed=0; // net calcite dissolution and CO2 absorption, mol/m²
    double heatJm2=0, tempC=0; // heat released and final temperature
    double reactionJm2=0, sensibleJm2=0, bathJm2=0;
    double carbonError=0, calciumError=0, alkalinityError=0, energyErrorJm2=0;
};

bool validCarbonate(const CarbonateState&) noexcept;
CarbonateSpeciation inspectCarbonate(const CarbonateState&,const CarbonateForcing&) noexcept;
// A failed update (water.valid == false) leaves all inventories unchanged.
// Apply heatJm2 once to the host, or use tempC with its supplied heat capacity.
CarbonateFlux advanceCarbonate(CarbonateState&,const CarbonateForcing&,double dt) noexcept;

CarbonateState carbonateRain(double waterKgM2,double tempC,double co2Pa=42) noexcept;
CarbonateState carbonateSeawater(double waterKgM2,double salinity=35) noexcept;
double carbonateGasTransfer(double windMs,double tempC,double salinity=35) noexcept;
double carbonateChemicalJm2(const CarbonateState&,const CarbonateForcing&) noexcept;

} // namespace tl::phys
