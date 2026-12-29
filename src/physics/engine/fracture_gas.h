#pragma once
#include "world/shore_state.h"
#include <array>
#include <span>

namespace tl::phys {

// One pressure boundary per rock. wetness is the fraction of the exposed
// matrix covered by a liquid film. waterLevel and all lengths are world metres.
struct GasBoundary {
    double airC=15, waterC=15, waterLevel=-1e6, pressurePa=101325;
    double salinity=35; // g salt / kg solution, separate from the solvent budget
    double heatW=0, windMs=0, wetness=0, gravity=9.80665;
    double availableWaterKg=-1; // negative for an external sea or unlimited reservoir
    bool sealed=false, insulated=false; // no mass exchange, no ambient heat exchange
};

struct GasInventory {
    double airKg=0, waterKg=0, saltKg=0, energyJ=0, voidM3=0, liquidM3=0;
};

// Integrated flows for one call. Gas is positive OUT. Water and salt are
// positive IN. heatInJ includes fluid enthalpy and excludes chipped solid.
struct GasFlux {
    double bubbleKg=0, airOutKg=0, waterInKg=0, saltInKg=0;
    double heatInJ=0, wallHeatJ=0, chipJ=0;
    double pressurePa=0, excessPa=0, temperatureC=0, saturation=0;
    double airErrorKg=0, waterErrorKg=0, saltErrorKg=0, energyErrorJ=0;
    bool accepted=true; // false leaves the entire previous state untouched
};

// Three rigid control volumes. Node 0 is the connected intergranular matrix.
// Nodes 1 and 2 are the two geometric cavities. Overlap produces a single
// reservoir in node 1. Geometry and conductances are derived only on edits.
class FractureGas {
public:
    using Snapshot=std::array<double,12>; // air kg, solvent kg, salt kg, absolute K per node
    void reset(const RockRec&,const MaterialRec&,double tempC=15,double pressurePa=101325);
    GasFlux advance(double dt,const GasBoundary&);
    GasFlux recut(const RockRec&,const MaterialRec&,const GasBoundary& = {});
    // Translate the pressure boundary without resetting conserved contents.
    void translate(double dy) {
        for(auto& c:cells) if(c.volume>0) {
            c.lower+=dy; c.upper+=dy;
            c.portLow+=dy; c.portHigh+=dy;
        }
    }
    GasInventory inventory(int index=-1) const;
    double pressurePa(int index=0) const;
    double temperatureC(int index=0) const;
    double saturation(int index=0) const;
    Snapshot snapshot() const;
    static bool validSnapshot(std::span<const double>);
    bool restore(std::span<const double>); // after reset() on the matching rock
private:
    struct Cell {
        double air=0, water=0, salt=0, kelvin=0;
        double volume=0, wall=0, lower=0, upper=0;
        double path=0, conduction=0, capillary=0;
        double portArea=0, portLow=0, portHigh=0;
        double liquid() const;
        double freeVolume() const;
        double capacity() const;
        double pressure() const;
        double wet() const;
        void receive(double gasKg,double liquidKg,double saltKg,double energyJ);
    };
    Cell cells[3]{};
    double exterior=0;
    bool admissible() const;
    void geometry(const RockRec&,const MaterialRec&);
    void transfer(Cell&,double dt,double gravity);
    void boundary(Cell&,double dt,const GasBoundary&,double& remaining,GasFlux&);
    void heat(double dt,const GasBoundary&,GasFlux&);
    void finish(GasFlux&,GasInventory initial,const GasBoundary&) const;
};

} // namespace tl::phys
