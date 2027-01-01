#pragma once
// Passive tracers follow the liquid transfers computed by Hydrology.
// The interleaved reaction schedule is independent of the transport clock.
#include "physics/engine/carbonate.h"
#include "physics/engine/material_column.h"
#include <cstdint>
#include <vector>

namespace tl::phys {
struct Hydrology;
struct Groundwater;

struct CarbonateField {
    static constexpr double molarKg=0.1000869;
    // One 250 µm grain layer, 1643 kg/m³ bulk density, 1.3% carbonate.
    static constexpr double beachKgM2=0.00025*1643*0.013;
    static constexpr double beachCarbonGm2=0.2; // initial labile organic C in sand
    static constexpr std::uint32_t groups=16;
    static constexpr std::uint32_t marineFlag=1u<<31;

    struct Cell {
        CarbonateState film, soil, ground;
        double labile=0; // fixed, aerobically available sediment carbon, mol C/m²
        std::uint32_t wetTicks=0; // elapsed wet steps, high bit selects seawater
        float pH=0, omega=0; // last wet reaction sample, zeroed on drying
        double calciteGm2() const { return film.calcite*(1000*molarKg); }
    };
    // Domain integrals. Carbon includes calcite and labile organic carbon.
    // Calcium includes solid. Alkalinity includes two equivalents per mole
    // of calcite. Labile is a subset of carbon and never advected.
    struct Totals {
        double carbon=0, calcium=0, alkalinity=0, oxygen=0, labile=0;
    };
    struct Budget {
        Totals initial,rain,spray,sea,runoff,leached,carried; // carried is a signed export
        double air=0, dissolved=0; // CO₂ uptake and net calcite dissolution, mol
        double reactionJ=0, sensibleJ=0, bathJ=0;
        double airOxygen=0, respired=0; // signed O₂ uptake, aerobic oxidation in mol
    };
    struct State {
        std::vector<Cell> cells;
        std::uint32_t phase=0;
        double co2Pa=42, grainDiameterM=0.00025;
        Budget budget;
        bool oxygenReady=false; // old saves seed once from the restored hydrology
    } state;

    bool enabled() const noexcept { return !state.cells.empty(); }
    static bool valid(const State&) noexcept;
    Totals totals() const noexcept;
    Totals residual() const noexcept;
    double infiltrationRatio(int i,ColumnMaterial substrate) const noexcept;

private:
    friend struct Hydrology;
    friend struct Groundwater;
    struct Delta { double dic=0,alkalinity=0,calcium=0,oxygen=0; };
    std::vector<Delta> changes;
    CarbonateState rain;
    double windMs=0;

    // Per-tick scratch. Keep separate entries for bare rock and grains.
    struct MarineReaction {
        double mass=0, dt=0, calcite=0, remaining=0;
        double labile=0, respired=0;
        CarbonateFlux flux;
    } marineMemo[2];
    bool reuse=false;

    void begin(double rainKgM2,double tempC,double wind,bool atmosphere);
    void deposit(int i,double sprayGm2);
    double exchange(int i,double water,double salt,double tempC,double seaC,
                    double salinity,double depth,bool thermal);
    void infiltrate(int i,double fraction);
    void drain(int i,double fraction,bool aquifer);
    void runoff(int i);
    void dry(int i);
    void seaFill(int i,double water,double salt,double tempC);
    void spring(int i,double fraction,bool marine);

    // Both surface and groundwater face sweeps use beginning-of-sweep
    // concentrations. Receiving a parcel cannot export it in the same pass.
    template<bool Ground>
    void face(int a,int b,double fraction) {
        const auto& cell=state.cells[a];
        const auto& src=Ground ? cell.ground : cell.film;
        auto& from=changes[a];
        auto& to=changes[b];
        const double c=src.dic*fraction, p=src.alkalinity*fraction, ca=src.calcium*fraction;
        from.dic-=c; from.alkalinity-=p; from.calcium-=ca;
        to.dic+=c; to.alkalinity+=p; to.calcium+=ca;
        const double o=src.oxygen*fraction;
        from.oxygen-=o;
        to.oxygen+=o;
    }
    template<bool Ground>
    void apply(int i) {
        auto& cell=state.cells[i];
        auto& q=Ground ? cell.ground : cell.film;
        auto& d=changes[i];
        q.dic+=d.dic;
        q.alkalinity+=d.alkalinity;
        q.calcium+=d.calcium;
        q.oxygen+=d.oxygen;
        d={};
    }
};
} // namespace tl::phys
