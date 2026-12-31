# Dissolved oxygen in the catchment

Rain and seawater supply dissolved oxygen. The surface film exchanges it
with the air. Wet sand consumes it as a finite store of organic carbon
oxidizes. The product enters the [carbonate solve](CARBONATE.md) on the
same step, so respiration can lower pH, change calcite exchange and heat the
ground. A dry beach retains unreacted organic carbon for the next wetting.

## Controls and observations

New regions use `surface.chemistry 1` and `surface.labileCarbon 0.2` by
default. The second setting specifies available grams of carbon per m²
of sand at region creation. Its range is 0–50. Set it to zero for oxygen
transport without sediment demand. Changing the setting leaves previously
visited sediment intact. A headless run reports signed atmospheric input,
respiration and the oxygen and sediment carbon residuals in moles.

The standalone CPU path defaults to zero labile carbon. To request the
live preset after initializing the water, substrate and optional aquifer,
use

```cpp
using namespace tl::phys;
catchment.enableCarbonate(CarbonateField::beachKgM2, 42, 0.00025,
                          CarbonateField::beachCarbonGm2);
const auto& cell = catchment.carbonate.state.cells.at(i);
double oxygenMolM2 = cell.film.oxygen;
double remainingCarbonGm2 = cell.labile * DissolvedOxygen::carbonG;
```

Include [oxygen.h](../src/physics/engine/oxygen.h) for the oxygen helpers.
Each film, soil and groundwater inventory is in mol O₂/m². Multiply by
31,998.8 mg/mol and divide by **liquid solution mass** in kg/m² for mg/kg.
Dry cells have no liquid concentration. The ocean above submerged cells
is an external bath, so the film inventory there reflects runoff only.

## Transfer and reaction

* The [Garcia and Gordon fit](https://doi.org/10.4319/lo.1992.37.6.1307)
  uses the Benson and Krause coefficients and the temperature conversion
  in [TEOS-10](https://www.teos-10.org/pubs/gsw/html/gsw_O2sol_SP_pt.html).
  Equilibrium assumes air at 101325 Pa with saturated water vapour.
  Salinity in g/kg approximates practical salinity. The fit stops at
  0–40 °C and 0–42 salinity while the actual water mass is retained.
* Given target inventory N*, current inventory N and water depth h, the
  signed air input is `(N* − N) (1 − exp(−k Δt / h))`. The grid uses
  1000 kg/m³. The [Wanninkhof wind law](https://doi.org/10.4319/lom.2014.12.351)
  uses oxygen Schmidt numbers interpolated from fresh to marine water
  at 0–35 °C. With no atmospheric forcing or wind this exchange closes.
  Complete evaporation or freezing vents residual film oxygen, with the
  desorption heat charged to the external bath.
* Aerobic demand follows `CH₂O + O₂ → CO₂ + H₂O`. The model uses a one-day
  carbon half-life at 20 °C, a rate doubling per 10 °C over 0–40 °C and
  a half-saturation concentration of 1 mg O₂/kg. These are scenario
  assumptions. First-order loss at the available oxygen concentration
  is capped by both reactants. Each mole reacted consumes a mole of O₂,
  releases a mole of inorganic carbon and leaves alkalinity unchanged.
  Water produced by this trace reaction is neglected in the hydraulic
  volume. The model omits anaerobic pathways and organic replenishment.
* The carbon energy is 467 kJ/mol C based on the
  [heat of glucose oxidation](https://g.web.umkc.edu/gounevt/Weblec211Silb/L23%286.4-6.6%29.pdf#page=4).
  The [oxygen Henry coefficient slope](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7782447&Mask=10)
  of 1700 K gives a dissolution enthalpy near −14.1 kJ/mol. The carbonate
  endpoint already accounts for CO₂ hydration and acid–base redistribution.

Reactions sample one sixteenth of the grid every 0.1 s. Short wettings can
finish between samples. Submerged sand exchanges with a renewed grain-deep
layer, booking only the net transfer of dissolved species to the sea. Soil
and aquifer water carry oxygen conservatively without local respiration.
Rain and ocean recharge enter saturated, dry salt spray adds no oxygen and
roots remove solvent alone. Surface and groundwater face transfers use
the same pre-transfer concentrations as the hydraulic solver.

## Conservation and checkpoints

In moles over the region, the expected inventory is

```text
O₂ = initial + rain + net sea + net air − runoff − leaching − respired
labile carbon = initial labile carbon − respired
```

The carbon budget includes the remaining labile store. Respiration transfers
carbon internally. Reaction heat goes to the material column or to the
prescribed thermal bath. Version 19 checkpoints store the three oxygen
inventories, remaining sediment carbon and fluxes. Old regions initialize
missing inventories once from the restored water, temperature, salinity
and substrate, even after [paging](REGION_CACHE.md) through a new save.

```sh
python3 tests/run_features.py --jobs 1 dissolved_oxygen carbonate_field carbonate_cache checkpoint region_cache
```

The [test](../tests/dissolved_oxygen.cpp) checks published solubility
examples, gas and reaction limits, staged transport, independent element
and heat balances, corrupted state rejection, legacy migration and
byte-identical checkpoint replay with and without marine reaction reuse.
