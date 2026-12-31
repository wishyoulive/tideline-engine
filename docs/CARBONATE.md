# Carbonate chemistry of surface water

The [solver](../src/physics/engine/carbonate.cpp) treats one well-mixed film
of liquid over exposed calcite. At each step it partitions inorganic carbon
among dissolved CO₂, bicarbonate and carbonate. It then solves the coupled
exchange of carbon with air and the mineral. The host supplies water mass,
dissolved salinity and temperature. All inventories are per horizontal m².

## Using a cell

```cpp
using namespace tl::phys;

CarbonateForcing f;
f.waterKgM2 = 0.2;                  // 0.2 mm water equivalent
f.tempC = 25;
f.capacityJm2K = 13300 + 4184*f.waterKgM2;
f.gasTransferMs = carbonateGasTransfer(5, f.tempC, 0);
auto film = carbonateRain(f.waterKgM2, f.tempC, 42);
film.calcite = 0.01;                // about 1 g of exposed CaCO3 per m²
auto step = advanceCarbonate(film, f, 0.5);
if (step.water.valid && step.water.wet) {
    f.tempC = step.tempC;
    auto pH = step.water.pH;
    auto saturation = step.water.omega;
}
```

The example uses a sand skin with a liquid film. For an existing
[material column](MATERIAL_COLUMN.md), use its actual sensible capacity
including snow and salt. Apply either the returned temperature or the heat
integral once. If the column already solves enthalpy and phase changes,
set `capacityJm2K=0` and feed `heatJm2` to its heat budget. Divide by the
coupling interval in seconds for a flux in W/m². A positive value warms
the host. When an air space shares the film temperature its sensible
capacity belongs in the supplied capacity too.

Use `carbonateSeawater(0.965,35)` to initialize one kilogram of reference
solution per square metre. Set `waterKgM2=0.965` and `salinity=35`. This
example prescribes DIC 2.0 mmol/kg, alkalinity 2.3 mmol charge/kg and
calcium 10.285 mmol/kg. The initializer scales this end member with salt.
Unbuffered rain instead equilibrates with the specified CO₂ pressure at
zero alkalinity. At 25 °C and 42 Pa its pH is about 5.60. The seawater
example at that temperature has total pH about 8.05 and Ω about 5.10.
The standalone initializers leave calcite, headspace and oxygen inventories
zero. The [coupled catchment](OXYGEN.md) seeds dissolved oxygen separately.

| Persisted field | Quantity | Unit |
| --- | --- | --- |
| `dic` | Sum of the three dissolved inorganic carbon species | mol/m² |
| `alkalinity` | Signed acid-neutralizing capacity | mol charge/m² |
| `calcium` | Dissolved calcium | mol/m² |
| `calcite` | Reactive solid CaCO₃ | mol/m² |
| `gas` | Carbon dioxide in a finite air space | mol/m² |
| `oxygen` | Dissolved molecular oxygen | mol/m² |

Save these six doubles and validate with `validCarbonate`. The
[public API](../src/physics/engine/carbonate.h) has no hidden state or
allocator. The caller retains its own forcing and update clock.
`inspectCarbonate` reconstructs speciation and pH from a snapshot.

## Water transport and boundaries

Use solvent mass in kg and grams of **dissolved** salt per kg of solution.
For dissolved salt mass `g` in g/m² and liquid solvent mass `w` in kg/m²,
the salinity is `g/(w + 0.001*g)`. Exclude solid crust and ice. The
calculation uses solution mass `W = w/(1 − 0.001 S)`. Concentrations in
`CarbonateSpeciation` are mol/kg solution. When a cell dries below 1 nm of
water equivalent it keeps its inventories unchanged. The result has
`wet=false`, so pH is undefined until liquid returns.

A parcel leaving during runoff or infiltration carries its share of all
dissolved inventories. For equal-area source and destination cells, remove
a fraction based on pre-transfer liquid and add the parcel to its receiver.

```cpp
auto parcel = source.takeDissolved(outgoingWater / waterBeforeTransfer);
destination.addDissolved(parcel);
```

Guard against zero donor water. Scale by the ratio of source to destination
area when cell sizes differ. A fraction at least one drains the dissolved
inventories. The donor retains headspace gas and solid grains. Evaporation
and freezing concentrate solutes in the remaining water. When the surface
loses all liquid the catchment vents its remaining O₂. New rainfall contributes
its own `carbonateRain` parcel. Water, NaCl and the enthalpy of transported
water remain with the hydrology solver.

* `gasTransferMs=0` closes the gas interface. A zero grain diameter or
  zero exposed solid prevents mineral exchange.
* `airDepthM=0` with positive transfer velocity uses a prescribed external
  `co2Pa`. The external reservoir loses the signed `absorbed` amount.
* With positive air depth the gas inventory sets pressure by
  `p = gas R T / airDepthM`. For a new finite headspace, seed it with
  `gas = p * airDepthM / (R * (tempC + 273.15))`. There is no simultaneous
  exchange with an infinite atmosphere.

The optional [Wanninkhof (2014)](https://doi.org/10.4319/lom.2014.12.351)
helper uses 10 m wind speed, a quadratic transfer law and the Schmidt
number correction. The [fresh and marine Schmidt number fits](https://www.nature.com/articles/s41467-024-48178-4)
are interpolated from salinity 0 to 35 with temperature bounded to 0–35 °C.
Wind-driven open water is only one possible boundary. For a sheltered
film or a pore, the caller can supply a measured transfer velocity or a
diffusivity divided by a stagnant layer thickness.

## Chemical and numerical model

The solver closes total alkalinity using the sum of bicarbonate, twice
carbonate, borate and hydroxide, minus total hydrogen and HF. Sulfate
binding is part of total hydrogen. The derivative with respect to negative
log hydrogen is positive, so a bracketed Newton solve has one physical
root. The API returns the remaining charge residual. Salinity stands in
for practical salinity in the conditional constants.

* Carbonic acid constants use the corrected total-scale equations of
  [Waters, Millero and Woosley (2014)](https://doi.org/10.1016/j.marchem.2014.07.004).
  The fresh limit retains water dissociation. [Dickson (1990)](https://www.sciencedirect.com/science/article/abs/pii/019801499090004F)
  supplies boric acid dissociation and [Millero (1995)](https://doi.org/10.1016/0016-7037(94)00354-O)
  supplies the water product. The [seawater composition and pH conversion equations](https://gmd.copernicus.org/articles/14/295/2021/)
  relate total and free hydrogen and give the background ion inventories.
* [Weiss (1974)](https://doi.org/10.1016/0304-4203(74)90015-2) gives
  dissolved CO₂ solubility. At low pressure the calculation substitutes
  partial pressure for fugacity and uses 101325 Pa per atmosphere.
* [Mucci (1983)](https://ajsonline.org/article/60282.pdf) gives the
  conditional calcite solubility product. Saturation Ω is dissolved calcium
  concentration times carbonate concentration divided by this product.
  Ω below one drives dissolution. Ω above one permits growth on existing
  grains. The signed extent is positive for dissolution.

Above salinity 44, only the incremental changes in carbonic pK from the
[measured brine fits](https://www.sciencedirect.com/science/article/pii/S0016703717306269)
are applied relative to the marine endpoint. This keeps the junction
continuous. The increments stop at salinity 100 and use at most 25 °C.
The extra reduction in Henry solubility follows the NaCl molality slope of
[Li and Tsui (1971)](https://doi.org/10.1029/JC076i018p04203), with the
salting-out direction checked against [IUPAC–NIST data at 25 °C](https://srdata.nist.gov/solubility/sol_detail.aspx?sysID=62_164).
The test compares the solubility ratio near 3 mol/L to the measured ratio.

### Coupled transfer

Surface area per horizontal m² is `6 V M / d`, where V is the molar volume
of calcite (36.9 cm³/mol), M is exposed moles per m² and d is effective
grain diameter. Area stays fixed during a step and follows inventory on the
next one. The kinetic law uses the [Plummer, Wigley and Parkhurst measurements](https://doi.org/10.2475/ajs.278.2.179)
in the form given by the [USGS PHREEQC calcite rate example](https://github.com/phreeqc-dev/phreeqc3/blob/master/database/phreeqc.dat).
The acid, dissolved CO₂ and water rates are multiplied by
`1 − Ω^(2/3)`. One mmol per cm² per second is ten mol per m² per second.
The implementation approximates proton and CO₂ activities by free
concentrations and uses the material column's water activity relation.

The gas exchange is implicit in the **final** dissolved CO₂ concentration.
At fixed initial temperature let L be transfer velocity times density times
the step duration, H be the Henry coefficient in mol/kg/Pa and p₀ be
initial air CO₂ pressure. Define `r = 1 + L H R T / airDepthM` for a finite
box, or 1 for an open boundary. With solution mass W, introduce

```text
buffer   = L / (W r)
incoming = L H p₀ / (W r)
```

For trial mineral extent D in mol/kg, the effective carbon concentration
is `(dic + respired)/W + incoming + D`. Solving the alkalinity equation with
`K₁/(1 + buffer)` absorbs the unknown gas transfer into the CO₂ term.
Dividing that effective CO₂ concentration by `1 + buffer` recovers actual
dissolved CO₂. Consequently only one scalar mineral extent remains to be
solved. A bounded backward Euler step uses the analytic charge derivative
and falls back to bracketing. Bounds enforce available calcium, carbon and
solid. Invalid inputs or failed iterations return `water.valid=false`
without committing any inventory.

### Conservation and heat

At fixed water and salt, let d be calcite dissolution, q be CO₂ absorption
and r be the optional respiratory input `CarbonateForcing::respired`, all in
mol/m². The host supplies r moles of organic carbon from sediment and must
debit them only after a successful step. The committed changes are

| Inventory | Change |
| --- | ---: |
| DIC | d + q + r |
| Dissolved O₂ | −r |
| Host organic carbon | −r |
| Alkalinity | 2d |
| Dissolved calcium | d |
| Calcite | −d |
| Finite gaseous CO₂ | −q |

This conserves calcium plus calcite, total carbon including the host and exchanged gas,
and alkalinity minus twice dissolved calcium. The last quantity represents
the unchanged net contribution of spectator ions.

The heat ledger uses [PHREEQC reaction enthalpies](https://github.com/phreeqc-dev/phreeqc3/blob/master/database/phreeqc.dat)
at the reference temperature. Gas CO₂, free calcium, H⁺, undissociated boric
acid and liquid water define zero offsets. The relative molar enthalpies
in kcal/mol are 4.112 for calcite, 0.962 for carbonate, −2.599 for
bicarbonate, −4.776 for dissolved CO₂ and 3.224 for borate. OH⁻ carries
56.4 kJ/mol. The calculation uses 4184 J/kcal. A mole of calcite
dissolving directly into calcium and carbonate changes chemical enthalpy
by −3.15 kcal. Further protonation or dissociation changes the final heat.

`carbonateChemicalJm2` evaluates a wet cell's chemical enthalpy against
these references, including [oxygen dissolution enthalpy](OXYGEN.md).
The host holds the organic carbon energy. The step evaluates the combined
change using the reaction extent
to avoid subtracting two large solid inventories. It redistributes aqueous
species at the final sensible temperature until the combined energy balance
closes. For an isothermal boundary the bath receives the released heat.
Both modes report `reactionJm2 + sensibleJm2 + bathJm2` as the residual.

## Limits

* This is surface-pressure, equilibrium acid–base chemistry with finite-rate
  gas and mineral exchange. The gas law assumes ideal CO₂ and the transfer
  law uses a bulk liquid density of 1000 kg/m³.
* The `limited` flag reports temperature outside 0–40 °C or salinity
  above 44 g/kg. Model coefficients are bounded there. Actual solvent and
  solute inventories still determine concentrations. The marine calcite
  product was measured at salinities 5–44 and temperatures 5–40 °C.
  Interpolation toward pure water, cold films and concentrated brines
  deserve extra caution even when charge and mass close numerically.
* Seawater salt ratios approximate background boron, sulfate and fluoride.
  The calculation omits explicit ion pairs, nutrients, organic acids and
  separate magnesium inhibition. Predicted precipitation rates on existing
  grains are estimates. There is no homogeneous nucleation.
* Chemical heat neglects temperature dependence of reference enthalpies,
  proton binding heat for sulfate and fluoride, and changes in fluid
  sensible capacity from trace carbon species. The energy check covers a
  reaction step at fixed host water and salt. Drying, mixing and material
  transport require their own host budgets.
* The kinetic update is first order in time. Long intervals can converge
  numerically while missing transient chemistry. Split at changes in wet
  state or forcing and check time-step refinement when interpreting rates.

## Validation and timing

Run the [standalone tests](../tests/carbonate.cpp) from the repository root.

```sh
c++ -O2 -std=c++20 -Isrc tests/carbonate.cpp src/physics/engine/carbonate.cpp -o /tmp/tideline-carbonate
/tmp/tideline-carbonate --stress
```

The default run includes 4096 randomized cases. The extended run uses
200,000 and times the grid sweep. Tests cover reference rain and seawater,
salt suppression of gas solubility, the mineral rate in SI units, grain
exhaustion, approach to saturation from both sides, finite and external air,
dry storage, dissolved transport, step refinement and rejection of invalid
inputs. The ledger reconstructs charge, inventories and energy independently
from committed endpoints. Random draws include stronger concentrations and
longer intervals than would be appropriate for quantitative field predictions.

On Linux with GCC at `-O2`, 202,177 wet steps gave maximum absolute
residuals of 1.25 × 10⁻¹⁴ mol/m² carbon, 7.11 × 10⁻¹⁵ mol/m² calcium,
1.42 × 10⁻¹⁴ mol charge/m² and 4.76 × 10⁻⁷ J/m² combined energy.
The same extended suite passed address and undefined-behavior sanitizers.

For a 128 × 80 sweep on an i7-7700 the medians over 13 steps were 13.76 ms
of single-process CPU time with thermal feedback, 9.12 ms at fixed
temperature and 0.42 ms dry. Concurrent builds affected wall time. These
measurements exclude rendering, hydrologic transport and disk I/O.
One option for a 0.5 s reaction interval at 60 Hz is to rotate through
30 row groups, retaining each group's last update time. Use actual elapsed
time and couple transported parcels when their water moves. Restarting
mid-cycle also requires the host to checkpoint that schedule.

## Coupled catchment

[CarbonateField](../src/physics/engine/carbonate_field.h) adds optional
tracers to [Hydrology](../src/physics/engine/hydrology.h). Initialize terrain,
substrate, water and the optional aquifer first, then call
`catchment.enableCarbonate()`. An enabled catchment uses about 1.95 MiB for
10,240 cells and reusable face-transfer storage on x86-64. The water-only
path allocates neither array and requires no chemistry objects at link time.
`disableCarbonate()` and `reset()` release the arrays.

The opt-in beach preset exposes 1.3% carbonate in one 250 µm layer of sand
at the engine's 1643 kg/m³ bulk density, about 5.34 g/m². The fraction is
an example from [Ameland beach sand](https://www.vliz.be/imisdocs/publications/56260.pdf#page=64).
It represents a low-carbonate sandy coast. `enableCarbonate(kgM2, co2Pa,
grainDiameterM, labileCarbonGm2)` accepts another exposed mass per square
metre on sand and an optional initial organic carbon loading.
Soil, water and rock start without a reactive mineral inventory. A zero
mass enables transport without carbonate grain exchange.

The field treats this reactive mineral as pore-filling material. For a
surface layer of thickness d, its porosity is the host porosity minus
calcite volume per unit area divided by d. Permeability follows the
[Kozeny–Carman relationship](https://doi.org/10.1007/s11242-018-1086-2),
proportional to `porosity³ / (1 − porosity)²`. The affected layer and the
remaining 1 cm skin contribute hydraulic resistances in series. Flooded
pores can receive water until mineral entirely fills the available pore
space. Dissolution restores permeability up to the host's original value.
Real shell shape, cementation and preferential channels are unresolved.

### Transport and reaction order

1. Rain adds air-equilibrated DIC. Snow and newly formed ice reject solute.
   Spray adds the marine solute equivalent of its salt as a dry deposit.
   Initialization and ocean recharge use a conservative seawater end member
   plus unbuffered freshwater when diluted.
2. Each 0.1 s water tick handles one of 16 interleaved groups, at most
   640 reaction solves. Wet cells accumulate exposure until their scheduled
   turn. Drying or changing between land and sea resets that exposure.
   A sample uses the water and forcing at its turn. Events shorter than
   1.6 seconds can be under-resolved. Dissolved material still travels
   with water on every tick.
3. Submerged grains contact an ocean layer one grain deep, limited by actual
   immersion. Equal water volumes enter and leave with the dissolved
   difference booked to the ocean. There is no additional water source.
   On land, the surface film exchanges with air. The existing thermal
   solver accepts the released heat through its prescribed heat flux.
   It handles melting, evaporation and conduction in the same update.
   With thermal coupling off, the bath receives that heat instead.
4. Infiltration moves dissolved inventories into soil. Percolation moves
   them to groundwater when present, otherwise out of the domain.
   Roots remove solvent alone. Each Manning or aquifer face takes the
   same water fraction and the same donor time level as the hydraulic
   solver. Incoming parcels wait until the next sweep before re-export.
   Springs return dissolved material to the film. Seawater recharge and
   submarine aquifer discharge share the ocean ledger. Runoff and tidal
   flushing remove all dissolved film inventory but retain the grains.
   Soil and aquifer solutes are transported conservatively without local
   chemical reactions.

### Checkpoints and diagnostics

Persist the entire `carbonate.state`, including cell inventories, cached
pH and Ω, `wetTicks`, `phase`, pressure, diameter and budget. The high
bit of `wetTicks` marks marine exposure and the low bits count unsolved
wet steps. `CarbonateField::valid(state)` checks bounds, schedule and
domain balances. After restoring the water and groundwater state, call
`catchment.restoreCarbonate(state)` to rebuild transient storage and enable
reaction stepping. A rejected restore leaves the previous field intact.
An empty valid state disables chemistry.

`carbonate.totals()` and `carbonate.residual()` report domain moles,
including labile organic carbon, dissolved oxygen, solid calcium and carbon,
and two equivalents of alkalinity
per mole of calcite. The expected inventory equals initial plus rain,
spray, net ocean input and atmospheric carbon uptake, minus runoff and
unrecovered leaching. `budget.dissolved` is an internal transfer. The
thermal host includes `budget.sensibleJ` in its existing external heat
integral. Adding it again would double count reaction heat. A cell's
`calciteGm2()` is current solid mass, while `pH` and `omega` are the last
reaction sample. Separate the mineral contribution from the host NaCl
crust when rendering or reporting mass.

```sh
c++ -O2 -std=c++20 -Isrc tests/carbonate_field.cpp \
  src/physics/engine/carbonate_field.cpp src/physics/engine/carbonate.cpp \
  -o /tmp/tideline-carbonate-field
/tmp/tideline-carbonate-field --bench
```

The integration test verifies both face sweeps, rooting, leaching,
submergence, recharge, spring discharge, mineral obstruction, energy
injection, malformed checkpoints and exact restart mid-cycle. An inactive
chemistry control also matches water-only cells and budgets byte for byte.
Across 48 mixed 128 × 80 ticks on a Linux i7-7700 with GCC at `-O2`, the
median CPU time was 2.04 ms for water and 3.03 ms with chemistry enabled.

## Running the coupled scene

`surface.chemistry` enables the field when a new region is created.
`surface.calcite` sets the starting mass in g/m² of accessible sand.
`surface.labileCarbon` sets initial sediment oxygen demand in g C/m².
`surface.co2Pa` sets the gas boundary, and `surface.grainMicrons` controls
the exposed grain diameter. The diagnostics use the same 128 × 80 cells
as runoff and root water. Above water the mineral mass brightens the sand
by the projected coverage of grains, accounting for burial. For a grain
diameter d, density ρ and mass per area m, the modeled optical coverage
is 1 − exp(−1.5 m / (ρ d)). Host salt crust has a separate inventory.

| Control | Reading |
|---|---|
| `debug.surface 5` | pH from 5 to 10, orange through dark blue to turquoise |
| `debug.surface 6` | Calcite saturation Ω / (1 + Ω), midpoint at equilibrium |
| `debug.surface 7` | Square root of the projected mineral coverage |
| `debug.view 29` | The coverage, pH and saturation maps in red, green and blue |

Dry samples have no valid solution pH or saturation and appear black in
those channels. The diagnostic hides the water surface to expose inundated
sediment. The colour maps are bilinear and are intended for spatial checks.
Use the logged inventories and the CPU solver for quantitative work.

```sh
build/tideline --warmup 60 --width 1280 --height 720 --camera 0 26 12 0 -80 \
  --exec 'set weather.precipitation 1; set debug.view 29' --shot minerals.png
python3 tests/mineral_surface.py
```

Checkpoint version 10 introduced carbonate inventories, solid, budget and
partially elapsed reaction intervals in each region. Version 19 adds
[oxygen and sediment demand](OXYGEN.md). Earlier saves initialize missing
inventories from restored water and salt fields. A wet interval that
lasts less than a full 1.6 s cycle can be missed by the staggered reaction
step. Advection still follows every integrated water transfer.
