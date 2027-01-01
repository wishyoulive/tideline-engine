# Water, carbon and bending in coastal plants

Each skeleton node owns one storage compartment in `Plant::tissues`. Its cells
supply tissue volumes, absorption area, lignification, pigment and carbohydrate
storage fractions. The GPU reads the resulting organ pose, colour, turgor,
wetness and damage through the existing foliage snapshot.

## Where the water goes

Root uptake depends on the live hair area, local moisture, burial, salt and
available storage. The caller can provide a finite water allocation in
`FoliageLocalEnv::availableWaterKg`. Zero shuts off uptake while a negative
value leaves the supply to the local moisture model. To share a finite soil
cell, partition its available kg among the plants before stepping. Debit
only the amounts reported by the plants.

`stepPlant` and `FoliageSystem::stepPlants` expose integrated amounts in
`Plant::exchange`. Each call resets these values. A deferred plant reports
zero until its next update. When an update flushes older weather and applies
new weather in the same call, the allocation caps both intervals together.
Treat harvested organs as separate export events. Take a copy of the
exchange before a later call if it is needed for bookkeeping.

| Field | Quantity |
| --- | --- |
| `uptakeKg` | Water actually accepted from soil |
| `transpiredKg` | Water released to air |
| `latentJ` | Energy lost to that vapour flux at 2.45 MJ/kg |
| `shedWaterKg` | Water exported with fallen or harvested tissue |
| `fixedCarbonKg` | Carbon captured by living mesophyll |
| `respiredCarbonKg` | Carbon actually spent on maintenance and growth respiration |
| `growthCarbonKg` | Soluble carbon transferred to new dry tissue |
| `shedCarbonKg` | Soluble and structural carbon exported with tissue |

The plant-only balances below include shed organs. Crab grazing and direct
editor changes are separate external transfers. `carbonKg` mirrors `sugarKg`
for older consumers and must be counted only once.

```text
ΔwaterKg                      = uptakeKg − transpiredKg − shedWaterKg
Δ(sugarKg + 0.45 × biomassKg) = fixedCarbonKg − respiredCarbonKg − shedCarbonKg
```

## Coupling and approximations

- Xylem transfers water along the parent graph. Phloem exchanges soluble
  reserves down concentration gradients on the same graph. A massless
  collar connects the root and shoot axes. Both systems use an implicit
  tree solve with a backward elimination and forward substitution. Each
  edge transfers equal and opposite amounts. A severed link stops exchange.
- A linear pressure–volume curve reduces accessible water capacity with
  elevation. Transpiration depends on leaf area, humidity, wind, wetness,
  stomata and local storage. A leaf energy balance uses heat capacity,
  absorbed light, linearized longwave radiation, convection and the latent
  heat of **actual** transpiration. Surface wetness is a rain exposure signal
  separate from stored sap.
- A layered canopy integrates overlying area instead of sorting every leaf.
  The initial seeded architecture represents tissue present at scene creation.
  Live growth spends local reserves on meristem expansion and additional
  blades in sparse crowns. The growth multiplier advances developmental
  timing while the available carbon and water still limit construction.
  [Seedling development](JUVENILE_GROWTH.md) uses the same tissue builder
  to expand shoot and root geometry from a measured reserve budget.
- Tapered stems bend under the first moment of downstream projected area.
  Bending uses local branch axes, a species-dependent effective modulus
  and wall reinforcement. Gusts can break a joint, interrupt transport
  and let the downstream mass sag. The damaged branch remains hinged.
- This is a reduced model. Each tissue record represents many cells.
  Conductances, respiration and material strengths are effective parameters.
  The initial structure is procedural and the layered canopy approximates
  self-shading. These tests establish conservation and response for the
  implemented model. Species calibration requires field measurements.

## CPU checks

```sh
c++ -std=c++20 -O2 -Isrc tests/tissue.cpp \
  src/physics/engine/{foliage,ecology,shorebird,scene_motion,rigid_dem}.cpp -o /tmp/tideline-tissue
/tmp/tideline-tissue
```

On GCC 14 Linux x86-64 the test checked 3,085 water and carbon balances over
four species, from seedlings to mature plants. The largest one-step residuals
were 1.33 × 10⁻¹³ kg water and 6.24 × 10⁻¹⁴ kg C. Cases include rewetting,
zero supply, a disconnected shoot, mesophyll loss, depleted reserves, fruit
mass, rotated wind, wind loading and deferred water budgets.

Adding `-DTL_TISSUE_BENCHMARK` to that command measures 210 plants with
97,664 cells and 18,730 nodes. It runs 90 steps of 50 ms simulated time
and excludes the first five steps from the medians. The placement favours
a distant or off-camera canopy. The comparison used an Intel i7-7700,
two runs per build in old–new–new–old order with other jobs active.
Values show the range of the two measurements.

| CPU workload | Before (`e3f9c1f`) | Tissue solver |
| --- | ---: | ---: |
| Seeded construction | 81.4–86.7 ms | 22.7–23.3 ms |
| Full update and snapshot, median | 15.2–19.2 ms | 7.64–7.71 ms |
| Adaptive update and snapshot, median | 15.9–20.9 ms | 2.81–4.42 ms |
| Deferred plant updates | 1,626 of 18,900 | 14,042 of 18,900 |

Use the same benchmark source with the old checkout's headers and engine
sources for the baseline. These timings exclude rendering and game logic.
