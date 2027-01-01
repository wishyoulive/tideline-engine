# Natural regeneration on the shore

A living seed head or a stranded fruit can supply a one-day seedling. The
simulation uses the existing plant clock, organ tissues, weather, terrain,
catchment and loose bodies. It creates no invisible stock of seeds.

## Calling the solver

Call `stepSuccession` once per 20 Hz plant tick, after plant physiology and
any `RootWater::settle` call. The grid origin is the lower corner in metres.
A default `SeedHabitat{}` uses the scene queries and weather without a grid.

```cpp
using namespace tl::phys::fol;
SeedHabitat habitat{&catchment, x0, z0};
if (auto recruit=stepSuccession(foliage, weather, habitat, growthScale)) {
    // The new plant already owns recruit->slot.
    foliage.updateSnapshot();
}
```

The renderer runs this step when growth and `ecology.succession` are
enabled. Disabling either calls `clearCanopyLight`, clearing cached light
and keeping the accumulated history. Set `ecology.seedInterval` in seconds,
`ecology.plantLimit` for the total and `ecology.youngLimit` for juveniles.
Refresh mesh topology and any per-plant arrays before their next use.
When `replaced` is true, update the existing slot in those arrays. Otherwise
insert at the returned index. The solver moves animal, body, limb and work
references as needed.

For append-only recruitment without the stand model, `requestSeedling`
retains the original interface. Its successful result **has already charged
the donor**. Call `insertPlant` on its plant exactly once. The result's
`item` identifies a detached body or is `UINT32_MAX` for a standing organ.
`sampleSeedSite` exposes the same suitability measurements without any
transfer. Salinity is in g/kg, temperature in °C and lengths in metres.

## From release to emergence

* A grass head, sedge spike or pine cone needs living, mature tissue. The shrub's mature
  flower cluster approximates a dry seed-bearing head after flowering.
  The age check uses its own cells. A coconut has to fall and come to rest
  intact. A carried, packed, recently disturbed, flooded or spoiled organ
  cannot germinate. Earlier grazing reduces the available dry stores.
* Wind-borne seeds start at their actual attachment. A quadratic-drag fall
  estimate uses release height, gravity and species terminal speed. The
  horizontal velocity relaxes from an opening impulse toward local wind.
  This estimates travel over the source bed. Fallen organs use their actual
  final position after the rigid-body and water solvers have moved them.
* The site check rejects hard substrate, occupied ground, steep slopes,
  snow and excessive inundation. [River sedge](RIVER_SEDGE.md) tolerates
  shallow water and requires moist ground. Near-surface moisture combines the soil reservoir
  with capillary supply from the water table. Pore brine, film salinity
  and soluble crust affect eligibility. Each species has a temperature
  range, salt response and minimum spacing.
* Projecting the sun to the height of each neighbouring crown gives direct
  shade. Diffuse sky light uses overhead leaf area. Upwind crowns reduce
  wind exposure while nearby roots compete for space. A shaded site can
  receive less light even if the same canopy protects it from wind.
* A successful transfer initializes a cotyledon, root and stem through
  `initPlant`. It charges the **measured** dry mass, water and soluble carbon
  to a standing donor and updates its tissue, cells and shed totals. A
  minimum mass of supporting tissue stays attached. A loose item instead
  supplies edible dry matter and water, retaining its salt and husk.
  Loose dry matter includes the embryo's soluble reserve. The loose item
  model has no independent carbon field. Its radius and drag area shrink
  at constant density. The new root enters ordinary water competition on
  the following plant tick. A [growing shoot](JUVENILE_GROWTH.md) can
  eventually bear a seed head, flowers, coconuts or a cone of its own.

## Competition and gaps

On a due tick, `advanceCanopy` projects neighbouring live crowns onto
two planes, one for direct sun and one for the diffuse sky. It sorts these
projections spatially and tests nearby crowns at the centre and four sides
of each receiver. A neighbour contributes only above the receiving layer,
52% of stem height. Its Gaussian optical depth uses leaf area per projected
crown area. The tree's own leaves still shade one another in the leaf solver.
An opening to one side gives a horizontal light gradient. Moving leaves
sample it at half length, changing heating, carbon fixation and transpiration.
Fractured crowns contribute their remaining leaves. Fallen trees leave an
opening on the next refresh. Only active biological slots enter the model.

| Species | Light threshold | Years in deep shade | Dead stem retention in years |
| --- | ---: | ---: | ---: |
| Dune grass | 32% | 0.42 | 0.35 |
| Beach shrub | 9% | 2.8 | 1.2 |
| Coconut palm | 18% | 1.6 | 2.5 |
| Coastal pine | 24% | 2.0 | 4.5 |
| River sedge | 23% | 0.70 | 0.45 |

These are tunable game assumptions. A species with a lower light threshold
establishes more easily under cover. Below that fraction of open light a
living plant accumulates suppression, fastest in complete shade. Recovery
reaches two units per year at 1.7 times the threshold. Night pauses the
light response. One full unit commits a stem to dieback on the following
plant step, flushing pending work and shedding the remaining leaves.
The competition and dead stem clocks use elapsed seconds multiplied by
`foliage.growth`, with 365.25 days per year. Ordinary water fluxes, age
and the 30-day juvenile limit still use elapsed plant time.

A paid seed can reclaim the nearest eligible dead stem within 4 m, even at
the population cap. Felled stems and stems with loose organs or branches
still pointing to them stay reserved. A reclaimed slot retains the seed,
species and coordinates of the original site. This keeps a promoted tree
out of the distant instance draw after a region reload. Per-slot cumulative
exports in kg record leaf carbon and water lost to suppression and the
eventual dead stem residue. Leaf shedding is also visible in the ordinary
plant exchange for that step. Count a given loss only once. These exports
do not fertilize the soil or simulate decomposition.

## Limits and replay

The default `SuccessionLimits` checks every 300 plant ticks, or 15 s. At
most 12 candidate organs receive expensive site probes and at most one
shoot is returned on a due tick. The global limit counts 384 biological
slots, including stumps. The juvenile limit is 32 living plants younger
than 30 days. A 4 m neighbourhood may hold up to 14 living plants. Scale
the species spacing with `spacingScale`. Set `intervalTicks=0` to disable
natural recruitment.

A deterministic draw keyed by tick, source seed and organ selects the
candidates and release direction. The establishment probability integrates
a rate over the sampling interval. The rates and species parameters are
game-scale approximations. An unsuccessful opportunity leaves the seed
with the donor. There is no separate dormant seed bank, long-term weather
history or airborne collision solver. The plant checkpoint already stores
the numbered tick and donor tissues. Restore loose bodies with their
existing motion and inventory checkpoint. Use the same limits and climate
for deterministic continuation.

## CPU verification

```sh
c++ -std=c++20 -O2 -Isrc tests/succession.cpp \
  src/physics/engine/{succession,foliage,ecology,shorebird,scene_motion,rigid_dem}.cpp \
  -pthread -o /tmp/tideline-succession
/tmp/tideline-succession
```

Run `python3 tests/run_features.py stand_competition` for three accelerated
years, directional exposure, gap recovery, deferred work, repeated turnover,
archive migration, forest restoration and refresh timings at 384 and 4,096
crowns. The append-only tests cover all five species, reversed wind, settled and depleted
fruit, water and carbon accounting, first root uptake, salt and freshwater
aquifers, canopy shade, wind shelter, density limits and checkpoint replay.
