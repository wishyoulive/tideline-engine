# Natural regeneration on the shore

A living seed head or a stranded fruit can supply a one-day seedling. The
simulation uses the existing plant clock, organ tissues, weather, terrain,
catchment and loose bodies. It creates no invisible stock of seeds.

## Calling the solver

Call `requestSeedling` once per 20 Hz plant tick, after plant physiology and
any `RootWater::settle` call. The grid origin is the lower corner in metres.
A default `SeedHabitat{}` uses the scene queries and weather without a grid.

```cpp
using namespace tl::phys::fol;
SeedHabitat habitat{&catchment, x0, z0};
if (auto recruit=requestSeedling(foliage, weather, habitat)) {
    insertPlant(foliage, std::move(recruit->plant));
}
```

The renderer calls this function when growth and `ecology.succession` are
enabled. Insertion keeps the body, crab, fallen limb and work references
aligned, including when planting manually. Set `ecology.seedInterval` in
seconds, `ecology.plantLimit` for the total and `ecology.youngLimit` for
juveniles. Refresh the snapshot, mesh topology and any per-plant input arrays
before their next use. A successful request **has already transferred the
donor stores**. Insert the returned plant exactly once. Failure changes no
donor, body or catchment state.

The result identifies the source plant and node. Its `item` field is a
detached body index or `UINT32_MAX` for a standing organ. `sampleSeedSite`
exposes the same site measurements and suitability without committing a
transfer. Salinity is in g/kg, temperature in °C and lengths in metres.

## From release to emergence

* A grass head or pine cone needs living, mature tissue. The shrub's mature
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
  snow and inundation. Near-surface moisture combines the soil reservoir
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
  the following plant tick.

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

The tests cover all four species, reversed wind, settled and depleted
fruit, water and carbon accounting, first root uptake, salt and freshwater
aquifers, canopy shade, wind shelter, density limits and checkpoint replay.
