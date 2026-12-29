# Planetary drainage

[`PlanetDrainage`](../src/world/drainage.h) connects inland catchments to the coast of a
seeded [planet](../src/physics/engine/planet.h). It runs entirely on the CPU. A
streamed sector can query the same catchment when a player returns or arrives from
another direction.

## Visiting a river mouth

```cpp
#include "world/drainage.h"

auto graph = tl::planetDrainage(planet);
if (graph) {
    int cell = graph->cellAt(latitude, longitude);
    auto shore = graph->refineMouth(planet, cell);
    if (shore.cell < 0) {
        // A point in the sea has no unique upstream basin.
        auto nearby = graph->coast(latitude, longitude, 1.0);
        shore = graph->refineMouth(planet, nearby.cell);
    }
    if (shore.cell >= 0) {
        // Use shore.position.latDeg and .lonDeg for the local coast generator.
        // shore.dischargeM3s is the mean freshwater flow of the entire basin.
    }
}
```

The graph contains `6 * side * side` cells. A process-wide cache holds the two most
recent resolutions and serialized planet configurations. Independently initialized
planets with identical parameters and datum share the same immutable graph.
Changing a seed, climate, sea level or resolution changes the cache key. A cold
build for one key can run alongside queries for another.

* `cellAt` accepts geodetic degrees and wraps longitude. `trace` returns the cell
  sequence through the first ocean cell, or ends in a closed basin. `Cell::outlet`
  identifies the final contributing land cell.
* `coast` searches approximate outlets, including dry ones at the default threshold.
  `river` searches flowing reaches and projects onto the nearest great-circle
  segment. Both take an optional minimum discharge in m³/s and return
  `cell == -1` if no candidate qualifies. Distances and forward bearings use the
  authalic sphere. The river surface interpolates spill elevations and ends at
  the interpolated shore.
* `refineMouth` accepts any contributing land cell. It takes 16 intervals along
  the last land-to-sea reach, then bisects the first resolved crossing to a
  bracket at most 1 cm wide on the planet terrain. The returned coordinates lie
  on the land side. Islands narrower than the sampling interval can be missed.
  This refines a shore crossing. The drainage area and discharge remain those of
  the coarse catchment.
* `Cell::runoffMyr` is the positive local yield in m/year. A mouth or river's
  `runoffMyr` is discharge times seconds/year divided by the upstream area.
  Use the total discharge once at a boundary. Repeating that flow across every
  coastal cell, or adding local rain already included in it, counts water twice.

## Terrain and flow

The grid uses an equiangular cube projected onto the WGS84 equal-area sphere.
Latitude uses the planet's [authalic transformation](https://pubs.usgs.gov/publication/pp1395).
Integrating the cube projection over each cell gives its area in m². Cells share
integer vertex addresses across faces, so the two poles and the longitude seam
have the same neighbor rules as other terrain. A corner cell has seven neighbors,
all others have eight.

A [Priority-Flood](https://arxiv.org/abs/1511.04463) starts at the ocean and finds
the lowest spill elevation for each depression. Each land cell drains to the
steepest lower neighbor on this surface. Level cells follow an earlier flood
parent, which keeps lakes level and prevents cycles. On a completely land-covered
world the lowest cell is a closed terminal. A reverse traversal accumulates
catchment area, [Strahler order](https://www.usgs.gov/media/images/streamorder)
and freshwater discharge. Ocean cells report the sum of their incoming rivers.
The channel order describes potential drainage even during drought.

## Water budget

Each land cell samples annual precipitation P, monthly temperatures and reference
evapotranspiration PET from `PlanetTerrain::climateSummary`. A
[Budyko water balance](https://research.fs.usda.gov/download/treesearch/62918.pdf#page=3)
estimates actual evapotranspiration E in m/year using the aridity ratio φ = PET / P.

```text
E / P = sqrt(φ tanh(1 / φ) (1 − exp(−φ)))
```

E is zero for zero P or PET and bounded by both on dry land. A thawed lake uses
the planet's open-water evaporation demand up to the sum of rainfall and incoming
flow. If every monthly temperature stays at or below freezing, local surplus
accrues to the ice budget. This annual accounting omits glacier motion and seasonal
snowmelt timing. Rates use the planet's 365.25-day year.

```text
precipitation = evaporation + ice accumulation + closed storage + coastal discharge
```

`budget()` reports these terms and the residual in m³/s. The steady estimate
assumes filled depressions. `route` is a separate event calculation for already
generated net runoff in m³ per cell. Pass an empty storage vector on the first
call and keep it between calls. Each cell stores water up to
`Cell::lakeCapacityM3()` and sends overflow to its receiver. The terminal on
an ocean-free world stores all inflow. Output volumes follow `mouths()` order.
Invalid sizes, negative or nonfinite values, ocean sources and overfilled storage
leave both outputs intact.

```text
initial storage + net runoff = final storage + exported volumes
```

Events assume instantaneous transit and individual depression storage. They omit
horizontal equilibration within partially filled lakes, channel travel times,
evaporation during transit and local coastal hydraulics. Use the local water
solver for tides, depth, salinity and mixing.

## Scale and verification

Default `side = 32` gives a representative linear spacing of about 288 km.
Individual channel positions and peak flows depend strongly on resolution.
On the development CPU, one optimized single-thread run with world seed 1337
gave the following estimates. Cold build time excludes planet construction.

| Side | Cells | Cold CPU time | Outlet query | River query | Event | Freshwater export |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 1,536 | 141 ms | 1.2 µs | 17 µs | 7 µs | 1.833 million m³/s |
| 32 | 6,144 | 504 ms | 4.7 µs | 82 µs | 36 µs | 1.827 million m³/s |
| 64 | 24,576 | 2.19 s | 14 µs | 511 µs | 724 µs | 1.829 million m³/s |
| 128 | 98,304 | 8.34 s | 49 µs | 2.95 ms | 2.68 ms | 1.798 million m³/s |

The allowed side range is 4–128. Select larger graphs during loading. Cached
lookups took under 1 µs in the default test. The graph has no external library,
renderer or shader dependency.

```sh
g++ -std=c++20 -O2 -Isrc tests/drainage.cpp src/world/drainage.cpp \
    src/physics/engine/planet.cpp -o /tmp/tideline-drainage
/tmp/tideline-drainage
```

The test independently checks shared corners, every receiver, catchments and
cell water balances. It also covers poles, date-line crossings, shoreline travel,
repeated runoff events, invalid event inputs, cache eviction, a dry climate,
a flooded planet and a land-only planet.
