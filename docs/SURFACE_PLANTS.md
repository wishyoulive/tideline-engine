# Vegetation along surface routes

`surfacePlants` returns the initial grass, shrub, palm and pine placements in
a 105 m radius around a [surface frame](SURFACE_ROUTE.md). It uses the
metre-scale [heightfield](SURFACE_RELIEF.md), the planet's seasonal climate
and soil, and the current rock footprints. The tidal shore and inland ground
use the same habitat rules. The existing cellular growth model builds each
plant from its seed and age. Along inland channels a separate bank sampler
adds [river sedge](RIVER_SEDGE.md) within the same live plant budget.

## Keeping a stand in place

The sampler jitters one point per 4 m cube in Earth-centred coordinates
and retains points in a 3 m thick shell around the ellipsoid. Radial
projection gives each candidate a fixed geographic location. The stem's
orientation starts as a tangent vector there. Projecting the point and
direction into the current frame keeps the same crown facing the same
direction through a chart rotation, a pole or the date line.

One draw determines species from habitat weights. A separate draw divided
by total suitability determines the density at which the plant appears.
Taller neighbours require more space. Sites compete with every earlier
candidate within the relevant separation, even those already blocked by
a third plant. That makes the competition local. A 5 m border contains
every relevant neighbour of a visible plant. A bucket grid bounds the
search. The CPU returns surviving sites in increasing order of the density
threshold, so lowering the cap or density retains a prefix of the same
stand on unchanged ground.

The 32-bit seed packs each source index modulo 64, plus bits from the
world-seeded cell hash, before scrambling. Each axis spans fewer than 64
cells in a window including its border. This makes the local seeds unique.
They can repeat across distant regions. The region remains part of the
save identity.

## Habitat and growth

- The sampler caches up to eight Earth-fixed kilometre cells. Soil depth
  times the difference between field capacity and wilting point estimates
  plant-available water storage.
- Warmest-month temperature, annual rain and the ratio of precipitation
  to potential evapotranspiration control establishment. Cold winters limit
  palms. Short summers and persistent heat limit pines. Grass is favoured
  in open patches. Correlated variation at 8 m and 29 m gives neighbouring
  plants shared site preferences.
- A salt exposure proxy suppresses woody growth just above sea level.
  Ground below 8 cm and ground too steep for the species are excluded.
  Boulders reserve space for roots.
- Pass a copy of the initial weather to get a growing-season temperature
  and root moisture estimate. This lets a stand develop through summers
  where the annual mean is below freezing. The live simulation supplies
  subsequent weather, competition, injury and water uptake.

These are habitat heuristics for the four upland plant forms. The sampled
counts depend on detail and memory budgets. The model has no floristic
inventory or calibrated stems-per-hectare target. A changed rock footprint,
threshold crossing on the interpolated bed, or a restrictive cap in a
different window can change which sites survive. Live state belongs to
the regional archive.

## Verification

Run `python3 tests/run_features.py --jobs 1 surface_plants`. Tests compare
rotated neighbours, match plant seeds and headings, check a warm exposed
polar shelf and its dry counterpart, and initialize the real tissue model.
The following are example results for seed 1337 in the fixed test patches
without boulders. The cap is 2,048. Timings cover one scatter and one
initialization on an i7-7700 using GCC at `-O2`. They exclude building the
planet, generating the heightfield, rendering and per-frame updates.

| Location | Density | Plants | Palms | Pines | Cells | Nodes | Scatter | Tissue |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Equator, 15° W | 1 | 307 | 99 | 0 | 108,333 | 20,337 | 1.59 ms | 23.85 ms |
| 15° S, 15° E | 1 | 313 | 12 | 0 | 94,218 | 17,786 | 2.10 ms | 15.11 ms |
| 45° N, 30° W | 0.25 | 71 | 0 | 25 | 35,923 | 6,698 | 2.43 ms | 3.98 ms |
| 45° N, 30° W | 1 | 299 | 0 | 74 | 139,909 | 26,137 | 1.80 ms | 20.77 ms |
| 45° N, 30° W | 3 | 859 | 0 | 203 | 406,642 | 75,996 | 1.94 ms | 77.46 ms |
| 60° S, 180° | 1 | 263 | 0 | 0 | 67,147 | 12,720 | 2.01 ms | 8.55 ms |
| 25° S, 45° W | 1 | 7 | 0 | 0 | 1,050 | 203 | 1.96 ms | 0.20 ms |
