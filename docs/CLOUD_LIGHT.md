# Light scattered through the weather grid

Sunlight reaches a shaded cloud from the sunlit cells around it. The
[live atmosphere](LIVE_CLOUDS.md) now supplies a second field for this
diffuse light. The sky, mirror and camera above the cloud deck use the
same field. To compare with local lighting, change `weather.lightSweeps`
to zero in the console or the F1 Water & Sky panel.

```sh
build/tideline --live --seed 1337 --preset 1 --warmup 0 --width 1152 --height 648 \
  --camera 0 560 0 39 52 --shot light.png \
  --exec "set perf.breakdown 1; set sky.clouds 0.62; set sun.azimuth -30; set sun.elevation 43"
python3 tests/run_features.py cloud_light
python3 tests/cloud_light.py --output light-check
```

## What a sweep does

The [transport solver](../src/physics/engine/cloud_light.cpp) follows one
parallel solar beam through 512 cells, each 1 km × 375 m × 1 km. A unit
irradiance enters each face in proportion to its projected area. Each cell
integrates attenuation along the mean chord, volume divided by projected
area. Downstream cells receive the transmitted flux through their shared
faces. All outer faces let escaping radiation leave the grid.

The solver uses single-scattering albedo 0.999 for liquid and precipitation
and 0.995 for ice. It mixes their asymmetry factors (0.85 and 0.80) by
scattering cross section. For a mixture with asymmetry `g` it folds a
forward fraction `g²` into transmission, preserving absorption and the
transport cross section. The remaining angular law is a nonnegative
second-order expansion with asymmetry `g / (1 + g)`.

Each diffuse sweep transports light in 14 directions. Each of the six
axis directions has weight 1/15 and each of the eight body diagonals has
weight 3/40. The weights sum to one. The solver integrates repeated
collisions inside a cell by solving for the angular moments of the
returning light. Successive sweeps carry scattered light between cells.
The solution stops below 0.05% residual incident flux or at the requested
limit, 16 by default and 64 at most. The `[cloud-light]` headless diagnostic
reports direct and diffuse escape, absorption, pending energy and closure
error, all relative to incident flux. Pending energy includes the next
order of scattering, so a small closure error alone cannot show convergence.

## Rendering and limits

Whenever the weather, light direction or sweep setting changes, the CPU
stores the total diffuse radiance integrated over direction and its first
angular moment. A second 8 KiB texture region carries these four values
per cell. The [view integration](../shaders/cloud_transport.slang)
reconstructs the outgoing source from those moments. It adds direct
illumination through the detailed cloud edge separately. The optical share
of local cells determines the crossfade into the distant procedural deck.
The direct solar disc still uses the fine transmittance along the view ray.

This is an angular approximation on a coarse, open grid. Diffuse light
from outside the grid, ground reflection, sky light, the high ice veil
and subcell variations use separate estimates. The flux diagnostic covers
the grid solve only. Weather heating retains the atmosphere's spectral
column model. The visual estimate adds no heat or water to that budget.

The CPU test compares the local moment solve to individual collisions,
checks axial absorption, symmetry, mixed media and determinism. In the
Vulkan test above the 16-sweep budget left 1.385% pending versus 45.70%
after one sweep. The reference crossed 0.05% after 33 sweeps. Mean absolute
display RGB error fell from 0.13454 to 0.00778 on a 0–1 scale on the RX 640.
Manual weather, zero volume and zero sunlight each produced identical
images with the solver enabled and disabled.

## Cost of the CPU solve

Only cells with extinction store scattering coefficients and moments.
Clear cells still transmit light and receive diffuse illumination. During
each sweep, a single horizontal plane stores the outgoing intensity needed
by the next layer. Axial rays update only the nonzero components.

| Cells with extinction | Sweeps | Original | Sparse storage | Temporary allocation |
| --- | ---: | ---: | ---: | ---: |
| 512 | 16 | 2.032 ms | 1.619 ms | 205,312 B |
| 175 | 16 | 2.022 ms | 0.860 ms | 83,992 B |
| 47 | 16 | 2.028 ms | 0.558 ms | 37,912 B |
| 47, default tolerance | 4 | 0.528 ms | 0.145 ms | 37,912 B |

These are medians of 15 alternating blocks of four solves on one i7-7700
core, GCC 14.2 at `-O2`. The original solve in `e321e60` allocated 208,896
bytes in every case. The 175-cell case is the seeded fixture in
`tests/cloud_light.cpp`. The measured work runs on weather updates or
changes to the sun or the selected lighting model. It excludes GPU time.
