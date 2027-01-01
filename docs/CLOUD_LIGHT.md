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
and 0.995 for ice. It mixes their asymmetry factors by scattering cross
section. Suspended droplets use the [size-dependent table](#droplet-sizes),
precipitation uses 0.85 and ice uses 0.80. For a mixture with asymmetry `g` it folds a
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

## Droplet sizes

When the number of activated droplets falls at fixed water content, each
droplet grows. Both extinction and angular scattering change. The weather
solver supplies a domain effective radius from the ratio of liquid path
to optical depth. The [phase table](../src/physics/engine/droplet_phase.cpp)
uses the same gamma distribution as the weather microphysics. For shape
`ν = 10`, the radius scale is `r_eff / (ν + 2)`.

At startup the [Mie solver](../src/physics/engine/spectral_rt.cpp) evaluates
128 logarithmic radius bins between 0.125 and 256 µm in air, at 615, 550
and 465 nm. Each bin contributes its scattering cross section and complex
angular amplitudes to 25 distributions spanning effective radii of 1–64 µm.
Each colour uses its own water and air refractive indices. The lookup
interpolates 256 angles and the logarithm of the effective radius. The
100 KiB texture is shared by the sky, planar mirror and aerial views.

The table truncates the narrow forward peak to retain `1 − g²` of each
band's power. It normalizes this remainder with the solid angles of
linearly interpolated samples. This preserves the shape of the wider
scattering features, including enhanced returns near the antisolar
direction. The directly illuminated liquid contribution needs one lookup
per ray. The grid solve uses the mean of the original asymmetry factors
for the three wavelengths. Liquid content and phase fractions vary by
cell. The size distribution is shared across the patch.

Set `weather.dropletPhase 0` to compare with the two-lobe model and fixed
liquid asymmetry of 0.85. Both modes use the live extinction. The
`droplet_phase` CPU test checks the scalar and vectorized Mie recurrences,
normalization and an independent 320-radius quadrature. On an i7-7700,
grouping 16 angles per recurrence reduced median table construction time
from 220 to 97 ms over three builds of the table. Each process generates
the table once, overlapping the other startup work unless `sim.workers 1`.

The visible-band calculation approximates unpolarised scattering by
spherical droplets. It cannot resolve a subpixel diffraction pattern,
and neither the liquid table nor its gamma distribution models ice habits.

## Rendering and limits

Whenever the weather, light direction or sweep setting changes, the CPU
stores the total diffuse radiance integrated over direction and its first
angular moment. A second 8 KiB texture region carries these four values
per cell. The [view integration](../shaders/cloud_transport.slang)
reconstructs the outgoing source from those moments. It adds direct
illumination through the detailed cloud edge separately. The optical share
of local cells determines the crossfade into the distant procedural deck.
The direct solar disc still uses the fine transmittance along the view ray.

With [regional weather](REGIONAL_WEATHER.md), two workers can solve local
and regional lighting independently while the catchment advances. The
shared 8 × 8 × 32 image contains four contiguous 8³ blocks of RGBA32F.
The first two store local extinction and diffuse moments. The last two
store their regional counterparts. The regional grid has no vertical
velocity solve so the fourth extinction channel carries the mean direct
beam. It lets distant cells use the transport solution for both direct
and diffuse light. Each grid reports a separate budget.

This is an angular approximation on a coarse, open grid. Diffuse light
from outside the grid, ground reflection, sky light, the high ice veil
and subcell variations use separate estimates. The flux diagnostic covers
the grid solve only. Weather heating retains the atmosphere's spectral
column model. The visual estimate adds no heat or water to that budget.

The CPU test compares the local moment solve to individual collisions,
checks axial absorption, symmetry, mixed media and determinism. In the
Vulkan test above the 16-sweep budget left 1.305% pending versus 45.62%
after one sweep. The reference crossed 0.05% after 32 sweeps. Mean absolute
display RGB error fell from 0.13588 to 0.00724 on a 0–1 scale on the RX 640.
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
