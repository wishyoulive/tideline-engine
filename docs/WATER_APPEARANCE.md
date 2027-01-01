# Waves, foam and surface light

## What drives the image

The ocean mesh uses the same displaced spectrum as the coastal inlet. The wet cells of the shallow-water solver take over across an 18 m overlap. The vertex shader takes surface slopes from the combined bed elevation and water depth. It omits dry neighbours when differentiating elevation, so a bank cannot pull a wave up its side.

Between mesh vertices, twelve directional packets supply shorter gravity and capillary waves. Their carriers advance at phase speed. Their envelopes travel at group speed and sample two independent channels of the existing tileable noise texture. The wind direction rotates the basis. Each band is filtered over the projected pixel, which is much longer in the view direction at grazing angles. As the waves lose screen coverage, their slope variance broadens the reflection lobe.

The offshore breaking estimate comes from the vertical acceleration of the displaced spectrum and the four longest packets. It uses the second harmonic, quadrature and variance of those same waves to locate unloading crests and estimate the age of trailing foam. Wind gives the mean area limit for distant, unresolved crests. Setting `ocean.foam` to zero clears this offshore contribution.

## Air in the coastal solver

The coast transports thick surface air `Ft`, floating raft air `Fr`, submerged gas `Gb` and two bubble counts. Gas is a volume per surface area in metres. Age and the material coordinate belong to the surface gas. The solver moves their first moments with `Ft + Fr` and divides by the arriving surface inventory. A label crossing a face also changes its coordinate origin by one cell. This lets the visible pattern translate in uniform flow and mix at convergences. New and rising gas starts with zero displacement and age.

The CPU sweep evaluates each interior face once for all quantities. It reuses one 64 KiB row on a 1024 × 640 grid. A transport substep only visits the occupied rows and the one additional row reachable on each side. The sum of the largest speed on each axis sets the number of subdivisions. Beyond the 64-substep safety cap, the solver limits travel to keep inventories positive.

The wind term uses the excess wind-driven area only where a local breaker has enough depth and speed to entrain air. A 3 mm gas layer turning over in 0.5 s sets its volume-flux scale. This is an empirical source. A motionless surface has zero wind entrainment, even with a large specified wind speed and wind stress disabled.

| Control | Effect |
| --- | --- |
| `wind.speed`, `wind.fetch`, `wind.angle` | Wind-sea spectrum, roughness and potential whitecap area |
| `ocean.swell`, `ocean.choppiness` | Large-wave amplitude, crest shape and packet strength |
| `ocean.roughness` | Width of the unresolved reflection lobe |
| `swash.foam.population` | Use gas and bubble counts at 1, or scalar tracer coverage at 0 |
| `swash.foamGen`, `swash.foam.C_wind` | Total coastal source switch and wind contribution |
| `swash.foam.advMax`, `swash.foam.ageMax` | Limits on material displacement in metres and mean age in seconds |
| `debug.view` | 3 shows the offshore mask and combined coverage. Views 25–27 inspect population, radii and material labels. |

## Light transport and limits

Both the thin shore sheet and the ocean use the shared water optics. The fragment shader attenuates the light path to the bed and the refracted path back to the observer. Suspended sediment increases extinction. A refracted ray intersects a local bed tangent. The curvature of five travelling packets changes the concentration of the direct solar beam. [Coastal optics](COAST_OPTICS.md) describes the footprint, slant paths, spectral dispersion and regression checks. Surface reflections combine sky, a planar reflection and a masked solar glint. Dry, transparent ocean fragments leave depth untouched for the later sky pass.

The foam shader derives radius from gas and count. A two-stream slab gives the reflected and transmitted light for the locally covered fraction. The material labels guide connected patches and smaller packed films, with details filtered out as the projected pixel grows. Entrained bubbles also scatter light below the surface.

This remains a height-field model. It cannot overturn a plunging crest or resolve individual bubble trajectories. Offshore age is estimated from wave phase. Only the coastal solver stores and transports foam between steps. The optical model uses three colour bands, a local bed plane and empirical scattering and packing parameters. See [Coastal optics](COAST_OPTICS.md) for the underwater camera path.

## Verification

Build the native application with `python3 build.py`. The first command below runs CPU tests. The remaining commands exercise Vulkan. The image checks require NumPy.

```sh
python3 tests/run_physics.py foam_transport foam_population fluid_grid coastal
python3 tests/water_appearance.py --out shots/water
python3 tests/coast_optics.py
python3 tests/seam_fuzz.py --count 4
python3 tests/run_swash_tests.py --skip-build --only T0,T10,T12
```

The closed-grid tests check total air, bubble count, age and displacement. They include a patch that crosses 4.2 cells in one input step and compare a breaking source at two time steps. The native appearance test compares clear, fresh, aged, large-bubble and submerged-gas captures with the same camera. It also checks the finite bathymetry boundary, the offshore mask and two wind-only controls.

In a 20 m/s wind test with no surface stress, a level basin previously reported 11,520.47 m² of foam after four warmup steps. The updated solver reported 0 m² there and 33.19 m² in the moving channel. These values are the integrated solver tracer reported by `--dump-sim`. For the separate offshore camera in the test, the fraction of red mask pixels above 0.2 fell from 71.0% to 10.6%.

## Isolated GPU measurements

These paired captures compare revision `947d4b0` with the water changes applied in isolation, using the same AMD Radeon RX 640, RADV, seed 1337 and 960 × 540 output. Times are medians of Vulkan timestamps in milliseconds, excluding the first rendered frame. The main pass includes all visible scene geometry. Total GPU time includes simulation, reflections and post-processing. Other scene changes, devices and resolutions can give different results.

| Camera | Main before | Main after | GPU total before | GPU total after |
| --- | ---: | ---: | ---: | ---: |
| Open water | 7.410 | 5.800 | 14.925 | 13.320 |
| Low storm view | 9.740 | 8.565 | 17.315 | 16.015 |
| Aerial storm | 12.570 | 11.115 | 20.250 | 18.700 |
| Injected foam | 9.075 | 7.645 | 17.645 | 16.255 |
| Close bubble film | 5.780 | 4.720 | 13.050 | 12.020 |

Run the same views from the repository root after building. The last two use an injected test inventory for repeatable comparisons.

```sh
storm='set wind.speed 16; set wind.angle 0.45; set ocean.swell 2.2; set sky.clouds 0.32'
foam='set swash.foam.initFt 0.0008; set swash.foam.initFr 0.0001; set swash.foam.initGb 0.0002; set swash.foamGen 0'
build/tideline --seed 1337 --width 960 --height 540 --preset 3 --camera -7 3.5 -165 0 -12 --warmup 4 --bench 20 --exec 'set wind.speed 9; set sky.clouds 0.24' --shot open.png
build/tideline --seed 1337 --width 960 --height 540 --preset 2 --camera 5 0.82 -92 15 -5 --warmup 12 --bench 10 --exec "$storm" --shot low.png
build/tideline --seed 1337 --width 960 --height 540 --preset 3 --camera 0 150 -85 -3 -75 --warmup 30 --bench 6 --exec "$storm" --shot windy.png
build/tideline --seed 1337 --width 960 --height 540 --preset 2 --camera 3 1.2 -12 -65 -24 --warmup 3 --bench 12 --exec "$foam" --shot foam.png
build/tideline --seed 1337 --width 960 --height 540 --preset 3 --camera 1 1.15 -12 0 -83 --warmup 4 --bench 10 --exec "$foam" --shot bubbles.png
```
