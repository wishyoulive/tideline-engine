# Sand from the shore simulation

The terrain shader reads the same sediment map and live beach state as the coastal solver.
A patch of dry sand exposes rough grains. Recurring swash wets the pores, removes fines
and leaves a coarser surface. A footprint packs the bed, flattens ripples and pushes up a
looser rim. Where a connected water film develops, the same grains show through a smoother
reflection. The moving swash sheet above that film uses the shared water shader.

## Inspect a patch

Build the engine, then run these examples from the repository root. Use
`build/tideline.exe` on Windows. The three cameras look at the grain scale, the
capillary fringe and a grazing view of the beach.

```sh
build/tideline --seed 1337 --width 1280 --height 720 --warmup 4 --shot grain.png \
  --camera 0 0.568 19 0 -66 \
  --exec "set sun.elevation 32; set sun.azimuth -70; set sky.clouds 0"

build/tideline --seed 1337 --width 1280 --height 720 --warmup 4 --shot wet.png \
  --camera 4.3 0.46 12 0 -72 \
  --exec "set sun.elevation 32; set sun.azimuth -70; set sky.clouds 0"

build/tideline --seed 1337 --width 1280 --height 720 --warmup 4 --shot low.png \
  --camera 0 0.76 18 0 -15 \
  --exec "set sun.elevation 11; set sun.azimuth -35; set sky.clouds 0"

python3 tests/sand_visual.py
python3 tests/sand_grains.py
```

The tests measure changes in local contrast and mean luminance with viewing distance,
compare an ordinary image with a supersampled reference and measure shimmer during a
10 µm camera movement. They also check the darkening of a wet patch and turn the wind
through a quarter turn with and without ripples.

The grain test requires NumPy. After a Linux headless build, run
`python3 tests/sand_grains.py --materials --out build/grains` to link the native Vulkan
probe. It changes one physical input at a time on a flat patch. The captures isolate
nearby granite and basalt, then the effect of pore permeability on a dry and a wet bed.
The probe also reads individual particle positions from the checkpoint and checks
that they originate only on the dry, mobile strip.

| Control | What to look for |
| --- | --- |
| `sand.wetness` | Set to zero for a dry optical reference. The water solver keeps running. |
| `sand.ripples` | Scale sub-grid ripple slopes and crest sorting. Zero isolates grain normals. |
| `particles.dustDensity` | Scale the launch rate of windblown sand. Zero parks both sand populations. |
| `wind.angle`, `wind.speed` | Direction in radians from +Z and the wind speed in m/s. |
| `shore.capillary` | Height of the damp fringe above sea level in metres. |
| `weather.precipitation`, `weather.airTempC` | Incoming water can wet, glaze or cover the bed with snow. |
| `debug.view 1`, `debug.view 2` | Sheet coverage, pore wetness and reflection weight in RGB, or the bed normal. |
| `debug.view 20`, `debug.view 21` | Wetness, bed displacement and armouring, or the unfiltered material map. |

## How it works

* Mean reflectance, wet darkening and the proportion of quartz, feldspar, mica and mafic
  grains come from the material table. The median diameter is interpolated in log space
  between material cells. The reference beach has 0.25 mm sand, 0.18 mm dune sand and
  18 mm gravel. Erosion and armouring enrich the exposed coarse fraction. Deposition
  buries it. The gradient of the evolving bed is calculated from the same four
  texels that give its interpolated displacement.
* Fixed grain sites and a sorted tail of lithic and shell fragments follow the world seed.
  Integer lattice offsets carry them across 128 m planet sectors without accumulating
  large world coordinates in floating point. The sector arithmetic wraps modulo 2³².
  Median grain size and sorting in phi units vary the radii on two independently
  rotated grids. The mineral colours are normalized against the local mixture.
  Exposed rock chips on a gravel fringe inherit the reflectance and mineral mix of
  a neighbouring outcrop within one or two cells. Gravel supplies the fallback.
  Fragment shape, contact shading and polish share the same site. For resolved chips,
  a bounded eye ray through a rounded cap shifts the visible facets. Burial shrinks
  the cap. A small shadow points away from the sun and weakens in diffuse light.
  At smaller projected sizes a filtered estimate of the aggregate colour and slope
  variance replaces the visible facets. Adjacent detail levels interpolate over
  world-space samples. The optical detail adds no geometry or collision bodies.
* Ripple trains have approximately 16.5 cm spacing and an oblique secondary component.
  Their strength depends on the wind friction velocity, sediment size, packing and water.
  Wind redistributes the amplitude of stationary wave trains. Pixel derivatives filter
  each harmonic along its propagation direction. The sub-grid crest pattern is an
  instantaneous model. Persistent transport and bed height live on the coarser
  simulation grid.
* Both the ripples and airborne grains use air friction velocity
  `sqrt(swash.wind.drag) × wind.speed`, with the same drag floor and grain-size
  threshold as the shore solver. A 7 m/s wind at drag 0.0012 gives 0.242 m/s
  against 0.18 m/s for dry 0.25 mm sand. The emitter samples the live shore
  wetness, elevation change and exact material flags. Water, rock, gravel and
  wetness ≥ 0.18 prevent launch. Gravity and diameter-dependent drag govern
  the short flights. These particles sample transport visually and carry
  no independent mass in the sediment budget.
* A capillary bundle estimate gives the pore throat radius `r = sqrt(8k/φ)` from
  permeability `k` in m² and porosity `φ`. Compaction narrows the throat. As
  hydrostatic pressure across the capillary fringe grows relative to `2γ/r`,
  the surface needs higher saturation to form a reflective film. The optical
  transition uses water surface tension `γ = 0.072 N/m`. Stored water stays
  on the shore grid.
* The dry matrix and wet film use a GGX lobe with dielectric Fresnel reflectance. The
  film smooths unresolved slopes. The visible refractive index uses a linear
  approximation for dissolved salt up to 70 g/kg. Solid salt from the catchment
  lightens exposed pores. Its optical coverage is estimated from a characteristic
  1 µm coat, equivalent to roughly 2.16 g/m². These are shading approximations.
* The shader skips bubble population reads on dry, unstranded cells, evaluates
  only resolved grain scales and calculates grass or cliff shading only where
  the corresponding material has positive coverage.

Implementation is in [terrain.slang](../shaders/terrain.slang) and
[sand.slang](../shaders/sand.slang). The [material table](../src/world/rock_gen.cpp),
[GPU bed update](../shaders/coast_gpu_shore.slang) and
[catchment](../src/physics/engine/hydrology.h) supply the physical inputs.

## Reference measurements

On an RX 640 with RADV, the 960×540 grain test measured a mean change of
0.26/255 after a 10 µm camera translation. The 1920×1080 reference, averaged
in 2×2 blocks, differed by 1.62/255 in the mean. Changing only the adjacent
rock from granite to basalt reduced the mean exposed gravel RGB by 11.64/255.
Changing permeability from 10⁻¹¹ to 10⁻⁸ m² left dry pixels identical and
changed the wet patch by 1.28/255 on average.

For the same seed 1337, a 24-frame GPU timing run at 960×540 with four settling
frames and a 60 Hz simulation step measured 16.28 to 16.33 ms for preset 2,
9.76 to 9.81 ms for the low view and 8.22 to 8.45 ms for the full-screen
grain view. The two sand views used a 7 m/s wind and clear skies. These are
single-machine medians. The largest change occurs when the camera resolves
individual grains across the whole frame.
