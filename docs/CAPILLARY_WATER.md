# Short waves and reflected sunlight

On a sheltered coast the water height can change by only a few millimetres
while the slope still breaks a cloud reflection into moving fragments.
Tideline tracks the two scales separately.

## Where the slope comes from

The [wave spectrum](WATER_APPEARANCE.md) partitions waves at a deep-water
wavelength of 6 m. The longer components drive displacement and the coastal
inlet. The shorter components affect the offshore surface normal. The
shallow-water solver takes over the height and velocity inside the coast.

A sinusoid with amplitude `a` and wavenumber `k` has mean square slope
`(a k)² / 2`. When the wind spectrum changes, `Renderer::refreshWaveField`
adds these contributions for the short bands and caps them at the available
wind variance. The frame uniform `p18.x` carries that value. The wave buffer
used by the CPU and GPU solvers retains its original layout.

For a coastal blend weight `w`, the analytic slope amplitude scales by
`1 − w`. Its variance therefore scales by `(1 − w)²`. The short-wave packets
receive the missing fraction `w (2 − w)` over the same 18 m overlap.
This matters especially for a short fetch, when most of the available
wind slope can be in wavelengths below the displacement threshold.

## Projected detail

Twelve directional packets span 4.87 m to 23 mm. Their carriers obey the
deep-water gravity–capillary approximation `ω² = g k + 0.000072 k³` in SI
units. Their envelopes move at group speed `dω/dk`. Three channels from
the existing tileable noise field provide two centred quadratures and a
local phase rotation. The constants in `windPacket` use the channel means
and RMS measured on the generated 512 × 512 tile. Changes to that generator
should include a new measurement.

* Each direction is filtered over the projected pixel. The shader skips
  adjacent bands together once even the best-aligned amplitude falls below
  0.8% of the original.
* The shader subtracts the resolved slope power along and across the wind
  from the local variance. The remaining power broadens an anisotropic
  Beckmann lobe for sunlight. A calm surface uses the same width in both
  directions. The thin film on terrain retains its existing scalar lobe.
* The first four packets also feed offshore whitecap timing. The refracted
  sunlight estimate reuses the local strength and three of the same bands.
* Current-driven roughness responds to speed, the squared Froude number
  and the solver's specific turbulent kinetic energy. Two advected samples
  exchange weight with a unit sum of squared weights to limit stretching
  and brightness pulsing in shearing flow.

The directional spread, shallow damping, gust gain and breaker response
are empirical. The variance split assumes independent bands and uses the
two diagonal components in wind coordinates. The optical packets carry
no water volume or momentum. Buoyancy and collisions continue to use the
simulated free surface.

## Reproduce the checks

Run after building with `python3 build.py`. The image tests use NumPy.

```sh
python3 tests/capillary_water.py --out shots/capillary
python3 tests/water_appearance.py
python3 tests/coast_optics.py
python3 tests/seam_fuzz.py --count 4
```

The first test compares the same patch of solver water at rest, in a
1 m/s wind, in a 4.5 m/s breeze and with 50 m fetch and reversed wind.
It checks cross-view variation, a single 1/60 s step, wind direction,
roughness, choppiness, low-cost reflections and a 2× area-averaged render.
Use `--gpu` followed by a device-name substring to select a Vulkan device.

For paired GPU timing, repeat the same camera on both builds. Compare the
median `main` timestamp after excluding the first frame. The main pass also
includes the sky and all visible scene geometry.

```sh
build/tideline --width 960 --height 540 --seed 1337 --preset 3 \
  --camera 0 1.4 -18 0 -11 --warmup 4 --bench 14 \
  --exec 'set wind.speed 4.5; set ocean.swell 0'
```
