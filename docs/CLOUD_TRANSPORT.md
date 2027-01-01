# Cloud transport

The sky, planar mirror, aerial view and shadows on the coast now share one wind-borne field.
The cloud layer casts moving shadows on the water. Flying through the layer reveals the same
clouds from inside and above.

Use `--live` for the [evolving weather grid](LIVE_CLOUDS.md) and
[multiple scattering](CLOUD_LIGHT.md). The examples below use the
procedural field that also supplies distant clouds outside the grid.

## See it in the renderer

Run these commands from the repository root after building. Use `build/tideline.exe` on Windows.

```sh
build/tideline --seed 1337 --width 1280 --height 720 --warmup 1 --shot cumulus.png \
  --camera 0 12 0 0 29 \
  --exec "set sky.clouds 0.55; set sun.elevation 19; set sun.azimuth -80"

build/tideline --seed 1337 --width 1280 --height 720 --warmup 1 --shot above.png \
  --camera 0 3680 0 0 -34 \
  --exec "set sky.clouds 0.58; set sun.elevation 35; set sun.azimuth -36"

python3 tests/cloud_transport.py
python3 tests/run_swash_tests.py --skip-build --only T11
```

The first test compares actual Vulkan renders. It tracks a moving volume by translating
the camera with the wind, checks convergence across quality tiers, crosses the old aerial
composite boundary and measures solar extinction, darkness without illumination and ocean
colour beneath the clouds. T11 also exercises reflected clouds and HDR highlights.

## What moves

[The shared field](../shaders/cloud_field.slang) samples the existing procedural 512²
weather map and 64³ noise volume. It subtracts wind velocity times simulation time from
horizontal world position before sampling. The weather, billows and erosion follow the
same displacement. Each query uses its own position, including queries along the light ray.

The cover control selects a threshold fitted to the distribution of column density.
A steep lower profile represents condensation near the cloud base. Dilution increases with
height, so the moistest columns reach the inversion. Local moisture changes the
height of the base and the dilution rate. Rising cells bend downwind, with the
displacement growing quadratically through the layer. The large cells and finer billows
rise through this envelope at different rates. Each billow displaces its finer wisps.
A separate 260 m ice layer stretches along
the wind. The eye sees only the portion of either layer ahead of it.

The model uses the supplied cloud base, top, cover and wind. This is a procedural
reconstruction of cloud structure between those constraints. It does not conserve liquid
water, solve droplet nucleation per sample or predict precipitation.

## Light and cost

[The integrator](../shaders/cloud_transport.slang) accumulates radiance front to back.
For local density `d`, extinction coefficient `σ` and distance `ds` in metres, the surviving
fraction is `exp(-σ d ds)`. Incoming light samples concentrate near the shading point.
The first interval includes the resolved cloud edge. Farther intervals use filtered
density. The second and third scattering orders broaden a two-lobe Henyey–Greenstein
phase function, including combinations of the two lobes. Their weights use differences
of transmittance at successively halved optical depths. A Beer-Powder term approximates
additional diffuse scattering. These are lighting approximations with a bounded sample count.

Haze reduces apparent contrast with distance. The solar disc uses the cloud's own
transmittance, so a hazy opaque cloud still blocks the sun. Above the first 25 m the
surface haze model averages a thinning marine layer along the line of sight. At altitude
the finite ocean mesh fades into the same horizon radiance as the sky.

| Control | Effect |
| --- | --- |
| `sky.clouds` | Coverage from clear to overcast. Zero bypasses cloud transport. |
| `sky.cloud.base`, `sky.cloud.top` | Condensation base and upper bound in metres. A gap of 10 m or less disables the lower deck. |
| `sky.cloud.windX`, `sky.cloud.windZ` | Horizontal velocity in m/s. |
| `sky.cloud.scale` | Horizontal size of cloud groups and billows. |
| `sky.cloud.density` | Extinction per metre at full density. |
| `sky.cloud.phase`, `sky.cloud.ambient` | Forward lobe anisotropy and strength of diffuse sky illumination. |
| `sky.cloud.steps` | View budget. The cap is twice the rounded value, with an eight-bin minimum. Zero selects the quality tier. |
| `sky.cloud.shadowSteps` | Self-shadow samples per occupied view interval. Zero selects the quality tier. |

The automatic view caps are 28, 48 and 68 intervals. The corresponding light budgets
are 2, 3 and 4. The mirror gets two thirds of the view cap. [Surface shadows](../shaders/cloud_shadow.slang)
always use four filtered samples, keeping sun visibility on the beach stable when the view
budget changes. Fine edges can differ between the projected shadow and the visible volume.

View samples lie on concentric shells. Spacing widens with distance. Partial entry and
exit intervals keep adjacent rays continuous when a shell enters or leaves the slab.
Empty samples skip erosion and lighting. Opaque rays stop early, with a tighter cutoff
near the solar disc. Paths have a finite reach and lose contrast between 21 and 50 km.

[Sky](../shaders/sky.slang) handles sky rays. [Post](../shaders/post.slang) integrates
the cloud path to visible terrain and water when the camera is above the base.
The scene depth clips the path at the first surface, including banks in the cloud layer.
Scene colour and the direct solar disc retain their existing HDR and post-processing path.
