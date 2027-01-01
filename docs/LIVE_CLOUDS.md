# Clouds from the live atmosphere

The sky, solar disc, planar reflection, aerial view and shadows on land and water
all sample the same evolving liquid and ice. At the beach a gap in the deck
lets the sun reach the shore. Flying through that gap shows its location from
above.

## Compare two skies

After building, run these commands from the repository root. Use
`build/tideline.exe` on Windows. The two initial conditions have the same
mean cover and optical depth. Changing the seed moves the cloud columns.

```sh
build/tideline --live --seed 1337 --preset 1 --warmup 0 --width 1280 --height 720 \
  --shot through-cloud.png --camera 0 12 0 45 58 \
  --exec "set sky.clouds 0.55; set sun.elevation 58; set sun.azimuth 45"

build/tideline --live --seed 1338 --preset 1 --warmup 0 --width 1280 --height 720 \
  --shot through-gap.png --camera 0 12 0 45 58 \
  --exec "set sky.clouds 0.55; set sun.elevation 58; set sun.azimuth 45"

python3 tests/live_clouds.py
python3 tests/cloud_transport.py
```

The first test compares captures of the solar disc, a dry patch of shore and
a view down through the cloud layer. It also changes the initial number of
activated droplets and checks both the reported optical depth and the rendered
pixels. A longer capture runs for 18 additional frames so the atmosphere
updates an existing GPU volume. A sunset view checks for an artificial
bright line where the sea meets the sky. These image metrics use display
RGB values scaled to 0–1. The second test exercises the [manual cloud field](CLOUD_TRANSPORT.md),
the default for headless captures without `--live`.

## Controls

| Parameter | Meaning in a coupled atmosphere |
| --- | --- |
| `sky.clouds`, `sky.cloud.base`, `sky.cloud.top` | Initial coverage and vertical envelope. The atmosphere then evolves them. |
| `weather.nuclei` | Initial activated droplet concentration in cm⁻³. More droplets at fixed liquid mass have a larger total cross section. |
| `weather.dropletPhase` | Use the [Mie table](CLOUD_LIGHT.md#droplet-sizes) for liquid droplets. Set 0 to compare with fixed asymmetry. |
| `weather.timeScale` | Model seconds per scene second. Both 0 and 1 run at real time. |
| `weather.regional` | Enable the [32 km outer domain](REGIONAL_WEATHER.md) for new regions. Default 0. |
| `weather.volume` | Blend between the procedural field at 0 and the local simulated grid at 1. Both ends keep the solver's layer, mean extinction and wind. |
| `weather.lightSweeps` | [Diffuse light transport](CLOUD_LIGHT.md) across the 3D grid. Default 16, maximum 64. Zero uses the local approximation. |
| `sky.cloud.scale` | Size of the unresolved billows. The atmospheric grid keeps its physical size. |

## From water to light

[The atmosphere](../src/sim/atmosphere.cpp) divides each layer's optical depths
by its 375 m thickness. The renderer stacks two 8 × 8 × 8 RGBA32F fields in
a 16 KiB volume. The second field carries diffuse light. In the first,
RGB stores extinction in m⁻¹ due to liquid droplets, ice
and falling rain or snow respectively. Alpha stores vertical air velocity in
m/s. The horizontal axes are world x and z. The centre of column (4, 4) lies
over the world origin. The lowest texel centre is at 187.5 m.

[The field shader](../shaders/cloud_field.slang) subtracts the wind drift
since the last upload and samples the weather grid with trilinear filtering.
A rounded transition near the grid boundary fades to procedural clouds with
the same layer and wind. Clamping the lookup to the outermost texel centres
keeps the opposite side of the grid out of the sample. Turbulence follows
the model clock so billows keep moving between atmospheric updates. The
procedural continuation uses separate weather channels to vary the amount
of water, cloud base and horizontal displacement of the large cells.

The 1 km wide cells cannot resolve individual updrafts. The shader displaces
the sample position with coherent noise and modulates the filling fraction
using the local extinction, its domain mean and the vertical wind. It divides
the resolved cloud extinction by an estimate of the average filling fraction
to get an in-cloud coefficient `s`. For an unresolved path of length `d`, a
gamma distribution of optical depths with mean `s d` and shape `d/L` gives
mean transmittance `exp(-d log(1 + L s) / L)`. This approximation uses
`L = 168 m` to soften unresolved gaps without tying the result to the ray
step size. The local filling fraction and layer profile weight the effective
coefficient. In the procedural continuation, `L = 112 m` applies to the
mean extinction before multiplying by the procedural density. Liquid and
ice keep their original fractions in the simulated region. Rain and snow
add extinction directly within the cloud layer.

[Lighting](../shaders/cloud_transport.slang) samples the same material on
the way to the sun, concentrating probes near illuminated edges. A
[14-direction solve](CLOUD_LIGHT.md) estimates repeated scattering between
cells. A local approximation takes over beyond the weather grid or when
the solve is disabled. Falling drops attenuate the diffuse light. The four probes used for
[surface shadows](../shaders/cloud_shadow.slang) keep the same locations
across quality settings, with a broader filter for unresolved wisps.

At grazing angles the cloud base can be farther away than the 50 km march
limit. Under a live deck the shared field estimates the light reaching the
marine haze from mean cover, optical depth and sun elevation. This reduces the
bright band below distant clouds, especially at sunset. The correction
applies to [the sky](../shaders/sky.slang) and the fog over
[the ocean](../shaders/ocean.slang) with the same angular falloff. This
keeps the first visible row of water from receiving the full clear-sky
brightness below a shaded deck. The cached clear-air spectrum and direct
solar visibility remain independent of this adjustment.

A fully local sample reads the turbulence texture once, the atmosphere once,
a second turbulence scale in cloudy cells, and optionally a finer scale for
the eye ray. Each occupied view interval inside the grid also reads one
diffuse light sample when the solve is enabled. Light rays and surface shadows filter the finer scales using
one shape texture lookup and one atmosphere lookup inside the grid. With
`weather.volume 1` and at least three light probes the innermost interval
reuses the local eye sample. The transition band evaluates both fields.
The live path keeps the existing limits on march length and step count.

To measure the cost, repeat the following command with `weather.volume 0`.
Both runs keep the atmosphere active. Compare the reported median frame
time and the per-pass GPU timestamps. The main and reflection passes draw
the cloud field. The `sky` timestamp includes weather uploads, particle work and any
rebuild of the clear-air lookup table.

```sh
build/tideline --live --seed 1337 --preset 1 --warmup 0 --width 960 --height 540 \
  --bench 60 --exec "set sky.clouds 0.55; set sun.elevation 58; set sun.azimuth 45; set weather.volume 1"
```

The CPU solver owns water and energy budgets. The filling fraction, unresolved
path distribution and scattering tail are visual approximations and do not
feed energy or moisture back into the solver. The march uses the mean cloud
base and top, so local wisps outside that layer can be missed. The high ice
veil above the 3 km grid remains procedural. Fast time acceleration can expose
the discrete cadence of weather updates.
