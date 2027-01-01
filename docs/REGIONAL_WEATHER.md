# Regional weather and cloud lighting

Use `weather.regional 1` before starting a new region, or enable **32 km
weather** under Water & Sky in F1 for newly generated regions. A saved
region retains its own domain size. The default 8 km configuration is
faster. See the [render timings](RENDER_BUDGET.md#sky-lighting-cost).

```sh
build/tideline --live --seed 1337 --preset 1 --width 1280 --height 720 \
  --warmup 12 --camera 0 12 0 20 34 --shot regional.png \
  --exec "set weather.regional 1; set sky.clouds 0.55; set sun.elevation 31; set perf.breakdown 1"
```

## Exchange across grid boundaries

The inner grid has 8 × 8 columns at 1 km spacing. An outer grid has
8 × 8 columns at 4 km spacing. The fine grid replaces the central 2 × 2
coarse columns. Both grids have eight 375 m layers. The total footprint
is 1,024 km² and the model top is 3 km.

At the interface, four fine faces feed one coarse face. The two stages
of the local time integrator each contribute half the flux. Each face
transports potential temperature, vapour, cloud liquid, ice, rain, snow,
turbulent kinetic energy and droplet number with the same dry air.
Opposing velocities carry material independently. A net wind of zero
can still exchange water and heat. The exterior columns use the measured
layer winds, first-order upwind transport, and a periodic outer boundary.
They run the same radiation, evaporation and precipitation routines.

The model resolves pressure, turbulent mixing and vertical dynamics on
the inner grid. Those fields retain their local boundary conditions.
The 32 km extension exchanges advected scalars. The [marine aerosol
model](MARINE_AEROSOL.md) and detailed land catchment remain local.
Each generated region advances on its own clock while active.

## Clouds and restart

Each covered column receives the average extinction of its 16 fine
columns for the [regional light calculation](CLOUD_LIGHT.md). The
renderer blends the two fields over the last kilometre of the local
grid and fades into the procedural deck at the outer edge. Distant
clouds use mean direct transmission and directional diffuse light. The
local sky keeps its detailed sun probes. When the fine columns are all
clear, a cloudy outer ring can still appear on the horizon.

The two light solves have separate open boundaries. Sharing the same
extinction does not account for all photons passing between scales.
Both volumes use one representative cloud layer and droplet size
distribution. The diagnostic budgets describe the separate grid solves.

Atmosphere record 3 stores the 60 active exterior columns, precipitation
and exchange totals in 4,024 additional doubles. Light fields are rebuilt
from state. Earlier atmosphere versions continue using the local grid.
The headless `[regional]` line reports total airborne water, accumulated
precipitation, evaporation and net inflow to the fine grid. Positive
`into_local_kg` means import by the local domain.

## Reproduce the checks

```sh
python3 tests/run_features.py regional_weather weather_projection atmosphere cloud_light checkpoint
build/features/regional_weather --long
python3 tests/regional_weather.py
python3 tests/restart.py --regional
```

In the 3,600 s test at 23 °C the exterior accumulated 37.0 million kg of
precipitation. Relative water budget error stayed below 9.4 × 10⁻¹⁵ in
the fine domain and 3.5 × 10⁻¹⁵ in the outer columns. Shorter runs
exercise snow, reversal and an 80 m/s wind setting. These are numerical
checks. The weather has yet to be validated against station observations.

The Vulkan test compares cloud images on both sides of the grid, at its
centre and beyond the domain. It checks response to seed, light sweeps,
volume and a 10 cm camera move near each transition. The restart test
compares all saved bytes through frame 30 on each coastal backend, then
compares single-worker and two-worker images and state.
