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

## Nitrogen oxides and ozone

New regional atmospheres also transport NO, NO₂ and O₃ in parts per
billion by mole of dry air. `weather.noxPpb` sets the near-surface NO₂
inventory before the humidity pattern and a 1,200 m vertical scale are
applied. The default is 0.2 ppb. Nitric oxide starts at zero. Initial
ozone is uniform at `weather.ozonePpb`, default 20 ppb. These values
define a repeatable experiment, independent of the map location. Setting
`weather.noxPpb 0` when creating a region keeps the original ozone
profile and skips trace transport. Both controls appear in Water & Sky.

The [reaction step](../src/physics/engine/photochemistry.h) consumes NO
and ozone to produce NO₂ and oxygen. For the reverse path, a photon
splits NO₂ and the freed oxygen atom joins molecular oxygen locally.
The rate uses the [IUPAC NOx24 evaluation](https://iupac-aeris.ipsl.fr/datasheets/pdf/NOx24.pdf),
holding its endpoint values outside 195–310 K. The clear-sky photolysis
frequency follows [MCM channel 4](https://www.mcm.york.ac.uk/MCM/rates/photolysis).
The two-stream visible band supplies a local multiplier from the direct
beam and both diffuse hemispheres. Ozone feeds the shortwave and thermal
absorption on the next radiation update.

For fixed temperature and light within the step, let `N = NO + NO₂`,
`Ox = O₃ + NO₂` and `x = NO₂`. The exact update of
`dx/dt = k (N − x)(Ox − x) − J x` keeps both totals fixed. An exponential
solution about the lower root handles daylight. Equal reactants at night
use the repeated-root limit. Reaction heat uses the engine's NASA-7
species enthalpies at 298.15 K, rounded to 198,875 J/mol. The reverse
reaction stores energy and the forward reaction returns it to the air.

The `[photochemistry]` line reports the lowest local cell, total exterior
NOx and Ox, and their integrated net import to the fine grid. Gas budgets
use the same reference density and two boundary fluxes as cloud water.
This closed cycle assumes abundant background oxygen. It omits emissions,
deposition, organic chemistry, wavelength-resolved photolysis and net
photochemical ozone production. The broadband light estimate cannot
predict local air quality.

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
and exchange totals in 4,024 additional doubles. Record 4 adds each gas,
the local visible-light ratio and two cumulative transfer totals. Angular
light fields are rebuilt from state. Versions 1 and 2 retain the local grid.
The headless `[regional]` line reports total airborne water, accumulated
precipitation, evaporation and net inflow to the fine grid. Positive
`into_local_kg` means import by the local domain.

## Reproduce the checks

```sh
python3 tests/run_features.py regional_weather weather_projection atmosphere cloud_light checkpoint photochemistry
build/features/regional_weather --long
build/features/photochemistry --long
python3 tests/regional_weather.py
python3 tests/restart.py --regional
```

In the 3,600 s test at 23 °C the exterior accumulated 37.0 million kg of
precipitation. Relative water budget error stayed below 9.4 × 10⁻¹⁵ in
the fine domain and 3.5 × 10⁻¹⁵ in the outer columns. Shorter runs
exercise snow, reversal and an 80 m/s wind setting. These are numerical
checks. The weather has yet to be validated against station observations.

The reaction test compares 324 combinations of temperature, light and
initial gas concentrations with an independent 6,000-step RK4 integral.
The largest NO₂ difference was 1.07 × 10⁻¹³ ppb. The hour-long coupled
test reversed the wind and crossed into darkness. The largest relative
error in the two gas budgets was 4.9 × 10⁻¹⁵.

The Vulkan test compares cloud images on both sides of the grid, at its
centre and beyond the domain. It checks response to seed, light sweeps,
volume and a 10 cm camera move near each transition. The restart test
compares all saved bytes through frame 30 on each coastal backend, then
compares single-worker and two-worker images and state.
