# Tideline Engine

**A real-life sandbox engine written from scratch in C++ and Vulkan — no imported assets, no painted
shortcuts.** Terrain, ocean, foam, sand grains, pebbles, plants, clouds, weather and sound all come
out of math, conserved physics and small measured data tables. The whole thing compiles to one small
standalone executable and saves deterministic state, not screenshots.

This repository is the native C++ engine (`c++_build`). The earlier single-file HTML prototype lives
next door in `../old_html/`.

## A look at what's there

![Golden shore at procedural sunset](docs/screenshots/preset1_1600.png)

*Golden hour — procedural swell, wet sand, cloud shadows and dune grass grown from cells.*

![Palm grove on the dune](docs/screenshots/preset4_1600.png)

*Coconut palms, shrubs, pines and sea oats — each plant built from meristem, xylem, bark, mesophyll
and root cells, with leaves/fronds shaped by turgor, light, wind and salt.*

![Sand grains and pebbles close up](docs/screenshots/sand_pebbles_close.png)

*Close-up sand: resolved mineral grains, grit, contact shading and real scattered pebbles.*

## What's in the box right now

- **Engine-owned physics core** (`src/physics/engine/`): fluid grid + conservative shallow water,
  foam bubble populations (Ft/Fr/Gb/Nb/Ns/age), cellular biology, thermodynamics/chemistry database,
  optics + spectral radiative transfer, 2D FDTD electromagnetism, 3D Yee Maxwell FDTD with CPML,
  weather3d (moist moist Boussinesq boundary layer with Kessler warm-rain microphysics), rigid/DEM,
  FEM elasticity/plasticity/fracture, quantum chemistry (STO-3G RHF), TDSE/quantum dynamics,
  acoustics and a procedural planet/climate module.
- **Live coastal simulation** (`coastal.h/cpp`): well-balanced HLLC shallow water + Manning friction +
  Smagorinsky/TKE + sediment/Exner morphodynamics + canonical shore state + foam population; GPU
  compute backend with validated asynchronous tile readback and automatic CPU fallback.
- **Live physics runtime**: every module is stepped in the interactive loop and coupled into sky,
  wind, waves, rain audio, water optics and foliage.
- **Foliage generator with real plant physiology**: grass, shrubs, palms and pines built from cells;
  water/turgor, photosynthesis/respiration, carbon allocation, phototropism, geotropism, wind
  biomechanics with breakage, salt spray/rain wash-off, frost/heat stress, sand burial/erosion,
  flowers, seed heads, coconuts and pine cones. Press **E** near a ripe organ to harvest it as a
  rigid ballistic body.
- **Rendered world**: procedural terrain and granular sand, pebble geometry, shared ocean/swash water
  shader with reflection/turbidity/scattering, sky + volumetric clouds + cloud shadows, foam and wet
  sand, GPU-skinned foliage with shadows, procedural bark/leaf/flower/coconut shading.
- **Audio without samples**: procedural surf, foam pops, wind, rain hiss, footsteps on granular
  media and forest echo — all synthesized at runtime from physical state.
- **In-game tooling**: F1 settings panel (graphics, water/sky, simulation, camera), `~` console for
  live parameter edits, debug views, headless screenshots and deterministic state dumps.

## Build and run

You only need Python 3 and a portable Zig toolchain (`zig c++`). The Slang shader compiler is fetched
by the setup script into `tools/bin/slang/`. No Visual Studio, CMake or runtime assets required.

```bash
python tools/setup.py          # fetch Slang (safe to re-run)
python build.py                # compile shaders + engine -> build/tideline.exe

build/tideline.exe --width 960 --height 540      # interactive window
build/tideline.exe --shot beach.png --preset 4 --width 1600 --height 900
```

A prebuilt Windows x64 binary lives in [`releases/tideline.exe`](releases/tideline.exe) (build info
in [`releases/README.txt`](releases/README.txt)). Runtime needs a Vulkan 1.3 capable GPU driver.

### Controls

- **Mouse / click** — capture mouse and look around
- **WASD + Space/Ctrl** — fly (or walk with **F**), **Shift** boost
- **1–4** — camera presets (Golden shore, Wet sand, Swash close, Dune overlook)
- **E** — harvest a nearby flower, seed head, coconut cluster or pine cone
- **F1** — settings panel · **`~`** — developer console · **F12** — screenshot
- **Esc** — release mouse (double-tap to quit)

Useful console examples: `set wind.speed 18`, `set sky.clouds 0.75`, `set weather.frontPeriod 20`,
`set foliage.growth 20`, `set physics.gpu 0`, `set debug.view 25`, `list`.

## Honest status

The foundation is real and broad, but this is still a vertical slice, not a finished game. The beach
and its physics are the deepest part; elsewhere some systems are live-but-partial or still on paper.
Known gaps are listed below rather than hidden.

Things that work end-to-end today: conserved coastal/foam/sediment simulation, live weather front with
wind/cloud/rain/cooling, volumetric clouds + cloud shadows, foliage cell growth/physiology/rendering/
harvest, granular sand + pebbles + footprints, procedural ocean optics, F1 settings, headless
deterministic shots/tests, and audio synthesis.

Known rough edges: GPU performance on a hot RTX 2050 drops from thermal throttling (cool-GPU
headless 960×540 is ~15 ms GPU; 4K needs render-scale/optimisation), foliage geometry is stylized
procedural rather than photoreal, leaf contact is vertex-level clamp rather than full cloth/branch
collision, and some physics lanes are live telemetry/coupling rather than visible objects.

## Roadmap / TODO

The full, messy working checklist lives in [`docs/TODO.md`](docs/TODO.md). Here's the readable
version.

### Done recently (highlights)

- Universal physics engine core + 118-element data, pairwise forces, tracked force comparison,
  fluid/granular/rigid/FEM/thermo/optics/EM/acoustics/weather/planet/quantum modules with tests.
- Coastal solver owns the live swash simulation; GPU backend + CPU fallback; 32×20 GPU tile
  readback drives acoustic/foliage local coupling without stalling.
- Hybrid foam: new bubble-population physics drives the restored procedural bubble-lace look; sparse
  surf whitecaps, finite lifetimes, stranding/re-entrainment and automatic decay.
- Sand/water/pebble overhaul: granular grains and pebbles everywhere including shallow seabed,
  reflection seam fixes, cross-shore chop, sun glitter, swash caustics, wet-sand drying, daylight
  presets.
- Foliage generator: cells → tissues → plants (grass/shrub/palm/pine), flowers/seed heads/coconuts/
  cones, phototropism/wind/salt/frost/drought/burial responses, synoptic weather front, harvest with
  **E** into rigid ballistic debris, spatial cell culling + 181k tri budget.
- Settings UI expanded (render scale, quality, clouds, shadows, reflections, post, foliage, etc.),
  live shadow-map resize, rain audio driven by weather, cloud shadows, extreme-state test suite,
  selftests modernised.

### Still to do (engineering)

- **Audio:** replace the ellipsoid acoustic obstacles with exact rock mesh/material occlusion; add
  richer bubble/breaker/footstep event emitters from solver tile fields.
- **Clouds/weather:** visible rain/snow particles, thunder/lightning, more complete multi-scattering
  radiative transfer, tighter hydrology/wetness/erosion coupling and cloud-radiation feedback.
- **Planet / streaming world:** replace the fixed ~400 m beach heightfield with streamed procedural
  planet terrain — plate tectonics, orogeny/erosion, rivers/coastlines, climate/soil/biome maps,
  curvature/LOD hierarchy and tiny deterministic saves.
- **Physics perfection:** one canonical universal state shared by renderer/solver/collision/audio/
  save; rigid/soft/granular contact and fracture breadth (wood, rock breakage → clasts/cavities/gas,
  tools), coupled seepage/heat/chemistry fields; extreme-state checkerboard/seam fuzzing.
- **Graphics / perf:** 4K60 upscaled path (current render scale 1.0/0.5/0.35/0.25 → ~9.5/24/34/46 fps
  headless), GPU instancing/LOD for large forests, tiled 32K shadow pages, discrete resolution
  presets, real RT toggle/path, texture-size selector warnings.
- **Verification:** rerun/rebaseline the full `tests/run_swash_tests.py` groups T3–T12 and visual
  baselines; keep selftest + extreme-state green on cool hardware.

### Later — gameplay / content

- **Harvest & survival loop:** eating/using coconuts and fruit, tools, digging sand/terrain
  deformation with material excavation, chopping/felling with structural fracture, plucking plants,
  carrying/inventory, fire/water/shelter/food, wetness/wear/temperature exposure.
- **Life & ecology:** plants/animals grown from the cellular biology layer, growth cycles, ecology
  coupled to chemistry and weather (biology was explicitly deferred by the user until core physics
  lands).
- **Modes:** Sandbox/Creator (free-fly, live definitions, spawn/sculpt, export packs) vs Survival
  (Real built-ins only or Custom packs, `~` console, diegetic physical feedback only — no numeric
  HUD), persistent world state and fast math-derived saves.
- **World fidelity:** tree/vegetation ecosystems, roots, rock close-ups, shoreline detail, sun/flare,
  underwater polish, quality tiers.

### Potential ideas — the whole-universe engine

The long-term target is not "beach plus Mars" but one continuous universe simulated from the same
conserved physics kernels, from grain to galaxy.

- **Universal streaming / detail signals:** function-driven regions generated from math/state, never
  authored maps; continuous scale hierarchy grain → pore → pebble → footprint → boulder → reef →
  shoreline → biome → region → continent → planet → moon → star system → stellar neighbourhood →
  galaxy → observable universe. Nearby detail increases from the same canonical state; no swapped
  LOD fakes.
- **Universal state & persistence:** matter, energy, momentum, charge, species, temperature and
  fields shared by render/solver/collision/audio/ecology/save; bit-exact deterministic checkpoints;
  force/conservation audits everywhere.
- **Continuous water/atmosphere/climate:** one water surface/chemistry across swash, ocean, lakes,
  rivers, groundwater, ice and clouds; weather fronts, droplet spectra, rain/snow/hail, lightning,
  cloud shadows, hydrology, tides/storm surge, morphodynamics, tectonics, volcanism, impacts.
- **Universal chemistry/thermo/materials:** reactive species/energy fields (salinity, gases,
  minerals, pH, nutrients, oxidation, combustion, decay) from elementary reactions and thermo data;
  materials derived from quantum/atomistic properties with runtime-editable definitions.
- **Procedural universe:** first-principles planets (tectonics, erosion, climate/biomes/soil),
  procedural stars/star systems (N-body, stellar evolution, radiation, magnetospheres, asteroids/
  comets), galaxies/cosmology with physically motivated approximations and time compression.
- **Spacecraft & off-world engineering:** player-built rockets/aircraft/structures from structural/
  thermo/fluid/combustion kernels — thrust, aerodynamics, thermal protection, staging, attitude,
  orbital mechanics, launch/entry/landing, orbital construction, resource extraction/processing,
  life support/colonies, interplanetary/interstellar/great-scale navigation; every destination
  procedurally generated and persistent.
- **Life, ecology, civilizations:** emergent cellular-to-organism biology, ecosystems coupled to
  chemistry/energy, fauna behaviour, contamination/disease, and optional settlement-scale
  civilizations driven by real resources.
- **Modes & moddability:** every material/creature/planet/environment parameter runtime-editable via
  `set` with emergent consequences; custom pack export/import; reproducible seeds; headless
  tests/debug views.
- **Optional quantum/fundamental pass:** quantum-derived chemistry/optics/materials and quantum
  information hooks where feasible once the core loop exists.

## Principles we try not to break

- **General engines, not scene scripts.** No per-beach hacks; every feature should survive swapping
  biomes/worlds.
- **Physics owns state; renderer/audio read snapshots.** The renderer draws and hears what the
  simulation actually did.
- **No painted assets.** Textures, geometry, acoustics, chemistry tables (where data) are generated
  or compiled from measured constants, not shipped art.
- **Be honest in the code and docs.** Known approximations are documented; dead legacy paths are
  archived (`fallback/`) rather than quietly kept alive.
- **Small, portable, deterministic.** One executable, tiny math-based saves, tests that run headless.

## Repository map

```
src/physics/engine/   independent physics modules (fluids, foam, optics, EM, weather, planet, …)
src/sim/              coast contract, GPU support, CoastWorldSim bridge
src/world/            procedural world/rock/heightfield and material tables
src/render/           Vulkan renderer, shaders bridge, foliage mesh, UBOs, culling
src/app/              interactive loop, live physics runtime, camera
src/audio/            procedural synthesis + spatial acoustics
src/ui/               F1 settings panel and console
shaders/              Slang shaders (ocean, terrain, foliage, sky, rock, particles, post, …)
tools/physics/        standalone physics/foliage/coast tests
tests/                headless suite + extreme-state robustness checks
docs/                 TODO, architecture notes, RSI physics reports, screenshots
releases/             prebuilt Windows binary + build notes
fallback/             archived experiments (legacy GPU swash, foam bubble visual experiment)
```
