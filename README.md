# Tideline Engine

Tideline is a native C++20 and Vulkan coastal sandbox. A procedural heightfield, plant tissues,
waves, sand, sky and synthesized audio respond to shared environmental conditions. Explore the original
beach, follow a seed-generated coast, or travel the seeded planet's surface charts and river mouths.
Dig, plant, harvest, carry with jointed hands, eat, throw objects into the surf and build a camp.
[Checkpoints](docs/PHYSICS_REBUILD.md) store the player, local changes and carried objects.
Open fixes and remaining work are tracked in [`docs/TODO.md`](docs/TODO.md).

## A look at what's there

![Golden shore at procedural sunset](docs/screenshots/shore_720p.png)

*Golden hour — procedural swell, wet sand, cloud shadows and dune grass grown from cells.*

![Palm grove on the dune](docs/screenshots/grove_720p.png)

*Coconut palms, shrubs, pines and sea oats — each plant built from meristem, xylem, bark, mesophyll
and root cells, with leaves/fronds shaped by turgor, light, wind and salt.*

![Sand grains and pebbles close up](docs/screenshots/sand_pebbles_close.png)

*Close-up sand: resolved mineral grains, grit, contact shading and real scattered pebbles.*

## What's in the box right now

- **Engine-owned physics core** (`src/physics/engine/`): fluid grid + conservative shallow water,
  foam bubble populations (Ft/Fr/Gb/Nb/Ns/age), cellular biology, thermodynamics/chemistry database,
  optics + spectral radiative transfer, 2D FDTD electromagnetism, 3D Yee Maxwell FDTD with CPML,
  weather3d (moist Boussinesq boundary layer with Kessler warm-rain microphysics), rigid/DEM,
  FEM elasticity/plasticity/fracture, quantum chemistry (STO-3G RHF), TDSE/quantum dynamics,
  acoustics and a procedural planet/climate module.
- **Live coastal simulation** (`coastal.h/cpp`): well-balanced HLLC shallow water + Manning friction +
  Smagorinsky/TKE + sediment/Exner morphodynamics + canonical shore state + foam population; GPU
  compute backend with validated asynchronous tile readback and automatic CPU fallback.
- **Live physics runtime** feeds the sky, wind, waves, clouds, rain audio, water optics, foliage,
  shore crabs, food/water budgets and camps. Several research modules still run as small independent
  experiments.
- **Plant physiology** models grass, river sedges, shrubs, palms and pines, including
  water/turgor, photosynthesis/respiration, carbon allocation, phototropism, geotropism, wind
  biomechanics with breakage, salt spray/rain wash-off, frost/heat stress, sand burial/erosion,
  lateral roots and crown exposure, seed dispersal/recruitment, tissue water/salt/carbon balance,
  detailed leaf veins/cuticle, flowers, seed heads, coconuts and pine cones. Press **E** near a ripe
  organ to harvest it as a rigid ballistic body.
- **Hands, food and shelters**: joint-limited hands pick up, carry and throw bodies with load
  transfer and slip; food composition, digestion, salt burden and hydration persist. Timber shelters
  load posts from ground and weather, move roof panels, tear and fail progressively under rain, snow
  and wind, and can be repaired.
- **Coupled water, rock and climate physics**: coastal and planetary basis exchanges heat, brine,
  dissolved carbon/carbonate/calcite, shallow groundwater and spring flow; roots compete for pore
  water and salt; fractured rock pores hold compressible air, brine, heat and pressure-driven gas
  vents; undermined boulders settle at 120 Hz and mineral fragments carry spin and mass.
- **Planetary surface travel**: seeded ellipsoid surface charts follow arbitrary coastlines, poles
  and seams; off-coast relief and boulder windows stream in, routed rivers/drainage cut deterministic
  banks and materials, and regional physics and carried objects move between charts. See
  `--surface`, `--river`, `--travel` and the [surface notes](docs/SURFACE_ROUTE.md).
- **Rendered world**: procedural terrain with grain-scale mineral/moisture detail, pebble geometry,
  shared ocean/swash water with spectral scattering and planar reflections, moving volumetric clouds
  shared by sky/sea/shadow, four budgeted shadow clipmaps plus receiver-selected 32K shadow pages
  with clipmap fallback, foam material advection/age and wet rims, wet sand, GPU-skinned foliage,
  procedural bark/leaf/flower/coconut shading and scene-resolution colour with pixel-accurate UI.
- **Audio without samples**: procedural surf, foam pops, wind, rain hiss, footsteps on granular
  media, thunder, forest echo and contact sounds synthesized from actual impact work (sand blade,
  wood chop, rock strike, settling boulder, shelter roof/frame). Acoustic rays intersect the same
  triangles used to draw the rocks. Local foam, wetness, inundation and aeration drive shoreline and
  surf sounds, with a blended solver boundary.
- **In-game tooling**: F1 settings panel (graphics, water/sky, simulation, camera), `~` console for
  live parameter edits, debug views, headless screenshots and deterministic state dumps.

## Build and run

Install Python 3, a Vulkan 1.3 driver and a C++ toolchain. Windows x64 uses Zig on
`PATH`. Linux x86-64 uses a system C11 and C++20 compiler and supports headless rendering.
The setup script checks the pinned Slang archive and installs it under `tools/bin/`.

```bash
python tools/setup.py
python build.py
```

Windows can also run the [prebuilt executable](releases/tideline.exe), refreshed from source
`d9e213c` (7,995,392 bytes, SHA-256 `99e1508d3f141de618a94d1d82401cf9c146d0ff6ab8a9bec34e43838ec804c0`).
See the [release notes and build details](releases/README.txt).

```powershell
build/tideline.exe --resolution 720p --seed 1729
build/tideline.exe --selftest shots/selftest --resolution 540p
```

On Linux, use `python3` and `build/tideline`. The same headless options work on Windows.

```bash
build/tideline --shot shore.png --resolution 1080p --preset 1
build/tideline --seed 7 --shot rain.png --resolution 720p --preset 3 --exec "set weather.precipitation 1; set weather.airTempC 12; set sky.clouds 0.96"
build/tideline --resolution 720p --warmup 8 --bench 60 --preset 1
build/tideline --surface 19.5 -154.9 --seed 1337 --shot coast.png
build/tideline --river 19.5 -154.9 --seed 1337 --travel 19.7 -154.7 --save route.sav
```

`--seed` accepts integers from 0 through 4294967295. The default, 1337, preserves the original
beach layout. New seeds vary the bay, dunes, substrate, boulder clusters, pebble distribution and
plant placement. `--resolution` accepts 540p, 720p, 1080p, 1440p and 2160p (4320p renders as a
custom dimension). Custom dimensions are available with `--width` and `--height`. `--live` steps the
coupled 3D atmosphere in headless captures. For build parallelism set `TIDELINE_JOBS`.

### Start a persistent game

On Windows, use the executable in `releases/` or your local build.

```powershell
tideline.exe --planet 19.5 -154.9 --seed 1337 --mode survival --save camp.sav
tideline.exe --load camp.sav --save camp.sav
tideline.exe --exec "set wind.speed 9" --export-pack breezy.pack
tideline.exe --mode sandbox --pack breezy.pack
```

Sandbox is the default. Survival starts on foot and uses carried materials for earthworks,
planting, fire and shelter. It hides the numeric HUD and keeps the console available.
Use the same pack on reload. The seed restores the base world, while the save records edits
and inventory. Water waves and live weather restart. See [save contents and limits](docs/PHYSICS_REBUILD.md).

For an independent headless [orbital survey](docs/MISSION.md), use
`build/tideline --seed 1337 --mission survey.csv --mission-seconds 6000`.

### Controls

- **Mouse / click** — capture mouse and look around
- **WASD** moves, **F** switches walk/fly in Sandbox, **Shift** runs, **Space** jumps on land. Deep water triggers swimming. Fly up/down with **Space/Ctrl**.
- **1–4** — sandbox camera presets when the pack is closed (Golden shore, Wet sand, Swash close, Dune overlook)
- **I** opens the [field pack](docs/FIELD_PACK.md) while walking. Press **1** to craft or upgrade
  a vessel, **2** to scoop, **3** to drink, **4** to heat at a fire and **5** to empty.
  At a shelter, **6** stacks timber, **7** retrieves it and **8** collects rain from the fabric.
  Close the pack with **I** or **Esc**.
- **E** — harvest nearby reproductive parts. Strong gusts can also detach them.
- **G** in walk mode — pick up or drop a nearby detached part with the joint-limited hands. Flying releases it.
- **X** in walk mode — eat a portion of a held edible part. Rest to recover from exertion.
- **T** throws the held item. **U** stows it or retrieves the last stowed item.
- **Q / B** dig or deposit sand in front of you. **M** strikes a boulder under the crosshair.
- **H** chops nearby woody plants. **V** repairs a worn tool with timber.
- **N** plants a shrub. **K** lights or refuels a fire. **J** builds a [timber shelter](docs/CAMP_FRAME.md)
  with 12 kg of wood. Face a damaged frame and press **V** to repair it.
- **F5** saves to the `--save` path or `tideline.sav`. **F6** exports `tideline.pack`.
- **F1** — settings panel · **`~`** — developer console · **F12** — screenshot
- **Esc** — release mouse (double-tap to quit)

### Try a change that propagates through the world

- Set `weather.precipitation` to 1 and `weather.airTempC` to 12. Rain wets sand and leaves,
  reduces visible salt crusts on rocks and drives rain noise. Set temperature to -6 for snow.
  Return to live weather with `set weather.precipitation -1` and `set weather.airTempC -100`.
- Lightning is **off by default**. `set weather.lightning 1` enables flashes and delayed
  directional thunder in heavy rain under dense cloud. Use 0 to turn it off.
- `set ocean.salinity 0` switches off salt deposits. `set ocean.salinity 35` restores marine spray.
- Try `set render.scale 0.5` at a large output size, then tune `render.sharpness`.
  The 3D scene changes resolution while the interface stays at the output size. F1 also
  offers discrete shadow sizes, a [texture budget](docs/RENDER_BUDGET.md) and automatic fallback.
  Set `render.targetFps` to 60 to let the viewer adjust scene resolution to GPU frame time.
- Use `list` to inspect parameters, `set debug.view 25` to inspect foam, and `set debug.view 0`
  to return to the normal camera.

See [measurements and verification](docs/SHORELINE.md) for a comparison with the previous
renderer, test commands, and limits of the simulation.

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
- Foliage generator: cells → tissues → plants (grass/sedge/shrub/palm/pine), flowers/seed heads/coconuts/
  cones, phototropism/wind/salt/frost/drought/burial responses, synoptic weather front, harvest with
  **E** into rigid ballistic debris, spatial cell culling + 181k tri budget.
- Settings UI expanded (render scale, quality, clouds, shadows, reflections, post, foliage, etc.),
  live shadow-map resize, rain audio driven by weather, cloud shadows, extreme-state test suite,
  selftests modernised.

### Current rendering and simulation

- The viewer fits the desktop up to 1600 × 900 and aims for 60 fps with adaptive scene
  resolution. Output size and the simulation grids stay fixed. See
  [frame budgets and profiling](docs/RENDER_BUDGET.md) for full-resolution settings.
- The user reported "it actually was stable 60 fps this time on default settings" on the
  RTX 2050 that previously ran the fixed 4K viewer at 4–30 fps. This is a single user report,
  not a benchmark: exact output resolution, session length, thermals, native 4K and
  ray-tracing cost were not recorded. See the [frame budget notes](docs/RENDER_BUDGET.md).
- [Ray-traced terrain lighting](docs/RAY_LIGHTING.md) adds short sun and sky visibility
  rays over terrain and rocks. Switch it on in F1 Graphics or use `set render.rayTracing 1`.
  Unsupported devices keep the raster path.
- [Local diffuse lighting](docs/LOCAL_LIGHT.md) accounts for blocked sky and the
  colour of nearby rocks, plants and ground. F1 Graphics controls its quality.
- [Rivers](docs/SURFACE_RIVERS.md) share stage, current, immersion and shorelines with
  the player. [Regional saves](docs/REGION_CACHE.md) page inactive areas to disk.
  [Excavation and backfill](docs/REGION_CACHE.md#excavation-across-a-chart-boundary)
  follow the same ground across overlapping surface charts.
  [Wet sediment](docs/OXYGEN.md) exchanges oxygen with air and couples respiration
  to heat, acidity and mineral reactions.
- [Acoustic propagation](docs/AUDIO.md) tests moving foliage, detached parts and
  clasts at the time of each sound update.
- [Forest stands](docs/FOREST_MESH.md) use four mesh resolutions. Trees near
  the player grow living tissue and have [trunk and branch contacts](docs/WOODY_CONTACT.md).
  Try `--seed 1337 --surface 45 -30` for coastal pines or `--surface 0 -15` for palms.
- [Sea spray](docs/MARINE_AEROSOL.md) travels with the wind, collects in
  droplets, falls in rain and snow, and changes haze and soil salinity.
- [Incoming swell](docs/INCIDENT_WAVES.md) reaches the sand during the first
  few seconds. The starting waves redistribute the existing water. Breaking,
  run-up and stranded foam then come from the shallow-water solver.
- [Cloud lighting](docs/CLOUD_LIGHT.md) transports scattered sunlight through
  the live weather grid in 14 directions. F1 controls the number of passes.
- [Shorebirds](docs/SHOREBIRDS.md) stalk crabs on exposed sand. The curved
  bill has to reach the shell before a catch transfers food to the bird.
  A walker or a rising tide can interrupt the hunt.

### Planetary and physics rebuild through `a27ea8e`

- Foam material/age advection, wind whitecaps driven by breakers, moving volumetric clouds shared
  across sky/sea/shadow/aerial passes, spectral ocean scattering and capillary ripple variance.
- Grain-scale mineral/moisture detail, four shadow clipmaps and receiver-selected 32K paged sun
  shadows with guttered filtering and clipmap fallback.
- Heat/brine/carbonate/calcite exchange, shallow aquifer and springs, root water/salt/carbon
  budgets, fracture gas/rock pores, moving mineral fragments and 120 Hz undermined-boulder settling.
- Planetary surface charts with poles/seam transport, off-coast relief and boulder windows, routed
  geodesic rivers/drainage, open chart coasts and regional saves preserving canopy/wildlife/carried
  objects; lossless state blocks and exact coast backend switching.
- Jointed hands/grip, food composition/digestion/salt/hydration, deformable shelter panels and
  progressive rain/snow/wind failure, shore crab foraging/evasion and persistence.
- Contact sounds synthesized from impact work, solver-boundary surf aeration audio, tissue/canopy
  optics and wind torque, incremental build dependency tracking and optional ray-query negotiation.

### Completed on the shoreline branch

- [x] Mesh and material based acoustic obstruction and reflection, with local solver inputs for surf,
  bubbles and footsteps.
- [x] Rain, snow, opt-in lightning and delayed thunder. Liquid rain wets plants and the shore.
- [x] Repeatable beach generation, wind-driven fruit fall, carrying, eating and movement costs.
- [x] Foliage distance detail, resolution presets, scale-aware sharpening, shadow-size warnings
  and hardware limits. Added Linux headless builds and a synchronized benchmark.
- [x] [Streamed ground cover](docs/GROUND_COVER.md) follows slope, moisture, canopy shade
  and riverbanks. Grass moves with gusts and footsteps. Forest soils accumulate a layer
  of needles, twigs and leaves. F1 adjusts vegetation density and draw distance.
- [x] Revisited the T3–T12 physics and rendering checks and refreshed the image baselines.

### Physics rebuild and playable systems

- [x] [Fixed-step contacts](docs/PHYSICS_REBUILD.md), rock triangle collision, player jumping,
  wading and swimming, two-way object and water impulses, and [rock fracture](docs/ROCK_FRACTURE.md).
- [x] [Surf sound and cloud lighting](docs/SURF_SOUND.md), [runoff, snow and salt](docs/HYDROLOGY.md)
  and [underwater refraction and lighting](docs/COAST_OPTICS.md).
- [x] [Seeded coastal streaming](docs/PLANET_STREAM.md), local saves, parameter packs,
  excavation, felling, planting, inventory, shelter, fire and [shore crabs](docs/ECOLOGY.md).
- [x] [GPU instancing and render budgets](docs/RENDER_BUDGET.md), [seam fuzzing](docs/SEAM_TESTS.md)
  and a separate [two-stage orbital survey](docs/MISSION.md).
- [x] Restored [granite relief and grain contrast](docs/ROCK_DETAIL.md). Four repeatable
  Vulkan captures check the golden-shore boulder in backlight and direct sun.
- [x] [Wind-driven spray, moving foam and reflective wet sand](docs/SURF_OPTICS.md),
  [multiple scattering and cloud droplet spectra](docs/CLOUD_LIGHT.md).
- [x] [Two-way regional weather, reactive gas transport and lighting](docs/REGIONAL_WEATHER.md)
  around the active coast. Start with `--live --exec "set weather.regional 1"` to
  enable the 32 km grid. The 8 km grid remains the default.
- [x] [Shorebird hunting and flight](docs/SHOREBIRDS.md), [canopy competition and
  regeneration](docs/SUCCESSION.md), and [camp storage, crafting, drinking and illness](docs/FIELD_PACK.md).
- [x] [River sedges](docs/RIVER_SEDGE.md) root in the finite bank aquifer, respond to
  submergence and salt, and grow a second generation from carried or fallen spikes.

### Still to do

- [ ] Measure the RTX 2050 more rigorously: record exact output resolution, duration,
  thermals, native 4K and adaptive outputs, and ray-query cost on a supported discrete GPU.
  The default-viewer user report is in [the frame budget](docs/RENDER_BUDGET.md); native 4K
  and ray tracing remain unmeasured.
- [ ] Verify sustained 4K60 and full suites on native Windows with real audio playback and on
  more GPUs; measure 4320p/shadow-atlas memory limits and thermals. `releases/tideline.exe`
  and `releases/README.txt` are refreshed from source `d9e213c`; full verification of that
  binary is still open.
- [ ] Re-run the suites and refresh verification numbers in `docs/PHYSICS_REBUILD.md` and
  `docs/SHORELINE.md`.
- [ ] Test water and vegetation continuity over longer routes and across
  terrain resolutions.
- [ ] Expand the camp economy to settlements and continue the
  long-term research backlog.

See the full [TODO / priority fixes](docs/TODO.md) and [scope and open work](docs/PHYSICS_REBUILD.md)
for limits by subsystem.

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
- **Small, portable, deterministic.** One executable, seed-based generation and headless tests.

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
