# Tideline Engine — TODO / Roadmap

## Priority fixes / open items (read this first)
- [x] **Rock surface detail.** The [granite geometry and shader audit](ROCK_DETAIL.md)
  found loss of intermediate relief under filtering. The corrected shade and slopes
  passed four close-up and relighting checks on the Intel HD 630 and Radeon RX 640.
- [x] **Ray tracing in active lighting.** [Local sun and sky rays](RAY_LIGHTING.md) use
  `TriangleScene` geometry. The F1 toggle and `render.rayTracing` command use the same
  setting. The software ray driver and raster fallback passed image and runtime tests.
- [x] **Profile individual passes and change the viewer defaults.** See
  [timings, settings and test commands](RENDER_BUDGET.md). The viewer starts at up
  to 1600 × 900 and targets 60 fps. The screenshot path retains fixed resolution.
- [x] **Default-viewer user check on the RTX 2050.** The user reported "it actually was stable
  60 fps this time on default settings" on the RTX 2050 that previously ran the fixed 4K viewer
  at 4–30 fps. The viewer default fits the desktop up to 1600 × 900 with adaptive scene
  resolution targeting 60 fps. This is one non-benchmark user report: exact output resolution,
  duration, thermals, native 4K and ray-tracing cost were not recorded (see
  [frame budgets](RENDER_BUDGET.md)).
- [ ] **Measure the RTX 2050 rigorously and record ray-query cost.** Verify native 4K and
  adaptive outputs separately on that GPU, recording exact resolution, duration and thermals.
  Record ray-query cost on a supporting discrete device.
- [ ] **Native Windows / release verification.** Run the full feature + physics suites on native
  Windows with real audio playback, verify 4K60 (and 4320p / 16K–32K shadow atlas memory + thermals),
  and test more GPUs. `releases/tideline.exe` + `releases/README.txt` are refreshed from source
  `d9e213c` (7,995,392 bytes, SHA-256 `99e1508d3f141de618a94d1d82401cf9c146d0ff6ab8a9bec34e43838ec804c0`),
  but that binary has not been through the full suites, real audio playback or 4K60 verification.
  The older `94c3206` 4.8 MB and `a27ea8e` 6.11 MB build notes are historical.
- [ ] **Refresh verification docs.** Re-run suites after the latest pass and update the numbers in
  `docs/PHYSICS_REBUILD.md` / `docs/SHORELINE.md`; the recorded 18 feature + 27 physics suite pass
  counts predate the newest commits.
- [ ] **Known scope limits to extend:** coupled chemistry/weather is a real but limited slice
  (heat/brine/carbonate/calcite/air/gas, Kessler/droplet weather — not general multi-species
  chemistry or a global climate model); planetary charts are bounded local streaming, not yet
  arbitrary-length nested-resolution continuity; hands/crabs/shelter fabric are simple single-model
  implementations.

## DONE — Physics engine overhaul started (backup + engine core)
- Backup tag backup-physics-pre-overhaul / branch legacy-physics-pass3 + tar archive.
- New independent physics engine core src/physics/engine (fixed-step real-time loop, material-derived
  spawn, solar-system gravity sources, mutual gravity, drag/buoyancy, universal pair kernels,
  tracked force comparison, snapshots, fields) + engine_core_test PASS.
- DONE: cellular biology/genetics/evolution layer: genome->phenotype, Monod/Q10/O2 metabolism,
  mass-conserving growth/division/mutation/death/decay, chemotaxis, nutrient/oxygen/toxin fields
  with diffusion+advection, selection verified; biology_test 0 FAIL.
- DONE: electromagnetism + coherent optics/lasers: broadband complex permittivity (Lorentz/Drude),
  skin depth/plasma reflection, 2D Maxwell FDTD (verified speed c/n), Einstein A/B, cavity threshold/
  lifetime, two-level rate equations with stimulated emission, Gaussian beam, Schatzlow-Townes;
  electromagnetism_test 0 FAIL.
- DONE: ab-initio atomic/quantum chemistry slice: hydrogenic orbitals, Gaussian integrals,
  STO-3G Hartree-Fock SCF for H2/H2+ (H2 equilibrium 0.714 A, binding 5.02 eV vs STO-3G atoms);
  quantum_chem_test 0 FAIL. Minimal basis/closed-shell RHF only (not general QMC/DFT/QFT).
- DONE: engine-owned atmosphere/cloud microphysics layer: moist thermodynamics, saturation
  adjustment + latent heat, Kessler autoconversion/rainout, cloud LWP/reff optical depth coupled
  to two-stream RT, 2D advection grid; atmosphere_test 0 FAIL.
- DONE: solid mechanics layer: soft-body Hookean bonds/fracture, material E/tensile strength,
  granular bed excavation + angle-of-repose avalanche, engine fractureBody (mass/momentum
  conserving fragments); mechanics_test 0 FAIL.
- DONE: engine-owned thermo/chemistry layer: conserved enthalpy + phase change latent heat
  (melt/boil pinning), conduction/radiation, fluid advection, Arrhenius reaction networks with
  element/mass balance and heat release; thermo_chem_test 0 FAIL.
- DONE: engine-owned optics layer (wave+particle duality: photon interactions/Compton/photoelectric/
  pair production, Sellmeier/Fresnel/Snell/thin-film/double-slit/Rayleigh/Mie, spectral water +
  bubble population optics, two-stream radiative transfer); optics_test 0 FAIL.
- DONE: granular/particle layer: Coulomb friction torque at contacts, quaternion rotation/angular
  inertia, impulse-at-point, Brownian fluctuation-dissipation, relativistic Boris particle pusher +
  two-body decay kinematics; tests PASS.
- DONE: engine-owned foam/bubble population state in FluidGrid2D (Ft/Fr/Gb/Nb/Ns/age, advection,
  Froude entrainment, buoyant rise, Epstein-Plesset dissolution, burst/raft decay, caps; tests PASS).
- DONE: physics-engine-owned FluidGrid2D conserved shallow-water field (Rusanov, CFL, walls,
  wind stress, Manning friction) + body water drag/buoyancy coupling; fluid_grid_test 0 FAIL.
- NEXT: migrate live renderer/swash/shore/foam/audio state & pipelines into physics engine ownership;
  remove legacy renderer solver plumbing/proxies; GPU backend parity; universal fields.

## DONE — Universal physics v0/v1 kernel libraries (reference; not yet live)

- 118-element effective reference table + CODATA constants + derived substance properties
  (London C6/LJ/Hamaker/surface energy/cohesion), semi-empirical nuclear binding + weak decay hook,
  pairwise gravity/Coulomb/dispersion/capillary/Hertz-contact, tracked force accumulator with
  mandatory dominant-force comparison; standalone test 0 FAIL. Still needs integration + GPU parity.

## Graphics controls

- Implemented F1 output presets, render scale, contrast recovery, cloud quality, reflections,
  post settings, shadow resolution with VRAM estimates, fallback and live resize.
- Done: four budgeted light-space shadow clipmaps and receiver-selected 16K/32K paged sun shadows
  with guttered filtering + clipmap fallback (`SUN_PAGES.md`), and optional ray queries
  for direct and diffuse lighting (`RAY_LIGHTING.md`).
- Remaining measurements include ray-query speed on discrete hardware and native Windows 4K60.

## DONE — Pass 3 merge/fixes (committed on main)
- W1 optics/wind WaveUB, W2 shore state/rocks, W3 foam population, W4 acoustics, W5 clouds/terrain/post merged.
- FrameUB 60 slots, scene/swash/shore bindings merged; foam saturation/bubble opacity/far-whitecap dots fixed;
  rock detail/terrain lighting recovered; foam lacy optics; world-space clouds + post fly-through/whiteout.
- Recent commits: 49eae02 (W3 merge), 9523f49, 2ad5366, 5652584, d2572a6, 4e7bb5f.

## Playable physics and world update

See [implementation, tests and remaining work](PHYSICS_REBUILD.md) and the [controls](../README.md#controls).
The older milestone notes below are historical. The universe section is a research backlog.

- [x] Fixed-tick rigid contacts, buoyancy, two-way swash impulses, player collision and movement.
- [x] [Tool damage and rock fragments](ROCK_FRACTURE.md), excavation, woody plant cutting,
  planting, stowed inventory, shelter, fire, exposure, spoilage and tool repair.
- [x] [Coastal sectors](PLANET_STREAM.md), player and region checkpoints, validated parameter packs.
- [x] [Snow, melt, runoff and salt reservoirs](HYDROLOGY.md), [surf emitters and cloud lighting](SURF_SOUND.md).
- [x] [Shore crab ecology](ECOLOGY.md) and an independent [orbital mission](MISSION.md).
- [x] [Scene budgets and instancing](RENDER_BUDGET.md), [underwater lighting](COAST_OPTICS.md)
  and [storm, checkerboard and shoreline tests](SEAM_TESTS.md).

## DONE — latest physics rebuild pass (88a9b48..a27ea8e)
- **Audio:** contact sounds synthesized from impact work (`docs/CONTACT_SOUND.md`): sand blade/drop,
  wood chop/prune, rock strike, settling boulder, shelter timber/roof impacts; surf plume/aeration
  tracing and blended coastal-solver acoustic boundary; solver-resolution coast snapshot/backend
  switching; 32x20 tile readback preserved.
- **Clouds/weather:** advected cloud water/ice rendered continuously across sky/sea/shadow/aerial
  passes (`docs/LIVE_CLOUDS.md`, `CLOUD_TRANSPORT.md`); droplet size/rain/radiative extinction
  (`DROPLETS.md`); restartable density-weighted atmosphere coupled to coastal heat/water/optics
  (`COAST_WEATHER.md`); cloud shadows retained.
- **Water/foam/optics:** advected foam material displacement/age with anchored microstructure and wet
  rims (`FOAM_MATERIAL.md`); breaker-driven wind whitecaps; filtered short waves and dispersive
  capillary variance; spectral ocean scattering, refracted light, aerial scattering; open coastal
  boundaries on planetary charts and spectral deep ocean on both backends (`OCEAN_EDGES.md`);
  water appearance pre-pass and CPU/GPU display remap tests.
- **Planet/surface:** deterministic Earth-centred surface charts and seam/pole transport
  (`SURFACE_ROUTE.md`); off-coast relief and boulder windows (`SURFACE_RELIEF.md`,
  `SURFACE_PLANTS.md`); geodesic river mouths and connected-basin runoff/erosion (`RIVER_CHART.md`,
  `DRAINAGE.md`); chart travel preserving regional physics/carried objects (`--surface`,
  `--river`, `--travel`).
- **Coupled solids/chemistry:** heat, brine, carbonate/calcite, dissolution energy advected through
  sand/roots/aquifer (`CARBONATE.md`, `CAPILLARY_WATER.md`, `MATERIAL_COLUMN.md`); fractured rock
  pores hold compressible air/brine/heat and pressure-driven vents (`FRACTURE_GAS.md`); moving
  spinning mineral fragments; undermined boulders settle at 120 Hz with buoyancy/drag/impact work
  (`ROCK_SUPPORT.md`, `ROCK_WAKE.md`).
- **Life/gameplay:** shoot/root junction integrity, root/crown exposure, seed dispersal and bounded
  recruitment (`SUCCESSION.md`, `ROOT_GEOMETRY.md`); tissue water/salt/carbon balance and wind
  torque; leaf veins/cuticle and organ optics (`FOLIAGE_OPTICS.md`, `TISSUE.md`); shore crab
  foraging/evasion and persistent poses (`ECOLOGY.md`, `FORAGING.md`); jointed hands/grip/load
  transfer (`GRIP.md`); food composition/digestion/salt/hydration across saves (`NUTRITION.md`);
  deformable shelter panels with rain/snow/wind/footings/progressive failure (`FABRIC.md`,
  `CAMP_FRAME.md`).
- **Rendering/persistence/tooling:** four budgeted light-space shadow clipmaps plus
  receiver-selected 32K sun shadow pages with guttered filtering and clipmap fallback
  (`SUN_PAGES.md`, `RENDER_BUDGET.md`); grain-scale mineral/moisture detail; foliage pose delta
  upload; lossless sparse state blocks (`STATE_BLOCK.md`), regional saves and exact coast backend
  resume (`CPU_COAST_ARCHIVE.md`, `COAST_REMAP.md`, `PLANT_ARCHIVE.md`); optional Vulkan ray-query
  negotiation and budgeted triangle acceleration structures for active lighting (`TriangleScene`),
  and incremental build dependency tracking.

## Remaining engineering work
- **Audio.** Contact-work synthesis, plume tracing and solver boundary blending are in.
  [Multiple-edge diffraction](AUDIO.md) follows terrain, rock and moving triangles.
  Native Windows playback, additional contact materials and lateral paths remain open.
- **Clouds and weather.** Moving clouds, droplet spectra, radiative extinction,
  restartable moist atmosphere and [marine salt transport](MARINE_AEROSOL.md) are in.
  The [diffuse lighting solve](CLOUD_LIGHT.md) integrates repeated collisions in
  each cell and exchanges light across the local weather grid. The optional
  [32 km domain](REGIONAL_WEATHER.md) exchanges water and heat with the
  local atmosphere and supplies regional lighting. [Ozone and nitrogen
  oxides](REGIONAL_WEATHER.md#nitrogen-oxides-and-ozone) react under
  changing sunlight and cross the same grid boundaries. Finer angular
  sampling, aerosol species beyond sea salt and long-run weather validation
  against observations remain open.
- **Coupled water/chemistry.** Coastal heat/brine/carbon/carbonate, shallow aquifer/springs, root
  uptake and rock-pore gas/heat are coupled and persisted. Still open: full reactive multi-species
  chemistry, quantitative conservation audits across every transition, and oceanic-scale coupling.
- **Planetary terrain.** [Excavation and backfill](REGION_CACHE.md#excavation-across-a-chart-boundary)
  persist across overlapping surface charts. Tests cover 6,000 visits and 11 survey
  resolutions. Water, vegetation and atmosphere still need continuous evolution
  across long routes and transitions between simulation resolutions.
- **Rendering.** 32K paged shadows, clipmaps, grain detail, moving clouds and scene-resolution
  colour/lighting and optional ray-query contact shadows are in. Deeper GPU profiling on native
  Windows, larger forest workloads and sustained 4K60 remain open.
- **DONE — extreme-state verification retained:** `tests/extreme_state.py` (4/4), swash T0/T2,
  selftest and the expanded feature/physics suites listed in `PHYSICS_REBUILD.md` (friend's release
  notes report 18 feature + 27 standalone physics suites passing on Linux/Radeon RX 640; native
  Windows real-audio and other-GPU coverage still open).
- **DONE this pass — extreme-state robustness tests:** `tests/extreme_state.py` exercises hurricane
  wind 1000 / sea 5 m / max foam entrainment / extreme aerial camera; 4/4 pass with finite sim stats,
  clean exit, no validation/NaN lines.
- **DONE this pass — verification cleanup (partial):** selftest minimize/restore retry hardened;
  `--selftest` 31 PASS / 0 FAIL; `tests/run_swash_tests.py` T0 static checks modernized for the new
  coastal engine/GPU shader + log parser + sparse-foam thresholds, T0 26/26 and T2 98/98 PASS.
  See [shoreline measurements](SHORELINE.md) for the current T3–T12 checks and render baselines.
  Sustained 60 FPS at 4K remains open.
  - Single universal canonical state across renderer/solver/collision/audio/save; eliminate remaining legacy paths.
  - Generalize rigid contacts to deformable bodies, continuous erosion, moving clasts,
    gas flow through cavities, and coupled heat, reaction and seepage fields.
  - Expand the seam suite across drivers, viewing angles, long integrations and changing tides.
- **Verification.** Test on more drivers/devices, native Windows real audio, multi-GPU and
  thermally stable 4K targets; run all new feature/physics suites on Windows.
- **Remaining visual polish:** exact wide-angle cloud multiple scattering, close-up material fidelity
  (roots/rock pores/aged foam), biome variety and large-forest LOD performance.

## LATER — Game/content tier (user will direct tiers after physics core; reference benchmark gap)
- Harvest and gusts can detach plant parts. Walkers can carry/drop an object and consume
  part of its stored food. Energy, hydration, wetness and fatigue feed back into movement.
- Done since this note: jointed hands/grip, branch-by-branch fracture, food composition/digestion/
  salt/hydration, seed dispersal/recruitment, crab foraging and shelter fabric failure.
- [Shorebirds](SHOREBIRDS.md) hunt crabs, avoid obstacles and take flight.
  Their territories and food reserves persist on return visits.
- [Field supplies](FIELD_PACK.md) add a carved bowl, canteen, heat transfer, drinking,
  delayed illness and timber supplies shared by shelter, tool and fire construction.
- [Forest succession](SUCCESSION.md) now accounts for shade, dieback and local recovery.
  Settlement production, trade and broader species interactions remain open.

## DONE — Procedural cellular foliage / vegetation system
- Engine module `src/physics/engine/foliage.{h,cpp}` (STL-only, no renderer deps):
  - plants built from explicit cells: meristem, xylem, phloem, bark, palisade, spongy epidermis,
    root, root-hair; meristem division events drive architectural growth (nodes/leaves/roots) paid
    from photosynthetic carbon; species: dune grass, beach shrub, coconut palm, coastal pine.
  - live physiology: root water uptake from soil moisture, transpiration/VPD, turgor/wilting,
    carbon fixation/respiration/starvation, chlorophyll synthesis/senescence, leaf abscission,
    salt-spray accumulation/burn with rain wash-off, frost/heat stress, phototropism (leaf blade
    normal tracks sun via cell/tissue state), wind spring-damper biomechanics with catastrophic
    wood breakage, rain wetting/drying, player push coupling.
  - deterministic seed growth; unit test `tools/physics/foliage_test.cpp` 38 PASS / 0 FAIL.
- Renderer integration `shaders/foliage.slang` + pipelines:
  - static procedural vegetation mesh built from engine architecture (tubes for stems/roots,
    ribbons for grass/broadleaf/needles, rachis+leaflets for palm fronds) with GPU node/plant SSBO
    snapshots; ~180 plants / 120k cells / 15k nodes / 146k tris; main + shadow passes.
  - bark texturing, leaf cell mosaic/veins, species greens, senescence/salt necrosis, wet cuticle
    gloss, backlit translucency, cloud shadows, atmospheric fog.
  - live weather coupling: interactive feeds LivePhysicsRuntime temperature/humidity/rain/cloud/sun/
    sea level/soil/salt/player push into botany engine every frame; `foliage.enabled/density/growth/
    windResponse` params + F1 Simulation controls.
  - synoptic maritime front (`weather.variability`, `weather.frontPeriod`): passes over the coast
    (~60 s cycle): ramps wind with gusts, lowers/thickens clouds, drops temperature, raises humidity
    and drives rain intensity -> foliage bends/wets/washes salt/changes turgor + cloud shadows + rain
    audio + sea state; weather3d stepped ~2 Hz wall-clock with cached diagnostics (stable ~69 s).
  - coastal solver readback (`swAudio`: foam/shore flow/wave energy) couples into salt spray and
    root-zone wetting; foliage full physiology/wind step runs at 20 Hz with per-frame shader flutter.
  - DONE: coastal tile readback now also reduces shoreTex (wetness, bed dz, wet+foam) into a
    second 32x20 tile stream; every plant samples its local tile -> root-zone soil moisture,
    sand burial/erosion stress (dz), local salt multiplier; validated by foliage_test 40/0
    (local solver wetness turgor & burial senescence tests).
  - terrain grass substrate upgraded to multi-scale clumped sward/soil-gap/blade-streak shading;
    bark/leaf micro-normals, vein hierarchy, base-to-tip gradients, stronger wet gloss/backlight.
- DONE: reproductive/storage tissues built from cells (`Petal`/`Fruit` cell types): shrub flower
  clusters (palette white/pink/yellow/lavender + yellow centres), dune-grass seed heads (culm +
  spikelets), coconut clusters on palms, pine cones on coastal pines; rendered by tissue-specific
  shaders (petal/centre, straw grain, green-brown coconut husk, cone scales) with wet gloss/backlight.
- DONE: coastal tile readback second stream (shore wetness, bed dz, wet+foam) feeds per-plant local
  soil moisture, sand burial/erosion stress and salt multiplier; foliage_test 44/0 (adds local
  wetness/turgor, burial senescence, reproductive tissue checks).
- DONE (caveats pass):
  - Performance: geometry budget 266k -> 181k tris (reduced flower petals, seed-head spikelets, palm
    leaflets, grass segments; trimmed plant counts); triangles grouped into 24 m spatial cells and
    frustum/shadow distance-culled per range in main + shadow passes; 20 Hz physiology with
    per-frame upload; GPU ~15 ms at 960x540.
  - Harvesting: `E` harvests nearest flower / seed head / coconut cluster / pine cone; engine detaches
    it into a free rigid ballistic body (`DetachedPart`: mass, velocity, quaternion + angular velocity,
    gravity, wind drag, ground/water contact, bounce/friction/resting), re-posed through snapshot
    nodes with terrain-height callback; console status shows what was harvested; tests added.
  - Leaf collision: foliage vertex shader now samples terrain height + canonical swash/rock obstacle
    elevation and clamps leaf/frond/flower/coconut/cone vertices above the surface (per-vertex contact).
- [x] [Instanced forests](FOREST_MESH.md), live activation with persistence, and
  [branch and trunk contact](WOODY_CONTACT.md) for the walker and loose bodies.
- Remaining foliage work includes more uses for harvested parts, more species,
  leaf-to-branch collision and visual secondary growth rings.

## SOON AFTER — Visual/world fidelity
- Done: 32K paged sun shadows + clipmaps, grain-scale terrain detail, spectral water/underwater,
  moving volumetric clouds, foliage organ optics, shoreline/foam advection and quality/render scale.
- Extend cellular plants and intertidal ecology to additional species and biomes.
- Profile native Windows rendering and large forest workloads on additional GPUs.

## POTENTIAL IDEAS - Whole-universe engine architecture (expanded)

The end-state is not "a beach plus Mars" - it is one continuous, function-driven universe built from
the same conserved physics kernels from grain scale to cosmological scale. No pre-authored maps;
every region, body and system is generated from deterministic math/state and streams physical state
and detail signals as interest/physics demands.

### Universal streaming / detail-signal system
- Function-driven procedural bounds and interest management: regions exist because mathematical
  definitions and physical state say so, never fixed world bounds.
- Continuous scale hierarchy with no LOD "fakes": grain -> pore -> pebble -> footprint -> boulder ->
  reef -> shoreline -> beach -> biome -> region -> continent -> planet -> moon -> star system ->
  stellar neighbourhood -> galaxy -> observable universe.
- Detail signals increase physical fidelity near the observer and under physical demand; the same
  underlying canonical state is rendered, collided, heard and saved at every scale.
- Seamless transitions between local walkable terrain, orbital/planetary surfaces, solar-system
  navigation and cosmological views with relativistic/time-scale handling.

### Universal state + physics continuity
- Single canonical state (matter, energy, momentum, charge, species, temperature, fields) shared by
  renderer, solver, collision, audio, AI/ecology and persistence; no legacy parallel paths.
- Deterministic bit-exact persistence and tiny math-derived saves/checkpoints across all scales.
- Force-comparison and conservation audits everywhere; extreme-state limits and graceful failure.

### Real water / atmosphere / climate continuity
- One continuous water surface/normal/depth/chemistry field across swash, ocean, lakes, rivers,
  groundwater, ice/snow, clouds and planetary hydrology; spectral participating-medium optics,
  refraction, caustics, bubble/scattering extinction and robust wetting/drying limits.
- Coupled atmosphere: weather fronts, moisture transport, thermodynamic cloud microphysics
  (droplet spectra, rain, snow, hail), precipitation/thunder/lightning, multiple-scattering radiative
  transfer, cloud shadows, wind/storm forcing, hydrology/water cycle, aerosol/dust/salt transport,
  atmospheric entry/ablation and planetary climate models.
- Morphodynamics: Exner sediment transport, longshore currents/undertow, tides, storm surge,
  groundwater seepage, coastal erosion, rock breakage with clasts/cavities/gas release, volcanic and
  tectonic uplift, impact cratering and planetary-scale erosion/deposition.

### Universal chemistry / thermodynamics / materials
- Conserved reactive species/energy fields (salinity, dissolved gases, minerals, nutrients, pH,
  temperature, evaporation/precipitation, oxidation/weathering, combustion, decay) derived from
  elementary reactions, thermo databases and equilibrium/kinetics; scale-adaptive detail.
- Materials from quantum/atomistic-derived properties (condensed matter, fracture, plasticity,
  phase transitions, soil/rock/wood/ice/regolith) with runtime-editable definitions.
- Nuclear/particle hooks for high-energy astrophysical and spacecraft contexts where relevant.

### Procedural universe: planets, stars, galaxies, cosmology
- Procedural planets from first principles: plate tectonics/continental masks, orogeny, erosion,
  hydrology/rivers/coastlines, climate/biome/soil maps, atmospheres/oceans, moons/rings, procedural
  curvature, gravity fields, day/night seasons, weather and biosphere seeding.
- Procedural star systems: stellar birth/evolution/spectral classes, planets/moons/asteroids/comets,
  N-body gravity + perturbations, radiation environments, magnetospheres, solar wind/tides.
- Procedural galaxies/cosmological structure: star formation, dark-matter-like gravitational
  scaffolding, large-scale structure, relativistic/cosmological views and time compression;
  physically motivated approximations clearly separated from solved local physics.
- Real-time scale compression: minutes/hours locally, years/centuries/millions of years in orbital,
  geological and cosmological time; observer/interaction modes over the same state.

### Spacecraft, rockets and off-world engineering
- Player-built rockets/aircraft/structures from universal material/structural/thermo/fluid kernels:
  thrust/combustion/propellant physics, aerodynamics, thermal protection, staging, mass/inertia,
  attitude control, orbital mechanics and transfer trajectories.
- Launch from procedural planets, atmospheric ascent/entry, landing/recovery, orbital rendezvous,
  docking, surface construction; resources extracted/processed via chemistry/thermo data.
- Pressure vessels, life support, radiation shielding, colony growth, vehicles and infrastructure
  simulated by the same mechanics/fluid/thermal/EM/chemistry modules (not scripted props).
- Travel across the solar system, interstellar/interplanetary trajectories and eventually galaxy-scale
  navigation; all destinations procedurally generated, reachable and persistent.

### Life, ecology, civilizations
- Procedural biology (deferred by user until core physics lands): cells -> tissues -> organisms
  with heredity/mutation/evolution, muscles/buoyancy/drag/contact motion, metabolism and emergent
  ecosystems coupled to the same chemistry/energy state.
- Ecology/growth across biomes and planets; agent/non-agent fauna; emergent behaviour; resources and
  food chains; contamination/illness/toxicity from chemistry fields.
- Optional procedural civilizations/settlements at planetary scale driven by same resources/physics
  (never scripted backdrops).

### Modes, interaction, moddability
- Modes as constraints over the same kernels: Sandbox/Creator (free-fly, live definitions, spawn/
  sculpt, export Custom packs) vs Survival (Real built-ins only or Custom packs; physical goals,
  consequences, no numeric HUD; diegetic signs; `~` console).
- Physical interaction breadth: picking up/dropping objects, building, tools, fire, water, food,
  shelter, weather exposure, wear/repair, medicine, farming, crafting - from general kernels, not
  per-object scripts.
- Real-state feedback everywhere: wetness/drying, footprints, sand deformation, bubbles/foam,
  temperature, wear, erosion, structural damage, persistent tiny saves.
- Moddability: every material/creature/planet/environment parameter runtime-editable via `set` with
  emergent consequences; deterministic headless tests/debug views; custom pack export/import;
  reproducible seeds and cross-platform determinism.

### Quantum / fundamental pass (optional later)
- Deeper microphysics where feasible (quantum-derived chemistry/optics/materials, quantum
  computing/information hooks) without harming engine usability; evaluate after core loops exist.
