# Tideline Engine — TODO / Roadmap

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

## MISSING FROM REQUEST — Graphics settings UI
- Proper in-game Graphics settings tab (F1): resolution/render scale, quality tier, clouds/volumetric
  quality, shadows size/cascades, reflections, bloom/exposure/saturation/flare/godrays, FOV,
  RT toggle, texture/shadow up to 32K with warnings, v-sync; wired live to Params/renderer.

## DONE — Pass 3 merge/fixes (committed on main)
- W1 optics/wind WaveUB, W2 shore state/rocks, W3 foam population, W4 acoustics, W5 clouds/terrain/post merged.
- FrameUB 60 slots, scene/swash/shore bindings merged; foam saturation/bubble opacity/far-whitecap dots fixed;
  rock detail/terrain lighting recovered; foam lacy optics; world-space clouds + post fly-through/whiteout.
- Recent commits: 49eae02 (W3 merge), 9523f49, 2ad5366, 5652584, d2572a6, 4e7bb5f.

## NOW — Critical gaps before content
- **Real audio (still proxy-driven):** W4 synthesis/spatial acoustics are physical, but surf/foam/bubble
  sources still use waveEnergy/shoreFlow/foam proxies. Implement non-stalling GPU compute downsample
  readback (~32x20 tiles, triple-buffered, ~20 Hz) of foam layers/bubbles/breaker/TKE/flow/wetness;
  drive acoustic emitters from solver state; feed canonical rock geometry/material table into
  occlusion/reflection (replace old ellipsoid obstacles/heightfield).
- **Clouds (weather3d live coupling active; microphysics/rain still partial):**
  LivePhysicsRuntime steps WeatherModel3D and feeds cloud cover/base/top/wind into sky/cloud UBO;
  remaining: precipitation/rain/thunder, cloud shadows on terrain/ocean, fuller multiple-scattering
  radiative transfer.
  - Currently: precomputed tileable 3D noise + weather map + Beer-Powder/self-shadow march + HG phase +
    calibrated sun/sky ambient; in-cloud post overlay/whiteout tuned with partial neutral lighting.
  - Added: weather3d precipitation -> `LivePhysicsRuntime::rainIntensity` (surface precipitation
    accumulation + column rain mixing ratio) -> AudioParams rain synth feed.
  - Added: cloud shadows on terrain/ocean/rocks (`shaders/cloud_shadow.slang`) sampling the same
    cloud slab/weather map along the sun ray, projecting cloud cores onto the scene and modulating
    direct sun/specular/Fresnel light.
  - Missing: rain/snow visual particles + hydrology/wetness coupling, thunder/lightning, full
    thermodynamic weather state, proper multiple scattering / radiative transfer, cloud microphysics
    droplet spectra in renderer; remove neutral-colour artistic hacks once radiometry is right.
- **Proper procedural planet/Earth terrain generation (big missing system):**
  - Current world is a fixed ~400 m beach heightfield (world.cpp analytic beach/dunes/headlands/boulders),
    not a planet. Need function-driven bounds + streamed regions: plate tectonics/continental masks,
    elevation orogeny/erosion/hydrology (rivers/coastlines), climate/biome/soil maps, procedural
    planet curvature/scale, seamless ocean-atmosphere coupling, detail-signal streaming/LOD (grain → beach →
    region → continent → planet), bit-exact state persistence and fast math-based saves.
- **DONE this pass � extreme-state robustness tests:** `tests/extreme_state.py` exercises hurricane
  wind 1000 / sea 5 m / max foam entrainment / extreme aerial camera; 4/4 pass with finite sim stats,
  clean exit, no validation/NaN lines.
- **DONE this pass � verification cleanup (partial):** selftest minimize/restore retry hardened;
  `--selftest` 31 PASS / 0 FAIL; `tests/run_swash_tests.py` T0 static checks modernized for the new
  coastal engine/GPU shader + log parser + sparse-foam thresholds, T0 26/26 and T2 98/98 PASS.
  REMAINING: rerun/rebaseline T3..T12 + visual baselines, cool-GPU 60-fps optimization beyond
  render scale (4K upscaled at scale 0.25 = 21.5 ms/frame = 46.4 fps: swash 6.5 ms + sky 3.1 ms +
  post 1.7 ms fixed overheads dominate).
  - Single universal canonical state across renderer/solver/collision/audio/save; eliminate remaining legacy paths.
  - General kernels: rigid/soft bodies, granular digging/excavation, contact with mandatory force comparison,
    material fracture/breakage (rock aggregate → clasts/cavities/gas), wood/vegetation structural mechanics,
    coupled fluids/wetness/evaporation/seepage, heat/thermo/chemistry hooks.
  - Robust extreme-state limits (wind 1000 / sea level 5 m checkerboard spikes, giant polygon/seam, foam
    aftermath) and tests.
- **Verification cleanup:** update/rebaseline full `tests/run_swash_tests.py` + docs; fix selftest flaky
  `clean_console_shutdown` when window stays minimized; benchmark cool GPU for 4K60/1080p60 targets.
- **Remaining visual polish:** cloud crispness/above-deck structure, rock geometry/material look closer to
  old, water dark-blue/clear banding/seam continuity, underwater/refraction/caustics, wind whitecap density.

## LATER — Game/content tier (user will direct tiers after physics core; reference benchmark gap)
- Reference benchmark has full interaction breadth already: digging terrain/sand, chopping wood with
  stone tools, plucking plants, eating coconuts, etc. Ours currently has NONE of those object/tool/
  vegetation/consumption systems — we are far behind on gameplay-relevant physics, not just visuals.
- Needed systems: interactive entities/objects layer; hand/tool physics + force comparison; procedural
  vegetation with harvestable/breakable parts (palms, trees, grass, coconuts); wood/stone fracture &
  felling; digging/terrain deformation with material excavation; food/consumption (mass/energy/toxicity/
  hydration); carrying/inventory/diegetic interaction; persistence of all state; ecology/growth.
- Playable activity loop on the beach ("first person on Earth", real-life loop): physical goals and
  consequences driven by the same universal sim; no numeric HUD (physical signs only).
- Core survival/sandbox distinction:
  - Sandbox/Creator: free-fly, live definitions, spawn/sculpt, export Custom packs.
  - Survival: new save → Real (built-ins only) or Custom (explicitly exported content); `~` console.
- Physical interaction breadth: picking up/dropping objects, building things, tools, fire, water,
  food/biology, weather exposure; interactions emerge from general kernels, not per-object scripts.
- Real-state feedback: wetness/drying, footprints, sand deformation, wind/rain, foam, bubbles,
  temperature, wear; persistent world state + fast tiny math-based saves.

## DONE � Procedural cellular foliage / vegetation system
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
- REMAINING foliage extensions: eating/using harvested coconuts/flowers (consumption/content tier),
  more species/ecology succession, GPU instancing/LOD for massive forests, leaf-vs-branch collision,
  visual secondary growth rings.

## SOON AFTER — Visual/world fidelity
- Tree/vegetation system (procedural growth, wind response, materials, ecology) — later per user.
- Improve shoreline, roots, rock close-ups, volumetric clouds, sun/flare, terrain detail, underwater.
- RT on/off toggle; texture/shadow sizes up to 32K with warnings; quality tiers.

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
