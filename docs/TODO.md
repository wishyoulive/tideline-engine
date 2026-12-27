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
  - Missing: real thermodynamic/weather state (humidity, temperature, pressure, condensation/evaporation,
    wind advection from wind field, precipitation), proper multiple scattering / radiative transfer,
    cloud shadows cast onto terrain/ocean, cloud microphysics (droplet spectra, rain), coupling to
    hydrology/water cycle and audio (rain/thunder); remove neutral-color artistic hacks once radiometry is right.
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
  REMAINING: rerun/rebaseline T3..T12 + visual baselines, cool-GPU benchmark (4K headless measured
  116.6 ms/frame = 8.6 fps on RTX 2050; main pass 79.5 ms, refl 19.3 ms � needs render-scale/optimization).
- **Physics engine perfection (user priority before content):**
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

## SOON AFTER — Visual/world fidelity
- Tree/vegetation system (procedural growth, wind response, materials, ecology) — later per user.
- Improve shoreline, roots, rock close-ups, volumetric clouds, sun/flare, terrain detail, underwater.
- RT on/off toggle; texture/shadow sizes up to 32K with warnings; quality tiers.

## POTENTIAL IDEAS — Universal engine architecture
- **Universal streaming/detail-signal system (replaces "solar system feature" framing):**
  - A function-driven procedural bounds/interest system: regions are generated from math/state, never
    pre-authored maps or fixed bounds. Each region owns physical state and broadcasts
    render/simulation/audio detail signals as the player approaches or physics demands it.
  - Close-up detail increases from the same underlying state (not swapped LOD models/fakes): grain →
    footprint → pore → boulder → shoreline → beach → region → continent → planet → orbit/Mars.
  - Scale is continuous; space is simply larger bounds using the same kernels and signals.
- **Universal state:** single canonical bed/water/wetness/foam/sediment/material/rock state shared by
  renderer, solver, collision, audio, saving; eliminate legacy parallel paths.
- **Real water continuity:** one continuous water surface/normal/depth across swash/ocean; spectral
  participating-medium optics/refraction/caustics/bubble extinction; physically robust limiting.
- **Universal chemistry/thermodynamics:** conserved species/energy fields (salinity, gases, minerals,
  pH, temperature, evaporation, precipitation, oxidation/weathering, decay) from elementary reactions
  and thermo data; detail scales with proximity/time, no LOD rules.
- **Procedural biology:** cells → tissues → organisms with heredity/mutation/evolution and
  physics-driven motion (muscles, buoyancy, drag, contact); emergent new organisms; ecology coupled
  to same chemistry/energy state.
- **Morphodynamics/weather:** Exner erosion/deposition, longshore currents/undertow, non-hydrostatic
  dispersion, tides, groundwater seepage, rock breakage with clasts/cavities/gas release, dynamic
  weather fronts/rain/storms; sky/clouds/water/audio seeded from same weather state.
- **Scale/space:** procedural continents/planets/biomes; orbital mechanics, real time scale;
  player-built rockets with thrust/mass/aerodynamics/thermal physics; Mars reachable.
- **Modes as constraints over same kernels:** survival/building/exploration/ecology/chemistry/space
  are interfaces over universal physics, not separate niche code paths.
- **Moddability:** every material/creature/planet/environment parameter runtime-editable via `set`
  with emergent consequences; deterministic headless tests/debug views; custom pack export/import.
- **Quantum pass (maybe / later):** deeper microphysics realism where feasible (quantum-derived
  chemistry/optics/materials) without making the engine unusable — evaluate after core loops exist.
