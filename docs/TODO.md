# Tideline Engine — TODO / Roadmap

## NOW — Game-breaking bugs & stability (top priority)
- Extreme-state robustness (wind.speed=1000, sea level=5 m):
  - Giant flat green terrain/water polygon when water rises / camera goes underwater.
  - Grid-scale checkerboard/spike wave fields from unbounded displacement/steepness.
  - White "snow blanket" foam saturation over terrain/water at extreme forcing.
  - Dark-blue/clear 1 cm "fake water" banding: discontinuous Fresnel/normal/mask transitions and
    swash↔ocean dual-representation seam. Replace threshold masks with continuous physical state and
    footprint-filtered wave normals.
  - Camera underwater detection/seam correctness at arbitrary sea level.
- Persistent wetness / drying:
  - Rocks/sand must stay wet after submersion and dry gradually (evaporation timescale + capillary
    fringe + seepage), not flip dry instantly when water recedes.
  - Canonical shore state (W2) must persist and drive terrain/rock/ocean/audio consistently.
- Integrate & verify W1 (optics/wind waves), W2 (shore state/rocks), W3 (foam population),
  W4 (audio), W5 (terrain/clouds/sun/perf); resolve FrameUB/UboData/bindings conflicts.
- Finish real audio (not proxy-driven):
  - Non-stalling GPU compute downsample readback (32×20 tiles, triple-buffered, ~20 Hz):
    foam layers/air, bubble number/radius, breaker intensity, TKE, flow speed, wetness.
  - Drive surf/breaker/foam/bubble audio from solver state; feed canonical rock/material geometry
    into acoustic occlusion/reflection (replace old ellipsoids/heightfield).
- Performance validation on idle GPU (RTX 2050 target: 4K 60 via upscaling; Iris Xe 1080p 60 reduced)
  with no competing worktree builds running.
- Swash/selftest regression: stable conservation, deterministic hashes, updated baseline suite.

## NEXT — Make it a game, not just an engine (reference benchmark gap)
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
