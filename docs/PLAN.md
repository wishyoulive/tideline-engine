# Tideline Engine — Plan

A real-life simulation engine. Everything visible is simulated/calculated on the fly from math,
physics and chemistry; no assets, no loading screens, tiny saves, standalone desktop binary.

## Non-negotiables

1. **Generality over scenes.** No beach-specific code paths. Terrain, water, materials,
   atmosphere, vegetation, particles, physics, chemistry, biology, UI and renderer are general
   engines taking definition data. Acceptance gate: every pillar must work in at least two biomes
   (beach + forest/river) before it is called done.
2. **Everything is parameterized and editable at runtime.** No simulator constant baked into a
   kernel. Parameters live in a typed registry with units/metadata; the console, Creator mode,
   mod packs and scripts mutate them and the running simulation reacts immediately.
   - Example: `set player.muscle.punchForce 1e20 N` → same force/contact/stress kernels:
     attacker's own hand/arm tissues fail unless `player.tissue.*.strength` is also raised;
     target fractures/craters; air/ground shockwaves, heat, debris follow from conservation.
   - Nothing above is a special-case branch; it is a consequence of general kernels.
3. **Force comparison everywhere.** Lifting, carrying, dragging, pulling plants, chopping,
   carving, digging, climbing, injury, tool wear, structural failure are force/work/energy vs
   strength/toughness/friction comparisons on shared state. No "press E to pick up" magic.
4. **Universal rules, adaptive resolution.** Chemistry/physics rules and conservation hold
   everywhere. Resolution and update frequency adapt to activity/observation with deterministic
   catch-up; close-ups reveal microstructure derived from the same state. Never different physics
   for distant things.
5. **Robust renderer.** HDR, procedural materials, compute-driven fields/particles, shadows,
   reflections (planar/SSR now, optional hardware RT), post chain, temporal AA, headless
   screenshot + benchmark mode, clean fallbacks. Renderer knows nothing about "beach".
6. **Standalone deployable executable.** One self-contained exe per OS (Win/Linux); shaders and
   numeric tables compiled in; no asset folder, no installer, no runtime deps beyond GPU driver.
7. **Small build.** Everything procedural. Curated numeric tables/mechanisms are data, not assets.
8. **Moddable.** Built-in definitions + user packs; Real survival loads built-ins only, Custom
   loads exported/imported packs; per-world enabled mods; hot reload where safe; schema versioned.

## Architecture (one direction of dependencies)

```
src/
  core/       types, math (double world coords, local floats), units, rng, jobs, logging, time
  data/       parameter registry (schema, units, metadata), definitions, packs, save/load
  command/    console, expression evaluator, scripting bindings, undo/redo, event log
  platform/   Win32/Linux window, input, filesystem, timers
  gpu/        Vulkan 1.3 (volk/VMA): device, memory, pipelines, descriptors, compute, readback
  render/     frame graph, passes, HDR, sky/atmosphere, terrain, water, materials, vegetation,
              particles, shadows, reflections, RT hooks, post, UI overlay, screenshots
  sim/        generic kernels + scheduler (active sets, adaptive stepping, invariants)
    matter/   materials, bonds/fracture, rigid/soft/granular/fluid, thermal, contact
    chem/     element/compound ledger, thermo tables, kinetics/equilibrium, optics/appearance
    bio/      genome, morphogenesis, cells/tissues, physiology, heredity/evolution, behaviour,
              procedural animation
    fx/       multiphase particle framework (dust, sand, spray, mist, foam, smoke, embers)
  world/      terrain/geology, climate, hydrology, biome definitions, 1:1 planet chunks, time
  game/       modes (survival/sandbox/creator), player body, tools, building, crafting, cheats
  audio/      procedural synthesis, spatial mixer
shaders/      Slang sources → SPIR-V (embedded)
data/         numeric tables + built-in definitions (compiled in)
tests/        invariants, conservation, golden frames, determinism, biome-swap gates
tools/        build scripts, profilers, bakers (offline: Cantera/PHREEQC/PySCF etc., never shipped)
docs/         plan, architecture, realism gates, parameter reference (generated)
```

## Build / toolchain

- Portable **Zig** (bundles Clang/LLVM + libc++): `zig c++ -std=c++20` → single exe; no Visual
  Studio, no CMake install. Build driver: `python build.py` (shader compile with Slang, embed
  SPIR-V, compile/link, standalone check).
- Graphics: dynamic Vulkan via volk + VMA; Slang shader compiler; Win32 window first, Linux later.
- Dependencies vendor only small permissive libraries; offline chemistry/MD tools bake numeric
  tables and never ship.
- `tools/bin/` (Zig, Slang) is machine-local and gitignored; fetched with retry/resume scripts.

## Parallel engine pillars (concurrent, shared contracts first)

0. Foundation: math/units, parameter registry, definitions/packs, console, world state,
   GPU + render graph, screenshot/bench/test harness, biome-swap test scene (beach/forest/river).
1. Terrain & geology: heightfield + erosion + strata + cliffs + dunes + soil depth + geology.
2. Hydrology/fluid: ocean, swash, rivers, lakes, puddles, rain — same solvers, different BCs.
3. Atmosphere/lighting: physical sky, sun, clouds, weather, fog, dust haze, time-of-day.
4. Materials & appearance: composition/microstructure → PBR, procedural detail, wetness/patina.
5. Particle/FX engine: dust, saltation, spray, mist, foam, smoke, embers, bubbles, rain.
6. Matter/physics: bonds, fracture, rigid (Jolt optional later), soft/MPM, granular, heat, tools.
7. Chemistry: element ledger, thermo/kinetics/equilibrium, phases, microstructure, optics.
8. Biology: genome→development→cells/tissues→organisms→heredity/evolution, procedural animation.
9. World/biomes/planets: 1:1 procedural continents, climate, chunk streaming, orbital layer.
10. Gameplay/UI: survival/sandbox/creator, physical-sign HUD, journal, crafting/building, console.
11. Audio: procedural ambience/surf/wind/wildlife/impact, spatialization.

Every pillar: pure library + tests + parameters exposed; renderer consumes generic scene data.

## Tonight's vertical slice (first test scene, not a special case)

Procedural sunset beach rendered in C++/Vulkan:
- physical sky LUT (Rayleigh/Mie sunset, clouds), HDR post (bloom, ACES, grade, grain),
- procedural terrain/wet sand (composition-driven appearance, film reflection, ripples),
- ocean with swell/breaking/swash, thick foam, translucency, reflections + sun glitter,
- procedural boulders (granite, wet line, shadows, planar reflection),
- GPU dust/salt/spray particles (sub-pixel energy-conserving, forward scattering),
- first-person walking camera, presets, standalone exe, headless screenshot + benchmark,
- settings/console seed (sun, wind, waves, exposure, render scale, shadow size, etc.),
- general parameter registry + command console from the start (`set`, `get`, `list`, `describe`).

Then (while keeping beach/forest swap gate green): forest biome on the same systems, fire/smoke,
tools/cutting/carrying/carving/uprooting via generic force/bond kernels, chemistry ledger,
bio/evolution, streaming continents, space layer, audio, Creator/Survival saves & packs.

## Verification gates

- Build: zero warnings where practical; `zig c++`; shader compile errors fail build.
- Runtime: Vulkan validation clean (debug), no NaN/Inf in sim state, deterministic seed replay.
- Conservation: elements, charge, mass, momentum, energy (with sources/sinks accounted).
- Physics/realism tests: heavy rock lift/roll, carve groove + split, pull plant (uproot vs snap
  across moisture/root depth), wet-sand slope, fire moisture spread, shockwave scaling, self-injury
  on extreme actuator force.
- Parameter torture: extreme values must either give physically meaningful results or report
  clear out-of-domain diagnostics — never silent NaN/explosion or silent clamping.
- Render: screenshot regression on beach AND forest/river; frame-time budget on RTX 2050;
  standalone exe copied to empty directory runs; optional RT toggle; 4K output scaling.
