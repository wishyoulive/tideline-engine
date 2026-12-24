# RSI run 2026-12-23T20-38-51-823Z-8820c3

**Objective:** Tideline Engine (native C++20/Vulkan coastal life sim, repo c++_build, commit 46cce93) is a physics-first, asset-free engine that must become truly universal and visually/audibly realistic. This is a PLANNING/MATH/RESEARCH ONLY collaboration: do NOT edit any files. Five workers must collaborate through the shared discussion file, research externally (use web/curl/docs where useful), derive equations, debate, and converge on concrete implementable plans for all current major gaps: (1) water/sky optics/reflections are unrealistic (water too blue or olive, Rayleigh/sky white balance off, reflections do not show correct sky/clouds/rocks, bright blowouts), wind speed does not change waves (fixed swell spectrum, no wind-sea coupling; ocean render and swash boundary must stay matched); (2) engine is not universal: rocks are not multi-phase solid aggregates (clasts/matrix/cement/porosity/strata/fractures/moisture), can't break/have holes/bubbles/erosion, terrain/rock/shore/foam/wind/sand/water share no canonical state; (3) foam is one scalar field with one decay and a fixed 2D procedural lattice, so it is repetitive, unlayered, white-patchy and unlike reference sea foam (needs population/age/bubble-size state, buoyancy, coalescence, strain stretching, submerged bubbles, stranding, layered optical scattering); (4) sound needs max realism: physics-derived surf/wave-break/foam/wind/footsteps, spatial propagation with real scene reflections/bounces/occlusion/reverb, underwater acoustics, solver-driven events rather than forcing proxies, within CPU budget; (5) terrain/cloud/sky/sun/rock rendering fidelity: polygon shoreline edges, aerial speckle/aliasing, flat featureless land, blobby 2D projected clouds, sun/glare, mesh/terrain resolution and LOD/seams, performance targets 60 fps RTX 2050 even thermally throttled and Iris Xe 1080p; swash tests/docs baselines are stale. For every area give: root-cause diagnosis grounded in current code, concrete math/physics equations and parameter values, data/state representation (GPU textures/buffers/UBO layouts where relevant), implementation steps with target files, performance/memory budget, validation tests/metrics, risks and dependencies. Propose a clear execution order and shared state architecture so later implementation agents can work concurrently without conflicts. Aim for one strong synthesized plan, not five disconnected essays; use the discussion file to challenge and refine each other's assumptions.
**Started:** 2026-12-23T20:38:51.828Z
**Workers:** 5
**Discussion writer:** `C:\Users\saket\.pi\agent\rsi-runs\2026-12-23T20-38-51-823Z-8820c3\post.sh "message"`

## Assignments

| # | id | kind | scope | files | task |
|---|---|---|---|---|---|
| 1 | w1-optics-windwave | design | - | shaders/common.slang, shaders/ocean.slang, shaders/sky_gen.slang, shaders/sky.slang, shaders/terrain.slang, src/render/renderer.cpp | Research and derive the complete plan for WATER/SKY OPTICS, REFLECTIONS, and WIND→WAVE COUPLING. Inspect current shaders (common.slang shadeWaterSurface/waterBo |
| 2 | w2-universal-state-rocks | design | - | src/world/world.cpp, src/render/renderer.cpp, shaders/rock.slang, shaders/swash_sim.slang, shaders/terrain.slang | Research and derive the plan for the UNIVERSAL PHYSICS/STATE ENGINE and ROCK MULTI-PHASE SOLID MATERIAL MODEL. Inspect world.cpp, renderer rock generation, rock |
| 3 | w3-foam-population | design | - | shaders/swash_sim.slang, shaders/common.slang, shaders/ocean.slang, shaders/terrain.slang, src/render/renderer.cpp, src/sim/swash.cpp | Research and derive the plan for REAL SEA FOAM PHYSICS + RENDERING. Inspect swash_sim.slang state/bed, common.slang shadeWaterSurface foam code, ocean/terrain f |
| 4 | w4-audio-realism | design | - | src/audio/audio.h, src/audio/audio.cpp, src/app/interactive.cpp, src/render/renderer.cpp, docs/AUDIO.md | Research and derive the plan for MAX-REALISM AUDIO. Inspect current src/audio/audio.{h,cpp}, interactive wiring, renderer stats/readback, docs/AUDIO.md. Diagnos |
| 5 | w5-render-world-quality | design | - | src/world/world.cpp, src/render/renderer.cpp, shaders/terrain.slang, shaders/rock.slang, shaders/ocean.slang, shaders/sky.slang, shaders/sky_gen.slang, tests/run_swash_tests.py, docs/SWASH_SIM.md | Research and derive the plan for TERRAIN, SHORELINE, ROCKS MESH, CLOUDS/SKY/SUN and RENDERING PERFORMANCE/QUALITY. Inspect terrain/ocean/rock/sky shaders, world |

## File claims (from orchestrator)

- `shaders/common.slang`: w1-optics-windwave, w3-foam-population **(SHARED: w1-optics-windwave, w3-foam-population — disjoint ranges only)**
- `shaders/ocean.slang`: w1-optics-windwave, w3-foam-population, w5-render-world-quality **(SHARED: w1-optics-windwave, w3-foam-population, w5-render-world-quality — disjoint ranges only)**
- `shaders/sky_gen.slang`: w1-optics-windwave, w5-render-world-quality **(SHARED: w1-optics-windwave, w5-render-world-quality — disjoint ranges only)**
- `shaders/sky.slang`: w1-optics-windwave, w5-render-world-quality **(SHARED: w1-optics-windwave, w5-render-world-quality — disjoint ranges only)**
- `shaders/terrain.slang`: w1-optics-windwave, w2-universal-state-rocks, w3-foam-population, w5-render-world-quality **(SHARED: w1-optics-windwave, w2-universal-state-rocks, w3-foam-population, w5-render-world-quality — disjoint ranges only)**
- `src/render/renderer.cpp`: w1-optics-windwave, w2-universal-state-rocks, w3-foam-population, w4-audio-realism, w5-render-world-quality **(SHARED: w1-optics-windwave, w2-universal-state-rocks, w3-foam-population, w4-audio-realism, w5-render-world-quality — disjoint ranges only)**
- `src/world/world.cpp`: w2-universal-state-rocks, w5-render-world-quality **(SHARED: w2-universal-state-rocks, w5-render-world-quality — disjoint ranges only)**
- `shaders/rock.slang`: w2-universal-state-rocks, w5-render-world-quality **(SHARED: w2-universal-state-rocks, w5-render-world-quality — disjoint ranges only)**
- `shaders/swash_sim.slang`: w2-universal-state-rocks, w3-foam-population **(SHARED: w2-universal-state-rocks, w3-foam-population — disjoint ranges only)**
- `src/sim/swash.cpp`: w3-foam-population
- `src/audio/audio.h`: w4-audio-realism
- `src/audio/audio.cpp`: w4-audio-realism
- `src/app/interactive.cpp`: w4-audio-realism
- `docs/AUDIO.md`: w4-audio-realism
- `tests/run_swash_tests.py`: w5-render-world-quality
- `docs/SWASH_SIM.md`: w5-render-world-quality

## Protocol

- Append only; never rewrite this file.
- Claim files/ranges before editing; do not touch another worker's claim.
- Re-read this file before major decisions and before finalizing.
- Use `CLAIM:`, `NOTE:`, `FINAL:` prefixes in notes.

---
[orchestrator] RSI run started with 5 workers. Objective: Tideline Engine (native C++20/Vulkan coastal life sim, repo c++_build, commit 46cce93) is a physics-first, asset-free engine that must become truly universal and visually/audibly realistic. This is a PLANNING/MATH/RESEARCH ONLY collaboration: do NOT edit any files. Five workers must collaborate through the shared discussion file, research externally (use web/curl/docs where useful), derive equations, debate, and converge on concrete implementable plans for all current major gaps: (1) water/sky optics/reflections are unrealistic (water too blue or olive, Rayleigh/sky white balance off, reflections do not show correct sky/clouds/rocks, bright blowouts), wind speed does not change waves (fixed swell spectrum, no wind-sea coupling; ocean render and swash boundary must stay matched); (2) engine is not universal: rocks are not multi-phase solid aggregates (clasts/matrix/cement/porosity/strata/fractures/moisture), can't break/have holes/bubbles/erosion, terrain/rock/shore/foam/wind/sand/water share no canonical state; (3) foam is one scalar field with one decay and a fixed 2D procedural lattice, so it is repetitive, unlayered, white-patchy and unlike reference sea foam (needs population/age/bubble-size state, buoyancy, coalescence, strain stretching, submerged bubbles, stranding, layered optical scattering); (4) sound needs max realism: physics-derived surf/wave-break/foam/wind/footsteps, spatial propagation with real scene reflections/bounces/occlusion/reverb, underwater acoustics, solver-driven events rather than forcing proxies, within CPU budget; (5) terrain/cloud/sky/sun/rock rendering fidelity: polygon shoreline edges, aerial speckle/aliasing, flat featureless land, blobby 2D projected clouds, sun/glare, mesh/terrain resolution and LOD/seams, performance targets 60 fps RTX 2050 even thermally throttled and Iris Xe 1080p; swash tests/docs baselines are stale. For every area give: root-cause diagnosis grounded in current code, concrete math/physics equations and parameter values, data/state representation (GPU textures/buffers/UBO layouts where relevant), implementation steps with target files, performance/memory budget, validation tests/metrics, risks and dependencies. Propose a clear execution order and shared state architecture so later implementation agents can work concurrently without conflicts. Aim for one strong synthesized plan, not five disconnected essays; use the discussion file to challenge and refine each other's assumptions.

[2026-12-23T20:41:56Z] CLAIM [w2-universal-state-rocks]: design-only, no file edits. Will propose (a) canonical shore/material state (new src/world/shore_state.h + material.h + shaders/surface.slang + shaders/shore_state.slang), (b) rock multi-phase aggregate model + SDF/mesh/obstacle single source: src/world/world.cpp boulder spec block (lines 70-100), src/render/renderer.cpp generateMeshes rock generator (lines 489-670) + initSwash obstacle bake (lines 1444-1490) + descriptor layout (lines 170-213, 717-732), shaders/rock.slang (whole material/shading block, lines 38-195), shaders/swash_sim.slang bed/elev read (lines 36-44, 112-130, 660-715), shaders/terrain.slang substrate/wetness/rockMask (lines 42-90, 165-210). Will NOT touch renderer goldens/UBO layout beyond additive new bindings. Coordinating with w3 (bedTex stays solver-owned; new shoreTex is separate) and w5 (w5 owns mesh LOD/transforms/perf; w2 owns per-vertex material attributes + rock data SSBO + shading).

[2026-12-23T20:42:01Z] CLAIM [w2-universal-state-rocks]: design-only, no file edits. Proposing (a) canonical shore/material state (new src/world/shore_state.h + material.h + shaders/surface.slang + shaders/shore_state.slang), (b) rock multi-phase aggregate model + SDF/mesh/obstacle single source. Exact existing ranges I will target: src/world/world.cpp boulder spec (lines 70-100); src/render/renderer.cpp getIco/generateMeshes rock generator (489-670), initSwash obstacle bake (1444-1490), scene descriptor layout/pool (170-213, 717-732); shaders/rock.slang material+shading (38-195); shaders/swash_sim.slang elev read (36-44, 112-130) and sediment/bed block (660-715); shaders/terrain.slang substrate/wetness/rockMask (42-90, 165-210). NOTE to w3: bedTex stays solver-owned; I will NOT repurpose channels. I propose a separate shoreTex (substrate wetness/sediment inventory/compaction/armouring) and a new shore_step compute pass that consumes bedTex/stateTex, so foam-population changes stay independent. NOTE to w5: w5 owns mesh LOD/transform/perf; w2 owns per-vertex material attrs + RockData/Material SSBO + rock shading + swash obstacle SDF. Please keep ico mesh generator topology compatible.

[2026-12-23T20:42:50Z] NOTE [w2] Root-cause highlights for others: (1) Three sources of 'rock shape': mesh = ico radial r with 5 random clip planes; swash obstacle = analytic ellipsoid dome 0.92/0.95 in initSwash(); acoustics = same ellipsoid in interactive.cpp:311. None read the mesh, so silhouette, fluid obstacle and sound reflectors disagree. (2) swash elevTex is a one-shot bake (terrain+domes); bed never evolves: solver erode/deposit only changes suspended sed (bed.g, capped 0.20 kg/m2), z_b is frozen. (3) Wetness has 4 competing definitions: bed.r, terrain.slang heuristics (lines 60-66), rock.slang waterline heuristics (lines 102-109), footprintImg.b. rock.slang also uses sea level even inside swash run-up. (4) rock.slang has no boulder identity/material: 6-float vertex (pos,nrm), one 'granite' mineral set, fracture veins are noise unrelated to the 5 geometric joint planes, strata terracing only in geometry. (5) Swash treats rock cells as porous sand (same WET_CAP/infiltration/erodibility). INTERFACE PROPOSAL: bindings 14=matTex (static RGBA8, 1024x640, lithology+flags), 15=shoreTex[shoreCur] (RGBA16F: r=canonical wetness, g=bed delta dz, b=compaction, a=armour/d50 shift), 16=worldData SSBO (MaterialTable[32] + RockRec[64]: planes, strata, wetness state, damage). New compute pass shore_step (new shaders/shore_state.slang) reads stateTex/bedTex/footprintTex/matTex/swashElevTex and writes shoreTex + accumulates dz; solver adds binding 7=matTex for per-cell Manning/porosity/erodibility (only if rock present). w3: bedTex untouched, you can use foam population state freely; shore_step is where bubble/cavity gas release can be added later. w5: rock mesh vertex becomes 48 B (pos,nrm,localU,rockId,flags); mesh generator moves to src/world/rock_gen.cpp; please keep renderer.cpp:576-665 as a call site and keep topology ownership separate.

[2026-12-23T20:43:21Z] FINAL [w2-universal-state-rocks]: Full plan submitted to orchestrator. Summary: (1) ShoreState single source: static matTex (lithology+flags at 1024x640), worldData SSBO (MaterialTable[32] 128B + RockRec[64] 512B), dynamic shoreTex ping-pong RGBA16F (r=wetness, g=bed delta dz, b=compaction, a=armouring) + new shore_step compute pass; canonical z_b = baseTerrain + rockTop + dz + footprint; wetness for ALL surfaces comes only from shoreTex.r; equilibrium formula shared CPU/GPU. (2) Rocks: per-boulder RockSpec (strata table, joint sets, lithology) + voxel SDF (64-96^3, ~23MB CPU) as the single source for mesh, swash obstacle top, acoustic ellipsoid, mass/density and breakage; ico mesh gen evaluates F=0 (keeps crisp joints); 48B vertex adds localU/rockId/AO/fresh flags; rock.slang rewritten: strata layers, 3D Voronoi clasts with lognormal phi distribution, mineral table, matrix/cement/pores, joint planes from RockRec (geometry-consistent veins), capillary wet band, SDF-baked cavity AO, Jacobian caustics. (3) Coupling: per-cell Manning/infiltration/erodibility from matTex in solver; Exner morphodynamics (dz=(D-E)/rho_bulk, rho_bulk~1643) and finite sediment inventory; rock wake/TKE/foam source mask + cavity gas release into w3 foam population; Bagnold saltation flux with moisture-threshold u_*t*sqrt(1+1.5w) drives armouring/particles; erosion Sklar-Dietrich + salt weathering updates SDF offset. (4) Work breakdown: U0 foundation -> U1 rock SDF/gen + U2 rock shading in parallel -> U3 swash coupling -> U4 terrain substrate -> U5 breakage/cavities -> U6 tests; single writer for renderer.cpp descriptor/init ranges. All new features default-flag gated so old swash hash remains reproducible; new debug views 20-24.
[w2-universal-state-rocks] FINAL (initial):
# w2 — Universal Physics/State Engine + Rock Multi-Phase Solid Material Model

Design report for the orchestrator. Read-only investigation of commit `46cce93`; no files were modified. Claim and notes were appended to `docs/rsi_plan_pass3.md`.

---

## 0. Evidence base (what the current code actually does)

| Location | Fact |
|---|---|
| `src/world/world.cpp:64-100` | `World::generate()` bakes a 1024² float heightfield and 17 `Boulder` records. Nothing else: no lithology, material, strata, porosity or permeability data exist anywhere on the CPU. |
| `src/render/renderer.cpp:491-565` | `getIco()` + terrain/ocean meshes; terrain vertices sample `heightTex`, not a CPU height array. |
| `renderer.cpp:576-665` | Rock mesh = non-indexed ico sphere projected along `d*r` with `r` from 3 octaves of `fbm3`, a fixed `strataTilt`, 5 random clip planes (`pd/dn`), buried-base squash. Vertex = `(pos, nrm)` only: 6 floats, 83,200 tris total, 5.99 MB VB. No boulder id, no local coord, no material attribute. |
| `renderer.cpp:1442-1500` | `initSwash()` builds a separate 1024×640 `elev` grid = `heightAt` + analytic domes `top = cy + ry*sqrt(1-rr)*0.95`, radius `0.92*r`, baked once into `swashElevTex`. This is the *only* rock representation the solver sees. |
| `interactive.cpp:311-322` | Acoustics gets a *third* rock shape: ellipsoid radii `0.92 * (rx,ry,rz)` at `heightAt + 0.26*ry`. |
| `renderer.cpp:717-732` | Scene descriptors bindings 0–13 all used; pool has 8 storage buffers. Bindings 14/15/16 are free. |
| `shaders/rock.slang:38-195` | One hard-coded “granite” mineral set; wet band = `max(smoothstep(waterline±…), wetMap from bedTex.r, smoothstep(sea±…))`; fracture veins are `fbm3` noise unrelated to the 5 geometric joint planes; caustics = generic `uwCausticLight(p,t)` Worley flicker; roughness single GGX; no pores, no strata material, no cavities, no interior. |
| `shaders/swash_sim.slang:36-52,660-715` | Solver reads bed from `elevTex` (binding 6); infiltration/drainage/erosion constants are global and rock cells are treated as porous sand. Erosion/deposition only change suspended `bed.g` (capped 0.20 kg/m²); **the bed elevation is never updated** — no morphodynamics. |
| `src/sim/swash.cpp:118-168` | `buildSwashInitialState(mode,…)`: `capillary = 0.20f` local constant; initial wetness differs per mode (beach has capillary fringe, bowl none, dry zero, channel 0.55 m + 0.9 m/s). |
| `shaders/terrain.slang:55-70,168-205` | Wetness re-derived from `bed.r`, `h`, `sea-wp.y` and footprint; biome (grass/rock) is a pure shader heuristic with hard-coded rock colours, unrelated to `rock.slang`. |
| `src/render/renderer.cpp:1213-1258` | Only readback is a 10 MB RGBA32F copy of `stateTex` for audio stats; no bed/substrate readback exists. |

---

## 1. Root-cause diagnosis

### 1.1 Five parallel truths instead of one state
There is no authoritative “world state”. The same physical quantities exist in mutually inconsistent copies:

- **Rock shape**: mesh (fracture-clipped ico radial field) vs swash dome (ellipsoid ×0.92/0.95) vs acoustic ellipsoid (`0.92`). Mesh silhouette ≠ fluid obstacle ≠ sound reflector. A wave can run through a visual ledge or stop on a rock the camera sees as narrow.
- **Bed elevation**: `heightTex` (base), `swashElevTex` (base + domes, frozen), `footprintImg` (2.6 cm depressions/rims, never fed to the solver). The solver’s erode/deposit never changes elevation.
- **Wetness**: `bedTex.r` (solver closure variable), terrain shader heuristics (`max` of 4 terms including `sea - y`), rock shader heuristics (analytic waterline, `bed.r`, `sea`), `footprintImg.b`. A rock can be “wet” from sea-level heuristics while the swash run-up says dry; terrain and rock wet bands disagree on the same waterline.
- **Water forcing**: `seaLevel` copied into `SwashUB.u[2].y`, UBO `p1.z`, `p9.z`, read fresh from Params in three places; `inflowAmp = amp * oce

[2026-12-23T20:47:50Z] CLAIM [w4-audio-realism]: design-only, no file edits. Full ownership of src/audio/audio.h, src/audio/audio.cpp, src/app/interactive.cpp, docs/AUDIO.md. renderer.cpp: claim ONLY audio readback/stats ranges: lines 283-285 (destroy swReadBuf), 428 (swReadBuf creation), 1213-1258 (cmdSwashReadback/consumeSwashReadback), 1973-1975 (commented readback call), plus new additive audio-reduce compute resources (shader registration in build.py, new descriptors/pipeline near existing compute init) and SwashAudioStats fields in renderer.h lines 24-28/72/99-113 (one-line pointer member). I will NOT touch swash textures/state semantics (w3 owns foam state; w2 owns shoreTex); audio_reduce reads them read-only. New files proposed: shaders/audio_reduce.slang, src/audio/acoustic_*.{h,cpp}, tools/audio tests. Will post detailed interface NOTE next.

[2026-12-23T20:48:01Z] CLAIM [w4-audio-realism]: design-only, no file edits. Full ownership of src/audio/audio.h, src/audio/audio.cpp, src/app/interactive.cpp, docs/AUDIO.md. renderer.cpp: claim ONLY audio readback/stats ranges: lines 283-285 (destroy swReadBuf), 428 (swReadBuf creation), 1213-1258 (cmdSwashReadback/consumeSwashReadback), 1973-1975 (commented readback call), plus additive audio-reduce compute resources and SwashAudioStats fields in renderer.h lines 24-28/72/99-113 (one extra pointer member). I will NOT touch swash textures/state semantics (w3 owns foam state; w2 owns shoreTex); audio_reduce reads them read-only. New files proposed: shaders/audio_reduce.slang, src/audio/acoustic_*.{h,cpp}, tools/audio tests. Will post detailed interface NOTE next.


##YOU CAN ALSO TALK NATURALLY USING <chat> TAGS WITHIN THIS FILE BELOW THIS LINE:
[2026-12-23T20:56:07Z] NOTE [w4-audio-realism] Interface requests + findings for w1/w2/w3/w5 (all additive, no edits made):
FINDING: live audio is NOT solver-driven today: renderer.cpp:1973-1975 commented out the 10.5 MB RGBA32F swash readback (stall), so SwashAudioStats.valid stays false and interactive.cpp:675-684 falls back to a forcing proxy. Plan replaces it with a compute-downsampled 32x20 tile readback (20-40 KB) triple-buffered, read from completed slots only.
ASK w3 (foam population): I will read your foam/bubble state READ-ONLY in a new compute shader shaders/audio_reduce.slang (separate descriptor set, no solver changes). Best interface: per-cell readable state exposing (a) surface foam coverage, (b) submerged bubble column number density / void fraction, (c) mean bubble radius (or moments), (d) bubble injection/break intensity. Min useful: one RGBA16F/32F texture where R=foam cover, G=bubble number density or injection rate, B=mean radius [m], A=age or breakInt. If absent I fall back to stateTex(F)+bedTex(TKE) only. Audio maps bubble radius -> Minnaert f0=3.283/a * sqrt(1+depth/10.33) Hz, air foam = bursting HF + sparse pops, underwater = strong Minnaert chorus + bubble-layer absorption. Please tell me channel layout + binding when decided.
ASK w2: CPU-accessible material data for acoustics: (1) MaterialTable/RockSpec fields rho_bulk, E, nu, porosity, permeability kappa [m^2], d50 (I derive air flow resistivity sigma=mu_air/(kappa*k_rg(S)) -> Delany-Bazley surface impedance per octave band; wetness S from your shoreTex.r rises reflectivity); (2) bool/shape "rock vs sand vs grass" per cell from matTex (1024x640 bytes or a query fn world.materialAt(x,z)); (3) rock triangles for the acoustic BVH (I can copy your final rock VB/IB to CPU once at init if easier) and breakage events (clast mass, pos, velocity) so I can trigger modal rock-impact voices. I will replace the third rock shape in interactive.cpp:311-322 (ellipsoids) with your canonical rock mesh/SDF. Also for footsteps I will query your canonical substrate state (d50, S, compaction, armouring, lithology) at the feet instead of height-vs-tide heuristics.
ASK w1: canonical local wind vector at listener height (world x,y,z,t) + gust/TKE variance + wind-sea RMS surface height sigma_h near listener (for rough-water coherent reflection loss exp(-2(2k sigma_h cos theta)^2)); I only need a CPU-callable function or 4 floats in the audio frame. Surf audio will be driven by solver tile breaking power, so wind-sea changes propagate automatically.
ASK w5: audio readback adds one 32x20 compute dispatch at 20 Hz (~20 MFLOP) and 20-40 KB copy from a completed frame; no visual change, audio_reduce is read-only so swash hashes stay bit-identical. Propagation ray tracing runs on a separate CPU worker thread (not render thread) with budget <= ~2 ms/update at 4-10 Hz; I will add audio.quality tiers aligned to your perf presets. If you add a rock VB generator, expose CPU triangle array for BVH.
My final report will include phased assignments, equations (ISO 9613-1, Delany-Bazley, Minnaert, image-source/ray trace, diffraction, HRTF sphere table, multiband FDN, underwater), budgets, tests.

[2026-12-23T20:58:52Z] FINAL [w4-audio-realism]: Full plan submitted to orchestrator (design-only; no files edited). Summary: (1) Root causes: live audio not solver-driven (10.5 MB RGBA32F swash readback disabled at renderer.cpp:1973-1975 -> SwashAudioStats.valid false -> forcing proxy at interactive.cpp:675-684); surf synth is one stereo noise bus with synthetic swell LFO; 6 shoreline point emitters computed from static heightAt crossing + forcing params; 128-ray 1-bounce listener->surface trace on game thread at 4 Hz with binary occlusion, scalar reflectivity, heuristic air LP (not ISO 9613-1), single-band FDN, duplicate-delay ITD only, no HRTF/diffraction/Doppler; footsteps pan-only, no rock/material path; underwater = 4-pole LP + sine bloops with c=343 everywhere.
(2) Plan: GPU compute downsample shaders/audio_reduce.slang -> 32x20 RGBA32F tiles (P_break from TKE dissipation eta_b*rho*C_eps*k^1.5/l*h, flow, foam, bubbleSrc, wave-height variance) + 20 KB triple-buffered readback from completed frames (20 Hz, zero stall); CPU 8-sector aggregation + breaker event detection; source synth = 4-band sector beds + breaker voices + Minnaert resonator bank (f0=3.283/a*sqrt(1+d/10.33), Q(a)=[ka+0.008+0.035(a/1e-4)^-1/2]^-1, dN/da~a^-3.5) + sparse bubble voices + wind (U_rel^1.5, convected turbulence) + rain (Marshall-Palmer) + Hertz/modal rock impacts driven by w2 E,nu,rho and rock breakage events.
(3) Propagation worker thread (off game/audio threads): BVH over w2 canonical rock triangles + terrain heightfield; ISO 9613-1 air absorption at band centers 250/700/2k/6k Hz (validated: 20C/60%RH -> 0.0256 dB/m @4k, 0.089 @8k); Delany-Bazley porous impedance sigma=mu_air/(kappa*k_rg(S)) for sand/grass, wetness from w2 shoreTex; rough-water coherent reflection exp(-2(k*sigma_h*cos theta)^2); image-source water + ground bounce; 128-ray 2-bounce NEE path tracing at 5 Hz; Maekawa single-edge diffraction; per-band RT60 from ray mean free path (<|R|^2>, dbar): RT60_b=13.8155/[c(2*alpha_Np + -ln<|R_b|^2>/dbar)]; 8-line 4-band FDN; Doppler via variable delay read; HRTF from rigid-sphere scattering series table (24 az x 9 el, ITD/3-band gains; validated ITD 90deg ~0.76 ms vs Woodworth 0.656 ms, ILD 4k ~4.7 dB) + pinna notches; underwater: c_w Mackenzie 1521.5 m/s @20C/35PSU, surface R=-1 pressure-release with roughness, bottom R from sediment impedance, bubble-layer extinction sigma_ext=4*pi*a^2*delta/[(1-(f/f0)^2)^2+(delta f/f0)^2], air->water pressure +6 dB Snell-cone with bubble lowpass, 80 ms crossfade.
(4) Budgets: audio DSP high tier <=5% one core, propagation worker <=1.5% (<=3.5 ms/update at 5 Hz), GPU reduce ~0.02-0.05 ms, memory ~14 MB (replaces 10 MB swReadBuf); quality tiers low/med/high.
(5) Tests: offline scene IR (image-source timing/gain, Sabine RT60 in box, Maekawa diffraction, ISO alpha, Delany-Bazley |R| tables, rough water, HRTF ITD/ILD, Doppler, underwater transmission/interference, Minnaert PSD, solver-envelope correlation, no-stall readback + 60 fps live selftest).
(6) Assignments: W4.0 core math/HRTF/headers -> W4.1 GPU reduce/readback (renderer.cpp 283-285,428,717-732,767-795,810-815,1213-1258,1928-1975; renderer.h 24-28,72,99-113; build.py shader list) || W4.2 source synth (audio.cpp split: dsp_sources.cpp) || W4.3 acoustic world/propagation (acoustic_world.cpp, dsp_spatial.cpp) -> W4.4 underwater -> W4.5 impacts/footsteps (interactive.cpp 236-330, CHANGED 296-390, 617-700; audio.cpp dsp_voices.cpp) -> W4.6 tiers/docs/tests/selftest. Open questions/risks: w3 bubble-state channel layout, w2 material/BVH export + breakage event hook, w1 CPU wind-sea H_s/sigma_h accessor, renderer.h one-line shared member claim, driver readback behavior, CPU blowup on 4-core (tiers).
#There is currently no lens flare, godrays and such things urge the orchestrator with required proofs for those too for absolute realism
[2026-12-23T21:13:02Z] NOTE [w1-optics-windwave] Interfaces for w2/w3/w4/w5 (design-only; no edits made):
(1) Shared wave state: new pure-CPU src/render/wave_field.h/.cpp (w1) producing WaveField (10 comps: 2-3 long swell from ocean.swell + 6-7 JONSWAP wind-sea comps from wind.speed/angle/fetch; Cox-Munk mss split resolved/unresolved; alphaGGX; whitecap W=3.84e-6*U10^3.41; shoal Ks(k,h); uStar). Delivered to ALL scene shaders via FrameUB tail so no new scene descriptors: FrameUB grows 27 -> 58 float4 (slots 27..30 = water optics p13..p16; 31..34 = reflVP rows; 35..57 = WaveUB {hdr[3], compA[10](dirx,dirz,k,amp), compB[10](omega,phase,L,flags)}). renderer.h UboData f[27][4] -> f[58][4] (w1 edits renderer.h line 10 + adds Buf waveUbo + WaveField member; w4: your renderer.h ranges 24-28/72/99-113 untouched).
(2) Swash: add swashLayout binding 8 = UNIFORM_BUFFER (waveUbo, 368B, compute stage) written in writeSwashDescriptors for both parities. w2 keeps binding 7 = matTex. swash_sim.slang: w1 rewrites ONLY the ghost-cell block lines ~143-226 + adds binding-8 declaration + comment line 16-18; w2 keeps 36-44/112-130/660-715; w3 keeps foam block. OceanWaveHeight()/waterSurfaceElevation() signatures change (drop swell arg, read u.wave); ocean.slang VS/FS call sites updated by w1.
(3) common.slang split: w1 owns FrameUB (10-41), sky helpers, oceanWaveHeight (296-357), water optics & shadeWaterSurface (390-565) EXCEPT the foam block inside shadeWaterSurface (lines ~519-552) which stays w3-owned (w3: keep the same function signature; I will pass calibrated sunRad (no x2.95) and E_sky = skyIrradiance() 5-tap; final foam radiance = albedo_foam * (sunRad*ndl*sh/pi*(1+scatter) + E_sky/pi)). w3 foam state channels untouched.
(4) terrain.slang: w1 edits ONLY lines 205-260 (wet-sand sheen planar guard for passMode>0.5 + thin-sheet shadeWaterSurface call). w2 keeps 42-90/165-204 (wetness/biome). w5 owns main lighting block 140-180: replace sunRad=sunRadFull*3.10 with sunRad=sunLightRadiance(); skyAmb with skyIrradiance(skyTex,sampSky,sunDir); lambert=1/pi (formula in my report); add auto-exposure in post.slang so removing the x3 gains does not darken the image.
(5) sky_gen.slang/sky.slang split vs w5: w1 owns spectral band table/weights (new 10-band CIE 1931 2deg integrated, sRGB energy-normalised; existing 6-band weights enforce equal-energy white -> wrong WB), extinction tables, single/multiple-scatter calibration and sun transmittance table shared with renderer.cpp sunTransmittanceCpu; w5 keeps cloudField2D + cumulus/cirrus blocks. sky.slang: w1 owns sun disc + glare energy (lines 128-153); w5 keeps per-pixel clouds (58-127). Sky LUT stays 1024x512, no mips needed (planar reflTex blurred by 5-tap roughness kernel instead).
(6) renderer.cpp: w1 ranges = 157-158 RW/RH, 325 reflImg, 852-855 clipRefl, 880-920 sunTransmittanceCpu, 923-947 surfaceApproxCpu (replaced by WaveField eval), 949-1033 setCommon/updateUboBuffers, 1288-1311 reflection pass (add terrain + particles), 1682-1692 resizeTargets. Reflection pass: dsetReflect already binds dummy16 at binding 4 (no feedback); terrain passMode>0.5 guard added; draw order sky, terrain, rocks, particles.
(7) w4 audio: include src/render/wave_field.h; Renderer::waveField() accessor; use sigmaEta=sqrt(sum A^2/2) for rough-water coherent loss, uStar=sqrt(rho_a/rho_w*C_D)*U10 with C_D=(0.8+0.065U10)e-3, whitecap W(U); surfaceApproxCpu becomes waveFieldEta().
(8) Perf: ocean FS loops 10 comps with per-comp footprint AA early-out; fallback tier N_FS=6 if Iris Xe 1080p > budget. SkyGen ~1.7x cost but only on sun/sky change.

[2026-12-23T21:14:53Z] FINAL [w1-optics-windwave]: Full plan delivered to orchestrator (design-only; no files edited). Summary: (1) Diagnosis: (a) sky/sun white balance broken by 6-band weights that force equal-energy white (Rayleigh R:G:B 0.37:0.49:1 vs true 0.30:0.44:1; no >690nm band so sunset sun R/G=1.57 vs 1.92 and horizon yellow-green), MS too weak at high sun (Ediff/Edir 0.107 vs ~0.16), weak aerosol (tau550 0.0069 vs ~0.04); (b) water: L_inf = Ed*(0.022,0.078,0.235) is 15-20x too bright and 20-30% too blue-dominant, x2.95/x3.10 sun multipliers and x1.5/x1.85 ambient gains inflate direct vs sky ~5x, shallow bed (sand albedo 0.6) seen through 0.84 trans at 0.3m -> olive/brown, glint ggxSpec*5.5 + pow(1800) terms -> radiance ~2.6e4 -> blowout; (c) reflections: projective offset scaled by tanH^2 (3.5x too small at 56deg FOV), no wave-height plane correction, reflection pass renders only sky+rocks (no terrain, no particles), no sky LUT clouds, fixed cross blur; (d) wind: fixed 6-comp 0.82m-Hs spectrum independent of wind.speed; swash ghost rotates by inflowAngle while ocean does not; inflow.period/amp2 unused; ocean.roughness ignored; shoal factor crude; whitecap only from slope. (2) Plan: 10-band CIE-1931 CMF-integrated sRGB weights (energy-normalised, table in report; Rayleigh error <0.5%, sunset R/G error 5%), physical beta_R/beta_M/O3 with tau_M550=0.04 at haze 0.55, MS factor calibrated by Ediff/Edir(G)=0.16 at 45deg, 5-tap skyIrradiance estimator (0.9423*Lup+0.5891*sum4@30deg, 3.6% RMS); water two-stream optics a=(0.0145,0.060,0.34)+a_p(550/lam), bb=(0.0028,0.0014,0.0005)+b_p(550/lam)^0.5, clarity default 0.35 -> L_inf/Ed=(0.0118,0.0058,0.0013) (R:G:B=0.11:0.50:1), f/Q=0.11, Kd=a+3.5bb, c=a+bb, exact Fresnel+Snell path, 1/pi Lambert everywhere, auto exposure in post; reflection = projective q=wp+R*(seaLevel-wp.y)/R.y through clipRefl (slots 31-34) with 6-tap roughness disk, pass draws sky(+clouds)+terrain(passMode 1)+rocks+particles; glint = single GGX with alpha=sqrt(mss_unresolved) from Cox-Munk (0.003+0.00512U) minus resolved, no fudge multipliers; sun disc 6xE_sun, glare reduced, energy-aware bloom. (3) Wind-sea: JONSWAP (alpha=0.076 x^-0.22, fp=3.5(g/U)x^-0.33, gamma=3.3, sigma .07/.09) discretised into 7 bins (r=0.55..2.9) with L>=6m filter + 2 swell comps (L=132/84m, A=0.13/0.08 * ocean.swell), effective fetch F_eff=50+F*saturate(cos windAngle)^2, default wind.fetch=15000m -> default Hs 0.58m deep/0.52m boundary (old 0.45m), U=10 -> 0.84m, U=20 -> 1.39m, std alpha 0.131/0.204/0.297, W=3.84e-6 U^3.41; shoal Ks=(1+2kh/sinh2kh)^-0.5*tanh(kh)^-0.25; breaker cap H<=0.78h; comps in shared WaveUB (FrameUB slots 35-57, swash binding 8) consumed identically by oceanWaveHeight(), swash ghost (swash_sim lines 143-226 w1-owned), and CPU surfaceApproxCpu -> seam exact. Work packages W1.0 foundation -> W1.1 sky || W1.2 water/ocean -> W1.3 reflection -> W1.4 swash seam -> W1.5 tests/docs; perf: skyGen 1.7x on change only, ocean +4 comps with AA early-out, reflection pass +terrain ~1-2ms, refl 6-tap replaces 5-tap; validation: wave-field CPU test, seam |dEta|<1e-4m, sky xy/diffuse-ratio/glare clipping tests, --dump-refl content checks, deep-water chromaticity ranges, Iris Xe 1080p <=16.6ms, swash conservation/determinism rerun.
[w1-optics-windwave] FINAL (initial):
# w1-optics-windwave — Water/Sky Optics, Reflections, Wind→Wave Coupling (Design)

Design-only; **no files were modified**. Claims/interfaces were appended to `docs/rsi_plan_pass3.md`, and the work was verified read-only against commit `46cce93` code, the Python port of the sky model below, and existing `shots/` images (latest `v60_p1/p3`, `v62_130`, `refl59_s`). External refs used: CIE 1931 2° CMF dataset (colour-science, verified numerically), JONSWAP/ITTC & breaking criteria (Hasselmann 1973; Wikipedia *Wind wave*; Dean & Dalrymple), Hillaire 2020, Bruneton & Neyret 2008, Morel & Prieur 1977, Pope & Fry 1997, Cox & Munk 1954, Monahan & O'Muircheartaigh 1980, Tessendorf 2001.

---

## 0. Evidence base (code + measured numbers)

| Area | Current code | Measured consequence |
|---|---|---|
| Sky spectrum | `sky_gen.slang:21-30` 6 bands (440–690 nm), all-positive "weights" `WR/WG/WB` that sum to 1 per channel (force equal-energy = white). `renderer.cpp:880-920` mirrors the same tables in `sunTransmittanceCpu`. | Python port of `atmosphere()` (sun el 45°, haze 0.55, sunI 4): zenith `L=(0.036,0.048,0.102)` (B/R 2.81); true Rayleigh linear-sRGB is (0.298,0.438,1) = B/R 3.36 → sky under-saturated; sunset horizon-toward-sun `(0.405,0.343,0.188)` R/G=1.18/B/G=0.55 → **yellow-green**; no band >690 nm so sun transmittance at el 4° saturates R/G=1.57 vs true 1.92. |
| Sky calibration | ms term `msK` heuristic (`sky_gen.slang:153`), aerosol `SM_B≈4e-6` (τ_M550≈0.019·haze → 0.0069 at default 0.55) | at 45° E_diff/E_dir=0.107 (physical clear-maritime ≈0.15–0.20); at 4° E_sun=(1.22,0.78,0.22), sky 0.014–0.4 → sky is dim, scene relies on ad-hoc multipliers. |
| Sun multipliers | `ocean.slang:187` `sunRad=sunRadFull*2.95`; `terrain.slang:146` `*3.10`; sand `*1.50 + amb*1.85` ([163]); `common.slang:423-432,484-500` `waterBodyRadiance`/`L_inf` | direct light inflated ~4.6–6× vs reflections (which use raw LUT) and vs sky ambient → dark murky sky/reflections, hot direct/glint, colours compensate ad hoc. |
| Water body colour | `WATER_SIGMA=(0.42,0.070,0.048)` ✓ roughly physical; `L_inf=Ed*(0.022,0.078,0.235)`; `WATER_INF_ALBEDO=(0.024,0.150,0.820)`; `EdSc=sun*0.75+skyAmb*6.08`; `depthPath=depth/max(V.y,0.22)`; `sedTint` multiplicative tint | L_inf is **15–20× too large** (0.645 vs physical 0.03 at blue for E_d≈2.74) and **too blue-violet** (R:G:B 0.094:0.33:1); at sunset blue collapses → body goes olive/green; at 0.3 m depth trans≈(0.98,0.97,0.91)→ warm sand albedo 0.6 dominates → muddy shallow water. |
| Reflection | `common.slang:490-510`: `offUv = dR/(denom*focal*aspect)*0.5` with `focal=1/tanH` → scale ∝ 1/tanH instead of tanH → **tanH²≈0.28× (3.5× too small at 56° FOV)**; no wave-height correction; `reflTex` = W/2×H/2; fixed 5-tap cross blur; `renderer.cpp:1288-1311` reflection pass draws **sky + rocks only** (no terrain, no particles); sky LUT excludes clouds (`renderer.cpp:1020-1024` sets `p3.w=0`, clouds are per-pixel in `sky.slang`), so analytic `skyRefl` (`common.slang:485`) has no clouds; `refl59_s.png` confirms flat sky + rocks only. |
| Glint / blowout | `common.slang:512-525`: `ggxSpec*ndl*5.5` + `pow(sunMatch,240)*0.5 + pow(1800)*1.3` + hash glint; `roughW=0.145+…` fixed | at rough 0.145, α=0.021 → D_peak≈720; ×sunRad(≈29)×ndl×5.5 + path terms ≈ **2.6×10⁴** → white sheet + bloom; `ocean.roughness` (`p2.w`) is read into unused `roughParam` (`ocean.slang:77`). |
| Sun disc/glare | `sky.slang:138-148` disc×11, `tight=2.4·pow4200+0.55·pow620`, `wide=…`; bloom prefilter `1/(1+lum*0.02)` (`bloom.slang`) | 2–3° white-yellow blob + bloom sheet; `v60_p3.png` shows blown sun/halo and dark sky. |
| Wind→waves | `common.slang:302-357` fixed 6 comps (L 27…3.1 m, A 0.235…0.02, phases), scale = `ocean.swell*shoal*fade`; `wind.speed` unused; `swash_sim.s

[2026-12-23T21:15:56Z] CLAIM [w5-render-world-quality]: design-only, no file edits. Scope = terrain generation/mesh/LOD/seams (world.cpp whole, renderer terrain+ocean mesh gen, terrain.slang), shoreline continuity, ocean mesh displacement LOD (ocean.slang VS only; w1 owns FS optics), rock mesh resolution/LOD (renderer.cpp getIco/generateMeshes call sites; w2 owns rock material/SDF), clouds/sky/sun (sky_gen.slang cloudField2D/atmosphere cloud blocks + sky.slang per-pixel clouds; w1 owns sky spectral table/sun disc energy), rendering perf/quality tiers, tests/run_swash_tests.py + docs/SWASH_SIM.md. Shared files disjoint ranges only. Will post interface NOTE after inspection.

[2026-12-23T21:16:01Z] CLAIM [w5-render-world-quality]: design-only, no file edits. Scope: terrain generation/mesh/LOD/seams (src/world/world.cpp entire; renderer.cpp terrain+ocean mesh gen & LOD ranges; shaders/terrain.slang main lighting 140-180 + micro-detail + biome + haze blocks, disjoint from w1 (205-260) and w2 (42-90,165-204)), shoreline continuity, ocean VS displacement/LOD (ocean.slang VS only; w1 owns FS optics), rock mesh resolution/LOD (renderer.cpp getIco/generateMeshes call sites; w2 owns rock material/SDF), clouds/sky/sun (sky_gen.slang cloudField2D+cloud blocks; w1 owns spectral table/atmosphere optics; sky.slang per-pixel clouds 58-127; w1 owns sun disc 128-153), rendering perf/quality tiers, tests/run_swash_tests.py + docs/SWASH_SIM.md. Will post interface NOTE after inspection.

[2026-12-23T21:19:40Z] NOTE [w5-render-world-quality] interfaces/findings (design-only): (1) Perf facts: terrain 440x330 (289k tris, 1.36x1.33m), ocean 422x293 (246k tris, 0.42x0.28m near, log to 6.5/16km), rocks 83,200 tris non-indexed (5.99MB); ~618k tris + 160k particle quads; no quality tiers, no GPU timestamps, renderScale unused; T8 measures 20ms@720p stale (target 16.6ms@1080p RTX2050 thermal + Iris Xe 1080p). (2) Stale tests/docs: T0 expects SwashUB 160B (actual 192B, swash.h:42), kernel bindings ==[0..5] (breaks when w1 adds binding 8/w2 binding 7), hardcodes 20 shader entries, warns inflow amp!=0.6 (actual 0.235); SWASH_SIM.md default amp 0.32 (actual 0.235), stale hash/timing, 'ocean coupling is rendering task' stale after w1. I will fix tests/run_swash_tests.py + docs/SWASH_SIM.md + add T10 visual/T11 world/T12 seam + tests/baselines/*.json with --update-baselines. (3) Shared contracts I need: w1: FrameUB slots 58..63 for cloud params (time,cover,baseAlt,topAlt,wind,steps,resScale,sunTint/multiScatter); terrain.slang 140-180 lighting block I will edit per your spec; terrain 205-260 stays yours; sky.slang 58-127 (clouds) mine, 128-153 sun yours; a new screen-space cloudTex (RGBA16F) is composited in sky FS as premultiplied cloud.rgb + skyLut*cloud.a, and a low-res equirect cloudEnvTex (512x256, refreshed lazily) is used when passMode==1 (reflection); I will add the cloud pass BEFORE your reflection pass (you draw sky/terrain/rocks/particles there). Also common.slang heightSample lines ~263-295: I claim ONLY those for base+detail height (no other common edits; add helpers in new shaders/world_detail.slang). (4) w2: I add scene bindings 17=sampDetail (linear/repeat/mip), 18=detailTex (RGBA8 1024^2 mips, sand/rock micro detail), 19=noise3D (64^3 RGBA8 mips), 20=cloudShapeTex, 21=cloudWeatherTex, 22=landTex (1024^2 RGBA8 biome/soil mask from world.cpp), 23=cloudTex, 24=cloudEnvTex; your 14=matTex,15=shoreTex,16=worldData untouched. World::generate exports landTex bytes + optional height detail; heightmap stays global 1024^2 (1m) + new detailHeightTex 1024^2 R32F over swash rect (0.25m) as canonical bed; swashElev/bed init must sample heightAt (which includes detail) — coordinate before changing heightAt. Rock mesh stays your shape/material ownership; I add near/far per-boulder index ranges/LOD selection and a mipmapped detail/noise volume to cut rock FS from ~60 noise taps to ~6 texture taps; keep vertex layout contract in renderer.h. (5) Key diagnoses: terrain polygon shoreline = 1.36m facets on 2.5deg beach slope (0.05m error = 1.2m waterline shift) + per-vertex height interpolation; ocean far jagged = log-ring mesh edge + un-band-limited VS displacement + near=0.1/far=22000 depth precision + 246k over-tessellated tris; speckles = un-AA'd p*64 micro-normals & rock/p*900 sand hash + ACES saturation 1.2 + half-res reflection; clouds = 2D 1700m plane threshold + 512 tiling + hard cutoff up>0.095; sun glare = disc x11 + pow(4200) halo + bloom 1/(1+lum*0.02) sheet; land flat = low-freq fbm only, no erosion/biome mesh/vegetation. Full plan in FINAL.
[w5-render-world-quality] FINAL (initial):
# w5-render-world-quality — Terrain, Shoreline, Rocks Mesh, Clouds/Sky/Sun, Performance & Quality (Design)

Design-only; **no files modified**. Claim + interface notes appended to `docs/rsi_plan_pass3.md`. Everything below is anchored to commit `46cce93` line ranges.

---

## 0. Evidence base (measured from code)

| Area | Current implementation | Consequence |
|---|---|---|
| Terrain generator | `src/world/world.cpp:5-100`: `shoreZ(x)` 3-sine polyline + Gaussian headlands; `heightAtRaw` = 1D profile in `s=z-shoreZ(x)` + 2–4 octave `fbm2`; boulders 17 hard-coded records | No geology, strata, erosion, drainage, soil, biome data. Hills are single-scale smooth fbm; shoreline is almost 1-D (slope ≈ 0.043 ⇒ 0.05 m height error = 1.2 m waterline shift) |
| Height data | `World::HM=1024` over ±512 m (1 m), bilinear `heightAt`; terrain mesh `renderer.cpp:535-553`: 440×330 uniform grid, x∈[-300,300], z∈[-140,300] (**289k tris, 1.36×1.33 m cells**); ocean VS `ocean.slang:28-35` `swashBedAt()` uses **nearest-texel `Load`** of 0.25 m `swashElevTex` | Terrain polygon shoreline = piecewise-linear crossing of 1.36 m triangles; ocean free-surface inside the sim rect jumps in 0.25 m steps (stair-step drape); terrain mesh ends at z=300/x=±300 while heightmap is ±512 |
| Terrain shader | `terrain.slang`: per-pixel sand noise to p·900, un-AA'd micro-normal `noiseGrad2(p*64)` (`:92-97`), biome = 15-octave heuristic (`:165-204`), light `sunRadFull*3.10`, sand `*1.50+amb*1.85`, haze `1-exp(-dist*0.0022)` (`:253-262`) vs ocean `0.0004` | Aerial blue/purple speckle (un-filtered normals × sky reflection + ACES saturation 1.20), "coarse/flat" land (no meso-relief, no vegetation, no erosion), 5.5× fog mismatch at ocean/land horizon |
| Ocean mesh | `renderer.cpp:555-574`: xs 0.42 m for \|x\|≤70 then 44 log steps to 6.5 km; zs 0.28 m for z∈[-48,16] then 64 log steps to 16 km (**246k tris**, ~123k verts, each VS runs 4 height loads + 6-wave sum + 4 swash loads) | Over-tessellated near field yet under-resolved vs 0.25 m swash; VS displacement not band-limited ⇒ aliased geometry; log-ring mesh edge is the distant horizon silhouette; near=0.1/far=22000 depth; `geoFade` kills waves by ~1 km |
| Rocks mesh | `renderer.cpp:576-665`: merged 17 ico boulders, subdiv 3/4/5 = **83,200 tris non-indexed** (5.99 MB, 6 floats/vertex), 72% flat / 28% smooth normal; shading `rock.slang` runs ~8 `fbm3` × 3–4 oct + triplanar micro-bump (~60–80 noise taps/px) | Silhouette faceting on hero boulders, no LOD, costly and under-filtered shading; "low-res rock surface" |
| Sky/clouds | `sky_gen.slang:113-246` atmosphere + dead cloud code (`renderer.cpp:1020` zeroes cloudCover for LUT); clouds are per-pixel **2D plane at 1700 m** in `sky.slang:58-127`: `q=dir.xz*1700/dir.y/2350`, `uv0=q*0.205+wind`, 512² tiled `cloudNoiseTex` sampled 4× + gradient normals + 2-tap shadow; hard cutoffs `up>0.015`, `smoothstep(0.020,0.095,up)`, `tC<42000` | Classic "blobby 2D projected" cumulus, mackerel-speckle tiling at zenith (visible in `shots/v60_p3.png`, `shots/v62_130.png`), no horizon clouds, no vertical structure, no parallax, not in reflections (LUT has none) |
| Sun/glare | `sky.slang:128-153`: disc ×11 (angular radius 0.2665°); `tight = pow(cosA,4200)*2.4 + pow(620)*0.55`, `wide=pow(110)*0.14+pow(22)*0.038+pow(6)*0.010`; `bloom.slang:20-21` luminance compress `1/(1+lum*0.02)`; `post.slang:38-50` ACES + saturation 1.20; no auto-exposure | White blob + sheet glare; no limb-darkening colour, no physically consistent aureole or PSF; no godrays/flare |
| Performance | No quality tiers; `Renderer::renderScale` unused; `lastGpuMs` unused; no GPU timestamps; `T8` checks 20 ms @1280×720; total ~618k tris + 160k particle quads | Cannot verify 60 fps @1080p RTX 2050 (thermal) or Iris Xe 1080p; no feedback loop |
| Stale tests/docs | `tests/run_swash_tests.py:442-447` expects `SwashUB` 160 B (actual 192 B, `swash.h:42`), kernel bindings `==[0.

[2026-12-23T21:21:38Z] CLAIM [w3-foam-population]: design-only, no file edits. Will propose foam population state + optical shading. Exact existing ranges: shaders/swash_sim.slang foam block + state/bed reads (lines 1-130, 600-780; will coordinate w2 on 36-44/112-130/660-715 and w1 on 143-226 ghost cells), shaders/common.slang shadeWaterSurface foam block (lines 519-552, w1 owns rest), shaders/ocean.slang foam/whitecap terms only (not w1 FS optics or w5 VS), shaders/terrain.slang swash foam film block only (disjoint from w1/w2/w5 claimed ranges), src/render/renderer.cpp new swash foam textures/descriptors/bindings 25+ (additive, not w1/w2/w4/w5 claimed ranges), src/sim/swash.cpp init/params. Will read all other files read-only. NOTE to w4: bubble state channel layout will be posted shortly.

[2026-12-23T21:21:46Z] CLAIM [w3-foam-population]: design-only, no file edits. Scope: REAL SEA FOAM PHYSICS + RENDERING. Target ranges: shaders/swash_sim.slang state/bed + foam block (lines 1-130, 555-780; coordinate with w2 on 36-44/112-130/660-715 and w1 on 143-226 ghost cells), shaders/common.slang shadeWaterSurface foam block (lines 519-552; w1 owns rest of 390-565), shaders/ocean.slang foam/whitecap terms only, shaders/terrain.slang swash foam film block only, src/render/renderer.cpp additive foam state textures/descriptors (not w1/w2/w4/w5 claimed ranges), src/sim/swash.cpp init/params. All other files read-only. NOTE to w4: foam state channel layout posted next.

[2026-12-23T21:21:51Z] CLAIM [w3-foam-population]: design-only, no file edits. Scope: REAL SEA FOAM PHYSICS + RENDERING. Target ranges: shaders/swash_sim.slang state/bed + foam block (lines 1-130, 555-780; coordinate w2 on 36-44/112-130/660-715, w1 on 143-226 ghost cells), shaders/common.slang shadeWaterSurface foam block (lines 519-552; w1 owns rest), shaders/ocean.slang foam/whitecap terms only, shaders/terrain.slang swash foam film block only, src/render/renderer.cpp additive foam textures/descriptors, src/sim/swash.cpp init/params. All other files read-only. NOTE to w4: bubble channel layout posted next.

[2026-12-23T21:25:37Z] NOTE [w3-foam-population] interfaces (design-only, no edits):
(1) BINDINGS: swashLayout: 0-6 existing, 7=matTex (w2), 8=WaveUB (w1), 9=foamIn (SAMPLED RGBA32F), 10=foamAuxIn (SAMPLED RGBA32F), 11=foamOut (STORAGE RGBA32F), 12=foamAuxOut (STORAGE RGBA32F), 13=FoamUB (UNIFORM_BUFFER compute, 192B, w3-owned; SwashUB stays 192B untouched). Scene layout: w2 14/15/16, w5 17-24, w3 adds 25=foamTex[swashCur] (SAMPLED_IMAGE), 26=foamAuxTex[swashCur] (SAMPLED_IMAGE), 27=oceanFoamTex (optional, w3). Manual .Load bilinear (no sampler) as swashSample. I will add Img foamTex[2], foamAuxTex[2] to renderer.h after swashTex/bedTex line 99-100 and update them in writeSceneSwashDescriptors()/writeSwashDescriptors(); descriptor pool SAMPLED_IMAGE +2, STORAGE_IMAGE +2, UNIFORM_BUFFER +1.
(2) STATE for w4 audio (read-only): foamTex RGBA32F 1024x640 row-major j*NX+i, cell centres, ping-pong -> use foamTex[swashCur]: r=Ft [m] thick whitecap air thickness (0..0.06), g=Fr [m] raft thickness (0..0.03), b=Gb [m] submerged bubble air column (0..0.05), a=ab [m] submerged mean bubble radius (2e-5..2e-3). foamAuxTex RGBA32F: r,g = advected detail displacement dx,dz [m]; b=a_s [m] surface mean bubble radius (1e-4..5e-3); a=age [s] (0..600; floating, or stranded when dry). Derived for audio: submerged number per m^2 N = Gb/((4/3)*pi*ab^3); void fraction = Gb/max(min(h,0.5),0.05); Minnaert f0=3.283/ab*sqrt(1+depth/10.33); surface cover = saturate(Ft/0.004+Fr/0.0012); injection intensity proxy = bedTex.a (TKE) and freshness Ft/(Ft+Fr). I will expose a helper writeFoamSceneDescriptors() so audio_reduce sets can be refreshed with swashCur; do NOT bind raw images once at init. Ping-pong means descriptors must update each frame like binding 8/9.
(3) w1: keep ghost block lines 143-226 owning it; please set ghost foam (currently line ~225 c.foam=0) to 0 for all foam fields - I will handle foam ghost separately; and keep common.slang shadeWaterSurface signature; I will replace only foam block lines 538-556 with a call into new shaders/foam.slang, and take calibrated sunRad/skyAmb as you pass them.
(4) w2: I keep bedTex channels semantics (bed.a=TKE, bed.z=stranded floating-foam inventory), do not repurpose them; your shoreTex stays separate. Foam population uses foamTex/foamAuxTex only; solver edits in swash_sim.slang are at lines ~1-60 bindings, foam advection ~553-560, diffusion ~646-648, foam closure ~698-730, dry path ~496-508; I will not touch your 36-44/112-130/660-715 ranges except reading kNew/breakInt which are computed there.
(5) w5: scene bindings 25/26 used by w3; I will sample your noise3D (binding 19) only if available, else a dedicated 3D foam noise volume; swash debug views 25-27 requested. Existing dump foam.png channels kept (r=F legacy-derived, g=stranded, b=sed) for test compatibility; hash will change (w2/w1 already do).

[2026-12-23T21:55:00Z] NOTE [w3-foam-population] w1 interface request: in common.slang shadeWaterSurface (after removing foam block 538-556) I need submerged-bubble scattering to modify the water-column term `underwater = bedLit*trans + L_inf*(1-trans)` (~line 492). Please either (a) add `float2 bubbles` (Gb [m air column], ab [m]) to the signature and call helper `applyBubbleColumn(underwater, bedLit, trans, L_inf, depth, V.y, bubbles)` from new shaders/foam.slang (returns exact old value when bubbles.x==0), or (b) leave the line and I will post-composite in ocean/terrain using fresnelDielectric. (a) is ~3 lines, cleaner. Also: ocean.slang whiteCap block 150-201 will become a WaveField-driven age/phase whitecap (wind response W=3.84e-6*U10^3.41) after your JONSWAP comps exist in u.wave; tell me final slot for wind speed / dominant wind-sea comp or I read u.p1.w + WaveUB[35..57].

[2026-12-23T21:56:00Z] FINAL [w3-foam-population]: Full plan below (design-only; no files modified).

# w3-foam-population — Real Sea Foam Physics + Rendering (Design)

Design-only. No files modified. Anchors are commit `46cce93`; equations/numeric examples re-derived and checked (Python for W(U), u_r, slab reflectance). Interfaces and binding numbers posted in two CLAIMs and one NOTE.

## 0. Evidence base (current code)

| Location | Current behaviour |
|---|---|
| `shaders/swash_sim.slang:5, 563-566` | Foam = one scalar `F` in `state.w`, advected with HLLC mass flux `fh` (upwind). No age, bubble size or material coordinate. |
| `swash_sim.slang:644-646` | Isotropic diffusion `min(max(nuT,2e-4),2e-3)*lapF`. |
| `swash_sim.slang:715-733` | Generation only on wet cells: `gen=foamGen*(1.20*breakInt*sat(|u|/1.2)+0.010*sqrt(max(k-0.02,0)))`; `foam=clamp(foam,0,foamMax); foam*=exp(-foamDecay*dt)` with ONE rate (`foamDecay=0.65 s^-1`, `swash.cpp:20`). Stranding if `h<foamMinDepth=0.02`: fraction `1-exp(-foamStrand*1.1dt)` into `bed.z` capped `0.08*foamMax`; re-entrain `1-exp(-foamStrand*1.6dt)`; strand decay `0.75*foamDecay`. Dry-flat path (515-523) zeroes `stateOut.w`. |
| `common.slang:194-197` | `simFoamOpacity(F)=smoothstep(0.10,0.36,F)` — hard all-or-nothing gate. |
| `common.slang:538-556` | Whole foam look: `fq=p*1.65+flow*time*0.72`; `warp=fbm2(fq*0.85)`; `l1=fbm2(fq*1.25+warp)`, `l2=fbm2(fq*3.6-warp*0.55-t*0.07)`, `cells=worley2(fq*5.6+warp*0.7)`; `str=lace*0.54+bubbles*0.46`; `dens=smoothstep(0.42-0.20cov,0.86-0.20cov,cov*(0.14+1.0str))`; `dens=saturate(dens*1.02)*0.92`; flat `foamCol=(0.92,0.94,0.95)*(0.20,0.24,0.30+sun*...+sky*0.62)`; `col=lerp(col,foamCol,dens)`. |
| `ocean.slang:12-14, 76-84` | Binds `swashTex` (a=foam), `bedTex`; `simF=sw.a`, `simFoamOpacity` at 198/201/214. |
| `ocean.slang:150-181` | Separate far-field whitecap: fixed lattices `fq=(0.50x,0.72z-0.62t)`, `p*2.1+(0.35t,-0.85t)`, `worley(p.x*1.15,p.y*1.65-0.9t)` → `bubbleLace=0.35+0.40*laceTh+0.25*bubbles+0.20*laceFine`; `whiteCap=smoothstep(0.34,0.82,breakSignal*(0.50+0.58*foamParam)*bubbleLace)`; memoryless, unrelated to sim foam. |
| `ocean.slang:195-214` | `foamCoverage=lerp(whiteCap,simFoamOpacity(simF),simW)` into `shadeWaterSurface`; debug view 3. |
| `terrain.slang:247-263` | Thin film calls `shadeWaterSurface(...,simFoamOpacity(foamF),...)`; stranded residue `smoothstep(0.030,0.075,strand)` × fixed `rq=p*1.9` worley/fbm at `p*2.6`. |
| `ocean.slang:264-267` | Underwater camera: foam is flat `foam*0.65` lerp to `(0.78,0.84,0.86)`. |
| `particles_sim.slang:14-21,202-232` | Spray respawn reads `sw.a` (F) as intensity/radius modifier. |
| `renderer.cpp:353-361,768-793,1534-1587,1600-1680` | Ping-pong RGBA32F `swashTex[2]`/`bedTex[2]`, parity sets, scene bindings 8/9, batched substeps, `dumpSim` reads state+bed and hashes them; `foam=ΣFΔ²`, `stranded=Σbed.zΔ²`. |
| `src/sim/swash.cpp:10-47,115-168` | Foam params via `swash.foam*`; init F=0, bed.z=0. |

### Root-cause diagnosis (why it looks repetitive, unlayered, white-patchy)

1. **Binary threshold chain on a scalar.** `F` is diffuse (steady ≈0.4 in surf). `simFoamOpacity` maps `<0.10→0`, `>0.36→1`; then `dens=smoothstep(...,cov*(0.14+str))` only becomes nonzero for `cov≳0.42` and saturates shortly after. No partial-opacity regime tied to physical thickness: thin/old foam is invisible or flat opaque white. `foamCol` is near-white `0.20,0.24,0.30 + sun*... + sky*0.62`, not energy-normalised → clips under current sun multipliers.
2. **One decay rate for all foam.** `exp(-0.65t)` = 1.54 s lifetime for thick whitecap AND thin rafts; real foam is multi-exponential (whitecap seconds; rafts tens of s–min; stranded minutes). One scalar cannot show fresh core + old lace.
3. **No age, no bubble size distribution.** Fresh thick aeration and old raft render identically; submerged microbubbles (milky turquoise water, Minnaert acoustics) don't exist in state. Coarse whitewater (high albedo, short life) vs fine raft (translucent, long life, yellowing) indistinguishable.
4. **Fixed 2D procedural lattice.** All foam is 2D Worley/fbm in world xz at fixed frequencies (base 0.6 m for `fq=p*1.65`, 0.18 m for worley `*5.6`), same in ocean/terrain/stranded; repeats forever.
5. **Fake advection `flow*time`.** Pattern coordinate uses instantaneous velocity × absolute time; a change in flow shifts the whole pattern, and it is never anchored to foam's material history.
6. **No strain stretching/windrows.** Isotropic round cells; no anisotropy or advected coordinates.
7. **No wind/wave link outside solver; no seam link.** Ocean whitecaps are a memoryless `breakSignal` × painted lattice; swash uses a different lattice on `F`; `lerp(...,simW)` cross-fades them; ghost boundary sets `c.foam=0` (`swash_sim.slang:220`), so no offshore breaking foam enters.
8. **Stranded foam is another thresholded lattice** (`terrain.slang:253-263`), cap `0.08*foamMax`, 0.49 s^-1 decay; cannot show thick fresh vs old cracked crust.
9. **No sub-cell AA**: `smoothstep(0.02,0.36,worley(...))` hard edges at 0.1 m; `hash21(p*95)` unfiltered sparkle.
10. **Foam invisible to water column.** `shadeWaterSurface` uses fixed `L_inf`/`trans`; no bubble extinction/scattering → no breaking-water milkiness or whitecap→submerged cloud transition (and audio has no bubble state).

## 1. Physics model: conserved two-layer bubble population with buoyancy, coalescence, dissolution, stranding, material coordinates

### 1.1 State variables (SI, gas air volume per area + bubble number per area)

Track **gas volume per unit area [m air]** and **bubble number per area [m^-2]**; advection is exactly conservative with the HLLC mass flux, and mean radius is derived (captures M0 and M3). Per swash cell (`foamTex` RGBA32F ping-pong 1024×640, 0.25 m):
- `r=Ft` thick/young whitecap air volume/area, 0..0.08
- `g=Fr` stabilised raft air volume/area, 0..0.03
- `b=Gb` submerged bubble-column air volume/area, 0..0.05
- `a=Nb` submerged bubble number/area

`foamAuxTex` RGBA32F ping-pong:
- `r=dx`, `g=dz` advected material-coordinate displacement [m]; detail sampled at `p+(dx,dz)`
- `b=Ns` surface bubble number/area
- `a=age` mean age of surface foam (or stranded deposit when dry), 0..600 s

Derived:
```
phi_t=0.65, phi_r=0.75; d_t=Ft/phi_t, d_r=Fr/phi_r
a_s = cbrt(3*(Ft+Fr)/(4*pi*max(Ns,eps)))   clamp [0.1,4] mm
a_b = cbrt(3*Gb/(4*pi*max(Nb,eps)))        clamp [10,2000] um
H_mix = clamp(h,0.05,0.5) m; beta = Gb/H_mix
a_t=a_s, a_r=0.55*a_s
```
Legacy outputs kept: `swashTex.w = saturate((Ft+0.5*Fr)/0.010)`; `bedTex.z` = stranded inventory `Σ strandVolume/S_STRAND`, `S_STRAND=0.02 m` per legacy unit, cap `0.08*foamMax` default (raise to 0.25 if w5 accepts baseline change). Initial state zeros.

### 1.2 Closures and parameter values

**Bubble terminal rise speed** (Stokes small, Clift-Grace-Weber cap mm; mu=1e-3, Δrho=1000, sigma=0.072):
```
u_r(a) = min( 2.18e6*a^2, 0.35*sqrt(a/0.002) )   [m/s]
```
30µm→1.96 mm/s; 50µm→5.45 mm/s; 100µm→21.8 mm/s; 200µm→87 mm/s; 500µm→0.175 m/s; 1mm→0.247 m/s; 2mm→0.35 m/s.

**Air entrainment by breaking/TKE** (extends existing closure; `breakInt`, `kNew` from `swash_sim.slang:692,700`; `foamGen` default 0.25):
```
S_air = foamGen*[ C_brk*breakInt*saturate(|u|/1.2) + C_tke*sqrt(max(kNew-0.02,0)) ]  [m/s]
C_brk=0.060 m, C_tke=0.006 m, f_sub=0.35
dFt_gen=(1-f_sub)*S_air*dt;  dGb_gen=f_sub*S_air*dt
ΔNs_gen=dFt_gen/((4/3)pi*a_inj_s^3), a_inj_s=0.5 mm
ΔNb_gen=dGb_gen/((4/3)pi*a_inj_b^3), a_inj_b=0.15 mm
```
Strong bore (`breakInt≈1, |u|≈1.5, k≈0.2`): `S_air≈0.0156 m/s`; with `k_t≈0.55/s` steady `Ft≈0.028 m` (2.8 cm air ≈ 4.3 cm foam); `breakInt≈0.4` → `Ft≈0.012 m`. TKE term ~4% at k=0.2, grows in bores.

**Buoyant rise → surface:**
```
S_rise = Gb*u_r(a_b)/H_mix  [m/s]
Gb -= S_rise*dt; Ft += S_rise*dt
Nb -= Nb*(S_rise*dt/max(Gb_old,eps))
Ns += S_rise*dt/((4/3)pi*a_b^3)
```
Transit `H_mix/u_r`: 100µm→11 s (partly dissolves), 500µm→1.4 s (whitecap), 30µm→125 s (mostly dissolves → persistent milky veil). One closure gives both whitecaps and underwater turbidity.

**Dissolution (Epstein–Plesset, air in water 1 atm):**
```
da/dt=-K_ep/(2a), K_ep=2.0e-12 m^2/s  (a^2(t)=a0^2-K_ep*t)
dGb_diss = -2*pi*Nb*a_b*K_ep*dt ;  if a_b<a_min=5um -> Gb=0,Nb=0
```
Lifetimes: 30µm→112 s, 50µm→1250 s, 100µm→5000 s.

**Turbulent breakup** (Kolmogorov; `l_mix=max(0.1*max(h,0.05),0.03)`, `C_eps=0.16`):
```
eps = C_eps*kNew^1.5/l_mix
We  = 1000*eps^(2/3)*a^(5/3)/0.072
k_brk = C_kb*(eps^(1/3)/a^(2/3))*saturate(We/We_c), We_c=1.2, C_kb=0.10
```
Each breakup splits into 8: `dNb=+7*k_brk*Nb*dt` (Gb conserved). Surface thick: `k_brk_s=C_brksurf*breakInt` (0.8/s) adds number, volume conserved. At k=0.2, eps≈0.143, We(1mm)≈0.038≪1.2 → bubbles come small from entrainment; only high-TKE bores (k≳1–2) break mm bubbles.

**Coalescence** (number down, volume conserved → radius grows):
```
k_cs = C_cs*saturate(beta/1e-3)*(u_r(a_b)/max(H_mix,0.05)), C_cs=0.5
k_ct = C_ct*saturate(Ft/0.008), C_ct=0.6 /s
dNb=-k_cs*Nb*dt; dNs=-k_ct*Ns*(Ft/(Ft+Fr))*dt
```
Implies `d(ln a)/dt=(k_coal-7 k_brk)/3`.

**Surface bursting / multi-timescale decay:**
```
k_t = kThick0*(a_s/a_ref)^0.3, kThick0=0.55/s, a_ref=1mm
dFt=Ft*(1-exp(-k_t*dt)); Ft-=dFt; Fr+=gamma*dFt, gamma=0.06
dNs_burst=Ns*dFt/max(Ft+Fr,eps)
dNs_raft=(gamma*dFt)/((4/3)pi*(0.5*a_s)^3)
k_r=0.06/s; dFr=Fr*(1-exp(-k_r*dt)); Fr-=dFr; dNs_loss=Ns*dFr/max(Ft+Fr,eps)
age+=dt; on fresh generation age*= (Ft+Fr)/(Ft+Fr+dFt_gen)
```
Continuous surf: `Ft≈0.014–0.028 m`, `Fr≈gamma*k_t*Ft/k_r≈0.05–0.09 Ft` (1–2 mm); after break stops thick foam gone in 3–5 s, raft persists 30–60 s (multi-exponential, age-layered).

**Optional sources:** wind aeration `S_wind=C_wind*max(W(U10)-0.01,0)*sat((U10-8)/12)`; rock wakes/cavities (Phase F3) `S_rock=C_rock*breakInt*sat(|u|/1.2)*rockMask` + cavity gas `G_cav` injected as Gb with `a_inj=0.2 mm` using w2 matTex/shoreTex mask if bound.

**Stranding / re-entrainment** (keeps existing causal tests: zero when foamStrand=0):
```
if h<foamMinDepth(0.02):
  frac=1-exp(-foamStrand*1.1*dt); dF=frac*(Ft+Fr); Ft*=(1-frac); Fr*=(1-frac)
  strandNew=min(strandCap, strandNew+dF/S_STRAND); age+=dt (crust ages; d frozen)
else:
  frac=1-exp(-foamStrand*1.6*dt); de=frac*strandNew; strandNew-=de; dF_in=de*S_STRAND
  Fr+=0.70*dF_in; Ft+=0.30*dF_in; Ns+=dF_in/((4/3)pi*(0.5*a_s)^3)
strandNew*=exp(-k_strand*dt), k_strand=0.5*k_r (~0.03/s; replaces 0.75*foamDecay)
```

**Advected material coordinates / strain stretching** (replaces `flow*time`):
```
D d / D t = -u  => d_new = advect_upwind(d_old) - u*dt
on new foam: d *= 1 - dF/(F_old+dF); clamp |d|<=32 m; stranded: d frozen
```
Renderer samples detail at `X=p+d`; since `X(x,t)` is a passive material label, its Jacobian `I+∇d` is the flow deformation gradient → shear/divergence automatically stretches/folds bubble lace into filaments, no separate strain channels. Fresh foam `d≈0` (anchored at birth); old foam rides the parcel.

**Assembly per wet cell after advection+hydro:** sources → rise/dissolution/coalescence/breakup → burst/raft decay → age → coordinate update → stranding/re-entrain → legacies/clamps. Volume budget auditable: `V_total=Σ(Ft+Fr+Gb,strand)Δ²` grows only by `S_air Δ² dt`, shrinks only by burst/raft loss + dissolution + strand decay + boundary outflow.

### 1.3 Where it runs

Integrate directly in `swash_step_main` per substep (exact conservative HLLC upwind with existing `fLx/fRx/fLz/fRz`; `breakInt,kNew,u,v,h,nuT` already in registers). Helper structs/functions above kernel: `loadFoam(i,j)`, `advectFoam(...)`, `evolveFoam(...)`. No second dispatch; synchronous with water. Fallback if register pressure hurts: separate `foam_ode` compute on `foamTex[cur]` (keep advection in-kernel). Dry-flat path (515-523): write foam/aux = 0, still increment stranded age and decay strandNew.

## 2. Storage, bindings and renderer changes

### 2.1 Resources
| Resource | Format | Size | Memory |
|---|---|---|---|
| `foamTex[2]` | RGBA32F, STORAGE+SAMPLED+TRANSFER_DST/SRC | 1024×640 | 2×10.49 = 21.0 MB |
| `foamAuxTex[2]` | RGBA32F same usage | 1024×640 | 2×10.49 = 21.0 MB |
| `uboFoam` | 192 B float4 f[12], CPU_TO_GPU | 1 slot | negligible |
| optional `oceanFoamTex[2]` | RGBA16F SAMPLED+STORAGE | 256×256 (4 m cells, -512..512 m) | 2×0.5 MB |

Aux uses RGBA32F (16-bit float storage images are not guaranteed across Vulkan 1.1 without `shaderStorageImageExtendedFormats`). Total swash state ~84 MB (42 existing + 42 new), fine on RTX 2050 4 GB / Iris Xe shared.

### 2.2 Bindings (posted/accepted)
- swashLayout compute: 0-6 existing; **7=matTex** (w2), **8=WaveUB** (w1 UBO), **9=foamIn** SAMPLED, **10=foamAuxIn** SAMPLED, **11=foamOut** STORAGE, **12=foamAuxOut** STORAGE, **13=FoamUB** UNIFORM_BUFFER compute 192 B.
- sceneLayout fragment sampled: 25=`foamTex[swashCur]`, 26=`foamAuxTex[swashCur]`, 27=optional `oceanFoamTex`. Manual `.Load` bilinear helpers (`foamSample`), no sampler assumption.
- Pool counts: SAMPLED_IMAGE 64→72, STORAGE_IMAGE 24→28, UNIFORM_BUFFER 32→34.
- `SwashUB` stays exactly 192 B (w1/w2/w5/tests untouched). Foam params in new `FoamUB` (src/sim/swash.h, packed by `fillFoamUB()` in src/sim/swash.cpp from `Params::getf("swash.foam.*")`; existing `swash.foamGen/foamDecay/foamStrand/foamMinDepth/foamMax` mapped in):
```
f[0]=(kThick0,kRaft,raftYield,subFrac)        // 0.55,0.06,0.06,0.35
f[1]=(C_brk,C_tke,aInjSub,aInjSurf)           // 0.060,0.006,1.5e-4,5e-4
f[2]=(K_ep,aMin,HmixMax,advMax)               // 2e-12,5e-6,0.5,32
f[3]=(C_cs,C_ct,C_brksurf,C_kb)               // 0.5,0.6,0.8,0.1
f[4]=(aRef,kStrandMul,strandScale,ageMax)     // 1e-3,0.5,0.02,600
f[5]=(FtMax,FrMax,GbMax,NsMax)                // 0.08,0.03,0.05,1e12
f[6]=(C_wind,C_rock,unused,unused); f[7..11] reserved
```

### 2.3 Renderer plumbing (`renderer.cpp/h`, `build.py`)
1. renderer.h: add `Img foamTex[2], foamAuxTex[2];` after line 99-100 (w4 reads read-only), `Buf uboFoam;`, `void writeFoamSceneDescriptors()` helper so audio_reduce sets can rebind foamTex[swashCur] each frame.
2. createImages after 353-361: create foam/aux ping-pong with `swashUsage`; destroyImages 283-284 destroy them.
3. swashLayout 206-212 add bindings 9-13; descPool 243-248 counts.
4. writeSwashDescriptors 768-779: bind 9=`foamTex[p]` RO, 10=`foamAuxTex[p]` RO, 11=`foamTex[1-p]` GENERAL, 12=`foamAuxTex[1-p]` GENERAL, 13=`uboFoam`.
5. writeSceneSwashDescriptors 783-793: also write 25/26 in dsetMain (and dsetReflect since reflections include foam-shaded terrain/rocks); sceneLayout add 25-27 FRAGMENT; write dummy views in writeDescriptors for unused sets.
6. recordSwashCompute 1534-1587: transition foam/aux `[nxt]` to GENERAL before dispatch and to SHADER_READ_ONLY after (same as swashTex/bedTex); ensure `[cur]` READ_ONLY. Parity unchanged.
7. uploadSwashTextures/initSwash 1416-1505: zero-upload both parities, transition READ_ONLY.
8. dumpSim 1600-1680: keep legacy channels/hash (state/bed); add optional foam readback stats `thick_m, raft_m, bubble_m, cover, mean_as_um, mean_ab_um, mean_age` and `foam_pop.png` (r=Ft/FtMax,g=Fr/FrMax,b=Gb/GbMax,a=age/ageMax); `foam.png` keeps r=F_legacy,g=strand,b=sed.
9. build.py: nothing if all in swash_sim+include foam.slang; add `("foam_ocean","foam_ocean.slang","foam_ocean_main","compute")` only for optional Phase F3b.
10. src/sim/swash.cpp: read/fill FoamUB; src/sim/swash.h: `FoamUB` + static_assert 192.

### 2.4 Solver edits (`shaders/swash_sim.slang`)
- Top 1-60: bindings 9-13, FoamUB, constants, comment (additive merge with w1 binding 8 / w2 binding 7).
- Helpers ~390-405: `loadFoam(i,j)` (zero for out-of-range; manual `.Load`), `advectFoam` (upwind using existing `f*.*.fh`), `evolveFoam`.
- Load current + 4 neighbor foam cells on non-dry cells (8 float4 loads, cached across 8×8 workgroup).
- Replace scalar advection 563-566, 588 with 8-field upwind; replace diffusion 644-646 with diffusion on Ft,Fr,Gb,Nb (+mild dx,dz).
- Replace closure 715-733 with §1.2; write `foamOut=(Ft,Fr,Gb,Nb)`, `foamAuxOut=(dx,dz,Ns,age)`; `stateOut.w=F_legacy`; `bedOut.z=strandNew`.
- Dry path 515-523: foamOut=0, aux age++, stranded decay.
- Ghost `j<0` (w1 lines 143-226): keep `c.foam=0`; helper returns zero out-of-range; Phase F3b may sample oceanFoamTex at seaward edge.
- Move `dudx,dvdx,dudz,dvdz` (611-622, inside wet scope) out only if rock-wake source is added in F3.

## 3. Optical shading: layered multiple-scattering slab + submerged bubble column + advected 3D detail

New **`shaders/foam.slang`** (include, w3-owned; avoids w1's `shadeWaterSurface` lines): `struct FoamSample`, `sampleFoam(foamTex, foamAuxTex, p, out inside)` manual bilinear, `foamSlab(...)` K-M, `applyFoamPopulation(...)`, `applyBubbleColumn(...)`, `oceanWhitecapSample(...)`.

### 3.1 Foam slab radiative transfer (Kubelka–Munk two-stream)
```
sigma_s = 3*phi*Q_ext/(4*a), Q_ext=2                 [1/m]
sigma_a = gamma_w*(1-phi)*sigma_w + c_org(age)*(0.35,0.65,1.00)  [1/m], gamma_w=4
c_org(age)=0.8*(1-exp(-age/120 s))
b = sqrt(max(sigma_a,0)/(sigma_s+sigma_a)); R_inf=(1-b)/(1+b)
tau = (sigma_s+sigma_a)*d
e1=exp(-b*tau); e2=exp(-2*b*tau)
R = R_inf*(1-e2)/(1-R_inf^2*e2)
T = (1-R_inf^2)*e1/(1-R_inf^2*e2)
```
(R+T≤1; tau→0 R→0,T→1; tau→∞ R→R_inf,T→0.) a=0.8mm,phi=0.65 → sigma_s=1219/m. Thick Ft=0.008 ⇒ d=12.3mm, tau≈15 ⇒ R≈R_inf 0.94–0.97 fresh, 0.85–0.90 aged. Thin lace Ft=0.0004 ⇒ d=0.62mm, tau≈0.75 ⇒ R≈0.45,T≈0.55 (translucent). No binary threshold.

Lighting (w1 radiometry, energy-normalised 1/pi):
```
E_irr = sunRad*ndl*sh + skyAmb;  L_irr = E_irr/pi
sss = 0.25*saturate(dot(-V,L)*0.5+0.5)*exp(-0.4*tau)
L_foam = R*L_irr*(1+sss)
```
Layering raft then thick: `L1 = R_r*L_irr*(1+sss_r)+T_r*L_water; L2=R_t*L_irr*(1+sss_t)+T_t*L1`. Specular film sheen: `+sunRad*ggxSpec(N,L,V,alpha=0.35)*ndl*sh*0.05*(R_t+R_r)`; distance-AA sparkle (hash thresholded by pixel footprint, no shimmer).

Sub-cell coverage/thickness/age — no 2D lattice:
```
X=float3(p.x+dx, wp.y*1.5, p.y+dz)
n_cov = foamNoise3D(X/8.0, warp); n_lace=foamNoise3D(X/0.9); n_thick=foamNoise3D(X/3.2)
A_t=saturate(Ft/0.006); A_r=saturate(Fr/0.0025); w=0.10+0.08*pixFootAA
c_t=smoothstep(1-A_t-w,1-A_t+w,0.55*n_cov+0.45*n_lace)
c_r=smoothstep(1-A_r-w,1-A_r+w,0.55*n_cov+0.45*n_lace2)
d_t_eff=(Ft/phi_t)*c_t*(0.55+0.9*n_thick);  d_r_eff=(Fr/phi_r)*c_r*(0.55+0.9*n_thick2)
a_t=a_s*exp(0.25*(n_lace-0.5)); a_r=0.55*a_t
```
Dense white core at A_t→1, lacy translucent holes at low A_t, separate thinner/yellower raft with own noise & age; advected coords stretch filaments; AA widens w and fades high-freq octaves (mip bias from pixFoot). `foamNoise3D`: 3D tileable 64³ RGBA8 mips or 128³ R8 (2–8 MB; bake once in renderer init; reuse w5 noise3D binding 19 if channels match, else own scene binding 28+ `foamNoise`).

Stranded foam (terrain 253-263): same `foamSlab` dry-crust params `d=bed.z*0.05 m`, a=0.3mm, `gamma_w=1.5`, `c_dirt=1.5`, cracks from 3D noise at `p+(dx,dz)` frozen on bed, age aux.a; composite `R+T*sandCol`, coverage `A=saturate(bed.z/0.05)`.

### 3.2 Submerged bubbles in the water column
```
Sigma_b = 3*Gb*Q_ext/(4*a_b);  tau_b=(1-g)*Sigma_b/max(V.y,0.25), g=0.85
tau_a = sigma_w(lambda)*depthPath (w1 vector)
kappa = sqrt(tau_a*(tau_a+2*tau_b))
R_wb = tau_b/(tau_a+tau_b+kappa+1e-6)
T_bed = exp(-(tau_a+tau_b))
underwater_new = R_wb*L_irr_water + T_bed*bedLit
```
Falls back exactly to old formula when Gb=0. Example Gb=2e-4 m, a_b=100µm: Sigma_b=1.5 → red R_wb≈0.10, blue≈0.4–0.5 (milky turquoise), bed hidden under breaking foam; visible submerged veil where foam dives. Merge point with w1: pass `float2 bubbles=(Gb,a_b)` into shadeWaterSurface and call helper (or fallback `(1-F)*bubbleAdd` using fresnelDielectric).

### 3.3 Far-field whitecaps (`ocean.slang:150-201`, wind response)
Use w1 shared WaveField (FrameUB slots 35-57: 2-3 swell + 7 JONSWAP wind-sea comps, `W(U10)=3.84e-6*U10^3.41`):
```
W(U10): U=5→0.00093, 10→0.00987, 15→0.0393, 20→0.105  (Monahan & O'Muircheartaigh)
j* = argmax(k_j A_j); phi = omega*t - k*d.p + phase;  age_w = mod(phi,2pi)/omega [s]
P_b = saturate(foamBreak)*smoothstep(0.3,0.9,steepness/stokesLimit)   // w1 output
Ft_oc = Ft_ref*(W(U10)/0.01)*P_b*exp(-age_w/tau_t)*M_noise,  tau_t=1.6 s
Fr_oc = raftYieldOcc*Ft_oc*(1-exp(-age_w/tau_r)), tau_r=12 s, raftYieldOcc~0.1
a_s_oc=0.8 mm; age_oc=age_w
```
`M_noise`: lateral fragmentation from 3D noise in wave-group frame `X=p-c_g*t` (`c_g=omega/(2k)` along dominant dir, cross-wave stretch 0.5), scales 0.8 m and 3.2 m → patches travel with wave groups, fresh crests, aging trails; mean coverage after erosion ≈ W(U10) (±25%). Wind speed enters through W(U10) and JONSWAP steepness. Blend with swash population over 18 m band using `swashDomainWeight(p,18)` and the SAME `applyFoamPopulation` so colour/opacity is continuous. Optional Phase F3b: coarse 256² `oceanFoamTex` (4 m cells, advected by wave-group velocity+wind, sources from W(U10)/breaking) feeds swash ghost boundary for exact continuity.

### 3.4 Debug views
Add foam debug views 25=(Ft/FtMax,Fr/FrMax,Gb/GbMax,age/ageMax), 26=(a_s/max,a_b/max,tau_b,R_wb), 27=(dx,dz,coverage,1) in `swashDebugView` or new helper; wire in ocean/terrain debug branches.

## 4. Performance and memory budget

| Item | Budget |
|---|---|
| Memory | +42 MB foam+aux 32F ping-pong, +2–8 MB 3D noise, +1 MB optional ocean foam; total swash ~84 MB. |
| Solver | per cell/substep: 8 neighbor float4 loads (8×8 workgroup cached), 8 stores, ~70 flops, 2 exp, 2 cbrt, 1 pow → +0.08–0.20 ms/frame at 3 substeps RTX 2050; +0.25–0.55 ms Iris Xe. Skip ODE on dry cells; guard cbrt when V tiny; fallback separate pass or 30 Hz foam. |
| Renderer | +8 `.Load` bilinear foam samples and +2–4 3D noise taps per water pixel ONLY when foam/break signal > tiny threshold (early-out; most ocean pixels no foam). +0.15–0.35 ms 1080p RTX 2050; +0.4–0.8 ms Iris Xe in surf views; negligible elsewhere. Reflection pass optional. |
| Tiers (with w5) | low: 1 noise octave, no raft detail, no ocean bubbles, foam ODE once/frame; med: 2 octaves; high: 3 octaves + sparkle + optional ocean foam. |
| Target | 60 fps RTX 2050 thermal / Iris Xe 1080p; foam total ≤0.5 ms high, ≤0.15 ms low. |

## 5. Validation tests and metrics (hand to w5's tests/run_swash_tests.py as T13)

1. **Rise/dissolution analytic**: u_r table matches §1.2 within 1%; a^2(t)=a0^2-K_ep t for 30/50/100µm (lifetimes 112/1250/5000 s).
2. **Closed-basin gas conservation**: bowl init, forcing off, inject known Ft0/Gb0 or run storm 10 s then sources off 60 s, sinks off: |Σ(Ft+Fr+Gb)Δ² + strand*S_STRAND*Δ² − initial|/initial < 1e-3 across wet/dry fronts and stranding/re-entrainment; repeat dump-sim hash identical (deterministic).
3. **Multi-timescale decay**: after forcing stops, Ft e-fold rate 0.35–0.8/s (a_s-dependent); Fr/initial >0.05 after 20 s while Ft<1e-3 initial by 15 s; two-exponential fit.
4. **Buoyancy sorting**: bowl column inject Gb at a_b=50µm vs 500µm; after 5 s 500µm: Gb drops >50%, Ft rises correspondingly; 50µm retains >80% Gb; 30µm a_b shrinks (dissolution).
5. **Stranding causality** (extend T5): foamStrand=0 → stranded 0; =5 → stranded>0; re-wetting re-entrains (strand falls, Fr/Ft rises); volume closed without decay.
6. **Strain/advection**: channel init with foam blob 10 s: (dx,dz) matches −∫u dt within 5%; blob covariance aspect ratio grows; frame-to-frame cross-correlation peak follows flow, not flow*t.
7. **Foam optics monotonicity/layering**: patch series Ft∈{0.0005,0.001,0.002,0.004,0.008}: mean alpha monotonic, no adjacent jump >0.25; partial-coverage fraction (0.05<α<0.95) >0.20; fresh vs aged(300 s) b/r ratio drops ≥5% (yellowing); thick core + lace edge present.
8. **No blowout**: with w1 radiometry+auto-exposure, fraction of foam pixels with any channel >0.98 <0.5%; mean foam albedo in [0.80,0.97].
9. **No tiling/repetition**: foam mask autocorrelation at lag 0.6 m and 1.5 m <0.15 (old lattice >0.4); FFT has no isolated peak >8× neighbourhood; age frames show pattern advected with flow.
10. **Submerged bubbles**: Gb=2e-4, ab=1e-4 → red transmittance ratio vs no bubbles <0.5, blue >0.3; bed contrast drops; Gb=0 matches baseline <0.5%.
11. **Wind response**: far-field whitecap coverage at U=5,10,15,20 tracks W(U10) within ±25%; zero at U<3; crest-fresh vs trail-aged gradient measurable.
12. **Seam continuity**: mean foam alpha discontinuity across boundary band <0.05; A/B shots.
13. **Perf**: GPU timestamps around swash dispatch + foam shading; RTX 2050 1080p ≤16.6 ms; Iris Xe 1080p target; foam delta ≤0.5 ms high / 0.15 ms low.
14. **Audio interface** (w4): foamTex/aux readback gives N=Gb/((4/3)pi ab^3), void fraction Gb/H_mix, radii in range; Minnaert f0 histograms move when aInjSub changes.

Baselines/hash: foam changes alter `swashTex.w`/`bed.z` and the dump hash + foam.png → w5 updates baselines. Add `swash.foam.population` (0=legacy exact block, 1=new default) for A/B; keep legacy block until F2 verified.

## 6. Work packages, order, ownership

| ID | Task | Files / ranges | Depends | Verify |
|---|---|---|---|---|
| F0 | Foundation: FoamUB, params, renderer textures/bindings/transitions/dump, build entries | src/sim/swash.h, src/sim/swash.cpp, renderer.h (~99-100 + helper), renderer.cpp (283-284, 353-361, 206-212, 243-248, 768-779, 783-793, 1534-1587, 1416-1440, 1600-1680), build.py optional | binding agreement w1/w2/w5 | `python build.py` OK; swash dispatch runs; legacy hash unchanged |
| F1 | Solver population: advection, sources, rise/coalescence/breakup/burst/raft/age/coords/stranding, dry path, legacy F | swash_sim.slang (31-37, 515-523, 563-579, 640-648, 715-733, 778-779, helpers ~390-405) | F0; w1 ghost + w2 TKE block frozen | tests 1-6, 10-12 sim side, 13 |
| F2 | Optics: K-M slab, layered raft/thick, submerged bubbles, advected 3D detail, stranded crust; remove old foam blocks | new shaders/foam.slang; common.slang 194-197, 538-556 + include + debug; ocean.slang 150-214, 264-267, 276; terrain.slang 247-263; underwater hook merge w1 | F1 state layout; w1 shadeWaterSurface final | tests 7-9, 12, 13; shots |
| F3 | Far-field wind whitecaps + seam; optional coarse ocean foam field + rock wake/cavity sources | ocean.slang 150-201, foam.slang, optional foam_ocean.slang + renderer pipeline, w2 matTex | F2; w1 WaveField 35-57; w2 binding 7 | tests 11, 12, 13 |
| F4 | Audio bindings + perf tiers + tests/docs handoff | renderer.cpp audio write helper, build.py, tests (w5), docs/SWASH_SIM.md foam section (w5) | F1-F3 | test 14, full suite, 60 fps tiers |

Order: **F0 → F1 → F2 → F3 → F4** (F2 shading code may be written in parallel against synthetic state, merged after F1 freezes channels). Single writer for renderer.cpp descriptor/transition ranges per phase; w3 only additive ranges. SwashUB stays 192 B; bedTex semantics untouched; swashTex layout unchanged (only `.w` derived).

## 7. Conflicts, risks, open questions

- **Bindings**: scene 14/15/16 w2, 17–24 w5, 25–27 w3; swash 7 w2, 8 w1, 9–13 w3. Update pool counts; write all scene-set bindings (Vulkan requires bound descriptors valid).
- **w1 merge point**: shadeWaterSurface signature/underwater hook (posted; fallback post-composite).
- **w5 noise3D**: reuse binding 19 if RGBA8 mipmapped 64³; else dedicated `foamNoise` binding 28+.
- **w2**: keep bed.a=TKE and bed.z=stranded; rock wake/cavity mask optional F3.
- **Register pressure** in swash kernel: if occupancy/perf drops >0.3 ms, move ODE to separate compute pass (advection stays in-kernel).
- **RGBA16F storage risk** → RGBA32F aux.
- **Advected-coordinate discontinuities** fresh vs old parcels: blend d→0 on generation, mild diffusion on (dx,dz), verify no tearing; stranded d frozen.
- **Tuning**: foam amount/albedo coupled to w1 exposure; calibrate after w1 lands (test 7/8 thresholds may retune ±10%). Old hash/stranded/localization baselines change intentionally; legacy flag enables A/B.
- **Iris Xe perf**: foam ODE once/frame or separate pass; disable ocean bubble column low tier; early-out shading.
- **Sampling**: manual `.Load` bilinear everywhere; no hardware R32F filtering assumption.
- **Open**: final FoamUB defaults after visual calibration; analytic far-field vs coarse `oceanFoamTex` (analytic cheaper; coarse only if boundary continuity/audio needs it).

Verification: all anchors re-read at commit 46cce93; equations dimensionally checked; W(U), u_r, R_inf recomputed in Python; no files edited (appends only to docs/rsi_plan_pass3.md).
[w3-foam-population] FINAL (initial):
**w3-foam-population — final report (design-only, no source files modified; full plan appended to `docs/rsi_plan_pass3.md`, interfaces posted in CLAIM/NOTE entries)**

## 1. Root-cause diagnosis (code-grounded, commit `46cce93`)

1. **Binary threshold on one scalar.** `swashTex.w = F` is diffuse (steady ≈0.4 in surf). `simFoamOpacity(F)=smoothstep(0.10,0.36,F)` (`common.slang:194-197`) turns it into an all-or-nothing mask; then `dens=smoothstep(0.42−0.20cov, 0.86−0.20cov, cov·(0.14+str))` (`common.slang:538-556`) only becomes non-zero for `cov≳0.42` and saturates immediately. There is no partial-opacity/thickness regime, and `foamCol` is a near-white additive not energy-normalised → flat white patches that clip under the old ×3 sun gains.
2. **One decay rate for all foam.** `foam *= exp(-0.65·dt)` (`swash_sim.slang:731`) = 1.54 s lifetime for thick whitecap *and* thin surfactant rafts. Real foam is multi-exponential (whitecap seconds; rafts tens of s–min; stranded crust minutes), so fresh cores and aged lace cannot coexist.
3. **No age, no bubble-size state, no submerged bubbles.** Fresh thick aeration and old raft render identically; the water column has no bubble extinction/scattering (milky turquoise surf water missing), and audio has no bubble population.
4. **Fixed 2D lattice.** Everything is 2D Worley/fbm in world xz at fixed frequencies (`fq=p*1.65`, worley `*5.6`, ocean `p.x*0.50,p.y*0.72−0.62t`, terrain `rq=p*1.9`); the same lattice repeats everywhere in ocean, swash and stranded foam.
5. **Fake advection.** `fq = p*1.65 + flow*time*0.72` uses instantaneous velocity × absolute time: a change in flow shifts the whole pattern, and it is never attached to the foam’s material history; no strain stretching.
6. **No wind/wave link outside the solver; no seam.** Far-field whitecaps are a memoryless `breakSignal` × painted lattice; inside the domain a different lattice is driven by `F`; `lerp(whiteCap, simFoamOpacity(simF), simW)` cross-fades two unrelated patterns. The swash ghost sets `c.foam=0` (`swash_sim.slang:220`), so no breaking foam enters from offshore.
7. **Stranded foam** is another thresholded lattice (`terrain.slang:253-263`) with cap `0.08·foamMax` and 0.49 s⁻¹ decay — no fresh/aged crust distinction.

## 2. Population physics model (SI, conservative)

**State (two new RGBA32F ping-pong textures, 1024×640):**
- `foamTex`: `r=Ft` thick whitecap air volume/area [m], `g=Fr` raft air volume/area [m], `b=Gb` submerged bubble-column air volume/area [m], `a=Nb` submerged bubble number/area [m⁻²].
- `foamAuxTex`: `r=dx, g=dz` advected material-coordinate displacement [m], `b=Ns` surface bubble number/area [m⁻²], `a=age` [s].
- Derived: `a_s=cbrt(3(Ft+Fr)/(4πNs))` (surface mean radius), `a_b=cbrt(3Gb/(4πNb))` (submerged radius), `H_mix=clamp(h,0.05,0.5)`, `β=Gb/H_mix`, `d_t=Ft/0.65`, `d_r=Fr/0.75`.

Tracking (volume, number) makes advection exactly conservative with existing HLLC face fluxes and gives bubble radius from moments (no intensive advection):

- **Entrainment:** `S_air=foamGen·[0.060·breakInt·sat(|u|/1.2)+0.006·√max(kNew−0.02,0)]` m/s; 65% → `Ft` with `a_inj=0.5 mm`, 35% → `Gb` with `a_inj=0.15 mm`. Strong bore gives steady `Ft≈0.012–0.028 m`.
- **Buoyancy:** `u_r(a)=min(2.18e6·a², 0.35·√(a/0.002))` m/s (30 µm→2 mm/s, 100 µm→22 mm/s, 500 µm→0.175 m/s). Rise flux `Gb·u_r(a_b)/H_mix` transfers gas + bubbles to `Ft/Ns`. This alone yields whitecaps from mm bubbles and a persistent milky veil from 30–100 µm bubbles.
- **Dissolution:** Epstein–Plesset `da/dt=−K_ep/(2a)`, `K_ep=2e-12 m²/s`; 30 µm lives 112 s, 100 µm 5000 s.
- **Breakup:** `ε=0.16·k^{3/2}/l_mix`, `We=1000·ε^{2/3}a^{5/3}/0.072`; number +700% per event (volume conserved) when `We>1.2` (only high-TKE bores).
- **Coalescence:** number decays, volume conserved → radius grows; submerged `k_cs=0.5·sat(β/1e
[orchestrator] Run finished: 5 approved, 0 unresolved, 0 failed of 5. Awaiting final synthesis.
