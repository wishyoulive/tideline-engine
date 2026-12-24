# Pass 3 Integration Audit & Merge Plan (READ-ONLY audit; no source edits)

Audited 2026-12-24 from current worktrees, without building or running GPU tests.

> **State changes during audit:** `wt_foam` (W3) was committed while this audit ran:
> `bee6e84 Pass 3 W3: real sea foam population state + layered foam optics`, and
> `wt_foam/docs/PASS3_W3_STATUS.txt` now exists. `wt_rocks` (W2), `c++_build` (W1+W4),
> and `wt_world` (W5 @ `75c6202`) otherwise match the requested state. Status docs are
> slightly stale relative to current files (noted in §4).

---

## 1. Exact files changed per branch and conflicts

### 1.1 File inventory

| Branch / worktree | Commit state | Deliverable files changed/added vs `46cce93` |
|---|---|---|
| `c++_build` / `main` (W1 + W4, uncommitted) | no commit | **W1:** `shaders/common.slang`, `shaders/ocean.slang`, `shaders/sky.slang`, `shaders/sky_gen.slang`, `shaders/swash_sim.slang`, `src/main.cpp`, `src/render/renderer.cpp`, `src/render/renderer.h`, `docs/PASS3_W1_STATUS.txt` (untracked). **W4:** `src/audio/audio.cpp`, `src/audio/audio.h`, `src/audio/acoustics.cpp` (new), `src/audio/acoustics.h` (new), `src/app/interactive.cpp`, `tools/audio/audio_test.cpp`, `docs/AUDIO.md`. Untracked orchestrator docs: `docs/TODO.md`, `docs/rsi_plan_pass3.md`. Scratch: `shots/w1/**`. |
| `wt_rocks` / `wave-rocks` (W2, uncommitted) | no commit | Modified: `build.py`, `shaders/common.slang`, `shaders/ocean.slang`, `shaders/rock.slang`, `shaders/swash_sim.slang`, `shaders/terrain.slang`, `src/main.cpp`, `src/render/renderer.cpp`, `src/render/renderer.h`, `src/sim/swash.cpp`, `src/sim/swash.h`, `src/world/world.cpp`, `src/world/world.h`. New: `shaders/shore_state.slang`, `shaders/surface.slang`, `src/world/shore_state.h`, `src/world/rock_gen.cpp`, `docs/PASS3_W2_STATUS.txt`; scratch `shots/w2_rocks/**`, `shots/w2test*`. |
| `wt_world` / `wave-world` (W5, committed `75c6202`) | committed | `docs/PASS3_W5_STATUS.txt`, `docs/SWASH_SIM.md`, `docs/SWASH_TESTS.md`, `shaders/bloom.slang`, `shaders/common.slang`, `shaders/ocean.slang`, `shaders/post.slang`, `shaders/sky.slang`, `shaders/terrain.slang`, `src/gpu/vk.cpp`, `src/gpu/vk.h`, `src/main.cpp`, `src/render/renderer.cpp`, `src/render/renderer.h`, `src/world/world.cpp`, `tests/baselines/render_quality.json`, `tests/run_swash_tests.py`. |
| `wt_foam` / `wave-foam` (W3, committed `bee6e84` during audit) | committed | `docs/PASS3_W3_STATUS.txt`, `shaders/common.slang`, `shaders/foam.slang` (new), `shaders/ocean.slang`, `shaders/swash_sim.slang`, `shaders/terrain.slang`, `src/main.cpp`, `src/render/renderer.cpp`, `src/render/renderer.h`, `src/sim/swash.cpp`, `src/sim/swash.h`, `tests/foam_cpu_check.py` (new). No `build.py` change (`foam.slang` is an include). Untracked `docs/rsi_plan_pass3.md`. |

### 1.2 Shared UBO slot counts — **hard conflict**

| Source | Slots | Layout |
|---|---|---|
| Base `46cce93` | 27 | `0..26` |
| W5 `75c6202` | **32** (`UboData f[32][4]`) | `0..26` + `27=p13` (quality/cloud steps/scale/shadow steps), `28=p14` (flare/godrays/bloomThreshold/bloomKnee), `29=p15` (cloud base/top/windX/windZ), `30=p16` (cloud sigma/phase/post saturation/cloud ambient), `31=p17` (renderScale/oceanLod/terrainDetail/perfLog) |
| W1 current `main` | **58** (`UboData f[58][4]`) | `0..26` + `27=p13` (water clarity, **currently unread in shaders**), `28..30=p14..p16` (zero), `31..34=reflVP_R0..R3`, `35..57=WaveUB` (23 float4 / 368 B) |
| W2 | base 27 | Adds `p12.z = shore.canonical`; `p12.w = gravity` untouched; uses `u.p12.z` in terrain/ocean/rock |
| W3 | base 27 | Adds `p7.w = swash.foam.population` (setCommon); reads `u.p7.w` in ocean/terrain; no new slots |

**Conflicts:**
1. W1 slot 27 (`p13` clarity) collides with W5 slot 27 (`p13` quality/cloud).
2. W1 `reflVP` at 31..34 collides with W5 `p17` at 31.
3. W1 `WaveUB` at 35..57 would overlap nothing in W5 itself, but `reflVP` shift forces WaveUB tail move.
4. W2 sets `p12.z=shore.canonical` while W1/W5 set `p12.z=0.0f` and never set canonical; W1/W5 `p12.w=gravity` (needed by `gravAccel()`). No shader reads the old "wading flag" `p12.z` (only comments/compute `u[10]`), so reuse is safe **if setCommon sets it**.
5. W3 `p7.w=population` is overwritten with `0.0f` by W1/W5/W2 setCommon.
6. W5 changes `p6` near/far `0.15/30000`; W1 keeps `0.1/22000`.

**Recommended merged `FrameUB` / `UboData`: 60 float4 slots (960 B)** — keep W5's p13..p17 at 27..31, move W1:
```
0..26   legacy unchanged (p12 = x,y wind dir; z=shore.canonical; w=gravity)
27 p13  W5: render quality, cloud steps, cloud scale, cloud shadow steps
28 p14  W5: flare, godrays, bloom threshold, bloom knee
29 p15  W5: cloud base, cloud top, cloud windX, cloud windZ
30 p16  W5: cloud sigma, cloud phase, post saturation, cloud ambient
31 p17  W5: renderScale, oceanLod, terrainDetail, perfLog
32..35  W1 reflVP_R0..R3 (was 31..34)
36..58  W1 WaveUB (23 float4, 368 B; was 35..57)
59 p18  W1 water clarity (or spare; currently unused in shaders)
```
Update `shaders/common.slang` FrameUB, `renderer.h` `UboData f[60][4]`, `renderer.cpp` `U_*` enum/`setCommon`/WaveUB copy offset `U_WAVE=36`, `writeWaveUbo` unchanged, W5 T0 test `f[32][4]` -> `f[60][4]`, and any `set4`/`setRows` callers. All UBO buffers are created with `sizeof(UboData)` and `writeUbo` defaults to `sizeof(UboData)`, so resize propagates automatically.

### 1.3 Scene descriptor set (set 0) — conflicts and merged layout

| Binding | Type / stages | Owner / merged content | Conflict |
|---|---|---|---|
| 0 | UBO V\|F | FrameUB | — |
| 1 | Sampler V\|F | sampClamp | — |
| 2 | SampledImage V\|F | skyTex | — |
| 3 | SampledImage F | shadowTex | — |
| 4 | SampledImage F | reflTex | — |
| 5 | SampledImage V\|F | heightTex | — |
| 6 | SampledImage F | dummy16 | — |
| 7 | Sampler V\|F | sampSky | — |
| 8 | SampledImage V\|F | swashTex[swashCur] | — |
| 9 | SampledImage V\|F | bedTex[swashCur] | — |
| 10 | StorageBuffer V | particlesBuf | — |
| 11 | SampledImage **V\|F** | footprintImg | W2 expands stage to VERTEX\|FRAG (terrain/Ocean VS) |
| 12 | SampledImage V\|F | swashElevTex | — |
| 13 | SampledImage F | cloudNoiseTex | — |
| **14** | SampledImage **V\|F** | **W2 matTex** (RGBA8 1024x640) | **W5 put cloudShapeTex here** |
| **15** | SampledImage **V\|F** | **W2 shoreTex[swashCur]** (RGBA16F) | **W5 put sampNoise SAMPLER here** |
| 16 | StorageBuffer **V\|F** | **W2 worldData** (MaterialRec[32]+RockRec[64], 36,864 B) | free in W5 (W5 uses 14/15 only) |
| 17 | SampledImage F | **W5 cloudShapeTex** (Texture3D 64^3) | renumber from 14 |
| 18 | Sampler F | **W5 sampNoise** (repeat/linear 3D) | renumber from 15; update `sky.slang` + renderer + T0 |
| 19..24 | — | reserved (future detail/noise/LOD per plan) | — |
| 25 | SampledImage F | W3 foamTex[swashCur] (RGBA32F) | free |
| 26 | SampledImage F | W3 foamAuxTex[swashCur] (RGBA32F) | free |
| 27 | SampledImage F | W3 reserved oceanFoamTex / dummy16 placeholder | free; declared in ocean/terrain |

Note: W5 status said its cloud pass also considered 17-24; actual W5 commit only added 14/15. Renumbering W5 to 17/18 resolves W2's reserved 14/15/16 cleanly and leaves 19-24 for later detail. All scene sets (`dsetShadow`, `dsetReflect`, `dsetMain`) must be rewritten for 14,15,16,17,18,25,26,27; scene stage flags union: 11/14/15/16 need VERTEX|FRAG (terrain VS uses matTex/shoreTex/footprint; rock VS/FS uses worldData/footprint; ocean FS/VS). `dsetReflect` also needs 25/26/27 and cloud bindings valid because sky raymarch + terrain/rock draw in the reflection pass.

### 1.4 Swash compute descriptor set — merged layout (additive by design)

| Binding | Type | Owner / content | Notes |
|---|---|---|---|
| 0 | UBO_DYNAMIC | SwashUB (192 B, stride `swashUboStride`) | unchanged; `u[7].w = canonical` (W2) |
| 1,2,3 | SampledImage | heightTex, swashTex[p], bedTex[p] | unchanged |
| 4,5 | StorageImage | swashTex[1-p], bedTex[1-p] | unchanged |
| 6 | SampledImage | swashElevTex | canonical rock obstacles baked (W2) |
| 7 | SampledImage | **W2 matTex** | W3 wrote placeholder swashElevTex here; replace with matTex (both SAMPLED_IMAGE) |
| 8 | UBO (368 B) | **W1 waveUbo (WaveUB)** | W3 wrote placeholder `uboMain` UBO here; replace with `waveUbo`, range `sizeof(WaveUboData)` |
| 9 | SampledImage | **W3 foamTex[p]** | |
| 10 | SampledImage | **W3 foamAuxTex[p]** | |
| 11 | StorageImage | **W3 foamTex[1-p]** | |
| 12 | StorageImage | **W3 foamAuxTex[1-p]** | |
| 13 | UBO (192 B) | **W3 FoamUB** | |
| 14 | SampledImage | **W2 shoreTex[p]** | |
| 15 | SampledImage | **W2 footprintImg** | |

`swash_sim.slang` bindings after merge: all `0..15` exist (no gaps); W3's header comment lists 7/8 reserved, W2's header lists 7/14/15, W1 adds 8; combine struct/declarations once. W3 layout `writeSwashDescriptors` placeholder `7` and `8` must be deleted and replaced by W2/W1 writes.

### 1.5 Shore compute descriptor set (W2, new) — no direct collision, hazards

W2 `shoreLayout` / `dsetShore[2]` / `pipeShore` (`shore_step_main`, 21st shader entry):
```
0 UBO_DYNAMIC ShoreUB (128 B, same dynamic stride as swash UBO; u[8] floats)
1 StorageImage  stateRW = swashTex[nxt]   (read-only contents; W2 declares RW)
2 StorageImage  bedRW   = bedTex[nxt]     (writes .g sediment in place)
3 SampledImage  swashElevTex
4 SampledImage  matTex
5 SampledImage  footprintTex
6 SampledImage  shoreTex[cur]
7 StorageImage  shoreTex[nxt]
```
- `bedRW.g` is modified in place after `pipeSwash` writes `bedTex[nxt]`: a compute→compute barrier is issued between dispatches. Validate with `--validate`; ideally change binding 2 to a separate RW storage image or confirm execution dependency covers WAW/RAW with image layouts (`bedTex[nxt]` is `GENERAL` for both). `shore_step` is skipped when `shore.canonical=0`, but descriptors/layouts still exist.
- `uboShore` must be sized `swashUboStride * SWASH_SUB_MAX` (W2 does this); merged init must allocate it alongside `uboSwash`.

### 1.6 Descriptor pool sizing

- Base: 32 sets, UB 32, UB_DYNAMIC 4, sampler 24, sampled 64, storage image 24, storage buffer 8.
- W2: 48 sets, UB 48, UB_DYNAMIC 8, sampler 32, sampled 128, storage image 32, storage buffer 16.
- W3 (uncommitted base): pool raised UB 34, sampled 72, storage image 28; sets still 32 — **too small for merged 48+ sets/descriptors**.
- W5: base pool unchanged 32 sets.
- W1: base pool unchanged (adds 1 UB descriptor per swash set = +2 UB).
- **Merged recommendation:** `maxSets=48`, `UB=64`, `UB_DYNAMIC=8`, `sampler=32`, `sampled=192`, `storage image=48`, `storage buffer=24` (W2's 128 sampled is likely enough but adding 17/18/25/26/27 to 3 scene sets plus foam/swash extras is tight; 192 is safe). If W4 adds `audio_reduce` sets/buffers, add headroom (or a separate pool).

### 1.7 W4 audio readback — current state / descriptor impact

- W4 changes (`audio.*`, `acoustics.*`, `interactive.cpp`, `tools/audio/audio_test.cpp`, `docs/AUDIO.md`) do **not** touch `renderer.cpp/h` in current main. Base renderer still has `cmdSwashReadback`/`consumeSwashReadback` doing a full 10.5 MB RGBA32F copy, and the call is **commented out** (`renderer.cpp ~2191`), so `SwashAudioStats.valid` stays false and `interactive.cpp` uses forcing proxies (`swash.inflow.amp`, `ocean.swell`, wind speed).
- W4's planned `audio_reduce.slang` (32x20 tile compute reduction, triple-buffered ~20 KB readback at ~20 Hz) is **not implemented**; docs/AUDIO.md §9 confirms. If added, allocate its own descriptor set/layout/pipeline (read-only sampler/storage views of `swashTex`, `bedTex`, `foamTex`, `foamAuxTex`, `shoreTex`, `matTex`), do not alter swash state or hashes, and enlarge pool/extend `writeSceneSwashDescriptors`/`recordSwashCompute` refresh for `swashCur` parity. Actual W3 channel layout differs from the old plan note: `foamTex = (Ft,Fr,Gb,Nb)`, `foamAuxTex = (dx,dz,Ns,age)` (not radii); audio must derive `a_b/a_s`.
- Current W4 interactive audio still builds old ellipsoid `AcousticObstacle`s from `world.boulders` (W2 says `worldData`, material queries, rock SDF/mesh available; not wired), and `AcousticScene::surfaceKindAt` is never hooked.

### 1.8 Per-file conflict summary

| File | Branches touching | Main conflicts |
|---|---|---|
| `src/render/renderer.h` | W1, W2, W3, W5 | `UboData` 58 vs 32 vs 60; new fields: W1 `waveUbo/waveData/waveKey/refreshWaveField/writeWaveUbo/evalWaveHeightCpu`; W2 `matTex/shoreTex[2]/worldDataBuf/uboShore/shoreLayout/dsetShore/pipeShore/writeShoreDescriptors`; W3 `foamTex[2]/foamAuxTex[2]/uboFoam/writeFoamSceneDescriptors/uploadSwashTextures(4 vec)`; W5 `cloudShapeTex/sampNoise/tsPool/lastPassMs/lastGpuMs/uploadCloudVolumes/tsWrite/tsReadback/resolvedQuality/createImage3D/sampNoise`; all additive fields/methods but signature of `uploadSwashTextures` changes (W3). Merge all fields/methods; no branch conflicts semantically. |
| `src/render/renderer.cpp` | W1, W2, W3, W5 | Huge overlap in `init` layouts/buffers/pool, `createImages`, `createPipelines`, `createDescriptorSets`, `writeDescriptors`, `writeSwashDescriptors`, `writeSceneSwashDescriptors`, `recordSwashCompute`, `initSwash`, `buildClipMatrices`, `setCommon`, `updateUboBuffers`, `cmdScene`/reflection, `renderFrame`/`presentFrame`, `dumpSim`, `shutdown/destroy`. Details in §2. |
| `shaders/common.slang` | W1, W2, W3, W5 | W1 owns FrameUB(60), WaveUB, `oceanWaveField`/`waveDispersionShoal`, sky/radiometry constants, water optics constants, `shadeWaterSurface`; W5 adds `noiseAA`, `hazeFadeFactor/hazeColor` and edits oceanWaveHeight/shadeWaterSurface; W2 adds `#include "surface.slang"` + `shoreSample/footprintSample` + canonical capillary; W3 adds `#include "foam.slang"` + `shadeWaterSurfaceCore` with `FoamSample/bubbles/populationOn/pixFoot` + legacy wrapper. Heavy textual conflict; resolve by merging blocks in order (see §2). |
| `shaders/ocean.slang` | W1, W2, W3, W5 | W1 WaveUB normals/whitecaps/optics/underwater; W5 mesh band-limit, bilinear `swashBedAt`, haze/AA/caustics; W2 bindings 11/15 + canonical bed delta/footprint in `swashBedAt`; W3 bindings 25/26/27 + `sampleFoamPopulation`/population whitecaps/core call/debug 25-27. All four touch the foam/whitecap/optics region (base lines ~150-230). |
| `shaders/swash_sim.slang` | W1, W2, W3 | W1 rewrites ghost boundary (WaveUB binding 8, dispersion helper, no inflow rotation); W2 adds include surface, bindings 7/14/15, `canonicalBedElev`, material Manning/infiltration, skips legacy sediment; W3 adds bindings 9-13/FoamUB, 8-field foam advection/diffusion/closure, legacy switch. Mostly different regions (ghost vs loadCell vs sediment vs foam), but all in one file; merge bindings and keep W1 ghost using canonical `loadCell`. |
| `shaders/terrain.slang` | W2, W3, W5 | W5 AA/meso/biome/haze/water edits; W2 bindings 14/15 canonical VS height/wetness/debug 20/21/24; W3 bindings 25/26/27 + `shadeWaterSurfaceCore` + stranded foam + debug 25-27. Also W1's common optics API affects calls. |
| `shaders/rock.slang` | W2 only | Full W2 rewrite; W5 did not touch it. Needs compatibility with merged common (`WATER_SIGMA`, `waterSurfaceElevation` signature kept by W1), plus W2 joint/perf fixes. |
| `shaders/sky.slang` / `sky_gen.slang` | W1, W5 | W1 edits sun disc/glare in sky.slang + full 10-band sky_gen; W5 rewrites sky.slang volumetric clouds/raymarch + precomputed cloud params. Merge W5 cloud raymarch with W1 radiometry/sun energy; keep W1 sky_gen; renumber W5 cloud bindings 17/18. |
| `shaders/post.slang`, `bloom.slang` | W5 only | No direct conflict; consume W5 P13..P17 (must match merged slot map). |
| `shaders/foam.slang`, `surface.slang`, `shore_state.slang` | W2/W3 new | No existing file conflicts; `foam.slang` depends on W1 constants (`WATER_SIGMA`, `WAVE_Z0`, `gravAccel`, `ggxSpec`) and must be included after them; `surface.slang` included at top of common. |
| `src/main.cpp` | W1, W2, W3, W5 | W1: `wind.fetch`, `sun.intensity` default changed 4->6, legacy `swash.inflow.*` descriptions; W2: `shore.*` + `debug.view` max 24; W3: `swash.foam.*` (33 params) + `debug.view` max 27; W5: `post.*`, `sky.cloud.*`, `render.quality`, `perf.log`. Combine all; resolve `debug.view` max 27; decide `sun.intensity` default after sky/tonemap merge. |
| `build.py` | W2 only | Adds `("shore_step","shore_state.slang","shore_step_main","compute")` -> 21 entries. W3 `foam.slang`/`surface.slang` are includes; `deps` globs all `*.slang*` so they rebuild. W5 no entry; W4's proposed `audio_reduce` would need an entry if implemented. |
| `src/gpu/vk.h/.cpp` | W5 only | Additive `Img::d`, `createImage3D`, `createSampler(...addrW)`; required by W5 cloud volume. Merge before W5 renderer code. |
| `src/world/world.cpp/h`, `src/world/rock_gen.cpp`, `src/world/shore_state.h`, `src/sim/swash.h/.cpp` | W2, W3, W5 | W5 changes `heightAtRaw` (terrain geometry baseline); W2 adds `materials/rocks/matTex`, material queries, rock specs built in `World::generate`, and `SwashParams` shore fields; W3 adds `SwashParams` foam fields + `FoamUB`/`fillFoamUB`. Merge W5 terrain + W2 additions; `readSwashParams` fields additive; `SwashUB` stays 192 B (`static_assert`). |
| `src/app/interactive.cpp`, `src/audio/*`, `tools/audio/*`, `docs/AUDIO.md` | W4 only | No merge conflict with W1/W2/W3/W5 files; integration work is behavioral (see §2/§4). |
| `tests/run_swash_tests.py`, baselines, docs | W5 (committed) | W5's T0 hardcodes cloud bindings 14/15, FrameUB 32, kernel bindings `0..6`, debug max 24 (from base check), shader count dynamic; must be updated for merged 60-slot FrameUB, scene 14/15/16/17/18/25/26/27, swash 0..15, 21 entries, debug 27, and new tests; baselines must be refreshed only after visual review. |

---

## 2. Recommended merge order and concrete resolution strategy

### 2.1 Preconditions (before touching `main`)

1. Stop concurrent agents; do not merge/build inside `c++_build`/`wt_*` while agents still edit.
2. Preserve current uncommitted work:
   - Split `c++_build` into two commits because W1 and W4 file sets are disjoint: `W4 audio` (`docs/AUDIO.md`, `src/audio/*`, `src/app/interactive.cpp`, `tools/audio/audio_test.cpp`) and `W1 optics/wind-wave` (`shaders/*`, `src/main.cpp`, `src/render/renderer.*`, W1 status doc). Exclude/decide `docs/TODO.md`/`docs/rsi_plan_pass3.md` and scratch shots.
   - Have W2 owner clean/verify `wt_rocks`, then commit W2 on `wave-rocks` (or export a patch); note current tree already has temp debug reverted (see §4).
   - W5 `75c6202` and W3 `bee6e84` are already committed.
3. Work in a fresh integration worktree/branch from `46cce93` (or main HEAD + W1/W4 commits) so the live worktrees remain untouched.

### 2.2 Merge order

Recommended order (lowest conflict first, consumers last):
```
0. Preserve/commit W4 + W1 on main (or separate commits)
1. Merge W5 (75c6202)                    [gpu/vk, tests/baselines, clouds, world, post]
2. Merge W1 (optics/wind-wave commit)    [FrameUB 60, sky_gen, water optics, WaveUB, reflections]
3. Merge W2 (wave-rocks commit)          [surface/shore/rock_gen, matTex/shoreTex/worldData, shore_step, canonical state]
4. Merge W3 (bee6e84)                    [foam population state + foam.slang optics]
5. W4 integration on merged main         [wire audio to new state; optional audio_reduce readback]
```
If starting from clean base rather than current main, this is equivalent to W5 → W1 → W2 → W3 → W4. Rationale: W5 establishes `createImage3D`/sampler changes, cloud pass and updated tests/baselines; W1 rewrites the shared radiometry/FrameUB/optics contract (every later branch consumes it); W2 adds canonical state and bindings whose slots must be fixed before W3 adds foam; W3's placeholders (swash 7/8) are already designed to slot into W1/W2; W4 consumes W1 WaveUB, W2 materials/rocks, W3 foam state last.

### 2.3 Concrete conflict resolutions

#### A. W5 (`75c6202`) first
- Bring in `src/gpu/vk.*` additions; adapt W5 `sky.slang` cloud bindings immediately from 14/15 to **17/18**, `renderer.cpp` scene layout/writeDescriptors, `createImages` cloud volume; update W5 T0 test lines accordingly (and test baselines eventually).
- Keep W5 world terrain (`heightAtRaw`), non-uniform meshes, perf timestamp pool, bloom/post, clouds, tests T10-T12.
- Do **not** keep W5's legacy `oceanWaveHeight`/`shadeWaterSurface` internals where W1 replaces them; keep W5's `hazeFadeFactor/hazeColor/noiseAA`, mesh band-limiting (`oceanVertexHeight`), bilinear `swashBedAt`, caustics network, and ocean alpha seam.

#### B. W1 merge / W1↔W5 resolution
- **FrameUB:** implement 60-slot map from §1.2. In `common.slang`: `p13..p17` W5, `reflVP_R0..R3`, `WaveUB wave` (23 float4), `p18` clarity/spare; in `renderer.h` `struct UboData { float f[60][4]; };`; in `renderer.cpp` enum `U_P13..U_P17`, `U_REFLVP0=32..35`, `U_WAVE=36`, `U_P18=59`; `setCommon`: W5 p13..p17 values + W2 `p12.z=shore.canonical` + W3 `p7.w=swash.foam.population`, W1 wave copy to slot 36, `setRows(d,U_REFLVP0,clipRefl)`, W5 near/far 0.15/30000; `writeWaveUbo` 368 B binding 8 unchanged.
- **`setCommon`:** combine W1 `sunTransmittanceCpu` 10-band, W1 `evalWaveHeightCpu`/camera underwater, W5 `resolvedQuality`/cloud/post/perf, W2 canonical, W3 population; every pass (`main/reflect/shadow/post/sky/bloom`) gets all fields (especially W5 p13-16 needed by sky/post/bloom and W1 wave needed by ocean/terrain/swash).
- **`buildClipMatrices`:** use W5 near/far `0.15/30000`; after `matRows(clipR, clipRefl)` apply W1's `clipRefl[2][1]-=0.25; clipRefl[2][3]+=0.25*seaLevel` shift. Verify shallow seabed clipping with W5 terrain mesh.
- **`cmdScene`/reflection:** keep W1 reflection pass draws sky + terrain + rocks (particles omitted), W5 sky cloud raymarch (works in reflection via `u.camFwd.w>0.5`), W5 timestamps around passes; `debug.view==7` skip environment geometry. Ensure `dsetReflect` binds all merged scene bindings.
- **Sky/radiometry:** keep W1 `sky_gen.slang` 10-band CIE tables and `sunTransmittanceCpu`; `sky.slang` = W5 volumetric cloud raymarch + W1 sun disc energy/glare reduction (decide 6x vs W5's 7x limb-darkened disc after viewing; avoid double-scaling `sunRad`; W5 post saturation 1.04/bloom threshold changes exposure relative to W1 status calibration). Re-check `sun.intensity` default (W1 currently 6.0 vs base/W5 4.0) and 45° diffuse/direct ratio; update W1 `SKY_SCALE`/sun if needed.
- **`common.slang` base merge strategy:** start from W1 common (FrameUB, sky helpers, `WATER_*` constants, `waveDispersionShoal`, `oceanWaveField`, optics, `shadeWaterSurface`), then insert W5 `noiseAA`/`hazeFadeFactor`/`hazeColor`; keep W5 `swashDomainWeight` semantics; do not import W5's old 6-component wave implementation or old `L_inf`/glint block. W1 already kept legacy `oceanWaveHeight(p,t,swell,depth,...)`/`waterSurfaceElevation(...,swell,...)` signatures (swell arg ignored), so W2/W3/W5 call sites compile; W5 `oceanVertexHeight` must be updated to use WaveUB/`oceanWaveField` with VS cell/footprint band-limiting instead of the removed old spectral swell.
- **`ocean.slang`/`terrain.slang`:** decorate W5 mesh/haze/AA onto W1 WaveUB/optics; W5 ocean FS whitecap/foam block is superseded by W3 population in step 4 (legacy path can keep W5 AA version behind `u.p7.w`).
- **`renderer.cpp` reflection + W5 perf:** merge W5 `tsWrite/tsReadback` hooks (`renderFrame`/`presentFrame`/`computeBloomAndPost`/`cmdScene`) with W1 reflection body; watch ts slot indices (0 swash start, 1 after swash, 2 after sky/particles, 3 after reflection, 4 after main, 5 after bloom, 6 post end). W1 reflection changes make refl pass cost differ from W5 baseline — update perf expectations.
- **`main.cpp`:** take W1 `wind.fetch`, `sun.intensity` decision, legacy inflow descriptions; W5 `post.*`, `sky.cloud.*`, `render.quality`, `perf.log`.
- **Tests:** update W5 T0 static checks (60-slot FrameUB, cloud bindings 17/18, etc.); W5 T10/T11/T12 baselines will shift due to W1 radiometry — only `--update-baselines` after visual review; T8 timing updated for reflection/cloud changes.

#### C. W2 merge resolution
- **Bindings:** scene 11 VERTEX|FRAG, 14 matTex, 15 shoreTex, 16 worldData; swash 7 matTex, 14 shoreTex[p], 15 footprint; shoreLayout 0..7; pool enlarged per §1.6. Ensure W5 cloud bindings already at 17/18.
- **`renderer.cpp`:** merge W2 buffers/images (`matTex`, `shoreTex[2]`, `worldDataBuf`, `uboShore`, `shoreLayout`, `dsetShore`, `pipeShore`, `pipeShore` creation, `writeShoreDescriptors`, `writeSceneSwashDescriptors` updates scene 15). In `recordSwashCompute`: write SwashUB (W2 canonical flag already in `fillSwashUB` u7.w), write ShoreUB per substep, transitions for `shoreTex[cur/nxt]`, dispatch `pipeSwash` (with merged bindings incl. W1 wave + W3 foam later), barrier, if canonical bind `pipeShore`/`dsetShore[cur]` and dispatch, then transitions back incl. foam/shore, flip `cur`, `simFrame++`, `swashCur=cur`. Keep W1 `writeWaveUbo()` before; keep W3 foam write/transitions when merged. `initSwash`: initialize shoreTex[0] + transitions, rock SDF obstacle elevation via `elev` from `buildSwashInitialState`, W1 refresh/write wave, W3 foam init/upload (combined `uploadSwashTextures(state,bed,foam,foamAux)`).
- **`swash_sim.slang`:** `#include "surface.slang"`; bindings 7/8/9-13/14/15; keep W1 ghost block (uses `wv` binding 8, `swWaveDispersionShoal`, cap 0.78 depth, skips flag4) and W2 `canonicalBedElev` in `loadCell` (W1 ghost uses `c.z` from `loadCell`, verify canonical bed included); W2 material Manning/infiltration + canonical skips legacy sediment; W3 foam population block/closure uses `kNew/breakInt` after W2 changes; SwashUB u7.w canonical separate from FoamUB f6.z population; W3 legacy foam path still bit-preserved for `swash.foam.population=0`.
- **`common.slang`:** add `#include "surface.slang"` at top (before FrameUB/helpers), add `shoreSample`/`footprintSample`/`canonicalCapillaryWetness` (from W2) alongside W1/W5/W3; ensure names don't collide (`footprintSample` also in shore_state.slang static scope; fine).
- **`terrain.slang`:** W5 AA/meso/biome/haze + W2 bindings 14/15 + canonical VS elevation (`shoreTex.g + footprint`, only when canonical) + canonical wetness single-source (replace W5 capillary heuristic when flag=1) + debug 20/21/24; add W3 foam core/stranded later. Beware terrain VS vs rock top poke-through.
- **`ocean.slang`:** W2 bindings 11/15; `swashBedAt` = W5 bilinear base + W2 `shoreTex.g + footprint` (canonical flag) so VS/FS drape sees dz; W5 haze/caustics + W1 WaveUB + W3 foam later.
- **`rock.slang`:** keep W2 rewrite; bindings 11/14/15/16; vertex 48 B (pos/nrm/localQ/info) and renderer `b3` stride 48/attrs match; update calls to W1 common only if signatures changed (waterSurfaceElevation kept); uses W1 `WATER_SIGMA` new values; W2 tuning.
- **`world.cpp/h` + `rock_gen.cpp`:** merge W5 `heightAtRaw` + W2 `World::generate` tail (`buildMaterialTable`, `buildRockSpecs`, `buildMaterialTexture`) so matTex/rock obstacles are generated from the **merged W5 terrain**; keep W2 queries; remove old unused `IcoCache/getIco` duplicate in renderer.cpp (W2 moved rock mesh to `rock_gen.cpp`; W5 didn't change rock mesh); watch boulder vs new W5 terrain intersections.
- **`build.py`:** keep W2 `shore_step` entry (21 entries); `surface.slang` is include; verify deps glob rebuilds.
- **`main.cpp`:** add W2 `shore.*`, update `debug.view` range 24 -> 27 combining W2/W3 descriptions.
- **`src/sim/swash.*`:** merge W2 `canonical/exner*/rhoBulk/mobileDepth/armourRate/compactRate/maxDz` fields + `fillSwashUB` u7.w; W3 fields + `FoamUB`; both in `readSwashParams`; static_assert SwashUB 192 / FoamUB 192.

#### D. W3 (`bee6e84`) merge resolution
- **Bindings/layout:** scene 25/26/27 (FRAG), swash 9-13 with 7/8 replaced by real matTex/waveUbo; pool; W3 `writeFoamSceneDescriptors` called inside merged `writeSceneSwashDescriptors` every parity flip; `createImages` alloc `foamTex[2]`/`foamAuxTex[2]` RGBA32F 1024x640; init zero/upload; `recordSwashCompute` writes `FoamUB` per substep (`fillFoamUB`) and transitions foam/aux `[cur]` READ_ONLY / `[nxt]` GENERAL before dispatch, back to READ_ONLY after; barriers; parity.
- **`common.slang`:** insert `#include "foam.slang"` **after** all dependencies it uses: `PI/TAU`, hash/vnoise/fbm, `swashInside/SWASH_*`, `WAVE_Z0`, `gravAccel`, `WATER_SIGMA`, `ggxSpec`, `sampleSky`? (foam only uses `ggxSpec`, `PI`, `WAVE_Z0`, `gravAccel`, `WATER_SIGMA`, hash21/31, noise helpers, `u`); place immediately before `shadeWaterSurfaceCore`. Keep W1 optics inside core; replace old foam block with W3 population block (legacy scalar path behind `populationOn`); keep legacy `shadeWaterSurface(...)` wrapper signature for compatibility (W2 rock doesn't call it; ocean/terrain should call `shadeWaterSurfaceCore` with `FoamSample`, bubbles, `u.p7.w`, pixFoot). **Re-validate foam optics after W1 `WATER_SIGMA` change** (`(0.3818,0.1098,0.0759)` vs W3 `foam_cpu_check.py` old `(0.42,0.070,0.048)`); update CPU check script; reconsider W3 foam lighting (`skyAmb*2.0`, `lerp(0.55,1,sh)`) against W1 calibrated `skyAmbientUp()`/`sunRad` (W1 plan expects `sunRad*ndl*sh/pi + E_sky/pi = skyAmb`), and avoid W1/W5 double sun scaling.
- **`ocean.slang`:** merge W3 foam population bindings/sampling/blend/debug 25-27 with W1 WaveUB normals/whitecaps and W5 bilinear/haze; **replace W3 `oceanWhitecapSample` hardcoded 6-swell (L=27m) with W1 WaveUB JONSWAP comps / `wave.hdr` U10 / whitecap W / `foamBreak`/`crest`** (marked TODO in foam.slang); keep legacy block when `u.p7.w<0.5`; ensure `pixFoot` defined (now W3 ocean has it from base? verify merged); preserve W2 `shoreTex`/footprint in `swashBedAt`.
- **`terrain.slang`:** add W3 bindings 25/26/27 + `FoamSample` sampling + `shadeWaterSurfaceCore` in water sheet + `applyStrandedFoam` (pass terrain normal `Ns`, `pix`, `sedTint`, `sheetCover`; guard passMode main only) + debug 25-27; combine with W2 canonical wetness/VS and W5 AA/biome/haze. Note variable name `Ns` is terrain normal, not foam number (works but confusing).
- **`swash_sim.slang`:** merge W3 population helper/closure/advection/diffusion + FoamUB bindings with W1/W2 as above; W3 `legacyF` still derived into state.w; dry-cell/edge stranding conservative; `C_rock` reserved 0 until W2 matTex rock mask wired.
- **`renderer.cpp` dumpSim:** combine W2 shore stats/`_shore.png` and W3 foam_pop stats/`_foam_pop.png`; keep `[sim] volume_m3 ...` line format exactly for existing regex; W3 hash currently only mixes state/bed (consider mixing foam/shore or keep test contract explicit); remove old full-readback stall remains disabled; ensure `dumpSim` reads correct parity.
- **`main.cpp`:** add W3 `swash.foam.*`, `debug.view` max 27 description; `setCommon` p7.w population.
- **Clean/verify W3 status items:** perf A/B on quiet GPU, final presets 1/3/4, legacy A/B, remove scratch `shots/foam` artifacts if desired.

#### E. W4 integration after merges
- Keep W4 audio files; run `audio_test` linking `src/audio/*.cpp` (docs command already includes `acoustics.cpp`).
- Update `interactive.cpp` audio feeds: use `renderer.waveField()` (W1 `WaveVB` hdr has Hs/U10/sigmaUnres) or CPU accessor, not `swash.inflow.amp`/`ocean.swell` proxies for wave energy; set `acousticScene.waveRmsHeight/windSpeed/foam` from W1/W3 state; wire `surfaceKindAt`/`surfaceUser` to W2 `World::materialIndexAt`/`materialRec` (d50/wetness/porosity/rock) and replace ellipsoid `AcousticObstacle`s with W2 rock solid/mesh triangles when BVH ready; use W2 `shoreTex.r` wetness/compaction for footsteps and rockiness.
- Decide/implement `audio_reduce.slang` + triple-buffered tile readback (32x20) in a separate descriptor/pipeline; read-only bindings to state/bed/foam/shore textures; refresh descriptors on parity; never issue blocking full copy in frame. If deferred, keep `SwashAudioStats.valid=false` proxy clearly documented and ensure no layout/descriptor collision.
- Update `docs/AUDIO.md` limitations/limitations after wiring; verify `audio.statusMessage`/acoustic stats in interactive.

---

## 3. Post-merge verification checklist & likely runtime pitfalls

### 3.1 Build / static checks
- [ ] `python build.py` clean from scratch: all **21** shader entries compile (incl. `shore_step`; `foam.slang`/`surface.slang` includes); embedded exe links; `src/audio/acoustics.cpp` compiled by walk.
- [ ] `--validate` run (Vulkan validation): descriptor bindings/types/stages, layouts, RW hazards (especially `shore_step` bedRW.g, `swashTex`/`bedTex`/`foamTex`/`shoreTex` transitions, `matTex` decode).
- [ ] T0 static updated: `UboData f[60][4]`, FrameUB slots `0..59`, `SwashUB 192`, `FoamUB 192`, swash bindings `0..15`, scene bindings `14/15/16/17/18/25/26/27`, kernel entries 21, debug max 27, `surface.slang`/`foam.slang` includes, no fake swash symbols, `wind.speed`/`ocean.tide` params, legacy amp defaults contract.
- [ ] Build/run standalone `tools/audio/tideline_audio_test.exe` (offline numeric + acoustics physics tests; `--live` smoke if WASAPI available); verify build command includes `src/audio/*.cpp`.

### 3.2 Functional / visual / simulation tests
- [ ] Headless presets 1/3/4 + high/user/underwater/close-up at 1280x720 and 1600x900; record PNG stats (no NaN, pure white ~0, luminance p99 sane, no blown sun/glint/foam); frame times on **idle** GPU with `[perf] gpu_total=...` breakdown (no competing worktrees/GPU processes).
- [ ] `--dump-refl`: reflection contains sky gradient, W5 volumetric clouds, W1 terrain + W2 rocks; asymmetric landmark alignment check; shallow water/seabed clip check (`clipRefl` D=0.25 vs W5 near/far); debug.view 7 sky-only.
- [ ] Debug views 10-14, 20-27 in main/underwater; verify W2 20/21/22/23/24 and W3 25/26/27 (ocean 20-21 either add or document missing).
- [ ] Swash seam continuity: CPU `evalWaveHeightCpu` vs shader `oceanWaveField` vs `swash_sim` ghost `|dEta|<1e-4 m` at z=-72, wind 5 vs 25, wind angle sweep; verify shared dispersion formulas (`waveDispersionShoal` vs `swWaveDispersionShoal` vs `waveDispersionShoalCpu`) bit/identical.
- [ ] Swash full suite `python tests/run_swash_tests.py`: T0-T12; add T13 (shore/rock/foam canonical, foam conservation/A-B, matTex decode, wetness drying) if practical; T7 determinism (same hash and PNG bytes repeated); T8 timing (swash on/off, clean GPU); T9 runtime edits for new params; T10/T11/T12 visual/baseline review then `--update-baselines` only if intentional (W1/W2/W3/W5 all change hashes/colours).
- [ ] Conservation/determinism rerun after final edits: closed basin `/sim-init bowl` drift tiny, `max_speed` bounded, no foam/sediment leak; dry/channel/bowl/beach; `--dump-sim` volume drift and hash; W2 `shore` line `dz_min/max` nonzero bounded by `shore.maxDz/mobileDepth`, `morph_budget_kg`, sediment nonzero; W3 `foam_pop` gas volume finite/bounded, thick/raft/bubble/strand stats, coverage; legacy A/B `swash.foam.population=0` and `shore.canonical=0` run clean (hash may differ from base due SDF obstacle + wave changes — document).
- [ ] `--selftest` (interactive real-window) on merged build; interactive console parameter edits wind.speed/fetch/angle, ocean.swell/choppiness/roughness, shore.*, swash.foam.*, debug.view, quality; check no stalls/crashes.

### 3.3 Extreme-state scenarios (from TODO.md)
- [ ] **`wind.speed=1000` + `ocean.tide=5 m`** (use `--exec "set wind.speed 1000"; set ocean.tide 5; ..."`; `Params::set(path,v,clamp=false)` is used by `--exec`, so soft range 0..80 doesn't block it): render presets 1/3/4 + high/underwater cameras, dump-sim; check:
  - no NaN/Inf/non-finite logs; no shader compile/runtime errors;
  - no giant flat green terrain/water polygon (camera-underwater detection at sea level 5, W1 `evalWaveHeightCpu`, W5 terrain/ocean seam, W2 swash init at high tide);
  - no checkerboard/spike wave fields (WaveUB breaker cap `0.78*max(depth,0.05)`, Ks clamp, W1 normal/footprint AA, W5 VS band-limit; check JONSWAP x/fp clamps at U=1000);
  - no white "snow blanket" foam over water/terrain (W1 whitecap clamp + W3 FtMax/FrMax/GbMax/NsMax caps, W3 wind entrainment huge `W(U10)` handling, coverage/alpha; A/B legacy vs population);
  - no 1 cm fake water banding/Fresnel discontinuities (shore↔ocean seam, W5 bilinear swash drape/soft alpha, W1 wave shoal seam, W2 canonical bed dz/footprint);
  - volume drift/max speed bounded over 100-300 warmup steps; dump-sim stats finite; frame time no catastrophic blowup.
- [ ] Extreme variants: `wind.speed=0` calm (lake-at-rest, no foam, no NaN), `wind.speed=80` max soft UI, `ocean.tide=-5`, `ocean.tide=5` with default wind, `wind.fetch=50` and `200000`, `wind.angle` ±π, `core.gravity` extremes; `ocean.foam=0/10`, `ocean.choppiness` extremes.
- [ ] **Rocks wetness drying:** with canonical shore state enabled, submerge/raise tide to wet rocks/sand, then lower tide / dry over time; verify shoreTex.r/wetness persists after water recedes, dries gradually via evaporation/drainage/capillary/compaction (no instant flip), rocks dark/wet then dry, terrain/rock/ocean/audio agree; capillary fringe `shore.capillary`; footprint wet imprint/compaction; dump `-shore.png`/stats; check `shore.canonical=0` legacy behavior.
- [ ] **Audio readback:** if `audio_reduce` implemented: `SwashAudioStats.valid` true, ~20 Hz finite updates, no queue stall/frame spike, triple-buffer safe with swapchain/frames-in-flight, read-only image layouts, foam/shore/state channels correct, Minnaert bubble state from `Ft/Fr/Gb/Nb/dx/dz/Ns/age`, fallback proxy still works; if deferred: verify proxy path, no deadlocks, `audio_status` log; standalone audio tests (calm/storm/footsteps/underwater, determinism, no NaN/DC/peak, acoustics unit tests, live smoke).
- [ ] Performance: idle GPU measurements at 1280x720 and 1920x1080 quality 0/1/2; check combined cost of W1 ocean optics + W5 clouds + W2 27-tap rock + W3 foam K-M/bubble column + swash foam advection; compare `[perf]` breakdown; target 60 fps (W5 quality tiers/hook) and note RTX 2050 variance.

### 3.4 Likely runtime integration pitfalls
1. **Binding number/type/stage mismatches:** scene 14/15/16 vs 17/18; sampler vs sampled image at old 15; missing VERTEX stage on 11/14/15/16 for terrain/ocean/rock VS; swash 7/8 placeholders must be real matTex/waveUbo; unbound descriptors (Vulkan requires every declared binding written/valid); `dsetReflect` must also get cloud/foam/shore/worldData bindings because sky raymarch + terrain/rock draw there.
2. **Ping-pong staleness:** `swashCur` flips after every substep/frame; scene bindings 8/9/15/25/26/27 and swash `p/1-p` descriptors must be refreshed (`writeSceneSwashDescriptors` + W2 shore + W3 foam) whenever parity changes; W1 waveUbo static binding 8 okay, but write before dispatch each substep; `shoreTex[0/1]` init/transition.
3. **Image layouts/hazards:** `shore_step` writes `bedRW.g` in place while same image was `pipeSwash` output storage; ensure compute barrier/layout covers it; transitions for foam/aux/shore `GENERAL`→`SHADER_READ_ONLY` after writes and before scene sampling; don't bind same image sampled+storage in one dispatch; readback stalling if full copy re-enabled.
4. **FrameUB collisions/stale passes:** W5 p13..p17 vs W1 p13 clarity; reflVP at 32..35; WaveUB 36..58; W2 `p12.z` canonical must be set in every `setCommon`; W3 `p7.w` population must be set (otherwise foam textures allocated but legacy path renders); `p12.w` gravity must remain; W5 sky/post/bloom/reflection UBOs need p13..p16; W1 wave copied to all UBOs that need it (ocean/terrain/rock/swash).
5. **Wave/optics constants drift:** W1 `waveDispersionShoal` optimized single-tanh formula must be mirrored exactly in `swash_sim.slang` and `waveDispersionShoalCpu`; W3 foam uses W1 `WATER_SIGMA` (changed) and `WATER_KD`; W3 lighting `skyAmb*2.0`/shadow softening vs W1 calibrated `skyAmbientUp`; W3 hardcoded 6-swell whitecap vs W1 WaveUB must be replaced; W5 `hazeColor`/sky LUT vs W1 clouds.
6. **Canonical-state ordering/data:** W2 `matTex` is RGBA8 UNORM `.Load` normalized, decode `int(m.g*255+0.5)`; verify matTex decode bug resolved; W5 world heights regenerate matTex/rock obstacle → rebuild `World::generate` order; W2 `shore_step` must run after `pipeSwash` substep and before next substep's swash reads `shoreTexIn`/`bed.g`; W2 canonical path skips legacy sediment so `shore_step` must actually produce nonzero `dz`/sed; W3 foam reads bed.a/bed.z, don't collide channels with W2 (W2 writes bed.g only).
7. **Rock mesh/vertex layout:** W2 48 B vertex (pos/nrm/localQ/info) must match all pipelines (main/shadow/reflection/depth) and `rock_gen` output; W5 didn't add rock LOD; W2 cavities not carved in mesh vs `rockTopAt` may differ; W2 joint crevice width/perf on merged common.
8. **Extreme-state clamping:** W3 wind entrainment uses `W(U10)` (huge at U=1000) before caps; W1 JONSWAP x/fp clamps at U=1000; W2 Bagnold `uStar` huge; ensure no overflow/NaN, foam saturation caps, whitecap clamp, breaker cap, camera underwater at sea level 5; `wind.speed` soft max 80 but `--exec` bypasses clamp; extreme sea level 5 within `ocean.tide` range.
9. **Performance cliff:** combined W1 ocean FS (5-tap irradiance + 6-tap reflection + shadow), W5 volumetric clouds (also half-res reflection), W2 rock 27-tap Voronoi/noise, W3 foam 3D noise + K-M + bubble column, swash 8-field foam closure, W2 shore_step substep compute, W4 audio readback if added; measure idle GPU and consider texture/noise LOD/quality tiers.
10. **Tests/docs/baselines:** W5 T0 hardcodes 14/15/32-slot/bindings 0..6; W2/W3/W1/W5 changes alter all simulation hashes and visual baselines; `[sim]` extra lines (`shore`, `foam_pop`) must not break regex; `tests/__pycache__` hygiene; standalone `foam_cpu_check.py` diagnostic only; update SWASH_SIM/SWASH_TESTS/AUDIO docs and status reports.

---

## 4. Known bugs / unfinished items before and after merge

### 4.1 W1 (main) — from status + current tree
- **Resolved after status doc (verify):** status P0 performance items partially addressed in current code: optimized `waveDispersionShoal`/`swWaveDispersionShoal`/`waveDispersionShoalCpu` deep-water fast path + single-tanh Ks (13:02 common/renderer), particles removed from reflection pass (renderer cmdScene), `sun.intensity` default changed 4→6 (not in status), newer `shots/w1/verify` images. Status doc (03:56) is stale on these; re-record final numbers.
- **Still open:** clean idle-GPU perf measurement/profile after optimizations (status reported ~45-75 ms under contention; current build not re-measured in docs); ocean FS cost (5-tap `skyIrradiance`, 6 refl taps, shadow) and sky_gen 1.7×; reflection alignment/shallow seabed clip D=0.25; MS calibration E_diff/E_dir(G)~0.16 at 45° / 5-tap estimator error not re-validated on final constants; horizon yellow under post ACES/saturation; preset4 terrain yellow-olive (terrain lighting x3.10 outside W1; merge W5 terrain + retune); deep-water dark at sunset; underwater Snell-window lime rim; ocean normals corrugated look; whitecap band near swash boundary after AA patch not re-rendered; glint validation; no CPU-vs-shader seam test (`|dEta|<1e-4`); swash conservation/determinism rerun after final edits; `--selftest` not run; interactive param changes not exercised; final 1600×900 verification suite not formally completed/recorded; legacy `swash.inflow.amp/period/amp2/angle` ignored by boundary (docs/tests/UI/audio must update); no `src/render/wave_field.h/.cpp` extraction or `surfaceApproxCpu/waveFieldEta` API (only `Renderer::waveField()` accessor in renderer.h) — W4 audio/test compatibility; `p13` clarity slot unused; `sun.intensity=6` vs W5 sun energy needs reconciliation.

### 4.2 W2 (`wt_rocks`) — current tree vs status
- **Status doc stale / current tree:** status (03:57) says temporary debug edits still active, but current tree has them reverted (`shore_state.slang` writes `float4(wet,dzNew,compNew,armourNew)`; no world.cpp `[w2] mat` print; no renderer matTex GPU probe). Current tree rebuilt 11:29 with `w2test*` shots. **Not yet verified:** canonical Exner/matTex decode: status reported `dz=0`, `sediment=0`, matTex shader Load flags seeming `255` while raw bytes correct (`center=(0,10,54,94)`); root cause was not isolated. After cleanup, must run clean `--dump-sim` to prove nonzero `dz_min/max` within `maxDz/mobileDepth`, nonzero `sediment`/`morph_budget_kg`, correct flags decode (sand flags 10, etc.), mass conservation; try `--validate`, sampler/ByteAddressBuffer/format if decode still wrong; ensure `shoreOut` restored.
- **P0/P1 items:** shore_state conservative exchange not validated (in-place `bedRW.g` hazard/layouts, terrain/swash pressure coupling); erosion/deposition defaults untested/calibration; legacy `shore.canonical=0` cannot reproduce old hash because rock obstacle initialization changed from ellipsoid domes to SDF tops (needs legacy obstacle gate or document intentional baseline change). Rock shading: joint planes too thick/black (vein-like lines), strata/clasts/cement/pores need closeups; 27-tap 3D Voronoi + multiple fbm expensive — measure; geometry consistency mesh vs `rockTopAt`; cavities not carved in mesh; no breakage/fresh-fracture physics or cavity gas/bubble release hook; cavity gas hook into W3 foam missing. Canonical wetness/run-up seam across swash boundary not verified; terrain VS `dz+footprint` vs rock top poke-through; ocean `swashBedAt` bindings/stages/first-frame layout; footprint coupling test not run.
- **Deferred coupling:** rock wake/TKE/foam source mask, cavity gas release into W3 foam (`swash.foam.C_rock` still 0), full per-cell material table into solver beyond Manning/infiltration, explicit erodibility/d50/armour, saltation/particles coupling, separate sediment inventory beyond `mobileDepth+dz`; Exner calibration; audio consistency: `worldData`/material queries/rock specs exist but interactive acoustic still uses old ellipsoids (W4), no CPU rock triangle export for acoustic BVH/breakage events; debug views 20-24 partial (ocean lacks 20-21); tests stale T0 (bindings/shader count/SwashUB), add T13 shore/rock; dump extra `[sim] shore` line/`_shore.png` (regex compatibility verified); code hygiene: unused `flagSet`, `minDepthFlag/minDepth` unused, old `IcoCache/getIco` leftover in `renderer.cpp` (remove on merge), unused `matTex` declaration in rock.slang, volume integration 20^3 deterministic accuracy few %, scratch shots/build artifacts; docs stale (`PASS3_W2_STATUS`, no SWASH_SIM update); no final build/shots presets3/4/closeup/underwater/bowl/channel/validation/full test suite; W2 branch still uncommitted.

### 4.3 W3 (`wt_foam`, `bee6e84`) — from new status doc + code
- **Status/open:** repeated perf A/B timing unreliable (+10-24 ms possibly contention) — must measure clean; final presets 1/3/4 + legacy `swash.foam.population=0` A/B + dump-sim checks; far-field analytic whitecap coupling to W1 JONSWAP WaveUB still TODO (`oceanWhitecapSample` hardcodes 6-swell L=27 m dominant component); cleanup `shots/foam` probe artifacts.
- **Code integration items:** `foam.slang` hardcodes reliance on W3-era `WATER_SIGMA`/lighting assumptions (`skyAmb*2.0`, `sunVis=lerp(0.55,1,sh)`) — re-validate/re-tune with W1 calibrated optics/USER `skyAmbientUp` and W1 `WATER_SIGMA`, update `tests/foam_cpu_check.py` WATER_SIGMA; `oceanWhitecapSample` uses `u.p1.w` + hardcoded L/dir; replace with WaveUB/JONSWAP/`W(U10)` and W1 `foamBreak`; `C_rock` reserved 0 (needs W2 rock mask/cavity source); `foamTex`/`foamAuxTex` actual layout `(Ft,Fr,Gb,Nb)`/`(dx,dz,Ns,age)` differs from old plan note `(…,ab)/(…,a_s)` — W4 audio must use actual/moments; `dumpSim` hash mixes state+bed only (not foamTex/foamAux), so determinism tests don't cover foam; full suite/T0 updates pending; memory +42 MB textures and per-cell 8-field advection/diffusion + K-M/bubble optics perf impact; foam debug view 27/custom `oceanFoamTex` binding 27 is placeholder dummy16; `terrain.slang` `applyStrandedFoam` call uses terrain `Ns` normal (works but confusing); legacy scalar path uses `u.p7.w` flag and state.w derived `legacyF`; conservation reported ~1.6e-6 relative with sources off (good but verify after merge).

### 4.4 W4 (audio, main) — from docs + current tree
- Solver readback still pending: `SwashAudioStats.valid` remains false because full 10.5 MB readback is commented out; interactive uses forcing proxies (`swash.inflow.amp`, `ocean.swell`, wind speed); W4's planned `audio_reduce.slang` tile compute/triple-buffered readback not implemented; per-beam/foam population bubble state not consumed (underwater bubble triggers use sea-state/foam proxy); rock geometry still ellipsoids from `AcousticScene`, not W2 canonical rock SDF/mesh triangles; `surfaceKindAt` callback not wired to W2 materials; no breakage events/clast impacts; propagation snapshot synchronous at 4 Hz on game thread (cheap, no worker/quality tiers yet); fixed 48 kHz WASAPI, Linux silent stub; `audio_test` not part of engine suite; docs limitations documented. After merge, update interactive proxies to W1 WaveUB/W2 materials/W3 foam/wetness and (optionally) implement readback.

### 4.5 Cross-merge resolution order for known bugs
- **Before merge (must):** commit/preserve W1+W4 and W2; W2 fix/verify matTex decode + canonical Exner (`dz` nonzero) + remove temp probes (already removed, verify git diff clean); W2 joint crack tuning at least acceptable; W3/W1/W5 status docs updated/accept stale; W1 decide `sun.intensity` and sky calibration against W5; clean `shots` artifacts only if they'd be committed (keep ignored).
- **During merge:** resolve FrameUB/bindings/pool/descriptors, common/ocean/terrain/swash_sim, renderer transition/parity logic, W3 WaveUB whitecaps + W1 WATER_SIGMA/lighting, W2 W5 height/matTex regeneration, W4 interactive material/wave hooks, tests T0/baselines.
- **After merge (must):** full build+validation layer, T0-T12 (+T13), selftest, extreme wind1000/tide5 matrix, rocks wetness/drying test, clean-idle-GPU perf (all layers), audio readback/proxy verification, final 1600×900 shots/reflection/foam/rock closeups, update docs/hashes/baselines intentionally, remove scratch/temp code, commit clean.
