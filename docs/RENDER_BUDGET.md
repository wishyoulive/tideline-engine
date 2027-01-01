# GPU memory and frame time

The F1 Graphics tab and console expose the same controls. The renderer prints its
texture estimate, memory budget and chosen dimensions at startup and on changes.

| Control | Default | Effect |
| --- | --- | --- |
| `render.textureMiB` | 0 | Auto, or select 256 to 8192 MiB in F1. A manual budget can lower the automatic ceiling. |
| `render.scale` | 1 | Upper bound on scene resolution along each axis. The output and UI stay full size. |
| `render.upscale` | 3 | At scale 0.8 and below, select 0 for full-size post, 1 linear, 2 cubic or 3 automatic. |
| `render.targetFps` | 60 viewer, 0 headless | GPU time target. Set 0 for fixed resolution. |
| `render.cloudScale` | 0 | Auto selects 0.5 with adaptive scaling or 1 otherwise. A fixed value of 0.25–1 scales only cloud radiance and transmission. |
| `weather.regional` | 0 | Add a [32 km grid](REGIONAL_WEATHER.md) when creating new regions. The wider weather and light fields cost extra on both CPU and GPU. |
| `render.rayTracing` | 0 | [Local ray-query contact shadows and sky visibility](RAY_LIGHTING.md). |
| `render.indirect` | 3 | [Diffuse colour and contact shading](LOCAL_LIGHT.md). Choose 0 off, 1 short, 2 detailed or 3 by quality. |
| `render.rayMiB` | 64 | Working budget for local ray geometry, acceleration data and build buffers. |
| `sim.workers` | 0 | Automatic worker count for plants, soil and cloud lighting, 1 for serial updates or 2–8 for an explicit pool. |
| `refl.scale` | 0.5 | Fraction of scene width and height for planar reflections, down to 0.25. |
| `post.bloomScale` | 0.5 | Same range for both bloom buffers. |
| `shadow.size` | 2048 | Requested inner shadow density over 56 m, from 512 to 32768 texels. |
| `shadow.atlasMax` | 4096 | Maximum resident atlas width from 512 to 8192. The memory planner can reduce this. |
| `shadow.rate` | 12 | Inner tile refresh in Hz for motion. Set 0 to redraw only on edits and view changes. |
| `shadow.terrain` | 1 | Include the height field and deformed sand in the sun pass. |
| `shadow.sunRadius` | 0.2665 | Angular radius in degrees used to estimate the shadow penumbra. |

For a fixed quality comparison, run the same camera, seed and warmup twice.

```bash
build/tideline --resolution 2160p --seed 1337 --warmup 8 --bench 60
build/tideline --resolution 2160p --seed 1337 --warmup 8 --bench 60 --exec "set refl.scale 0.25; set post.bloomScale 0.25"
```

At a 3840 × 2160 scene, the second configuration saves 43,545,600 bytes of
uncompressed render targets. Each secondary pass covers a quarter as many pixels.
Check the logged scene dimensions before comparing results. Timing depends on
hardware and content.

## Weather and soil scheduling

Every 100 ms the atmosphere publishes the cloud volume and precipitation.
The renderer can integrate light through the new volume while a worker advances
the catchment using that precipitation. Both tasks finish before the coast
receives runoff. Soil fluxes drive the next atmospheric step. Vulkan work stays
on the render thread. `python3 tests/restart.py --live` checks the full images
and serialized state for one and two workers on each coast backend.

In a 720p live viewer simulation on an i7-7700 and RX 640, the 95th percentile
CPU time fell from 6.52 to 5.83 ms. CPU time including the GPU wait went from
22.24 to 21.47 ms at the 95th percentile and from 17.54 to 17.72 ms at the
median. The instrumented test interleaved both schedules across 480 frames at
a 60 Hz simulation rate after 72 warmup frames. It included contact, plant and
sound geometry updates and excluded window presentation, UI and audio mixing.
Separate 240-step tests of the momentum diffusion changes saved 0.28–0.31 ms
per atmospheric tick across five wind, moisture and temperature settings.

## Sky lighting cost

The renderer picks a shader for a procedural sky, an 8 km live grid or a
32 km nested grid. The generic shader also handles the other two cases if
their specialized pipelines fail to compile. The procedural sky can issue
three independent shadow probes together at medium quality. It keeps
the same integration order and sample positions.

On a Radeon RX 640, specializing the procedural pass brought the main sky
from 38.08 to 25.88 ms at native 3840 × 2160. A second test interleaved
the old and new probe schedules for ten frames each. Sky time fell from
26.48 to 25.23 ms on the beach and from 69.48 to 65.28 ms under dense
cloud. All 24 image comparisons matched byte for byte.

Here are separate costs for the three modes with the new water and forest
shaders. Times are medians of 24 GPU timestamps in milliseconds on Linux
RADV, seed 1337, preset 1, 8 warmup frames, full-size sky and half-size
reflection at 4K. All tests exclude window presentation.

| Mode | Sky | Reflected sky | Whole GPU frame |
| --- | ---: | ---: | ---: |
| Manual | 25.43 | 6.20 | 113.82 |
| Live 8 km | 45.25 | 11.36 | 141.32 |
| Live 32 km | 72.64 | 16.90 | 177.84 |

The regional option keeps detailed billows at long range. An earlier
version traced local shadow rays through the entire outer grid at a cost
of 96.81 ms for the sky alone. The current version reuses the regional
light solver's direct beam and keeps local detail where the grids overlap.
For interactive use, try adaptive resolution or a half-size sky first.

```sh
build/tideline --seed 1337 --preset 1 --width 3840 --height 2160 --warmup 8 --bench 24 --exec "set perf.breakdown 1"
build/tideline --live --seed 1337 --preset 1 --width 3840 --height 2160 --warmup 8 --bench 24 --exec "set perf.breakdown 1"
build/tideline --live --seed 1337 --preset 1 --width 3840 --height 2160 --warmup 8 --bench 24 --exec "set perf.breakdown 1; set weather.regional 1"
```

## Cameras below the clouds

The post pass can omit integration between the camera and the visible
surface when the eye is at or below the active cloud base. A separate
sky pass still draws the cloud layer. An elevated camera and a device
without the optional pipeline use the general path.

On the RX 640, interleaving eight samples per shader at 4K with a 1920 ×
1080 scene brought the scene post pass from 2.79 to 2.23 ms. At quarter
scale with full-resolution post (`render.upscale 0`), the corresponding
pass fell from 9.16 to 7.33 ms. All eleven reference captures matched
exactly, including the cloud-base crossing and submerged tests.

## Policy

- The planner reserves 25% of available local memory for other uses. With
  `VK_EXT_memory_budget`, it checks pressure every 120 interactive frames.
  Otherwise Vulkan Memory Allocator estimates the initial budget from heap sizes.
- The estimate covers images, including about 138 MiB of persistent simulation
  and world textures. That includes the 5.33 MiB forest-floor mip chain even
  in a treeless chart. It excludes swapchain images, staging, mesh buffers and
  driver padding. The limit is soft. If minimum targets exceed it, the renderer
  logs a warning. Reduce output dimensions on a memory-constrained device.
- The renderer reduces oversized shadows, then bloom and reflection dimensions,
  then remaining shadows and finally the scene down to its configured floor.
  Disabling reflections or setting bloom strength to zero leaves only placeholder
  targets. Changing scene scale reuses the full-resolution UI and LDR images.
- The interactive viewer fits the desktop up to 1600 × 900 unless given a size.
  At 60 Hz the starting scene fits a 1280 × 720 pixel budget. Every seven frames
  the controller checks median GPU time, separating fixed simulation and output
  costs from scene costs. It reduces scale when over budget and raises it after
  six consecutive windows with headroom. The adaptive floor aims to retain
  768 × 432 pixels, subject to the requested scale cap and a minimum of 1/8
  per axis. Fixed scale uses a 1/4 floor for memory pressure.
- Screenshots keep fixed scene scale. Headless benchmarks opt into feedback with
  `--exec "set render.targetFps 60"`. Full-size output can contain a lower
  resolution 3D scene. Check the actual viewports in the report. A GPU budget
  cannot guarantee wall-clock frame rate on a CPU-bound scene.

## Reproducible pass timings

```sh
python3 tests/frame_profile.py --width 1600 --height 900 --live --exec "set render.targetFps 60" --out build/viewer.json
python3 tests/frame_profile.py --width 3840 --height 2160 --live --exec "set render.targetFps 60" --out build/adaptive.json
python3 tests/frame_profile.py --width 3840 --height 2160 --live --exec "set render.targetFps 0" --out build/fixed.json
```

The report includes CPU preparation, vegetation, command recording and fence
waits, plus GPU timestamps for the coast, atlas updates, mirror, ground,
foliage, water, sky, particles, bloom and output. `--hz 60` fixes the simulated
time per frame. Frame rate is measured separately. Use `--settle` to exclude
initial scale changes and `--frames` to select the measured interval.

## Coupled swash and shoreline cost

The GPU can advance both fields in one dispatch. The fused kernel carries
water, sediment and foam in registers across the two updates. It uses the
existing two descriptor sets and requires room for seven storage images.
Devices with smaller limits, or a failed pipeline creation, keep the separate
kernels. Inland scenes that only need the ground update also use a separate
dispatch. The numerical grid remains 1024 × 640.

On a Radeon RX 640 with RADV, seed 1337, preset 1, 432 × 240 output,
eight warmup frames and four alternating runs of 60 steady samples per
build, the GPU timestamps gave these results against `d8ac760`.

| Simulation rate | Substeps | Previous median | Fused median | Previous p95 | Fused p95 |
|---|---:|---:|---:|---:|---:|
| 60 Hz | 2 | 5.16 ms | 4.19 ms | 5.18 ms | 4.22 ms |
| 30 Hz | 4 | 10.27 ms | 8.32 ms | 10.30 ms | 8.34 ms |

The comparison included wet fronts, channels, storms, dry cells and seeded
foam. Twenty normal-friction scenes produced byte-identical saves and all
five grid images on the RX 640. Eight paired runs forced the fallback and
one used software Vulkan with the same result.

Wave speed alone can underestimate the steps needed for strong drag. The
adaptive solver now limits momentum loss in a representative 1 cm critical
flow to 25% per step, subject to the full reference step budget. At Manning
roughness 0.2 the channel requires six substeps at 30 Hz. Its 99.9th
percentile wet speed moved from 1.686 to 0.961 m/s. The 18-step reference
gave 0.941 m/s. The rough-channel cost rose from 8.74 to 13.08 ms versus
19.56 ms at the conservative CFL limit. Ordinary beach timings stayed the
same. Run T3 and T6 in `tests/run_swash_tests.py` to check convergence
and friction.

## Tiled shadows

The atlas has four independently cached square depth tiles. The innermost
uses the requested pitch. Each following tile covers a wider area up to
224 m across. Moving the camera repositions each tile in fixed texel steps.
The projections share a light direction and depth range. An overlap blends
the filtered comparisons between levels without reading across atlas edges.
Edits, moving clasts and changes to the sun invalidate all tiles. Motion
updates run at half the frequency on each successive level.

A request for 32768 with a 4096 atlas yields 1.709 mm per inner texel,
a 3.5 m inner footprint and 64 MiB of resident D32 storage. With a 1024
atlas that same pitch covers 0.875 m. Outer shadows have lower resolution.
The filter uses local blocker distance and a bounded four-tap bilinear
kernel. Translucent leaves cast opaque silhouettes. Very long shadows from
outside the last tile are omitted.

Run `tests/shadow_clipmaps.cpp` via `python3 tests/run_features.py` to
check projected positions and cache invalidation. Run
`python3 tests/shadow_visual.py` to check the animated atlas in Vulkan.

## Geometry

Trunks and branches reuse two indexed meshes in the main and shadow passes.
Each segment has a 20-byte instance record for taper, length, node ID and plant
ID. The simulation still owns the moving transforms. Spatial cells cull groups of
segments and adjacent visible groups share draws. Leaf ribbons keep their curved
meshes and distance-based level of detail. Particle and precipitation billboards
use a four-vertex instanced strip.

Run the sizing and feedback tests without a GPU.

```bash
c++ -std=c++20 -Isrc tests/target_budget.cpp -o build/test-target-budget
build/test-target-budget
```

## Measured frame times

These are short headless runs on Linux using a Radeon RX 640 and RADV. Both
builds used seed 1337, preset 1, eight warmup steps and the same Slang toolchain.
The benchmark waits for frame completion. Each 720p row covers 60 frames. The
4K rows cover 30 frames each. Mean FPS is 1,000 divided by the average frame
duration in milliseconds. The reference is main at `da2ce7a`. The rebuild timings precede the final
sun-shaft filter and a refactor of short-wave filtering in the ocean shader.

| Output | Build and configuration | Median ms | 95th percentile ms | Mean FPS |
| --- | --- | ---: | ---: | ---: |
| 1280×720 | Reference, first run | 61.33 | 70.63 | 16.15 |
| 1280×720 | Rebuild, first run | 60.86 | 71.54 | 16.20 |
| 1280×720 | Rebuild, second run | 64.06 | 79.24 | 15.32 |
| 1280×720 | Reference, second run | 65.42 | 73.85 | 15.36 |
| 3840×2160 | Reference, native | 258.68 | 284.56 | 3.92 |
| 3840×2160 | Rebuild, native | 235.94 | 279.65 | 4.08 |
| 3840×2160 | Rebuild, native scene, quarter-size bloom and reflection on each axis | 219.21 | 265.76 | 4.40 |
| 3840×2160 | Rebuild, 1920×1080 scene, quarter-size bloom and reflection on each axis | 99.11 | 127.60 | 9.85 |

The 720p ranges overlap and the rebuild's 95th percentile was higher in both
pairs. The single 4K comparison suggests testing reduced secondary passes
first. It does not establish a sustained gain. All configurations on this
device exceeded the 16.7 ms budget for 60 FPS. Scene scaling leaves the coastal
simulation at full resolution. Use this command to reproduce the last row.

```sh
build/tideline --resolution 2160p --seed 1337 --preset 1 --warmup 8 --bench 30 --exec "set render.scale 0.5; set refl.scale 0.25; set post.bloomScale 0.25"
```

## Upscaling and final colour

With adequate texture memory, automatic mode runs bloom composition, shafts,
the high-altitude cloud pass, colour response and sharpening at the internal
scene dimensions. A half-float image stores the result and the luminance
used for grain. Its cost is 8 bytes per scene pixel. If it would exceed the
budget, the renderer keeps the original scene size and uses a single pass.
The native path uses no intermediate image. Headless jobs use a transparent
1 × 1 UI texture and skip sampling it.

Quality 0 uses one hardware bilinear sample. Higher tiers use a five-sample
Catmull–Rom approximation, normalised to preserve constant colours and
limited to reduce ringing at bright edges. Grain, UI and dithering are
evaluated per output pixel. Screenshots and the window each select their
own sRGB transfer based on the attachment. Resolution scaling cannot
recover details below the scene pixel size.

In an isolated Linux RX 640 run on preset 1, seed 1337, 8 warmup frames
and 30 measured frames, the same executable produced these timings.
All runs used quality 0 with scene, reflection and bloom scales of 0.25.
The frame rate includes CPU work. The post column is the GPU median.

| Scene → output | Mode | Post (ms) | Mean FPS |
| --- | --- | ---: | ---: |
| 960 × 540 → 3840 × 2160 | Full-size post | 9.13 | 31.80 |
| 960 × 540 → 3840 × 2160 | Linear | 1.58 | 42.35 |
| 1920 × 1080 → 7680 × 4320 | Full-size post | 37.81 | 11.55 |
| 1920 × 1080 → 7680 × 4320 | Linear | 6.31 | 19.30 |
| 1920 × 1080 → 7680 × 4320 | Cubic | 11.31 | 16.77 |

Run `python3 tests/upscale.py` for odd extents, both filters, automatic
selection, grain, underwater rendering and native pixel equality. The
test also checks Vulkan diagnostics when validation layers are available.

### Matched measurements of the display shaders

The new cubic filter combines its negative weights and normalises them
once. With grain off, only RGB needs interpolation. The native path
specialises sun shafts for each tap count and discards lens contributions
below the representable range. No extra image memory is required.

These RX 640 timings compare the original shaders at `663163a` with
the revised ones. The test alternated the two pipelines in both orders
and used identical source textures. It took the median of 10 to 14
Vulkan timestamps after settling. The scene was Golden Shore, seed 1337,
quality 1, with reflections and bloom at 25% per axis.

| Pass | Scene → output | Original ms | Revised ms |
| --- | --- | ---: | ---: |
| Native post | 3840 × 2160 → 3840 × 2160 | 11.329 | 9.187 |
| Full-size post | 1920 × 1080 → 7680 × 4320 | 42.956 | 34.506 |
| Cubic resolve | 960 × 540 → 3840 × 2160 | 2.285 | 1.964 |
| Cubic resolve | 1920 × 1080 → 7680 × 4320 | 9.361 | 8.079 |
| Linear resolve | 960 × 540 → 3840 × 2160 | 1.021 | 0.932 |
| Linear resolve | 1920 × 1080 → 7680 × 4320 | 4.144 | 3.873 |

The resolve timings cover just the final upscaling step. Across 29
moving-camera frames, 1,932 of 807,783,741 RGB channel values changed
by one code value in eight bits. The comparison included odd sizes,
underwater and forest scenes, both filters, a synthetic UI overlay,
grain and all three quality levels.

With automatic upscaling and a 60 Hz target the **whole frame** median
including CPU time went from 17.39 to 17.14 ms at 4K and 23.66 to
22.21 ms at 8K. Each build ran twice for 32 measured frames after 21
settling frames. Both used 1080 × 608 internally at 4K and 960 × 540
at 8K. These short headless runs exclude swapchain presentation.

### Exact twofold and fourfold upscaling

For fixed 2× and 4× output, each axis has two or four possible cubic
sample phases. The renderer checks the real dimensions on both axes
after rounding. At an exact match it can substitute the cubic weights
for those phases and keep all five filtered reads. Other ratios retain
the general calculation. Grain and dither reuse the pixel coordinate hash.

On the same RX 640, these short release runs used Golden Shore at quality
1, seed 1337, eight warmup ticks and six settling frames. The baseline
was `dd411d9`. The medians below isolate the final output pass, excluding
the separate speedup for scene post under the cloud base.

| Scene → output | Previous ms | Revised ms |
| --- | ---: | ---: |
| 960 × 540 → 3840 × 2160 | 1.972 | 1.857 |
| 1920 × 1080 → 3840 × 2160 | 2.047 | 1.748 |
| 1920 × 1080 → 7680 × 4320 | 8.317 | 7.739 |

Across eight paired screenshots, 2,157 of 94,024,755 RGB channels
changed by one eight-bit step. None changed by more. At adaptive 8K
with a 960 × 540 scene, median total GPU time stayed at 20.82 ms.
That case runs the general filter and still exceeds the 60 Hz budget.

## Dry inland charts

With `lod.enabled 1` and `lod.dryCoast 1`, an empty GPU ocean grid on a planetary
chart can skip the shallow-water solve. The terrain minimum, worst permitted
erosion, footprints, capillary fringe, inlet level and tide must leave the
whole chart above water. A single full-frame soil step still evolves wind
sorting, drying, compaction, wet footprints, rain and runoff. A rising tide,
an exposed open face or a runoff delivery reactivates the solver. Once
water has entered either buffer, full stepping continues. Load checks
the saved water, sediment and gas inventories before allowing suspension.
An inland river uses its own mean-flow surface and does not depend on this
optimization.

At commit `067a560` plus this change, an RX 640 on Linux at 1280 × 720
measured the following on the same 24.44 m river. The frame time includes
CPU work. The coastal time is the median GPU measurement.

| Dry coast | Coastal pass | Median frame | 95th percentile | Mean FPS |
| --- | ---: | ---: | ---: | ---: |
| Off | 8.24 ms | 27.04 ms | 27.79 ms | 37.02 |
| On | 0.61 ms | 19.43 ms | 20.26 ms | 51.41 |

```sh
python3 tests/frame_profile.py --frames 80 --surface 27.51422482502 -27.49544837798 \
  --camera -15.437 23.557 20.084 -32.462 -9 --exec "set sun.elevation 26; set lod.dryCoast 1"
```

Use `set lod.dryCoast 0` for the paired control. Both trials ran at a fixed
simulation rate of 60 Hz with 8 warmup and 32 settling frames. The test
`dry_coast` in `tests/run_water_contact.py` covers rain films, footprint
compaction, tide, incoming runoff and restoring dry fields over a wet grid.

## Terrain material cost

GPU timestamps on the RX 640 isolate the changes to terrain sampling in
`6a4237d`. The comparison uses the same scene on both builds, before the
ground vegetation pass. It holds the simulation at 60 Hz and takes the
median of three independent run medians per view.

| View | Ground before | Ground after | GPU frame before | GPU frame after |
| --- | ---: | ---: | ---: | ---: |
| Temperate forest, 1280 × 720 | 7.714 ms | 6.874 ms | 18.88 ms | 18.00 ms |
| Golden shore, 3840 × 2160 | 27.190 ms | 23.581 ms | 129.48 ms | 126.56 ms |

The forest run used seed 1337, 8 warmup steps, 24 settling frames and
60 measured frames. The shore used the same seed, 8 warmup steps,
6 settling frames and 22 measured frames. Use the default first preset
for the shore. The forest used the following arguments.

~~~
--surface 45 -30 --camera -7.91358 246.40651 -24.20288 51.31125 -6 --exec "set sun.elevation 26"
~~~

The terrain vertex stage now shares one estimate of diffuse sky irradiance
across each triangle. Mineral selection reuses lattice coordinates and
defers work on grains smaller than the pixel footprint. Main and reflected
images matched byte for byte across 18 paired captures on RADV.

## Ocean and river draw time

The test below isolates the water shader changes from `d4fb856` on the earlier
`0736b55` scene. The vertex stage supplies a shared estimate of diffuse sky
irradiance. The fragment stage skips reads that cannot affect the result
in fully wet cells, empty foam and fully shadowed areas. The separate
depth pass and simulation did the same work on both builds.

| Golden shore | Water before | Water after | GPU frame before | GPU frame after |
| --- | ---: | ---: | ---: | ---: |
| 1280 × 720 | 2.932 ms | 2.702 ms | 22.38 ms | 21.80 ms |
| 3840 × 2160 | 21.907 ms | 20.017 ms | 129.66 ms | 127.72 ms |

Each entry is the median of three Linux RADV runs on a Radeon RX 640
with seed 1337, preset 1, 60 Hz and eight warmup steps. The 720p test
used 16 settling and 50 measured frames. The 4K test used six settling
and 20 measured frames. All 58 main and reflected images matched byte
for byte across 29 views, including underwater, live rain, offshore
breaking, legacy foam, the river mouth and an inland channel.

## User-reported RTX 2050 default-viewer result

The user built and ran the Windows binary from source `d9e213c` on the RTX 2050
that previously ran the fixed 4K viewer at 4–30 fps, and reported: "it actually
was stable 60 fps this time on default settings". The same binary is included as
`releases/tideline.exe` (7,995,392 bytes, SHA-256
`99e1508d3f141de618a94d1d82401cf9c146d0ff6ab8a9bec34e43838ec804c0`).

This is a single user report, not a controlled benchmark. The viewer default fits
the desktop up to 1600 × 900 and adapts scene resolution toward `render.targetFps`
60 while the output and UI stay at output size. The report did not record the
actual output resolution, internal scene resolution, session duration, thermals,
frame-time percentiles or ray-tracing cost (`render.rayTracing` defaults to 0).
Native 4K, sustained 4K60, full feature/physics suites, real audio playback and
other GPUs remain unverified for this build.
