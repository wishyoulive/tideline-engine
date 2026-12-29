# Shoreline rendering and simulation

These results describe the earlier shoreline branch. See [physics rebuild timings](RENDER_BUDGET.md#measured-frame-times) for the newer build.

## Reproducing a scene

Keep the seed, preset, warmup count, dimensions and console settings together. The seed determines
initial terrain, rock clusters, pebbles and plant placement. The default seed 1337 keeps the original
beach layout. The four presets include different sun positions and wave times.

```sh
build/tideline --resolution 720p --preset 1 --seed 1337 --warmup 8 --bench 60 --shot shore.png --dump-sim shore
```

The screenshot is the last measured frame. The dump writes depth, speed, foam, wetness and shore
maps. Repeatability checks compare state hashes and images on the same build and device. Different
floating-point implementations can produce different results. A seed cannot restore changes
made by a player.

## Frame time

Measurements used Linux, RADV and an AMD Radeon RX 640 at 1280×720, with the default quality,
full scene resolution and a 1024×640 coastal grid. The reference used the renderer from
`2da2495` with the same headless Linux and benchmark support added. Each run included eight
simulation warmup steps and one unmeasured render before 60 synchronized frames at fixed
1/60 s simulation steps. Setup, file output and display presentation are outside the timed region.

The table gives the median of three runs for each statistic. The test alternated which build ran
first. All numbers are milliseconds except the reduction in median frame time.

| View | Previous median | New median | Reduction | Previous p95 | New p95 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Golden shore | 62.32 | 49.29 | 20.9% | 83.89 | 71.67 |
| Wet sand | 63.98 | 50.71 | 20.7% | 83.45 | 77.37 |
| Swash close | 61.10 | 47.66 | 22.0% | 80.72 | 68.22 |
| Dune overlook | 60.69 | 51.30 | 15.5% | 85.49 | 69.45 |

The T8 test ran shorter 20-frame pairs at 720p. Median times were 48.60 ms with the solver
and 32.51 ms with it disabled. The paired difference was 16.06 ms, or 33% of the frame. That
passes the simulation share check and exceeds the 20 ms total frame budget. Lowering render
scale reduces the 3D pixel cost. It leaves the simulation grid and output resolution intact.
These results do not establish 4K60 or predict interactive performance on other systems.

## How the systems interact

- **Water and light.** Solver surface gradients and wind perturb reflected rays. The mirrored
  pass clips submerged terrain and rocks. Refraction and the dry shore share diffuse irradiance.
  Native HDR filtering limits isolated glints. The upscaled path recovers local contrast.
  The renderer culls mesh ranges, uses cheaper foliage indices at distance, reuses solar
  calculations across passes and limits HUD transfers to changed rows.
- **Storms and materials.** A shared precipitation sample drives droplets, snow, wet leaves,
  surface film and sound. Rain affects the persistent shore wetness field. It does not add
  water to the ocean or model runoff. Salt visibility is a local equilibrium estimate from
  salinity, evaporation, rock properties and wetness. It does not track dissolved mass over
  time. Opt-in lightning shares position and timing with directional thunder.
- **Audio.** A spatial acceleration structure uses the generated rock triangles for obstruction
  and reflections. Shore tiles supply local wetness, water coverage, bed change and foam activity.
  Bubble rates and diffraction remain approximations. See [audio details](AUDIO.md).
- **Plant and player.** Stalk strength and aerodynamic load determine wind fall. The same
  detached part can be picked up after manual harvest or a gust. Water and food reserves
  come from the part's tissue and decrease with each bite. Digestion, exertion, carried mass,
  cold and wetness affect movement. These are gameplay estimates. There is no persistent
  inventory or general biochemical simulation.
- **Numerics.** Shared wet-face depth bounds momentum diffusion in shallow films. Infiltrating
  water takes momentum with it. For closed, sink-free cases, capillary drainage is off.
  T3 checks an open boundary in either direction. Channel tests check both rare peak jets
  and the wet-cell 99.9th percentile. T9 checks the active spectral wind and Exner controls,
  population foam and the scalar foam regression separately.

## Verification

Use Python with NumPy for the image metrics in the headless suite. The CPU suite uses
a Linux C++20 compiler and includes the settings panel, HUD, scene generation, player,
plants, weather, salt, offline acoustics and coastal physics.

```sh
python3 tools/setup.py
python3 build.py --clean
python3 tests/run_features.py
python3 tests/extreme_state.py
python3 tests/run_swash_tests.py --skip-build
```

For a short GPU check, run `python3 tests/run_swash_tests.py --only smoke`. Install the
Khronos validation layer for Vulkan diagnostics. To check the visual baselines without
rewriting them, use `--only T10,T11,T12`. Review rendered frames before opting into
`--update-baselines`.

The Windows x64 build was cross-compiled with Zig and exercised through Wine and Xwayland
on the same GPU. Its self-test covers presentation, resizing, minimizing and restoring,
settings, console commands, screenshots, and shutdown. The separate player test exercises
harvest, wind fall, carrying, digestion and movement costs without a window.
