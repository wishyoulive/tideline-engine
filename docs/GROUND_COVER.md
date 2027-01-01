# Streamed ground cover

[GroundCoverField](../src/world/ground_cover.h) samples a visual understory.
The roots do not allocate living plants, participate in collisions or need
save records. A chart's seed, vegetation and terrain determine the result.

## Streaming

* Call `reset(world, crowns)` when entering a chart or replacing its tree
  and boulder sites. Supply each visible or living tree once as a local
  centre and crown radius in metres. The climate data stays cached across
  canopy refreshes on the same chart. Missing crowns still allow ground cover.
* Call `tile(world, tx, tz, out, density)` for newly visible 8 m squares.
  Use `floor(x / 8)` and `floor(z / 8)` for signed tile indices. The tile
  replaces `out` and reuses its capacity. Retain overlapping tiles when
  moving. Independent queries can share one unchanged field and world.
* Density from 0 to 1 selects nested subsets. The three float4s per
  instance contain local XYZ and yaw, height and full width in metres,
  kind and wind seed, then normal XZ, moisture and shade. Yaw turns from
  +Z toward +X in radians. Kinds 0, 1 and 2 are grass, herb and litter.
  Reconstruct the positive Y normal. Lay litter along the ground tangent.
* Root height follows the static bilinear terrain. Extend grass and herb
  bases slightly into the soil to cover mesh interpolation differences.
  The shader can apply transient tide, snow, footprints and wind without
  moving the seed sites. Moisture and shade describe the growth habitat.

## Distribution and checks

Each patch originates in a jittered two-metre shell around WGS84.
Planar maps instead use the island coordinates or the full coastal strip
offset. Individual patches stretch and rotate an irregular disk of roots
on the local tangent. Neighbouring tiles sample the same halo and keep
only their own half-open set of roots. Climate, soil depth and water
storage affect recruitment. Dry riverbanks can support a narrow green
strip. Roots avoid channels, rock and trunk footprints, mapped cliffs,
steep slopes and ground at or below 12 cm above mean sea level.

Run `python3 tests/run_features.py ground_cover` for placement, bounds,
replay, density, rotation and timing checks. On seed 1337 the test counted
5.81 tufts/m² in temperate forest, 6.85 in tropical forest, 0.72 on
island dune shoulders and 0.019 on the low beach. On one i7-7700 core
with GCC `-O2`, 64 warm tiles took about 6.4 ms in temperate forest and
2.9 ms on the island. Refreshing 16,384 crowns in the same chart took
about 0.48 ms. These timings cover CPU placement only.

## What the renderer does

Use F1 or console settings to adjust the understory. The range controls
the mesh radius. Lowering density thins the plants and fades the accumulated
forest floor. Range zero leaves the soil in place. Density zero disables
both effects. `foliage.enabled` controls the whole canopy.

```sh
build/tideline --surface 45 -30 --seed 1337 --width 1280 --height 720 \
  --camera -7.91358 245.27 -24.20288 51.31125 -18 --warmup 0 --shot ground.png \
  --exec "set sun.elevation 26; set foliage.groundRange 26; set foliage.groundCover 1; set perf.breakdown 1"
```

The renderer retains overlapping tiles and uploads one 48-byte instance
per tuft to a buffer shared by the camera, mirror and sun. Each tuft uses
a curved blade, a broadleaf rosette or a curled leaf model. The three
resolutions use different strip counts and bends. Widening the remaining
blades preserves most of the projected area at distance. Each shoot has a
fixed phase, height, spread and pigment. Wind and foot contact rotate the
live blades about their base. A footprint can keep them flattened while
its depression remains in the sand. Dry litter stays close to the tangent
plane. This ground layer is visual and supplies no food or harvestable mass.

At chart creation tree sites supply a deposition map at 1 m spacing. A
second field in the same texture holds slopes and colour for 7,800 dropped
needles, 610 folded leaves and 480 broken twigs per 2 m square. A rotated
second sample, six mip levels and the material coordinate basis break up
repetition. The two fields use separate coordinates. Wetness, slope,
water depth and the inland biome determine where the material shows.
The deposition field represents accumulated litter. Felling a tree does
not erase the litter immediately, and the map has no decomposition clock.

## Checks

```sh
python3 tests/run_features.py ground_cover ground_mesh litter
python3 tests/ground_visual.py --exe build/tideline --output shots/ground
python3 tests/foliage_visual.py --exe build/tideline
```

The CPU suites check placement, mesh bounds and projected area, deterministic
rasterization and every texel in the mip chain. The Vulkan tests compare
wind, planted and bare ground, soil, projected detail and the reflection.
The `forest_scene` integration test changes the density and radius live
and verifies that the same plants return after travelling between charts.
