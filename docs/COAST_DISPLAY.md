# Displaying the CPU coast

The CPU solver keeps its 384 × 240 double-precision state. For display,
the renderer packs each cell as five float4 values in a storage buffer.
[The compute shader](../shaders/coast_display.slang) reads the buffer and
writes the same five 1024 × 640 RGBA32F textures used by the Vulkan solver.
This reduces the per-snapshot host upload from 50 MiB to 7.03125 MiB,
an 85.94% reduction. The five display images keep their original sizes.

The dispatch uses 128 × 80 workgroups of 8 × 8 threads. Each group loads
nine CPU cells into shared memory once. Set 0 binding 0 holds the 80-byte
cell records. Bindings 1 through 5 hold the state, bed, foam, foam
auxiliary and shore images, respectively. The renderer falls back to the
host remap on devices without the required five storage images per stage.

## What the mapping preserves

Every 2 m square contains three CPU cells or eight display pixels along
each axis. Expressing it as 24 equal intervals makes each overlap an
integer. Each row below gives the three donor lengths for one pixel
along an axis.

```text
3 0 0
3 0 0
2 1 0
0 3 0
0 3 0
0 1 2
0 0 3
0 0 3
```

The two axes multiply to give area weights. They sum to nine per pixel
and 64 per donor. No neighbouring tile contributes, including at domain
edges. Water, horizontal momentum, sediment, stranded gas, bubble
volumes and counts, and bed elevation change use the actual squared
cell spacing, including the rounded CPU spacing in `coast_contract.h`.
The renderer applies the same geometric overlaps to the static base
elevation during setup.

Specific turbulent kinetic energy follows the water depth. Foam age and
material displacement follow the surface gas volume, including both thick
foam and raft. The shader averages these moments and divides by the
corresponding carrier amount, returning zero when it vanishes. Legacy
foam coverage is an area mean. Wetness, compaction and armour are area
means bounded to the interval [0, 1].

This transfer only builds a display snapshot. [Backend migration](COAST_REMAP.md)
can additionally rebalance the free surface against a different bed when
loading a save. No display values feed back into the CPU hydraulic solver.

## Checks

After building the headless executable, run
`python3 tests/coast_display.py`. The test uses NumPy and the simulation
PNG reader. It recovers the nine unmixed donors in each block, predicts
the mixed pixels independently, and verifies both frozen and advancing
CPU snapshots. In a partially wet channel pixel the current remains
0.9 m/s because momentum and depth have the same weights.

With seed 1337, zero warmup, CPU physics and stepping disabled, the
volume difference between display and simulation was measured in cubic
metres on a Radeon RX 640.

| Initial water | CPU volume | Previous nearest-cell error | Overlap error |
| --- | ---: | ---: | ---: |
| Standing basin | 61,662.90419 | +146.44811 | +0.00098 |
| Flowing channel | 72,649.94529 | +157.76697 | +0.00240 |

A separate Vulkan readback check compared all 13,107,200 output floats
with the double-precision `raiseCoast` reference on a seeded field of wet,
dry, clear and foamy cells. Maximum absolute error per channel stayed
below 2 × 10⁻⁷ of that channel's input magnitude range. Relative error
in integrated water, momentum, sediment, turbulent energy and gas
inventories was below 2 × 10⁻⁸. Khronos synchronization validation
reported no errors. Median dispatch time was 0.815 ms, with a 0.820 ms
95th percentile over 60 GPU timestamp samples on this device. These
timings cover the compute pass alone.
