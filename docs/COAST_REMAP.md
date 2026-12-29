# Moving a saved coast between CPU and GPU

A CPU coast stores 384 × 240 cells in double precision. A GPU coast stores
1024 × 640 cells in five RGBA32F images. A checkpoint loaded on its original
backend retains the native representation. When the backend changes,
[the checkpoint loader](../src/render/coast_checkpoint.cpp) converts the
dynamic fields with [coast_remap.h](../src/sim/coast_remap.h). This operation
is for a frame boundary during restore. It requires no GPU dispatch.

## What crosses the boundary

| Image | RGBA channels | Handling |
| --- | --- | --- |
| State | Water depth, x discharge, z discharge, legacy foam | Integrate water and both horizontal momentum components. Average legacy foam by area. |
| Bed | Solver wetness, suspended sediment, stranded foam, turbulent kinetic energy per kg | Preserve sediment and stranded inventories. Weight turbulence by water depth. |
| Foam | Thick foam, raft foam, submerged air, submerged bubble count | Integrate all four quantities per unit area. |
| Foam auxiliary | Displacement x and z, surface bubble count, age | Integrate the count. Weight age and displacement by thick plus raft air volume. |
| Shore | Canonical wetness, bed elevation change, compaction, armour | Preserve integrated bed change. Average the fractions by area. |

Preserving the integral of bed change preserves the corresponding sediment
mass for a common bulk density. The CPU has a single wetness field. It reads
the canonical film in canonical mode and the solver value in legacy mode.
Writing GPU state initializes both channels from CPU wetness. In cells with
no water the specific turbulence becomes zero. Without surface gas the
displacement and age become zero. Dry cells may retain sand and bubble
inventories for subsequent wetting.

## Geometry and raised rocks

The two grids align every 2 m. Each such block covers 3 × 3 coarse cells
or 8 × 8 fine cells. Both layouts have integer boundaries on a 24 × 24
lattice. Multiplying exact horizontal and vertical overlap lengths gives
the area contribution from each donor. The implementation accounts for
the rounded CPU spacing when converting per-area inventories. A fine
cell straddling a coarse corner can contribute in ratios of 4, 2, 2 and 1
to four different coarse cells.

Rock tops and sand elevations are sampled at different centres on the two
grids. A direct depth average could leave a puddle on an exposed boulder.
The loader supplies the immutable fine elevation image, including rock
tops, alongside the five dynamic fields. For each destination cell the
remap estimates free-surface height from overlapping wet cells and subtracts
the new bed elevation. A common height adjustment within each connected
wet patch restores its original water volume. If a cell would have negative
depth, it emerges and the adjustment is recomputed over the cells that
remain. Displaced water carries its share of momentum, suspended sediment,
turbulence and foam. Bed change and stranded material remain in place.

The adjustment operates within each 2 m block. It preserves dry divides
that survive overlap averaging. A subcell barrier can disappear, and adjacent
blocks can have different level corrections. An isolated wet destination
cell keeps its volume even if its elevation has risen. Omitting fine
terrain selects geometric overlap alone. Remapping loses subcell wave
detail, velocity variance and any difference between the two wetness
channels. Repeated changes of resolution can smooth sharp features.

## Calling and checking the remap

`lowerCoast(dest, planes, fineTerrain)` receives five read-only float
pointers. `raiseCoast(src, planes, fineTerrain)` receives five writable,
non-overlapping float pointers. Each must cover exactly one image in the
order above. `fineTerrain` is optional and contains one float per fine
cell. Callers own buffer lengths and synchronization. Keep the inputs
stable throughout the call. Both functions verify the initialized CPU
grid, input ranges and all converted cells before writing the destination.
The validation and write passes reuse block-sized scratch storage. Static
terrain, material, solver parameters and simulation clocks remain with
the caller.

Run the full-size CPU fixture on Linux from the repository root.

```sh
c++ -std=c++20 -O2 -Isrc -isystem third_party -ffunction-sections -fdata-sections \
    tests/coast_remap.cpp src/physics/engine/coastal.cpp src/physics/engine/physics_engine.cpp \
    src/physics/engine/fluid_grid.cpp src/core/params.cpp -pthread -Wl,--gc-sections \
    -o /tmp/tideline-coast-remap
COAST_THREADS=1 /tmp/tideline-coast-remap
```

The test checks all 15 carried or stationary inventory moments in each of
10,240 blocks. Signed errors are scaled by the sum of absolute contributions
to avoid cancellation. The seeded fixture measured maximum relative errors
of 6.63 × 10⁻⁸ on writing float images and 9.58 × 10⁻¹⁵ on returning to
double precision. It also checks analytic overlap ratios, emerging rocks,
disconnected pools, weighted age, input validation, float rounding and the next
CPU simulation step. The fixture checks host-side conversion. Testing Vulkan image
transfers requires a running renderer.
