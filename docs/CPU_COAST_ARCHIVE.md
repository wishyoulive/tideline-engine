# CPU coastline checkpoints

The [frame archive](../src/sim/cpu_coast_archive.h) stores the native
double-precision state of a `phys::CoastalSim`. Save it after the solver
has finished its frame and consumed its water impulses. A successful
restore updates both clocks and reuses the destination's field buffers.
The next step needs the same runtime parameters, external time, waves,
runoff and player inputs as an uninterrupted run.

```cpp
auto block = tl::encodeCpuCoast(source);
if (block.empty()) return false;
// The destination has already run init() with matching grid geometry.
return tl::decodeCpuCoast(destination, block);
```

Encoding rejects an uninitialized or inconsistent solver, pending
`params.reactions` and invalid numeric state. Loading replaces any stale
destination impulses only after the whole archive passes validation.
The caller must keep the solver idle during each operation.

`validCpuCoast(block, nx, ny)` verifies the full record without constructing
a solver. Use it for preflight when the destination is unavailable.
`decodeCpuCoast` performs the same checks, compares origin and cell size,
and checks every destination buffer length. It needs no separate preflight.
Failure leaves the destination unchanged.

## Layout

The payload is one [lossless state block](STATE_BLOCK.md). It expands to
exactly `248 + 185 * nx * ny` bytes. The decoder caps this size at 64 MiB
before allocation. All numbers are little-endian. Floating-point values
use IEEE 754 binary64. The format excludes raw C++ object representations,
padding and pointers.

| Offset | Contents |
| ---: | --- |
| 0 | Seven ASCII bytes `TLCOAST` and version byte 1 |
| 8 | Two unsigned 32-bit dimensions, x then z |
| 16 | Unsigned 64-bit stability clamp count |
| 24 | Unsigned 64-bit foam source switch, zero or one |
| 32 | Simulation clock in seconds |
| 40 | Origin x and z, spacing, gravity, sea level, initial water volume |
| 88 | Twenty fluid grid settings in the header's `settings` order |
| 248 | Twenty-three full binary64 planes followed by one byte of flags per cell |

Each plane uses row-major cell order, with x varying fastest.

1. Nine shore planes carry base elevation, wetness, suspended sediment,
   stranded foam, turbulent kinetic energy, compaction, armour and the two
   foam displacements.
2. Eleven fluid planes carry current bed elevation, depth, both discharges,
   scalar foam, whitecaps, rafts, submerged gas, submerged and surface bubble
   counts, and foam age.
3. Three material planes carry the Manning and infiltration multipliers and
   median grain diameter. Bits 0 through 3 of the final flag plane indicate
   rock, erodible, gravel and obstacle. Bits 4 through 7 must stay zero.

Current bed elevation and the reference bed can differ after sediment
transport or rock changes. Saving both preserves the next erosion step.
Scratch buffers such as face fluxes and temporary wake gas are regenerated
by the solver. The archive preserves state exactly within the CPU solver.
Different compiler floating-point behavior or transfer to another backend
can change later results.

## Verification

From the repository root on Linux, run the following command.

```sh
c++ -std=c++20 -O2 -Isrc -ffunction-sections -fdata-sections \
  tests/cpu_coast_archive.cpp src/physics/engine/coastal.cpp \
  src/physics/engine/fluid_grid.cpp src/physics/engine/physics_engine.cpp \
  src/core/params.cpp -Wl,--gc-sections -pthread -o /tmp/tideline-cpu-coast
COAST_THREADS=1 /tmp/tideline-cpu-coast --bench
```

The [test](../tests/cpu_coast_archive.cpp) resumes into both fresh and
previously stepped solvers. It compares all twenty simulation fields byte
for byte for 32 more frames in each case. It checks the material fields,
clocks and settings separately. Scenarios include incident waves, particle
impulses, wading, rain and switching between foam and sediment models.
Repacking damaged raw records with a valid checksum exercises field checks
and failed-restore atomicity independently of the block framing.

The optional benchmark runs seven in-memory round trips after a step on
a 384 × 240 sloping beach with scattered obstacles. On a Linux i7-7700
using GCC at `-O2`, the 17,049,848-byte fixture packed to 8,990,084 bytes.
Median encode time was 22.91 ms and median restore time was 13.74 ms.
These include validation. Disk access, renderer work and world loading
are outside the measurement. Compression varies with the simulated coast.
