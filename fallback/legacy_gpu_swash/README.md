# Legacy GPU swash physics (fallback archive)

This directory contains the previous live physics solver, retired from the active build when
the game was wired to the new engine-owned physics engine (`src/physics/engine/coastal.*`,
`src/sim/coast_world.*`).

Archived files:

- `src/sim/swash.h`, `src/sim/swash.cpp` — grid contract, parameter snapshot, UBO packing,
  CPU initial-condition builder for the old GPU compute solver.
- `shaders/swash_sim.slang` — old GPU HLLC shallow-water + shore/foam compute kernel.
- `shaders/shore_state.slang` — old GPU canonical wetness / Exner / compaction / armouring kernel.

These files are **not compiled** into `tideline.exe` and are kept only as a reference/fallback.
The active solver is the CPU physics-engine module `tl::phys::CoastalSim` (vectorized/threaded),
driven through `tl::CoastWorldSim` and rendered from read-only snapshots.
