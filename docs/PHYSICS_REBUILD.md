# Playing and verifying the physics rebuild

## From beach to camp

Start in Sandbox with `tideline.exe --seed 1337 --planet 19.5 -154.9 --save coast.sav`.
Use **F** to walk. Move sideways along the shore to enter another sector.
Press **Space** on the ground to jump. Deeper water automatically changes the
controller from wading to swimming.

1. Press **Q** to dig 1.6 m ahead of you. **B** puts material down. Sand changes
   the terrain, collision height, local drainage and the coastal solver bed.
2. Face a shrub or tree and press **H**. Repeated blows in Survival work through
   the stem. A released trunk rotates about a hinge under gravity. A fraction
   of the branch mass becomes carried timber. **V** spends 0.25 kg to repair a tool.
3. Find dry sand. **J** spends 12 kg of timber on a [lean-to](CAMP_FRAME.md).
   **V** repairs a damaged frame after you replace missing sand. Stand underneath
   to reduce exposure to rain and wind. **K** starts a fire with 0.65 kg of
   timber or adds fuel to an existing fire. Radiant heating falls with distance.
4. **E** detaches a flower, seed head, coconut cluster or cone. Use **G** to
   pick it up. **T** throws it, **U** stows or retrieves it and **X** eats an
   edible portion. The object loses mass and shrinks. Wet and warm storage
   accelerate spoilage. **N** consumes seed tissue to establish a shrub.
5. Point at a nearby rock and press **M**. A successful strike changes the
   shared triangle mesh and the bed used by the water solver. Try throwing
   a fruit at the changed surface. See [rock fracture](ROCK_FRACTURE.md).
6. Save with **F5**. Resume with `tideline.exe --load coast.sav --save coast.sav`.

Sandbox allows free sculpting, planting and construction. Survival uses stored
resources and tool wear. Digging stops when sand and timber reach 25 kg.
Fatigue, load, cold, thirst and energy reserves affect movement. Survival retains
contextual prompts, settings and the console. There is no permadeath, disease,
full nutrition model, or enforceable restriction on console edits.

## Contact model

The player, loose organs and mineral fragments advance at 120 Hz. The accumulator preserves the
fractional tick and caps catch-up at 30 ticks per update. The player uses a stack
of spheres as an upright capsule approximation. A support test and short travel
slices limit tunnelling. Detached parts use spherical collision shapes, angular
momentum, friction, rolling resistance and impulse-based contacts with each
other, terrain, the player and the rock triangle hierarchy. The strongest impact
feeds the material contact sound. These are discrete contacts. Very fast, thin
or concave features can still escape detection.

After 0.25 s of rest, a dry sphere can skip the velocity solve if bed support
balances gravity and drag within the rolling resistance limit. Each advance
checks that support, water depth and rock contact again. A swept search wakes
spheres near a moving object or player, including touching chains. Marginal
and submerged contacts always run. `tests/contact_sleep.cpp` compares the
resting path against the full solve and exercises wind, tide, erosion,
teleportation, kicks and impulse propagation.

A partially submerged object displaces the volume of a spherical cap, less
the volume below the bed. The solver uses quadratic drag relative to local
current and wind, and damps vertical motion at the waterline. Horizontal drag
returns momentum to the water. Entry generates outward flow without creating
a new layer of water. The GPU consumes [all reactions in sparse tiles](SWASH_SIM.md).
The CPU grid can be read directly. On the GPU, up to 64 patches of 12×12 cells
are copied at the existing frame fence. Samples can lag the surface by a frame.
Terrain and tide provide the initial estimate after a teleport. This coupling
does not enforce a global fluid and rigid-body conservation constraint.

## Persistence and packs

`--save PATH` writes on normal exit and chooses the F5 destination.
`--load PATH` reads a checkpoint without selecting an overwrite destination.
The default F5 path is `tideline.sav`. Keep the same engine version and
parameter pack for repeatable generation.

| Stored | Recomputed or restarted |
| --- | --- |
| Seed, coastal anchor, sector, game mode, camera pose, time | Camera velocity and contact manifolds |
| Player reserves, exposure, tool edge, timber, sand, inventory, vessel contents and illness | Animal pose geometry |
| Height edits, footprints, cuts, plant tissues, rock strikes, shelters, timber stores and fuel | Base terrain, render meshes and material texture |
| Water, sediment, foam, snow, salt, atmosphere, solver clocks, particles, loose objects and crab state | GPU scratch buffers and inactive simulation textures |

The versioned little-endian format uses explicit field widths, sparse maps,
bounded counts, a corruption checksum and a temporary file before replacement.
The [region cache](REGION_CACHE.md) streams large routes into a single checkpoint.
Loading accepts versions 1 through 20. Chemistry requires version 19.
[Portable supplies and hand transfers](FIELD_PACK.md) require version 20.
Earlier layouts remain available for worlds without those records. Changes in
overlapping areas belong to the sector where they were made. Sector changes
rebuild geometry synchronously and can pause the view.
[Coastal streaming](PLANET_STREAM.md) describes the chart.

**F6** writes `tideline.pack`. Alternatively use
`tideline.exe --exec "set wind.speed 9" --export-pack wind.pack`.
Use `--pack wind.pack` to import it. A pack starts with `tideline-pack 1`
and has one parameter path and numeric value per line. Blank lines and lines
starting with `#` are allowed. Unknown keys, duplicates, non-finite values and
out-of-range entries reject the entire pack. Packs cover registered parameters.
They do not contain executable code, custom species or new solver definitions.

## Verification

After a Linux build, run these from the repository root. Vulkan tests use the
active driver. The seam suite needs NumPy. The window self-test requires the
Windows executable.

```sh
python3 tests/run_features.py
python3 tests/run_physics.py
python3 tests/run_water_contact.py
python3 tests/run_world.py
python3 tests/coast_optics.py
python3 tests/extreme_state.py
python3 tests/seam_fuzz.py
python3 tests/run_swash_tests.py --skip-build --only T0,smoke,T3,T4,T4b,T5,T6,T7,T9,T10,T11,T12
```

The world test runs with the GPU and CPU solvers. It digs, plants, builds a shelter and fire, chips a boulder, stows
a harvested organ, crosses the sector boundary in both directions and checks
the restored state. It also exercises the command-line save, load and pack
paths. The motion suite compares 30 Hz, 144 Hz and uneven frame schedules. It also tests 240 Hz initialization, downhill support and walking off a ledge.
The water test reverses the velocity of a submerged body and checks the
response on both backends. [The seam tests](SEAM_TESTS.md) check extreme
flooding and foam decay. [Coastal optics](COAST_OPTICS.md) includes the
submerged sun and seabed checks.

## Scope of the roadmap

| Area | Implemented here | Remaining research or engineering |
| --- | --- | --- |
| Weather, water and sound | [Local water and salt budgets](HYDROLOGY.md), [bubble and turbulence measurements](SURF_SOUND.md), cloud scattering approximation | Coupled atmosphere, rivers, aquifers, offshore salinity, exact multiple scattering and droplet spectra |
| Physics and materials | Local contact, cutting, erosion, exposure, spoilage, crushing and vent estimates | Dynamic fragments, gas and heat transport, general soft contacts, full chemical and quantum material derivation |
| Scale and persistence | Generated coastal windows, local state and reproducible pack edits | Continuous arbitrary planet traversal, bit-exact persistence of all dynamics and conservation at every scale |
| Rendering | [Budget feedback, geometry instancing](RENDER_BUDGET.md), improved ocean, sky and underwater optics | Tiled 32K shadows, hardware ray tracing, native Windows profiling, multi-GPU coverage and sustained 4K60 |
| Biology and gameplay | Cellular plants, [one crab species](ECOLOGY.md), tools, camps and inventory | Complex succession, articulated interaction, diseases, settlement economies and civilizations |
| Space | Separate [six-body system and orbital survey](MISSION.md) with telemetry | Launch, controlled re-entry and landing, construction, colonies, stellar populations, galaxies, cosmological evolution and travel between scales |

### Standalone physics checks

`python3 tests/run_physics.py` discovers every `tools/physics/*_test.cpp` suite
and links it to the physics objects from the current Linux build. Rebuild after
editing engine code. Use `--jobs 1` on a memory-constrained machine, or pass
module names to select specific tests. For example, run
`python3 tests/run_physics.py rigid_dem coastal weather3d`.
Each module writes its own compiler and test output in `build/kernels/`.
The process returns a nonzero status if any module fails.

### Release verification

On the Linux build, all 18 feature suites and 27 standalone physics suites
passed. They overlap on a few modules. The rigid and granular suite reported
60 passing checks and the weather suite reported 102. The CPU and GPU coast
backends passed the water-reaction and sector travel tests. All four extreme
inputs, seven seam captures and four optics checks passed on a Radeon RX 640.
The selected swash groups listed above reported 293 passes, zero warnings
and zero failures across the rebuild and final lighting pass. The clean build
also reproduced the 25 embedded shader modules and passed all 43 static
and smoke checks.

The Windows x64 build passed 33 window checks through Wine and Xwayland.
A Survival checkpoint from that executable loaded in another process and
in the Linux build. The audio tests verified synthesized samples and channel
responses. The Wine environment had no active playback device. Native Windows
performance and other GPUs still need testing.
