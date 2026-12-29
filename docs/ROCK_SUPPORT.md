# Vertical support for boulders

`RockSupportSolver::evaluate(world, rockIndex)` measures how far a rigid
boulder can descend at its current horizontal position and orientation.
It reads the world without moving it. Generated boulders are deliberately
partly buried. A buried underside gives zero travel, so opening a scene
leaves those boulders in place. Digging under the middle of a stone can
leave its ends supported. Removing the last supporting ridge allows a fall.

## Reading a result

| Field | Meaning |
| --- | --- |
| `valid` | The solver could evaluate the mesh, local height samples and gravity. Leave the boulder in place on failure. |
| `dropM` | Maximum downward travel in metres before hitting terrain or a neighbouring boulder. |
| `terrainDropM` | Travel with neighbouring boulders removed. |
| `onRock` | Index of the limiting boulder, or −1 for the ground. |
| `contact` | World position on the limiting surface, in metres. For a buried stone this identifies the highest obstruction relative to its underside. |
| `footprintM2`, `supportM2` | Estimates of the projected footprint and the area currently touching or embedded in the limiting surfaces. |
| `workJ` | Gravitational potential energy available over the full drop, using the current mass and site gravity. Ordinary scenes use 9.81 m/s². |

The area estimates use a 40 × 40 grid and a 1 mm contact band. A very
small point or edge contact can stop the entire rock while registering
zero area. Use `dropM` for collision decisions. The area estimate includes
terrain and the first limiting boulder. The query covers vertical translation
only. It does not predict tipping, sliding, rotation or soil failure.

## Geometry

The renderer and `rockContactMesh` use the same oriented, impact-refined
icosphere triangles. Cuts can change the bottom surface as well as the
mass. The solver follows the display subdivision when a boulder descriptor
is available. Loose gravel and detached clasts are outside this query.

For each downward-facing triangle, the solver clips its XZ projection to
each intersected terrain cell. Terrain uses the same texel centres and
clamped bilinear interpolation as `World::heightAt`. Within a cell, the
triangle plane minus the bilinear height has no strict interior minimum.
Its restriction to each edge is a quadratic. Checking the endpoints and
any interior minimum gives the limiting gap, including peaks inside a
face and contacts between mesh vertices.

For nearby rocks a spatial index narrows the search to overlapping
downward and upward faces. Over each projected intersection the height
difference is linear, so the extrema occur at its vertices. Those extrema
give the interval of relative centre heights where the surfaces intersect.
The solver merges these intervals and takes the first one encountered
while descending. A lower rock remains free to fall away from a rock above.

## Integration and cost

Retain one solver across terrain edits and settling ticks. The first query
builds the triangle cache. A vertical move reuses the projected geometry
and the cached pair intersections. The solver checks only the terrain
samples beneath the bounding rectangle. Stationary rocks on unchanged
ground also reuse the area measurement. Horizontal movement, rotation,
cuts and geometry changes rebuild the affected entries. Call `clear()`
when unloading a sector to release the cache.

Clamp each downward step to `dropM`. Apply the same vertical displacement
to `centerRad.y` and the stored base and top in `pad[0].x` and `pad[0].y`.
Re-evaluate dependent rocks as their supports move. Travel is computed in
double precision. Residual gaps within two scaled float epsilons count as
contact to keep a resting float pose stable. The query leaves integration,
impact response and mesh publication to the simulation.

## Regression tests

Run `python3 tests/run_features.py --jobs 1 rock_support` on Linux. The
suite compares visible and contact meshes, exercises undisturbed terrain,
partial excavation, a single-texel ridge, bilinear saddles, destructive
cuts, terrain boundaries, invalid inputs and cache reuse. A separate
brute-force reference checks rock pairs using vertex projections and
all projected edge crossings.

## Live settlement

**Q** removes sand. A shovel may reach 0.60 m beneath a boulder if the
near edge on the player's side is open. **B** still needs exposed ground.
The tool changes one sample in the bilinear bed. Breaking a supporting
stone can also release its neighbours. A beach pebble follows the height
change under its centre without rerolling the scatter for the whole beach.

`RockDynamics` steps awakened boulders at 120 Hz, lower supports first.
A falling boulder has one vertical degree of freedom. The model does
not resolve tipping or lateral creep. Exposed partial supports can carry
the full load. The downwards acceleration includes buoyancy from a
submerged ellipsoid cap scaled to the remaining rock volume. Eight
water probes around the perimeter estimate local free-surface height.
Water drag uses the wet projected area and a quadratic resistance law.
The implicit midpoint step measures gravitational work, buoyant work,
drag dissipation and kinetic energy at first contact. A collision with
another falling stone uses an inelastic normal impulse.

The water solver receives a radial impulse from the drag budget. It does
not solve flow beneath an overhang. Local bathymetry, hydraulic roughness,
gas port heights, shadows, acoustic occlusion, impact sound and the contact
mesh track the rock's changing height. The BVH keeps its triangle order
and updates the bounding boxes. The render path reuses vertex buffers
and applies offsets from a fixed bake pose, including on a mid-fall load.
A cut still requires rebuilding the newly exposed geometry.

Version 15 stores the solver clock, active set, descent and speed, and
the depth when each cut was made. Older strikes start at the original
pose. In each checkpoint, replay the cuts at their recorded depths
before restoring the final pose and fragment motion.

Run `python3 tests/run_features.py rock_support rock_dynamics checkpoint`.
The CPU suite also moves an acoustic/contact mesh through 80 elevations
and checks the original intersection and mineral properties on return.
After a Linux build, `python3 tests/run_water_contact.py` exercises the
shovel, sleep, save and restoration on both coast backends. Run
`build/rock_fall_scene gpu build/drop` for six comparison images. On
the Intel HD 630, the mid-air and landing frames each reproduced exactly
after a reload in the dry test on both backends.
