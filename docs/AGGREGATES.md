# Rock interiors and exposed faces

Every boulder has a deterministic three-dimensional material field in its
original local frame. A cut changes which points are exposed. It leaves
the minerals at every surviving point in place.

## Inspect a point

The CPU API is in [rock_aggregate.h](../src/world/rock_aggregate.h). Given
an existing rock and a position in world metres, use the occupancy query
before sampling the material.

```cpp
auto q = tl::rock::localPoint(rock, worldPoint);
if (tl::rockSolidLocal(rock, q)) {
    auto sample = tl::rock::sample(rock, q);
    // sample.density in kg/m³, sample.strength relative to the lithology
}
```

`sample` evaluates the original material, including at points that have
since been removed. `rockSolidLocal` applies the outer envelope, all
recorded impacts and voids. `rockSurfaceRadius` takes a unit direction in
the normalized rock frame. It gives the outermost exposed radius along
that ray.

## How the volume is generated

[rock_aggregate.slangh](../shaders/rock_aggregate.slangh) compiles as C++
and Slang. Both paths transform normalized coordinates back into metres,
align them with tilted bedding and apply stronger flattening to gneiss and
sandstone. Two nested scales describe individual grains around the recorded
median diameter and larger clusters of crystals or cemented grains.

A deterministic jittered lattice supplies the nearest two sites. The
bisector distance gives the thickness of the contact zone. A seed and the
rock's mineral mix choose quartz, feldspar, mica or mafic material. Some
clusters contain a distinct inclusion with a weaker interface. Mineral,
contact, matrix, cement, bed and local pore properties influence dry density,
cohesive work and roughness.

There are three scales of empty space.

- Two stored cavities can release trapped air on first breach. Their
  intersecting volumes count once.
- Individual vesicles occupy ellipsoids in the cluster field. Jitter and
  radius bounds keep each vesicle inside its own cell. A fast single-site
  test therefore suffices for solid occupancy and exposed-wall queries.
- Smaller unresolved pores reduce density and influence sound absorption,
  capillary wetting and salt deposition.

The mineral assignments are deterministic. Floating-point precision near
boundaries can differ between CPU and GPU implementations.

## Impacts, mass and rendering

The initial mass estimate uses 1,536 equal-solid-angle directions. Each ray
excludes the exact union of trapped-air intervals and samples the remaining
volume in cubic-radius coordinates. A strike uses 256 directions over its
cap. The local work estimate includes mineral strength and nearby joints.
The chip spreads more readily along weak beds. Strength at the advancing
front modifies the final depth. Removed mass updates the remaining average
density. Five clasts share that mass and retain representative source points.

The indexed surface mesh refines shared edges near recorded cuts. The
collision and acoustic BVH uses those same triangles. For a sphere entirely
inside the shell, a column mask and the boulder's bounds limit the search
for an outward exit. A local void test leaves air pockets empty. A
successful acoustic ray samples the pore fraction at the contact. The shader evaluates the
interior in parent coordinates, including on detached clasts. Its pixel
footprint fades subpixel grains into their host clusters, then into the
bed colours. This filtering has no effect on mass or fracture.

`generateRockMeshData(world, vertices, indices, false)` omits detached
clasts for a separate debris pass. The default includes them.
`generateRockClastMeshData(world, clast, vertices, indices)` clears both
outputs and generates a single clast centred at the origin, with positions
in metres and its own outward normals. Its 60 vertices and indices use the
same 48-byte layout as the boulders.

| Float offsets | Meaning |
| --- | --- |
| 0–2 | Position |
| 3–5 | Normal |
| 6–8 | Coordinates in the original parent volume |
| 9 | Ambient occlusion |
| 10 | Parent rock ID |
| 11 | Freshness from 0 to 1, −1 for loose gravel, −2 for a fresh clast |

## Scope and checks

This is a reduced model. The density and fracture coefficients are
estimates. The integrator samples individual grains and pores without
tracking every grain as a rigid body. Vesicles smaller than a triangle
affect local shading and material queries but may fall between vertices.
Only the two stored cavities track vented air. The radial surface has one
outer intersection per direction, so deep overhangs and through tunnels
are outside its scope. A rock stores at most 15 impacts. Replays use the
current generator, so the appearance of an older save can change.

Run `python3 tests/run_features.py` or build the focused CPU tests from
the repository root with a C++20 compiler.

```sh
for test in rock_aggregate fracture; do
  c++ -std=c++20 -O2 -I src -isystem third_party "tests/$test.cpp" \
    src/world/world.cpp src/world/rock_gen.cpp src/world/planet_stream.cpp \
    src/physics/engine/planet.cpp -pthread -o "/tmp/tideline-$test"
  "/tmp/tideline-$test"
done
```

The aggregate suite checks all four lithologies, interior occupancy, an
independent Cartesian mass estimate, bond strength, a rotated obstacle,
closed mesh edges, clast coordinates and contact properties. The existing
fracture suite checks trapped air, total mass, contacts, impact limits and
deterministic replay. For a visual inspection, approach a boulder and press
**M**. Debug views 22 and 23 expose cavity occlusion and bedding.
