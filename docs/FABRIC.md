# Shelter sheets and deformable surfaces

In walk mode use `J` to build a [timber shelter](CAMP_FRAME.md) on a clear site.
The player receives protection only under intact panels above chest height.
Water loading changes the weight, sag and fibre reflectance. The same mesh
casts shadows, appears in the water reflection and passes through the
daylight shader. Press F1 to adjust `fabric.substeps` between 4 and 32.
A distant, intact roof in light wind can reduce the internal work while
retaining the same 120 Hz contact and damage clock.

Saves retain the wet mass, motion and individual seam damage. Checkpoints
predating the cloth simulation load with an intact sheet. Run
`python3 tests/shelter_visual.py --out build/shelter` after a Linux
build to compare six saved conditions. The test also checks a second
write after advancing each scene.


[Fabric](../src/physics/engine/fabric.h) simulates a rectangular sheet in
world metres. The roof spans the timber frame at a camp. A vertical test
against the moving triangles decides whether the player is under cover.
A torn or folded roof can expose part of the original footprint.

```cpp
tl::phys::Fabric sheet;
sheet.shelter({camp.x, camp.y, camp.z});
sheet.advance(elapsedSeconds, scene, windMetresPerSecond, rainKgPerSquareMetreSecond);
bool protectedFromRain = sheet.covered(x, chestY, z);
```

For other shapes, call `grid(origin, u, v, nx, ny, pins)`. The vectors
`u` and `v` span a rectangle. The front normal points along `v × u`.
Each axis supports 1–64 cells. The mask can attach any combination of
the four edges. Free vertices have position, velocity, normal, material
coordinates and retained water. Read both `nodes` and `indices` after
stepping because damage can split vertices. The index count stays fixed
at six per panel. `maxNodes()` bounds the vertex count even after every
panel separates.

## Dynamics

The 120 Hz tick uses eight smaller predictions by default. Each prediction
applies gravity, quadratic drag normal and tangent to the sheet, then one
sweep of compliant constraints using extended position-based dynamics.
For a link of stiffness `k` and substep `h`, the effective inverse mass
includes `1 / (k h²)`. The multiplier starts at zero on every new
prediction. Warp and weft stiffness scale with the tributary width
divided by the rest length. Both diagonals oppose shear. Second
differences along each weave direction oppose bending. The optional
last argument to `advance` selects 4–32 predictions. More predictions
help stiff sheets and fine grids. Each call processes up to 30 physical
ticks, preserves the fractional tick and reports overload in `dropped`.

Rain falls onto projected area. Retained rain adds mass and downward
momentum. Wind speeds evaporation. Immersed vertices saturate and respond
to the current. Contact tests use the walker capsule, the scene's sphere
overlap query and the local bed normal. An enclosing sphere rejects clear
paths before testing fast vertices against the rock mesh. Contact removes
inward speed and limits sliding friction by the normal impact.

A seam accumulates irreversible damage when the mean extension of its
four crossing half-strips exceeds the material threshold. The rate is
quadratic in excess relative strain. Failed seams stop welding their
corners and transmitting bending. Splitting a vertex preserves position,
velocity and absorbed water per unit area. Both pieces retain their share
of the rest area, so a rip conserves mass and momentum at separation.

`snapshot()` records mesh and material parameters, time remainder, damage,
positions, velocities and water. Initialize the same sheet before
`restore()`. The loader reconstructs connectivity and checks geometry,
counts, anchors, finite values and physically bounded state before
replacing the live sheet. A 10 × 10 shelter stores 1,056–3,009 doubles.

## Measured behaviour

Run [the fabric regression](../tests/fabric.cpp) on Linux with a C++20
compiler from the repository root.

```sh
c++ -O2 -std=c++20 -Isrc tests/fabric.cpp src/physics/engine/fabric.cpp \
    src/physics/engine/scene_motion.cpp src/physics/engine/rigid_dem.cpp -o /tmp/tideline-fabric
/tmp/tideline-fabric
```

| 10 × 10 shelter experiment | Result |
| --- | --- |
| Mean centre sag over seconds 7–10 at 8, 16 and 32 predictions per tick | 67.62, 64.43 and 63.46 mm |
| Same roof saturated, eight predictions | 78.34 mm |
| Steady wind along Z at +15 then −15 m/s | +129.5 then −142.3 mm from the initial centre |
| 80 m/s gust for two seconds | 54 seams failed, 121 vertices became 182, mass changed by less than 10⁻¹³ kg |

The tests also check free fall, momentum, elastic energy, a 10 m/s
impact on a thin triangle mesh, sloping ground, current, player contact,
save rejection and exact same-build replay after tearing.

## Limits

Material values are effective game parameters. The tests measure numerical
behaviour and internal consistency. They do not validate a specific textile
against a wind tunnel. The solver resolves panel seams, with no individual
threads or self-collision. Collision is sampled at vertices and uses at
most 48 intervals along a sweep. Sub-grid obstacles and very fast grazing
contacts can slip through. The walker, air and water provide one-way
forcing. Their states do not receive reaction impulses from the fabric.
Rain interception uses the local projected area and omits shadowing by
other folds. Evaporation does not exchange latent heat with the atmosphere.
