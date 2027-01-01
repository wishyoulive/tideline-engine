# Contact with living and fallen trees

[WoodyContact](../src/physics/engine/woody_contact.cpp) answers sphere
queries against the current poses of coconut palms and coastal pines.
It uses the same world positions, rotations and end-to-end ring radii
as the [foliage mesh](../src/render/foliage_mesh.cpp). A stem or branch
needs at least one radius of 2 cm or more. Roots, leaves, grass, shrubs,
synthetic actors and distant stand instances have no collider here.

## Lifetime

Call `rebuild(foliage)` after computing the plants' world transforms.
Refresh on initialization, restore, area changes, promotion, growth,
bending, felling and separation. The snapshot owns its shape data and
can serve concurrent readers between rebuilds. It is derived from the
plants, so it needs no checkpoint fields.

A falling or dead trunk retains its posed collision shape. The
[fracture model](../src/physics/engine/foliage.cpp) leaves empty node
slots when a branch breaks away. Excluding `separated()` nodes lets
the released rigid branch move without colliding with its former pose.
A damaged joint that retains its mass still belongs to the tree.

## Query and response

Each segment is the convex hull of two endpoint balls. In metres,
with base `a`, unit axis `e`, length `L` and endpoint radii `r0` and
`r1`, the signed distance from a point `p` is

    min over 0 <= t <= L of |p - a - t e| - (r0 + t (r1 - r0) / L)

The solver finds the minimum analytically, including rounded ends,
straight capsules and the case where one ball contains the other.
On the axis a deterministic transverse direction resolves the
otherwise ambiguous normal. A spatial hierarchy encloses complete
trees, including leaning trunks and sideways boughs. Disjoint bounds
skip the enclosed subtree without a stack or query-time allocation.

`overlap(center, radius, hit)` returns the deepest positive penetration
and an outward unit normal. Equal depths prefer the earlier plant and
node in the source array. A miss leaves `hit` unchanged. Compare the
result against other obstacles in the scene before resolving the
contact. The wood identifier `WoodyContact::material` is -1 and must
be handled separately from terrain material indices.

The renderer rebuilds the index after plant steps, felling, successful
tool strikes and checkpoint restoration. Players and loose objects
share the deepest rock or wood contact. Wood uses its own restitution,
friction and timber impact sound. A carried object also checks the path
from the eye to the grip by advancing through successive clear spheres.
The live trees are kinematic obstacles. Loose bodies sample them at
120 Hz. Automatic fracture and impact torque on the tree remain open.

## Checks and cost

The [CPU regression](../tests/woody_contact.cpp) compares 740 probes
against numerical minimization over all segments. It also tests shared
rings, tilted and fallen poses, a strike on a generated pine, the
walker and simultaneous contacts of a clast and a detached organ.

On one i7-7700 core with GCC `-O2`, a local sample of 384 mature
trees contained 34,391 nodes and 8,183 colliders. The fixture alternated
palms and pines on a jittered 24 × 16 grid with 4 m spacing. Rebuilding
from existing poses took a median 0.61 ms over 101 warm runs. Batches
of 100,000 probes with radius 0.28 m and height 0.3–1.8 m took a median
17.35 ms across the 96 × 64 m area and 27.25 ms within 0.3 m of tree
anchors in each horizontal dimension. These timings isolate the query
and rebuild costs. Plant simulation and contact response cost extra.
