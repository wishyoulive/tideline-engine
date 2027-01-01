# Instanced forest geometry

The [mesh builder](../src/render/forest_mesh.cpp) generates four crown
variants for each of two species. Each variant has four resolutions. The
renderer uploads all 32 indexed meshes once and reuses them at
every matching [stand site](../src/world/forest_stand.h).

## Visiting a forest

```sh
build/tideline --seed 1337 --surface 45 -30 --camera -7.91358 246.40651 -24.20288 51.31125 -6 --exec "set sun.elevation 26"
build/tideline --seed 1337 --surface 0 -15 --preset 1 --exec "set sun.elevation 26"
```

The first chart has 15,107 additional pine sites. The second has 10,615
palm sites. Surface water, soil, slope, summer temperature and nearby
roots determine placement. A site and its heading come from its position
on the planet. Wind bends the crown and leaf tips in the mirror, main and
shadow passes. Snow, rain, seed and available moisture affect colour.

The viewer culls 32 m tiles before individual crowns. The projected height
thresholds are 78, 35 and 15 pixels. Hysteresis limits switching near a
threshold. The mirror uses its own projection and the sun uses shadow
texel pitch.

`foliage.forestRange` controls the horizontal display radius, up to 500 m.
At `ecology.treeRadius` (14 m by default) nearby roots enter the cellular
simulation until `ecology.plantLimit` is reached. They retain their seed,
age, species and position. Their detailed geometry comes from living
tissue and can change silhouette during the switch. Once activated they
consume a regional plant slot even after the player walks away. A saved
plant, including a cut trunk, suppresses its original instance on return.
Further sites remain visual when the plant budget is full.

Run `tests/forest_scene.cpp` via `tests/run_water_contact.py` to check
growth, cutting, range controls and a return trip across the ocean.

## Mesh construction

When a new tree enters the living canopy, unchanged organs keep their
vertex records. A comparison of the exact generation inputs determines
which records remain valid. The renderer copies their index spans on the
GPU in spatial order and recomputes bounds and tube transforms. Acoustic
geometry uses 16,384-vertex pages so adding a tree rarely moves existing
data. An edit to the first plant can still require a full rebuild.

In the original upload benchmark the 296 plants at the pine camera
occupied 1,156,553 vertices. On an i7-7700 and RX 640 the median time to regenerate and
upload the mesh over 15 single-tree additions changed from 110.99 ms to
6.19 ms with acoustic geometry enabled and from 96.69 ms to 3.55 ms
without it. Peak process memory in the first test fell from 365 to
235 MiB. These timings exclude initial growth and the rest of the frame.
Across 88 additions to the 384-plant limit, the median was 7.08 ms, the
95th percentile 11.02 ms and the maximum 13.76 ms.

The comparison checked 50 complete vertex and index buffer readbacks
across 25 states, 30,312 acoustic rays, growth, changed root attachments,
organ removal, construction, held items and checkpoint replay.

```cpp
auto palm = tl::buildForestTree(true, 2, 0);
auto distantPine = tl::buildForestTree(false, 0, 3);
```

The second argument wraps modulo four and the last is capped at three.
Local positions are metres, with Y up and the root centred at the origin.
The outermost points match the nominal stand dimensions. Each instance
scales the horizontal axes by its crown radius. Its vertical scale places
the tip at the surveyed height and embeds the base 18 cm for pine or
21 cm for palm, scaled by local radius. This approximates the living
root collar on slopes. Promotion uses the original root position.
Normals need the inverse scales followed by renormalization.

| Species | Height | Radius | Level 0 triangles | Level 1 | Level 2 | Level 3 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Coastal pine | 6.13 m | 2.16 m | 2,556–2,652 | 454–470 | 92–94 | 20 |
| Coconut palm | 8 m | 4.5 m | 2,516–2,954 | 370–430 | 76–88 | 20 |

The complete library has 28,938 vertices and 25,664 triangles. The
48-byte vertices and 32-bit indices occupy 1,696,992 bytes before buffer
allocation overhead. Instance data is separate.

## Crown structure

The [living plant model](../src/physics/engine/foliage.cpp) supplies the
architectural reference. These meshes approximate mature plants. They
carry no growth, breakage, fruit, collision or physiological state.

* Pine has seven staggered whorls of three or four tapering boughs. A
  central leader rises above them. Close views include bent woody branches
  with twenty short shoots per bough. Seven peripheral sprays use two
  triangles each and the other thirteen retain a folded profile. At the
  next level, six sprays retain their original direction and roll on a
  simplified central axis. Level 2 keeps the whorls, and
  the smallest silhouette uses three irregular tiers.
* Palm has 16–19 fronds arranged by the golden angle. Each follows a
  twisting axis sampled at equal arc-length intervals. Older fronds bend
  down and can have shortened groups of leaflets. Close geometry shares
  vertices between the central rib and fourteen pairs of tapered leaflet
  groups. A single shoulder replaces the second fold on the six narrow
  groups nearest the root and tip. Coarser levels use folded sections on the same curve. The last
  level keeps fourteen differently oriented triangles spanning young
  upright spears and mature hanging fronds.

Both species use a leaning trunk with a flared collar. Separate random
streams for fine detail preserve branch and frond placement when the
resolution changes. The coarsest meshes are intended for small projected
crowns and look angular when magnified.

## From an instance to a living tree

The [shared profile](../src/physics/engine/tree_form.h) sets the seed's
height and width, the direction of stem lean and the first bough or
frond angle. Age and soil moisture affect the dimensions. A mature tree
fits its own number of internodes to that axis. The tissue solver uses
the resulting wood volumes for stiffness, strength and mass. Trunk and
branch collisions follow those same joints as they bend or separate.

On live pines the lower whorls spread laterally, the shorter upper boughs
turn up and the first needle cluster on each top bough forms the leader.
Each spray has a main twig and two lateral shoots. Pairs and triplets of
needles share a base. The 26 tips and three woody strips take 58 vertices
and 32 triangles. Each foliage triangle represents a group of needles.
The live shader cuts narrow slots along each margin in colour and
shadow passes. The slots fade out below the pixel resolution.

The palm's youngest fronds rise from the swollen crown. The older fronds
start lower, curve under their own weight and carry the longest leaflets
near the shoulder. Each live frond uses 12 midrib segments and up to 42
leaflets per side, or 444 triangles. The plant's height estimate follows
the curve so a long horizontal frond does not artificially raise its
canopy above a neighbouring tree.

The initial fit preserves organ order and seed draws. Saved living trees
retain their archived skeleton and reserves. Existing roots and fruits
stay at their recorded positions. Individual sprays and frond counts
can still differ from the four instanced variants. Detached or damaged
plants keep the state of their living model.

## Shader inputs

The [vertex declaration](../src/render/forest_mesh.h) contains position,
unit normal, two UV coordinates and four scalar attributes.

| Attribute | Meaning |
| --- | --- |
| `kind` | 0 for wood, 1 for a pine spray, 2 for a palm frond |
| `shade` | Local ambient visibility from 0 to 1 |
| `flex` | Local wind weight, independent of the whole tree's sway |
| `seed` | Phase from 0 to 1, constant within each triangle |

Wood wraps U around the trunk or branch with V following its length in
nominal metres. On foliage U spans the blade with the central rib at 0.5,
and V follows the base toward the tip. Render both faces. Geometry supplies
the taper and larger gaps. The [shader](../shaders/forest.slang) resolves
finer splits using the same UVs in the colour and shadow passes. A palm
leaflet slopes along `34 v − 1.6 abs(2 u − 1)`. The central strip remains
intact. High-frequency gaps fade with the projected size of the pattern.

## Verification

```sh
python3 tests/run_features.py --jobs 1 forest_mesh tree_form forest_view canopy_mesh
```

The [CPU test](../tests/forest_mesh.cpp) checks repeatability, per-level
budgets, dimensions, unit normals, winding, UV area, valid indices, wind
weights and connected palm fronds. It rasterizes 1,024 orthographic masks
at 96 × 96 pixels across sixteen headings and two elevations. It compares
the projected area with level 0 and measures intersection over union
between adjacent levels. These checks isolate geometry. Lighting, motion,
cutout filtering and frame time need separate renderer checks.

The [promotion test](../tests/tree_form.cpp) transforms each live blade
by its actual joint pose and compares 384 foliage-only masks with the
corresponding detailed instances. It checks tip height, connected joints,
wood contact, the live geometry budget and byte-exact plant save replay.
