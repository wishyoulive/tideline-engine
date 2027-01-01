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
texel pitch. In a 960 × 540 capture of the pine view, culling reduced
the stand from 809,214 to 233,492 triangles without changing a pixel.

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

For the pine camera above, the initial 296 plants occupied 1,156,553
vertices. On an i7-7700 and RX 640 the median time to regenerate and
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
The outermost points match the nominal stand dimensions. Instance scaling
uses the tree's height for Y and its radius for both horizontal axes.
Normals need the inverse scales followed by renormalization.

| Species | Height | Radius | Level 0 triangles | Level 1 | Level 2 | Level 3 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Coastal pine | 6.13 m | 2.16 m | 3,076–3,192 | 464–480 | 92–94 | 20 |
| Coconut palm | 8 m | 4.5 m | 2,940–3,450 | 380–440 | 76–88 | 20 |

The complete library has 31,920 vertices and 29,704 triangles. The
48-byte vertices and 32-bit indices occupy 1,888,608 bytes before buffer
allocation overhead. Instance data is separate.

## Crown structure

The [living plant model](../src/physics/engine/foliage.cpp) supplies the
architectural reference. These meshes approximate mature plants. They
carry no growth, breakage, fruit, collision or physiological state.

* Pine has seven staggered whorls of three or four tapering boughs. A
  central leader rises above them. Close views include bent woody branches
  with twenty short shoots per bough. At the next level, six groups of
  needles attach to the main folded spray. Level 2 keeps the whorls, and
  the smallest silhouette uses three irregular tiers.
* Palm has 16–19 fronds arranged by the golden angle. Each follows a
  twisting axis sampled at equal arc-length intervals. Older fronds bend
  down and can have shortened groups of leaflets. Close geometry shares
  vertices between the central rib and fourteen pairs of tapered leaflet
  groups. Coarser levels use folded sections on the same curve. The last
  level keeps fourteen differently oriented triangles spanning young
  upright spears and mature hanging fronds.

Both species use a leaning trunk with a flared collar. Separate random
streams for fine detail preserve branch and frond placement when the
resolution changes. The coarsest meshes are intended for small projected
crowns and look angular when magnified.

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
python3 tests/run_features.py --jobs 1 forest_mesh
```

The [CPU test](../tests/forest_mesh.cpp) checks repeatability, per-level
budgets, dimensions, unit normals, winding, UV area, valid indices, wind
weights and connected palm fronds. It rasterizes 1,024 orthographic masks
at 96 × 96 pixels across sixteen headings and two elevations. It compares
the projected area with level 0 and measures intersection over union
between adjacent levels. These checks isolate geometry. Lighting, motion,
cutout filtering and frame time need separate renderer checks.
