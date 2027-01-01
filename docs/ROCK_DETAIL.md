# Boulder surface detail

## Reproduce the camera

The Golden shore image in the README uses **seed 1729**. Run the check from
the repository root after building the headless executable.

```sh
python3 tests/rock_detail.py --output shots/rock-detail
```

Use `--exe PATH` to check another executable. Omitting `--output` puts
the captures in a temporary directory. The test uses the Vulkan renderer
and the PNG reader from `tests/run_swash_tests.py`.

## Geometry audit

The large foreground rock is granite with material seed 861022. Its
undamaged mesh has 2,562 shared vertices and 5,120 outward-facing triangles
(four icosphere subdivisions). Summing the unnormalised incident face
normals gives area-weighted vertex normals. A mesh check found unit lengths
within 2e-7 and vertex ambient occlusion from 0.84 to 1.00. The three
components of the last attribute are AO, parent rock index and exposure
flag. The shader uses the same record and coordinate frame as the fracture
code. The two stored cavities sit inside an intact body. They affect the
surface when damage exposes a cavity wall.

The visible loss was at scales below the mesh. In this granite the median
grain is 2.57 mm across and a cluster spans 31.3 mm. At the shore camera a
pixel can cover several grains, especially on slopes. The old material
filtered away its 18 mm pits and grains while the next larger relief was
still broad and shallow. A uniform darkening of the tabulated albedo and
a missing dry-sky reflection made the remaining features faint in shade.

## Material response

The filtered height bands use the parent material coordinates in metres.
The broad band spans several clusters, including the spaces between pits.
A smooth interpolation of seeded lattice values yields both the height and
its exact slope. Multiplying the pitch by a dimensionless relief scale
converts the height to metres. The pitch cancels in its derivative, so
the same scale multiplies the slope. Each band fades with its projected
pixel footprint. The shader combines the slopes with the existing joint,
bed and mineral contact gradients on the actual triangle.

The tabulated rock type still sets the mineral mix, porosity, grain size,
cement fraction, bedding and wet darkening. A freshly broken face has less
weathering. The existing shore state, capillary drainage and halite
equilibrium continue to control wetness and salt. This is optical relief.
The collision mesh, water obstacle, shadow geometry and fracture energy
are unchanged.

## What the test measures

The test fixes resolution, disables film grain and samples rectangles inside
the stone, away from the silhouette, grass, waterline and solar glare. It
averages display luma in 4×4 blocks before measuring the mean absolute
difference between adjacent blocks in both directions. This reduces the
influence of dither and isolated highlights. To check surface orientation
independently of the pigment, two close views share a camera and a clear sky
but change the sun azimuth from 118° to −140°. The same metric is applied
to the per-pixel response `100 × (A − B) / (A + B + 10)`, where A and B
are 8-bit luma. The denominator limits amplification in dark pixels.

On Intel HD 630, the headless captures gave the following results.

| Measurement | Before | After |
| --- | ---: | ---: |
| Shore, 1280×720 | 0.79 | 2.49 |
| Backlit close view, 960×540 | 1.31 | 3.29 |
| Sunlit close view, 960×540 | 5.59 | 8.51 |
| Response to relighting | 3.43 | 7.03 |

The bounds allow variation across drivers and catch both a flat return and
excessive contrast. For manual inspection, `debug.view 22` shows surface AO,
cavity AO and porosity. View 23 shows bed tint, layer coordinate and material.
