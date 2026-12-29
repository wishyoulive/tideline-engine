# Terrain across freely oriented surface windows

[`surfaceRelief`](../src/world/surface_relief.h) fills a grid of heights in
metres above the seeded planet's sea level. Use the same planet and world
seed for every [surface frame](SURFACE_ROUTE.md) on a route. The function
samples every metre from the supplied first cell centre. X varies fastest.
For a centred 1024 × 1024 grid, the first centre is (−511.5, −511.5).
Each dimension can span 1 to 2048 samples, with all coordinates in
[−2048, 2048] m. Invalid requests leave the previous heights intact.

## Reconstructing the surface

The grid follows the ellipsoid using the local east and north axes and
the second-order normal curvature of the geodesic. Frame altitude has
no effect on ground height. Each point maps to overlapping Cartesian
charts fixed to the planet. Their weights depend on the point's Earth
coordinates, so a rotation, resize or change of region preserves the
same underlying field. There is no longitude seam.

* The 192 m chart lattice samples the planet's elevation model. Centred
  differences projected onto the ellipsoid tangent plane give local grade.
* A 1536 m lattice tracks soil texture, soil depth, temperature and
  tectonic convergence. Precipitation influences relief through soil
  formation. These fields shape the foreshore and the roughness of hills.
* Near the coast, elevation divided by grade estimates signed distance
  from the shoreline. A 0.002 grade floor keeps near-flat shelves stable.
  A bounded correction steepens shallow beaches and softens steep banks,
  fading with distance from sea level.
* Three bands of seeded detail use Cartesian coordinates in metres. The
  algorithm reconstructs the combined field at 8 m chart spacing, then
  reuses a bicubic polynomial per square for the metre grid. Sparse
  samples outside the requested crop provide the boundary tangents.

The local weathering and beach response are procedural approximations.
The zero contour can move locally. The returned bed describes initial
terrain. Any later excavation, erosion or sediment transport belongs to
the evolving scene state.

## Verification

[`tests/surface_relief.cpp`](../tests/surface_relief.cpp) checks repeatability,
cropping, the antimeridian, both poles, a three-chart corner, the edge
of a blend, the sea-level datum and sensitivity to climate and soil.
In a Linux x86-64 run with seed 1337, 2592 comparisons of rotated
windows showed 0.83 mm RMS and 6.24 mm peak height difference after
bilinear sampling on the second metre grid. Sixteen separate comparisons
at outer offsets gave less than 3 µm difference when queried directly.
Single-precision heights can differ by about 0.5 mm in deep ocean.
The test prints generation time for a full 1024 × 1024 coastal window.
Timing varies with the number of overlapping charts.
