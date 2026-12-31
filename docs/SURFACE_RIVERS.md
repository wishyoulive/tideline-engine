# Rivers in surface charts

`SurfaceRivers` reconstructs inland channels from the seeded planet's mean annual drainage.
It supplies an elevation profile, a terrain cut, mesh sections and a current field for one
local tangent frame. The coastal estuary solver has its own open boundary in `--river` mode.

## Sampling

Build the river data in the same frame used for surface relief. Apply the cut once to the
original one-metre elevation grid before placing rocks or vegetation.

```cpp
tl::SurfaceRivers rivers;
if (!rivers.build(planet, frame)) return false;
if (!rivers.carve(-511.5, -511.5, 1024, 1024, heights)) return false;
auto water = rivers.sample(x, z);
```

The default chart spans ±512 m. `build` accepts a custom half extent up to 2,048 m.
A valid chart can contain no reaches. For a wet sample, the mean water level in metres
above sea level is `water.stageM`, the bed is `water.stageM - water.depthM` and the local
horizontal current in metres per second is `water.velocityMps * (water.dirX, water.dirZ)`.
Dry points in the bank have zero depth and velocity. `cell == -1` denotes a point beyond the
sampled reach and its near bank.

Every strip in `rivers.strips()` lists successive cross sections. For each point, connect
`point.edge(-1)` and `point.edge(+1)` at `point.stageM`. The offset sign follows the geographic
left and right banks when looking downstream. Section lines stay parallel to prevent folded
triangles around bends. Their projected distance normal to flow is the physical width.
The strips include a grading margin outside the chart. Clip to the local terrain and handle
overlap at confluences. The point sampler chooses the higher water surface on overlap and the
deeper channel in a tie.

## Where to inspect the geometry

All positions use seed 1337. Each position is 7.5 m beyond the right bank. The bearing
is clockwise from true north. The camera examples look 28° toward the channel from
downstream. A point 20 m ahead in each view falls inside the water.

| Cell | Latitude | Longitude | Width | Stage | Bearing |
| --- | ---: | ---: | ---: | ---: | ---: |
| 197 | 27.51422482502 | −27.49544837798 | 24.44 m | 20.63 m | 317.01° |
| 156 | −30.64177958720 | −33.13541777042 | 72.34 m | 49.54 m | 292.63° |
| 85 | −11.72275642933 | −37.96850692575 | 99.62 m | 1,879.24 m | 1.73° |
| 104 | 18.25735918182 | −35.15612121837 | 14.86 m | 109.08 m | 8.00° |

```text
--seed 1337 --surface 27.51422482502 -27.49544837798 --camera -15.437 23.557 20.084 -32.462 -9
--seed 1337 --surface -30.64177958720 -33.13541777042 --camera -8.890 51.878 19.861 23.685 -9
--seed 1337 --surface -11.72275642933 -37.96850692575 --camera -0.235 1881.404 9.016 -54.772 -9
--seed 1337 --surface 18.25735918182 -35.15612121837 --camera -0.689 112.002 4.050 -82.365 -9
```

## Model and limits

* The 32 × 32 cells per cube face form a coarse drainage graph. Each reach follows the
  equal-area sphere arc to its receiver. The longitudinal stage is a downhill least-squares
  fit to terrain sampled at intervals up to 1,024 m. Junction levels share the graph's spill
  elevation. The first resolved ocean crossing truncates a reach even when both nodes are on
  land. A coarse basin can therefore include upstream runoff that would drain into an
  intervening bay at finer resolution.
* Width and centre depth follow the hydraulic geometry used for estuaries. Only nominal widths
  of at least 8 m are resolved. Two wavelengths of meanders share the global station coordinate
  and fade into each graph node. An asymmetric parabolic bed shifts the deep current toward
  the outer bank. Its area is two thirds of width times centre depth. Interpolating area
  preserves the specified discharge between section vertices.
* Carving grades the banks to meet existing terrain and leaves every original ocean cell
  unchanged. At the coarse land boundary the geometric sample should be masked against
  the original sea. The terrain fit can grade both cuts and embankments, particularly
  around filled depressions. It does not route a new runoff event, simulate tides or
  solve floodplain storage. Rounded caps beyond the measured reach close the geometry
  at springs and junctions.
* `tests/surface_river.cpp` integrates cross sections, compares rotated chart overlaps across
  the date line, checks polar reaches, junctions, outlet elevations, crop equivalence and
  preservation of existing sea cells.
