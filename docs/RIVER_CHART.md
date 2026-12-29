# River mouths in streamed sectors

The optional river chart connects a [planetary catchment](DRAINAGE.md) to a
[coastal window](PLANET_STREAM.md). The ordinary four-argument
`World::generatePlanet` still uses its geodesic beach search. Pass a fifth
argument of `true` for a river mouth.

```cpp
tl::World world;
if (world.generatePlanet(1337, 19.5, -154.9, 0, true)) {
    const auto& river = world.site.river;
    double visible = river.fluxM3s(-128, 128);
    // Integrate over one 2 m cell on the inland boundary for 0.1 seconds.
    double volume = river.fluxM3s(0, 2) * 0.1;
}
```

## Playing a river chart

```sh
build/tideline --seed 1337 --river 19.5 -154.9 --preset 2 --width 1280 --height 720 --warmup 90 --shot mouth.png --save river.sav
build/tideline --load river.sav --bench 60 --exec "set swash.runoff 1.5" --shot flood.png
```

Choose upstream flow in the settings or set `swash.runoff` between 0
(closed) and 2 (double mean discharge). This changes the incoming flux and
velocity. It leaves existing water in place. The default beach initial
condition sets a current that bends with the channel and tapers into the sea.
The dry, bowl and channel laboratory presets retain their own boundaries.
Version 11 saves retain the chart choice and flow control. Older planet saves
still load into the original beach search.

## Finding a mouth

The requested latitude and longitude guide a search for the nearest refined
outlet wide enough to resolve on four 2 m hydrology cells. The search starts
with the nearest interpolated outlet. A spherical chord bound excludes reaches
too far away to beat the current candidate. The remaining crossings are bisected
on the original terrain. Ranking uses distance on the WGS84 authalic sphere.
A request in the interior or near ice-covered coasts can move a long way to
reach a flowing river.

`world.latitude` and `world.longitude` preserve the request for a revisit.
`world.site.river.mouthLat` and `mouthLon` locate the crossing.
`world.site.coastLat` and `coastLon` describe the current sector centre along
the shoreline tangent. The initial window places one bank within view when
the channel would otherwise fill the screen. Large rivers retain their full
width. Adjacent sectors move the origin by 128 m.

Examples on procedural seed 1337 use the default 32-cell face resolution.

| Requested latitude, longitude | Width | Maximum depth | Total flow | Flow in sector 0 |
| --- | ---: | ---: | ---: | ---: |
| 18.053833, 43.593750 | 9.62 m | 0.51 m | 1.786 m³/s | 1.786 m³/s |
| 19.5, −154.9 | 159.24 m | 4.53 m | 489.17 m³/s | 489.17 m³/s |
| −88, −179 | 147.14 m | 4.26 m | 417.64 m³/s | 416.81 m³/s |
| −54.944699, −177.806503 | 1,656.97 m | 28.17 m | 52,961.73 m³/s | 1,708.82 m³/s |

## Channel geometry

Mean flow Q in m³/s comes from the graph's upstream rainfall, evapotranspiration,
frozen storage and lake balance. The [mean-flow hydraulic geometry
relations](https://www.mdpi.com/2072-4292/12/17/2693) give an estimated
water-surface width W = 7.2 √Q and mean depth D = 0.27 Q^0.39 in metres.
These are empirical estimates with substantial site-to-site variation.
`RiverChart::depthM` is the central depth H = 1.5 D of a parabola with
cross-sectional area A = W D.

The slope follows from [Manning's equation](https://pubs.usgs.gov/wsp/2339/report.pdf)
using the parabolic wetted perimeter, mean normal velocity Q/A and an assumed
roughness n of 0.030 s/m^(1/3). This sets the bed grade for the local reach.
The [observed meander spacing](https://dec.vermont.gov/sites/dec/files/wsm/rivers/docs/assessment-protocol-appendices/H-Appendix-H-04-Meander-Geometry.pdf#page=2)
motivates a wavelength of 12 widths. Bend amplitude of 0.4 widths, a ten-degree
seaward flare, valley sides approaching 2 horizontal to 1 vertical and the bar
shape are procedural choices. The outer bend deepens while the inner bend
shallows by an equal cross-sectional area. This skew vanishes at the inlet.

The bed is cut on the 1 m height map after blending the 4 m erosion strips.
The river centre, bank cuts, rock exclusion and material variation stay in
fixed alongshore coordinates when a sector loads. Boulder offsets use the
height-map interpolator's 1/16,384 m precision so a sector translation preserves
their exact locations. The offshore bed retains deeper shelf water.
`shoreZ` describes the reference beach line. Use
`river.centerX(z)`, `river.widthAt(z)` and the terrain height to locate a
meandering bank.

## Freshwater boundary

`world.riverMode()` remains true for every sector of a river chart.
`sourceZ` is the inland edge of the grid, 88 m. `sourceX` is the local centre
at that edge. The local x coordinates shift with the sector. Read them again after
each `loadSector`. A chart outside the river's extent has zero visible source.
Ordinary beaches return zero flux and an outlet of −1.

For u = 2 (x − sourceX) / W, depth is H (1 − u²) inside |u| < 1 and zero
outside. `depthAt(x)` samples this profile. `fluxM2s(x)` returns discharge
per metre. For a control face [x0, x1], use the exact integral
`fluxM3s(x0, x1)`. It clips to both banks, then evaluates the antiderivative
Q (3u − u³) / 4. Adjacent faces sum to the same flow on the 2 m, 2/3 m
and 0.25 m grids. The water solver applies the source once. It is excluded
from local rainfall and sheet runoff. The pressure term uses local water
depth at the boundary. Incoming fluid has no suspended sediment or pre-existing
bubbles. Faces outside the banks are impermeable. They exchange pressure
with the wall while carrying zero mass and tangential momentum.

The inflow velocity components in (x, z) are
(−sourceDxDz × velocityMps, −velocityMps). The geometric inlet prescribes an
annual mean freshwater boundary. The local solver evolves stage and
sediment under the incoming current and tide. The optical seawater model
still uses a shared salinity parameter. This chart resolves the
last reach of a synthetic basin and cannot recover sub-grid tributaries or
event timing from the coarse global graph.

## Verification

```sh
g++ -std=c++20 -O2 -Isrc tests/river_chart.cpp src/world/world.cpp \
    src/world/rock_gen.cpp src/world/planet_stream.cpp src/world/drainage.cpp \
    src/physics/engine/planet.cpp -o /tmp/tideline-river-chart
/tmp/tideline-river-chart
```

The regression compares all overlapping heights, reference shoreline samples,
boulders in the shared water grid and material texels across adjacent sectors.
It checks direct revisits, a narrow channel, a polar outlet, a river wider
than the height map, zero inflow outside the river and ordinary coast generation.
It also compares each face rate against the [solver inlet](../src/sim/river.h)
and verifies the initial centreline depth and momentum.
Optimized runs on the development CPU took 0.9–1.2 s to open the first
chart, 0.5–0.6 s to regenerate with the cached graph and 0.24–0.32 s to shift one sector.
Those measurements include the complete terrain and material build.

Run `python3 tests/river_flow.py` after a Linux build to compare open and
closed boundaries from identical saved states on both backends. The test
also compares a split run byte for byte with 12 uninterrupted steps.
