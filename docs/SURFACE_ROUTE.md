# Moving between planetary charts

[`surface_route.h`](../src/world/surface_route.h) converts a position and
orientation between metre-scale charts of the WGS84 ellipsoid. It uses the
same geocentric cube faces as the planet terrain. The drainage graph uses
authalic latitude for area accounting and has its own coarser cell IDs.

## Moving a camera

A `SurfaceFrame` stores the geodetic origin and the bearing of local +Z.
Bearings increase clockwise from north. In the [coastal chart](PLANET_STREAM.md),
+Z points inland and +X is 90° clockwise from it. Yaw zero faces −Z. A
camera at the origin looks along bearing `zBearingDeg + 180 - yawDeg`.

1. Apply the controller displacement in local metres. Use `surfaceMove`
   to evaluate where that offset lands on the ellipsoid. A move follows
   one geodesic. For a path with turns, apply successive moves to their
   preceding endpoints.
2. Use `surfaceRegion` at the endpoint to find the canonical owner. Use
   `surfaceFrame` to reconstruct its fixed origin and axes from its ID.
3. Pass the old and new frames, position and yaw to `surfaceRebase`.
   It preserves the point and the world-space view direction. Apply the
   same orientation change to any horizontal velocity carried across the
   transition. Ground height and vertical motion belong to the terrain
   and contact solver.

Direct travel accepts a geographic bearing in degrees and a signed
distance of up to 10 billion metres per call. Negative values trace the
same geodesic backwards, including beyond the first pole or full turn.
The axis stays at a fixed angle to the geodesic tangent. This gives
parallel transport along each segment. A closed loop can rotate the
transported axis even when its endpoint returns to the original cell.

`surfaceLeg` measures a shortest surface path between two endpoints.
`surfaceInterpolate` follows that path at a fraction in [0, 1] and
linearly interpolates height. `surfaceLocal` uses the shortest leg, so
an offset that circles the planet cannot be recovered from its endpoint
alone. At antipodes multiple shortest paths may exist. Choose an initial
bearing with `surfaceTravel` when the path through a specific hemisphere
matters. Longitude at a pole labels the tangent frame. Two labels can
describe the same point with different numerical headings.

Coordinates must be finite, with latitude in [−90, 90] and longitude
in [−180, 180]. Invalid region lookups return zero. Other calls return
false on invalid input and leave the output arguments untouched.

## Persistent region identity

Each face has `N = 2^17` cells along each direction. The packed signed
64-bit key is `2^40 + (face * N + iy) * N + ix`. The six faces occupy
one contiguous range separate from the signed coastal strip numbers.
The key is a reversible address within a given planet seed. It does
not contain a route index, player yaw or arrival history.

The largest absolute component of the geocentric unit ray selects the
face. Edge ties prefer X, then Y, then Z. On each face an exact interior
boundary belongs to the higher-index cell. Snapping at a fraction of a
micrometre suppresses floating-point noise at shared boundaries. The
two labels of the antimeridian select the same cells, as do all longitude
labels for each pole.

The cell centre is the ray through the midpoint of the cube patch.
Differentiating its ellipsoid intersection along increasing face `t`
defines local +Z. The basis can rotate at a face boundary. Rebasing
accounts for that rotation by comparing both axes at the same physical
point. Returning to an existing cell reconstructs its original chart
even after a trip across several faces.

The map from a face to a point on the ellipsoid scales the ray's vertical
component by `1/(1−f)`, normalizes the stretched ray and scales the unit
vector by the three ellipsoid radii. The stretched ray always has length
at least one. The largest possible metric scale is therefore bounded by
`a/(1−f)`. A half diagonal on the cube spans `sqrt(2)/N` and an edge
spans `2/N`. These give upper bounds of 69.050 m from centre to corner
and 97.651 m along either edge. The public constants round those bounds
up to **70 m** and **98 m**. A streaming window can keep a larger
recentring threshold to avoid repeatedly loading cells at an edge.

## Numerical method and checks

On the auxiliary sphere let `s` be angular distance, `t` the sine of
reduced latitude and `D = (1−f) sqrt(1 + e′² t²)`. Ground distance per
radian is `a D`. The longitude correction uses `(1−D)/(1−t²)` times
the conserved equatorial azimuth sine. Integrating powers through
`t^12` keeps the correction finite at a pole. Newton iteration recovers
the angular distance for direct travel. The inverse brackets the initial
heading on the shortest branch of the auxiliary sphere. This matters
near antipodes, where matching the final coordinates alone can still
select a longer geodesic.

Run the CPU suite from the repository root.

```sh
python3 tests/run_features.py --jobs 1 surface_route
```

The fixed reference values in [the test](../tests/surface_route.cpp)
were calculated using PROJ's `geod` with `+ellps=WGS84`. The test has
no runtime dependency on PROJ. It checks signed distances, interpolation,
returns to the same pole under different longitudes, rotation around a
closed triangle, region corners and 3,000 camera rebases. It requires
sub-micrometre position agreement for the rebases and a forward-vector
error below `1e-10`. These tolerances measure double-precision coordinate
conversion. Renderer precision, terrain sampling, physics state migration
and loading latency are separate concerns.
