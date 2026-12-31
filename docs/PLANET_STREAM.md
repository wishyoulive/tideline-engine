# Exploring a procedural coast

Run `build/tideline.exe --seed 1337 --planet 19.5 -154.9`. The coordinates in degrees
start a coast search on the generated planet. They do not select Earth imagery.
The engine traces 24 geodesic bearings from that point, selects the shortest
sampled route to a sea-level crossing and bisects it. The log reports the actual
site, annual climate, soil and gravity.

Move sideways along the coast. Beyond 96 m in either direction the active origin
advances 128 m. The terrain and rock geometry use global alongshore coordinates.
The engine retains nine overlapping strips of drainage and elevation data, so a
single crossing needs one new strip. Each strip samples plate convergence,
continental elevation, climate and soil. A local 4 m grid resolves drainage,
stream-power incision and hillslope relaxation. Smooth blending between adjacent
grids and 1 m detail produce identical overlapping heights, independent of
load order. The existing renderer, collision queries and swash solver use that
heightfield. Temperature and rainfall influence vegetation placement.

The local chart follows the initial coastline tangent on the ellipsoid. It is a
coastal approximation with procedural near-shore relief and cross-shore curvature.
Use [river charts](RIVER_CHART.md) with `--river LAT LON` to start at an
outlet on the [global drainage graph](DRAINAGE.md). Ordinary `--planet`
starts at the nearest sampled shore. Recentring synchronously refreshes
the rock BVH, plants, material texture, particles and local water state. It can
pause briefly. [Checkpoints](PHYSICS_REBUILD.md) retain edits, footprints, crabs, local
water and salt stores, shelters, fires and harvested objects by sector.
Carried and stowed objects travel with the player. The old plant stays harvested.
The archive stores evolving water, atmosphere, plant tissues, mineral chemistry
and solver clocks. Time for each archived window pauses until it is restored.
Each sector records changes in its own local coordinates, so an edit near an
overlapping edge may only appear when that sector is resident. The
[region cache](REGION_CACHE.md) keeps the active sector and three recent
sectors in memory. Older snapshots move to temporary storage and are included
in the same save file. Long trips require room on disk for both.

### Linux verification

Use the following commands from the repository root. Run the second test after
a Linux headless build. Vulkan validation is enabled when installed.

```sh
c++ -std=c++20 -O2 -Isrc tests/planet_stream.cpp src/world/world.cpp src/world/rock_gen.cpp src/world/planet_stream.cpp src/world/drainage.cpp src/physics/engine/planet.cpp -o build/planet_stream
build/planet_stream
c++ -std=c++20 -O2 -DTL_HEADLESS -Isrc -isystem third_party tests/planet_window.cpp $(find build/obj -name '*.o' ! -name src_main.cpp.o) -ldl -pthread -o build/planet_window
build/planet_window
```
