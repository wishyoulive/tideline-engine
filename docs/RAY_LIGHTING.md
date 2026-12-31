# Ray-traced terrain lighting

Open **F1 → Graphics → Ray-traced terrain lighting**, or enter
`set render.rayTracing 1` in the console. The same command works before
a capture, for example

```bash
build/tideline --resolution 720p --preset 1 --seed 1337 --warmup 8 \
  --shot shots/contacts.png --exec "set render.rayTracing 1"
```

The default is off. On supported devices, the terrain shader casts a
five-metre ray toward the light and four short sky-visibility rays per
nearby receiver. The sky samples darken sand in sheltered locations such
as the underside of an overhang. The light ray fills gaps in the cached
shadow maps. The two shadow estimates use their darker result to avoid
counting opaque blockers twice. The fade starts at 10 m and ends at 14 m
from the camera. The distant landscape, water, vegetation and reflection
passes continue to use the existing raster lighting. This is a local
visibility calculation. It does not trace indirect bounces.

## Resources and updates

The window negotiates Vulkan buffer addresses, acceleration structures and
`VK_KHR_ray_query` at initialization to support live toggling. Headless
renders negotiate those capabilities only on request. Both the ray shader
pipeline and its descriptor set are separate from the raster pipeline.
Turning the option off releases the local geometry and pipeline.

The scene contains the finest terrain triangles, the visible boulders
and gravel, and the current rigid fragment poses. Footprints and changing
sediment displace the drawn surface. A query originates above the higher
of that surface and the underlying base triangle to limit self-shadowing.
The terrain mesh stays at its finest spacing near traced receivers. The
structure covers a 48 m square, leaving 5 m of camera movement before
recentering. It is rebuilt synchronously after edits or travel. Continuous
motion of debris temporarily returns the viewer to raster lighting until
geometry settles. A rebuild can cause a frame-time spike.

The default `render.rayMiB` limit is 64 MiB. It covers host mesh storage and
the estimated Vulkan geometry, scratch and acceleration buffers during
construction. Driver overhead and pipeline caches are additional. The
renderer also limits the build using available local memory. Exceeding
the limit discards old geometry. Set the limit to zero to test fallback.
Unsupported devices, failed builds and unsupported views retain raster
lighting. Underwater views, diagnostic modes, disabling terrain shadows
or disabling terrain specialization also bypass queries. The Graphics
panel shows whether a request is running in raster mode. Standard error
reports an active scene's triangle counts or the reason for fallback.

## Reproduction

```bash
python3 tests/run_features.py scene_triangles
python3 tests/ray_lighting.py
python3 tests/run_water_contact.py
```

The first test compares extracted geometry with the CPU mesh sources
through edits and fracture. The image test checks the ordinary, enabled
and zero-budget passes on the detected Vulkan implementation. Use
`--expect active` or `--expect raster` to require a particular path.
The last command links against a Linux build and exercises the controls,
an edit, recentering, memory pressure and shutdown in a single renderer.
