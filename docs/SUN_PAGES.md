# Paged sun shadows

[SunPages](../src/render/sun_pages.h) selects small regions of a
high-density light projection. The [four clipmaps](RENDER_BUDGET.md)
provide shadow coverage wherever that detail is missing or expired.

At 32,768 samples over 56 m the pitch is **1.709 mm** in the plane
perpendicular to sunlight. The on-ground spacing also depends on slope
and solar elevation. Each page covers 248 × 248 useful samples, about
42.4 cm on each side at this pitch. The atlas holds 64 such regions.
The rest of the 56 m window is available for future requests.

### Using the renderer

Set `shadow.size` to 16384 or 32768. The renderer adds the detail
atlas when the physical clipmap allocation is at least 2048 px wide
and the texture budget has another 16 MiB available. Up to
`shadow.pages` rectangles refresh per frame (default 4, range 0–8).
Set it to zero to use the four clipmaps alone. The ordinary 2048
setting allocates no detail image.

With detail enabled, the fallback footprint uses 8192 samples over
56 m. Near a missing page or its border, lighting returns to the
ordinary projection. `shadow.rate` ages pages with moving casters.
The performance log reports page occupancy, updates and both pitches.

```sh
build/tideline --shot close.png --warmup 3 --bench 8 --width 1280 --height 720 \
  --camera -2.72 1.42 10.65 0 -38 \
  --exec "set shadow.size 32768; set shadow.pages 8; set sun.elevation 28; set sun.azimuth 140"
python3 tests/sun_pages.py --exe build/tideline
```

| Resource | Layout | Storage |
| --- | --- | --- |
| Physical depth atlas | 8 × 8 slots, each 256² D32 | 16 MiB |
| Page table | One float4 and 4,624 packed uint32 words | 18,512 bytes |
| Full 32K depth image for comparison | 32,768² D32 | 4 GiB |

These sizes exclude the fallback clipmaps, Vulkan allocation overhead and
draw buffers. Paged resolution describes **local texel spacing**. Only
resident regions provide that spacing in a given frame.

## Selecting and refreshing receivers

Call `update` after projecting the four clipmaps. Supply camera position,
forward direction, the ground point below the camera, tangent of half the
vertical field of view, aspect, requested density, page budget, simulation
time, refresh rate and the caster invalidation flag. The density can exceed
the fallback projection's own density.

The ground below and in front of the eye receives priority. A 23 × 15 grid
of view rays votes for visible pages. Intersections use a horizontal plane
at the local ground height. Shorter points along each ray add votes for
nearby upright objects. A resident page gets a 12% priority bonus. The
selector protects all hits among the first 64 choices, fills free slots
and then displaces the oldest unprotected draws. The update budget limits
new depth draws to at most eight per frame.

This estimate can miss a cliff, moving object or narrow gap. The regular
clipmaps still shade those surfaces. Four padding texels on every edge
allow a three-texel filter radius plus bilinear depth comparisons without
reading a different slot. The padding contains real caster depths.

The cache uses signed, world-anchored light-space page coordinates. Camera
translations slide the address window without resampling the cached depth.
A changed light projection, depth origin, target pitch, time reversal or
explicit caster edit invalidates all previous draws. With positive refresh
rate, each page expires after one refresh interval, including when the draw
budget is exhausted. A zero rate keeps static pages until invalidation.
For example, eight updates per frame at a steady 60 FPS can maintain 40
pages at a 12 Hz refresh rate. Call `clear()` when discarding the atlas.

## Rendering contract

Upload `table` after planning and before the frame reads it. For each
`draws[i]`, clear just its 256 × 256 slot at `(x, y)`, set the matching
viewport and scissor and draw casters with its `clip` matrix. Use its whole
frustum, including the gutters. Record `rendered(i)` for each completed
draw. The current table includes all scheduled draws, so they must be
ordered before any sampling pass. An unrecorded slot is ineligible for
reuse on the next update. If a submission is discarded, invalidate the
cache before the next frame.

Use the finest clipmap's unbounded light-space NDC, including its Z
coordinate. The signed translations of that clipmap are already removed
by the uploaded scale and offsets. The following lookup returns a physical
atlas address. A false return selects the ordinary clipmap path.

```hlsl
bool pageUV(float2 ndc, out float2 uv) {
    uv = 0;
    if (params.w <= 0) return false;
    float2 page = (ndc * params.x + params.yz) / 248.0;
    if (any(page < 0) || any(page >= 136)) return false;
    uint2 cell = uint2(page);
    uint id = cell.y * 136 + cell.x;
    uint entry = (packed[id >> 2] >> ((id & 3) * 8)) & 255;
    if (entry == 0) return false;
    uint slot = entry - 1;
    uv = (float2(slot & 7, slot >> 3) * 256 + 4 + frac(page) * 248) / 2048;
    return true;
}
```

Use `params.w` for the slope and blocker calculations and `1.0/2048`
for atlas texel offsets. The shared light-space depth supports the same
receiver bias and solar cone model as the clipmaps.

## Checking changes

Run `python3 tests/run_features.py --jobs 1 sun_pages` on Linux. The CPU
test checks priority, cache reuse across recentres, partial submissions,
time and sun changes, budget exhaustion, stale address rejection, projected
receiver coordinates and filter footprints up to the 32K setting.
