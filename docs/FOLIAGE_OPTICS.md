# Foliage geometry and light

## Inspect a plant

Build with `python3 build.py`. These two views of seed 1337 show the crown in daylight and the same grove backlit by a low sun. The commands disable swash to isolate the cost of rendering.

```sh
build/tideline --seed 1337 --preset 4 --width 1280 --height 720 --warmup 4 --bench 30 \
  --camera -6.8 4.7 34.5 0 -4 --exec 'set swash.enabled 0; set sun.elevation 34; set sun.azimuth 59' \
  --shot build/crown.png
build/tideline --seed 1337 --preset 4 --width 1280 --height 720 --warmup 4 --bench 30 \
  --camera -4.7 3.64 34 -8 4 --exec 'set swash.enabled 0; set sun.elevation 6; set sun.azimuth -2' \
  --shot build/backlit.png
```

To inspect motion, change `wind.speed` in metres per second and `wind.angle` in radians from +Z. The setting `foliage.windResponse` scales both plant mechanics and fine blade movement. Set it to zero to remove wind loading. A leaf can still droop as it loses water. To see wet tissue, set `weather.precipitation` to 1 and let the simulation advance. Set `foliage.density` at world creation.

## Geometry and motion

The [organ generator](../src/render/foliage_geometry.h) takes dimensions in metres, a shape and a repeatable seed from each simulated plant. Each strip has an axis, a changing cross section and a surface normal that follows its twist. Local +Y follows the organ and +Z points out of the upper leaf surface.

- Grass blades curl along arcs. Broad leaves have nine cross sections concentrated around the petiole, shoulder and tip. Each blade has its own curl, twist and changing centre offset. Interpolating signed width and absolute width separately keeps the central vein on the blade axis.
- Palm fronds have an arched central shaft with staggered, individually curved leaflets. The leaf index in a crown sets the resting arc. On conifers, pairs of needle bundles share a sheath and spread out of plane around the shoot.
- A flower cluster has stalks, cupped petals with a warm throat, and pollen centres. Seed heads have a curved shaft and separate grains. Short stalks join closed husks and cones to their carrier.
- Stems use two shared capped tube meshes and 20 bytes per instance. Compatible end-to-end segments share a radius and ring orientation at their junction. Root collars extend into the soil. The same tube stream also serves loose timber, construction and animal joints.

The [vertex shader](../shaders/foliage.slang) first applies the current node pose. Coherent wind and water loss then bend attached blades and rotate their shading normals. The deformation grows with distance from the attachment. Palm leaflets also twist about the frond. Attached foliage observes the terrain and active sand height. A negative scale marks detached parts whose motion and contacts come from the rigid body solver.

## Tissue and light

Each 48-byte GPU node contains position and scale, rotation, two packed words, and leaf length and width. The packed fields use unsigned normalized bytes, listed from low to high.

| Word | Byte 0 | Byte 1 | Byte 2 | Byte 3 |
| --- | --- | --- | --- | --- |
| `optics.x` | Chlorophyll | Senescence | Wetness | Salt burn |
| `optics.y` | Health | Turgor | Damage | Droop |

The [material functions](../shaders/foliage_optics.slang) use these values per organ. Chlorophyll and effective thickness determine RGB transmission through the blade. Veins thicken the optical path, wet surfaces darken and develop a tighter specular highlight, and damage appears first around tips and edges. The two faces receive different amounts of skylight and approximate ground reflection. Pigment, vein relief, bark fibres and leaf scars follow local coordinates during motion. Fine patterns fade as their projected spacing approaches a pixel.

On broad leaves, secondary veins curve toward the tip and thin out at the margin. Smaller veins branch off on well-resolved surfaces. The shader filters their width and smooths the change in slope across the centre to reduce glints as the camera moves. A waxy upper face reflects more of the environment than the underside. The reflected direction and roughness set the blend of sky and ground illumination. Salt, damage and low turgor accentuate patches of dry tissue near the edges.

Shrub stems use each tube's interpolated radius and axial distance in metres. This keeps the grain, lenticels and bark patches small on thin shoots without adding textures, draws or instance data. The mesh shape, attachment and collision constraints of the stem stay unchanged. Species with thicker bark keep their existing grain scale.

These are real-time RGB approximations. Needle bundles represent many individual needles. The renderer approximates light transport through a single organ and uses a diffuse estimate for nearby reflected light. The fine deformation adds visual movement without introducing another contact solver.

## Detail and verification

The [mesh builder](../src/render/foliage_mesh.cpp) groups whole plants in 12 m cells and estimates their reach from joint lengths and organ extents. Two index streams share the same vertices. The distant stream can skip an intermediate cross section if its two edges stay within 5 cm of the corresponding straight edges in the rest pose. It preserves the attachment and tip of each strip. Use `lod.enabled 0` for a full-detail comparison, or adjust `lod.near` and `lod.errorPixels`. Higher geometric detail increases static vertex and index memory. The renderer can still cull whole groups and share draws across visible ranges.

```sh
c++ -std=c++20 -Isrc -O2 tests/foliage_geometry.cpp -o build/foliage_geometry
build/foliage_geometry
python3 tests/foliage_visual.py --output build/foliage_checks
python3 tests/canopy_materials.py --output build/canopy_close
```

The CPU test generates 8,000 organs. It checks normals, triangle area, both index streams, needle separation, repeatability and consistency with the one-sided leaf area in the plant model. The Vulkan test compares rendered RGB images for canopy coverage, wind response, overhead culling and distant detail. It verifies that the distant view actually draws reduced geometry. For timing, compare the median of the final 30 `gpu_total` samples per view from the commands above on the same device and resolution.

The close-up test renders seed 1337 at 1280 × 720 with the wind and film grain disabled. In `close.png`, look at the green blade below the white flower and the upright stem to its right. The test measures contrast inside each surface, including along the stem where a stripe pattern lacks variation. It also measures the change from a 0.013° yaw adjustment and compares a half-resolution render to a 2 × 2 average of the original. The sampling regions depend on the plant placement for this seed. Recheck the camera and masks if world generation changes.
