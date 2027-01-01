# Breaking surf, films and spray

## What moves

The surface follows the solver's free-surface elevation over gentle banks above the tide. The four bed samples already used by the vertex shader provide local relief. Sharp steps and raised obstacles retain the guard against stretched triangles. At grazing angles the image of a foam patch projected onto sand can sit well behind the water surface. The ocean pass takes over as this separation and the resolved coverage grow.

The depth pass can skip lighting the buried bed only where the colour pass is opaque. Depths of at least 35 cm already meet this requirement. Shallower surfaces inside the unblended solver region require at least 3.2 cm of water, 12.5 cm of projected separation and 0.8 mm of measured surface air. Even in the thickest patch model this covers 24.8% of the surface. Each limit leaves a margin above the corresponding opacity threshold. A cheap foam tracer rejects unlikely pixels before the gas fetch. During extreme drawdown the front can fold across a sight line. Where the surface falls more than one local depth below tide, the depth pass leaves the bed visible for normal compositing.

The large rafts use the transported material coordinates. Smaller films renew during the lifetime of the raft, so the average daughter inherits half the displacement. Newly aerated patches have steeper facets. Gas volume, count and age determine patch thickness and scattering. An oblique view increases optical path length with a finite grazing limit. Moving bubble plumes below a patch vary in concentration with unit mean and filter to the solver column at distance. The solver state stays unchanged.

Wet sand darkens as pores fill. As water connects across the grains it increasingly reflects the mirrored camera. Film roughness and geometric masking limit reflections on exposed grains. Stranded gas is converted to patch area and thickness once. Retreating water reveals the crust under the same shadow and diffuse lighting as the beach.

## Light through cloud

Cloud marching receives clear atmospheric irradiance. Below the slab, the existing five sky samples are combined with a conservative two-stream estimate of cloud return. For optical depth τ and mean scattering cosine g the diffuse transmission is `1 / (1 + (1 − g) τ / 2)`. The scattered source integrates solar first collisions over the same column. The direct beam remains in the local cloud and geometry shadows. Clear cover uses the original sky samples unchanged.

Manual clouds use a triangular condensate profile and the two phase lobes of the sky shader. Live weather supplies mean extinction within cloudy columns. The diffuse estimate uses the atmospheric solver’s liquid-water value of g = 0.85. It adds no weather lookups to the ground shaders. A single cloud directly above a point still affects direct illumination through the projected shadow field.

## Spray

Only moving, aerated, near-supercritical or supercritical flow launches surf droplets. Rejection sampling uses the actual camera during both warmup and play. The launch redirects part of the flow velocity upward and sideways, then gravity and Reynolds-dependent air drag govern flight. Solar scattering respects local shadows and the projected streak conserves subpixel energy. The existing 4,000 slots include foot splashes. This is a visual sampling of larger droplets, independent of the fine marine aerosol budget. It does not remove water from the grid.

The simulation remains a height field. It supports rolling bores, films and detached spray but cannot represent an overturning plunging wave.

## Reproduction

```sh
python3 build.py
python3 tests/surf_optics.py --out shots/surf
python3 tests/run_water_contact.py
python3 tests/foam_material.py
python3 tests/water_appearance.py
python3 tests/sand_visual.py
python3 tests/water_prepass.py --warmup 100 --frames 3
python3 tests/restart.py --backend both
```

The longer depth test includes the steep bore that crosses an initially dry basin. The eye-level test holds exposure, camera and seed fixed. It checks moving foam against a run with air sources disabled, then measures a shadowed rock face with clear, broken and overcast skies. The native `surf_spray` check reads back inactive and active slots over still foam, clear flow and an aerated bore. It verifies the launch window, size range, kinetic energy and the following flight step.

## Timing

On a Radeon RX 640 at 960 × 540 with quality 1, the median GPU time for preset 1 changed from 16.66 to 15.98 ms. Preset 3 changed from 16.09 to 16.18 ms. These are single-device measurements on the same foam solver, comparing the look before and after the optics and depth changes. Results depend on how much of the foreground is under opaque surf.

Both versions loaded the same seed 1337 checkpoint for each preset after 100 warmup steps. The figures use the final 24 GPU frame timestamps with `--bench 24 --settle 4 --bench-hz 60` and `set perf.breakdown 1`.
