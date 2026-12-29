# Air entrainment at boulders

`swash.foam.C_rock` controls a source of real surface and submerged bubble
populations in the CPU and Vulkan shallow-water solvers. The default is 1.
Set it to 0 to disable the source. It also respects `swash.foamGen`,
`swash.foam.population`, `shore.canonical` and the existing gas and number
limits. Rock-pore vents have their own gas inventory and operate independently.

## When water entrains air

The shore generator marks a protruding boulder with `MF_OBSTACLE`. Each
moving water cell checks the four neighbouring bed elevations, including
changes to the bed. Ordinary rock, gravel, cliff and flat surfaces cannot
create wakes from a material flag alone. Water must exceed both 2 cm and
`swash.foamMinDepth`.

For speed U, depth h and bed rise b toward a boulder, the available
ventilation head is the smaller of U²/(2g) and 0.8h. A submerged boulder
with more water above its crest than this head has zero exposure. As the
crest emerges the ventilation factor rises smoothly to 1. The face weight
multiplies ventilation by the obstructed fraction of depth and by
(1 + cos θ)/2, where θ measures flow relative to the direction from rock
to water. A lee face gets full weight, a flank half and the upstream
stagnation face zero. Taking the largest weight across neighbours avoids
spending the same energy at two faces of a corner.

Two smooth gates suppress weak flows and capillary ripples. They ramp in
squared Froude number from 0.18² to 0.55² and in Weber number from 100 to
400, with length equal to the smaller of cell width and depth. These
thresholds and the conversion efficiency are model parameters. This is a
depth-averaged approximation of wake entrainment. Vortex shedding, air
cavities and individual bubble surfaces remain unresolved.

## Energy and transport

Let f be the velocity multiplier from the existing semi-implicit Manning
step. The kinetic energy lost per unit bed area divided by water density
is 0.5 h U² (1 − f²). Both solvers evaluate the last factor as
Δt × drag × f × (1 + f) for precision on small substeps. At full exposure
the source can spend a fraction
`min(0.25, 0.04 × C_rock × foamGen / 0.25)` of that loss. The reference
settings give a 4% ceiling. No extra water impulse, mass source or
turbulence forcing is applied.

For submerged fraction s, surface and submerged injection radii aₛ and aᵦ,
the cost per gas volume divided by water density is

```text
3 σ/ρ × ((1 − s)/aₛ + s/aᵦ) + 0.5 g h s
```

This estimates the new interface area at surface tension 0.072 N/m and
the work of immersing the submerged portion to half depth. Dividing the
energy budget by this cost gives a gas column in metres. For each phase
the injected gas and bubble count are limited together using the
single-bubble volume 4πa³/3. Fresh foam dilutes the old population's age
and displacement by its share of the mixed surface gas. The normal
transport solver carries this inventory downstream.

The CPU accumulates substep sources in a temporary array and adds them
after its once-per-frame foam update. Vulkan updates the population each
substep using the existing shared stencil and material texture. Its default
grid has 0.25 m cells, versus approximately 0.67 m on CPU. Small boulders
and wake paths can therefore differ between backends.

## Verification

Run `python3 tests/run_features.py` for the CPU regression or build
`tests/rock_wake.cpp` with the same source files as the coastal tests.
After a headless build, run `python3 tests/rock_wake_gpu.py` to isolate
the source in the generated seed 1337 channel. The test compares the
hydraulic field dumps and checks frictionless, still, disabled, default
and doubled settings.

On a matched 0.25 m grid, a single 15 ms step in 0.5 m of water flowing
at 1.4 m/s past an emergent obstacle produced the following gas columns
with other sources, stranding and decay disabled. The Vulkan fixture used direct float texture
readback with Khronos synchronization validation enabled.

| Location | CPU (µm) | Vulkan (µm) |
| --- | ---: | ---: |
| Upstream | 0 | 0 |
| Either flank | 3.86814 | 3.86814 |
| Lee | 8.33097 | 8.33097 |
| Second lee cell after 8 further steps, source off | 2.94324 | 2.90221 |

The initial source agrees to float precision. The later values reflect
the two backends' different transport schemes.

The generated channel had 0, 0.0932 and 0.1865 m² of surface coverage
after four warmup frames at multipliers 0, 1 and 2. Depth, speed,
wetness and shore image dumps were byte-identical. The standing basin
and frictionless channel produced zero coverage.

On a Radeon RX 640 with RADV, Vulkan timestamps around the full
1024 × 640 coastal compute sequence with three substeps per 1/60 s
frame measured 8.220 ms before the change, 8.246 ms with the source
disabled and 8.268 ms at default. These are medians of run medians
over 60 measured frames per run after 10 warmup frames, alternating
the old and new shaders on the same generated channel. The 0.048 ms
increase applies to this device and case. CPU single-thread timings
at 384 × 240 were within run-to-run variation at about 39 ms per frame.
