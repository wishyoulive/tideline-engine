# Swash / thin-water GPU simulation (`shaders/coast_gpu_sim.slang`)

Stateful depth-integrated incompressible Navier–Stokes solver for thin water sheets (swash on a
beach, sheet flow / run-up, and — with different boundary forcing — river/channel flow or
standing water). Rendering must derive water depth, wet sand, foam and sediment from these
fields; nothing in this solver references a shoreline function or a biome. The kernel uses elevation, material, shore,
footprint and wave data. The separate shore pass receives runoff from the [catchment](HYDROLOGY.md).

## Grid and state

| Item | Value |
|---|---|
| Grid | `NX=1024`, `NZ=640`, cell `0.25 m` |
| World rect | `x0=-128.0`, `z0=-72.0`; cell centres `x=x0+(i+0.5)cell`, `z=z0+(j+0.5)cell` |
| Seaward boundary | `j = 0` (world `-z`, ocean side) |
| Landward / lateral boundaries | `j = NZ-1`, `i = 0`, `i = NX-1` (free-slip reflective) |

Textures (RGBA32F, ping-pong, fixed size):

- `swashTex` `(h [m], qx [m^2/s], qy [m^2/s], F [0..foamMax])`
  - `h` water depth, `q = h u` depth-integrated momentum, `F` suspended foam areal concentration.
- `bedTex` `(wetness [0..1], S [kg/m^2], strandedFoam [0..1+], k [m^2/s^2])`
  - `wetness` substrate saturation (water stored = `wetness * WET_CAP`, `WET_CAP = 0.02 m`),
    `S` suspended sediment areal mass, `strandedFoam` foam left on the bed when the sheet
    vanishes, `k` turbulent kinetic energy (production by shear and breaking, dissipation by
    `swash.turb.damp`).

Compute set 0 binds `0` SwashUB uniform buffer, `1` terrain height `Texture2D<float>`
(R32F, manual bilinear sample matching `common.slang`), `2` `stateIn`, `3` `bedIn`, `4`
`stateOut` (RWTexture2D), `5` `bedOut` (RWTexture2D), `6` elevation, `7` material, `8` wave
parameters, `9..12` foam and foam auxiliary inputs and outputs, `13` foam parameters,
`14` shore, `15` footprints and `16` impulse tiles. Entry `swash_step_main`, `[numthreads(8,8,1)]`.

`SwashUB` is 192 bytes (`float4 u[12]`, matching `src/sim/coast_gpu_support.h`).

```
u[0] = (nx, nz, substep, frame)          u[1] = (x0, z0, cell, dt)
u[2] = (time, seaLevel, gravity, manningN) u[3] = (infiltration, evaporation, drainage, foamGen)
u[4] = (foamDecay, foamStrand, foamMinDepth, foamMax)
u[5] = (riverCenter, riverHalfWidth, inflowMean, riverPeakDischargePerMetre)
u[6] = (riverVx, riverVz, reserved, minDepth)
u[7] = (sedimentErode, sedimentDeposit, maxSpeed, canonicalShore)
u[8] = (turbCs, turbDamp, shieldsCrit, settling)
u[9] = (windDrag, windSpeed, windAngle, pad)
u[10] = (playerX, playerZ, bodyRadius, wadeStrength 0/1)    live walking coupling
u[11] = (playerVelX, playerVelZ, footstepImpulse, hasBodyImpulses)
```

Each detached part or rock chip contributes its reaction to up to four bilinear
neighbours and an outward entry pulse to four cardinal neighbours. The CPU and
GPU paths share that stencil. In the GPU path, each affected cell accumulates
all impulses in double precision on the host. The first substep reads the sums
as pairs of floats in a sparse buffer. A 40 KiB directory stores offsets to
the 8×8 blocks with contributions. No body count limit is applied. The domain
edge, dry cells and the speed limiter can truncate a reaction.

When `wadeStrength > 0` (walk mode in the window), nearby wet cells receive body drag / momentum
entrainment, a head-of-body outward push proportional to walking speed (wakes), and a
volume-conserving footstep pressure pulse (Gaussian bump minus ring) on the first substep of a
step frame. In headless `--shot` (and when standing still) `wadeStrength = 0` and the guarded
block is skipped, so the deterministic solver baseline is unchanged (hash unchanged).

## Governing equations

Depth-averaged incompressible Navier–Stokes (shallow-water equations) with a drag closure:

```
∂h/∂t + ∇·q = 0                         (wet/dry fluxes include infiltration below)
∂q/∂t + ∇·(q⊗q/h + ½ g h² I) = τ_w/ρ − τ_b/ρ + ∇·(ν_t h ∇u) + bed-pressure terms
```

`τ_b` is Manning bed friction and `τ_w` is wind stress (both closed below); the bed-slope
pressure term is handled implicitly by the hydrostatic reconstruction.

In the finite-volume kernel the bed slope is not added as a separate source: it is included
exactly through Audusse hydrostatic reconstruction at each face, which keeps the lake-at-rest
state stationary on arbitrary terrain up to machine precision.

Closures (all coefficients runtime-editable via `Params`):

- **Bottom friction** — semi-implicit Manning:
  `q ← q / (1 + dt · g n² |u| / h^(4/3))`, `n = swash.friction` [s/m^(1/3)].
- **Wind stress** — `dq/dt = C_D (ρ_air/ρ_water) |W| W`, `C_D = swash.wind.drag`,
  `W = wind.speed (sin wind.angle, cos wind.angle)`; coefficient 0.001195 in kernel.
- **Turbulent Reynolds stress** — Smagorinsky mixing length, depth-averaged:
  `ν_t = (C_s Δ)² |S| · 4 + 1e-5`, `C_s = swash.turb.cs`, `Δ = cell = 0.25 m`,
  `|S|² = 2(u_x² + v_z²) + (u_z + v_x)²`; applied as explicit diffusion of momentum
  `∂(hu)/∂t += ∇·(ν_t h ∇u)`. Each face uses the average of its two cell depths,
  capped at twice the shallower depth to limit shear in nearly dry cells.
- **TKE** (`bed.a`): `dk/dt = 3 ν_t |S|² + 0.05·breakInt·g|u| + 0.02·g n² |u|³ / h^(1/3) − k·turbDamp`,
  clamped `[0, 8]`; decays exponentially on dry cells.
- **Infiltration and wetness** use a Darcy flux of `infiltration · materialScale · saturate(h/0.05)`.
  Each step limits the transferred depth to the available water and remaining substrate
  capacity `(1−wetness)·WET_CAP`. Water leaving the sheet carries its share of
  horizontal momentum, so infiltration alone leaves velocity unchanged. Substrate
  saturation decays exponentially at
  `drainage + evaporation` [1/s]. Setting `swash.infiltration`, `swash.drainage` and
  `swash.evaporation` all to zero also disables thin-sheet drainage for closed-basin tests.
- **Rain and drying** affect the canonical surface wetness in `shoreTex.r`. At
  `weather.precipitation=1`, the water-equivalent flux is 0.008 kg/m²/s (28.8 mm/h).
  Only the liquid share enters the film. The CPU and GPU integrate
  `dw/dt = rainFlux / capacity · (1−w) − w / dryTau` exactly over a substep.
  The effective film capacity is 0.25 kg/m², and `shore.dryTau` defaults to 45 s.
  Swash, capillary rise and bed moisture set a lower bound on wetness. This model
  wets the exposed surface without adding a water column or simulating rain runoff.
- **Breaking / foam**: Froude `Fr = |u|/√(g h)`; breaking indicator
  `breakInt = saturate(smoothstep(0.75,1.55,Fr)·saturate(|u|/1.2) + 0.25·max(0,−∇·u))`.
  Suspended foam `F` is advected conservatively (upwind with the HLLC mass flux), diffused
  weakly, generated at rate `foamGen·(0.35·breakInt·saturate(|u|/1.5) + 0.015·√max(k−0.02,0))` on wet cells,
  decays at `foamDecay` (first order) to `foamMax`. When `h < foamMinDepth` foam strands onto
  `bed.b` at rate `foamStrand`; when re-submerged it re-entrains at `0.5·foamStrand`; stranded
  foam also decays at `0.25·foamDecay`. Residual foam lines therefore appear only where a
  retreating sheet leaves foam behind.
- **Sediment**: Shields parameter `θ = n²|u|² / ((s−1)d50·h^(1/3))`, `s=2.65`, `d50=0.25 mm`.
  Erosion `E = sedimentErode · saturate((θ−θc)/θc) · 0.05 · saturate(h/0.05)` kg/m²/s into
  suspension `S`; deposition `D = sedimentDeposit · settling · S / max(h,0.02)`; suspension is
  advected with the flow and capped at `SED_CAP = 0.20 kg/m²`; on dry cells `S` deposits
  exponentially. Bed sediment reservoir is implicit (erosion is a source); total suspended
  sediment is tracked and reported by `--dump-sim`.
- **Velocity cap**: `|u| ≤ maxSpeed` after source updates.

## Numerical method

- **Reconstruction**: MUSCL with MC limiter on `η = h + z_b`, `u`, `v`; first-order fallback
  on any stencil touching a cell below `minDepth` (keeps wet/dry fronts monotone).
- **Well-balanced hydrostatic reconstruction** (Audusse et al. 2004): interface bed
  `z_f = max(z_L, z_R)`, star depths `h_K* = max(0, η_K − z_f)`; face flux is the HLLC flux of
  the reconstructed star states plus the one-sided pressure correction
  `½ g (h_K,face² − h_K*²)` in the face-normal momentum component. At rest (`η` constant, `u=0`)
  the pressure flux telescopes exactly to zero divergence, including wet cells abutting higher
  dry ground.
- **Riemann solver**: HLLC with Davis wave-speed bounds `s_L = min(u_L−c_L, u_R−c_R)`,
  `s_R = max(u_L+c_L, u_R+c_R)`, contact speed from Rankine–Hugoniot,
  `s_M = (s_L q_R − s_R q_L + p_R − p_L)/(s_L h_R − s_R h_L)`, star depth
  `h_K* = h_K(s_K−u_K)/(s_K−s_M)` with positivity clamps.
- **Time integration**: explicit forward Euler per substep; host chooses substeps so
  `CFL = (|u|+√(g h))·dt/Δ ≤ 0.45` (`SwashParams::substeps` also sets a minimum).
  With the shipped defaults (`substeps=3` at 60 Hz) typical CFL is 0.06–0.15, so temporal error
  is small; SSP-RK2/MUSCL-Hancock is the next accuracy upgrade.
- **Boundaries**:
  - Seaward `j=0`: ghost cell with prescribed free-surface elevation from two linear swell
    components
    `η_b(t,x) = seaLevel + inflowMean + A1 sin(ω1 t − k1 sinθ x) + A2 sin(ω2 t − k2 sinθ x + φ)`,
    `ω=2π/T`, `k=ω/√(g h_rest)`; Flather characteristic open boundary: the normal velocity is
    `u_n,b = u_n,int + 2(√(g h_b) − √(g h_int))` (tangential interior velocity preserved),
    so outgoing waves/return flow pass through and a calm sea is an exact lake-at-rest state
    (ghost bed equals boundary-cell bed). With `A1=A2=0` this reduces to a fixed-elevation
    still-water boundary.
  - Landward and lateral: mirrored ghost states (normal momentum sign flipped, depth
    extrapolated) = free-slip reflective walls, zero mass flux.
- **Initialisation** (`src/sim/coast_gpu_support.cpp`, CPU, deterministic): `beach` fills water where
  `z < seaLevel` and sets initial wetness with a 0.20 m capillary fringe; `dry` starts empty;
  `bowl` fills a closed standing-water basin with wetness 1 below water; `channel` fills a
  river-like channel to `seaLevel + 0.55 m` with initial `+z` velocity `0.9 m/s`.

## Conservation accounting

Mesh water volume `V = Σ h Δ²` is reported by `--dump-sim` together with
`init=`, `drift_pct=`, suspended foam `Σ F Δ²`, stranded foam `Σ bed.b Δ²`, suspended sediment
`Σ bed.g Δ²`, `max_speed`, `wet_cells` and a 64-bit FNV-1a hash of the raw state/bed floats.
Mass enters/leaves through the seaward boundary (swell forcing) and leaves the mesh water
budget through infiltration (`h → wetness`); both are physical, so `drift_pct` is not expected
to be zero on the open beach. With wave forcing off and infiltration/drainage/evaporation off,
closed-basin conservation is exact to round-off (`drift_pct ≈ 0`). Perfectly dry initial states
stay quiescent (no spurious velocity).

## Reproducing the conservation tests

Run `python tests/run_swash_tests.py --skip-build --only T3,T5,T6` after building.
The spectral ocean and open boundary now use `wind.speed` and `ocean.swell`.
Disable both for calm water. The legacy inflow amplitude controls in the historical
runs below no longer suppress the spectrum.

| Scenario | Initialization and runtime settings |
|---|---|
| Calm water | `--sim-init beach --exec "set wind.speed 0; set ocean.swell 0; set swash.infiltration 0; set swash.evaporation 0; set swash.drainage 0"` |
| Standing basin | Same settings with `--sim-init bowl` |
| Channel | `--sim-init channel --exec "set wind.speed 0; set ocean.swell 0; set swash.inflow.mean 0.55"` |

A channel can form narrow jets beside boulders. The tests check the raw peak speed
from the floating-point state against a 5 m/s limit and separately require a
representative high flow speed of 0.3–3 m/s. For the latter, they use the 99.9th
percentile among cells with nonzero encoded depth, computed from the 8-bit speed
dump at 5/255 m/s resolution. Halving the timestep must change this percentile
by less than 2% and relative volume drift by less than 0.5%. Increasing Manning
friction must reduce both peak and percentile speeds by more than 25%.

## Historical measurements (22 Dec 2026, RTX 2050)

Commands (headless, `--sim-init` + `--exec` as needed):

| Case | Command | Result |
|---|---|---|
| Build | `python build.py` | OK; `swash_sim.spv` ≈ 106 KB SPIR-V, exe ≈ 1.9 MB |
| Beach run (10 s, defaults A1=0.235 m, A2=0.12 m) | `--preset 1 --width 640 --height 360 --warmup 300 --dump-sim` | `volume_m3 init=61669.55 drift_pct=0.0917 foam=23.79 stranded=0.0002 max_speed=2.64 wet_cells=299762 hash=305a7c2494816853` (drift is net wave mass flux through the open boundary; determinism verified in T7) |
| Determinism | same command twice | identical `hash`, md5-identical PNG dumps (verified by `tests/run_swash_tests.py` T7) |
| Calm sea (beach init, A1=A2=0, 600 steps) | `--warmup 600 --exec "set swash.inflow.amp 0; set swash.inflow.amp2 0"` | `drift_pct = 0.00000%`, `foam=0`, `sediment=0`, `max_speed=0.001` (exact lake-at-rest through the Flather open boundary) |
| Dry bed, forcing/infiltration off | `--sim-init dry --exec "set swash.inflow.mean -20; set swash.inflow.amp 0; set swash.inflow.amp2 0; set swash.infiltration 0"` | volume 0, `max_speed=0.000`, `wet_cells=0`, `foam=0` (boundary elevation must be below the bed for a truly dry open boundary) |
| Closed basin (bowl) | `--sim-init bowl --exec "set swash.inflow.amp 0; set swash.inflow.amp2 0; set swash.infiltration 0; set swash.evaporation 0; set swash.drainage 0"` | `drift_pct = 0.00117%` over 600 steps (20 s), `max_speed = 0.020` (round-off seiche), stable |
| Channel (river-like, no ocean waves) | `--sim-init channel --exec "set swash.inflow.mean 0.55; set swash.inflow.amp 0; set swash.inflow.amp2 0"` | sustained flow ≈ 1.6 m/s, stable; volume grows +11.49% as the closed far end fills (physical); dt-halving rel diff 0.034%; solver has no shoreline/beach branches |
| Frame cost | preset 1, RTX 2050 (quiet GPU, GPU timestamp pass timing) | 1280×720: `gpu_total=11.7–12.2 ms` (swash 1.94, sky 2.71, refl 0.93, main 5.4–5.8, bloom 0.18, post 0.56–0.63), wall 12.4–13.0 ms ≈ 77–81 fps. 1920×1080: `gpu_total=18.5–18.8 ms` at quality=1 (boosting clocks); quality=0 `gpu_total≈16.6 ms`. Timings vary with shared-GPU clock/contention; `[perf] gpu_total=...` logs the breakdown each headless frame. |

## Rendering world-quality pass (w5, wave-world branch)

- Terrain mesh: non-uniform `buildAxis` grid refined to 0.50 x 0.55 m across x∈[-136,136], z∈[-28,48] (shore/swash band), coarse outward; 252,540 tris. Ocean mesh: 1.0 x 0.7 m across the full swash rect (x±140, z -72..20), geometric growth to 20 km; 234,192 tris; vertex displacement band-limited per spectral component.
- Terrain shading: analytic `noiseAA` footprint band-limiting on all micro normals/sand/grass octaves, low-frequency sand/shell/biome variation, meso normal relief, footprint-filtered wet-sand gloss, capillary damp band; `World::heightAtRaw` adds berm/runnel, dune hummocks, drainage gullies, headland terraces (frequencies kept above the 1 m heightfield Nyquist). Ocean caustics are an AA ridged network, not aliased dots. Shared haze/fog curve between terrain and ocean.
- Clouds: true 3D volumetric cumulus layer raymarched in `sky.slang` from a precomputed 64³ tileable RGBA8 shape/detail volume (`cloudShapeTex`, binding 14, 3D repeat sampler binding 15): Beer-Powder lighting, self-shadow light march, flat base/dome tops, erosion detail, horizon/visibility fade, cirrus; marched in planar reflection pass too. Atmosphere LUT stays cached and cloud-free.
- Sun/post: compact limb-darkened sun disc ×7 with bounded exponential aureole (no pow4200 sheet), energy-aware bloom threshold/roll-off, bounded ACES saturation 1.04, subtle sun-visibility-gated lens flare + screen-space god rays.
- Perf/quality: `render.quality` 0/1/2 tiers (cloud steps/shadow steps, flare/godray taps), `sky.cloud.*`, `post.*` runtime params, GPU timestamp pass breakdown (`[perf] gpu_total=...`) via `VK_QUERY_TYPE_TIMESTAMP`.
- Tests: T0 updated to SwashUB 192 B, kernel bindings 0..6, scene bindings 14/15, 32-slot FrameUB, amp 0.235/0.12; new T10-world, T11-clouds-sun, T12-shore-seam + `tests/baselines/render_quality.json` (`--update-baselines`).

## Known gaps / next physics upgrades

1. **Non-hydrostatic pressure (dispersion)**: the kernel is hydrostatic depth-averaged
   incompressible Navier–Stokes. Dispersive shoaling/undular bores need the elliptic
   Green–Naghdi / non-hydrostatic pressure projection (a second compute pass iterating a
   tridiagonal/global Poisson-like solve); it is designed to plug into the same state textures
   and `SwashUB` but is not enabled yet.
2. **Time integration**: forward Euler time with MUSCL space (CFL is small); SSP-RK2/RK3 or
   MUSCL-Hancock predictor-corrector is the accuracy upgrade.
3. **Bed sediment reservoir**: erosion draws from an implicit unlimited bed; deposited sediment
   is removed from suspension but not yet stored in a bed-layer channel (bed.a holds TKE).
4. **Three-dimensional / close-up detail**: this is the 2.5D depth-averaged sheet solver; a local
   3D non-hydrostatic grid for close-ups is a later add-on driven by the same conserved fields.
5. **Boundary coupling to the ocean mesh**: the seaward boundary is a generic elevation-forced
   open boundary; matching its phase to the visual ocean swell field is a rendering-side
   consistency task (documented in the visual worker scope).
