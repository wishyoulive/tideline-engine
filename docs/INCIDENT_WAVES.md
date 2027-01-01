# Starting the beach with incoming swell

A cold start fills the island shelf to tide level. The open boundary lies at
`z = −72 m`, so its first pulse has to cross most of the shelf before it can
break on sand. With preset 1 and seeds 1337 and 1729, a cold-start trace of
the previous solver found about 2 mm RMS surface displacement near the beach
after the default 100 warm-up steps (3.33 s). A wave was clear 12–13 s in,
with appreciable aeration around 18 s and stranding around 20 s. The trace
sampled the central 16 m of beach from 14 m offshore to 4 m inland, omitting
cells within three grid intervals of rock obstacles.

The ordinary island now starts with incoming swell on its shelf. The
[shallow-water solver](SWASH_SIM.md) takes over from the first substep. It
moves the wet front, entrains air, transports bubbles and leaves gas in the
bed as the sheet recedes. No extra warm-up frames or foam sources are needed.

## Initial condition

The CPU grid and the packed GPU upload call the same
[`seedBeachWaves`](../src/physics/engine/incident_waves.h) routine. It uses
the preset's first warm-up time, `preset.time − 3 s`, in both headless and
interactive play. The wave phases use the same origin as the inlet, with
the seaward face at local `z = 0`.

1. Take shoreward components of the shared wave spectrum that displace
   water. Exclude shading-only bands. At the inlet, use the same finite-depth
   wavenumber and shoaling coefficient as the boundary.
2. Hold the tangential wavenumber `kx` fixed and evaluate `c = √(g h)` from
   the still depth. Integrate `kz = √((ω/c)² − kx²)` along each column, with
   half a cell to the first sample. Stop at dry barriers. A non-propagating
   band cannot seed a wave past its turning point.
3. Conserve normal long-wave energy flux, proportional to
   `amplitude² × c × cos(angle)`, before limiting. Bound the significant
   wave height to `0.78 h` and individual excursions to `0.39 h`.
4. Remove the residual spatial mean with a depth-weighted correction that
   vanishes at the inlet. Scale the perturbation if needed so the correction
   stays within 5 cm and 5% of local depth. This preserves the still volume
   and the initial wet footprint at each tide.
5. Match the incident characteristic, `u = 2(√(g h_new) − √(g h))` for a
   normal wave. Project each contribution along its refracted direction and
   store discharges per unit width. Initial gas comes only from the existing
   explicit foam controls, which default to zero.

For seeds 1337 and 1729 the initial potential and kinetic wave energies
per unit density were 1649 and 1646, and 1704 and 1703 m⁵/s² respectively.
These values integrate `g η²/2` and `|q|²/(2 h)` over the wet grid. Subsequent
energy and water exchange through the open boundary are expected.

This is a depth-averaged approximation to a pre-existing sea. It omits
lateral ray focusing, diffraction around obstacles and overturning crests.
Planetary charts, rivers and the dry, bowl and channel modes retain their
own initial conditions.

## Stability near the inlet and the strand

Extrapolating a full cell slope to the face for a forward Euler flux can
amplify short gravity waves at finite CFL. Both backends use the MC-limited
slope multiplied by `max(0, 1 − S dt / Δ)`, where
`S = |u| + |v| + 4√(g h)/3`. This approximates tracing an outgoing signal
back half a step. For a linear gravity mode travelling in the unit
direction `(nx,nz)`, the normal gravity-wave parts of the two split fluxes
supply a fraction `(1 + nx⁴ + nz⁴)/2` of the axial dissipation. This reaches
`3/4` on the diagonal, so the unsplit update uses its reciprocal `4/3`.
The estimate adds damping at large CFL and is approximate for nonlinear flow.

In the cold-start test for seed 1337, after seven seconds the previous
adaptive solver reached a 2.47 m surface excursion offshore. With the
slope correction the excursion was 0.37 m. Running the old solver with
the more expensive reference timestep gave 0.39 m. These measurements
exclude films thinner than 4 cm.

After Manning drag the local velocity used for turbulent diffusion must
reflect the remaining discharge. A nearly dry film can otherwise receive
a shear correction larger than that discharge and reverse direction. The
neighbouring velocities come from the previous bounded substep on both
backends.

## Diagnostics

Use `--exec "set swash.initialWaves 0"` for a cold start with ongoing ocean
forcing. To hold the water still, also disable wind, swell and sinks as in
the [closed-basin test](SWASH_SIM.md#reproducing-the-conservation-tests).
The initial-wave control applies at initialisation. Loading a saved coast
restores its hydraulic state, including gas and currents. Runtime tide edits
act through the boundary without reseeding the shelf.

After building, run the following checks from the repository root.

```sh
python3 tests/run_physics.py coastal foam_population foam_transport fluid_grid
python3 tests/shore_waves.py --output shots/shore_waves
python3 tests/run_swash_tests.py --skip-build --only T3,T6
python3 tests/restart.py --backend both
```

The GPU transect test switches off the separate rock-wake source and samples
a 2 m strip of sand between the foreground rocks. It tracks the last row
with more than 2 cm mean water depth and integrates the clipped simulation
foam field. It also checks for local deposition in the green channel of
the foam dump over the central 16 m of beach. The measurements are
independent of the camera, light and water material.
