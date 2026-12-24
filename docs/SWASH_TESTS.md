# Swash simulation verification suite

`tests/run_swash_tests.py` drives the built `build/tideline.exe` end-to-end and checks the
stateful shallow-water swash solver (`shaders/swash_sim.slang`) plus its render integration.
All evidence (PNG shots, `--dump-sim` maps, logs, `results.json`) is written to
`shots/swash_verify/` (gitignored; regenerate with the suite).

## Running

```bash
python tests/run_swash_tests.py                 # full suite (rebuilds with --clean first)
python tests/run_swash_tests.py --skip-build    # reuse current exe
python tests/run_swash_tests.py --only T3,T9    # subset of test groups
python tests/run_swash_tests.py --fast-timing   # 1 timing sample instead of 3
```

Exit code 0 means no FAIL rows (`WARN`/`INFO` rows are non-fatal and recorded).

## Coverage

| Group | What it checks |
|---|---|
| T1-build | `python build.py --clean` succeeds; `swash_sim.spv` present; exe exists |
| T0-static | Source audit: no fake look-dev functions (`swashEdge`, `swashEdgeLag`, `swashFoam`, `filmShore`, `edgeLens`, `puddleMask`, ocean `breakDepth`) remain; scene bindings 8/9 wired; debug views 10–14; runtime-param coverage (warns on retuned defaults) |
| T2-presets | Presets 1–4 at 300 warmup: clean logs, no NaN/Inf, sim stats present, PNG non-degenerate, hash differs from swash-off |
| T2b-stranding | Foam stranding responds to `swash.foamStrand` and re-entrainment; no runaway stranded/foam mass on default runs |
| T3-conservation | Closed-basin bowl volume drift (≤0.01% over 600 steps), calm-sea lake-at-rest (open Flather boundary), dry-bed quiescence, channel fill, dt-halving convergence, reported drift matches volume accounting |
| T4-dry / T4b-drydebug | Dry-bed quiescence: volume 0, max_speed 0, wet_cells 0, zero hash drift; debug-view renders valid |
| T5-bowl | Closed bowl: depth snapshot stable, wet cells fill, visual sanity |
| T6-channel | Forced inflow channel: stable non-ocean flow, dt-halving volume-drift convergence, no blow-up |
| T7-determinism | Same command twice → identical `[sim]` hash and byte-identical PNG dumps; `swash.enabled=0` regression path clean |
| T8-timing-regress | 1280×720 preset 1 frame time, swash on vs off (sim step cost), no visual/log regressions vs `swash.enabled=0` |
| T9-runtime-edit | Live parameter edits via `--exec "set swash.* ..."` change state (infiltration, foam generation/decay, stranding, inflow amplitude/period, friction, substeps, etc.) without crashes or NaN |
| T10-world | Non-uniform terrain/ocean mesh contracts, bilinear ocean drape, band-limited VS displacement, terrain/ocean AA + shared haze, world meso relief, ocean caustics network, aerial framing visual + mesh/perf diagnostics + baselines |
| T11-clouds-sun | 3D volumetric cloud volume/raymarch/Beer-Powder/self-shadow/reflection coherence, physical sun disc + bounded aureole, energy-aware bloom, lens flare/godrays active, cloud/sun visual + blown-highlight bounds + quality tiers |
| T12-shore-seam | Shoreline refinement, soft bilinear ocean alpha + damp band + shared haze, preset1 seam/grid-step and isolated-speckle regression checks |

State dumps are also written for every run (`<prefix>_sim_depth.png`, `_speed.png`,
`_foam.png`, `_wetness.png`, 1024×640) and the `[sim]` line (volume, drift, foam,
stranded, max_speed, wet_cells, sediment, hash) is parsed from each log.

## Latest verified results (2026-12-23 w5, RTX 2050)

- **Full suite:** all groups PASS; `T0-static` has one informational WARN (default boundary
  amplitudes retuned from 0.6/0.25 m to 0.32/0.12 m after render review; still runtime-editable).
- **Conservation:** closed bowl drift ~0.001% (600 steps); calm sea with Flather boundary
  drift −0.00415%, foam 0, max_speed 0.024; dry bed volume 0 / max_speed 0 / wet_cells 0.
- **Determinism:** repeated runs give identical `[sim]` hash and identical PNG md5s.
- **Channel dt-halving:** volume drift 11.4890% (nsub 9) vs 11.4850% (nsub 18), rel diff 0.034%
  (the +11% is physical filling against the closed landward wall).
- **Timing (RTX 2050, quiet GPU, w5):** 1280×720 `gpu_total=11.7–12.2 ms` (wall 12.4–13.0 ms, ~77–81 fps; swash ~1.9 ms, sky ~2.7 ms, refl ~0.9 ms, main ~5.4–5.8 ms, bloom ~0.2 ms, post ~0.6 ms); 1920×1080 quality=1 ~18.5–18.8 ms boost, quality=0 ~16.6 ms; timings scale with shared-GPU clock/thermal state and are logged per frame as `[perf] gpu_total=...`.
- **End-to-end artifact:** `shots/swash_verify/preset1_w300.png` renders wet sand, sheet
  optics, whitewater and stranded foam from `swashTex`/`bedTex` (no painted masks).
- `results.json` is the machine-readable record (latest focused rerun in
  `shots/swash_verify/results.json`; full-run totals from the suite log).

## Known gaps (documented, not hidden)

- Time integration is forward Euler (SSP-RK2/3 listed as next upgrade); non-hydrostatic
  dispersion correction (Green–Naghdi / pressure projection) is not yet implemented —
  current solver is depth-averaged hydrostatic NS with hydrostatic reconstruction + HLLC.
- Sediment erosion draws from an implicit bed reservoir (no conserved bed layer yet);
  suspended sediment mass is bounded by `SED_CAP`.
- `SWASH_DRY_EPS` in the render shaders is a compile-time threshold tied to the runtime
  `swash.minDepth` contract (renderer plumbing deferred).
- `particles_sim.slang` surf-spray respawn still uses the legacy shoreline formula rather
  than sampling the sim state.
- Timing in T8 can be affected by shared-GPU contention; relative sim-cost and GPU timestamp breakdown are logged.
- `swash.enabled=0` disables stepping/stats but the scene shaders still sample the (static)
  state textures; the pre-sim look-dev path was intentionally deleted.
