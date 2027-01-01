# Tideline Engine — Procedural Audio Pillar (Phase 2, max-realism)

All audio is synthesized at runtime from math and simulation state. There are no sample
files, no third-party audio libraries, and no DSP assets. The game thread samples
the coastal solver and traces terrain, rocks and posed triangles. Only processed
snapshots and physical contact parameters reach the realtime audio callback.

Files:

| Path | Purpose |
|---|---|
| `src/audio/audio.h` | Public game-thread API (`tl::AudioEngine`, `AudioParams`, `FootstepContact`, `AcousticScene`) |
| `src/audio/audio.cpp` | Realtime DSP graph, source synthesis, spatial renderer, underwater bus, lock-free plumbing, WASAPI backend, Linux stub |
| `src/audio/acoustics.h` | Pure deterministic acoustics math API (ISO absorption, Delany-Bazley, Maekawa, HRTF, Minnaert, underwater, propagation snapshot) |
| `src/audio/acoustics.cpp` | ISO 9613-1 / Delany-Bazley / rough-water / Maekawa / HRTF / Minnaert / Mackenzie / 2-bounce ray tracer + image-source propagation |
| `src/audio/rock_mesh.h` | Stackless bounding volume hierarchy (BVH) for rock and pebble triangles, with material lookup |
| `src/audio/moving_mesh.h`, `src/render/moving_mesh.cpp` | Posed foliage, detached parts and clasts for propagation snapshots |
| `src/audio/shore_events.h` | Coastal tile sampling and foot contact parameters |
| `tools/audio/audio_test.cpp` | Standalone offline renderer + numeric checks + acoustics physics unit tests + `--live` smoke |
| `tools/audio/out/*.wav` | Deterministic 48 kHz stereo 16-bit reference renders (ignored) |

---

## 1. Architecture

```
game / renderer / sim thread                       audio thread (dedicated)
┌─────────────────────────────┐                   ┌──────────────────────────────────────┐
│ AudioEngine::updateParams() │── atomics (POD) ─▶│ snapshot once per render block       │
│ triggerFootstep()           │── SPSC ring ─────▶│ consume events → fixed voice pools   │
│ updateAcousticScene()       │── double-buffered │                                      │
│   (terrain + obstacles +    │   PropSnapshot ──▶│ per-sample DSP (48 kHz stereo)       │
│    surf emitters, ~4 Hz)    │                   │  layered surf/anchor/breakers/wind   │
└─────────────────────────────┘                   │  spatial emitters + 4-band prop      │
                                                   │  reflections/multiband FDN           │
                                                   │  underwater acoustic bus             │
                                                   │  → DC blocker → master → soft limiter │
                                                   └───────────────┬──────────────────────┘
                                                                   │ float32 interleaved
                                      ┌────────────────────────────┴────────────────────┐
                                      │ Windows WASAPI shared 48k stereo float (20 ms)   │
                                      │  → PCM16 fallback → silent-running fallback      │
                                      │ Linux: silent stub (#if !_WIN32), ALSA-ready     │
                                      └──────────────────────────────────────────────────┘
```

- **No locks / no allocation in the callback.** `init()` allocates one `Impl` (fixed-size
  arrays only), including delay rings for 6 spatial emitters, 4-band reflection ring,
  4-band 8-line FDN, and fixed voice pools. All per-sample DSP uses stack locals.
- **Parameters**: each `AudioParams` field is an atomic, loaded once per block. Per-sample
  one-pole smoothing removes zipper noise.
- **Footstep events**: 64-slot SPSC ring; events are consumed at the start of each render
  block and drive an 8-voice fixed pool.
- The game thread publishes an acoustic snapshot into a three-slot buffer.
  The audio thread finishes an 85 ms crossfade before accepting the newest scene.
  Tap delays use fractional linear interpolation.
- **Control rate**: filter coefficients, envelopes, Poisson events and amplitudes update
  every 32 samples (0.67 ms); voices run per sample. Block-size independent and deterministic.
- **Windows backend**: COM MTA + default render endpoint, WASAPI shared event-driven 20 ms
  buffer, float32 stereo 48 kHz, PCM16 fallback, silent-running loop on device failure.
- **Linux**: same DSP state/thread, silent stub ready for an ALSA backend.

---

## 2. Source synthesis (physically layered, no static loop)

### 2.1 Ocean surf
- **Layered beds** use separate decorrelated noise buses (no single shared noise source):
  - low rumble: correlated noise through two cascaded 90 Hz one-pole low-passes;
  - mid surf body: stereo SVF band-pass centred `260 + 70·waveEnergy + 70·shoreFlow` Hz
    (clamped 180–900 Hz, Q 0.8);
  - wash hiss: two cascaded 1.8 kHz high-passes + 7 kHz low-pass, driven by a slower
    receding-wash envelope (450 ms lag).
- **Wave-set envelope**: irregular swell phase (`0.085 + 0.035·min(waveEnergy,2)` Hz) with
  random per-wave amplitude and slow LFO. Each crest can trigger a **discrete breaker
  voice** (6 voices) plus secondary Poisson breakers scaled by wave energy/flow.
- **Breaker voices** synthesize a short attack body sweep (520–1080 Hz → 150–280 Hz
  band-pass) + whitewater hiss (1.7–3.9 kHz) + granular foam crackle, panned with wind
  direction + randomness and faded out. This separates individual breaking waves from the
  continuous bed.

### 2.2 Spatial shoreline surf emitters
Each of the six shoreline emitters has a random stream and a delay ring. Separate
noise samples drive a 250 Hz low-pass and band-pass filters at 700 Hz, 2 kHz and
6 kHz. This avoids cancellation between adjacent bands. The wider, higher bands
receive less drive. The wave envelope excites the low bands first, then the delayed
wash and foam brighten the highs. The propagation snapshot determines the delay
and level in each ear. Without a scene the layered ambient bed takes over.

Both ears share one gain above a peak of 0.58, preserving their level difference.
The soft knee approaches 0.80. This leaves room for peaks between samples when
the output device converts sample rates. The mix levels are artistic choices.
They do not represent calibrated sound pressure.

### 2.3 Wind
- Relative wind vector combines `windSpeed/windDirRel` with camera velocity
  (`camVelX/Y/Z`), giving `U_rel`.
- Amplitude scales as `U_rel^1.5` with a gust envelope (0.35–0.9 s targets) and fast
  turbulence (20–50 ms), plus a slow random gust component in `waveEnergy`.
- Filter centres rise with `U_rel`: low whoosh 100–380 Hz, mid body 160–1500 Hz, high
  whistle 550–3200 Hz (Q 2.2). Opposite-ear attenuates instead of a hard pan; camera
  speed adds a separate low-passed air-rush layer.
- Optional **rain** (`AudioParams::rainIntensity` 0..1): drop-size hiss band-pass at
  ~2.6 kHz plus sparse `NoisePop` droplets (Marshall-Palmer-inspired intensity scaling).

### 2.4 Foam fizz + air bubble bursts (no tonal pings in air)
- Granular high-passed noise (2.6 kHz ×2) driven by foam/turbulence.
- **NoisePop** pool: short noise bursts through a resonant SVF (1.3–4.6 kHz, Q 2.2–4.6,
  6–20 ms decay) spawned by Poisson foam events and breaker crests. Air foam bubbles are
  broadband noise bursts, never sine pings.
- Breakers spawn extra foam pops at the crest.

### 2.5 Underwater Minnaert bubble chorus
- Fixed 16-voice damped sinusoidal resonator pool. Bubble radii are sampled from the
  physical size distribution `dN/da ~ a^-3.5` over 0.5–5 mm.
- Frequency from Minnaert resonance:
  `f0 = (3.283 / a) * sqrt(1 + depth/10.33)` [Hz, a in metres, depth in metres].
- Damping `Q(a) = 1 / [k·a + 0.008 + 0.035·(a/1e-4)^-1/2]`, decay
  `τ = Q / (π f0)`, with a small upward frequency drift as bubbles rise.
- Trigger rate scales with underwater state, depth, foam and flow. Bubbles are routed
  through a dedicated ~950 Hz bubble-layer low-pass and mixed into the underwater bus so
  HF stays physically muted.

---

## 3. Propagation / acoustics (per band: 250, 700, 2000, 6000 Hz)

Implemented in `src/audio/acoustics.{h,cpp}`, exposed as a deterministic
`PropSnapshot` (direct emitters + early reflection taps + per-band RT60/wet gains).

### 3.1 ISO 9613-1 air absorption
`isoAirAbsorptionDbPerM(f, T, RH)` implements the full ISO 9613-1 formula (saturation
vapour pressure, oxygen/nitrogen relaxation frequencies, temperature/humidity terms).
Validated at 20 °C / 60 % RH: **0.0256 dB/m @ 4 kHz, 0.0889 dB/m @ 8 kHz**. Each band
gain includes `10^(-α_b·distance/20)`.

### 3.2 Frequency-dependent surface reflection
- **Porous sand / wet sand / grass** use a Delany–Bazley characteristic-impedance model
  `Zc/(ρ0c0) = 1 + 0.0571 X^-0.754 - i 0.0870 X^-0.732`, `X = ρ0 f / σ`, with flow
  resistivity `σ` ~ 35 kPa·s/m² for sand/grass classes and oblique-incidence factor
  `cosθ`. Wetness raises effective σ and adds a coherent water-film specular component,
  so wet sand is more reflective than dry sand.
- **Rock** has a high base reflectivity with a gentle HF roll-off. On mesh hits, the
  material porosity sets the fraction of the surface modeled as porous, and the
  material flow resistivity controls the absorption of that fraction in each band.
- **Water** uses near-total pressure reflection modulated by coherent rough-surface loss
  `R_coh = 0.98·exp(-2(k·σ_h·cosθ)^2)`, where `σ_h` is RMS wave height supplied by
  `AcousticScene::waveRmsHeight` (wind-sea proxy). Calm water is near total; rough water
  loses HF specular energy.
- Surface classes are inferred from hit type, slope, and sea-level proximity, or supplied
  by the optional `AcousticScene::surfaceKindAt` callback (0 sand, 1 wet sand, 2 rock,
  3 grass, 4 water).

### 3.3 Occlusion and diffraction over multiple edges

Shoreline emitters and contact sounds share a vertical profile between the listener
and source. Terrain and analytic obstacles contribute up to 79 interior samples.
The rock BVH and posed triangles each test the actual segment, catching thin
objects between samples. A blocked ray rises until it finds a gap. The solver
refines the silhouette by bisection and checks both legs of the resulting path.
Nearly vertical rays probe sideways.

The upper convex hull gives the shortest route over the sampled profile. It drops
hidden crests and coincident edges. Let `δ` be the extra length of this route and
`e` the length along it between the first and last exposed edges. For each band,
`λ = c/f` and `N = 2δ/λ`. The solver applies the edge spacing factor from
[ISO 9613-2:2024](https://www.iso.org/standard/74047.html), equation 20, to the
existing Maekawa estimate.

- `C3 = (e² + 25λ²) / (e²/3 + 25λ²)` gives one for a single edge.
- `IL = 10 log10(3 + 20 N C3)` dB, limited to 28 dB.
- Pressure gain is `10^(-IL/20)`. A clear path has unit diffraction gain.

For example, a 16 m level path with screens rising 0.4 m above it at 4 and 12 m
has a 700 Hz pressure ratio of 0.297 at 20 °C. Removing the second screen raises
the ratio to 0.440. A low crest between the two screens has no effect.

At each scene update the viewer refits bounds for living plants, wildlife,
fallen parts and moving clasts. Rays pose only the triangles they reach,
including joint rings between bent branches. They use the full canopy
independently of visual detail. The first 32 thin sheets use their mass per
area and incidence angle for transmission. A final solid-only query can still
find timber behind them.
For these rays, each update marks canopy groups containing solid triangles.
Groups of thin leaves can be skipped. Clasts, cloth and hands use separate
bounds that are independent of the canopy mask. The first rock's porous surface
response applies once to the diffracted field.

Diffraction changes direct gains. Source timing, bearing and reflection
visibility retain their geometric paths. All geometry queries run on the game
thread. The mixer receives only processed parameters.

Run `python3 tests/run_features.py acoustic_diffraction moving_acoustics audio`
for reference profiles, query limits, posed geometry, snapshot isolation and
offline synthesis.

### 3.4 HRTF / ITD / head shadow
- **ITD** uses the Woodworth rigid-sphere formula with head radius 0.0875 m:
  `ITD = (a/c)(θ + sin θ)` where θ is the lateral angle from the median plane
  (0 front/back, ±π/2 side). At 90° this gives **0.656 ms**; front/back give 0.
- **Head shadow / pinna** per ear/band: attenuation rises with frequency as
  `4.7 dB · shadow · (f/4000)^0.65` plus a small rear-source pinna roll-off. At 90° the
  far ear is ~3 dB down at 2 kHz, ~6 dB at 6 kHz (interpolating to ~4.7 dB at 4 kHz).
- Direct emitters, reflection taps and underwater paths all use the same per-ear band
  delays/gains.

### 3.5 Reflection geometry: image source + 2-bounce ray tracing
1. **Deterministic image-source taps** for each shoreline emitter:
   - water mirror across `seaLevel` validated against terrain at the bounce point;
   - ground mirror when local terrain is approximately planar, validated at the bounce
     point, with Delany–Bazley ground reflection bands.
2. **2-bounce reverse ray tracing**: 96 deterministic Fibonacci-sphere rays from the
   listener, nearest triangle intersections for rocks, marching for terrain hits and
   plane intersections for water. At each first and second hit, next-event estimation
   connects to shoreline emitters with visibility checks, reflection-band products,
   air absorption, geometric spreading and HRTF. Taps are merged within 2.5 ms and capped
   at 10 (weakest tap replaced); deterministic across runs.

### 3.6 Multi-band late reverb (FDN)
- 8-line Hadamard feedback delay network replicated across 4 bands (32 delay lines),
  with per-band RT60:
  `RT60_b = 13.8155 / [ c · (2·α_Np,b + (-ln<R_b²>)/d̄) ]`
  where `R_b` is the ray-traced mean surface reflection magnitude per band, `d̄` the
  mean ray free path and `α_Np = α_dB · ln(10)/20`. RT60/gains are smoothed over ~300 ms.
- Early reflection taps are read from a 4-band fractional delay ring; wet gains per band
  come from ray-traced late energy and are smoothed. FDN tail is mixed with per-band wet
  gain.

### 3.7 Doppler / listener motion
`dopplerFrequencyRatio` applies `f_obs/f = 1/(1 - v_closing/c)` (clamped 0.85..1.18) to
spatial surf emitter delay reads when the listener moves relative to an emitter, with the
old and new delays continuing independently throughout the 85 ms crossfade.

---

## 4. Underwater acoustics

- **Sound speed**: Mackenzie nine-term equation `underwaterSoundSpeed(T, S, D)`; at
  20 °C / 35 PSU / 0 m gives **1521.5 m/s** (used for underwater propagation delays and
  ITD scaling instead of 343 m/s).
- **Boundaries**: pressure-release sea surface `R = -1`; sediment bottom reflection from
  acoustic impedance `R_bottom = (Z_sed - Z_w)/(Z_sed + Z_w)` (~0.32 for 1800 kg/m³ /
  1650 m/s sediment over water).
- **Bubble-layer extinction**: `σ_ext(f) = 4π a² δ / [(1-(f/f0)²)² + (δ f/f0)²]`
  per bubble (with δ = 1/Q), multiplied by number density from void fraction. Strongly
  peaks at Minnaert resonance and attenuates HF across the water column.
- **Air→water coupling**: surface emitters are received through a Snell cone factor,
  +6 dB (2×) pressure doubling, and path extinction; a bottom-bounce image tap is added
  per emitter.
- **Realtime crossing**: `AudioParams.underwater` is smoothed over **~85 ms** (no click).
  The underwater bus runs a depth/foam-controlled 4-pole TPT low-pass
  (`~600·exp(-0.11·depth)/(1+0.75·foam)`, clamped 120–620 Hz), low rumble (85 Hz ×2),
  and the filtered Minnaert bubble chorus. Underwater RT60 uses bottom/surface energy
  and bubble extinction rather than air absorption.

---

## 5. Footsteps / rock impacts

`FootstepContact` carries physical substrate/contact state (impact speed, effective mass,
contact patch, d50, grain density, moisture, water depth, compaction, pan, rockiness).

- **Granular contact** model unchanged in principle: grain band/rate/damping derived from
  `v/d50`, capillary saturation damping, low porous body, and mass-displacement splash
  with Froude scaling. Per-strike subtle deterministic jitter on d50 (±10%) and
  compaction (±0.04) avoids machine-gun repetition.
- **Rock / stone impacts** (`rockiness` 0..1): blends down granular sand components and
  adds a sharp contact click (high-passed noise ~3.2 kHz, τ ~3 ms) plus 3 inharmonic
  modal stone resonances (`f1`, 1.73·f1, 2.61·f1, 11–30 ms decays), scaled by kinetic
  energy. At each strike a downward ray picks the topmost rock above terrain. Other
  strikes use the local substrate material. The material supplies grain diameter,
  density and hardness class. Tile wetness and bed displacement modify moisture,
  compaction and splash depth. Cadence and trigger loudness stay unchanged.
- `FootstepSurface` remains a thin convenience adapter mapping to physical moisture/water
  depth; there are no named-preset DSP branches.

---

## 6. Game-thread integration (`src/app/interactive.cpp`)

- Per-frame audio feed: wind speed/relative direction, swash stats (`SwashAudioStats` when
  valid, otherwise the forcing proxy), camera underwater/depth, camera-local velocity,
  master volume. Acoustic scene inputs also receive wave RMS height proxy
  (`AcousticScene::waveRmsHeight`), wind speed, and foam proxy for rough-water reflection
  and underwater bubble extinction.
- The game thread refreshes the acoustic scene at about 4 Hz. A tide crossing scan
  locates up to six shoreline emitters. In open water three offshore emitters take over.
- [Each surf emitter and the listener](SURF_SOUND.md) sample local bubble populations,
  depth and turbulent kinetic energy. Three 32×20 planes occupy 30 KiB per readback.
  The CPU path samples its own grid. Distance and occlusion shape the stereo mix.
- Foot contacts and loose bodies use depth, current and wetness near the contact.
  The GPU path also reads small 12×12 patches after the frame fence.
  Outside the active region, tide and terrain provide a fallback.

---

## 7. Performance

- Offline single-core measurements on the reference machine (Zig `-O2`, 48 kHz stereo):
  - calm/storm/footsteps: **~1.0–1.1 % of one core at realtime**;
  - underwater (16-voice Minnaert pool): **~1.9 %**;
  - spatial surf scene (3-6 emitters, 4-band propagation + FDN + 2-bounce snapshot
    generation at 4 Hz): well under the 5 % budget. All heavy buffers are fixed-size and
    allocation-free in `renderDSP`.
- Each propagation snapshot traces 96 rays with up to two bounces and six emitter
  visibility tests per bounce. BVH traversal skips entire subtrees on a bounding box
  miss.
- Each direct path uses a fixed profile of up to 89 points, including endpoints.
  Each mesh gets up to four silhouette searches with at most 16 expansion and
  nine refinement probes apiece. Including direct and split segments, each path
  uses at most 107 rock queries and 139 moving geometry queries. This work adds
  no heap allocation to the propagation solver or state to the audio callback.
- Memory: delay rings for spatial emitters (~3.1 MB), 4-band reflection ring (~1.0 MB),
  multiband FDN (~0.5 MB), fixed voice pools, total Impl roughly 5–6 MB.

---

## 8. Standalone test (`tools/audio/`)

Build with bundled Zig (no Vulkan needed):

```sh
cd c++_build
ZIG="C:/Users/saket/AppData/Local/Microsoft/WinGet/Packages/zig.zig_Microsoft.Winget.Source_8wekyb3d8bbwe/zig-x86_64-windows-0.17.1/zig"
"$ZIG" c++ -std=c++20 -O2 -fno-rtti -Wno-unused-function \
  -DWIN32_LEAN_AND_MEAN -DNOMINMAX -Isrc \
  tools/audio/audio_test.cpp src/audio/*.cpp \
  -o tools/audio/tideline_audio_test.exe -lole32
./tools/audio/tideline_audio_test.exe            # offline render + unit tests
./tools/audio/tideline_audio_test.exe --live     # + 1.5 s WASAPI smoke
```

Offline tests render `calm_beach`, `storm_surf_wind`, `footsteps`, `underwater` WAVs and
verify:
- no NaN/Inf; peak ≤ 0.95; |DC| < 0.003; sensible RMS and band balance; storm > 2× calm;
  underwater HF strongly attenuated and low/mid dominated; determinism bit-exact;
- acoustics unit tests: ISO 9613-1 values at 4/8 kHz, Delany–Bazley reflection roll-off
  and wetness, rough-water coherent loss, Maekawa diffraction values/frequency dependence,
  HRTF ITD/ILD, Minnaert frequency/depth/Q, Mackenzie sound speed, pressure-release and
  bottom impedance reflection, bubble resonance extinction peak, image-source plane,
  synthetic flat-ground direct + ground-bounce tap, terrain-ridge occlusion diffraction,
  water-bounce image tap, underwater snapshot speed/pressure/extinction/RT60;
- mesh and shore checks cover nearest hits, endpoint exclusion, unobstructed paths,
  material damping, event direction, tile interpolation, wet gravel, bed change
  and missing or invalid tile fallback.
- live engine spatial surf scene smoke: 3 emitters, reflection taps, per-band RT60,
  finite output, peak/RMS bounds.

`python3 tests/run_features.py surf_spectrum` moves a listener past six nearby
sources and checks that irregular callback blocks reproduce the same samples.
A 32-tap windowed sinc estimates the waveform at four times the sample rate.
In this fixture the estimated peaks changed from 1.127 to 0.586 for ordinary
surf and from 1.735 to 0.775 for storm surf. This test covers these two signals and
this interpolation filter.

`--live` reports WASAPI status and exits 0 either way (device or silent fallback).

---

## 9. Honest limitations

- **Solver resolution.** Surf emitters use 8×8 m averages. Individual bubble voices
  are synthesized from population statistics. The readback does not track the position
  of each physical bubble.
- **Diffraction.** A single cross section approximates propagation. Sound going
  around the sides of a cliff, through overhangs or past more than four exposed
  edges on one mesh can take other paths. A nearly tangent crest can enter or
  leave the profile within the silhouette search tolerance. The band model omits
  phase interference and uses only the edge spacing term from ISO 9613-2.
  Material damping is an estimate from the substrate table.
- **Propagation cost.** Snapshots run synchronously on the game thread at about
  4 Hz. The cost depends on the number of nearby organs and rays through crowns.
  Geometry can move between samples.
- **Linux** remains a silent stub (ALSA-ready structure).
- **Fixed 48 kHz** WASAPI format negotiation; no exclusive mode/hot-swap endpoints.
- **Procedural synthesis** is deterministic filtered-noise/modal math, not a recorded
  library; detailed spectral character will not match field recordings exactly.
