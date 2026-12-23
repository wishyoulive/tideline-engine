# Tideline Engine — Procedural Audio Pillar (Phase 1)

All audio is synthesized at runtime from math and simulation state. There are no sample
files, no third-party audio libraries, and no DSP assets. The module is isolated so it can
be wired into `main.cpp` / `interactive.cpp` / the swash readback later without touching
the current renderer, shaders or build script.

Files:

| Path | Purpose |
|---|---|
| `src/audio/audio.h` | Public game-thread API (`tl::AudioEngine`, `AudioParams`, `FootstepSurface`) |
| `src/audio/audio.cpp` | DSP graph, lock-free parameter/event plumbing, WASAPI backend, Linux stub |
| `tools/audio/audio_test.cpp` | Standalone offline renderer + numeric verification + `--live` smoke mode |
| `tools/audio/out/*.wav` | Deterministic 48 kHz stereo 16-bit reference renders |

---

## 1. Architecture

```
game / renderer / sim thread                       audio thread (dedicated)
┌─────────────────────────────┐                   ┌──────────────────────────────────────┐
│ AudioEngine::updateParams() │── atomics (POD) ─▶│ snapshot once per render block       │
│ triggerFootstep()           │── SPSC ring ─────▶│ consume events → fixed voice pool    │
└─────────────────────────────┘                   │                                      │
                                                   │ per-sample DSP (48 kHz stereo)       │
                                                   │  surf / wind / foam / steps / uw    │
                                                   │  → DC blocker → master → soft limiter│
                                                   └───────────────┬──────────────────────┘
                                                                   │ float32 interleaved
                                      ┌────────────────────────────┴────────────────────┐
                                      │ Windows WASAPI shared 48k stereo float (20 ms)   │
                                      │  → PCM16 fallback → silent-running fallback      │
                                      │ Linux: silent stub (#if !_WIN32), ALSA-ready     │
                                      └──────────────────────────────────────────────────┘
```

### Synthesis graph (all math, no assets)

1. **Ocean surf** — three layered noise bands driven by swash energy/flow/foam:
   - **low rumble**: two cascaded one-pole low-passes at 90 Hz, shared/correlated stereo
     input; amplitude scales with wave energy, shore flow and the surge envelope.
   - **mid surf body**: TPT state-variable band-pass per channel, centre
     `260 + 70·waveEnergy + 70·shoreFlow` Hz (clamped 180–900 Hz, Q 0.8);
     stereo-decorrelated white noise.
   - **wash hiss**: two cascaded one-pole high-passes at 1.8 kHz + 7 kHz low-pass,
     modulated by a slower trailing "wash" envelope (450 ms) so receding swashes hiss
     after the crest.
   - **swell evolution**: phase accumulator with rate `0.085 + 0.035·min(waveEnergy,2)`
     Hz (~12 s calm → ~7.5 s storm), per-wave random amplitude, slow 0.12 Hz random LFO,
     and a squared-cosine crest shape. Natural irregular wave sets without sample loops.
2. **Wind** — three band-passed noise layers (low whoosh, mid body, resonant high
   whistle) through TPT SVFs whose centre frequencies rise with relative wind speed.
   Gust modulation is a slow random target (~0.35–1.25 s) plus fast turbulence
   (~20–70 ms). Stereo pan comes from the rightward wind component relative to camera;
   camera speed adds relative wind tone and a separate low-passed air-rush layer.
3. **Foam fizz** — two layers: granular high-passed noise (2.6 kHz ×2, amplitude
   sample-held at ~1–5 ms) driven by the foam input, plus Poisson-triggered damped
   sine "bubbles" (0.9–3.4 kHz, 10–28 ms decays, randomized stereo pan).
4. **Footsteps** — 8-voice fixed pool (no allocation). Each event spawns a grain with a
   click-free smoothstep attack, exponential decay, end fade, stochastic noise through a
   swept TPT band-pass and a low sine body:
   - **DrySand**: high band-pass (~0.9–1.6 kHz) crunch, fast 2 ms attack, ~25–35 ms
     decay, coarse granular AM, 92–116 Hz thump.
   - **WetSand**: resonant Q 2.3 band-pass sweeping ~0.6–0.9 kHz → ~0.25–0.36 kHz
     squelch, 5 ms attack, ~45–65 ms decay, slow granular AM, 155→90 Hz low body.
   - **Wading**: longer (0.24–0.32 s) splash with band-pass sweeping ~1.3–2.0 kHz →
     ~0.4–0.6 kHz, granular AM, 300→135 Hz bubble body.
   - Equal-power stereo pan per event; randomized timbre from the audio-thread RNG.
5. **Underwater** — the dry mix is crossfaded (160 ms smoothing on `underwater`) with a
   4-pole TPT low-pass (`2×` SVF per channel) whose cutoff is
   `clamp(560·exp(-0.11·depth), 140, 560)` Hz, plus correlated low rumble (85 Hz ×2)
   and Poisson-triggered rising "bloop" bubbles (280–900 Hz). Cutting highs and adding
   low rumble/bubbles creates the muffle without a hard switch.
6. **Master chain** — per-channel DC blocker (`y[n] = x[n] − x[n−1] + 0.9985·y[n−1]`),
   smoothed master volume, C1 soft limiter (linear ≤ 0.72, asymptotic ceiling 0.95,
   hard safety clamp at 0.95), and a per-sample finite guard.

---

## 2. Physical mapping (sim quantity → synthesis parameter)

`AudioParams` is a plain POD struct; all fields are smoothed in the audio thread.

| Sim / game quantity | Source in current engine | `AudioParams` field | Synthesis effect |
|---|---|---|---|
| Wind speed | `Params["wind.speed"]` [m/s] | `windSpeed` | Wind layer amplitudes (`(speed/20)^1.25`), SVF centre frequencies (100–3200 Hz), relative-wind tone with camera speed |
| Wind direction relative to camera | `wind.angle` vs `camera yaw` | `windDirRel` [rad] | Stereo wind balance `pan = 0.85·sin(rel)`, attenuating opposite channel up to −12 dB while keeping decorrelated stereo width |
| Swash / wave energy | swash readback (see §4) or forcing proxy | `waveEnergy` (0≈calm, 1.5≈storm) | Swell rate, surge crest, surf rumble/mid/hiss amplitudes |
| Shore flow speed | swash readback: mean `|q|/h` over wet cells [m/s] | `shoreFlow` | Surf base level, mid-band centre shift, rumble and wash-hiss gain |
| Foam / turbulence | swash readback: mean `F` / TKE proxy [0..1] | `foam` | Foam high-pass fizz, bubble grain rate, extra surf hiss |
| Underwater flag | camera below sea level (`cam.pos.y < ocean.tide`) | `underwater` [0/1] | Smooth crossfade into submerged mix (160 ms) |
| Underwater depth | `ocean.tide − cam.pos.y` [m] | `underwaterDepth` | 4-pole low-pass cutoff `560·exp(-0.11·depth)` Hz, bubble rate |
| Camera velocity | `CameraCtl::vel` rotated into camera right/up/forward | `camVelX/Y/Z` [m/s] | Raises wind tone, adds air-rush noise, lateral pan |
| Master volume | `Params["audio.master"]` (optional) | `masterVolume` [0..1] | Output gain before limiter |
| Footstep impact | `footImp > 0` frame in walk loop | `triggerFootstep(surface, strength, pan)` | Spawns dry / wet / wading granular voice |
| Footstep surface | terrain height vs sea level at foot | `FootstepSurface` | Selects DrySand / WetSand / Wading synthesis |

Suggested surface classification at the existing player-interaction block in
`src/app/interactive.cpp`:

```cpp
float ground = world.heightAt(feet.x, feet.z);
float sea = P.getf("ocean.tide", 0.0f);
float depth = sea - ground;
FootstepSurface surf = depth > 0.10f ? FootstepSurface::Wading
                     : (ground < sea + 0.40f ? FootstepSurface::WetSand
                                             : FootstepSurface::DrySand);
float strength = 0.65f + 0.35f * clamp(hs / 7.0f, 0.0f, 1.0f); // hs = speed
float pan = stepFoot ? 0.18f : -0.18f;                        // left/right foot
audio.triggerFootstep(surf, strength, pan);
```

---

## 3. Audio-thread design

- **No locks, no allocation in the callback.** `init()` allocates one `Impl` (fixed-size
  arrays only). The render loop uses stack locals and fixed pools.
- **Parameters**: each `AudioParams` field is a `std::atomic<float>` loaded once per
  render block (relaxed). No seqlock retry and no shared mutable object; a block may see
  one field from the next frame, which is inaudible and race-free. Per-sample one-pole
  smoothing (50–400 ms time constants) removes zipper noise.
- **Footstep events**: 64-slot SPSC ring of `{surface, strength, pan}` with
  acquire/release indices. Writer never blocks; if full, the new event is dropped and
  counted. Events are consumed at the start of each render block (10 ms timing grid).
- **Control rate**: filter coefficients, swell/gust envelopes, bubble Poisson triggers and
  amplitude coefficients update every 32 samples (0.67 ms), avoiding per-sample `tanf` /
  `powf`; fast voice envelopes and bubbles run per sample.
- **Block size**: WASAPI event-driven shared mode with a 20 ms buffer (960 frames at
  48 kHz). The DSP is block-size independent.
- **Windows backend**: `CoInitializeEx(MTA)` on the audio thread, default render endpoint,
  `IAudioClient::Initialize` with `AUDCLNT_STREAMFLAGS_EVENTCALLBACK |
  AUDCLNT_STREAMFLAGS_AUTOCONVERTPCM | AUDCLNT_STREAMFLAGS_SRC_DEFAULT_QUALITY`,
  format 48 kHz stereo float32; if that fails, 48 kHz stereo PCM16 (converted with
  rounding); if COM/enumeration/init fails at any step, the thread stays alive in a 10 ms
  sleep loop (silent but `isRunning() == true`, `isDeviceActive() == false`). Device loss
  during playback also degrades to the silent loop (no auto-reopen yet).
- **Linux**: `#if !defined(_WIN32)` compiles the same DSP state and thread but runs a
  silent stub (`statusMessage()` reports the stub; `deviceActive == false`). The ALSA
  backend plugs into the same place the Windows loop calls `fillDeviceBuffer()`:
  `snd_pcm_open(SND_PCM_STREAM_PLAYBACK)`, `SND_PCM_FORMAT_FLOAT_LE`, 2 ch, 48 kHz,
  `snd_pcm_writei()` in ~10–20 ms chunks.

### Latency / CPU

- WASAPI shared mode: 20 ms engine buffer + OS shared-mode period/mixing ≈ 30–60 ms
  end-to-end on typical Windows setups. Footstep/parameter latency is bounded by one
  10 ms render block plus that queue.
- Measured offline synthesis on this machine (Zig `-O2`, 48 kHz stereo, full layers + 12
  footsteps + underwater transition): **0.35–0.65 % of one CPU core** at realtime
  (0.035–0.065 s to render 10 s of audio), well below the 1–2 % target. Live WASAPI smoke
  ran with `deviceActive=1` and float32 output.

---

## 4. Integration steps (for main agent; files outside audio were NOT modified)

1. **`build.py`** (read-only for phase 1):
   - `compile_cpp()` already walks all `src/**/*.cpp`, so `src/audio/audio.cpp` is picked
     up automatically.
   - Link libs: the audio module needs **`-lole32`** on Windows (`CoInitializeEx`,
     `CoCreateInstance`, WASAPI COM). Existing link line already has `-lole32 -lwinmm`.
     `-luuid`, `-lksuser`, `-lavrt` are **not** required by this implementation.
   - Linux: `-pthread` (and when the ALSA backend is added later, `-lasound`). The current
     Linux branch is a silent stub and does not require ALSA headers at compile time.
   - Include path: `-I src` is already present; include `"audio/audio.h"`.
2. **`src/main.cpp` / `src/app/interactive.cpp`**:
   - Add an `AudioEngine audio;` owned by the app. Call `audio.init(48000)` and
     `audio.start()` after engine/window init; call `audio.stop(); audio.shutdown();`
     on shutdown/quit.
   - Each frame build `AudioParams` and call `audio.updateParams(...)`:
     - `windSpeed = P.getf("wind.speed", 4.5f)`;
     - `windDirRel = P.getf("wind.angle", 0.0f) + radians(cam.yawDeg)` (rightward
       component; `sin(windDirRel)` drives pan). For full dot-product form:
       `windDirRel = atan2(dot(windVec, rightH), dot(windVec, fwdH))`.
     - camera-local velocity from `CameraCtl::vel`:
       `camVelX = dot(vel, rightH)`, `camVelY = vel.y`, `camVelZ = dot(vel, fwdH)`
       (camera basis already computed in `camera.cpp`; `fwdH = (sin yaw, 0, −cos yaw)`,
       `rightH = (cos yaw, 0, sin yaw)`).
     - `underwater = (cam.pos.y < seaLevel - 0.01f) ? 1.0f : 0.0f`,
       `underwaterDepth = max(0, seaLevel - cam.pos.y)`.
     - `masterVolume` from a new optional param `audio.master` (default 0.8), or 0.8.
     - `waveEnergy`, `shoreFlow`, `foam` from swash stats (§ below), with a fallback
       proxy when readback is not wired yet: e.g.
       `waveEnergy = clamp(0.35 * (swash inflowAmp/0.32) + windSpeed/45, 0, 1.5)`,
       `shoreFlow = 0`, `foam = 0`.
   - In the existing player-interaction block where `footImp` becomes non-zero, trigger
     one footstep with the surface/strength/pan classification shown in §2. Ensure it
     fires once per landing (reset `footImp`/consume flag as the renderer already does).
3. **Swash stats readback (renderer-side, suggested)**:
   - `renderer.h` currently exposes swash stepping but **no CPU stats**. Add an async,
     low-rate (10–15 Hz) reduction of `swashTex` / `bedTex` (ping-pong RGBA32F, grid
     1024×640) into a tiny host buffer, e.g. a small compute reduction over a stride or
     64×40 downsample, copying into a host-visible staging buffer for the *previous*
     completed frame to avoid pipeline stalls, or map the readback buffer only when
     `vkWaitForFences` already completed.
   - Output `struct SwashAudioStats { float waveEnergy, shoreFlow, foam; };`:
     - `shoreFlow = mean over wet cells (h > 0.01) of |q| / h` [m/s].
     - `foam = clamp(mean over wet cells of F, 0, 1)` (optionally blend with mean TKE).
     - `waveEnergy = clamp(0.45*mean(|q|/h) + 0.55*foam + 0.5*maxCellSpeed/5, 0, 2)`
       or similar normalized energy proxy; tune constants against the WAV test presets.
   - Feed these three floats directly into `AudioParams` in the frame loop. Until that
     exists, the renderer/audio coupling is intentionally not wired.
4. **Optional console params**: define `audio.master` (0..1, default 0.8) and
   `audio.enabled` in `main.cpp`; pass master volume to `AudioParams::masterVolume`.

---

## 5. Standalone test (`tools/audio/`)

Build (Zig bundled C++, no Vulkan needed):

```sh
cd c++_build
zig c++ -std=c++20 -O2 -fno-rtti -Wno-unused-function \
  -DWIN32_LEAN_AND_MEAN -DNOMINMAX -Isrc \
  tools/audio/audio_test.cpp src/audio/audio.cpp \
  -o tools/audio/tideline_audio_test.exe -lole32
./tools/audio/tideline_audio_test.exe            # offline render + numeric checks
./tools/audio/tideline_audio_test.exe --live     # also runs 1.5 s WASAPI smoke test
```

Outputs (48 kHz stereo 16-bit PCM WAV, 10 s each) in `tools/audio/out/`:
`calm_beach.wav`, `storm_surf_wind.wav`, `footsteps.wav`, `underwater.wav`.

Verified numeric results from the committed run:

| Scenario | Peak | RMS | Crest | \|DC\| (L/R) | Band energy low / mid / high |
|---|---|---|---|---|---|
| calm_beach | 0.4255 | 0.0327 | 13.0 | 1e-5 | 0.049 / 0.448 / 0.503 |
| storm_surf_wind | 0.8669 | 0.1951 | 4.44 | 1.2e-4 | 0.209 / 0.436 / 0.355 |
| footsteps | 0.8471 | 0.0423 | 20.0 | <1e-5 | 0.207 / 0.537 / 0.256 |
| underwater | 0.4108 | 0.0679 | 6.05 | 1.1e-4 | 0.602 / 0.398 / 0.000 |

Checks that pass for every file: no NaN/Inf; peak ≤ 0.95; |DC| < 0.003; non-silent with
sensible RMS bounds; band-energy presence/balance; storm RMS > 2× calm RMS; underwater
high-band fraction < 0.35× storm (actual ~0); two independent seeded renders are
bit-identical. `--live` reports WASAPI status and exits 0 either way (on this machine it
opened `WASAPI shared 48k stereo float32`, `deviceActive=1`).

---

## 6. Honest limitations

- **Swash coupling is not wired yet.** `waveEnergy` / `shoreFlow` / `foam` need a small
  GPU→CPU stats readback added to the renderer; until then the game would use the
  forcing proxy in §4. No files outside the audio ownership scope were edited.
- **Linux output is a stub.** It compiles and runs silently; ALSA playback is structured
  but not implemented/linked.
- **Device changes/reopen**: WASAPI failure or device invalidation drops to a silent
  running loop; it does not hot-swap endpoints automatically. No exclusive-mode or
  device-selection UI.
- **Fixed 48 kHz synth**: if a driver rejects both 48 kHz float and 48 kHz PCM16 with
  `AUTOCONVERTPCM`, the engine falls back to silence rather than resampling internally.
- **Spatialization is limited** to stereo panning/balance (wind rightward component,
  camera lateral motion, footstep pan). No HRTF, occlusion, distance attenuation, or
  reverb/room acoustics; wind only uses the rightward component, not front/back spectral
  filtering.
- **Procedural sound character**: filtered-noise surf/wind and modal-sine bubbles are
  synthetic approximations; they are deterministic and asset-free but will not match a
  recorded library in detail. Footstep pool is 8 voices; extremely dense rapid triggers
  steal quiet voices rather than allocating.
- **Underwater** approximates muffle with a depth-driven 4-pole low-pass plus added
  rumble/bubbles; surface-to-underwater transitions are smoothed over 160 ms and are not
  a physical acoustic model.
- **CPU measurement** is offline single-threaded synthesis on this machine; live WASAPI
  adds OS audio-engine overhead not included in the 0.35–0.65 % figure. Live smoke was a
  1.5 s check (1 footstep, no long-run soak or device-invalidation test).
- Parameter fields are independent atomics, so a block may combine one field from a new
  game frame with another from the previous frame; smoothing makes this inaudible, but
  it is not a coherent frame-snapshot transaction.


---

## 7. Physics-derived footsteps + spatial acoustic engine (live)

- **Footsteps are no longer named-surface presets.** `FootstepContact` carries physical substrate/contact state (impact speed, effective mass, contact patch, grain diameter/density, moisture saturation, free-water depth, compaction, pan). `spawnFootstep()` derives one generic granular-contact voice from those quantities:
  - grain band frequency/rate/damping from `v/d50` scaling, kinetic energy and capillary damping at higher saturation;
  - low porous body from compacted substrate damping;
  - free-water splash component from displaced water mass `rho*A*h`, impact energy, Froude scaling, shallow-film vs deep-water band sweep and duration.
  - No sine/modal components in air footsteps or air foam; the previous high-Q tonal "ting" bubble pings were removed. Underwater bubbles remain lowered swept sine micro-bloops (Minnaert-like).
  - Legacy `FootstepSurface` overload only maps to physical moisture/waterDepth states and uses the same model.
- **Spatial acoustics (`updateAcousticScene`)**: the game thread supplies the real terrain height callback, rock-obstacle ellipsoids, sea level, air temp/humidity, listener pose and up to 6 shoreline surf emitters (~4 Hz). The module:
  - ray-marches 128 Fibonacci-sphere rays against terrain/rock ellipsoids/water plane (one bounce) to find early reflection taps and diffuse energy;
  - computes shoreline emitter direct delays, water/rock occlusion, spherical spreading, air-absorption low-pass, equal-power pan + interaural time difference (ITD);
  - merges early reflection taps (up to 10) with per-tap delay/ITD/gain/low-pass and renders them through a delay buffer;
  - feeds an 8-line Hadamard feedback delay network for the late diffuse tail with ray-traced RT60 and damping;
  - spatializes the surf bus from the shoreline emitters (delayed, air-damped, panned).
- Verified live: `surfSrc=6 taps=10 rt60=0.69s`, WASAPI shared 48 kHz stereo float32 active, 1280x720 60 fps.
