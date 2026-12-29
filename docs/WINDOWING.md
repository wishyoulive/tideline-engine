# Live interactive window (Windows / Vulkan 1.3)

`build/tideline.exe` with no `--shot` now opens a real, resizable Win32 window and runs the
simulation and renderer in real time. Headless `--shot` remains byte-identical
(preset 1, 1280×720, warmup 60 → PNG md5 `f81f602238a8c60ad15ce5d25fbda04f`, sim hash
`36dddf9658c3a908`).

## Launch / CLI

```bat
build\tideline.exe                          :: interactive window, 1600x900, RTX 2050, vsync
build\tideline.exe --preset 2 --width 1280 --height 720
build\tideline.exe --novsync --gpu nvidia    :: mailbox/immediate present, pick device by name
build\tideline.exe --selftest shots\selftest :: scripted real-window selftest (auto-exits)
build\tideline.exe --shot out.png ...        :: original headless still (unchanged)
```

Extra interactive flags: `--frames N` (stop after N frames), `--fixed-dt <sec>`, `--no-capture`,
`--camera x y z yaw pitch` (override camera pose, e.g. dive underwater), `--validate` (enables
`VK_LAYER_KHRONOS_validation` if installed), `--warmup N`, `--exec "cmd; cmd"`,
`--sim-init beach|dry|bowl|channel`.

## Controls

| Input | Action |
|---|---|
| Mouse click on window | capture mouse (raw relative look, hidden/clipped cursor) |
| Mouse move | look (yaw/pitch; pitch clamped ±89°) |
| `W A S D`, `Space`, `Ctrl`/`C` | fly forward/left/back/right, up/down |
| `Shift` | boost (walk: run) |
| Mouse wheel, `+` / `-` | FOV (writes `render.fov`) |
| `F` | switch between walking and flying in Sandbox |
| `Space` on foot | jump on land. Swimming engages automatically in deep water |
| `E`, `G`, `T`, `U`, `X` | harvest, lift/drop, throw, stow/retrieve, eat |
| `Q`, `B`, `M`, `H`, `V` | dig, deposit, strike rock, chop, repair a targeted frame or the tool |
| `N`, `K`, `J` | plant, light or refuel a fire, build a shelter |
| `F5`, `F6` | save a checkpoint, export parameters |
| `1`–`4` | switch camera/light preset (also updates sun + FOV params) |
| `R` | zero camera velocity |
| `~` (backtick) | open/close console overlay (releases mouse capture) |
| `F1` | open/close mouse-driven Settings GUI (Graphics / Water & Sky / Simulation / Camera tabs, live sliders/toggles, reset, screenshot, quit, hover descriptions, wheel scroll) |
| `F12` | save PNG screenshot (`shots/tideline_YYYYMMDD_HHMMSS.png`; works with console open too) |
| `Esc` | release mouse capture, or quit if already released |
| Window close (`X`) | clean shutdown |

Survival shows contextual prompts only. In Sandbox a minimal 5×7 bitmap HUD top-left shows fps / resolution / preset / camera mode, camera
position/yaw/pitch/fov, transient status (e.g. `saved ...`), and a crosshair while captured.
While the console is open, the bottom panel shows the wrapped scrollback/prompt and caret.

## Console (`~`)

Software 5×7 font rendered into the existing `UiImage` (`W×H` RGBA8) → `uiTex` → post pass
binding 4. Editing supports printable ASCII, Backspace/Delete, Left/Right/Home/End, Up/Down
history, Tab (2 spaces), Enter submit, 3 s transient status, 400-line scrollback.

Built-ins: `help | clear | quit | screenshot | cam | fps`.
Params (`Params::I()`): `list [prefix]`, `get <path>`, `set <path> <expr>` (clamped to nominal
range with a message), `describe <path>`, `reset <path>|all`, `eval <expr>`.

Examples: `set swash.inflow.amp 0.1`, `set ocean.tide 0.4`, `set camera.walkMode 1`,
`set camera.flySpeed 30`, `set sun.elevation 8`, `set render.fov 70`, `set sim.timeScale 0.25`.
Additional interactive params: `camera.walkMode/walkSpeed/runSpeed/flySpeed/lookSens/eyeHeight`,
`sim.timeScale`, `sim.maxDt`, `window.vsync`.

## Architecture

| File | Role |
|---|---|
| `src/platform/window.h`, `window_win32.cpp` | Opaque raw Win32 window (no SDL): per-monitor-v2 DPI awareness, class/window, WndProc → `InputState` (keyDown/keyPressed/keyRepeat edges, WM_CHAR text, RAWINPUT relative mouse while captured, wheel, focus, resize/minimize/close), title, capture with cursor clip/hide, client resize/minimize helpers, injection hooks for selftest, `VK_KHR_win32_surface` bridge. No `<windows.h>` in any public header. |
| `src/gpu/vk.h`, `vk.cpp` | `Gpu::init(true, hwnd, gpuFilter)` enables surface + Win32 surface instance extensions, creates `VkSurfaceKHR`, selects a surface-capable GPU (unchanged discrete-GPU scoring; optional name-substring filter) and a present-capable queue family/queue (separate present family supported). Headless `init(false)` path unchanged. |
| `src/render/renderer.h`, `renderer.cpp` | `initSwapchain`, `resizeSwapchain`, `shutdownSwapchain`, `presentFrame`; `B8G8R8A8_UNORM` (fallback `R8G8B8A8_UNORM`/`_SRGB` with shader encode flag `u.p9.w`), FIFO (or mailbox/immediate when `preferNoVsync`), dynamic render targets = swapchain extent, `uiTex` + staging upload inside the frame command buffer, optional offscreen LDR post + `saveScreenshot` for F12, one frame in flight synced by fence + acquire/render semaphores. |
| `shaders/post.slang` | `if (u.p9.w > 0.5) col = linearToSrgb(col)` — headless and UNORM swapchain keep display encoding identical; sRGB-only swapchains skip it. |
| `src/ui/ui.h/.cpp` | 95-glyph 5×7 bitmap font, straight-alpha `UiCanvas`, HUD drawing (scale `max(2, H/450)`). |
| `src/ui/console.h/.cpp` | Console state/editor/history/scrollback, command dispatch (`consoleExec`), overlay drawing. Platform-neutral (fixed VK key codes). |
| `src/ui/settings.h/.cpp` | Mouse-driven Settings GUI drawn into the same `UiImage`: tabbed parameter lists, sliders/toggles with live `Params::I()` writes, wheel scroll, hover descriptions, Reset/Quit buttons, software cursor. |
| `src/app/camera.h/.cpp` | `CameraCtl`: fly + walk modes, raw mouse look, live Param sync (`camera.*`, `render.fov`), domain/ground/sea clamps. |
| `src/app/interactive.h/.cpp` | `runInteractive`: window/GPU/renderer/swapchain bring-up, `--exec` + swash init + warmup, real-time loop (dt clamp, console/GUI input, camera, walk-mode player interaction feeding footprints/particles/wading, resize/minimize/out-of-date recreation, UI redraw on change, F12 screenshot, title fps, clean shutdown), and the scripted `--selftest`. |
| `src/main.cpp` | Parses interactive flags; dispatches to `runInteractive` when `--shot` is absent; headless path untouched. |

## Verification (this machine: RTX 2050 + Iris Xe, Windows)

`build\tideline.exe --selftest shots\selftest --width 1280 --height 720 --warmup 30` — **31/31
PASS** (report: `shots/selftest/selftest_report.txt`, screenshots `selftest_shot_1.png` console,
`selftest_shot_2.png` clean scene, `selftest_shot_3.png` Settings GUI after mouse tab click,
`selftest_shot_4.png` walk-mode view after walking with stamped footprints):

- swapchain ready: NVIDIA GeForce RTX 2050, 1280×720, `VK_FORMAT_B8G8R8A8_UNORM` (44), FIFO;
- W held 38 frames + injected mouse deltas: camera moved 5.29 m, yaw changed 22.2°, 43 frames
  presented without error;
- backtick opens console, releases mouse; `set swash.inflow.amp 0.1` updates the live param,
  `get` echoes 0.1, `cam` prints camera, restore to 0.32 succeeds;
- F12 with console open saves a valid 1280×720 PNG containing the console overlay + HUD;
- backtick closes console; mouse capture turns on raw look (+16° yaw over 17 injected deltas),
  then releases; F12 saves clean scene PNG (`saved ...` status);
- `windowResizeClient(1024,600)` recreates swapchain and render targets at 1024×600, UI
  reallocated; minimize/restore skips rendering while minimized and presents again after
  restore; reopen console, `fps` output logged, `quit` exits cleanly before frame limit;
- 0 present errors, 0 out-of-date events;
- F1 opens Settings (mouse released), injected mouse click on the "Water & Sky" tab switches tabs,
  F12 captures `selftest_shot_3.png` with the GUI, F1 closes it; F toggles walk mode; W held 60
  frames walks forward and stamps 4 sand footprints (`sand_footprints_stamped`), F12 captures the
  post-walk view; console fps/quit still pass.

## Realism iteration (feedback pass 1)

- **Grain / textures**: film grain default set to 0 (`post.grain`); sand albedo rebuilt as
  anti-aliased multi-scale mineral grains (coarse mottling, 70/180/420/900 cycles/m, dark heavy
  minerals + pale shell grains fading with pixel footprint); rock gains fine anti-aliased mineral
  grit; wetness darkening is a single smooth curve and simulation state fades across the swash
  domain edge (no abrupt sand colour change).
- **Particles**: removed the ambient floating dust motes and analytic `shoreZ` spray respawn.
  Compute sim now keeps fine/saltating sand grains in the boundary layer (gravity, drag,
  inelastic hops) and emits spray droplets from cells where the swash state has foam/velocity
  (ballistic, gravity + drag, dies on impact); footstep/wading splash droplets spawn at the
  actual water surface under the player. Render shader draws crisp droplets/grains, no soft puffs.
- **Underwater**: water surface elevation field (analytic swell blended to sim state) drives
  camera-underwater detection in sky/terrain/rock/ocean. Underwater gets spectral absorption
  fog + ambient scattering, caustic-modulated sun on submerged sand/rock, ocean underside with
  Snell's window, total internal reflection and sun disc; fly mode can dive below the surface.
- **Walking interaction**: stateful 2048² sand deformation map (depression, compaction, wet
  imprint, rim; world x -80..80, z -24..136) stamped per footstep by CPU and sampled in the
  terrain shader (normal relief, wet sheen, compaction shading); swash solver receives player
  position/velocity/footstep impulse (SwashUB u[10..11]) for body drag, wakes and step pulses;
  splash particles use the same player state.
- **Settings GUI**: F1 mouse-driven panel editing live Params (see Controls).

Real desktop launch (`Start-Process build\tideline.exe --width 1280 --height 720 --warmup 30`)
was captured on the desktop: window titled `Tideline Engine | 17 fps | 1280x720 | Golden shore`
with the live HUD, beach, rocks, water and wet sand rendering through the Vulkan swapchain.
Note: during long repeated GPU runs on this laptop the RTX 2050 reached ~89–90 °C and the
driver reported `clocks_event_reasons = 0x20` (HW thermal slowdown) at 210 MHz, which
depressed interactive fps to ~14–21; a cool-GPU headless frame on the same build is 13.4 ms
(~75 fps at 1280×720, including sim). The windowed loop itself has no extra CPU bottleneck;
its frame time tracks the GPU clock.

## Known gaps / next

- Renderer is still single-frame-in-flight with host-visible single UBOs (simple and correct
  for vsync 60; double-buffering needed for higher-refresh/unthrottled 4K).
- No text input method / clipboard paste in console yet (ASCII typing only).
- Linux X11/Wayland backends: `platform/window.h` + surface bridge are isolated for this; not
  implemented yet.
- Presets only change camera/sun/FOV; `shadow.size` still prints "stub" (pipeline targets next).
- Mouse look sensitivity default 0.10 deg/count may need per-DPI tuning.
