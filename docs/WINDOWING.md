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
`--validate` (enables `VK_LAYER_KHRONOS_validation` if installed), `--warmup N`, `--exec "cmd; cmd"`,
`--sim-init beach|dry|bowl|channel`.

## Controls

| Input | Action |
|---|---|
| Mouse click on window | capture mouse (raw relative look, hidden/clipped cursor) |
| Mouse move | look (yaw/pitch; pitch clamped ±89°) |
| `W A S D`, `Space`, `Ctrl`/`C` | fly forward/left/back/right, up/down |
| `Shift` | boost (walk: run) |
| Mouse wheel, `+` / `-` | FOV (writes `render.fov`) |
| `F` | toggle walk mode (terrain-following eye height, never below sea level) |
| `1`–`4` | switch camera/light preset (also updates sun + FOV params) |
| `R` | zero camera velocity |
| `~` (backtick) | open/close console overlay (releases mouse capture) |
| `F12` | save PNG screenshot (`shots/tideline_YYYYMMDD_HHMMSS.png`; works with console open too) |
| `Esc` | release mouse capture, or quit if already released |
| Window close (`X`) | clean shutdown |

A minimal 5×7 bitmap HUD top-left shows fps / resolution / preset / camera mode, camera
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
| `src/app/camera.h/.cpp` | `CameraCtl`: fly + walk modes, raw mouse look, live Param sync (`camera.*`, `render.fov`), domain/ground/sea clamps. |
| `src/app/interactive.h/.cpp` | `runInteractive`: window/GPU/renderer/swapchain bring-up, `--exec` + swash init + warmup, real-time loop (dt clamp, console input, camera, resize/minimize/out-of-date recreation, UI redraw on change, F12 screenshot, title fps, clean shutdown), and the scripted `--selftest`. |
| `src/main.cpp` | Parses interactive flags; dispatches to `runInteractive` when `--shot` is absent; headless path untouched. |

## Verification (this machine: RTX 2050 + Iris Xe, Windows)

`build\tideline.exe --selftest shots\selftest --width 1280 --height 720 --warmup 30` — **24/24
PASS** (report: `shots/selftest/selftest_report.txt`, screenshots `selftest_shot_1.png` with
console + log and `selftest_shot_2.png` clean scene with HUD):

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
- 0 present errors, 0 out-of-date events.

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
