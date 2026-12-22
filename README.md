# Tideline Engine

A real-life simulation engine written from scratch in C++ with Vulkan. No assets: textures,
materials, terrain, water, sky, vegetation, creatures, and sound are generated from math,
physics and chemistry. Everything visible is simulated on the fly; saves are small and
deterministic; the build is a single standalone executable per platform.

This repository is the C++ engine (`c++_build`). The earlier single-file HTML prototype is
archived alongside in `../old_html/` and in the old `tideline` repository.

## Status

Foundation + first vertical slice (procedural sunset beach) in progress. See `docs/PLAN.md`.

## Build

Requirements on a dev machine only: Python 3, and a portable Zig toolchain (`zig c++`).
Slang shader compiler lives in `tools/bin/slang/` (gitignored, fetched by `tools/setup.py`).
No Visual Studio / CMake needed. Runtime needs only a Vulkan-capable GPU driver.

```
python tools/setup.py     # fetch retry-safe dev deps (Slang etc.)
python build.py           # compile shaders + engine -> build/tideline.exe
build/tideline.exe --help
```

## Modes / options

- Interactive window (Win32 + Vulkan swapchain)
- `--shot out.png --preset N --width W --height H` headless HDR screenshot (PNG)
- `--bench` frame-time benchmark
- Console (`~`) for runtime parameter edits, experiments and mod commands

## Principles

- General engines only — no per-scene hacks; every feature must pass the biome-swap gate
  (beach + forest/river) before it counts as done.
- Parameter registry + live editing: any physically meaningful constant can be changed at
  runtime (console, Creator, mods), and general force/energy/chemistry/bond kernels react.
- Universal rules with adaptive resolution; no scripted outcomes.
- Numeric tables (thermo/kinetics/materials) are curated data compiled in; heavy offline
  chemistry/MD tools only bake tables and are never runtime dependencies.
