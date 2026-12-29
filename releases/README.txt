Tideline Engine for Windows x64
===============================
File          tideline.exe
Source        94c320663f33b4533d84be96da6db39439fcfd94
Toolchain     Zig 0.14.1 targeting x86_64-windows-gnu, Slang 2026.24.2
Size          4825600 bytes
SHA-256       37bd91820baa9fbbee5bcad725a45a94a12d3a556359e9a88b555028323c9628

Requires a Vulkan 1.3 driver with shader draw parameters.
All 33 window self-tests passed under Wine on an AMD Radeon RX 640.
A Survival save was reopened in a second process and read on Linux.
Native Windows, real audio output and other drivers still need coverage.

Sandbox       tideline.exe --resolution 720p --seed 1729
Survival      tideline.exe --planet 19.5 -154.9 --mode survival --save camp.sav
Resume        tideline.exe --load camp.sav --save camp.sav
Screenshot    tideline.exe --resolution 1080p --preset 4 --shot beach.png
Benchmark     tideline.exe --resolution 720p --preset 1 --warmup 8 --bench 60
Survey        tideline.exe --mission survey.csv --mission-seconds 6000

F1 settings, ~ console, F5 save, F6 export pack, F12 screenshot.
F walk/fly in Sandbox, WASD move, Shift run, Space jump.
E harvest, G pick up or drop, T throw, U stow/retrieve, X eat.
Q dig, B deposit, M strike rock, H chop, N plant, V repair.
J build shelter, K light or refuel a fire. Lightning flashes are off by default.

The checkpoint restores player and sector changes. Waves and weather restart.
See docs/PHYSICS_REBUILD.md for controls, file limits and model assumptions.
