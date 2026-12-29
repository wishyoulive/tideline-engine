Tideline Engine for Windows x64
===============================
File          tideline.exe
Source        230df68ed7de20c349c099c57f8590847003e8e0
Toolchain     Zig 0.14.1 targeting x86_64-windows-gnu, Slang 2026.24.2
Size          4565504 bytes
SHA-256       1f80b74ca272b86a32f710b81f65399b0a479e9508b7f1c6aff3c592fcae48d2

Requires a Vulkan 1.3 driver with shader draw parameters.
The 31 windowed self-test checks passed through Wine on a Radeon RX 640.
Native Windows and other drivers still need coverage.

Start         tideline.exe --resolution 720p
New beach     tideline.exe --resolution 720p --seed 1729
Screenshot    tideline.exe --resolution 1080p --preset 4 --shot beach.png
Benchmark     tideline.exe --resolution 720p --preset 1 --warmup 8 --bench 60

F1 settings, ~ console, F walk/fly, E harvest, G pick up or drop, X eat,
1-4 presets, F12 screenshot. Lightning flashes are off by default.
