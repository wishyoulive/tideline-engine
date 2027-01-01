Tideline Engine for Windows x64
===============================
File          tideline.exe
Source        d9e213c0e35b976682e8b86fddfa707f1d144d23 (d9e213c)
Build         python build.py on Windows x64, 2027-01-01
Toolchain     Zig 0.17.1 (x86_64-windows-gnu), pinned Slang 2026.24.2
Size          7995392 bytes
SHA-256       99e1508d3f141de618a94d1d82401cf9c146d0ff6ab8a9bec34e43838ec804c0

This executable is the clean Windows build from source d9e213c and matches
build/tideline.exe byte for byte (same size and SHA-256).

User-reported result (single report, not a benchmark)
  On the RTX 2050 that previously ran the fixed 4K viewer at 4-30 fps, the
  user reported "it actually was stable 60 fps this time on default settings".
  The interactive viewer default fits the desktop up to 1600 x 900 and uses
  adaptive scene resolution targeting 60 fps (render.targetFps 60, render.scale 1
  as the upper bound). Output and UI stay at output size.
  The report did not record the actual output resolution, internal scene
  resolution, session length, thermals, native 4K or ray-tracing cost.

Verification status
  This binary was compile/link/content verified from the clean d9e213c tree.
  The user ran the default viewer on the RTX 2050 as noted above. Full
  feature/physics suites, real audio playback, native 4K60, longer sessions and
  other GPUs/drivers have not been re-verified for this binary.

Runtime requirements and caveats
  Windows x64 and a Vulkan 1.3 driver with shader draw parameters.
  Ray-traced lighting is off by default (render.rayTracing 0); unsupported
  devices keep the raster path. Lightning flashes are off by default.
  Screenshots and headless benchmarks keep fixed scene resolution unless set
  otherwise; adaptive scaling applies to the interactive viewer.
  Saves restore the player, sector edits and carried objects; waves and weather
  restart. See docs/RENDER_BUDGET.md and docs/PHYSICS_REBUILD.md for details.

Using a GitHub release download
  tideline.exe is the only file needed to run; there is no installer or data
  folder. Put it in a writable folder and double-click it or run it from a
  terminal there (or use the full path). Shaders are embedded in the
  executable. If Windows SmartScreen warns
  about an unrecognized app, check the SHA-256 first and only continue if you
  trust the source:
      certutil -hashfile tideline.exe SHA256
  Compare the output with the SHA-256 above. F5 saves to the --save PATH you
  give, or tideline.sav in the current working directory; --save PATH also
  writes on normal exit. F6 exports tideline.pack in the current working
  directory, and --export-pack FILE writes a parameter pack from a CLI run
  after --exec. --pack FILE only imports a pack; it does not select an output
  path.

Commands
  Sandbox       tideline.exe --resolution 720p --seed 1729
  Survival      tideline.exe --planet 19.5 -154.9 --mode survival --save camp.sav
  Resume        tideline.exe --load camp.sav --save camp.sav
  Screenshot    tideline.exe --resolution 1080p --preset 4 --shot beach.png
  Benchmark     tideline.exe --resolution 720p --preset 1 --warmup 8 --bench 60
  Survey        tideline.exe --mission survey.csv --mission-seconds 6000

Controls
  Mouse / click  capture the mouse and look around
  WASD           move; F switches walk/fly in Sandbox; Shift runs; Space jumps on
                 land. Deep water triggers swimming. In fly mode Space/Ctrl move
                 up and down.
  1-4            sandbox camera presets when the field pack is closed
  I              open the field pack while walking (I or Esc closes it)
                   1 craft or upgrade a vessel   2 scoop   3 drink
                   4 heat at a fire   5 empty
                   6 stack timber at a shelter   7 retrieve it
                   8 collect rain from the fabric
  E              harvest nearby reproductive parts; strong gusts can detach them
  G              walk mode: pick up or drop a detached part; flying releases it
  X              walk mode: eat a portion of a held edible part; rest to recover
                 from exertion
  T / U          throw the held item / stow or retrieve the last stowed item
  Q / B          dig or deposit sand in front of you
  M              strike a boulder under the crosshair
  H / V          chop nearby woody plants / repair a worn tool with timber
  N / K          plant a shrub / light or refuel a fire
  J              build a timber shelter (12 kg wood); face a damaged frame and
                 press V to repair it
  F5 / F6        save to the --save path or tideline.sav / export tideline.pack
  F1 / ~ / F12   settings panel / developer console / screenshot
  Esc            release the mouse (double-tap to quit)

See README.md and docs/ for full controls, save limits and open verification
items.
