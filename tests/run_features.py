#!/usr/bin/env python3
"""Compile and run the lightweight CPU regression tests on Linux without a GPU."""
from pathlib import Path
import os
import subprocess

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "build" / "features"
AUDIO = ["src/audio/audio.cpp", "src/audio/acoustics.cpp", "src/core/params.cpp"]
MOTION = ["src/physics/engine/scene_motion.cpp", "src/physics/engine/rigid_dem.cpp"]
CASES = {
    "motion": ["tests/scene_motion.cpp", *MOTION],
    "settings": ["tests/settings_input.cpp", "src/ui/settings.cpp", "src/ui/ui.cpp", "src/core/params.cpp"],
    "hud": ["tests/hud_upload.cpp", "src/ui/ui.cpp"],
    "scenes": ["tests/scene_seed.cpp", "src/world/world.cpp", "src/world/rock_gen.cpp"],
    "player": ["tests/player.cpp", "src/physics/engine/foliage.cpp", *MOTION],
    "foliage": ["tools/physics/foliage_test.cpp", "src/physics/engine/foliage.cpp", *MOTION],
    "salt": ["tools/physics/rock_salt_test.cpp"],
    "weather": ["tools/audio/weather_test.cpp", *AUDIO],
    "audio": ["tools/audio/audio_test.cpp", *AUDIO],
    "coast": ["tools/physics/coastal_test.cpp", "src/physics/engine/coastal.cpp",
              "src/physics/engine/physics_engine.cpp", "src/physics/engine/fluid_grid.cpp",
              "src/core/params.cpp", "-ffunction-sections", "-Wl,--gc-sections"],
}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    compiler = os.environ.get("CXX", "c++")
    for name, sources in CASES.items():
        print(f"Building {name}", flush=True)
        binary = OUT / name
        subprocess.run([compiler, "-std=c++20", "-O2", "-I", "src", "-isystem", "third_party",
                        *sources, "-pthread", "-o", binary], cwd=ROOT, check=True)
        args = ["--out", OUT / "wav"] if name == "audio" else []
        subprocess.run([binary, *args], cwd=OUT, check=True)
    print(f"All {len(CASES)} CPU suites passed")


if __name__ == "__main__":
    main()
