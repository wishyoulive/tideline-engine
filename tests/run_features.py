#!/usr/bin/env python3
"""Compile and run the lightweight CPU regression tests on Linux without a GPU."""
from pathlib import Path
import os
import subprocess

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "build" / "features"
AUDIO = ["src/audio/audio.cpp", "src/audio/acoustics.cpp", "src/core/params.cpp"]
MOTION = ["src/physics/engine/scene_motion.cpp", "src/physics/engine/rigid_dem.cpp"]
WORLD = ["src/world/world.cpp", "src/world/rock_gen.cpp", "src/world/planet_stream.cpp", "src/world/drainage.cpp",
         "src/physics/engine/planet.cpp"]
PLANTS = ["src/physics/engine/foliage.cpp", "src/physics/engine/ecology.cpp", *MOTION]
COAST = ["src/physics/engine/coastal.cpp", "src/physics/engine/physics_engine.cpp",
         "src/physics/engine/fluid_grid.cpp", "src/core/params.cpp", "-ffunction-sections",
         "-fdata-sections", "-Wl,--gc-sections"]
CASES = {
    "checkpoint": ["tests/checkpoint.cpp", "src/sim/checkpoint.cpp", "src/core/params.cpp",
                   "src/physics/engine/mechanics.cpp", "src/physics/engine/fabric.cpp", *PLANTS,
                   "src/physics/engine/fracture_gas.cpp", "src/sim/atmosphere.cpp",
                   "src/physics/engine/weather3d.cpp",
                   "src/physics/engine/carbonate_field.cpp", "src/physics/engine/carbonate.cpp",
                   "-ffunction-sections", "-Wl,--gc-sections"],
    "targets": ["tests/target_budget.cpp"],
    "state_block": ["tests/state_block.cpp"],
    "detail": ["tests/detail.cpp"],
    "frustum": ["tests/frustum.cpp"],
    "shadows": ["tests/shadow_clipmaps.cpp"],
    "fabric": ["tests/fabric.cpp","src/physics/engine/fabric.cpp",*MOTION],
    "canopy_mesh": ["tests/foliage_geometry.cpp"],
    "plant_detail": ["tests/plant_detail.cpp", *PLANTS],
    "plant_archive": ["tests/plant_archive.cpp", *PLANTS],
    "branch_fracture": ["tests/branch_fracture.cpp", *PLANTS],
    "branch_tool": ["tests/branch_tool.cpp", *PLANTS],
    "tissue": ["tests/tissue.cpp",*PLANTS],
    "succession": ["tests/succession.cpp","src/physics/engine/succession.cpp",*PLANTS],
    "canopy_topology": ["tests/canopy_topology.cpp", *PLANTS],
    "aggregate": ["tests/rock_aggregate.cpp", *WORLD],
    "column": ["tests/material_column.cpp"],
    "fracture": ["tests/fracture.cpp", *WORLD],
    "fracture_gas": ["tests/fracture_gas.cpp","src/physics/engine/fracture_gas.cpp",*WORLD],
    "groundwater": ["tests/groundwater.cpp",*PLANTS],
    "hydrology": ["tests/hydrology.cpp"],
    "thermal_grid": ["tests/thermal_grid.cpp"],
    "impulse_tiles": ["tests/impulse_tiles.cpp"],
    "planet": ["tests/planet_stream.cpp", *WORLD],
    "drainage": ["tests/drainage.cpp", "src/world/drainage.cpp", "src/physics/engine/planet.cpp"],
    "river_chart": ["tests/river_chart.cpp", *WORLD],
    "grip": ["tests/grip.cpp"],
    "surf": ["tests/surf_sound.cpp", *AUDIO],
    "audio_plumes": ["tests/audio_plumes.cpp", *AUDIO],
    "ecology": ["tests/ecology.cpp", *PLANTS],
    "orbit": ["tests/orbit.cpp", "src/physics/engine/orbit.cpp", "src/physics/engine/planet.cpp",
              "src/sim/mission.cpp", "src/core/params.cpp"],
    "motion": ["tests/scene_motion.cpp", *MOTION],
    "contact_sleep": ["tests/contact_sleep.cpp", *MOTION],
    "droplets": ["tests/droplets.cpp", "src/physics/engine/weather3d.cpp"],
    "atmosphere": ["tests/atmosphere.cpp", "src/sim/atmosphere.cpp", "src/physics/engine/weather3d.cpp"],
    "radiometry": ["tests/radiometry.cpp", "src/render/radiometry.cpp", "src/physics/engine/optics.cpp",
                   "src/physics/engine/spectral_rt.cpp"],
    "carbonate": ["tests/carbonate.cpp", "src/physics/engine/carbonate.cpp"],
    "carbonate_field": ["tests/carbonate_field.cpp", "src/physics/engine/carbonate_field.cpp",
                        "src/physics/engine/carbonate.cpp"],
    "fragments": ["tests/fragment_motion.cpp", *MOTION],
    "settings": ["tests/settings_input.cpp", "src/ui/settings.cpp", "src/ui/ui.cpp", "src/core/params.cpp"],
    "hud": ["tests/hud_upload.cpp", "src/ui/ui.cpp"],
    "scenes": ["tests/scene_seed.cpp", *WORLD],
    "player": ["tests/player.cpp", *PLANTS],
    "foliage": ["tools/physics/foliage_test.cpp", *PLANTS],
    "salt": ["tools/physics/rock_salt_test.cpp"],
    "weather": ["tools/audio/weather_test.cpp", *AUDIO],
    "audio": ["tools/audio/audio_test.cpp", *AUDIO],
    "coast": ["tools/physics/coastal_test.cpp", *COAST],
    "rock_wake": ["tests/rock_wake.cpp", *COAST],
    "river_inlet": ["tests/river_inlet.cpp", *COAST],
    "cpu_coast_archive": ["tests/cpu_coast_archive.cpp", *COAST],
    "coast_remap": ["tests/coast_remap.cpp", *COAST],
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
