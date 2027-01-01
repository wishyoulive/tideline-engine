#!/usr/bin/env python3
"""Compile and run the lightweight CPU regression tests on Linux without a GPU."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
import time
import os
import subprocess

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from build import up_to_date, write_command

OUT = ROOT / "build" / "features"
AUDIO = ["src/audio/audio.cpp", "src/audio/acoustics.cpp", "src/core/params.cpp"]
AIR = ["src/sim/atmosphere.cpp", "src/sim/regional_weather.cpp", "src/sim/marine_aerosol.cpp",
       "src/physics/engine/weather3d.cpp"]
MOTION = ["src/physics/engine/scene_motion.cpp", "src/physics/engine/rigid_dem.cpp"]
WORLD = ["src/world/world.cpp", "src/world/rock_gen.cpp", "src/world/planet_stream.cpp", "src/world/drainage.cpp",
         "src/physics/engine/planet.cpp", "src/world/surface_chart.cpp",
         "src/world/surface_route.cpp", "src/world/surface_relief.cpp", "src/world/surface_river.cpp"]
PLANTS = ["src/physics/engine/foliage.cpp", "src/physics/engine/ecology.cpp",
          "src/physics/engine/shorebird.cpp", *MOTION]
COAST = ["src/physics/engine/coastal.cpp", "src/physics/engine/physics_engine.cpp",
         "src/physics/engine/fluid_grid.cpp", "src/core/params.cpp", "-ffunction-sections",
         "-fdata-sections", "-Wl,--gc-sections"]
CASES = {
    "checkpoint": ["tests/checkpoint.cpp", "src/sim/checkpoint.cpp", "src/core/params.cpp",
                   "src/physics/engine/mechanics.cpp", "src/physics/engine/fabric.cpp", *PLANTS,
                   "src/physics/engine/fracture_gas.cpp", *AIR,
                   "src/physics/engine/carbonate_field.cpp", "src/physics/engine/carbonate.cpp",
                   "-ffunction-sections", "-Wl,--gc-sections"],
    "targets": ["tests/target_budget.cpp"],
    "state_block": ["tests/state_block.cpp"],
    "detail": ["tests/detail.cpp"],
    "frustum": ["tests/frustum.cpp"],
    "shadows": ["tests/shadow_clipmaps.cpp"],
    "sun_pages": ["tests/sun_pages.cpp"],
    "fabric": ["tests/fabric.cpp","src/physics/engine/fabric.cpp",*MOTION],
    "camp_frame": ["tests/camp_frame.cpp","src/physics/engine/fabric.cpp",*MOTION],
    "canopy_mesh": ["tests/foliage_geometry.cpp"],
    "canopy_upload": ["tests/canopy_upload.cpp", *PLANTS],
    "plant_detail": ["tests/plant_detail.cpp", *PLANTS],
    "plant_workers": ["tests/plant_workers.cpp", *PLANTS],
    "plant_archive": ["tests/plant_archive.cpp", *PLANTS],
    "branch_fracture": ["tests/branch_fracture.cpp", *PLANTS],
    "branch_tool": ["tests/branch_tool.cpp", *PLANTS],
    "tissue": ["tests/tissue.cpp",*PLANTS],
    "juvenile": ["tests/juvenile.cpp", "src/physics/engine/succession.cpp", *PLANTS],
    "succession": ["tests/succession.cpp","src/physics/engine/succession.cpp",*PLANTS],
    "river_sedge": ["tests/river_sedge.cpp","src/physics/engine/succession.cpp",
                    "src/world/surface_plants.cpp",*WORLD,*PLANTS],
    "stand_competition": ["tests/stand_competition.cpp", "src/render/forest_view.cpp",
                          "src/physics/engine/succession.cpp", *PLANTS],
    "canopy_topology": ["tests/canopy_topology.cpp", *PLANTS],
    "aggregate": ["tests/rock_aggregate.cpp", *WORLD],
    "scene_triangles": ["tests/scene_triangles.cpp", "src/render/scene_triangles.cpp", *WORLD],
    "rock_support": ["tests/rock_support.cpp", "src/world/rock_support.cpp", *WORLD],
    "rock_dynamics": ["tests/rock_dynamics.cpp", "src/world/rock_support.cpp",
                      "src/world/rock_dynamics.cpp", *WORLD],
    "column": ["tests/material_column.cpp"],
    "fracture": ["tests/fracture.cpp", *WORLD],
    "fracture_gas": ["tests/fracture_gas.cpp","src/physics/engine/fracture_gas.cpp",*WORLD],
    "groundwater": ["tests/groundwater.cpp",*PLANTS],
    "hydrology": ["tests/hydrology.cpp"],
    "thermal_grid": ["tests/thermal_grid.cpp"],
    "impulse_tiles": ["tests/impulse_tiles.cpp"],
    "planet": ["tests/planet_stream.cpp", *WORLD],
    "surface_chart": ["tests/surface_chart.cpp", *WORLD],
    "surface_river": ["tests/surface_river.cpp", *WORLD],
    "river_mesh": ["tests/river_mesh.cpp", "src/render/river_mesh.cpp", *WORLD],
    "surface_plants": ["tests/surface_plants.cpp", "src/world/surface_plants.cpp", *WORLD, *PLANTS],
    "forest_stand": ["tests/forest_stand.cpp", "src/world/forest_stand.cpp", "src/world/surface_plants.cpp", *WORLD, *PLANTS],
    "forest_view": ["tests/forest_view.cpp", "src/render/forest_view.cpp", "src/physics/engine/succession.cpp", *PLANTS],
    "forest_mesh": ["tests/forest_mesh.cpp", "src/render/forest_mesh.cpp"],
    "tree_form": ["tests/tree_form.cpp", "src/render/forest_mesh.cpp",
                  "src/physics/engine/woody_contact.cpp", *PLANTS],
    "ground_mesh": ["tests/ground_mesh.cpp", "src/render/ground_mesh.cpp"],
    "seabed_light": ["tests/seabed_light.cpp", "src/render/radiometry.cpp",
                     "src/physics/engine/optics.cpp", "src/physics/engine/spectral_rt.cpp"],
    "ground_cover": ["tests/ground_cover.cpp", "src/world/ground_cover.cpp", *WORLD],
    "litter": ["tests/litter.cpp", "src/render/litter.cpp"],
    "woody_contact": ["tests/woody_contact.cpp", "src/physics/engine/woody_contact.cpp", *PLANTS],
    "drainage": ["tests/drainage.cpp", "src/world/drainage.cpp", "src/physics/engine/planet.cpp"],
    "surface_route": ["tests/surface_route.cpp", "src/world/surface_route.cpp", "src/physics/engine/planet.cpp"],
    "earthworks": ["tests/earthworks.cpp", "src/world/earthworks.cpp", "src/world/surface_route.cpp",
                   "src/physics/engine/planet.cpp"],
    "surface_relief": ["tests/surface_relief.cpp", "src/world/surface_relief.cpp",
                       "src/world/surface_route.cpp", "src/physics/engine/planet.cpp"],
    "river_chart": ["tests/river_chart.cpp", *WORLD],
    "grip": ["tests/grip.cpp"],
    "grip_mesh": ["tests/grip_mesh.cpp"],
    "surf": ["tests/surf_sound.cpp", *AUDIO],
    "audio_plumes": ["tests/audio_plumes.cpp", *AUDIO],
    "surf_spectrum": ["tests/surf_spectrum.cpp", *AUDIO],
    "contact_sound": ["tests/contact_sound.cpp", *AUDIO],
    "ecology": ["tests/ecology.cpp", *PLANTS],
    "shorebird": ["tests/shorebird.cpp", "src/physics/engine/succession.cpp", *PLANTS],
    "foraging": ["tests/foraging.cpp", *PLANTS],
    "orbit": ["tests/orbit.cpp", "src/physics/engine/orbit.cpp", "src/physics/engine/planet.cpp",
              "src/sim/mission.cpp", "src/core/params.cpp"],
    "motion": ["tests/scene_motion.cpp", *MOTION],
    "contact_sleep": ["tests/contact_sleep.cpp", *MOTION],
    "droplets": ["tests/droplets.cpp", "src/physics/engine/weather3d.cpp"],
    "cloud_light": ["tests/cloud_light.cpp", "src/physics/engine/cloud_light.cpp"],
    "droplet_phase": ["tests/droplet_phase.cpp", "src/physics/engine/droplet_phase.cpp",
                      "src/physics/engine/spectral_rt.cpp"],
    "weather_projection": ["tests/weather_projection.cpp", "src/physics/engine/weather3d.cpp"],
    "atmosphere": ["tests/atmosphere.cpp", *AIR],
    "regional_weather": ["tests/regional_weather.cpp", *AIR],
    "photochemistry": ["tests/photochemistry.cpp", "src/physics/engine/thermo_db.cpp", *AIR],
    "aerosol": ["tests/aerosol.cpp", *AIR],
    "radiometry": ["tests/radiometry.cpp", "src/render/radiometry.cpp", "src/physics/engine/optics.cpp",
                   "src/physics/engine/spectral_rt.cpp"],
    "carbonate": ["tests/carbonate.cpp", "src/physics/engine/carbonate.cpp"],
    "carbonate_field": ["tests/carbonate_field.cpp", "src/physics/engine/carbonate_field.cpp",
                        "src/physics/engine/carbonate.cpp"],
    "carbonate_cache": ["tests/carbonate_cache.cpp", "src/physics/engine/carbonate_field.cpp",
                        "src/physics/engine/carbonate.cpp"],
    "fragments": ["tests/fragment_motion.cpp", *MOTION],
    "settings": ["tests/settings_input.cpp", "src/ui/settings.cpp", "src/ui/ui.cpp", "src/core/params.cpp"],
    "hud": ["tests/hud_upload.cpp", "src/ui/ui.cpp"],
    "scenes": ["tests/scene_seed.cpp", *WORLD],
    "player": ["tests/player.cpp", *PLANTS],
    "nutrition": ["tests/nutrition.cpp", "src/physics/engine/carbonate.cpp"],
    "provisions": ["tests/provisions.cpp", "src/physics/engine/carbonate.cpp"],
    "foliage": ["tools/physics/foliage_test.cpp", *PLANTS],
    "salt": ["tools/physics/rock_salt_test.cpp"],
    "weather": ["tools/audio/weather_test.cpp", *AUDIO],
    "audio": ["tools/audio/audio_test.cpp", *AUDIO],
    "moving_acoustics": ["tests/moving_acoustics.cpp", "src/render/moving_mesh.cpp", *AUDIO],
    "acoustic_diffraction": ["tests/acoustic_diffraction.cpp", "src/audio/acoustics.cpp", "src/render/moving_mesh.cpp"],
    "coast": ["tools/physics/coastal_test.cpp", *COAST],
    "ocean_edges": ["tests/ocean_edges.cpp", *COAST],
    "rock_wake": ["tests/rock_wake.cpp", *COAST],
    "river_inlet": ["tests/river_inlet.cpp", *COAST],
    "cpu_coast_archive": ["tests/cpu_coast_archive.cpp", *COAST],
    "coast_remap": ["tests/coast_remap.cpp", *COAST],
}
CASES["region_cache"] = ["tests/region_cache.cpp", *CASES["checkpoint"][1:]]
CASES["provision_exchange"] = ["tests/provision_exchange.cpp", *CASES["checkpoint"][1:]]
CASES["dissolved_oxygen"] = ["tests/dissolved_oxygen.cpp", *CASES["checkpoint"][1:]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suites", nargs="*", help="suite names, default all")
    parser.add_argument("--list", action="store_true", help="list suites and exit")
    parser.add_argument("--clean", action="store_true", help="recompile all selected objects")
    parser.add_argument("--jobs", type=int, default=int(os.getenv("TIDELINE_JOBS", min(3, os.cpu_count() or 1))))
    args = parser.parse_args()
    if args.list:
        print(*CASES, sep="\n")
        return
    names = list(dict.fromkeys(args.suites)) or list(CASES)
    if missing := [name for name in names if name not in CASES]:
        parser.error("unknown suites " + ", ".join(missing))
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    obj = OUT / "obj"
    obj.mkdir(parents=True, exist_ok=True)
    compiler = os.environ.get("CXX", "c++")

    def compile_one(source, flags):
        # Different section options affect symbol retention. Never share an
        # object across those variants even if the source file is identical.
        variant = "".join("_" + x.lstrip("-") for x in flags)
        target = str(obj / (source.replace("/", "_") + variant + ".o"))
        cmd = [compiler, "-std=c++20", "-O2", "-pthread", "-I", str(ROOT / "src"),
               "-isystem", str(ROOT / "third_party"), *flags, "-MD", "-MF", target+".d",
               "-c", str(ROOT / source), "-o", target]
        if args.clean or not up_to_date(target, cmd):
            Path(target+".cmd").unlink(missing_ok=True)
            start = time.time_ns()
            subprocess.run(cmd, cwd=ROOT, check=True)
            write_command(target, cmd, start)
        return target

    # Build each distinct translation unit once. Tests still run serially in
    # declaration order so their fixtures and generated files cannot race.
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        tasks, links = {}, {}
        for name in names:
            flags = tuple(x for x in CASES[name] if x.startswith("-f"))
            sources = [x for x in CASES[name] if not x.startswith("-")]
            for source in sources:
                key = source, flags
                if key not in tasks:
                    tasks[key] = pool.submit(compile_one, *key)
            links[name] = ([tasks[source, flags] for source in sources],
                           [x for x in CASES[name] if x.startswith("-Wl,")])
        print(f"Checking {len(tasks)} translation units for {len(names)} suites", flush=True)
        for name in names:
            print(f"Building {name}", flush=True)
            objects, linker = links[name]
            binary = OUT / name
            subprocess.run([compiler, *(job.result() for job in objects), *linker, "-pthread",
                            "-o", binary], cwd=ROOT, check=True)
            params = ["--out", OUT / "wav"] if name == "audio" else []
            subprocess.run([binary, *params], cwd=OUT, check=True)
    print(f"All {len(names)} CPU suites passed")


if __name__ == "__main__":
    main()
