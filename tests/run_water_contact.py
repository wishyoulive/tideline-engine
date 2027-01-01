"""Link and exercise both coast backends after a Linux build.py build."""
import os
from pathlib import Path
import subprocess

root = Path(__file__).resolve().parents[1]
objects = sorted(p for p in (root / "build/obj").glob("*.o") if p.name != "src_main.cpp.o")
if not objects:
    raise SystemExit("Run python3 build.py first")
single = ("ray_toggle", "dry_coast", "forest_scene", "spray_deposition", "foam_capacity",
          "surf_spray", "shorebird_scene", "provision_scene")
for case in ("water_contact", "pore_scene", "rock_fall_scene", "branch_scene", "grip_scene", "surface_window",
             "river_surface", "earthwork_scene", *single):
    binary = root / "build" / case
    subprocess.run([os.getenv("CXX", "c++"), "-std=c++20", "-O2", "-DTL_HEADLESS",
                    "-I", "src", "-isystem", "third_party", f"tests/{case}.cpp",
                    *objects, "-ldl", "-pthread", "-o", binary], cwd=root, check=True)
    for options in ([[]] if case in single else [[], ["cpu"]]):
        subprocess.run([binary, *options], cwd=root, check=True)
