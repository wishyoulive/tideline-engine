"""Link and exercise both coast backends after a Linux build.py build."""
import os
from pathlib import Path
import subprocess

root = Path(__file__).resolve().parents[1]
binary = root / "build" / "water_contact"
objects = sorted(p for p in (root / "build/obj").glob("*.o") if p.name != "src_main.cpp.o")
if not objects:
    raise SystemExit("Run python3 build.py first")
subprocess.run([os.getenv("CXX", "c++"), "-std=c++20", "-O2", "-DTL_HEADLESS",
                "-I", "src", "-isystem", "third_party", "tests/water_contact.cpp",
                *objects, "-ldl", "-pthread", "-o", binary], cwd=root, check=True)
for options in ([], ["cpu"]):
    subprocess.run([binary, *options], cwd=root, check=True)
