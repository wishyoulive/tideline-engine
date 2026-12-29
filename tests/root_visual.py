#!/usr/bin/env python3
"""Check attached roots, excavation, burial and restoration on Linux Vulkan."""
import argparse
import os
from pathlib import Path
import subprocess
import tempfile

from run_swash_tests import read_png

ROOT = Path(__file__).resolve().parents[1]


def link():
    objects = sorted(p for p in (ROOT / "build/obj").glob("*.o") if p.name != "src_main.cpp.o")
    if not objects:
        raise SystemExit("Run python3 build.py first")
    binary = ROOT / "build/root_scene"
    subprocess.run([os.getenv("CXX", "c++"), "-std=c++20", "-O2", "-DTL_HEADLESS",
                    "-I", "src", "-isystem", "third_party", "tests/root_scene.cpp",
                    *objects, "-ldl", "-pthread", "-o", binary], cwd=ROOT, check=True)
    return binary


def image(folder, name):
    obj = read_png(str(folder / (name + ".png")))
    assert (obj["w"], obj["h"]) == (960, 540)
    data, channels = obj["data"], obj["c"]
    # Restrict comparisons to the root plate. The background includes ocean,
    # wind-driven blades and shadows from adjacent trees.
    return [sum(data[i:i+3]) / 3 for y in range(240, 482) for x in range(295, 688)
            for i in ((y*960+x)*channels,)]


def error(a, b):
    return sum(abs(x-y) for x, y in zip(a, b)) / (255*len(a))


def check(exe, folder):
    subprocess.run([exe.resolve(), folder.resolve()], cwd=ROOT, check=True, timeout=180)
    base = image(folder, "base")
    dig = image(folder, "excavated")
    cover = image(folder, "buried")
    culling = error(dig, image(folder, "unculled"))
    restore = error(base, image(folder, "restored"))
    print(f"Mean error with culling disabled {culling:.7f}, after backfill {restore:.7f}")
    assert culling < 0.0005 and restore < 0.0005

    # The low box is below the end of the old trunk, and the high box
    # covers the front root emerging from the sand. Count dark tissue
    # against nearby sand to account for overall exposure differences.
    def coverage(frame, x0, x1, y0, y1):
        def patch(a, b):
            return [frame[(y-240)*393 + x-295] for y in range(y0, y1) for x in range(a, b)]
        sand = sorted(patch(649, 687))
        threshold = 0.67 * sand[len(sand)//2]
        values = patch(x0, x1)
        return sum(v < threshold for v in values) / len(values)

    for frame, name in ((base, "base"), (dig, "excavated"), (cover, "buried")):
        high = coverage(frame, 452, 528, 280, 311)
        low = coverage(frame, 295, 688, 358, 482)
        print(f"{name} root coverage at collar {high:.4f}, below trunk {low:.4f}")
        if name == "base":
            assert high > 0.25 and low < 0.03
        elif name == "excavated":
            assert high > 0.25 and 0.035 < low < 0.28
        else:
            assert high < 0.065 and low < 0.03


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--exe", type=Path, help="Use an existing root_scene executable")
    parser.add_argument("--output", type=Path, help="Keep the five rendered frames")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        folder = args.output or Path(work)
        folder.mkdir(parents=True, exist_ok=True)
        check(args.exe or link(), folder)
    print("PASS root geometry, exposure, burial and culling")
