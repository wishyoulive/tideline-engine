#!/usr/bin/env python3
"""Check canopy silhouette, wind, LOD and culling on the actual Vulkan paths."""
import argparse
from pathlib import Path
import re
import subprocess
import tempfile

from run_swash_tests import EXE, read_png


W, H = 480, 270


def capture(exe, directory, name, camera, settings=""):
    path = directory / f"{name}.png"
    commands = (
        "set swash.enabled 0; set post.grain 0; set post.flare 0; set post.bloom 0; "
        "set post.godrays 0; set sky.clouds 0; set sun.elevation 32; set sun.azimuth -66; "
        "set wind.speed 7; set wind.angle 1.25; " + settings
    )
    result = subprocess.run(
        [str(exe), "--preset", "4", "--seed", "1337", "--width", str(W), "--height", str(H),
         "--warmup", "0", "--shot", str(path), "--camera", *map(str, camera), "--exec", commands],
        capture_output=True, text=True, timeout=120)
    if result.returncode:
        raise RuntimeError(result.stdout + result.stderr)
    image = read_png(str(path))
    assert (image["w"], image["h"]) == (W, H)
    data, channels = image["data"], image["c"]
    stats = re.search(r"canopy_groups=(\d+),(\d+)", result.stderr)
    groups = tuple(map(int, stats.groups())) if stats else (0, 0)
    return bytes(c for i in range(0, len(data), channels) for c in data[i:i+3]), groups


def error(a, b):
    return sum(abs(x-y) for x, y in zip(a, b)) / (255 * len(a))


def check(exe, folder):
    # Freeze the CPU clock before its first plant tick. The wind response here
    # exercises the vertex stage independently of the slower trunk solver.
    eye = (-4.7, 3.64, 34, -8, 4)
    still, _ = capture(exe, folder, "still", eye, "set foliage.windResponse 0")
    moving, _ = capture(exe, folder, "wind", eye)
    empty, _ = capture(exe, folder, "empty", eye, "set foliage.enabled 0")
    # The upper half of this camera is above the terrain and cast shadows.
    upper = 3 * W * (H//2)
    mask = [i for i in range(0, upper, 3)
            if sum(abs(still[i+j]-empty[i+j]) for j in range(3)) > 75]
    coverage = len(mask) / (upper//3)
    leaves = sum(still[i+1] > max(still[i], still[i+2])+4 for i in mask)
    green = leaves / max(1, len(mask))
    change = error(still[:upper], moving[:upper])
    print(f"Canopy cover {coverage:.3f}, green fraction {green:.3f}, wind response {change:.5f}")
    assert 0.08 < coverage < 0.90 and green > 0.22 and change > 0.002

    # A near-vertical camera used to reject most of the visible trees.
    overhead = (-8, 26, 27, 0, -86)
    clipped, groups = capture(exe, folder, "overhead", overhead)
    full, _ = capture(exe, folder, "unculled", overhead, "set render.culling 0")
    difference = error(clipped, full)
    print(f"Overhead culling error {difference:.7f}, visible groups {sum(groups)}")
    assert sum(groups) >= 3 and difference < 0.0005

    # The same physical canopy should fill the same image when distant knots
    # are coarsened. Verify a coarse group was actually drawn.
    hill = (-8, 21, 75, 0, -18)
    far, groups = capture(exe, folder, "coarse", hill)
    reference, exact = capture(exe, folder, "full", hill, "set lod.enabled 0")
    difference = error(far, reference)
    print(f"LOD error {difference:.6f}, reduced groups {groups[1]}, full {exact[0]}")
    assert groups[1] > 0 and exact[0] >= 3 and exact[1] == 0 and difference < 0.025


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--exe", type=Path, default=Path(EXE))
    parser.add_argument("--output", type=Path, help="Keep comparison PNGs in this directory")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        out = args.output or Path(work)
        out.mkdir(exist_ok=True, parents=True)
        check(args.exe.resolve(), out)
    print("PASS foliage silhouettes, wind, steep views and detail convergence")


if __name__ == "__main__":
    main()
