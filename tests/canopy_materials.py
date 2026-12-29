#!/usr/bin/env python3
"""Check close-up organ detail, small camera motions, and minification on Vulkan."""
import argparse
from pathlib import Path
from statistics import mean, median
import subprocess
import tempfile

from run_swash_tests import EXE, read_png


def capture(exe, out, name, yaw=10.0, scale=1):
    width, height = 1280 // scale, 720 // scale
    path = out / (name + ".png")
    result = subprocess.run([
        str(exe), "--seed", "1337", "--preset", "1", "--width", str(width),
        "--height", str(height), "--warmup", "0", "--bench", "1", "--shot", str(path),
        "--camera", "-9.7967634", "5.566783", "47.144627", str(yaw), "-21",
        "--exec", "set swash.enabled 0; set post.grain 0; set wind.speed 0; "
                  "set sun.elevation 37; set sun.azimuth 130; set sun.intensity 6",
    ], capture_output=True, text=True, timeout=120)
    if result.returncode:
        raise RuntimeError(result.stdout + result.stderr)
    image = read_png(str(path))
    assert (image["w"], image["h"]) == (width, height)
    data, channels = image["data"], image["c"]

    def pixel(x, y):
        at = (y * width + x) * channels
        return data[at:at + 3]

    return pixel


def brightness(rgb):
    r, g, b = rgb
    return (r + 2*g + b) * 0.25


def measure(pixel, points, mask, offsets):
    # Remove smooth gradients and exclude the silhouette. On the thin stem
    # sample along the axis so parallel longitudinal stripes score very low.
    detail = []
    interior = []
    for x, y in points:
        centre = pixel(x, y)
        local = [pixel(x + dx, y + dy) for dx, dy in offsets]
        if mask(*centre) and all(mask(*p) for p in local):
            value = brightness(centre)
            detail.append(abs(value - mean(map(brightness, local))) / max(16, value))
            interior.append((x, y))
    assert detail, "Expected close-up tissue within the camera patch"
    return median(detail), interior


def check(exe, out):
    full = capture(exe, out, "close")
    moved = capture(exe, out, "subpixel", yaw=10.013)
    half = capture(exe, out, "half", scale=2)

    # Foreground blade below the flower, then the upright stem to its right.
    leaf, lamina = measure(
        full,
        ((x, y) for y in range(429, 516) for x in range(135, 286)),
        lambda r, g, b: g > max(r, b) + 14,
        [(0, -3), (0, 3), (-3, 0), (3, 0)])
    bark, stem = measure(
        full,
        ((round(379 + 0.122*y) + dx, y) for y in range(85, 262) for dx in range(-8, 8)),
        lambda r, g, b: r > g + 8 and g > b + 8,
        [(0, -3), (0, 3)])
    print(f"Median relative contrast on {len(lamina)} leaf pixels {leaf:.4f}, "
          f"{len(stem)} stem pixels {bark:.4f}")

    assert len(lamina) > 7500 and len(stem) > 1200

    # At a 56-degree field of view this yaw change shifts both patches by
    # a fraction of a pixel. Compare the smaller render to a 2x2 box filter.
    for label, points in (("leaf", lamina), ("stem", stem)):
        motion = mean(abs(brightness(full(x, y)) - brightness(moved(x, y))) for x, y in points)
        errors = []
        for x, y in points:
            if x % 2 or y % 2:
                continue
            ref = mean(brightness(full(x+i, y+j)) for i in (0, 1) for j in (0, 1))
            errors.append(abs(brightness(half(x//2, y//2)) - ref))
        print(f"{label} mean code value change with yaw {motion:.3f}, half resolution {mean(errors):.3f}")
        assert 0.04 < motion < 5.0 and mean(errors) < 8.0

    assert 0.018 < leaf < 0.080 and 0.030 < bark < 0.150


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--exe", type=Path, default=Path(EXE))
    parser.add_argument("--output", type=Path, help="Keep the rendered frames")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        out = args.output or Path(work)
        out.mkdir(parents=True, exist_ok=True)
        check(args.exe.resolve(), out)
    print("PASS broad leaf and bark detail, camera stability and minification")
