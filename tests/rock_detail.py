#!/usr/bin/env python3
"""Check texture and light response on the Golden shore granite in Vulkan."""
import argparse
from pathlib import Path
from statistics import fmean
import subprocess
import tempfile

from run_swash_tests import EXE, read_png


# Interiors only. Exclude silhouette, solar glint, grass, wet line and sand.
SHORE = (266, 390, 224, 76)
FACE = (336, 232, 320, 176)
CLOSE = (-2.36, 1.45, 14.1, -30, -15)


def capture(exe, folder, name, camera=(), azimuth=None):
    path = folder / f"{name}.png"
    width, height = (960, 540) if camera else (1280, 720)
    params = "set render.scale 1; set post.grain 0"
    if azimuth is not None:
        params += (f"; set sun.elevation 28; set sun.azimuth {azimuth}; set sky.clouds 0"
                   "; set post.flare 0; set post.godrays 0")
    command = [str(exe), "--seed", "1729", "--preset", "1", "--warmup", "0",
               "--width", str(width), "--height", str(height), "--shot", str(path)]
    if camera:
        command += ["--camera", *map(str, camera)]
    result = subprocess.run([*command, "--exec", params], capture_output=True,
                            text=True, timeout=120)
    if result.returncode:
        raise RuntimeError(result.stdout + result.stderr)
    image = read_png(str(path))
    assert (image["w"], image["h"]) == (width, height)
    pixels, stride = image["data"], image["c"]

    def luma(x, y):
        i = (y*width+x)*stride
        return (54*pixels[i] + 183*pixels[i+1] + 19*pixels[i+2]) / 256

    x, y, w, h = FACE if camera else SHORE
    return [[luma(i, j) for i in range(x, x+w)] for j in range(y, y+h)]


def detail(patch):
    # Adjacent 4x4 blocks reject dither and isolated glints, while staying
    # small enough to measure centimetre relief instead of overall shading.
    rows = [[sum(sum(row[x:x+4]) for row in patch[y:y+4])/16
             for x in range(0, len(patch[0]), 4)] for y in range(0, len(patch), 4)]
    horizontal = fmean(abs(a-b) for row in rows for a, b in zip(row, row[1:]))
    vertical = fmean(abs(a-b) for p, q in zip(rows, rows[1:]) for a, b in zip(p, q))
    return (horizontal + vertical) * 0.5


def check(exe, folder):
    shore = capture(exe, folder, "shore")
    close = capture(exe, folder, "close", CLOSE)
    sun = capture(exe, folder, "sun", CLOSE, 118)
    cross = capture(exe, folder, "cross", CLOSE, -140)
    # Relative response to moving the light suppresses fixed pigment.
    # Regularise near-black pixels to avoid amplifying quantisation.
    relit = [[100*(a-b)/(a+b+10) for a, b in zip(p, q)] for p, q in zip(sun, cross)]
    for name, patch, low, high in (("shore", shore, 1.7, 7.0),
                                   ("close", close, 2.1, 9.0),
                                   ("sun", sun, 6.3, 17.0),
                                   ("relighting", relit, 4.6, 14.0)):
        value = detail(patch)
        print(f"{name} adjacent-block contrast {value:.2f} (expected {low} to {high})")
        assert low < value < high, f"{name} detail outside bounds ({value:.2f})"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=Path(EXE))
    parser.add_argument("--output", type=Path, help="Keep the four PNGs in this directory")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        output = args.output or Path(work)
        output.mkdir(exist_ok=True, parents=True)
        check(args.exe.resolve(), output.resolve())
    print("PASS Golden shore boulder detail and relighting")
