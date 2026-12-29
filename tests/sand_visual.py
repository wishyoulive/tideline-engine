#!/usr/bin/env python3
"""Exercise grain filtering, pore wetting and wind-oriented relief in Vulkan."""
import argparse
from pathlib import Path
from statistics import fmean
import subprocess
import tempfile

from run_swash_tests import EXE, read_png

W, H = 320, 180
CLOSE = (0, 0.568, 19, 0, -66)
WIND = (0, 1.72, 20, 0, -75)
WET = (4.3, 0.46, 12.0, 0, -72)
WIDE = (0, 8, 20, 0, -84)
SETTINGS = ("set post.grain 0; set post.flare 0; set post.godrays 0; set post.bloom 0; "
            "set post.vignette 0; set sun.elevation 34; set sun.azimuth -68; set sky.clouds 0; "
            "set particles.dustDensity 0; set foliage.enabled 0; set wind.speed 7; ")


def capture(exe, folder, name, camera, extra="", scale=1):
    path = folder / (name + ".png")
    cmd = [str(exe), "--seed", "1337", "--width", str(W*scale), "--height", str(H*scale),
           "--warmup", "1", "--shot", str(path), "--camera", *map(str, camera),
           "--exec", SETTINGS + extra]
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    if result.returncode:
        raise RuntimeError(result.stdout + result.stderr)
    return read_luma(path, scale)


def read_luma(path, scale):
    image = read_png(str(path))
    assert (image["w"], image["h"]) == (W*scale, H*scale)
    data, stride = image["data"], image["c"]
    # Same pixel centres and FOV. Integrate 2x2 blocks for the supersampled
    # reference so the comparison includes both irradiance and aliasing.
    levels = [(data[i] + 2*data[i+1] + data[i+2])*0.25 for i in range(0, len(data), stride)]
    if scale == 1:
        return levels
    return [(levels[i] + levels[i+1] + levels[i+2*W] + levels[i+2*W+1])*0.25
            for y in range(0, 2*H, 2) for i in range(y*2*W, (y+1)*2*W, 2)]


# Avoid clipping and edge pixels where the distant crop can include vegetation.
CROP = [y*W + x for y in range(H//4, 3*H//4) for x in range(W//4, 3*W//4)]


def mean(a):
    return fmean(a[i] for i in CROP)


def mae(a, b):
    return fmean(abs(a[i] - b[i]) for i in CROP)


def contrast(a):
    return fmean(abs(a[i] - a[i+1]) for i in CROP)


def check(exe, folder):
    close = capture(exe, folder, "close", CLOSE)
    large = capture(exe, folder, "large", CLOSE, scale=2)
    bias = abs(mean(close) - mean(large))
    error = mae(close, large)
    assert 50 < mean(close) < 247, mean(close)
    assert bias < 4.0 and error < 15.0, (bias, error)
    print(f"PASS  1x vs 2x ground view, luminance bias {bias:.2f}/255, MAE {error:.2f}/255")

    # A 10 micron translation is about one hundredth of a pixel here.
    # Limit grain shimmer from abrupt changes in level or site coverage.
    shift = (CLOSE[0]+1e-5, *CLOSE[1:])
    motion = mae(close, capture(exe, folder, "shift", shift))
    assert motion < 1.0, motion
    print(f"PASS  Subpixel camera motion, mean change {motion:.3f}/255")

    wet = capture(exe, folder, "wet", WET)
    dry = capture(exe, folder, "dry", WET, "set sand.wetness 0")
    darkening = mean(dry)-mean(wet)
    assert 4 < darkening < 96, (mean(dry), mean(wet))
    print(f"PASS  Pore saturation darkened the capillary fringe by {darkening:.2f}/255")

    def relief(name, angle, suffix=""):
        return capture(exe, folder, name, WIND, f"set debug.view 2; set wind.angle {angle}" + suffix)

    # Hold the camera, physical time and material constant. Changing wind alone
    # should redistribute bedform normals, leaving the bare matrix in place.
    active = mae(relief("wind0", 0), relief("wind1", 1.57079633))
    off = "; set sand.ripples 0"
    control = mae(relief("off0", 0, off), relief("off1", 1.57079633, off))
    assert active > control + 0.25 and control < 0.15, (active, control)
    print(f"PASS  Turning wind, normal response {active:.2f}/255, ripples off {control:.3f}/255")

    wide = capture(exe, folder, "wide", WIDE)
    near, far = contrast(close), contrast(wide)
    assert 2.0 < near < 40 and far < near*0.7, (near, far)
    print(f"PASS  Mean neighbour contrast fell from {near:.2f} to {far:.2f} / 255")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", default=EXE)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        check(args.exe, Path(work))
