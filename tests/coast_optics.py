#!/usr/bin/env python3
"""Check the actual GPU-rendered Snell window and submerged seabed."""
from math import acos, cos, degrees, radians
from pathlib import Path
import argparse
import subprocess
from statistics import pstdev
import tempfile

from run_swash_tests import EXE, read_png


def capture(exe, out, elevation, pitch, parameters=""):
    commands = (f"set sun.azimuth 0; set sun.elevation {elevation}; "
                f"set sky.clouds 0; set post.grain 0; {parameters}")
    cmd = [exe, "--seed", "1337", "--shot", str(out), "--width", "640", "--height", "360",
           "--camera", "0", "-1.8", "-44", "0", str(pitch),
           "--exec", commands, "--warmup", "4"]
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    if result.returncode:
        raise RuntimeError(result.stdout + result.stderr)
    image = read_png(str(out))
    assert (image["w"], image["h"]) == (640, 360)
    data, stride = image["data"], image["c"]
    return [sum(data[j:j+3]) / 765.0 for j in range(0, len(data), stride)]


def shaft_patch(exe, folder, strength):
    # A shadowed boulder below the sun in the reference view. Subtract the
    # same shot with shafts off so intrinsic roughness does not count as noise.
    out = folder / f"shaft-{strength}.png"
    subprocess.run([exe, "--seed", "1337", "--preset", "1", "--width", "1280",
                    "--height", "720", "--warmup", "6", "--shot", str(out),
                    "--exec", f"set post.godrays {strength}"], check=True, timeout=120,
                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    frame = read_png(str(out))
    pixels, stride = frame["data"], frame["c"]
    offsets = ((y * 1280 + x) * stride for y in range(310, 385) for x in range(385, 438))
    return [sum(pixels[i:i+3]) / 765.0 for i in offsets]


def check(exe, folder):
    lit = shaft_patch(exe, folder, 0.35)
    dark = shaft_patch(exe, folder, 0)
    variation = pstdev(a - b for a, b in zip(lit, dark))
    assert variation < 0.012, variation
    print(f"PASS  Sun shaft variation over shadowed rock {variation:.5f}")

    sun = 58.0
    pitch = degrees(acos(cos(radians(sun)) / 1.333))
    calm = "set ocean.swell 0; set wind.speed 0; set ocean.choppiness 0"
    window = capture(exe, folder / "window.png", sun, pitch, calm)
    peak = max(window)
    y, x = divmod(window.index(peak), 640)
    assert abs(x - 319.5) < 4 and abs(y - 179.5) < 4, (x, y)
    assert peak > 0.70 and peak > window[180*640 + 380] + 0.10, peak
    print(f"PASS  Apparent sun at ({x}, {y}) with pitch {pitch:.3f} degrees")

    no_flare = capture(exe, folder / "no_flare.png", sun, pitch,
                       calm + "; set post.flare 0; set post.godrays 0")
    delta = max(abs(a - b) for a, b in zip(window, no_flare))
    assert delta <= 1.0 / 255.0, delta
    print(f"PASS  Air-space effects underwater, max change {delta:.5f}")

    # Aim at the location of the old spurious cyan solar reflection.
    bed = capture(exe, folder / "bed.png", 12, -18)
    assert 0.015 < sum(bed) / len(bed) and max(bed) < 0.45, max(bed)
    print(f"PASS  Submerged sand, brightest RGB mean {max(bed):.3f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", default=EXE)
    with tempfile.TemporaryDirectory() as tmp:
        check(parser.parse_args().exe, Path(tmp))
