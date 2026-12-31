#!/usr/bin/env python3
"""Exercise the headless Vulkan cloud renderer with paired views of the same volume."""
import argparse
from pathlib import Path
import subprocess
import tempfile

from run_swash_tests import EXE, read_png

WIDTH, HEIGHT = 384, 216


def capture(exe, folder, name, camera, options, site=()):
    shot = folder / (name + ".png")
    settings = ("set swash.enabled 0; set post.grain 0; set post.flare 0; set post.godrays 0; "
                "set post.bloom 0; set post.vignette 0; set sun.elevation 35; set sun.azimuth 45; "
                "set sky.clouds 0.45; " + options)
    proc = subprocess.run([str(exe), "--seed", "1337", "--preset", "1", "--warmup", "0",
                           "--width", str(WIDTH), "--height", str(HEIGHT), "--shot", str(shot),
                           *site, "--camera", *map(str, camera), "--exec", settings, "--validate"],
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
    if proc.returncode or "VUID-" in proc.stdout or "Validation Error" in proc.stdout:
        raise RuntimeError(proc.stdout)
    image = read_png(str(shot))
    assert (image["w"], image["h"]) == (WIDTH, HEIGHT)
    pixels, channels = image["data"], image["c"]
    return bytes(value for i in range(0, len(pixels), channels) for value in pixels[i:i+3])


def mae(a, b):
    return sum(abs(x - y) for x, y in zip(a, b)) / (255 * len(a))


def centre_light(frame):
    samples = []
    for y in range(HEIGHT//2 - 2, HEIGHT//2 + 2):
        for x in range(WIDTH//2 - 2, WIDTH//2 + 2):
            i = (y * WIDTH + x) * 3
            samples.append(sum(frame[i:i+3]) / 765)
    return max(samples)


def check(exe, folder):
    # Preset 1 exposes the first frame at 10 - 3 + 0.016 seconds.
    # Translate both wind and eye by the same displacement. Holding time
    # fixed preserves the vertical convective motion exactly.
    up = (0, 12, 0, 0, 65)
    flow = "set sky.cloud.windX 4; set sky.cloud.windZ 2"
    gust = "set sky.cloud.windX 20; set sky.cloud.windZ 10"
    rest = capture(exe, folder, "reference", up, flow)
    moving = capture(exe, folder, "gust", up, gust)
    track = capture(exe, folder, "tracking", (16*7.016, 12, 8*7.016, 0, 65), gust)
    error, movement = mae(rest, track), mae(rest, moving)
    print(f"Wind tracking error {error:.6f}, stationary observer change {movement:.5f}")
    assert error < 0.001 and movement > 0.01

    fast = capture(exe, folder, "low", up, flow + "; set render.quality 0")
    high = capture(exe, folder, "high", up, flow + "; set render.quality 2")
    low_err, mid_err = mae(fast, high), mae(rest, high)
    print(f"Mean RGB error against high detail, low {low_err:.5f}, medium {mid_err:.5f}")
    assert mid_err < low_err < 0.085 and mid_err < 0.045

    # The old aerial composite turned on 80 m below the condensation base
    # and marched a second, unrelated cloud volume over the first one.
    below = capture(exe, folder, "below", (0, 1169.8, 0, 0, 65), flow)
    above = capture(exe, folder, "above", (0, 1170.2, 0, 0, 65), flow)
    jump = mae(below, above)
    print(f"Mean RGB change over 40 cm of ascent {jump:.6f}")
    assert jump < 0.008

    sun = (0, 12, 0, 45, 35)
    clear = capture(exe, folder, "clear", sun, "set sky.clouds 0")
    overcast = capture(exe, folder, "overcast", sun, "set sky.clouds 1; set sky.cloud.density 0.02")
    lit, blocked = centre_light(clear), centre_light(overcast)
    print(f"Solar disc light, clear {lit:.4f}, overcast {blocked:.4f}")
    assert lit > 0.9 and lit - blocked > 0.1

    down = (0, 3680, 0, 0, -34)
    night = capture(exe, folder, "night", down, "set sun.intensity 0; set sky.clouds 1")
    brightness = sum(night) / (255 * len(night))
    print(f"Unilluminated cloud deck brightness {brightness:.6f}")
    assert brightness < 0.01
    sea = capture(exe, folder, "sea", down, "set sky.clouds 0; set sun.azimuth -45")
    patch = sea[len(sea)//2:]
    contrast = (sum(patch[2::3]) - sum(patch[::3])) / (255 * len(patch) / 3)
    print(f"Blue minus red over the sea from above the haze layer {contrast:.5f}")
    assert contrast > 0.10

    # Within a cloud slab the bank is only a few metres from the eye.
    # Integrating to the distant cloud exit painted white billows on it.
    site = ("--surface", "-11.72275642933", "-37.96850692575")
    bank = (-0.235, 1881.37, 9.016, -54.772, -9)
    common = "set sun.elevation 26; set sun.azimuth -10; set sky.clouds "
    clear = capture(exe, folder, "valley", bank, common + "0", site)
    mist = capture(exe, folder, "mist", bank, common + "0.16", site)
    def ground(image):
        return bytes(c for y in range(97, 137) for c in image[(y*WIDTH+48)*3:(y*WIDTH+216)*3])
    near = mae(ground(clear), ground(mist))
    sky = mae(clear[:WIDTH*64*3], mist[:WIDTH*64*3])
    print(f"Cloud contrast over the bank {near:.5f}, in the sky {sky:.5f}")
    assert near < 0.065 and sky > 0.004


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path, nargs="?", default=Path(EXE))
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        check(args.executable.resolve(), Path(tmp))
