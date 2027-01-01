#!/usr/bin/env python3
"""Vulkan checks for submerged irradiance, wave motion, filtering and salinity."""
from argparse import ArgumentParser
from pathlib import Path
import subprocess
import tempfile
import re

import numpy as np

from run_swash_tests import EXE, png_array, read_png


def check(exe, folder):
    # The camera faces a patch of unobstructed sand below the optical
    # surface. The three wavelengths and transmission come from Water.
    controls = ("set sky.clouds 0; set sun.elevation 55; set sun.azimuth -40; "
                "set post.grain 0; set post.flare 0; set post.godrays 0; set post.bloom 0; "
                "set foliage.enabled 0; set particles.dustDensity 0; set wind.speed 6; "
                "set swash.foamGen 0; set ocean.swell 0; set debug.view 24; ")

    def take(name, extra="", steps=1, scale=1):
        image = folder / (name + ".png")
        cmd = [str(exe), "--seed", "1337", "--camera", "3", "-0.68", "-16", "12", "-54",
               "--width", str(640*scale), "--height", str(360*scale), "--warmup", str(steps), "--validate",
               "--exec", controls+extra, "--shot", str(image)]
        result = subprocess.run(cmd, text=True, capture_output=True, timeout=180)
        if result.returncode or not image.exists() or re.search(
                r"VUID-|SYNC-HAZARD|Validation (Warning|Error)", result.stdout + result.stderr):
            raise RuntimeError(result.stdout + result.stderr)
        rgb = png_array(read_png(str(image)))
        # Exclude near and far frustum edges, keep a common world-space box.
        return rgb[60*scale:300*scale, 80*scale:560*scale]

    def mae(a, b):
        return np.abs(a-b).mean()

    def fine(a):
        # Shift by four pixels, short enough to reject the depth gradient.
        return mae(a[:,4:], a[:,:-4])

    light = take("light")
    flat = take("flat","set ocean.choppiness 0")
    broad = take("wide-disc","set shadow.sunRadius 2")
    next_frame = take("moving",steps=4)
    fresh = take("fresh","set ocean.salinity 0")
    sharp = fine(light)
    blur = fine(broad)
    movement = mae(light,next_frame)
    salinity = mae(light,fresh)
    print(f"Four-pixel contrast {sharp:.5f}, wide disc {blur:.5f}, flat {fine(flat):.5f}")
    print(f"Mean changes from 0.1 s of motion {movement:.5f} and fresh water {salinity:.5f}")
    assert sharp > .006 and sharp > 1.5*fine(flat)
    assert blur < .95*sharp
    assert .008 < movement < .35 and salinity > .0005

    large = take("large", scale=2)
    reference = large.reshape(light.shape[0],2,light.shape[1],2,3).mean(axis=(1,3))
    print(f"Twice-resolution error {mae(light,reference):.5f}")
    assert mae(light,reference) < .014

    no_wind = take("still","set wind.speed 0")
    airless = take("still-flat","set wind.speed 0; set ocean.choppiness 0")
    print(f"Calm control {mae(no_wind,airless):.6f}")
    assert mae(no_wind,airless) < .001


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--exe", type=Path, default=Path(EXE))
    cli.add_argument("--out", type=Path)
    args = cli.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        output = args.out.resolve() if args.out else Path(temp)
        output.mkdir(parents=True, exist_ok=True)
        check(args.exe.resolve(), output)
    print("PASS wave-focused seabed irradiance and footprint")
