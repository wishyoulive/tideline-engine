#!/usr/bin/env python3
"""Compare natural breakers, their motion and diffuse cloud light at eye level."""
import argparse
from pathlib import Path
import tempfile

import numpy as np

from run_swash_tests import EXE
from water_appearance import capture


def check(exe, folder):
    # Same seed, water, view and exposure. Disable the unrelated wake
    # source so floating foam has to come from the moving wave.
    camera = (-2, 1.595, 10.6, 10, -11.5)
    settings = {"swash.foam.C_rock": 0}

    def render(name, steps=100, **changes):
        return capture(exe, folder, name, camera, {**settings, **changes}, warmup=steps)

    clear = render("breaker")
    bare = render("unaerated", **{"swash.foamGen": 0})
    next_wave = render("advancing", 108)
    broken = render("broken", **{"sky.clouds": .45})
    deck = render("overcast", **{"sky.clouds": .95})

    # The advancing bore between the left and centre rocks. Check the
    # change due to gas so the bright sky or bare substrate cannot pass.
    def band(image):
        return image[150:202, 174:391].mean(axis=2)

    gain = band(clear)-band(bare)
    motion = np.abs(band(clear)-band(next_wave))
    print(f"breaker gain {gain.mean():.4f}, variation {gain.std():.4f}, "
          f"8-step change {motion.mean():.4f}")
    assert gain.mean() > .015 and gain.std() > .025
    assert (gain > .07).mean() > .08 and (gain < .02).mean() > .08
    assert .008 < motion.mean() < .35

    # The face of the foreground rock is in geometric shadow in all
    # three views. Cloud scattering should reduce its blue sky cast.
    shade = np.array([frame[122:154, 12:68].mean(axis=(0, 1))
                      for frame in (clear, broken, deck)])
    print("shaded RGB under clear, broken and overcast skies", shade.round(4))
    cast = shade[:, 2]-shade[:, 0]
    assert cast[0] > .025 and cast[1] < cast[0]-.015 and cast[2] < cast[0]-.025
    assert shade[1, 0] > shade[0, 0]+.01 and shade[2].mean() > .06


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=Path(EXE))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        output = args.out.resolve() if args.out else Path(tmp)
        output.mkdir(parents=True, exist_ok=True)
        check(args.exe.resolve(), output)
    print("PASS moving aerated breakers and diffuse cloud response")
