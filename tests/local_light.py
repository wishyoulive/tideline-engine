#!/usr/bin/env python3
"""Check local light transport, material masks and camera stability on Vulkan."""
import argparse
from pathlib import Path
from statistics import fmean
import subprocess
from tempfile import TemporaryDirectory

from run_swash_tests import EXE, read_png


def check(exe, folder):
    def capture(name, mode, camera="-1.2 3.4 14.4 -14 -27", extra="", scale=1, quality=1):
        path = folder / (name + ".png")
        params = ("set ocean.tide -1; set sun.elevation 31; set sun.azimuth -50; "
                  "set swash.enabled 0; set sky.clouds 0; set foliage.enabled 0; "
                  "set refl.enabled 0; set post.grain 0; set post.bloom 0; "
                  f"set render.scale {scale}; set render.quality {quality}; "
                  f"set render.indirect {mode}" + extra)
        run = subprocess.run([str(exe), "--seed", "1337", "--preset", "1", "--validate",
                              "--width", "639", "--height", "359", "--warmup", "0",
                              "--camera", *camera.split(), "--shot", str(path), "--exec", params],
                             text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=150)
        if run.returncode or any(x in run.stdout for x in ("VUID-", "SYNC-HAZARD", "Validation Error")):
            raise RuntimeError(run.stdout)
        im = read_png(str(path))
        assert (im["w"], im["h"]) == (639, 359)
        data = im["data"]
        return bytes(data[i+j] for i in range(0, len(data), im["c"]) for j in range(3))

    def delta(before, after):
        return [b - a for a, b in zip(before, after)]

    off = capture("off", 0)
    short = capture("short", 1)
    fine = capture("fine", 2)
    assert short == capture("automatic", 3)
    assert capture("low", 3, quality=0) == capture("low_off", 0, quality=0)
    assert short != fine
    # The upper strip contains only sky and distant open water.
    assert off[:639*3*36] == short[:639*3*36] == fine[:639*3*36]
    effects = []
    for name, image in (("short", short), ("fine", fine)):
        change = delta(off, image)
        effects.append(change)
        dark = sum(v < -2 for v in change)
        tinted = sum(abs(change[i]-change[i+2]) > 2 for i in range(0, len(change), 3))
        print(f"{name} RGB range {min(change)}..{max(change)}, darker channels {dark}, "
              f"tinted pixels {tinted}, mean {fmean(map(abs,change)):.4f}")
        assert dark > 40 and tinted > 30
        assert -96 < min(change) and max(change) < 96
        assert 0.005 < fmean(map(abs,change)) < 3

    # Measure the change due to the lighting alone across a small yaw.
    moved = "-1.2 3.4 14.4 -13.987 -27"
    diff = delta(capture("move_off", 0, moved), capture("move", 2, moved))
    mean_motion = fmean(map(abs, delta(effects[1], diff)))
    print(f"Mean change in indirect component after a 0.013 degree turn {mean_motion:.5f}")
    assert mean_motion < 0.35

    for name, options in (("underwater", dict(camera="0 -1.8 -42 32 18")),
                          ("diagnostic", dict(extra="; set debug.view 2"))):
        assert capture(name, 2, **options) == capture(name + "_off", 0, **options)
    scaled = delta(capture("scaled_off", 0, scale=.61), capture("scaled", 2, scale=.61))
    assert 0.005 < fmean(map(abs,scaled)) < 3
    # With bloom enabled its horizontal blur buffer can be reused for
    # low-resolution exchange. Compare against the same bloom in each pair.
    for size in (0.5, 0.25):
        extra = f"; set post.bloom 0.5; set post.bloomScale {size}"
        base = capture(f"base_{size}", 0, extra=extra)
        reduced = capture(f"reduced_{size}", 1, extra=extra)
        assert base[:639*3*36] == reduced[:639*3*36]
        response = delta(base, reduced)
        magnitude = fmean(map(abs, response))
        error = fmean(map(abs, delta(response, effects[1])))
        print(f"{size:g} scale, mean change {magnitude:.5f}, error from detailed {error:.5f}")
        assert 0.005 < magnitude < 3 and error < 0.35
    print("PASS sky and water isolation, diagnostic bypass, native and scaled lighting")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=EXE)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        folder = args.output or Path(temp)
        folder.mkdir(parents=True, exist_ok=True)
        check(args.exe.resolve(), folder.resolve())
