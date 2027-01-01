#!/usr/bin/env python3
"""Check the display resolve on odd-sized surfaces and in full resolution."""
import argparse
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from run_swash_tests import EXE, read_png


def check(exe, folder):
    width, height = 639, 359

    def render(name, mode=3, scale=.47, quality=1, grain=0, submerged=False, warmup=0):
        path = folder / (name + ".png")
        controls = (f"set render.upscale {mode}; set render.quality {quality}; set render.scale {scale}; "
                    f"set post.grain {grain}; set shadow.size 1024; set sky.clouds 0.51; set wind.speed 9; "
                    "set swash.enabled 0")
        camera = ["--camera", "0", "-1.2", "-42", "32", "18"] if submerged else []
        run = subprocess.run([str(exe), "--validate", "--width", str(width), "--height", str(height),
                              "--shot", str(path), "--preset", "1", "--warmup", str(warmup),
                              "--seed", "1337", *camera, "--exec", controls],
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=120)
        if run.returncode or re.search("VUID-|SYNC-HAZARD|Validation Error", run.stdout):
            raise RuntimeError(run.stdout)
        scene = re.search(r"scene (\d+)x(\d+)", run.stdout)
        assert scene and tuple(map(int, scene.groups())) == (round(width*scale), round(height*scale)), run.stdout
        pic = read_png(str(path))
        assert (pic["w"], pic["h"]) == (width, height)
        data = pic["data"]
        return bytes(x for i in range(0, len(data), pic["c"]) for x in data[i:i+3])

    def delta(a, b):
        return sum(abs(i-j) for i, j in zip(a, b)) / (255 * len(a))

    native = render("native", scale=1)
    assert native == render("native_reference", mode=0, scale=1)
    full = render("single_pass", mode=0)
    linear = render("linear", mode=1)
    cubic = render("cubic", mode=2)
    assert render("auto") == cubic
    assert render("fast", quality=0) == render("fast_linear", mode=1, quality=0)
    assert delta(linear, cubic) > .0001

    # Compare transitions in green (the largest luma component). Ignore
    # single-code dither and low-contrast ramps in the sky.
    def edges(image):
        g = image[1::3]
        energy = 0
        for y in range(height):
            row = y * width
            cur = g[row:row+width]
            energy += sum(max(0, abs(a-b)-8) for a, b in zip(cur, cur[1:]))
            if y:
                energy += sum(max(0, abs(a-b)-8) for a, b in zip(cur, g[row-width:row]))
        return energy

    linear_edges = edges(linear)
    assert linear_edges > 0
    strength = edges(cubic) / linear_edges

    # Advance the simulation by one 30 Hz tick with a fixed camera. Sharper
    # detail should not turn modest motion into frame-wide flicker.
    dl = delta(linear, render("linear_next", mode=1, warmup=1))
    dc = delta(cubic, render("cubic_next", mode=2, warmup=1))
    print(f"cubic/linear edge strength {strength:.3f}, frame change {dc:.6f} vs {dl:.6f}")
    assert 1 < strength < 2
    assert 0 < dc < 1.6 * dl

    assert delta(render("grain", grain=.04), cubic) > .001
    water = delta(render("under", scale=.25, submerged=True),
                  render("under_ref", mode=0, scale=.25, submerged=True))
    for name, err in [("linear", delta(linear, full)), ("cubic", delta(cubic, full)), ("water", water)]:
        print(f"{name} mean channel error {err:.6f}")
        assert 0 < err < .02
    # Rounded odd scene sizes above exercise general cubic. Check the two
    # exact phase counts as well, including a comparison with linear.
    width, height = 640, 360
    for factor in (2, 4):
        linear = render(f"linear_{factor}x", mode=1, scale=1 / factor)
        cubic = render(f"cubic_{factor}x", mode=2, scale=1 / factor)
        strength = edges(cubic) / max(edges(linear), 1)
        err = delta(cubic, linear)
        print(f"{factor}x cubic/linear edge strength {strength:.3f}, mean difference {err:.6f}")
        assert 1 < strength < 3 and 0.0001 < err < .02
    print("PASS native equality, odd extents, filter selection, edges, temporal stability, film grain and underwater resolve")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=Path(EXE))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        out = args.out.resolve() if args.out else Path(tmp)
        out.mkdir(parents=True, exist_ok=True)
        check(args.exe.resolve(), out)
