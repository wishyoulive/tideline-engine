#!/usr/bin/env python3
"""Measure moving run-up and breaker air in the two Golden shore scenes."""
import argparse
from pathlib import Path
import subprocess
import tempfile

from run_swash_tests import CELL, EXE, NX, NZ, X0, Z0, parse_log, read_png


def section(image, component=0, left=-1.5, right=0.5):
    assert (image["w"], image["h"]) == (NX, NZ)
    pixels, stride = image["data"], image["c"]
    xs = range(int((left-X0)/CELL), int((right-X0)/CELL))
    zs = range(int((-8-Z0)/CELL), int((24-Z0)/CELL))
    return [sum(pixels[(j*NX+i)*stride+component] for i in xs)/(255*len(xs)) for j in zs]


def capture(exe, folder, seed, steps, settings=""):
    prefix = folder / f"beach_{seed}_{steps}"
    cmd = [str(exe), "--seed", str(seed), "--preset", "1", "--warmup", str(steps),
           "--width", "800", "--height", "450", "--shot", str(prefix)+".png",
           "--dump-sim", str(prefix)]
    if settings:
        cmd.extend(["--exec", settings])
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    log = result.stdout + result.stderr
    info = parse_log(log)
    if (result.returncode or info["issues"] or not info["sim"]
            or not info["init"] or info["init"]["mode"] != "GPU"):
        raise RuntimeError(log)
    # Depth and floating foam on a transect of sand between rocks.
    depth = section(read_png(str(prefix)+"_depth.png"))
    bubbles = read_png(str(prefix)+"_foam.png")
    foam = section(bubbles)
    # The retreating contact line moves laterally. Track the green
    # channel (stranded gas) over the central 16 m of the same shore.
    bed = sum(section(bubbles, 1, -8, 8))*16*CELL
    front = max(j for j, d in enumerate(depth) if 2*d > 0.02)*CELL - 8
    area = sum(foam)*2*CELL
    sim = info["sim"]
    print(f"{seed} {steps:3d} steps  front {front:5.2f} m  foam {area:5.2f} m²  "
          f"local strand {bed:.5f} m²  peak speed {sim['max_speed']:.2f} m/s")
    return sim, area, front, bed


def check(exe, folder):
    # Suppress the independent rock-wake source. With a cold start the
    # first pulse is still well offshore after seven seconds. The upper
    # bound detects the old amplification of short waves in the inlet.
    cold, air, _, dry = capture(exe, folder, 1337, 210, "set swash.initialWaves 0; set swash.foam.C_rock 0")
    assert dry == 0 and air < 0.01 and 0.1 < cold["max_speed"] < 1.25
    for seed in (1337, 1729):
        first, _, edge, before = capture(exe, folder, seed, 30, "set swash.foam.C_rock 0")
        wave, foam, front, after = capture(exe, folder, seed, 100, "set swash.foam.C_rock 0")
        assert abs(wave["init"] - first["init"]) < 0.01 and abs(wave["drift_pct"]) < 2
        if seed == 1337:
            assert abs(cold["init"] - wave["init"]) < 0.01
        assert 0.5 < front-edge < 6 and 0.25 < foam < 16
        assert after > before + 0.001 and wave["max_speed"] < 9


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=Path(EXE))
    parser.add_argument("--output", type=Path, help="Keep screenshots and state maps")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        out = args.output or Path(work)
        out.mkdir(exist_ok=True, parents=True)
        check(args.exe.resolve(), out.resolve())
    print("PASS incident waves, run-up and stranding")
