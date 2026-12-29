#!/usr/bin/env python3
"""Photometric controls for the native water surface and foam solver.

Build first, then run python3 tests/water_appearance.py. Use --out to keep
the camera captures and simulation fields used by each comparison.
"""
import argparse
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from run_swash_tests import EXE, parse_log, png_array, read_png


def capture(exe, folder, name, pose, controls, *, warmup=2, mode="beach", dump=False):
    path = folder / (name + ".png")
    settings = {"post.grain": 0, "sky.clouds": 0, "post.flare": 0, **controls}
    command = [exe, "--seed", "1337", "--preset", "3", "--shot", str(path),
               "--width", "640", "--height", "360", "--warmup", str(warmup),
               "--sim-init", mode, "--camera", *map(str, pose),
               "--exec", "; ".join(f"set {k} {v}" for k, v in settings.items())]
    if dump:
        command += ["--dump-sim", str(folder / name)]
    result = subprocess.run(command, capture_output=True, text=True, timeout=240)
    log = result.stdout + "\n" + result.stderr
    (folder / (name + ".log")).write_text(log, encoding="utf-8")
    parsed = parse_log(log)
    if result.returncode or parsed["issues"] or any(f"{k} = " not in log for k in settings):
        raise RuntimeError(log)
    image = png_array(read_png(str(path)))
    if image.shape != (360, 640, 3):
        raise AssertionError(f"unexpected image dimensions for {name}")
    print(f"{name:12} mean {image.mean():.5f}  std {image.std():.5f}", flush=True)
    if dump:
        if not parsed.get("sim") or parsed["init"]["mode"] != "GPU":
            raise RuntimeError(log)
        print(f"  foam {parsed['sim']['foam']:.5f} m²", flush=True)
        return parsed["sim"]
    return image


def run(exe, folder):
    failures = []

    def check(name, passed, value):
        print(f"{'PASS' if passed else 'FAIL'} {name} ({value:.6g})", flush=True)
        if not passed:
            failures.append(name)

    # Looking out past the finite ground mesh. Dry transparent fragments must
    # leave depth untouched for the later sky pass.
    high = capture(exe, folder, "aerial", (0, 3680, 0, 89, -34), {}, warmup=0)
    black = (high.max(axis=2) < 0.035).mean()
    check("clear daylight over the edge of the bathymetry", black < 0.0002, black)

    # The same quiet patch of solver water in all views. Switch only the
    # injected gas volume, number or age. This exercises beauty rendering,
    # not the debug channels, so passing zero for populationOn fails.
    camera = (1, 1.25, -10, 30, -50)
    quiet = {"wind.speed": 0, "ocean.swell": 0, "swash.foamGen": 0,
             "swash.foam.kThick0": 0, "swash.foam.kRaft": 0}
    foam = {**quiet, "swash.foam.initFt": 0.0018, "swash.foam.initFr": 0.00008}
    free = capture(exe, folder, "clear", camera, quiet)
    fresh = capture(exe, folder, "fresh", camera, foam)
    large = capture(exe, folder, "large", camera, {**foam, "swash.foam.initAs": 0.003})
    aged = capture(exe, folder, "aged", camera, {**foam, "swash.foam.initAge": 300})
    later = capture(exe, folder, "later", camera, foam, warmup=3)
    submerged = capture(exe, folder, "submerged", camera, {**quiet, "swash.foam.initGb": 0.0002})
    bright = (fresh-free).mean()
    radius = (fresh-large).mean()
    yellow = ((aged-fresh)[:, :, 0]-(aged-fresh)[:, :, 2]).mean()
    column = np.abs(submerged-free).mean()
    temporal = np.abs(fresh-later).mean()
    detail = np.std((fresh-free).mean(axis=2))
    check("a gas inventory brightens the covered water", bright > 0.04, bright)
    check("smaller bubbles scatter more for equal air volume", radius > 0.01, radius)
    check("aged surface foam preferentially absorbs blue", yellow > 0.001, yellow)
    check("submerged gas changes column radiance", column > 0.004, column)
    check("partially covered water contains open pockets", detail > 0.04, detail)
    check("quiet patches retain their pattern over a step", temporal < 0.012, temporal)

    # A downward view fully outside the solver. Isolate the cap fraction
    # using the foam debug channel and keep the spectrum unchanged.
    offshore = (0, 135, -251, -3, -78)
    storm = {"wind.speed": 16, "wind.angle": 0.45, "ocean.swell": 2.2, "debug.view": 3}
    off = capture(exe, folder, "no_whitecaps", offshore, {**storm, "ocean.foam": 0})
    caps = capture(exe, folder, "whitecaps", offshore, storm)
    change = (caps-off)[:, :, 0]
    area = (change > 0.2).mean()
    check("offshore foam is localized to breaking groups", 0.001 < area < 0.3, area)
    check("without whitecaps the offshore mask clears", off.max() < 0.01, off.max())

    # A short fetch removes geometric wind waves. With no wind stress the
    # level basin stays at rest even though the potential wind source is on.
    # Channel flow is the positive control for the same source.
    air = {"wind.speed": 20, "wind.fetch": 50, "wind.angle": 3.14159, "ocean.swell": 0,
           "swash.wind.drag": 0, "swash.infiltration": 0, "swash.evaporation": 0,
           "swash.drainage": 0, "swash.foam.C_tke": 0, "swash.foam.C_brk": 0,
           "swash.foam.C_wind": 0.25}
    lake = capture(exe, folder, "still", camera, air, warmup=4, mode="bowl", dump=True)
    bore = capture(exe, folder, "bore", camera, {**air, "swash.inflow.mean": 0.55},
                   warmup=4, mode="channel", dump=True)
    check("wind alone does not cover the basin in foam", lake["foam"] < 0.01, lake["foam"])
    check("active breakers entrain air in the same wind", bore["foam"] > 0.1, bore["foam"])
    if failures:
        raise AssertionError(", ".join(failures))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=Path(EXE))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        run(args.exe.resolve(), args.out)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            run(args.exe.resolve(), Path(tmp))


if __name__ == "__main__":
    main()
