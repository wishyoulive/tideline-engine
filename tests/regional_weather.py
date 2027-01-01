#!/usr/bin/env python3
"""Verify the finite 32 km radiative extent and its return to the distant sky."""
import argparse
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from cloud_transport import mae
from run_swash_tests import EXE, read_png


def capture(exe, folder, x, regional=1, volume=1, sweeps=16, seed=1337):
    path = folder / f"{x}-{regional}-{volume}-{sweeps}-{seed}.png"
    settings = ("set perf.breakdown 1; set swash.enabled 0; set refl.enabled 0; set post.grain 0; "
                "set post.flare 0; set post.godrays 0; set post.bloom 0; set post.vignette 0; "
                "set sun.elevation 37; set sun.azimuth -63; set sky.clouds 0.59; "
                f"set weather.regional {regional}; set weather.volume {volume}; set weather.lightSweeps {sweeps}")
    result = subprocess.run([str(exe), "--seed", str(seed), "--preset", "1", "--validate",
                             "--width", "384", "--height", "216", "--warmup", "0", "--live",
                             "--camera", str(x), "1280", "0", "0", "76", "--shot", str(path),
                             "--exec", settings], capture_output=True, text=True, timeout=120)
    log = result.stdout + result.stderr
    if result.returncode or re.search(r"VUID-|SYNC-HAZARD|Validation (Warning|Error)", log):
        raise RuntimeError(log)
    line = re.search(r"\[regional-light\] (.*)", log)
    assert bool(line) == bool(regional and volume and sweeps)
    if line:
        terms = {k: float(v) for k, v in re.findall(r"(\w+)=([eE.\d+-]+)", line[1])}
        budget = [terms[k] for k in ("direct", "diffuse", "absorbed", "pending")]
        assert min(budget) >= 0 and abs(sum(budget)-1) < 3e-7 and abs(terms["error"]) < 1e-11
    shot = read_png(str(path))
    pixels = shot["data"]
    return bytes(v for i in range(0, len(pixels), shot["c"]) for v in pixels[i:i+3])


def check(exe, folder):
    def view(x, **kwargs):
        return capture(exe, folder, x, **kwargs)

    for x in (0, 30000):
        change = mae(view(x), view(x, regional=0))
        print(f"Eye at {x} m, regional RGB change {change:.6f}", flush=True)
        assert change < .003
    # Sample both flanks. A clear column can legitimately transmit the
    # full beam with either seed, even in an otherwise cloudy region.
    seeded, lit = [], []
    for x in (-8500, 8500, -12500):
        edge = view(x)
        change = mae(edge, view(x, regional=0))
        seeded.append(mae(edge, view(x, seed=1345)))
        lit.append(mae(edge, view(x, sweeps=0)))
        print(f"Eye at {x} m, regional RGB change {change:.6f}, "
              f"seed {seeded[-1]:.6f}, lighting {lit[-1]:.6f}", flush=True)
        assert change > .01
    assert sum(seeded)/len(seeded) > .01 and sum(lit)/len(lit) > .001
    assert mae(view(8500, volume=0), view(8500, regional=0, volume=0)) == 0
    for x in [2800, 3500, 11000]:
        error = mae(view(x-.05), view(x+.05))
        print(f"10 cm translation at {x} m, RGB change {error:.6f}")
        assert error < .003
    print("PASS regional cloud transport, near and far controls, blended boundaries and radiative budget")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=EXE)
    args = parser.parse_args()
    with TemporaryDirectory() as folder:
        check(args.exe.resolve(), Path(folder))
