#!/usr/bin/env python3
"""Open and close the same inlet from an identical live coast checkpoint."""
import argparse
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import run_world
from restart import compare


def verify(path, gpu, lat, lon, steps=12):
    label = ("gpu" if gpu else "cpu") + f"-{lat}"
    common = ["--width", "320", "--height", "180", "--validate", "--warmup", "0"]
    ctl = (f"set physics.gpu {gpu}; set sky.clouds 0; set wind.speed 0; set ocean.swell 0; "
           "set swash.infiltration 0; set swash.evaporation 0; set swash.drainage 0; "
           "set surface.groundwater 0; set surface.chemistry 0; set shadow.size 1024; "
           "set foliage.enabled 0; set swash.runoff 1")
    saved = path / (label + ".sav")
    log = run_world.run("--seed", "1337", "--river", str(lat), str(lon), "--exec", ctl,
                        "--shot", saved.with_suffix(".png"), "--save", saved, *common)
    report = re.search(r"\[river\] outlet=(\d+).*discharge=(\S+) m3/s boundary=(\S+)", log)
    assert report, log
    flow = float(report[3])
    assert 0 < flow <= float(report[2])
    if lat < -50:
        assert flow < float(report[2]) / 5

    def measure(tag, value, n, start):
        prefix = path / (label + "-" + tag)
        checkpoint = prefix.parent / (prefix.name + ".sav")
        run = run_world.run("--load", start, "--bench", str(n), "--exec", f"set swash.runoff {value}",
                            "--dump-sim", prefix, "--save", checkpoint, *common)
        assert report[0] in run, run
        stat = re.search(r"\[sim\] volume_m3 .*max_speed=(\S+).* hash=([0-9a-f]+) now=(\S+)", run)
        assert stat and float(stat[1]) < 19, run
        return float(stat[3]), checkpoint, stat[2]

    closed, _, blocked = measure("closed", 0, steps, saved)
    flowing, total, original = measure("full", 1, steps, saved)
    assert original != blocked
    expected = flow * steps / 60
    error = abs(flowing-closed-expected)
    print(f"{label} gain {flowing-closed:.6f} m3, prescribed {expected:.6f}, error {error:.6f}", flush=True)
    # Before the inflow can propagate to the sea, a paired run cancels tidal
    # exchange and unchanged inland sources. The GPU sums 655,360 floats.
    assert error < 0.001 + .005 * expected
    if lat == 19.5:
        mid = measure("part", 1, steps//2, saved)[1]
        _, final, continued = measure("split", 1, steps-steps//2, mid)
        assert original == continued
        compare(total, final)
        print("Exact river restart", label, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=run_world.EXE)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    run_world.EXE = args.exe.resolve()
    with TemporaryDirectory() as tmp:
        root = args.out.resolve() if args.out else Path(tmp)
        root.mkdir(parents=True, exist_ok=True)
        run_world.run("--river", "nan", "3", "--export-pack", root / "bad.pack", fail=True)
        for backend in (1, 0):
            for a, b in [(19.5, -154.9), (18.053833, 43.59375), (-54.944699, -177.806503)]:
                verify(root, backend, a, b)
