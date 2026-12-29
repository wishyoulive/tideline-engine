#!/usr/bin/env python3
"""Seeded headless GPU regression checks. See docs/SEAM_TESTS.md."""
import argparse
import json
import math
from pathlib import Path
import random
import re
import subprocess
import sys

import numpy as np
from run_swash_tests import EXE, NX, NZ, ROOT, parse_log, png_array, read_png

OUT = Path(ROOT, "shots", "seams")
WIDTH, HEIGHT = 640, 360
FIELDS = ("depth", "speed", "wetness", "foam", "shore")
CHECKER_LIMIT = 0.14
EDGE_LIMIT = 0.18


def checker(a):
    """Strongest local alignment to alternating cells, in 0..1 contrast."""
    # A 2x2 mixed difference cancels a smooth ramp or a straight grid edge.
    # A checker alternates its sign exactly. Demodulate and integrate over
    # overlapping 10x10 patches to catch a local fault even in a large map.
    q = (a[:-1, :-1] - a[1:, :-1]) - (a[:-1, 1:] - a[1:, 1:])
    q[1::2, :] *= -1
    q[:, 1::2] *= -1
    windows = np.lib.stride_tricks.sliding_window_view(q, (10, 10))[::4, ::4]
    return float(np.abs(windows.mean(axis=(-2, -1))).max()) / 2


def edges(a):
    """Largest consistent step across a long line, signed to reject texture."""
    worst = 0.0
    span = min(a.shape) // 3
    for view in (a, a.T):
        diff = np.diff(view, axis=0)
        # Shear +/-45 degree lines into rows. Zero padding keeps separate
        # image edges from wrapping onto one another.
        h, w = diff.shape
        y, x = np.ogrid[:h, :w]
        for slope in (0, -1, 1):
            if slope:
                samples = np.zeros((h + w - 1, w), dtype=diff.dtype)
                samples[y + (x if slope > 0 else w - 1 - x), x] = diff
            else:
                samples = diff
            prefix = np.pad(samples.cumsum(axis=1), ((0, 0), (1, 0)))
            worst = max(worst, float(np.abs(prefix[:, span:] - prefix[:, :-span]).max()) / span)
    return worst


def selftest():
    y, x = np.indices((128, 192))
    slope = (x + y) / 320.0
    chess = slope.copy()
    chess[7:31, 9:35] = ((x + y) % 2)[7:31, 9:35]
    row = (y >= 60).astype(float)
    column = (x >= 73).astype(float)
    triangle = (x > y + 65).astype(float)
    if max(checker(slope), checker(row), edges(slope)) > 0.01:
        raise RuntimeError("smooth ramp or clean edge misclassified")
    if checker(chess) < CHECKER_LIMIT or min(map(edges, (row, column, triangle))) < EDGE_LIMIT:
        raise RuntimeError("injected checker, seam or triangle missed")


def cases(seed, count):
    # Paired captures of the same foam injection with new entrainment off.
    calm = {"wind.speed": 0, "ocean.swell": 0, "swash.foamGen": 0,
            "swash.foam.C_tke": 0, "swash.foam.C_brk": 0,
            "swash.foam.initFt": 0.001, "swash.foam.initGb": 0.0003}
    for steps in (0, 60):
        yield f"foam{steps}", 1337, steps, (8, 140, 7, 0, -83), calm
    yield "storm", 1337, 30, (0, 150, 7, 0, -83), {
        "wind.speed": 1000, "ocean.tide": 5, "swash.inflow.mean": 5,
        "ocean.swell": 4, "ocean.choppiness": 2, "swash.maxSpeed": 200,
        "swash.foamGen": 10, "swash.foam.C_brk": 5}
    rng = random.Random(seed)
    for i in range(count):
        # Look down at a swash boundary. Keep the natural horizon out of the
        # line search while varying angle, grid alignment and physical forcing.
        pose = ((-128, 128)[i % 2], rng.randrange(60, 200), (-72, 0, 88)[i % 3],
                rng.randrange(-180, 181), rng.randrange(-88, -62))
        params = {"wind.speed": rng.choice((0, 80, 1000)), "wind.angle": rng.uniform(-3, 3),
                  "ocean.tide": (-5, 5, 0)[i % 3], "swash.inflow.mean": rng.choice((-5, 5)),
                  "ocean.swell": rng.uniform(0, 4), "swash.foam.C_brk": rng.uniform(0, 5),
                  "swash.foamGen": rng.uniform(0, 10), "weather.airTempC": rng.choice((-25, 40)),
                  "weather.precipitation": i % 2}
        yield f"fuzz{seed}_{i}", rng.getrandbits(32), rng.randrange(8, 40), pose, params


def run(name, seed, steps, pose, params):
    prefix = OUT / name
    shot = prefix.with_suffix(".png")
    cmd = [EXE, "--validate", "--shot", str(shot), "--dump-sim", str(prefix),
           "--width", str(WIDTH), "--height", str(HEIGHT), "--seed", str(seed),
           "--warmup", str(steps), "--camera", *map(str, pose), "--exec",
           "; ".join(f"set {k} {v:.8f}" for k, v in params.items())]
    for field in FIELDS:
        (OUT / f"{name}_{field}.png").unlink(missing_ok=True)
    shot.unlink(missing_ok=True)
    p = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, timeout=180)
    log = p.stdout + "\n" + p.stderr
    prefix.with_suffix(".log").write_text("$ " + subprocess.list2cmdline(cmd) + "\n" + log, encoding="utf8")
    parsed = parse_log(log)
    if p.returncode or parsed["issues"] or re.search(r"VUID-|SYNC-HAZARD", log):
        raise ValueError(f"exit {p.returncode}, issues {parsed['issues']}, see {prefix}.log")
    if any(not re.search(r"^" + re.escape(k) + r" = ", log, re.M) for k in params):
        raise ValueError("missing console setting")
    sim = parsed["sim"]
    if not sim or not parsed["shore"] or not parsed["init"] or parsed["init"]["mode"] != "GPU":
        raise ValueError("missing GPU solver telemetry")
    for record in (sim, parsed["shore"]):
        if any(not math.isfinite(v) for k, v in record.items() if k != "hash"):
            raise ValueError("non-finite telemetry")
    if not (sim["now"] > 0 and 0 < sim["wet_cells"] < NX*NZ and
            0 <= sim["foam"] <= NX*NZ*0.25**2 and
            0 <= sim["max_speed"] <= params.get("swash.maxSpeed", 20) + 0.01):
        raise ValueError(f"invalid solver bounds: {sim}")

    rgb = png_array(read_png(str(shot)))
    if rgb.shape != (HEIGHT, WIDTH, 3) or np.ptp(rgb) < 0.05:
        raise ValueError("flat or wrongly sized frame")
    lum = rgb @ np.array([0.2126, 0.7152, 0.0722], np.float32)
    scores = {"frame": checker(lum), "edge": edges(lum)}
    for field in FIELDS:
        a = png_array(read_png(str(prefix) + "_" + field + ".png"))
        if a.shape != (NZ, NX, 3):
            raise ValueError("wrong field size")
        scores[field] = checker(a[..., 0])
    print(f"[{name}] " + " ".join(f"{k}={v:.4f}" for k, v in scores.items()) +
          f" foam_m2={sim['foam']:.3f}", flush=True)
    if any(v >= (EDGE_LIMIT if k == "edge" else CHECKER_LIMIT) for k, v in scores.items()):
        raise ValueError(f"suspicious spatial contrast in {name}, inspect {shot}")
    return {"scores": scores, "sim": sim, "command": cmd, "gpu": parsed["gpu"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=1337)
    parser.add_argument("--count", type=int, default=4, help="additional seeded cases")
    parser.add_argument("--storm", action="store_true", help="only reproduce the high-tide cutoff")
    parser.add_argument("--selftest", action="store_true", help="only inject defects into synthetic fields")
    args = parser.parse_args()
    if args.count < 0:
        parser.error("count must be non-negative")
    selftest()
    if args.selftest:
        print("PASS synthetic image checks")
        return 0
    OUT.mkdir(parents=True, exist_ok=True)
    results = {}
    errors = []
    for case in cases(args.seed, 0 if args.storm else args.count):
        if args.storm and case[0] != "storm":
            continue
        try:
            results[case[0]] = run(*case)
        except (ValueError, OSError, subprocess.TimeoutExpired) as e:
            errors.append(f"{case[0]}: {e}")
    if "foam0" in results and "foam60" in results:
        if not 0 <= results["foam60"]["sim"]["foam"] < results["foam0"]["sim"]["foam"]:
            errors.append("foam did not recede with entrainment disabled")
    (OUT / "results.json").write_text(json.dumps({"results": results, "errors": errors}, indent=2))
    for error in errors:
        print("FAIL", error)
    if not errors:
        print("PASS high-tide scan" if args.storm else f"PASS {len(results)} GPU captures and foam decay")
    return int(bool(errors))


if __name__ == "__main__":
    sys.exit(main())
