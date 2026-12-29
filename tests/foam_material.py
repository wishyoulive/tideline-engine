#!/usr/bin/env python3
"""Native render tests for foam coordinates and subpixel filtering.

Build the engine first. Pass --out DIR to keep the captures and render logs.
"""
import argparse
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from run_swash_tests import EXE, parse_log, png_array, read_png


# Hold the water at rest and turn off population transfer. The two thick
# patches differ only in bubble count at equal gas volume. Keeping the
# camera away from the origin exposes time-varying texture coordinates.
PATCH = {"swash.foam.initFt": 0.0018, "swash.foam.initFr": 0.00008,
         "swash.foam.initAs": 0.00120}
CASES = {
    "initial": (960, PATCH),
    "growth": (960, {**PATCH, "swash.foam.initAs": 0.00121}),
    "coarse": (480, PATCH),
    "raft": (960, {"swash.foam.initFt": 0, "swash.foam.initFr": 0.00012}),
}


def capture(exe, folder, name, quality, gpu):
    width, controls = CASES[name]
    height = width * 9 // 16
    settings = {"post.grain": 0, "post.flare": 0, "sky.clouds": 0,
                "render.quality": quality, "wind.speed": 0, "ocean.swell": 0,
                "swash.foamGen": 0, "swash.foam.kThick0": 0,
                "swash.foam.kRaft": 0, "swash.foam.C_ct": 0, **controls}
    path = folder / (name + ".png")
    command = [exe, "--seed", "1337", "--preset", "3", "--shot", str(path),
               "--width", str(width), "--height", str(height), "--warmup", "2",
               "--camera", "1", "0.32", "-12", "10", "-72",
               "--exec", "; ".join(f"set {k} {v}" for k, v in settings.items())]
    if gpu:
        command += ["--gpu", gpu]
    result = subprocess.run(command, capture_output=True, text=True, timeout=240)
    log = result.stdout + "\n" + result.stderr
    path.with_suffix(".log").write_text(log, encoding="utf-8")
    if result.returncode or parse_log(log)["issues"] or any(f"{k} = " not in log for k in settings):
        raise RuntimeError(log)
    image = png_array(read_png(str(path)))
    if image.shape != (height, width, 3):
        raise AssertionError(f"unexpected image dimensions for {name}")
    print(f"{name:10} mean {image.mean():.5f}  std {image.std():.5f}", flush=True)
    return image.mean(axis=2)


def edges(image):
    return (image[1:-1, 1:-1] -
            0.25 * (image[1:-1, :-2] + image[1:-1, 2:] +
                    image[:-2, 1:-1] + image[2:, 1:-1]))


def check(images):
    failures = []

    def require(name, passed, value):
        print(f"{'PASS' if passed else 'FAIL'} {name} ({value:.6g})")
        if not passed:
            failures.append(name)

    a, b = images["initial"], images["growth"]
    ea, eb = edges(a), edges(b)
    # Comparing only mean brightness or coarse patch correlation could
    # miss all the fine cap edges swimming across the material.
    corr = np.mean(ea * eb) / max(np.sqrt(np.mean(ea * ea) * np.mean(eb * eb)), 1e-12)
    drift = np.abs(a - b)
    require("visible cap detail", ea.std() > 0.002, ea.std())
    require("cap edges remain registered during growth", corr > 0.95, corr)
    require("small radius change has a small response", drift.mean() < 0.003, drift.mean())
    tail = np.quantile(drift, 0.99)
    require("no broad local flashes", tail < 0.02, tail)

    # A two-by-two average of the full-size view approximates the camera
    # footprint at half resolution. Allow for postprocessing and filmic tone.
    coarse = images["coarse"]
    h, w = coarse.shape
    residual = a.reshape(h, 2, w, 2).mean(axis=(1, 3)) - coarse
    error = np.abs(residual).mean()
    require("coarser footprints preserve patch brightness", abs(residual.mean()) < 0.015,
            residual.mean())
    require("subpixel detail filters to the same view", error < 0.025, error)

    raft = images["raft"]
    require("thin raft contains both water and film", raft.std() > 0.025, raft.std())
    require("thin film retains resolved edges", edges(raft).std() > 0.001, edges(raft).std())
    if failures:
        raise AssertionError(", ".join(failures))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=Path(EXE))
    parser.add_argument("--out", type=Path)
    parser.add_argument("--gpu", help="device substring passed to the engine")
    parser.add_argument("--quality", type=int, choices=(0, 1, 2), default=1)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        folder = args.out or Path(tmp)
        folder.mkdir(parents=True, exist_ok=True)
        check({name: capture(args.exe.resolve(), folder, name, args.quality, args.gpu)
               for name in CASES})


if __name__ == "__main__":
    main()
