#!/usr/bin/env python3
"""Check CPU coast snapshots in the renderer, including all mixed shore pixels."""
import argparse
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from run_swash_tests import EXE, parse_log, read_png


def blocks(path):
    image = read_png(str(path))
    assert (image["w"], image["h"]) == (1024, 640)
    red = np.frombuffer(image["data"], np.uint8)[::image["c"]]
    return red.reshape(80, 8, 128, 8).transpose(0, 2, 1, 3)


def verify_overlap(field, frozen):
    # Pixels 0, 3 and 7 each see one donor exclusively. Recover the three
    # CPU values per axis from these samples and predict every other pixel.
    weights = np.array([[3, 0, 0], [3, 0, 0], [2, 1, 0], [0, 3, 0],
                        [0, 3, 0], [0, 1, 2], [0, 0, 3], [0, 0, 3]], np.int32)
    cpu = field[:, :, [0, 3, 7], :][:, :, :, [0, 3, 7]].astype(np.int32)
    predicted = (weights @ cpu @ weights.T + 4) // 9
    if frozen:
        assert np.all((cpu == 0) | (cpu == 255))
        assert np.array_equal(field, predicted)
        assert np.any((field > 0) & (field < 255))
    else:
        # Independent PNG rounding of the carriers and the mixed result.
        assert np.max(np.abs(field - predicted)) <= 1
    return cpu


def capture(exe, folder, mode, frozen):
    name = mode if frozen else "flow"
    settings = {
        "physics.gpu": 0, "swash.enabled": int(not frozen),
        "wind.speed": 0, "ocean.swell": 0,
        "swash.foam.initFt": 0.0035 if frozen else 0.000875,
        "swash.foam.initGb": 0.00009, "swash.foam.initAge": 120,
    }
    cmd = [exe, "--width", "320", "--height", "180", "--seed", "1337",
           "--sim-init", mode, "--warmup", "0", "--shot", folder / (name + ".png"),
           "--dump-sim", folder / name,
           "--exec", "; ".join(f"set {k} {v}" for k, v in settings.items())]
    if not frozen:
        cmd.extend(["--bench", "2"])
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    log = result.stdout + "\n" + result.stderr
    parsed = parse_log(log)
    if (result.returncode or parsed["issues"] or not parsed["sim"] or
            not parsed["init"] or parsed["init"]["mode"] != "CPU" or
            any(f"{k} = " not in log for k in settings)):
        raise RuntimeError(log)
    sim = parsed["sim"]
    wet = blocks(folder / f"{name}_wetness.png")
    assert np.array_equal(wet, blocks(folder / f"{name}_shore.png"))
    verify_overlap(wet, frozen)
    carriers = verify_overlap(blocks(folder / f"{name}_foam.png"), frozen)
    speed = blocks(folder / f"{name}_speed.png")
    if frozen:
        # The initial state has no fluxes or sinks. This measures only
        # remapping error, independently of either hydraulic timestep.
        delta = sim["now"] - sim["init"]
        assert sim["init"] > 0 and abs(delta) <= 3e-7 * sim["init"], delta
        expected_area = np.count_nonzero(carriers) * (2/3)**2
        assert abs(sim["foam"] - expected_area) < 0.01
        if mode == "channel":
            # The 0.9 m/s current should survive partial wet coverage.
            assert sim["max_speed"] == 0.9 and np.all((speed == 0) | (speed == 46))
            assert np.any((wet > 0) & (wet < 255) & (speed == 46))
        else:
            assert sim["max_speed"] == 0 and not np.any(speed)
        print(f"{name} volume difference {delta:+.5f} m³")
    else:
        assert np.unique(speed).size > 2 and sim["sediment"] > 0
        print("Moving channel preserved wetness and foam overlaps")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=Path(EXE))
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        for initial, frozen in (("bowl", True), ("channel", True), ("channel", False)):
            capture(args.exe.resolve(), Path(temp), initial, frozen)
