#!/usr/bin/env python3
"""Isolate the wake source on a generated shore in the Vulkan solver."""
import argparse
from pathlib import Path
import subprocess
import tempfile

from run_swash_tests import EXE, parse_log


def measure(exe, folder, name, mode="channel", **overrides):
    settings = {
        "wind.speed": 0, "ocean.swell": 0, "swash.inflow.amp2": 0,
        "swash.infiltration": 0, "swash.drainage": 0, "swash.evaporation": 0,
        "swash.foam.C_brk": 0, "swash.foam.C_tke": 0, "swash.foam.C_wind": 0,
        **overrides,
    }
    cmd = [exe, "--seed", "1337", "--width", "320", "--height", "180",
           "--shot", folder / (name + ".png"), "--dump-sim", folder / name,
           "--warmup", "4", "--sim-init", mode,
           "--exec", "; ".join(f"set {k} {v}" for k, v in settings.items())]
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    log = result.stdout + "\n" + result.stderr
    parsed = parse_log(log)
    if (result.returncode or parsed["issues"] or not parsed["sim"] or
            not parsed["init"] or parsed["init"]["mode"] != "GPU" or
            any(f"{k} = " not in log for k in settings)):
        raise RuntimeError(log)
    sim = parsed["sim"]
    print(f"{name:12} surface coverage {sim['foam']:.4f} m²", flush=True)
    return sim


def check(exe, folder):
    still = measure(exe, folder, "still", mode="bowl")
    smooth = measure(exe, folder, "frictionless", **{"swash.friction": 0})
    off = measure(exe, folder, "disabled", **{"swash.foam.C_rock": 0})
    on = measure(exe, folder, "default")
    high = measure(exe, folder, "double", **{"swash.foam.C_rock": 2})
    assert still["max_speed"] == 0
    assert still["foam"] == smooth["foam"] == off["foam"] == 0
    assert on["foam"] > 0.01 and 1.90 < high["foam"]/on["foam"] < 2.10
    for key in ("now", "sediment", "wet_cells", "max_speed"):
        assert off[key] == on[key] == high[key], key
    for field in ("depth", "speed", "shore", "wetness"):
        images = [(folder / f"{case}_{field}.png").read_bytes()
                  for case in ("disabled", "default", "double")]
        assert images[0] == images[1] == images[2], field
    print("PASS isolated wake source and unchanged hydraulic fields")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=Path(EXE))
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        check(args.exe.resolve(), Path(temp))
