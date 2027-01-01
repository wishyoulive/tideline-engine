#!/usr/bin/env python3
"""Check the finite 3-D scattering field in the renderer, including its fallbacks."""
import argparse
from pathlib import Path
import re
import subprocess
import tempfile
from cloud_transport import mae
from run_swash_tests import EXE, read_png


def capture(exe, folder, name, sweeps, extra="", live=True):
    out = folder / f"{name}.png"
    limit = f"set weather.lightSweeps {sweeps}; " if sweeps is not None else ""
    cmd = [str(exe), "--validate", "--preset", "1", "--width", "576", "--height", "324",
           "--warmup", "0", "--seed", "1337", "--camera", "0", "560", "0", "39", "52",
           "--shot", str(out), "--exec",
           "set perf.breakdown 1; set sky.clouds 0.62; set sun.azimuth -30; set sun.elevation 43; "
           "set post.flare 0; set post.bloom 0; set post.godrays 0; set post.grain 0; "
           + limit + extra]
    if live:
        cmd.append("--live")
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=160)
    s = r.stdout + r.stderr
    if r.returncode or re.search(r"Validation (Warning|Error)|VUID-|SYNC-HAZARD", s, re.I):
        raise RuntimeError(s)
    pic = read_png(str(out))
    rgb = bytes(c for i in range(0, len(pic["data"]), pic["c"]) for c in pic["data"][i:i+3])
    line = re.search(r"\[cloud-light\] (.*)", s)
    report = {key: float(value) for key, value in re.findall(r"(\w+)=([eE.\d+-]+)", line[1])} if line else {}
    print(name, report or "no light volume", flush=True)
    if report:
        assert 0 < report["sweeps"] <= (16 if sweeps is None else sweeps)
        fluxes = [report[key] for key in ("direct", "diffuse", "absorbed", "pending")]
        assert min(fluxes) >= 0 and abs(sum(fluxes)-1) < 3e-7
        assert abs(report["error"]) < 1e-10
    return rgb, report


def check(exe, folder):
    approx, none = capture(exe, folder, "local", 0)
    once, low = capture(exe, folder, "first", 1)
    default, mid = capture(exe, folder, "normal", None)
    reference, high = capture(exe, folder, "converged", 48)
    assert not none and low["sweeps"] == 1
    assert low["pending"] > mid["pending"] >= high["pending"]
    assert low["direct"] == mid["direct"] == high["direct"]
    assert low["diffuse"] < mid["diffuse"] <= high["diffuse"]
    assert 0 < high["absorbed"] < .20
    delta, first_error, error = mae(approx,default), mae(once,reference), mae(default,reference)
    print(f"Light contribution {delta:.6f}, error at one sweep {first_error:.6f}, default {error:.6f}")
    assert delta > .002 and error < first_error and error < .025
    bulk, fixed = capture(exe, folder, "bulk", None, "set weather.dropletPhase 0")
    few, coarse = capture(exe, folder, "coarse", None, "set weather.nuclei 10")
    print(f"Mean cosine at 100, 10 drops per cubic cm {mid['g']:.5f}, {coarse['g']:.5f}, "
          f"fixed phase RGB change {mae(bulk,default):.5f}")
    assert fixed["g"] == .85 and .75 < mid["g"] < coarse["g"] < .95
    assert fixed["direct"] != mid["direct"] and mae(bulk,default) > .001
    assert mae(few,default) > .003
    # Scalar cloud cover, the far field and the clear sky do not depend
    # on the number of local angular sweeps.
    for label, extra, live in (("manual", "", False), ("outside", "set weather.volume 0", True),
                               ("dark", "set sun.intensity 0", True)):
        a, r = capture(exe, folder, label, None, extra, live)
        b, s = capture(exe, folder, label+"-off", 0, extra, live)
        assert not r and not s and a == b
    print("PASS cloud scattering energy, angular convergence and fallback views")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--exe", type=Path, default=Path(EXE))
    cli.add_argument("--output", type=Path)
    args = cli.parse_args()
    with tempfile.TemporaryDirectory() as work:
        out = args.output or Path(work)
        out.mkdir(exist_ok=True, parents=True)
        check(args.exe.resolve(), out)
