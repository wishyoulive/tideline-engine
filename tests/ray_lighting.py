#!/usr/bin/env python3
"""Exercise the real lighting pass, including unsupported and over-budget fallback."""
import argparse
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from run_swash_tests import EXE, read_png


def check(exe, folder, expect):
    def frame(name, enabled, budget):
        shot = folder / f"{name}.png"
        controls = ("set swash.enabled 0; set post.grain 0; set post.bloom 0; set sky.clouds 0; "
                    "set shadow.size 1024; set foliage.enabled 0; set refl.enabled 0; "
                    "set ocean.tide -1.0; set sun.elevation 31; set sun.azimuth -50; "
                    f"set render.rayMiB {budget}; set render.rayTracing {enabled}")
        result = subprocess.run([str(exe), "--validate", "--width", "320", "--height", "180",
                                 "--warmup", "0", "--preset", "1", "--seed", "1337",
                                 "--camera", "-1.2", "3.4", "14.4", "-14", "-27",
                                 "--exec", controls, "--shot", str(shot)],
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=240)
        log = result.stdout
        (folder / f"{name}.log").write_text(log)
        if result.returncode or "VUID-" in log or "Validation Error" in log:
            raise RuntimeError(log[-4000:])
        print(name, [s for s in log.splitlines() if s.startswith(("[rt]", "[tideline] GPU"))], flush=True)
        return read_png(str(shot))["data"], log

    original, log = frame("off", 0, 64)
    assert "[rt] active" not in log
    traced, log = frame("on", 1, 64)
    active = "[rt] active" in log
    assert expect == "auto" or active == (expect == "active")
    if active:
        stats = re.search(r"\[rt\] active terrain=(\d+) rock=(\d+) gravel=(\d+) clast=\d+ bytes=(\d+)", log)
        assert stats and all(int(x) > 0 for x in stats.groups())
        assert int(stats[4]) < 64 * 1024 * 1024
        differences = [a-b for a, b in zip(original, traced)]
        darker = sum(v >= 2 for v in differences)
        print(f"Shaded components {darker}, peak reduction {max(differences)}")
        assert darker > 24 and max(differences) > 4
        assert sum(differences) > 0
    else:
        assert "[rt] raster fallback, VK_KHR_ray_query unavailable" in log
        assert original == traced
    limited, log = frame("limited", 1, 0)
    assert "[rt] raster fallback" in log and "[rt] active" not in log
    assert limited == original
    print("PASS ray-query terrain lighting" if active else "PASS unsupported ray queries",
          "and identical raster fallback")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--exe", type=Path, default=EXE)
    p.add_argument("--out", type=Path)
    p.add_argument("--expect", choices=["auto", "active", "raster"], default="auto")
    args = p.parse_args()
    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        check(args.exe.resolve(), args.out.resolve(), args.expect)
    else:
        with TemporaryDirectory() as temp:
            check(args.exe.resolve(), Path(temp), args.expect)
