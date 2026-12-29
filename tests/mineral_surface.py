#!/usr/bin/env python3
"""Exercise the coupled mineral field through the game, its save and the GPU."""
import argparse
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from run_swash_tests import EXE, read_png


def check(exe, folder):
    common = [str(exe), "--validate", "--width", "384", "--height", "216"]
    setup = ("set wind.speed 5; set sky.clouds 0; set sun.elevation 47; set post.grain 0; "
             "set weather.precipitation 1; set surface.groundwater 1; set foliage.enabled 0; "
             "set shadow.size 1024; set post.bloom 0; set post.vignette 0; set post.flare 0; "
             "set swash.enabled 0; set particles.dustDensity 0; set post.godrays 0; ")

    def capture(name, controls, *extra, active=True):
        path = folder / (name + ".png")
        args = [*common, "--shot", str(path), "--camera", "0", "26", "12", "0", "-80",
                "--exec", setup + controls, *map(str, extra)]
        run = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=120)
        log = run.stdout
        if run.returncode or "VUID-" in log or "SYNC-HAZARD" in log:
            raise RuntimeError(log)
        report = next((line for line in log.splitlines() if line.startswith("[chemistry]")), "")
        assert active == bool(report), report
        if active:
            errors = re.findall(r"\w+_error=(\S+)", report)
            assert len(errors) == 3 and max(abs(float(e)) for e in errors) < 1e-7, report
            print(name, report, flush=True)
        pic = read_png(str(path))
        data = pic["data"]
        return bytes(x for i in range(0, len(data), pic["c"]) for x in data[i:i + 3])

    def delta(a, b):
        return sum(abs(i - j) for i, j in zip(a, b)) / (255 * len(a))

    save = folder / "tidal.sav"
    blank = capture("off", "set debug.view 29; set surface.chemistry 0", "--warmup", 0, active=False)
    active = capture("on", "set debug.view 29", "--warmup", 54, "--save", save)
    replay = capture("resume", "set debug.view 29", "--load", save)
    assert delta(blank, active) > 0.03
    assert active == replay, delta(active, replay)
    grain = capture("grains", "set debug.surface 7", "--load", save)
    omega = capture("omega", "set debug.surface 6", "--load", save)
    ph = capture("ph", "set debug.surface 5", "--load", save)
    assert delta(grain, omega) > 0.04 and delta(ph, omega) > 0.004
    calcareous = capture("shelly", "set surface.calcite 270", "--warmup", 0)
    baseline = capture("bare", "set surface.calcite 0", "--warmup", 0)
    assert delta(calcareous, baseline) > 0.002
    print(f"PASS exact replay and differentiated ground maps, visible calcite change {delta(calcareous, baseline):.5f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=Path(EXE))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        out = args.out.resolve() if args.out else Path(tmp)
        out.mkdir(parents=True, exist_ok=True)
        check(args.exe.resolve(), out)
