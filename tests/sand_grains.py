#!/usr/bin/env python3
"""Check grain filtering, local source minerals, pore drainage and wind response."""
from argparse import ArgumentParser
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from run_swash_tests import EXE, png_array, read_png
from sand_visual import SETTINGS, WIND


def image(file):
    rgb = png_array(read_png(str(file)))
    h, w = rgb.shape[:2]
    return rgb[h//4:3*h//4, w//4:3*w//4] * 255


def check(exe, folder):
    def take(name, pose, extra="", width=960):
        path = folder / (name + ".png")
        cmd = [str(exe), "--seed", "1337", "--width", str(width), "--height", str(width*9//16),
               "--warmup", "1", "--camera", *map(str, pose), "--exec", SETTINGS + extra,
               "--shot", str(path)]
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
        if result.returncode or not path.exists():
            raise RuntimeError(result.stdout + result.stderr)
        return image(path)

    # The median grain crosses the pixel footprint between these two
    # resolutions. Average in the same display space as sand_visual.py.
    close = (0, .539, 19, 0, -84)
    lo = take("grains", close)
    hi = take("reference", close, width=1920)
    reference = hi.reshape(lo.shape[0], 2, lo.shape[1], 2, 3).mean(axis=(1,3))
    shift = take("translated", (1e-5, *close[1:]))
    delta = np.abs(lo-reference)
    movement = np.abs(lo-shift).mean()
    contrast = np.abs(np.diff(lo, axis=1)).mean()
    print(f"Grains at 1x and 2x, bias {abs(lo.mean()-hi.mean()):.3f}, "
          f"error {delta.mean():.3f}, contrast {contrast:.3f}, shift {movement:.3f}")
    assert abs(lo.mean()-hi.mean()) < 4 and delta.mean() < 14
    assert movement < 1.5 and 3 < contrast < 18

    # Hold wind direction and dry substrate fixed. A zero drag control
    # must match calm air while active wind redistributes the normals.
    def bed(name, speed, drag):
        return take(name, WIND, f"set debug.view 2; set wind.speed {speed}; "
                    f"set swash.wind.drag {drag}", 640)
    calm = bed("calm", 0, .0012)
    still = bed("zero-drag", 9, 0)
    active = bed("drifting", 9, .0012)
    control = np.abs(calm-still).mean()
    response = np.abs(active-still).mean()
    print(f"Wind-driven normals changed by {response:.3f}, zero drag by {control:.3f}")
    assert control < .15 and response > control+.5


def materials(probe, folder):
    # The native fixture makes physically independent comparisons that
    # cannot be obtained by changing the seed or moving the camera.
    result = subprocess.run([str(probe), str(folder/"bed")], text=True, capture_output=True, timeout=240)
    log = result.stdout + result.stderr
    if result.returncode or "VUID-" in log or "SYNC-HAZARD" in log:
        raise RuntimeError(log)
    for line in result.stdout.splitlines():
        if line.startswith("Dry strip"):
            print(line)

    def bed(name):
        return image(folder / f"bed-{name}.png")

    mineral = (bed("granite")-bed("basalt")).mean()
    dry = np.abs(bed("fine-dry")-bed("drained-dry")).max()
    wet = np.abs(bed("fine-wet")-bed("drained-wet")).mean()
    a, b = bed("fine-film"), bed("drained-film")
    reflection = (a[:,:,2]-b[:,:,2]).mean()
    print(f"Parent mineral response {mineral:.2f}, permeability response on dry sand {dry:.2f}, "
          f"wet sand {wet:.2f}, film reflection {reflection:.2f}")
    assert 2 < mineral < 35 and dry <= 1
    assert .1 < wet < 15 and reflection > 3
    # The two maps use the same underlying pore water.
    assert np.abs(a[:,:,1]-b[:,:,1]).mean() < .1


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--exe", type=Path, default=Path(EXE))
    cli.add_argument("--out", type=Path)
    cli.add_argument("--materials", action="store_true", help="link the Vulkan probe from Linux build objects")
    cli.add_argument("--probe", type=Path, help="use a prebuilt sand_sources probe")
    args = cli.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        output = args.out.resolve() if args.out else Path(temp)
        output.mkdir(exist_ok=True, parents=True)
        check(args.exe.resolve(), output)
        if args.probe:
            materials(args.probe.resolve(), output)
        elif args.materials:
            root = Path(__file__).resolve().parents[1]
            obj = sorted(p for p in (root/"build/obj").glob("*.o") if p.name != "src_main.cpp.o")
            if not obj:
                raise SystemExit("Build with python3 build.py first")
            probe = Path(temp)/"sand_sources"
            subprocess.run([os.getenv("CXX", "c++"), "-std=c++20", "-O2", "-DTL_HEADLESS",
                            "-Isrc", "-isystem", "third_party", "tests/sand_sources.cpp",
                            *obj, "-ldl", "-pthread", "-o", probe], cwd=root, check=True)
            materials(probe, output)
    print("PASS sand grains and air-side forcing")
