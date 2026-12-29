#!/usr/bin/env python3
"""Exercise wind, exposure and resolution changes on the native water surface."""

import argparse
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from run_swash_tests import EXE, parse_log, png_array, read_png


def capture(args, folder, name, controls, *, scale=1, steps=0):
    # These samples look away from the rocks. The analysis window is wholly
    # inside the shallow-water domain at the seed and camera used here.
    path = folder / (name + ".png")
    settings = {"post.grain": 0, "post.flare": 0, "post.godrays": 0, "ocean.swell": 0,
                "wind.speed": 4.5, "sky.clouds": 0.16, **controls}
    command = [args.exe, "--shot", path, "--width", str(640 * scale),
               "--height", str(360 * scale), "--seed", "1337", "--preset", "3",
               "--camera", "0", "1.4", "-18", "0", "-11", "--warmup", "0",
               "--exec", "; ".join(f"set {k} {v}" for k, v in settings.items())]
    if args.gpu:
        command += ["--gpu", args.gpu]
    if steps:
        command += ["--bench", str(steps)]
    process = subprocess.run(command, capture_output=True, text=True, timeout=180)
    log = process.stdout + process.stderr
    (folder / (name + ".log")).write_text(log, encoding="utf-8")
    if process.returncode or parse_log(log)["issues"] or any(f"{k} = " not in log for k in settings):
        raise RuntimeError(log)
    rgb = png_array(read_png(str(path)))
    if rgb.shape != (360 * scale, 640 * scale, 3):
        raise RuntimeError(f"Unexpected frame size in {path}")
    luma = rgb.mean(axis=2).reshape(360, scale, 640, scale).mean(axis=(1, 3))
    region = luma[185:335, 192:448]
    print(f"{name:12} mean {region.mean():.4f} dx {detail(region):.4f}", flush=True)
    return region


def detail(a):
    # A flat mirror still has large vertical changes from the horizon. Sample
    # variation across the view, independent of that brightness gradient.
    return float(np.abs(np.diff(a, axis=1)).mean())


def change(a, b):
    return float(np.abs(a - b).mean())


def run(args, folder):
    def render(name, settings, **kwargs):
        return capture(args, folder, name, settings, **kwargs)

    calm = render("unforced", {"wind.speed": 0})
    light = render("light", {"wind.speed": 1})
    sea = render("breeze", {})
    reverse = {"wind.angle": 3.14159, "wind.fetch": 50}
    fetch = render("short_fetch", reverse)
    no_chop = render("no_chop", {**reverse, "ocean.choppiness": 0})
    low = render("economy", {"render.quality": 0, "refl.scale": 0.25})
    high = render("fine", {"render.quality": 2}, scale=2)
    next_frame = render("step", {}, steps=1)
    sun = {"sun.azimuth": 0, "sun.elevation": 9, "sky.clouds": 0.0}
    glint = render("glint", sun)
    across = render("crosswind", {**sun, "wind.angle": 1.5707963})
    broad = render("rough", {**sun, "ocean.roughness": 0.25})

    def check(label, value, lower, upper):
        ok = lower < value < upper
        print(f"{'PASS' if ok else 'FAIL'} {label} ({value:.5f})", flush=True)
        if not ok:
            raise AssertionError(f"{label}, expected {lower} < {value} < {upper}")

    check("Light wind disturbs the mirror", detail(light) - detail(calm), 0.001, 0.05)
    check("A breeze resolves more waves", detail(sea) - detail(light), 0.001, 0.08)
    check("A short fetch retains surface waves", detail(fetch) / max(detail(sea), 1e-6), 0.48, 1.9)
    check("The choppiness control suppresses packets", detail(no_chop) / detail(fetch), -1e-6, 0.55)
    check("Reduced reflections retain wind response", detail(low) / detail(sea), 0.5, 1.8)
    check("Normal detail survives area averaging", detail(high) / detail(sea), 0.45, 1.8)
    check("Mean brightness survives the resolution change", abs(float(high.mean() - sea.mean())), -1e-6, 0.04)
    check("Packet motion stays coherent over a step", change(sea, next_frame), 0.001, 0.08)
    check("The sun peaks on its reflected bearing",
          float(glint[:, 111:145].mean() - glint[:, :34].mean()), 0.12, 0.95)
    check("Wind direction moves the glints", change(glint, across), 0.01, 0.35)
    check("The roughness control changes the lobe", change(glint, broad), 0.003, 0.35)
    check("The reflection retains highlight detail", float((glint > 0.99).mean()), -1e-6, 0.18)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=Path(EXE))
    parser.add_argument("--gpu", help="Vulkan device substring")
    parser.add_argument("--out", type=Path, help="Preserve the PNGs and logs in this folder")
    args = parser.parse_args()
    args.exe = args.exe.resolve()
    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        run(args, args.out)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            run(args, Path(tmp))
