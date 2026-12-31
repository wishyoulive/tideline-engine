#!/usr/bin/env python3
"""Measure a fixed scene. Check GPU phase accounting and save results for comparison."""
import argparse
import json
from pathlib import Path
import re
import statistics
import subprocess

from run_swash_tests import EXE


def measurements(log, frames):
    def rows(tag):
        return [{k: float(v) for k, v in re.findall(r"\b(\w+)=([0-9.]+)", row)}
                for row in log.splitlines() if row.startswith(f"[{tag}] ") and "=" in row]
    gpu = rows("perf")[-frames:]
    detail = rows("profile")[-frames:]
    cpu = rows("cpu")[-frames:]
    bench = rows("bench")
    if not all(len(group) == frames for group in (gpu, detail, cpu)) or len(bench) != 1:
        raise RuntimeError("Expected every frame to have timing data. Check Vulkan timestamp support.")
    if bench[0]["frames"] != frames:
        raise RuntimeError("Inconsistent benchmark length")
    for g, d in zip(gpu, detail):
        if g["gpu_total"] <= 0:
            raise RuntimeError("Invalid GPU time")
        for key, names in {
                "gpu_total": "swash sky refl main bloom post",
                "refl": "clipmaps pages mirror_geo mirror_sky",
                "main": "prepass ground rocks_actors foliage water sky_clouds particles",
                "post": "scene_post output"}.items():
            measured = g if key == "gpu_total" else d
            if abs(g[key] - sum(measured[name] for name in names.split())) > 0.04:
                raise RuntimeError(f"Inconsistent {key} timer group {g}, {d}")

    def med(group):
        return {k: statistics.median(x[k] for x in group) for k in group[0]}

    views = rows("viewport")[-frames:]
    return dict(bench=bench[0], gpu=med(gpu), passes=med(detail), cpu=med(cpu),
                viewports=sorted({(int(v["width"]), int(v["height"])) for v in views}),
                device=next(line[16:] for line in log.splitlines() if line.startswith("[tideline] GPU: ")),
                sizes=re.findall(r"\[vk\] Texture estimate (.*)", log))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=EXE)
    parser.add_argument("--out", type=Path, help="Write JSON and the raw log next to it")
    parser.add_argument("--width", type=int, default=1280)
    parser.add_argument("--height", type=int, default=720)
    parser.add_argument("--frames", type=int, default=120)
    parser.add_argument("--settle", type=int, default=32)
    parser.add_argument("--warmup", type=int, default=8)
    parser.add_argument("--hz", type=int, default=60)
    parser.add_argument("--preset", type=int, default=1)
    parser.add_argument("--seed", type=int, default=1337)
    parser.add_argument("--surface", nargs=2, type=float, metavar=("LAT", "LON"))
    parser.add_argument("--camera", nargs=5, type=float, metavar=("X", "Y", "Z", "YAW", "PITCH"))
    parser.add_argument("--exec", default="", dest="settings")
    parser.add_argument("--gpu", default="")
    parser.add_argument("--live", action="store_true")
    parser.add_argument("--validate", action="store_true")
    args = parser.parse_args()
    options = []
    if args.surface:
        options += ["--surface", *map(str, args.surface)]
    if args.camera:
        options += ["--camera", *map(str, args.camera)]
    if args.live:
        options.append("--live")
    if args.validate:
        options.append("--validate")
    if args.gpu:
        options += ["--gpu", args.gpu]
    cmd = [str(args.exe.resolve()), "--width", str(args.width), "--height", str(args.height),
           "--preset", str(args.preset), "--seed", str(args.seed), "--warmup", str(args.warmup),
           "--exec", f"{args.settings}; set perf.log 1; set perf.breakdown 1",
           "--bench", str(args.frames), "--settle", str(args.settle), "--bench-hz", str(args.hz), *options]
    result = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if args.out:
        args.out.parent.mkdir(exist_ok=True, parents=True)
        args.out.with_suffix(".log").write_text(result.stdout)
    if result.returncode or "VUID-" in result.stdout or "Validation Error" in result.stdout:
        raise RuntimeError(result.stdout[-3500:])
    report = json.dumps(dict(command=cmd, **measurements(result.stdout, args.frames)), indent=2)
    if args.out:
        args.out.write_text(report + "\n")
    print(report)


if __name__ == "__main__":
    main()
