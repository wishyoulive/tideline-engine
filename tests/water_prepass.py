#!/usr/bin/env python3
"""Compare the depth prepass against unmasked opaque material shading."""
from argparse import ArgumentParser
from pathlib import Path
from run_swash_tests import EXE, read_png
import re
from statistics import median
import subprocess
import tempfile


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--exe", default=EXE)
    cli.add_argument("--size", nargs=2, type=int, default=(640, 360))
    mode=cli.add_mutually_exclusive_group()
    mode.add_argument("--check-culling", action="store_true", help="compare clipped and complete geometry")
    mode.add_argument("--check-terrain", action="store_true", help="compare specialized and general terrain passes")
    cli.add_argument("--frames", type=int, default=6)
    cli.add_argument("--warmup", type=int, default=5)
    args = cli.parse_args()
    cases = [
        ("beach", ["--preset", "1"], ""),
        ("shallow", ["--preset", "2"], "set ocean.tide -0.22"),
        ("storm", ["--preset", "3"], "set wind.speed 22; set ocean.swell 1.85"),
        ("aerial", ["--camera", "4", "110", "31", "14", "-62"], ""),
        ("edge", ["--camera", "121", "9", "-55", "12", "-40"], ""),
        ("under", ["--camera", "-8", "-1.7", "-37", "12", "45"], ""),
        ("dry", ["--sim-init", "dry", "--preset", "4"], ""),
    ]
    setting="render.waterPrepass"
    if args.check_terrain:
        setting="render.terrainVariants"
        cases.extend([
            ("bubbles", ["--preset","2"], "set debug.view 25"),
            ("soil", ["--preset","1"], "set debug.surface 5"),
            ("film", ["--preset","1"], "set debug.view 5"),
        ])
    if args.check_culling:
        setting="render.culling"
        cases.extend([
            ("overhead", ["--camera","0","55","16","0","-88"], ""),
            ("grove", ["--preset","4"], "set sun.elevation 15; set sun.azimuth 148"),
            ("rear", ["--camera","-10","2","6","180","-7"], ""),
        ])
    with tempfile.TemporaryDirectory() as temp:
        for index, (name, camera, mode) in enumerate(cases):
            frames={}
            gpu={}
            for pre in ((0,1) if index%2==0 else (1,0)):
                shot=Path(temp)/f"{name}-{pre}.png"
                command = [args.exe, "--seed", "1337", *camera, "--width", str(args.size[0]),
                           "--height", str(args.size[1]), "--warmup", str(args.warmup), "--bench", str(args.frames),
                           "--exec", f"set {setting} {pre}; {mode}", "--shot", str(shot)]
                result=subprocess.run(command, capture_output=True, text=True, timeout=180)
                log=result.stdout+result.stderr
                if result.returncode or not shot.exists():
                    raise RuntimeError(log)
                assert setting+" = " in log, log
                frames[pre]=read_png(str(shot))["data"]
                times=[float(v) for v in re.findall(r"\bmain=([0-9.]+)",log)]
                gpu[pre]=median(times[-args.frames:]) if times else 0
            samples=len(frames[0])
            assert samples==len(frames[1]) and samples>0
            error=[abs(x-y) for x,y in zip(*frames.values()) if x!=y]
            print(f"{name}: main {gpu[0]:.2f} -> {gpu[1]:.2f} ms, "
                  f"{len(error)}/{samples} samples differ, peak {max(error,default=0)}",flush=True)
            # One quantization step on at most a few shared triangle edges.
            assert max(error,default=0)<=1 and len(error)<=samples//1000


if __name__=="__main__":
    main()
