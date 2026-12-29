#!/usr/bin/env python3
"""Run the standalone physics suites against the objects from a Linux build."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / "build"
OUT = BUILD / "kernels"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=min(3, os.cpu_count() or 1))
    parser.add_argument("suites", nargs="*", help="optional module names such as rigid_dem or weather3d")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    modules = {p.name[:-len("_test.cpp")]: p
               for p in sorted((ROOT / "tools/physics").glob("*_test.cpp"))}
    unknown = set(args.suites) - modules.keys()
    if unknown:
        parser.error("unknown modules " + ", ".join(sorted(unknown)))
    objects = sorted((BUILD / "obj").glob("src_physics*.o"))
    params = BUILD / "obj/src_core_params.cpp.o"
    if not objects or not params.exists():
        parser.error("run python3 build.py first")
    OUT.mkdir(parents=True, exist_ok=True)

    def run(name):
        binary = OUT / (name + "_test")
        log = binary.with_suffix(".log")
        with log.open("w") as output:
            compile_cmd = [os.getenv("CXX", "c++"), "-std=c++20", "-O2", "-Isrc",
                           modules[name], *objects, params, "-pthread", "-o", binary]
            try:
                subprocess.run(compile_cmd, cwd=ROOT, stdout=output, stderr=subprocess.STDOUT,
                               check=True)
                subprocess.run([binary], cwd=OUT, stdout=output, stderr=subprocess.STDOUT,
                               check=True)
            except (OSError, subprocess.CalledProcessError) as error:
                output.write(f"\n{error}\n")
                print(f"FAIL {name}  {log}", flush=True)
                return False
        print(f"PASS {name}", flush=True)
        return True

    # Run each suite once even if a name is repeated. Keep independent logs
    # so one broken module does not hide failures in other modules.
    suites = list(dict.fromkeys(args.suites or modules))
    with ThreadPoolExecutor(args.jobs) as workers:
        passed = sum(workers.map(run, suites))
    print(f"{passed}/{len(suites)} physics suites passed")
    return int(passed != len(suites))


if __name__ == "__main__":
    raise SystemExit(main())
