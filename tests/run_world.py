#!/usr/bin/env python3
"""Exercise a Linux build's in-world interactions and checkpoint/pack CLI."""
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / "build"
EXE = BUILD / "tideline"


def run(*args, fail=False):
    result = subprocess.run([EXE, *args], cwd=ROOT, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, timeout=120)
    if result.returncode != (1 if fail else 0):
        raise RuntimeError(f"Unexpected exit {result.returncode}: {args}\n{result.stdout}")
    if "VUID-" in result.stdout or "SYNC-HAZARD" in result.stdout:
        raise RuntimeError(result.stdout)
    return result.stdout


def check_cli(folder):
    save, pack = folder / "trip.sav", folder / "wind.pack"
    run("--exec", "set wind.speed 9", "--export-pack", pack)
    assert "wind.speed 9" in pack.read_text().splitlines()
    run("--planet", "91", "0", "--export-pack", pack, fail=True)
    run("--mode", "unknown", "--export-pack", pack, fail=True)
    common = ["--pack", pack, "--width", "320", "--height", "180",
              "--warmup", "1", "--validate"]
    run("--seed", "73", "--planet", "19.5", "-154.9", "--mode", "survival",
        "--shot", folder / "first.png", "--save", save, *common)
    copy = folder / "resumed.sav"
    log = run("--load", save, "--shot", folder / "resume.png", "--save", copy, *common)
    assert "[world] seed=73 " in log and "sector=0 " in log
    assert copy.read_bytes()[:4] == b"TIDE"
    run("--load", copy, "--export-pack", folder / "resume.pack")
    assert "camera.walkMode 1" in (folder / "resume.pack").read_text().splitlines()
    save.write_bytes(save.read_bytes()[:-1])
    run("--load", save, "--export-pack", pack, fail=True)
    pack.write_text("tideline-pack 1\nwind.speed 5\nwind.speed 7\n")
    run("--pack", pack, "--export-pack", folder / "invalid.pack", fail=True)
    print("PASS saved planet, mode, pack, corrupt checkpoint and invalid inputs")


def main():
    if not EXE.exists():
        raise SystemExit("Run python3 build.py first")
    objects = sorted(p for p in (BUILD / "obj").glob("*.o") if p.name != "src_main.cpp.o")
    with tempfile.TemporaryDirectory(dir=BUILD) as tmp:
        folder = Path(tmp)
        binary = folder / "planet_window"
        subprocess.run([os.getenv("CXX", "c++"), "-std=c++20", "-O2", "-DTL_HEADLESS",
                        "-I", "src", "-isystem", "third_party", "tests/planet_window.cpp",
                        *objects, "-ldl", "-pthread", "-o", binary], cwd=ROOT, check=True)
        for options in ([], ["cpu"]):
            result = subprocess.run([binary, folder / "fieldwork.sav", *options], cwd=ROOT,
                                    timeout=120, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                    text=True)
            print(result.stdout)
            result.check_returncode()
            if "VUID-" in result.stdout or "SYNC-HAZARD" in result.stdout:
                raise RuntimeError("Vulkan validation failed")
        check_cli(folder)


if __name__ == "__main__":
    main()
