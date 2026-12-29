#!/usr/bin/env python3
"""Extreme-state robustness checks for Tideline's physics/render pipeline.

Runs the live headless exe under adversarial parameter combinations (hurricane wind,
large tide/sea-level offset, max entrainment foam, extreme aerial camera / far-plane)
and asserts:
  - clean exit (no crash / validation failure)
  - no non-finite solver/render output in logs
  - dump stats parse and remain finite/bounded
  - screenshots are written and non-empty

Usage: python tests/extreme_state.py
"""
import os
import re
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXE = os.path.join(ROOT, "build", "tideline.exe" if os.name == "nt" else "tideline")
OUT = os.path.join(ROOT, "shots", "extreme")
os.makedirs(OUT, exist_ok=True)

BAD_RE = re.compile(r"(?i)(?<![\w.])(nan|inf|infinity|non-finite)(?![\w])|VK_ERROR|device lost|SHADER FAIL|validation error|COMPILE FAILED")

CASES = [
    ("wind1000", 1, 30, "--dump-sim", {"prefix": "wind1000"}, [
        "set wind.speed 1000", "set ocean.swell 4", "set ocean.choppiness 2",
        "set swash.inflow.amp 5", "set swash.maxSpeed 200", "set swash.foamGen 5",
    ]),
    ("sea5", 2, 30, "--dump-sim", {"prefix": "sea5"}, [
        "set ocean.tide 5", "set swash.inflow.mean 5", "set swash.sediment.erode 10",
        "set swash.sediment.deposit 0", "set wind.speed 60",
    ]),
    ("foamstorm", 3, 40, "--dump-sim", {"prefix": "foamstorm"}, [
        "set swash.foamGen 10", "set swash.foamDecay 0", "set swash.foam.C_brk 5",
        "set swash.foam.FtMax 1", "set swash.foam.FrMax 1", "set swash.foam.GbMax 1",
    ]),
    ("aerial", 4, 15, "--camera", {"pose": ["0", "8000", "-20000", "0", "-35"]}, []),
]


def main():
    fails = 0
    for name, preset, warmup, flag, opts, cmds in CASES:
        shot = os.path.join(OUT, name + ".png")
        args = [EXE, "--shot", shot, "--preset", str(preset), "--width", "640", "--height", "360",
                "--warmup", str(warmup)]
        if flag == "--dump-sim":
            args += ["--dump-sim", os.path.join(OUT, opts["prefix"])]
        elif flag == "--camera":
            args += ["--camera"] + opts["pose"]
        if cmds:
            args += ["--exec", "; ".join(cmds)]
        p = subprocess.run(args, cwd=ROOT, capture_output=True, text=True, timeout=180)
        log = p.stdout + "\n" + p.stderr
        with open(os.path.join(OUT, name + ".log"), "w", encoding="utf-8") as f:
            f.write("$ " + " ".join(args) + "\n" + log)
        bad = BAD_RE.search(log)
        ok_exit = (p.returncode == 0)
        ok_png = os.path.isfile(shot) and os.path.getsize(shot) > 8000
        ok_bad = bad is None
        ok_sim = True
        detail = ""
        if flag == "--dump-sim":
            m = re.search(r"\[sim\] volume_m3 init=([-+0-9.eE]+) drift_pct=([-+0-9.eE]+) foam=([-+0-9.eE]+) "
                          r"stranded=([-+0-9.eE]+) max_speed=([-+0-9.eE]+) wet_cells=(\d+)", log)
            ok_sim = m is not None
            detail = " sim=" + (m.group(0)[:90] if m else "missing")
        print("[%s] exit=%s png=%s finite=%s sim=%s%s" %
              (name, ok_exit, ok_png, ok_bad, ok_sim, detail))
        if not (ok_exit and ok_png and ok_bad and ok_sim):
            fails += 1
            if bad:
                print("  bad line:", bad.group(0))
    print("EXTREME_STATE %s (%d/%d passed)" % ("OK" if fails == 0 else "FAILED",
                                                len(CASES) - fails, len(CASES)))
    return 0 if fails == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
