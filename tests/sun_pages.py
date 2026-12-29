"""Test resident sun pages against the identical 8K fallback on a close stone."""
from argparse import ArgumentParser
from pathlib import Path
from subprocess import run
import re

from run_swash_tests import EXE, read_png


def capture(exe, folder, key, size, budget, limit=2048):
    path = folder / (key + ".png")
    command = [exe, "--validate", "--width", "384", "--height", "216",
               "--camera", "-2.72", "1.42", "10.65", "0", "-38",
               "--warmup", "0", "--bench", "3", "--shot", str(path), "--exec",
               f"set shadow.size {size}; set shadow.pages {budget}; set shadow.atlasMax {limit}; "
               "set sun.elevation 28; set sun.azimuth 140; set shadow.rate 0; "
               "set swash.enabled 0; set post.bloom 0; set post.grain 0"]
    p = run(command, text=True, capture_output=True, timeout=240)
    log = p.stdout + p.stderr
    (folder / (key + ".log")).write_text(log)
    if p.returncode or "Validation Error" in log or "VUID-" in log:
        raise RuntimeError(log[-2200:])
    info = re.findall(r"shadow_pitch_mm=([\d.]+) shadow_pages=(\d+) page_updates=(\d+) "
                      r"fallback_pitch_mm=([\d.]+)", log)
    assert len(info) == 4, log[-2200:]
    resident = [int(row[1]) for row in info]
    active = budget and size >= 16384 and limit >= 2048
    for frame, (pitch, slots, draws, fallback) in enumerate(info):
        assert abs(float(pitch)-56000/size) < 0.001
        assert abs(float(fallback)-56000/(8192 if active else size)) < 0.001
        assert int(draws) <= budget and int(slots) <= 64
        if active:
            assert int(slots) > 0 and int(slots) <= (frame+1)*budget
        else:
            assert int(slots) == int(draws) == 0
    print(key, "resident", resident, "pitch mm", info[-1][0], flush=True)
    if active:
        assert resident[-1] > resident[0]
    return read_png(str(path))["data"]


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--exe", default=EXE)
    parser.add_argument("--out", type=Path, default=Path("shots/sun_pages"))
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    base = capture(args.exe, args.out, "base", 8192, 0)
    paged = capture(args.exe, args.out, "paged", 32768, 8)
    compact = capture(args.exe, args.out, "compact", 32768, 8, 1024)
    delta = [abs(x-y) for x, y in zip(base, paged)]
    # A genuine page hit must alter a shadow. Most unshadowed pixels stay
    # identical because the same four underlying clipmaps cover the frame.
    changed = sum(v > 1 for v in delta)/len(delta)
    print("Changed fraction", changed, "peak", max(delta), flush=True)
    assert 1e-5 < changed < 0.4 and max(delta) > 3
    assert len(set(compact)) > 64 and len(set(base)) > 64
    print("PASS tiled shadows, cache growth, page-size fallback and rendered contact detail")


if __name__ == "__main__":
    main()
