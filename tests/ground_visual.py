#!/usr/bin/env python3
"""Compare instanced ground cover and the forest floor on Vulkan."""
import argparse
from pathlib import Path
import re
import subprocess
import tempfile

from run_swash_tests import EXE, read_png

PINE = "--surface 45 -30 --camera -7.91358 245.27 -24.20288 51.31125 -18"
PALM = "--surface 0 -15 --preset 1"
ISLAND = "--preset 4 --camera -4.7 3.64 34 -8 4"
W, H = 640, 360


def shot(exe, folder, name, view, settings=""):
    path = folder / (name+".png")
    mirror = folder / (name+"-mirror.png")
    options = ("set perf.breakdown 1; set post.grain 0; set post.flare 0; "
               "set sky.clouds 0; set sun.elevation 26; set wind.speed 9; "
               "set wind.angle 1.43; " + settings)
    args = [str(exe), "--validate", "--seed", "1337", *view.split(), "--width", str(W),
            "--height", str(H), "--warmup", "0", "--shot", str(path),
            "--exec", options, "--dump-refl", str(mirror)]
    run = subprocess.run(args, text=True, capture_output=True, timeout=180)
    if run.returncode or re.search("Validation (Error|Warning)|VUID-|SYNC-HAZARD", run.stderr, re.I):
        raise RuntimeError(run.stdout + run.stderr)
    stats = re.search(r"\[cover\] resident=(\d+) visible=(\d+) triangles=(\d+)", run.stderr)
    counts = tuple(map(int, stats.groups())) if stats else (0, 0, 0)
    print(name, "resident, visible, triangles", *counts, flush=True)

    def rgb(p):
        pic = read_png(str(p))
        return bytes(x for i in range(0, len(pic["data"]), pic["c"]) for x in pic["data"][i:i+3])

    return rgb(path), rgb(mirror), counts


def error(a, b, part=0):
    assert len(a) == len(b)
    start = int(part*len(a))
    return sum(abs(x-y) for x, y in zip(a[start:], b[start:])) / (255*(len(a)-start))


def check(exe, folder):
    def capture(name, view=PINE, settings=""):
        return shot(exe, folder, name, view, settings)

    near, _, (resident, visible, triangles) = capture("pine")
    substrate, _, no_draw = capture("floor", settings="set foliage.groundRange 0")
    bare, _, absent = capture("bare", settings="set foliage.groundCover 0")
    assert resident > visible > 400 and triangles > 6*visible
    assert not any(no_draw) and not any(absent)
    sil = error(near, substrate, .5)
    mat = error(substrate, bare, .5)
    print(f"Blades {sil:.6f}, soil {mat:.6f}")
    assert .007 < sil < .35 and .02 < mat < .45
    unculled, _, full = capture("all", settings="set render.culling 0")
    assert full[0] == full[1] == resident
    diff = error(near, unculled)
    print(f"Unculled difference {diff:.8f}")
    assert diff < .0001
    still, _, _ = capture("still", settings="set foliage.windResponse 0")
    response = error(near, still, .60)
    print(f"Near wind response {response:.6f}")
    assert response > .001
    precise, _, ref = capture("full", settings="set lod.enabled 0")
    delta = error(near, precise)
    print(f"LOD difference {delta:.6f}, triangle fraction {triangles/ref[2]:.3f}")
    assert delta < .042 and triangles < .55*ref[2]
    palm, _, tropics = capture("palm", PALM)
    no_palm, _, _ = capture("palm-off", PALM, "set foliage.groundCover 0")
    change = error(palm, no_palm, .50)
    print(f"Palm understory {change:.6f}")
    assert tropics[1] > 300 and change > .01
    island, water, island_counts = capture("island", ISLAND)
    full, mirror, _ = capture("island-all", ISLAND, "set render.culling 0")
    print(f"Island culling {error(island,full):.8f}, reflection {error(water,mirror):.8f}")
    assert island_counts[1] > 0 and max(error(island,full),error(water,mirror)) < .0003


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--exe", type=Path, default=Path(EXE))
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        folder = args.output or Path(work)
        folder.mkdir(parents=True, exist_ok=True)
        check(args.exe.resolve(), folder)
    print("PASS ground mesh, soil, wind, LOD, coastal and chart culling")
