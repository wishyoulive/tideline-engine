#!/usr/bin/env python3
"""Compare every saved byte after a paused render and a split simulation."""
import argparse
import re
from pathlib import Path
from tempfile import TemporaryDirectory

from run_world import run


def compare(a, b):
    size = a.stat().st_size
    offset = 0
    with a.open("rb") as first, b.open("rb") as second:
        while True:
            x, y = first.read(1 << 19), second.read(1 << 19)
            if x != y:
                at = next((i for i, (f, g) in enumerate(zip(x, y)) if f != g), min(len(x), len(y)))
                raise AssertionError(f"{a.name} and {b.name} differ at byte {offset+at} "
                                     f"of {size} / {b.stat().st_size}")
            if not x:
                break
            offset += len(x)
    return size


def check(folder, gpu, live, regional=False):
    name = "gpu" if gpu else "cpu"
    if live:
        name += "-regional" if regional else "-live"
    common = ["--width", "320", "--height", "180", "--validate"]
    weather = "set weather.timeScale 6; set sky.clouds 0.55" if live else "set weather.precipitation 0.3"
    if regional:
        weather += "; set weather.regional 1"
    forcing = (f"set physics.gpu {gpu}; set ocean.swell 1.21; set wind.speed 6.7; "
               f"set swash.foam.initGb 0.00003; {weather}")
    initial = ["--seed", "1337", "--warmup", "2", "--preset", "3", "--exec"]
    if live:
        serial = [*initial, forcing + "; set sim.workers 1", "--live"]
        initial.extend([forcing + "; set sim.workers 2", "--live"])
    else:
        initial.append(forcing)
    hashes = {}

    def simulate(tag, frames, *extra):
        path = folder / f"{name}-{tag}.sav"
        steps = ["--bench", str(frames)] if frames else []
        log = run(*common, *steps, *extra, "--shot", path.with_suffix(".png"),
                  "--dump-sim", folder / name, "--save", path)
        found = re.search(r" hash=([a-f0-9]+) now=([0-9.]+)", log)
        assert found, log
        assert ("[atmosphere]" in log) == live, log
        assert ("[photochemistry]" in log) == regional, log
        hashes[tag] = found[1]
        print(f"{path.name}   {path.stat().st_size:9d} bytes   water {found[1]}   {found[2]} m³", flush=True)
        return path

    first = simulate("first", 15, *initial)
    paused = simulate("paused", 0, "--load", first)
    compare(first, paused)
    resumed = simulate("resumed", 15, "--load", paused)
    direct = simulate("direct", 30, *initial)
    assert hashes["direct"] == hashes["resumed"]
    size = compare(direct, resumed)
    print(f"PASS {name} exact {size}-byte continuation through frame 30")
    if live:
        # Cloud transport and soil integration share a weather tick. Check
        # full state and rendered light against the serial path. Restore
        # only the saved thread preference, without advancing a frame.
        reference = simulate("serial", 30, *serial)
        compare(direct.with_suffix(".png"), reference.with_suffix(".png"))
        normalized = simulate("normalized", 0, "--load", reference, "--exec", "set sim.workers 2")
        compare(direct, normalized)
        print(f"PASS {name} exact serial and two-worker state and image")
    # The resampled state has a different discretization and must be able
    # to proceed in both directions without clearing the original scene.
    migrated = simulate("migrated", 2, "--load", first, "--exec", f"set physics.gpu {1-gpu}")
    returned = simulate("returned", 2, "--load", migrated, "--exec", f"set physics.gpu {gpu}")
    assert returned.stat().st_size > 1_000_000
    assert hashes["first"] != hashes["migrated"] != hashes["returned"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path)
    parser.add_argument("--live", action="store_true", help="Include live weather and its coupling to the coast")
    parser.add_argument("--regional", action="store_true", help="Add the 32 km weather domain and enable live weather")
    parser.add_argument("--backend", choices=["gpu", "cpu", "both"], default="both")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        out = args.out.resolve() if args.out else Path(tmp)
        out.mkdir(exist_ok=True, parents=True)
        for mode in (1, 0):
            if args.backend in ("both", "gpu" if mode else "cpu"):
                check(out, mode, args.live or args.regional, args.regional)
