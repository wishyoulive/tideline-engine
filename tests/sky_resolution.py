#!/usr/bin/env python3
"""Compare the two optical sky layers to full integration in the same frame."""
import argparse
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from cloud_transport import mae
from run_swash_tests import EXE, read_png


def capture(exe, folder, name, scale, options, camera):
    shot = folder / f"{name}{scale}.png"
    mirror = folder / f"mirror_{name}{scale}.png"
    settings = ("set post.grain 0; set post.flare 0; set post.bloom 0; set post.godrays 0; "
                f"set render.cloudScale {scale}; {options}")
    result = subprocess.run([str(exe), "--width", "639", "--height", "359", "--seed", "1337",
                             "--preset", "1", "--validate", "--warmup", "0",
                             "--shot", str(shot), "--dump-refl", str(mirror), "--exec", settings,
                             *camera], text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
    if result.returncode or "VUID-" in result.stdout or "Validation Error" in result.stdout:
        raise RuntimeError(result.stdout[-4000:])
    return [read_png(str(path)) for path in (shot, mirror)]


def check(exe, folder):
    for name, options, camera in [
        ("sun", "set sky.clouds 0.22; set sun.elevation 33; set sun.azimuth 45",
         ["--camera", "0", "12", "0", "45", "33"]),
        ("coast", "set sky.clouds 0.5", []),
        ("volume", "set sky.clouds 0.66", ["--live", "--camera", "0", "1670", "0", "10", "25"]),
        ("clear", "set sky.clouds 0", []),
        ("submerged", "set sky.clouds 0.42", ["--camera", "0", "-2", "-50", "0", "-25"]),
    ]:
        full = capture(exe, folder, name, 1, options, camera)
        layered = capture(exe, folder, name, .5, options, camera)
        for i, (a, b) in enumerate(zip(full, layered)):
            assert a["w"] == b["w"] and a["h"] == b["h"]
            assert a["c"] == b["c"]
            err = mae(a["data"], b["data"])
            print(name, ("main", "mirror")[i], f"normalized MAE {err:.6f}")
            assert err < .012
            if name == "clear":
                assert err == 0
            if name == "coast":
                assert err > 0, "Scaled layer was not used"
            if name == "sun" and i == 0:
                # A ray through the centre of the disc should keep its peak.
                c = a["c"]
                p = (a["h"] // 2 * a["w"] + a["w"] // 2) * c
                assert abs(sum(a["data"][p:p+3]) - sum(b["data"][p:p+3])) < 32
    print("PASS scaled sky, transmitted sunlight and separate reflected eye")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=EXE)
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        check(args.exe.resolve(), Path(temp))
