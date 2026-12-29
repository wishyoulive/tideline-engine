#!/usr/bin/env python3
"""Compare Vulkan sky and land views with equal cloud mass in different places."""
import argparse
import math
from pathlib import Path
import subprocess
import tempfile

from cloud_transport import HEIGHT, WIDTH, centre_light, mae
from run_swash_tests import EXE, read_png

SUN = (0, 12, 0, 45, 58)
BEACH = (0, 22, 32, 0, -72)
ABOVE = (0, 3700, 0, 0, -60)


def capture(exe, folder, name, camera=SUN, seed=1337, volume=1, nuclei=100, frames=0, sun=(45, 58)):
    path = folder / (name + ".png")
    settings = ("set swash.enabled 0; set refl.enabled 0; set post.grain 0; "
                "set post.flare 0; set post.godrays 0; set post.bloom 0; set post.vignette 0; "
                f"set sun.elevation {sun[1]}; set sun.azimuth {sun[0]}; set sky.clouds 0.55; "
                f"set weather.timeScale 6; set weather.nuclei {nuclei}; set weather.volume {volume}")
    advance = ["--bench", str(frames)] if frames else []
    proc = subprocess.run([str(exe), *advance, "--seed", str(seed), "--preset", "1", "--live", "--warmup", "0",
                           "--width", str(WIDTH), "--height", str(HEIGHT), "--shot", str(path),
                           "--camera", *map(str, camera), "--exec", settings],
                          text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120)
    row = next((s for s in proc.stdout.splitlines() if s.startswith("[atmosphere] t=")), None)
    if proc.returncode or not row:
        raise RuntimeError(proc.stdout)
    air = {k: float(v) for k, v in (s.split("=") for s in row.split()[1:])}
    assert all(math.isfinite(v) for v in air.values())
    image = read_png(str(path))
    assert (image["w"], image["h"]) == (WIDTH, HEIGHT)
    pixels, channels = image["data"], image["c"]
    return bytes(v for i in range(0, len(pixels), channels) for v in pixels[i:i+3]), air


def light(rgb):
    return sum(rgb) / (255 * len(rgb))


def check(exe, folder):
    # These seeds rearrange the initial atmospheric columns. Their domain
    # means and the procedural noise textures are identical. Looking straight
    # at the sun isolates local attenuation due to the intervening column.
    blocked, a = capture(exe, folder, "blocked")
    open_sky, b = capture(exe, folder, "open", seed=1338)
    off, _ = capture(exe, folder, "off", volume=0)
    off2, _ = capture(exe, folder, "off2", seed=1338, volume=0)
    changed, control = mae(blocked, open_sky), mae(off, off2)
    dim, sun = centre_light(blocked), centre_light(open_sky)
    print(f"Seed change in sky RGB {changed:.5f}, without volume {control:.5f}")
    print(f"Solar disc brightness through a cloudy column {dim:.4f}, a clear column {sun:.4f}")
    assert 0.50 < a["cover"] < 0.60 and a["tau"] > 0
    for key in ("cover", "tau", "base_m", "top_m", "radius_um"):
        assert math.isclose(a[key], b[key], rel_tol=1e-4)
    assert control < 0.002 and changed > 0.025
    assert sun > 0.90 and sun - dim > 0.07

    # Keep terrain, camera, physical weather and sky illumination fixed.
    # Planar reflections are off. Only the projected cloud shadow changes.
    shaded, _ = capture(exe, folder, "shade", BEACH, seed=1338, volume=0)
    lit, _ = capture(exe, folder, "light", BEACH, seed=1338)
    print(f"Surface brightness under projected clouds {light(shaded):.4f}, in sun {light(lit):.4f}")
    assert light(lit) > light(shaded) + 0.015

    # From above, rays cross the cloud layer during the post pass.
    aerial, _ = capture(exe, folder, "above", ABOVE)
    fallback, _ = capture(exe, folder, "above_off", ABOVE, volume=0)
    print(f"Aerial RGB change {mae(aerial, fallback):.5f}")
    assert mae(aerial, fallback) > 0.02

    # A smaller activation count produces larger droplets and less
    # extinction from the same water path. Check the rendered response.
    coarse, c = capture(exe, folder, "larger_drops", nuclei=10)
    print(f"Droplet radius {a['radius_um']} to {c['radius_um']} um, "
          f"optical depth {a['tau']} to {c['tau']}, RGB change {mae(blocked, coarse):.5f}")
    assert c["radius_um"] > 1.7*a["radius_um"] and 0 < c["tau"] < 0.65*a["tau"]
    assert mae(blocked, coarse) > 0.003

    # Cross several upload boundaries while reusing the same GPU image.
    later, d = capture(exe, folder, "evolved", frames=18)
    print(f"At t={d['t']:.2f} s the optical depth is {d['tau']}, "
          f"RGB change {mae(blocked, later):.5f}")
    assert d["t"] > a["t"] + 1 and abs(d["tau"] - a["tau"]) > 0.01
    assert 0.0005 < mae(blocked, later) < 0.10

    # A downward ray can see sky beyond the finite ocean. The low-sun
    # attenuation must continue across horizontal until the first water
    # pixel. Sample away from the sun and its reflection. Preset 1 has a
    # vertical field of view of 56 degrees.
    low, _ = capture(exe, folder, "horizon", (0, 5, 15, -3, -7.5), sun=(-22, 7.5))
    offset = math.tan(math.radians(7.5)) / (2 * math.tan(math.radians(28)))
    y = math.ceil(HEIGHT * (0.5 - offset) - 0.5)
    start, end = 5 * WIDTH // 8, 9 * WIDTH // 10
    rows = [light(low[3*(i*WIDTH + start):3*(i*WIDTH + end)]) for i in range(y-2, y+2)]
    peak = max(b - a for a, b in zip(rows, rows[1:]))
    print(f"Largest brightness rise across the sea horizon {peak:.5f}")
    assert peak < 0.025


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path, nargs="?", default=Path(EXE))
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        check(args.executable.resolve(), Path(tmp))
