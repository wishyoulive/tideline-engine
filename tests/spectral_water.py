#!/usr/bin/env python3
"""Check independently varied optical coefficients through the actual Vulkan draw."""
from pathlib import Path
import argparse
import tempfile
from cloud_transport import capture, mae, EXE


def means(image):
    patch = image[len(image)//2:]
    return [sum(patch[c::3]) * 3 / (255 * len(patch)) for c in range(3)]


def check(exe, folder):
    down = (0, 3680, 0, 0, -34)
    sky = (0, 3, 14, 0, 35)

    def sample(name, camera, options):
        return capture(exe, folder, name, camera, "set sky.clouds 0; set sun.azimuth -45; " + options)

    sea = sample("sea", down, "")
    clear = sample("clear", down, "set ocean.absorption550 0; set ocean.backscatter550 0")
    hazy = sample("hazy", down, "set ocean.absorption550 0.12; set ocean.backscatter550 0.04")
    assert means(sea)[2] - means(sea)[0] > 0.10
    assert means(clear)[2] > means(clear)[1] > means(clear)[0]
    assert means(hazy)[1] > means(clear)[1] + 0.04
    assert mae(hazy, sea) > 0.02
    print(f"PASS particle response, mean pixel change {mae(hazy, sea):.4f}")

    warm = sample("warm", sky, "set sun.temperatureK 3300")
    cool = sample("cool", sky, "set sun.temperatureK 8500")
    assert means(warm)[0] > means(cool)[0] and means(cool)[2] > means(warm)[2]
    assert mae(warm, cool) > 0.06
    print(f"PASS spectral sky, mean pixel change {mae(warm, cool):.4f}")

    # Look across the boundary of total internal reflection.
    window = (0, -1.8, -44, 0, 41.5)
    fresh = sample("fresh", window, "set ocean.salinity 0; set ocean.temperatureC 30")
    salt = sample("salt", window, "set ocean.salinity 35; set ocean.temperatureC 0")
    assert mae(fresh, salt) > 0.0005
    print(f"PASS refractive index, mean pixel change {mae(fresh, salt):.6f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=Path(EXE))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        folder = args.out.resolve() if args.out else Path(tmp)
        folder.mkdir(exist_ok=True, parents=True)
        check(args.exe.resolve(), folder)
