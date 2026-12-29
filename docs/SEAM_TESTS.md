# Extreme tide, foam and seam checks

Run these checks from the repository root after a native headless build.
They use Python 3.9+, NumPy 1.20+ and the PNG reader in
`tests/run_swash_tests.py`. Pillow speeds up decoding and is optional.

```sh
python3 tests/seam_fuzz.py --selftest
python3 tests/seam_fuzz.py --storm
python3 tests/seam_fuzz.py
python3 tests/seam_fuzz.py --seed 1123 --count 24
```

The self-test injects a checkerboard patch, two grid seams and a triangular
edge into synthetic arrays. It also checks that a smooth slope passes. This
test runs without a GPU. The other commands request Vulkan validation when
installed and require the GPU swash backend.

The default run writes seven 640×360 frames, solver PNGs, logs and
`results.json` under `shots/seams/`. The JSON records command arguments,
device name and metrics for captures that pass. A failing case prints its
name so its PNGs and log can be examined. Reuse the seed and count to replay
the same sample sequence.

* `--storm` isolates a shoreline regression at +5 m tide under extreme
  forcing. Looking down from 150 m exposes the former ocean mesh cutoff
  at z = 20 m. Extending the mesh to z = 300 m reduced the strongest line
  jump from 0.487 to 0.081 on a Radeon RX 640. The 1000 m/s wind input
  deliberately exceeds the model's nominal range.
* Two calm captures inject identical surface foam and submerged gas into
  wet cells with new entrainment disabled. Suspended foam coverage must fall
  over 60 warm-up steps, equivalent to two simulation seconds.
* Four additional cases cycle through both lateral boundaries, the inlet,
  the shoreline and the inland edge, with tide offsets of −5, 0 and +5 m.
  The seed controls the world seed, camera, wind, waves, temperature, foam
  generation and warm-up duration. Use `--count` to vary the sample size.

The checkerboard detector correlates mixed finite differences against
alternating cell parity in overlapping 10×10 windows. A peak contrast of
0.14 or more fails in frame luminance, water depth, speed, bed wetness,
suspended foam or canonical shore wetness. The seam detector scans for a
signed luminance change of at least 0.18 averaged over 120 pixels along
horizontal, vertical and ±45° lines. Cameras face down to keep the horizon
out of the scan. Thresholds are normalized to the PNG range.

These are visual regression indicators. Repeated natural edges may trigger
a failure. Short edges, other angles and values clipped by the display
channels can escape detection. The checks also examine the reported water
volume, wet cells, speed cap and foam bounds. The open boundary can
exchange large amounts of water with the ocean, especially under imposed
changes in inlet level. For solver conservation,
dry-bed and still-water controls, use the swash verification suite.
