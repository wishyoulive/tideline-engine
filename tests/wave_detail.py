"""Compare forecast and reference timesteps on the same GPU. No timing gate."""
import math
from pathlib import Path
import re
import statistics
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
EXE = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else ROOT/"build/tideline"
CASES = {
    "shelf": ("beach", ""),
    "current": ("channel", "set wind.speed 9; set shore.maxDz 0.001"),
    "storm": ("beach", "set wind.speed 24; set ocean.swell 3; set weather.precipitation 0.8"),
    "dry": ("dry", "set swash.inflow.mean -5; set wind.speed 0; set ocean.swell 0"),
    "floor": ("bowl", "set swash.substeps 12; set ocean.swell 0; set wind.speed 0"),
}


def run(folder, name, adaptive):
    mode, settings = CASES[name]
    prefix = folder/(name + str(adaptive))
    args = [EXE, "--width", "320", "--height", "180", "--seed", "1337",
            "--warmup", "20", "--bench", "60", "--sim-init", mode, "--exec",
            f"set lod.waveCfl {adaptive}; {settings}", "--dump-sim", prefix]
    result = subprocess.run(args, cwd=ROOT, text=True, capture_output=True)
    log = result.stdout + result.stderr
    if result.returncode:
        raise RuntimeError(log)
    assert "backend=GPU" in log, log
    samples = re.findall(r"swash=([0-9.]+) .*wave_steps=(\d+) signal_mps=([0-9.]+)", log)
    assert len(samples)==61, log
    steps = [int(row[1]) for row in samples]
    for _, count, velocity in samples:
        # Every forecast also covers the measured input signal.
        assert float(velocity)/60/0.25 <= 0.4501*int(count), (name,count,velocity)
    line = next(line for line in log.splitlines() if line.startswith("[sim] volume_m3"))
    values = dict(re.findall(r"([a-z_]+)=([^ ]+)", line))
    for key in ("now","max_speed","sediment","foam","stranded","wet_cells"):
        values[key] = float(values[key])
        assert math.isfinite(values[key]) and values[key]>=0, (name,key,values)
    assert values["max_speed"] <= 20.001
    values["steps"] = steps
    values["ms"] = statistics.median(float(row[0]) for row in samples)
    return values


def main():
    with tempfile.TemporaryDirectory() as tmp:
        for name in CASES:
            a,b = (run(Path(tmp),name,k) for k in (0,1))
            delta = abs(a["now"]-b["now"])/max(a["now"],1)
            wet = abs(a["wet_cells"]-b["wet_cells"])/max(a["wet_cells"],1)
            print(f'{name:8} volume delta {delta:.6%}, wet cells delta {wet:.4%}, '
                  f'steps {sum(a["steps"])} -> {sum(b["steps"])}, '
                  f'median GPU {a["ms"]:.2f} -> {b["ms"]:.2f} ms',flush=True)
            assert delta < 0.003 and wet < 0.025, (name,a,b)
            if name=="shelf":
                assert sum(b["steps"]) < sum(a["steps"])
                assert run(Path(tmp),name,1)["hash"] == b["hash"]
            if name=="floor":
                assert set(b["steps"])=={12} and b["hash"]==a["hash"]
    print("Adaptive wave steps passed")


if __name__=="__main__":
    main()
