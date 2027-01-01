#!/usr/bin/env python3
"""Verification suite for the real GPU swash simulation (Tideline Engine).

Runs the built headless executable (build/tideline or build/tideline.exe) for presets, debug views,
generic --sim-init modes, conservation/determinism checks and runtime parameter edits,
then analyses the resulting PNGs / [sim] statistics and writes a JSON + markdown-friendly
report under shots/swash_verify/.

Usage:
    python tests/run_swash_tests.py                 # full suite (includes clean build)
    python tests/run_swash_tests.py --skip-build    # reuse the existing executable
    python tests/run_swash_tests.py --only T0,T1,smoke  # quick build and Vulkan checks
    python tests/run_swash_tests.py --only T3,T9    # subset of test groups
    python tests/run_swash_tests.py --fast-timing   # 1 timing run instead of 3

PNG decoding uses Pillow if installed, otherwise a pure-stdlib zlib decoder.
numpy is used for spatial image statistics when available; basic channel statistics
(mean/std/max/nonzero fraction) work without numpy.
"""
import argparse
import hashlib
import json
import math
import os
import re
import statistics
import struct
import subprocess
import sys
import tempfile
import time
import zlib

try:
    import numpy as _np
except Exception:  # pragma: no cover
    _np = None

try:
    from PIL import Image as _PILImage
except Exception:  # pragma: no cover
    _PILImage = None

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXE = os.path.join(ROOT, "build", "tideline.exe" if os.name == "nt" else "tideline")
OUT = os.path.join(ROOT, "shots", "swash_verify")
LOGS = os.path.join(OUT, "logs")
BASELINE_FILE = os.path.join(ROOT, "tests", "baselines", "render_quality.json")
UPDATE_BASELINES = False
_BASELINE = None
BASELINE_METRICS = {}


def baseline_data():
    global _BASELINE
    if _BASELINE is None:
        try:
            _BASELINE = json.load(open(BASELINE_FILE, encoding="utf-8"))
        except Exception:
            _BASELINE = {}
    return _BASELINE


def baseline_record(key, val):
    BASELINE_METRICS[key] = float(val)
    if UPDATE_BASELINES:
        baseline_data()[key] = float(val)


def baseline_check(tid, label, key, val, abs_tol, rel_tol=0.0):
    baseline_record(key, val)
    if UPDATE_BASELINES:
        SUITE.info(tid, label + " (baseline updated)", "%.5f" % val)
        return
    b = baseline_data().get(key)
    if b is None:
        SUITE.warn(tid, label + " baseline missing", "value=%.5f (run --update-baselines)" % val)
        return
    tol = abs_tol + abs(float(b)) * rel_tol
    SUITE.check(tid, label, abs(val - float(b)) <= tol,
                "value=%.5f baseline=%.5f tol=%.5f" % (val, float(b), tol))
NX, NZ = 1024, 640
CELL = 0.25
X0, Z0 = -128.0, -72.0
NCELL = NX * NZ

REQUIRED_SWASH_PARAMS = [
    "swash.enabled", "swash.friction", "swash.infiltration", "swash.evaporation",
    "swash.drainage", "swash.foamGen", "swash.foamDecay", "swash.foamStrand",
    "swash.foamMinDepth", "swash.foamMax", "swash.inflow.mean", "swash.inflow.amp",
    "swash.inflow.period", "swash.inflow.amp2", "swash.inflow.period2",
    "swash.inflow.phase", "swash.inflow.angle", "swash.sediment.erode",
    "swash.sediment.deposit", "swash.minDepth", "swash.maxSpeed", "swash.substeps",
    "core.gravity", "debug.view",
]


# --------------------------------------------------------------------------- PNG
def _decode_png_stdlib(path):
    with open(path, "rb") as f:
        data = f.read()
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        raise ValueError("not a PNG: " + path)
    pos = 8
    idat = bytearray()
    w = h = bitdepth = ctype = interlace = None
    while pos < len(data):
        ln = struct.unpack(">I", data[pos:pos + 4])[0]
        typ = data[pos + 4:pos + 8]
        chunk = data[pos + 8:pos + 8 + ln]
        pos += 12 + ln
        if typ == b"IHDR":
            w, h, bitdepth, ctype, _comp, _filt, interlace = struct.unpack(">IIBBBBB", chunk)
        elif typ == b"IDAT":
            idat += chunk
        elif typ == b"IEND":
            break
    if bitdepth != 8 or interlace != 0 or ctype not in (0, 2, 4, 6):
        raise ValueError("unsupported PNG format %s: bd=%s interlace=%s" % (path, bitdepth, interlace))
    bpp = {0: 1, 2: 3, 4: 2, 6: 4}[ctype]
    raw = zlib.decompress(bytes(idat))
    stride = w * bpp
    out = bytearray(h * stride)
    prev = bytearray(stride)
    p = 0
    for y in range(h):
        ft = raw[p]
        p += 1
        row = bytearray(raw[p:p + stride])
        p += stride
        if ft == 1:
            for i in range(bpp, stride):
                row[i] = (row[i] + row[i - bpp]) & 255
        elif ft == 2:
            for i in range(stride):
                row[i] = (row[i] + prev[i]) & 255
        elif ft == 3:
            for i in range(stride):
                a = row[i - bpp] if i >= bpp else 0
                row[i] = (row[i] + ((a + prev[i]) >> 1)) & 255
        elif ft == 4:
            for i in range(stride):
                a = row[i - bpp] if i >= bpp else 0
                b = prev[i]
                c = prev[i - bpp] if i >= bpp else 0
                pp = a + b - c
                pa = abs(pp - a)
                pb = abs(pp - b)
                pc = abs(pp - c)
                pr = a if (pa <= pb and pa <= pc) else (b if pb <= pc else c)
                row[i] = (row[i] + pr) & 255
        elif ft != 0:
            raise ValueError("bad PNG filter %d in %s" % (ft, path))
        out[y * stride:(y + 1) * stride] = row
        prev = row
    return {"w": w, "h": h, "c": bpp, "data": bytes(out), "path": path}


def read_png(path):
    """Decode 8-bit PNG. Returns dict(w,h,c,data) with at least 3 channels (RGB order)."""
    if _PILImage is not None and not os.environ.get("SWASH_TESTS_NO_PIL"):
        im = _PILImage.open(path).convert("RGB")
        return {"w": im.width, "h": im.height, "c": 3, "data": im.tobytes(), "path": path}
    return _decode_png_stdlib(path)


def png_array(img):
    """Return float32 HxWx3 array in [0,1] (requires numpy), else None."""
    if _np is None:
        return None
    a = _np.frombuffer(img["data"], dtype=_np.uint8).reshape(img["h"], img["w"], img["c"])
    return a[..., :3].astype(_np.float32) / 255.0


def png_basic(img, step=2):
    """Per-channel (R,G,B) basic statistics, works with or without numpy."""
    a = png_array(img)
    if a is not None:
        res = []
        for k in range(3):
            ch = a[..., k]
            res.append({
                "mean": float(ch.mean()), "std": float(ch.std()), "max": float(ch.max()),
                "min": float(ch.min()), "nz": float((ch > 0).mean()),
            })
        return res
    w, h, c = img["w"], img["h"], img["c"]
    data = img["data"]
    n = 0
    sums = [0.0] * 3
    sums2 = [0.0] * 3
    mx = [0.0] * 3
    mn = [1.0] * 3
    nz = [0] * 3
    for y in range(0, h, step):
        base = y * w * c
        for x in range(0, w, step):
            o = base + x * c
            for k in range(3):
                v = data[o + k] / 255.0
                sums[k] += v
                sums2[k] += v * v
                if v > mx[k]:
                    mx[k] = v
                if v < mn[k]:
                    mn[k] = v
                if v > 0.0:
                    nz[k] += 1
            n += 1
    res = []
    for k in range(3):
        mean = sums[k] / max(n, 1)
        var = max(0.0, sums2[k] / max(n, 1) - mean * mean)
        res.append({"mean": mean, "std": math.sqrt(var), "max": mx[k], "min": mn[k], "nz": nz[k] / max(n, 1)})
    return res


def img_diff(img_a, img_b):
    """Mean/std/max abs RGB difference between two same-size images (requires numpy)."""
    a = png_array(img_a)
    b = png_array(img_b)
    if a is None or b is None:
        return None
    if a.shape != b.shape:
        return None
    d = _np.abs(a - b)
    dm = d.max(axis=2)
    return {
        "mean": float(d.mean()),
        "rowmean_mean": float(d.mean(axis=2).mean(axis=1).mean()),
        "frac_gt_0.02": float((dm > 0.02).mean()),
        "frac_gt_0.03": float((dm > 0.03).mean()),
        "max": float(dm.max()),
        "d": d.mean(axis=2),
    }


# --------------------------------------------------------------------------- runner
FATAL_RE = re.compile(r"(SHADER FAIL|COMPILE FAILED|LINK FAILED|VK_ERROR|device lost|\[vk\] FATAL|validation layer|validation error|\[sim\] dumpSim:)", re.I)
NAN_RE = re.compile(r"(?i)(?<![\w.])(nan|inf|infinity|non-finite)(?![\w])")


def run_exe(name, args, timeout=300):
    os.makedirs(LOGS, exist_ok=True)
    os.makedirs(OUT, exist_ok=True)
    cmd = [EXE] + args
    t0 = time.time()
    try:
        p = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, timeout=timeout)
        rc, out, err = p.returncode, p.stdout, p.stderr
    except subprocess.TimeoutExpired as e:
        # TimeoutExpired stores captured output as bytes even in text mode.
        rc, out = -9, (e.stdout or b"").decode(errors="replace")
        err = (e.stderr or b"").decode(errors="replace") + "\nTIMEOUT"
    wall = time.time() - t0
    log = out + ("\n" if out and not out.endswith("\n") else "") + err
    log_path = os.path.join(LOGS, name + ".log")
    with open(log_path, "w", encoding="utf-8", errors="replace") as f:
        f.write("$ %s\n" % " ".join(cmd))
        f.write(log)
    parsed = parse_log(log)
    parsed.update({"rc": rc, "wall": wall, "cmd": cmd, "name": name, "log_path": log_path, "args": args})
    return parsed


def parse_log(log):
    r = {"issues": [], "warnings": [], "benign": []}
    lines = log.splitlines()
    for ln in lines:
        if ln.strip() in ("[vk] validation layer VK_LAYER_KHRONOS_validation enabled",
                          "[vk] validation layer not installed; running without"):
            r["benign"].append(ln.strip())
            continue
        if FATAL_RE.search(ln):
            r["issues"].append(ln.strip())
        elif NAN_RE.search(ln):
            r["issues"].append("non-finite token: " + ln.strip())
        if re.search(r"\bwarning\b", ln, re.I):
            if "outside nominal range" in ln:
                r["benign"].append(ln.strip())
            else:
                r["warnings"].append(ln.strip())
    m = re.search(r"\[sim\] init mode=(\w+).*?volume_m3=([-+0-9.eE]+).*?min_bed=([-+0-9.eE]+).*?max_bed=([-+0-9.eE]+).*?max_depth=([-+0-9.eE]+).*?hBound=([-+0-9.eE]+).*?wet_cells=(\d+)", log)
    if m:
        r["init"] = {
            "mode": m.group(1), "volume_m3": float(m.group(2)), "min_bed": float(m.group(3)),
            "max_bed": float(m.group(4)), "max_depth": float(m.group(5)), "hBound": float(m.group(6)),
            "wet_cells": int(m.group(7)),
        }
    else:
        m = re.search(r"\[coast\] backend=(\w+).*?volume_m3=([-+0-9.eE]+).*?min_bed=([-+0-9.eE]+).*?max_bed=([-+0-9.eE]+).*?max_depth=([-+0-9.eE]+).*?wet_cells=(\d+)", log)
        if m:
            r["init"] = {"mode": m.group(1), "volume_m3": float(m.group(2)), "min_bed": float(m.group(3)),
                         "max_bed": float(m.group(4)), "max_depth": float(m.group(5)),
                         "hBound": 0.0, "wet_cells": int(m.group(6))}
        else:
            m = re.search(r"\[coast\] new physics engine:.*?vol=([-+0-9.eE]+).*?min_bed=([-+0-9.eE]+).*?max_bed=([-+0-9.eE]+).*?max_depth=([-+0-9.eE]+).*?wet=(\d+)", log)
            if m:
                r["init"] = {"mode": "CPU", "volume_m3": float(m.group(1)), "min_bed": float(m.group(2)),
                             "max_bed": float(m.group(3)), "max_depth": float(m.group(4)),
                             "hBound": 0.0, "wet_cells": int(m.group(5))}
            else:
                r["init"] = None
    r["sim"] = None
    m = re.search(r"\[sim\] volume_m3 init=([-+0-9.eE]+) drift_pct=([-+0-9.eE]+) foam=([-+0-9.eE]+) stranded=([-+0-9.eE]+) max_speed=([-+0-9.eE]+) wet_cells=(\d+) hash=([0-9a-fA-F]+) now=([-+0-9.eE]+) sediment=([-+0-9.eE]+)", log)
    if m:
        r["sim"] = {
            "init": float(m.group(1)), "drift_pct": float(m.group(2)), "foam": float(m.group(3)),
            "stranded": float(m.group(4)), "max_speed": float(m.group(5)), "wet_cells": int(m.group(6)),
            "hash": m.group(7).lower(), "now": float(m.group(8)), "sediment": float(m.group(9)),
        }
    r["shore"] = None
    m = re.search(r"\[sim\] shore wet=([-+0-9.eE]+) dz_mean=([-+0-9.eE]+) dz_min=([-+0-9.eE]+) dz_max=([-+0-9.eE]+) comp=([-+0-9.eE]+) armour=([-+0-9.eE]+) morph_budget_kg=([-+0-9.eE]+)", log)
    if m:
        r["shore"] = {
            "wet": float(m.group(1)), "dz_mean": float(m.group(2)), "dz_min": float(m.group(3)),
            "dz_max": float(m.group(4)), "comp": float(m.group(5)), "armour": float(m.group(6)),
            "morph_budget_kg": float(m.group(7)),
        }
    r["wrote"] = {}
    for m in re.finditer(r"\[sim\] wrote (.+?) \((\d+)x(\d+)\) ok=(\d+)", log):
        r["wrote"][os.path.basename(m.group(1))] = {
            "path": m.group(1), "w": int(m.group(2)), "h": int(m.group(3)), "ok": int(m.group(4)) == 1,
        }
    m = re.search(r"\[tideline\] frame time ([-+0-9.eE]+) ms", log)
    r["frame_ms"] = float(m.group(1)) if m else None
    m = re.search(r"\[bench\] (\d+)x(\d+) frames=(\d+) mean_ms=(\d+\.\d+) "
                  r"median_ms=(\d+\.\d+) p95_ms=(\d+\.\d+) fps=(\d+\.\d+)", log)
    r["bench"] = None
    if m:
        r["bench"] = dict(zip(("width", "height", "frames"), map(int, m.groups()[:3])))
        r["bench"].update(zip(("mean_ms", "median_ms", "p95_ms", "fps"), map(float, m.groups()[3:])))
    m = re.search(r"\[tideline\] GPU: (.*)", log)
    r["gpu"] = m.group(1).strip() if m else None
    m = re.search(r"\[tideline\] meshes: terrain (\d+) tris, ocean (\d+) tris, rocks (\d+) tris", log)
    r["mesh"] = {"terrain": int(m.group(1)), "ocean": int(m.group(2)), "rocks": int(m.group(3))} if m else None
    perf_lines = list(re.finditer(r"\[perf\] gpu_total=([-+0-9.eE]+) ms swash=([-+0-9.eE]+) sky=([-+0-9.eE]+) refl=([-+0-9.eE]+) main=([-+0-9.eE]+) bloom=([-+0-9.eE]+) post=([-+0-9.eE]+)(?: quality=(\d+))?", log))
    # Report the breakdown of one representative warm frame. The first GPU
    # sample includes pipeline and cache setup and is excluded by --bench.
    if r["bench"] and len(perf_lines) > 1:
        warm = sorted(perf_lines[1:], key=lambda sample: float(sample.group(1)))
        m = warm[len(warm) // 2]
    else:
        m = perf_lines[0] if perf_lines else None
    if m:
        r["perf"] = {"total": float(m.group(1)), "swash": float(m.group(2)), "sky": float(m.group(3)),
                     "refl": float(m.group(4)), "main": float(m.group(5)), "bloom": float(m.group(6)),
                     "post": float(m.group(7)), "quality": int(m.group(8)) if m.group(8) else None}
    else:
        r["perf"] = None
    return r


def finite_sim(sim):
    if not sim:
        return False
    for k in ("init", "drift_pct", "foam", "stranded", "max_speed", "now", "sediment"):
        if not math.isfinite(sim[k]):
            return False
    return True


# --------------------------------------------------------------------------- suite
class Suite:
    def __init__(self):
        self.rows = []
        self.tests = {}

    def add(self, tid, name, status, detail=""):
        row = {"test": tid, "name": name, "status": status, "detail": str(detail)}
        self.rows.append(row)
        self.tests.setdefault(tid, []).append(row)
        return row

    def check(self, tid, name, ok, detail=""):
        return self.add(tid, name, "PASS" if ok else "FAIL", detail)

    def info(self, tid, name, detail=""):
        return self.add(tid, name, "INFO", detail)

    def warn(self, tid, name, detail=""):
        return self.add(tid, name, "WARN", detail)

    def should_run(self, only, tid):
        if not only:
            return True
        keys = [k.strip().upper() for k in only.split(",") if k.strip()]
        t = tid.upper()
        for k in keys:
            if t == k:
                return True
            if t.startswith(k) and len(t) > len(k) and not t[len(k)].isalnum():
                return True
            if k.startswith(t) and len(k) > len(t) and not k[len(t)].isalnum():
                return True
        return False

    def summary(self):
        per = {}
        for tid, rows in self.tests.items():
            st = "PASS"
            if any(r["status"] == "FAIL" for r in rows):
                st = "FAIL"
            elif any(r["status"] == "WARN" for r in rows):
                st = "WARN"
            per[tid] = st
        return per

    def load(self, path):
        if not os.path.isfile(path):
            return False
        try:
            d = json.load(open(path, encoding="utf-8"))
        except Exception:
            return False
        self.rows = []
        self.tests = {}
        for tid, t in d.get("tests", {}).items():
            rows = t.get("checks", [])
            self.tests[tid] = rows
            self.rows.extend(rows)
        return len(self.rows) > 0


SUITE = Suite()


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def path(*parts):
    return os.path.join(OUT, *parts)


def common_run_checks(tid, run, expect_wrote=0, allow_warnings=False, require_sim=True):
    ok = run["rc"] == 0
    SUITE.check(tid, run["name"] + ": exit code 0", ok, "rc=%s wall=%.1fs" % (run["rc"], run["wall"]))
    SUITE.check(tid, run["name"] + ": no fatal/NaN log lines", len(run["issues"]) == 0,
                "; ".join(run["issues"][:3]) if run["issues"] else "clean")
    if not allow_warnings:
        SUITE.check(tid, run["name"] + ": no solver warnings", len(run["warnings"]) == 0,
                    "; ".join(run["warnings"][:3]) if run["warnings"] else "none")
    if expect_wrote:
        wrote = run["wrote"]
        all_ok = len(wrote) >= expect_wrote and all(w["ok"] for w in wrote.values())
        SUITE.check(tid, run["name"] + ": %d dump PNGs written ok" % expect_wrote, all_ok,
                    ", ".join(sorted(wrote.keys())) or "none")
    if require_sim:
        SUITE.check(tid, run["name"] + ": [sim] stats present and finite",
                    finite_sim(run["sim"]) and run["init"] is not None,
                    "hash=%s drift=%s%% now=%.2f" % (run["sim"]["hash"], run["sim"]["drift_pct"], run["sim"]["now"]) if run["sim"] else "missing")
    else:
        SUITE.check(tid, run["name"] + ": [sim] init/GPU frame rendered without fatal errors",
                    run["init"] is not None and all(w["ok"] for w in run["wrote"].values()),
                    "mode=%s" % (run["init"]["mode"] if run["init"] else "missing"))


def sim_hash(run):
    return run["sim"]["hash"] if run["sim"] else None


# --------------------------------------------------------------------------- T1 build
def test_build(do_build):
    tid = "T1-build"
    if not do_build:
        SUITE.info(tid, "build skipped (--skip-build)", "exe mtime=%s" % time.ctime(os.path.getmtime(EXE)) if os.path.isfile(EXE) else "missing")
        SUITE.check(tid, "existing executable present", os.path.isfile(EXE), EXE)
        return
    t0 = time.time()
    cmd = [sys.executable, "build.py", "--clean"]
    p = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    log = p.stdout + ("\n" if p.stdout and not p.stdout.endswith("\n") else "") + p.stderr
    # retry once if the link failed because another process held the exe
    if p.returncode != 0 and "Permission denied" in log and "LINK FAILED" in log:
        time.sleep(6)
        p = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
        log += "\n--- retry after link contention ---\n" + p.stdout + p.stderr
    with open(os.path.join(LOGS, "build.log"), "w", encoding="utf-8", errors="replace") as f:
        f.write("$ %s\n" % " ".join(cmd))
        f.write(log)
    wall = time.time() - t0
    SUITE.check(tid, "clean build (python build.py --clean) exit 0", p.returncode == 0, "rc=%d wall=%.1fs" % (p.returncode, wall))
    bad = [ln for ln in log.splitlines() if re.search(r"\b(error|warning|failed)\b", ln, re.I)]
    SUITE.check(tid, "no Slang compile errors/warnings in build log", len(bad) == 0,
                ("; ".join(bad[:4])) if bad else "clean")
    n_compiled = len(re.findall(r"^\s*compiled \w+ \(", log, re.M))
    build_src = open(os.path.join(ROOT, "build.py"), encoding="utf-8", errors="replace").read()
    bm = re.search(r"SHADER_ENTRIES\s*=\s*\[(.*?)\n\]", build_src, re.S)
    n_expected = len(re.findall(r'^\s*\("[a-z0-9_]+",', bm.group(1), re.M)) if bm else 20
    SUITE.check(tid, "all %d shader entries compiled" % n_expected, n_compiled == n_expected, "compiled=%d expected=%d" % (n_compiled, n_expected))
    SUITE.check(tid, "coast_gpu_sim shader entry compiled", "compiled coast_gpu_sim (swash_step_main/compute)" in log, "")
    SUITE.check(tid, "coast_gpu_shore shader entry compiled", "compiled coast_gpu_shore (shore_step_main/compute)" in log, "")
    spv = os.path.join(ROOT, "build", "spv", "coast_gpu_sim.spv")
    sz = os.path.getsize(spv) if os.path.isfile(spv) else 0
    SUITE.check(tid, "coast_gpu_sim.spv is the real kernel (not stub)", sz > 50000, "size=%d bytes" % sz)
    SUITE.check(tid, "engine executable produced", os.path.isfile(EXE) and os.path.getsize(EXE) > 500000,
                "size=%d bytes" % (os.path.getsize(EXE) if os.path.isfile(EXE) else 0))


# --------------------------------------------------------------------------- T0 static
def test_static():
    tid = "T0-static"
    shaders = os.path.join(ROOT, "shaders")
    src = os.path.join(ROOT, "src")
    hashes = {}
    for rel in ["src/main.cpp", "src/sim/coast_contract.h", "src/sim/coast_world.cpp",
                "src/physics/engine/coastal.cpp", "src/render/renderer.cpp",
                "shaders/coast_gpu_sim.slang", "shaders/coast_gpu_shore.slang",
                "shaders/common.slang", "shaders/terrain.slang",
                "shaders/water_packets.slangh", "shaders/caustic_math.slangh",
                "shaders/ocean.slang", "shaders/particles.slang", "shaders/particles_sim.slang", "build.py"]:
        fp = os.path.join(ROOT, rel)
        if os.path.isfile(fp):
            hashes[rel] = sha256_file(fp)[:16]
    SUITE.info(tid, "source hashes (sha256[:16])", json.dumps(hashes, sort_keys=True))
    # fake swash look-dev symbols must be gone
    fake = []
    for fn in sorted(os.listdir(shaders)):
        if fn.endswith((".slang", ".slang.h", ".slangh", ".hlsl")):
            txt = open(os.path.join(shaders, fn), encoding="utf-8", errors="replace").read()
            for sym in ["swashEdge", "swashEdgeLag", "swashFoam", "breakDepth", "filmShore", "edgeLens", "puddleMask", "maxRun"]:
                if re.search(r"\b" + sym + r"\b", txt):
                    fake.append("%s:%s" % (fn, sym))
    SUITE.check(tid, "fake swash/foam/break symbols removed from all shaders", len(fake) == 0, ", ".join(fake) or "none")
    kernel = open(os.path.join(shaders, "coast_gpu_sim.slang"), encoding="utf-8", errors="replace").read()
    SUITE.check(tid, "solver kernel has no shoreZ/biome references", not re.search(r"\bshoreZ\b|\bbeach\b|\bshoreline\b", kernel.split("// ---- ")[0] if False else re.sub(r"//.*", "", kernel)),
                "comments stripped; no shoreZ/beach identifiers in code")
    SUITE.check(tid, "kernel entry swash_step_main + numthreads(8,8,1)", "void swash_step_main" in kernel and re.search(r"\[numthreads\(8,\s*8,\s*1\)\]", kernel) is not None, "")
    binds = sorted(int(x) for x in re.findall(r"\[\[vk::binding\((\d+),\s*0\)\]\]", kernel))
    SUITE.check(tid, "kernel bindings include 0..6 and foam 11/12", all(b in binds for b in range(7)) and 11 in binds and 12 in binds, str(binds))
    swh = open(os.path.join(src, "sim", "coast_contract.h"), encoding="utf-8", errors="replace").read()
    consts = {}
    for name, want in [("SWASH_NX", 1024), ("SWASH_NZ", 640), ("SWASH_X0", -128.0), ("SWASH_Z0", -72.0), ("SWASH_CELL", 0.25)]:
        m = re.search(r"%s\s*=\s*([-+0-9.]+)" % name, swh)
        consts[name] = float(m.group(1)) if m else None
        SUITE.check(tid, "grid constant %s == %s" % (name, want), consts[name] == float(want), "got %s" % consts[name])
    sup = open(os.path.join(src, "sim", "coast_gpu_support.h"), encoding="utf-8", errors="replace").read()
    SUITE.check(tid, "SwashUB 192 bytes and sparse body impulse buffer",
                "static_assert(sizeof(SwashUB) == 192" in sup and "float4 u[12];" in kernel and
                16 in binds and "StructuredBuffer<float> bodyImpulses" in kernel, "")
    SUITE.check(tid, "CPU fallback grid contract 384x240 @ 0.6667", "COAST_CPU_NX   = 384" in swh and "COAST_CPU_NZ   = 240" in swh, "")
    common = open(os.path.join(shaders, "common.slang"), encoding="utf-8", errors="replace").read()
    for name, want in [("SWASH_X0", -128.0), ("SWASH_Z0", -72.0), ("SWASH_CELL", 0.25), ("SWASH_NX", 1024), ("SWASH_NZ", 640)]:
        m = re.search(r"%s\s*=\s*([-+0-9.]+)" % name, common)
        got = float(m.group(1)) if m else None
        SUITE.check(tid, "common.slang %s == %s" % (name, want), got == float(want), "got %s" % got)
    terrain = open(os.path.join(shaders, "terrain.slang"), encoding="utf-8", errors="replace").read()
    ocean = open(os.path.join(shaders, "ocean.slang"), encoding="utf-8", errors="replace").read()
    SUITE.check(tid, "terrain declares sampled bindings 8 (swashTex) and 9 (bedTex)",
                "[[vk::binding(8, 0)]] Texture2D<float4> swashTex" in terrain and "[[vk::binding(9, 0)]] Texture2D<float4> bedTex" in terrain, "")
    SUITE.check(tid, "ocean declares sampled bindings 8 (swashTex) and 9 (bedTex)",
                "[[vk::binding(8, 0)]] Texture2D<float4> swashTex" in ocean and "[[vk::binding(9, 0)]] Texture2D<float4> bedTex" in ocean, "")
    parts = open(os.path.join(shaders, "particles.slang"), encoding="utf-8", errors="replace").read()
    SUITE.check(tid, "particles moved to binding 10 (no collision with bedTex)", "vk::binding(10, 0)" in parts, "")
    main = open(os.path.join(src, "main.cpp"), encoding="utf-8", errors="replace").read()
    SUITE.check(tid, "debug.view registered with soft max 29", re.search(r'P\.define\("debug\.view",[^;]*?,\s*29\.0\);', main, re.S) is not None, "")
    SUITE.check(tid, "debug views 10-14 implemented in common swashDebugView", "swashDebugView" in common and "view < 13.5" in common, "")
    sim = open(os.path.join(shaders, "particles_sim.slang"), encoding="utf-8", errors="replace").read()
    SUITE.check(tid, "windblown sand samples material and shore state in the particle pass",
                "[[vk::binding(6, 0)]] Texture2D<float4> matTex" in sim and
                "[[vk::binding(7, 0)]] Texture2D<float4> shoreTex" in sim and "shoreZ(" not in sim, "")
    # ---- rendering world-quality contracts (w5): shared scene bindings 14/15, 3D cloud volume,
    # extended FrameUB (32 slots), shared haze/AA helpers
    sky = open(os.path.join(shaders, "sky.slang"), encoding="utf-8", errors="replace").read()
    SUITE.check(tid, "sky declares 3D cloud volume binding 17 + repeat 3D sampler binding 18",
                "[[vk::binding(17, 0)]] Texture3D<float4> cloudShapeTex" in sky and
                "[[vk::binding(18, 0)]] SamplerState sampNoise" in sky, "")
    rsrc = open(os.path.join(src, "render", "renderer.cpp"), encoding="utf-8", errors="replace").read()
    rh = open(os.path.join(src, "render", "renderer.h"), encoding="utf-8", errors="replace").read()
    SUITE.check(tid, "renderer creates/upload samples 3D cloudShapeTex and scene bindings 17/18",
                "createImage3D(64, 64, 64" in rsrc and ".add(17, VK_DESCRIPTOR_TYPE_SAMPLED_IMAGE" in rsrc and
                ".add(18, VK_DESCRIPTOR_TYPE_SAMPLER" in rsrc and "writeImg(g, ds, 17, cloudShapeTex.view" in rsrc,
                "")
    def vectors(structure, dtype):
        body = common.split("struct " + structure + " {", 1)[1].split("};", 1)[0]
        return sum(int(n or 1) for n in re.findall(r"^\s*" + dtype + r"\s+\w+(?:\[(\d+)\])?;", body, re.M))
    frame_size = vectors("FrameUB", "float4") + vectors("FrameUB", "WaveUB") * vectors("WaveUB", "float4")
    SUITE.check(tid, "C++ and shader frame sizes agree including wave, cloud and shadow fields",
                ("struct UboData { float f[%d][4]" % frame_size) in rh and
                "float4 shadowTile[3];" in common and "float4 weather;" in common and
                all(("float4 p%d;" % i) in common for i in range(13, 20)), "%d vectors" % frame_size)
    SUITE.check(tid, "common.slang has noiseAA + shared haze helpers",
                "float noiseAA(float pix, float freq)" in common and "float hazeFadeFactor(float dist)" in common and
                "float3 hazeColor(" in common, "")
    m = re.search(r'P\.define\("swash\.inflow\.amp",\s*([-+0-9.eE]+)', main)
    amp_default = float(m.group(1)) if m else None
    m2 = re.search(r'P\.define\("swash\.inflow\.amp2",\s*([-+0-9.eE]+)', main)
    amp2_default = float(m2.group(1)) if m2 else None
    SUITE.check(tid, "swash.inflow.amp/amp2 defaults match documented 0.235/0.12 contract",
                amp_default is not None and abs(amp_default - 0.235) < 1e-6 and amp2_default is not None and abs(amp2_default - 0.12) < 1e-6,
                "amp=%s amp2=%s" % (amp_default, amp2_default))
    SUITE.info(tid, "GPU detected", "see per-run logs; frame timing measured in T8")


# --------------------------------------------------------------------------- dump analysis
def analyze_dump(prefix):
    """Analyse state maps written with prefix (path prefix without suffix)."""
    res = {}
    for suf in ("depth", "speed", "foam", "wetness", "shore"):
        fp = prefix + "_" + suf + ".png"
        res[suf + "_path"] = fp
        res[suf + "_exists"] = os.path.isfile(fp)
        if os.path.isfile(fp):
            res[suf] = read_png(fp)
    return res


def deep_dump_checks(tid, label, dump, base_sim):
    """Spatial structure checks on the 1024x640 dump PNGs (numpy required)."""
    missing = [k for k in ("depth", "speed", "foam", "wetness") if k not in dump]
    SUITE.check(tid, label + ": 4 dump images decodable 1024x640", not missing and all(dump[k]["w"] == NX and dump[k]["h"] == NZ for k in ("depth", "speed", "foam", "wetness")),
                "missing/decoded ok" if not missing else "missing " + str(missing))
    if missing:
        return
    if _np is None:
        SUITE.warn(tid, label + ": spatial dump checks need numpy", "basic channel stats only")
        return
    d = png_array(dump["depth"])
    sp = png_array(dump["speed"])
    f = png_array(dump["foam"])
    w = png_array(dump["wetness"])
    h = d[..., 0] * 2.0          # depth PNG encodes h/2 [m]
    spd = sp[..., 0] * 5.0       # speed PNG encodes |u|/5 [m/s]
    F = f[..., 0]                # foam concentration F [0..foamMax]
    strb = f[..., 1]             # stranded foam
    sed = f[..., 2] * 5.0        # suspended sediment B = sed*5 kg/m^2
    wet = w[..., 0]
    wetmask = h > 1e-3
    wet_frac = float(wetmask.mean())
    SUITE.check(tid, label + ": depth map has wet ocean region and dry land", 0.30 <= wet_frac <= 0.70, "wet_frac(h>1mm)=%.3f" % wet_frac)
    # waterline: last wet row per column
    rows_any = _np.where(wetmask.any(axis=1))[0]
    row_max = int(rows_any.max()) if len(rows_any) else -1
    thresh = 0.5 / 255.0
    wl = []
    for i in range(NX):
        col = _np.where(h[:, i] / 2.0 > thresh)[0]
        wl.append(int(col.max()) if len(col) else -1)
    wl = _np.array(wl)
    SUITE.check(tid, label + ": wet/dry waterline lies inside the domain", 150 <= row_max <= 520 and (wl >= 0).all(),
                "max wet row j=%d (z=%.2f m), waterline j range [%d,%d]" % (row_max, Z0 + row_max * CELL, wl.min(), wl.max()))
    SUITE.check(tid, label + ": waterline has non-trivial alongshore structure (not a painted straight line)",
                float(wl.std()) > 1.5, "waterline j std=%.2f cells (%.2f m)" % (wl.std(), wl.std() * CELL))
    SUITE.check(tid, label + ": depth field is spatially non-trivial", float(h[wetmask].std()) > 0.10 and len(_np.unique((d[..., 0] * 255).astype(_np.uint8))) > 32,
                "std_wet=%.3f m, distinct_8bit=%d" % (h[wetmask].std(), len(_np.unique((d[..., 0] * 255).astype(_np.uint8)))))
    # speed
    SUITE.check(tid, label + ": flow speed present and bounded", float(spd.max()) > 0.1 and float(spd.max()) <= 20.5 and float((spd > 0.01).mean()) > 0.05,
                "max=%.3f m/s, nonzero_frac=%.3f" % (spd.max(), (spd > 0.01).mean()))
    # foam
    fpos = F > 0.005
    ffrac = float(fpos.mean())
    in_wet = float((fpos & wetmask).sum() / max(int(fpos.sum()), 1))
    frows = _np.where(fpos.any(axis=1))[0]
    SUITE.check(tid, label + ": simulated foam F present in the surf zone (sparse whitecaps)", ffrac > 0.0002 and float(F.max()) > 0.15,
                "F>0.005 frac=%.4f, Fmax=%.3f" % (ffrac, float(F.max())))
    SUITE.check(tid, label + ": foam sits on simulated water (advected with sheet)", in_wet > 0.95,
                "fraction of F>0.005 cells that are wet=%.3f" % in_wet)
    SUITE.check(tid, label + ": foam is spatially localized near the wavefront/bore zone", len(frows) > 0 and int(frows.max()) <= row_max + 5,
                "foam rows [%d..%d], waterline row %d" % (int(frows.min()) if len(frows) else -1, int(frows.max()) if len(frows) else -1, row_max))
    # wetness / run-up
    wet_any = wet > 0.05
    wrows = _np.where(wet_any.any(axis=1))[0]
    wrow_max = int(wrows.max()) if len(wrows) else -1
    mixed = float(((wet > 0.05) & (wet < 0.95)).mean())
    SUITE.check(tid, label + ": bed wetness present and extends landward of waterline", float(wet.mean()) > 0.2 and wrow_max >= row_max + 1 and mixed > 0.003,
                "wet_mean=%.3f, wet rows max j=%d (z=%.2f m) vs waterline j=%d; mixed(0.05..0.95)=%.4f" % (wet.mean(), wrow_max, Z0 + wrow_max * CELL, row_max, mixed))
    # sediment
    SUITE.check(tid, label + ": suspended sediment field present (bed.g)", float(sed.max()) > 0.01 and float((sed > 0.005).mean()) > 0.02,
                "sed max=%.3f kg/m^2, frac>0.005=%.3f" % (float(sed.max()), float((sed > 0.005).mean())))
    # stranded foam channel: report separately (may be sub-8bit at short warmup)
    g_nz = int((strb > 0).sum())
    SUITE.info(tid, label + ": stranded foam channel in dump PNG", "G max=%.4f, cells>0=%d, stats stranded=%.4f m^2" % (float(strb.max()), g_nz, base_sim["stranded"] if base_sim else float("nan")))


def rel_out(name):
    p = os.path.join(OUT, name)
    return os.path.relpath(p, ROOT).replace("\\", "/")


def check_shot(tid, label, shot_path):
    if not os.path.isfile(shot_path):
        SUITE.check(tid, label + ": shot file exists", False, shot_path)
        return None
    img = read_png(shot_path)
    SUITE.check(tid, label + ": shot dimensions 1280x720", img["w"] == 1280 and img["h"] == 720, "%dx%d" % (img["w"], img["h"]))
    st = png_basic(img)
    mean_l = sum(x["mean"] for x in st) / 3.0
    std_l = sum(x["std"] for x in st) / 3.0
    ok = 0.05 < mean_l < 0.95 and std_l > 0.04
    uniq = None
    if _np is not None:
        a = png_array(img)
        uniq = int(len(_np.unique((a * 255).astype(_np.uint8).reshape(-1, 3), axis=0)))
        # horizontal seam scan: max row-mean luminance jump
        lum = a.mean(axis=2)
        rm = lum.mean(axis=1)
        maxjump = float(_np.abs(_np.diff(rm)).max())
        ok = ok and uniq > 2000 and maxjump < 0.12
        SUITE.check(tid, label + ": final frame non-degenerate, no horizontal seam", ok,
                    "mean_lum=%.3f std=%.3f unique_rgb=%d max_row_jump=%.4f" % (mean_l, std_l, uniq, maxjump))
    else:
        SUITE.check(tid, label + ": final frame non-degenerate", ok, "mean_lum=%.3f std=%.3f" % (mean_l, std_l))
    return img


def check_benchmark(tid, run, width, height, frames):
    b = run["bench"]
    ok = (b is not None and (b["width"], b["height"], b["frames"]) == (width, height, frames)
          and all(math.isfinite(b[k]) and b[k] > 0 for k in ("mean_ms", "median_ms", "p95_ms", "fps"))
          and b["median_ms"] <= b["p95_ms"]
          and math.isclose(b["fps"], 1000 / b["mean_ms"], rel_tol=0.005, abs_tol=0.01))
    if ok and frames == 2:
        # For two samples the median equals the mean and p95 is the maximum.
        ok = b["median_ms"] == b["mean_ms"] and b["p95_ms"] <= 2 * b["mean_ms"]
    SUITE.check(tid, run["name"] + ": warm benchmark dimensions, count, timings and FPS", ok, b)
    return b["median_ms"] if ok else None


def test_smoke():
    """One short render, including every readback path, suitable for software Vulkan."""
    tid = "smoke"
    with tempfile.TemporaryDirectory(dir=OUT) as tmp:
        shot = os.path.join(tmp, "frame.png")
        refl = os.path.join(tmp, "reflection.png")
        prefix = os.path.join(tmp, "sim")
        run = run_exe("smoke", ["--shot", shot, "--width", "320", "--height", "180",
                                "--warmup", "1", "--bench", "2", "--validate", "--dump-refl", refl,
                                "--dump-sim", prefix])
        common_run_checks(tid, run, expect_wrote=5)
        check_benchmark(tid, run, 320, 180, 2)
        for opt, bad in (("--resolution", "800p"), ("--seed", "-1"), ("--seed", "4294967296")):
            invalid = run_exe("smoke_bad_" + bad, [opt, bad], timeout=10)
            SUITE.check(tid, f"{opt} rejects {bad} before GPU setup", invalid["rc"] == 1 and invalid["gpu"] is None)
        invalid = run_exe("smoke_bad_bench", ["--bench", "0"], timeout=10)
        SUITE.check(tid, "zero benchmark frame count rejected before GPU setup",
                    invalid["rc"] == 1 and invalid["gpu"] is None and invalid["bench"] is None)
        if run["rc"] != 0:
            return
        SUITE.check(tid, "water is present and moving", finite_sim(run["sim"])
                    and run["sim"]["wet_cells"] > 0 and run["sim"]["max_speed"] > 0)
        for file, size in [(shot, (320, 180)), (refl, (160, 90))]:
            if not os.path.isfile(file):
                SUITE.check(tid, os.path.basename(file) + " written", False)
                continue
            img = read_png(file)
            SUITE.check(tid, os.path.basename(file) + " has expected dimensions and contrast",
                        (img["w"], img["h"]) == size and max(ch["std"] for ch in png_basic(img)) > 0.01)
        dumps = analyze_dump(prefix)
        SUITE.check(tid, "all five simulation maps decode at grid resolution",
                    all(key in dumps and (dumps[key]["w"], dumps[key]["h"]) == (NX, NZ)
                        for key in ("depth", "speed", "foam", "wetness", "shore")))

        # A failed device filter must never fall back to the default GPU.
        missing = run_exe("smoke_no_gpu", ["--shot", shot, "--gpu", "tideline-no-such-device"])
        SUITE.check(tid, "unmatched GPU selection fails", missing["rc"] == 2)
        # An existing directory is never a writable PNG file.
        failed = run_exe("smoke_bad_path", ["--shot", tmp, "--width", "64", "--height", "64",
                                            "--warmup", "0"])
        SUITE.check(tid, "failed screenshot returns an error", failed["rc"] == 4)
        if sys.platform.startswith("linux") and os.path.exists("/dev/full"):
            full = run_exe("smoke_full_disk", ["--shot", shot, "--dump-refl", "/dev/full",
                                              "--width", "64", "--height", "64", "--warmup", "0"])
            SUITE.check(tid, "full disk during reflection write returns an error", full["rc"] == 4)


def test_presets():
    tid = "T2-presets"
    runs = []
    shots = {}
    dumps = {}
    for p in range(1, 5):
        name = "preset%d_w300" % p
        shot = rel_out(name + ".png")
        pref = rel_out(name + "_sim")
        r = run_exe(name, ["--shot", shot, "--preset", str(p), "--width", "1280", "--height", "720",
                           "--warmup", "300", "--dump-sim", pref])
        runs.append(r)
        common_run_checks(tid, r, expect_wrote=4)
        if r["sim"]:
            s = r["sim"]
            init = s["init"]
            calc_drift = 100.0 * (s["now"] - init) / init if init > 0 else 0.0
            SUITE.check(tid, name + ": drift_pct matches now/init", abs(calc_drift - s["drift_pct"]) < 0.01,
                        "reported=%.5f%% computed=%.5f%%" % (s["drift_pct"], calc_drift))
            SUITE.check(tid, name + ": open-boundary volume exchange bounded (swell inflow/outflow)", abs(s["drift_pct"]) < 10.0,
                        "drift=%.3f%% (physical boundary flux; sign depends on swell phase at preset time of day)" % s["drift_pct"])
            SUITE.check(tid, name + ": foam generated", s["foam"] > 5.0, "foam=%.3f m^2" % s["foam"])
            SUITE.check(tid, name + ": sediment suspended", s["sediment"] > 1.0, "sediment=%.3f kg" % s["sediment"])
            SUITE.check(tid, name + ": max_speed bounded by maxSpeed", 0.05 < s["max_speed"] <= 20.0, "max_speed=%.3f m/s" % s["max_speed"])
            SUITE.check(tid, name + ": wet_cells fraction plausible", 0.30 * NCELL < s["wet_cells"] < 0.70 * NCELL,
                        "wet_cells=%d (%.1f%%)" % (s["wet_cells"], 100.0 * s["wet_cells"] / NCELL))
        shots[p] = os.path.join(ROOT, shot)
        img = check_shot(tid, name, shots[p])
        dumps[name] = analyze_dump(os.path.join(OUT, name + "_sim"))
        deep_dump_checks(tid, name, dumps[name], r["sim"])
        # preset 1 full dump checks; also make sure all 4 presets have same sim state
    hashes = [sim_hash(r) for r in runs]
    SUITE.check(tid, "every preset produces a valid 16-hex simulation state hash", all(h is not None and len(h) == 16 for h in hashes), str(hashes))
    # Note: presets have different `pre.time` (time of day); the swell boundary forcing is a
    # function of absolute time so the phase (and sign of net boundary exchange) differs per preset.
    SUITE.info(tid, "preset states differ because presets render at different times of day (swell phase)",
               "hashes=%s; per-preset determinism is verified in T7" % str(hashes))
    # preset shots must differ (different cameras)
    if _np is not None and all(os.path.isfile(shots[p]) for p in range(1, 5)):
        a = png_array(read_png(shots[1]))
        b = png_array(read_png(shots[2]))
        diff = float(_np.abs(a - b).mean())
        SUITE.check(tid, "preset camera renders differ (preset 1 vs 2)", diff > 0.01, "mean|diff|=%.4f" % diff)
    return runs, dumps


def test_stranding():
    tid = "T2b-stranding"
    # stronger stranding conditions so bed.b becomes visible above the 8-bit dump threshold
    base_exec = "set ocean.swell 1.6; set swash.foamMinDepth 0.08"
    name = "strand_on_w600"
    r_on = run_exe(name, ["--shot", rel_out(name + ".png"), "--preset", "1", "--width", "640", "--height", "360",
                          "--warmup", "600", "--exec", base_exec + "; set swash.foamStrand 5",
                          "--dump-sim", rel_out(name + "_sim")])
    common_run_checks(tid, r_on, expect_wrote=4)
    name0 = "strand_off_w600"
    r_off = run_exe(name0, ["--shot", rel_out(name0 + ".png"), "--preset", "1", "--width", "640", "--height", "360",
                            "--warmup", "600", "--exec", base_exec + "; set swash.foamStrand 0",
                            "--dump-sim", rel_out(name0 + "_sim")])
    common_run_checks(tid, r_off, expect_wrote=4)
    if r_on["sim"] and r_off["sim"]:
        s_on, s_off = r_on["sim"], r_off["sim"]
        SUITE.check(tid, "foam strands onto substrate (stranded > 0)", s_on["stranded"] > 0.01,
                    "foamStrand=5: stranded=%.4f m^2, foam=%.1f" % (s_on["stranded"], s_on["foam"]))
        SUITE.check(tid, "no stranding without foamStrand (causal control)", s_off["stranded"] <= 0.001,
                    "foamStrand=0: stranded=%.4f m^2, foam=%.1f" % (s_off["stranded"], s_off["foam"]))
        SUITE.check(tid, "stranding does not change bulk water volume (foam is passive tracer)", abs(s_on["now"] - s_off["now"]) < 1.0 and abs(s_on["drift_pct"] - s_off["drift_pct"]) < 0.01,
                    "now_on=%.3f now_off=%.3f drift_on=%.4f%% drift_off=%.4f%%" % (s_on["now"], s_off["now"], s_on["drift_pct"], s_off["drift_pct"]))
        d_on = analyze_dump(os.path.join(OUT, name + "_sim"))
        if "foam" in d_on:
            f = png_array(d_on["foam"])
            g = f[..., 1]
            SUITE.check(tid, "stranded foam visible in dump foam.png G channel", float(g.max()) > 0 and int((g > 0).sum()) >= 10,
                        "G max=%.4f, cells>0=%d" % (float(g.max()), int((g > 0).sum())))
        d_off = analyze_dump(os.path.join(OUT, name0 + "_sim"))
        if "foam" in d_off:
            f0 = png_array(d_off["foam"])
            g0 = f0[..., 1]
            SUITE.check(tid, "control dump G channel has no stranded foam", float(g0.max()) == 0.0, "G max=%.4f" % float(g0.max()))


# The spectral ocean and the open boundary share wind waves and swell.
# The legacy swash.inflow.amp controls no longer disable either source.
CALM_SEA = "set wind.speed 0; set ocean.swell 0"
CLOSED_BASIN = CALM_SEA + "; set swash.infiltration 0; set swash.evaporation 0; set swash.drainage 0"
CHANNEL_FLOW = CALM_SEA + "; set swash.inflow.mean 0.55"


def channel_speed_p999(dump):
    """Nearest-rank wet-cell speed in m/s. The speed dump encodes 0..5 m/s."""
    if "depth" not in dump or "speed" not in dump:
        return 0.0
    depth, speed = dump["depth"], dump["speed"]
    depths = depth["data"][::depth["c"]]
    speeds = speed["data"][::speed["c"]]
    wet = sorted(v for h, v in zip(depths, speeds) if h)
    return wet[math.ceil(len(wet) * 0.999) - 1] * (5.0 / 255.0) if wet else 0.0


def test_conservation(preset_runs):
    tid = "T3-conservation"
    # --- T3a open beach: drift formula + physical boundary inflow
    p1 = next((r for r in preset_runs if r["name"] == "preset1_w300"), None)
    if p1 is None:
        p1 = get_base_p1()
    if p1 and p1["sim"]:
        s = p1["sim"]
        calc = 100.0 * (s["now"] - s["init"]) / s["init"]
        SUITE.check(tid, "open beach: reported drift matches volume accounting", abs(calc - s["drift_pct"]) < 0.01,
                    "init=%.3f now=%.3f drift=%.5f%%" % (s["init"], s["now"], s["drift_pct"]))
        SUITE.check(tid, "open beach: net boundary exchange remains bounded", 0.0 < abs(s["drift_pct"]) < 10.0,
                    "drift=%.3f%% over 300 steps (boundary flux; closed cases below isolate solver)" % s["drift_pct"])
    # --- T3b lake-at-rest on real terrain: zero forcing, no sinks, no wind
    no_wave_exec = CLOSED_BASIN + "; set swash.wind.drag 0; set swash.foamGen 0"
    name = "lake_rest_w600"
    r_lake = run_exe(name, ["--shot", rel_out(name + ".png"), "--preset", "1", "--width", "640", "--height", "360",
                            "--warmup", "600", "--sim-init", "beach", "--exec", no_wave_exec,
                            "--dump-sim", rel_out(name + "_sim")])
    common_run_checks(tid, r_lake, expect_wrote=4)
    if r_lake["sim"]:
        s = r_lake["sim"]
        SUITE.check(tid, "lake-at-rest (real terrain): volume conserved to <0.005%", abs(s["drift_pct"]) < 0.005,
                    "drift=%.6f%% (init=%.3f now=%.3f)" % (s["drift_pct"], s["init"], s["now"]))
        SUITE.check(tid, "lake-at-rest: well-balanced, no spurious velocity", s["max_speed"] < 0.01,
                    "max_speed=%.4f m/s" % s["max_speed"])
        SUITE.check(tid, "lake-at-rest: no spurious foam", s["foam"] == 0.0, "foam=%.4f" % s["foam"])
    d_lake = analyze_dump(os.path.join(OUT, name + "_sim"))
    if "wetness" in d_lake and _np is not None:
        w = png_array(d_lake["wetness"])[..., 0]
        d = png_array(d_lake["depth"])[..., 0] * 2.0
        SUITE.check(tid, "lake-at-rest: rest water surface flat (wet region depth>1mm, speed image zero)", float(d.max()) > 0 and float((png_array(d_lake["speed"])[..., 0] * 5.0).max()) < 0.01,
                    "depth_max=%.2f m, speed_max=%.4f m/s, wet_frac=%.3f" % (float(d.max()), float((png_array(d_lake["speed"])[..., 0] * 5.0).max()), float((d > 1e-3).mean())))
    # --- T3c closed basin (bowl): standing water conserves volume, no blow-up
    name = "bowl_closed_w600"
    r_bowl = run_exe(name, ["--shot", rel_out(name + ".png"), "--preset", "1", "--width", "640", "--height", "360",
                            "--warmup", "600", "--sim-init", "bowl", "--exec", CLOSED_BASIN,
                            "--dump-sim", rel_out(name + "_sim")])
    common_run_checks(tid, r_bowl, expect_wrote=4)
    if r_bowl["sim"]:
        s = r_bowl["sim"]
        SUITE.check(tid, "closed basin (bowl): standing water volume conserved", abs(s["drift_pct"]) < 0.05,
                    "drift=%.5f%% over 600 steps (init=%.3f now=%.3f)" % (s["drift_pct"], s["init"], s["now"]))
        SUITE.check(tid, "closed basin: stable, no blow-up", s["max_speed"] < 0.1 and s["foam"] < 0.01,
                    "max_speed=%.4f m/s (round-off seiche), foam=%.4f" % (s["max_speed"], s["foam"]))
    d_bowl = analyze_dump(os.path.join(OUT, name + "_sim"))
    if "depth" in d_bowl and _np is not None:
        h = png_array(d_bowl["depth"])[..., 0] * 2.0
        spd = png_array(d_bowl["speed"])[..., 0] * 5.0
        SUITE.check(tid, "closed basin: depth map is standing pooled water", 0.42 < float((h > 1e-3).mean()) < 0.56 and float(spd.max()) < 0.06,
                    "wet_frac=%.3f, speed_map_max=%.4f m/s" % (float((h > 1e-3).mean()), float(spd.max())))
    # --- T3d infiltration accounting: h -> wetness (compare infiltration on vs off with drying that opens capacity)
    dry_exec = "set swash.drainage 0.05; set swash.evaporation 0.05"
    n_inf, n_no = "infil_on_w300", "infil_off_w300"
    r_inf = run_exe(n_inf, ["--shot", rel_out(n_inf + ".png"), "--preset", "1", "--width", "640", "--height", "360",
                            "--warmup", "300", "--exec", dry_exec + "; set swash.infiltration 0.01",
                            "--dump-sim", rel_out(n_inf + "_sim")])
    r_no = run_exe(n_no, ["--shot", rel_out(n_no + ".png"), "--preset", "1", "--width", "640", "--height", "360",
                          "--warmup", "300", "--exec", dry_exec + "; set swash.infiltration 0",
                          "--dump-sim", rel_out(n_no + "_sim")])
    common_run_checks(tid, r_inf, expect_wrote=4)
    common_run_checks(tid, r_no, expect_wrote=4)
    if r_inf["sim"] and r_no["sim"]:
        a, b = r_inf["sim"], r_no["sim"]
        dv = b["now"] - a["now"]
        SUITE.check(tid, "infiltration moves water h -> bed.wetness (volume loss vs infiltration=0)", dv > 20.0,
                    "infil=0.01: now=%.2f; infil=0: now=%.2f; delta=%.2f m^3 (h drained into wetness)" % (a["now"], b["now"], dv))
        SUITE.check(tid, "infiltration reduces wet water coverage (mass leaves sheet, not deleted)", a["wet_cells"] < b["wet_cells"],
                    "wet_cells infil_on=%d infil_off=%d" % (a["wet_cells"], b["wet_cells"]))
        d_on = analyze_dump(os.path.join(OUT, n_inf + "_sim"))
        d_off = analyze_dump(os.path.join(OUT, n_no + "_sim"))
        if "wetness" in d_on and "wetness" in d_off and _np is not None:
            w_on = png_array(d_on["wetness"])[..., 0]
            w_off = png_array(d_off["wetness"])[..., 0]
            SUITE.check(tid, "bed wetness higher with infiltration (added to substrate)", float(w_on.mean()) > float(w_off.mean()),
                        "wet_mean infil_on=%.4f infil_off=%.4f" % (float(w_on.mean()), float(w_off.mean())))
        SUITE.check(tid, "infiltration changes state hash", a["hash"] != b["hash"], "%s vs %s" % (a["hash"], b["hash"]))
    # T3e holds both step counts above the adaptive CFL estimate so
    # doubling the substeps actually halves dt throughout the channel run.
    n_c1, n_c2 = "channel_dt_w300", "channel_dt_half_w300"
    r_c1 = run_exe(n_c1, ["--shot", rel_out(n_c1 + ".png"), "--preset", "1", "--width", "640", "--height", "360",
                          "--warmup", "300", "--sim-init", "channel", "--exec", CHANNEL_FLOW + "; set swash.substeps 9",
                          "--dump-sim", rel_out(n_c1 + "_sim")])
    r_c2 = run_exe(n_c2, ["--shot", rel_out(n_c2 + ".png"), "--preset", "1", "--width", "640", "--height", "360",
                          "--warmup", "300", "--sim-init", "channel", "--exec", CHANNEL_FLOW + "; set swash.substeps 18",
                          "--dump-sim", rel_out(n_c2 + "_sim")])
    common_run_checks(tid, r_c1, expect_wrote=4)
    common_run_checks(tid, r_c2, expect_wrote=4)
    if r_c1["sim"] and r_c2["sim"]:
        a, b = r_c1["sim"], r_c2["sim"]
        rel_drift = abs(a["drift_pct"] - b["drift_pct"]) / max(abs(a["drift_pct"]), 1e-9)
        speed1 = channel_speed_p999(analyze_dump(os.path.join(OUT, n_c1 + "_sim")))
        speed2 = channel_speed_p999(analyze_dump(os.path.join(OUT, n_c2 + "_sim")))
        rel_speed = abs(speed1 - speed2) / max(speed1, 1e-9)
        SUITE.check(tid, "channel dt convergence: volume drift stable under dt/2", rel_drift < 0.005,
                    "drift nsub=9: %.4f%%, nsub=18: %.4f%% (rel diff %.4f%%)" % (a["drift_pct"], b["drift_pct"], 100 * rel_drift))
        SUITE.check(tid, "channel dt convergence: wet p99.9 stable under dt/2",
                    speed1 > 0.0 and rel_speed < 0.02,
                    "p99.9 nsub=9: %.3f, nsub=18: %.3f (rel diff %.3f%%)" % (speed1, speed2, 100 * rel_speed))
        SUITE.check(tid, "channel dt convergence: both raw peaks below 5 m/s",
                    max(a["max_speed"], b["max_speed"]) < 5.0,
                    "max_speed nsub=9: %.3f, nsub=18: %.3f" % (a["max_speed"], b["max_speed"]))
        SUITE.info(tid, "dt convergence: foam/sediment sensitivity", "foam %.2f vs %.2f, sediment %.2f vs %.2f" % (a["foam"], b["foam"], a["sediment"], b["sediment"]))
    return r_bowl, r_lake, r_c1


def test_dry():
    tid = "T4-dry"
    name = "dry_w300"
    # Boundary elevation must be below the bed for a truly dry open boundary (orchestrator note).
    ex = "set swash.inflow.mean -20; set swash.inflow.amp 0; set swash.inflow.amp2 0; set swash.infiltration 0"
    r = run_exe(name, ["--shot", rel_out(name + ".png"), "--preset", "1", "--width", "640", "--height", "360",
                       "--warmup", "300", "--sim-init", "dry", "--exec", ex,
                       "--dump-sim", rel_out(name + "_sim")])
    common_run_checks(tid, r, expect_wrote=4)
    if r["sim"]:
        s = r["sim"]
        SUITE.check(tid, "dry bed stays quiescent: volume 0", s["init"] == 0.0 and s["now"] == 0.0 and s["drift_pct"] == 0.0,
                    "init=%.5f now=%.5f drift=%.5f%%" % (s["init"], s["now"], s["drift_pct"]))
        SUITE.check(tid, "dry bed: max_speed ~0, wet_cells 0, no foam/sediment", s["max_speed"] < 1e-4 and s["wet_cells"] == 0 and s["foam"] == 0 and s["sediment"] == 0,
                    "max_speed=%.6f wet_cells=%d foam=%.4f sediment=%.4f" % (s["max_speed"], s["wet_cells"], s["foam"], s["sediment"]))
    d = analyze_dump(os.path.join(OUT, name + "_sim"))
    for suf in ("depth", "speed", "foam", "wetness"):
        if suf in d and _np is not None:
            a = png_array(d[suf])
            SUITE.check(tid, "dry bed: %s dump all zero" % suf, float(a.max()) == 0.0, "max=%.4f" % float(a.max()))
    SUITE.info(tid, "dry exec param-range notice", "; ".join(r["benign"]) or "none")
    return r


def test_dry_debug():
    tid = "T4b-drydebug"
    # State-driven debug views: dry init vs beach init must differ dramatically in views 10 (depth) and 13 (wetness)
    for dv in (10, 13):
        name = "dbg%d_dry_w300" % dv
        ex = "set debug.view %d; set swash.inflow.mean -20; set swash.inflow.amp 0; set swash.inflow.amp2 0; set swash.infiltration 0" % dv
        r = run_exe(name, ["--shot", rel_out(name + ".png"), "--preset", "1", "--width", "1280", "--height", "720",
                           "--warmup", "300", "--sim-init", "dry", "--exec", ex])
        common_run_checks(tid, r, expect_wrote=0, allow_warnings=True, require_sim=False)
        SUITE.check(tid, "dry debug.view %d renders" % dv, os.path.isfile(os.path.join(OUT, name + ".png")), "")
    for dv in (10, 13):
        name = "dbg%d_beach_w300" % dv
        r = run_exe(name, ["--shot", rel_out(name + ".png"), "--preset", "1", "--width", "1280", "--height", "720",
                           "--warmup", "300", "--exec", "set debug.view %d" % dv])
        common_run_checks(tid, r, expect_wrote=0, require_sim=False)
    if _np is None:
        SUITE.warn(tid, "dry vs beach debug comparison needs numpy", "")
        return
    for dv in (10, 13):
        fp_dry = os.path.join(OUT, "dbg%d_dry_w300.png" % dv)
        fp_beach = os.path.join(OUT, "dbg%d_beach_w300.png" % dv)
        if not (os.path.isfile(fp_dry) and os.path.isfile(fp_beach)):
            SUITE.check(tid, "dry/beach debug %d images available" % dv, False, "missing")
            continue
        a = png_array(read_png(fp_beach))
        b = png_array(read_png(fp_dry))
        diff = _np.abs(a - b).mean(axis=2)
        frac = float((diff > 0.03).mean())
        if dv == 10:
            rowmax = float(diff.mean(axis=1).max())
            SUITE.check(tid, "debug 10 (depth) is state-driven: beach vs dry differ strongly", frac > 0.10 and rowmax > 0.2,
                        "pixels changed>0.03=%.1f%%, max row-mean diff=%.3f" % (100 * frac, rowmax))
        else:
            bottom = float(diff[int(diff.shape[0] * 0.6):].mean())
            SUITE.check(tid, "debug 13 (wetness) is state-driven: beach vs dry differ strongly", frac > 0.15 and bottom > 0.05,
                        "pixels changed>0.03=%.1f%%, foreground mean diff=%.3f" % (100 * frac, bottom))


def test_bowl_visual(r_bowl):
    tid = "T5-bowl"
    if r_bowl is None:
        name = "bowl_closed_w600"
        r_bowl = run_exe(name, ["--shot", rel_out(name + ".png"), "--preset", "1", "--width", "640", "--height", "360",
                                "--warmup", "600", "--sim-init", "bowl", "--exec", CLOSED_BASIN,
                                "--dump-sim", rel_out(name + "_sim")])
    common_run_checks(tid, r_bowl, expect_wrote=4)
    if r_bowl["sim"]:
        s = r_bowl["sim"]
        SUITE.check(tid, "bowl: standing water conserved (<0.05% drift over 600 steps)", abs(s["drift_pct"]) < 0.05,
                    "drift=%.5f%% max_speed=%.4f" % (s["drift_pct"], s["max_speed"]))
        SUITE.check(tid, "bowl: init volume matches submerged terrain", s["init"] > 60000.0 and s["now"] > 60000.0,
                    "init=%.2f now=%.2f m^3" % (s["init"], s["now"]))
    d = analyze_dump(os.path.join(OUT, "bowl_closed_w600_sim"))
    if "depth" in d and _np is not None:
        h = png_array(d["depth"])[..., 0] * 2.0
        SUITE.check(tid, "bowl: flat standing basin (no wave field), quiescent", float((h > 1e-3).mean()) > 0.40,
                    "wet_frac=%.3f" % float((h > 1e-3).mean()))


def test_channel():
    tid = "T6-channel"
    name = "channel_w300"
    r = run_exe(name, ["--shot", rel_out(name + ".png"), "--preset", "1", "--width", "1280", "--height", "720",
                       "--warmup", "300", "--sim-init", "channel", "--exec", CHANNEL_FLOW,
                       "--dump-sim", rel_out(name + "_sim")])
    common_run_checks(tid, r, expect_wrote=4)
    if r["sim"]:
        s = r["sim"]
        SUITE.check(tid, "channel: raw peak below 5 m/s, including thin films", 0.3 <= s["max_speed"] < 5.0,
                    "max_speed=%.3f m/s, drift=%.3f%%, wet_cells=%d" % (s["max_speed"], s["drift_pct"], s["wet_cells"]))
        SUITE.check(tid, "channel: flow is generic (volume grows as far end fills; no ocean/beach branch)",
                    0.0 < s["drift_pct"] < 25.0 and s["wet_cells"] > 350000,
                    "drift=%.3f%%, wet_cells=%d (vs beach 317k)" % (s["drift_pct"], s["wet_cells"]))
        SUITE.check(tid, "channel: foam + sediment + stranding active in river flow", s["foam"] > 10.0 and s["sediment"] > 50.0 and s["stranded"] > 0.001,
                    "foam=%.2f, sediment=%.2f, stranded=%.4f m^2" % (s["foam"], s["sediment"], s["stranded"]))
    d = analyze_dump(os.path.join(OUT, name + "_sim"))
    p999 = channel_speed_p999(d)
    SUITE.check(tid, "channel: sustained river-like flow with zero wave forcing",
                0.3 <= p999 <= 3.0, "wet p99.9=%.3f m/s" % p999)
    if "depth" in d and _np is not None:
        h = png_array(d["depth"])[..., 0] * 2.0
        spd = png_array(d["speed"])[..., 0] * 5.0
        wetmask = h > 1e-3
        rows = _np.where(wetmask.any(axis=1))[0]
        rmax = int(rows.max()) if len(rows) else -1
        SUITE.check(tid, "channel: water extends far inland (river fill, beyond beach waterline)", rmax > 360,
                    "max wet row j=%d (z=%.1f m) vs beach ~320 (z~8 m)" % (rmax, Z0 + rmax * CELL))
        SUITE.check(tid, "channel: nonzero flow speed field over the channel", float((spd > 0.05).mean()) > 0.15 and float(spd.max()) > 0.3,
                    "speed>0.05 frac=%.3f, max=%.3f m/s" % (float((spd > 0.05).mean()), float(spd.max())))
    # friction runtime edit on channel: higher Manning n slows the flow
    namef = "channel_friction_w300"
    rf = run_exe(namef, ["--shot", rel_out(namef + ".png"), "--preset", "1", "--width", "640", "--height", "360",
                         "--warmup", "300", "--sim-init", "channel", "--exec", CHANNEL_FLOW + "; set swash.friction 0.2",
                         "--dump-sim", rel_out(namef + "_sim")])
    common_run_checks(tid, rf, expect_wrote=4)
    if r["sim"] and rf["sim"]:
        a, b = r["sim"], rf["sim"]
        slower = channel_speed_p999(analyze_dump(os.path.join(OUT, namef + "_sim")))
        SUITE.check(tid, "higher Manning friction slows the wet p99.9",
                    0.0 < slower < 0.75 * p999, "%.3f -> %.3f m/s" % (p999, slower))
        SUITE.check(tid, "runtime friction edit (0.025 -> 0.2) slows channel flow", b["max_speed"] < 0.75 * a["max_speed"] and b["drift_pct"] < a["drift_pct"],
                    "max_speed %.3f -> %.3f m/s, drift %.3f%% -> %.3f%%" % (a["max_speed"], b["max_speed"], a["drift_pct"], b["drift_pct"]))
    return r


_BASE_P1 = None


def get_base_p1():
    global _BASE_P1
    if _BASE_P1 is not None:
        return _BASE_P1
    name = "base_p1_w300"
    r = run_exe(name, ["--shot", rel_out(name + ".png"), "--preset", "1", "--width", "640", "--height", "360",
                       "--warmup", "300", "--dump-sim", rel_out(name + "_sim")])
    _BASE_P1 = r
    return r


def test_determinism():
    tid = "T7-determinism"
    runs = []
    for k in (1, 2):
        name = "det_w150_run%d" % k
        r = run_exe(name, ["--shot", rel_out(name + ".png"), "--preset", "1", "--width", "1280", "--height", "720",
                           "--warmup", "150", "--dump-sim", rel_out(name + "_sim")])
        common_run_checks(tid, r, expect_wrote=4)
        runs.append(r)
    a, b = runs
    if a["sim"] and b["sim"]:
        keys = ["init", "drift_pct", "foam", "stranded", "max_speed", "wet_cells", "now", "sediment"]
        same = all(a["sim"][k] == b["sim"][k] for k in keys)
        SUITE.check(tid, "identical runs: identical [sim] statistics", same,
                    "hash %s vs %s, drift %.5f vs %.5f, foam %.4f vs %.4f" % (a["sim"]["hash"], b["sim"]["hash"], a["sim"]["drift_pct"], b["sim"]["drift_pct"], a["sim"]["foam"], b["sim"]["foam"]))
        SUITE.check(tid, "identical runs: identical state hash", a["sim"]["hash"] == b["sim"]["hash"] and len(a["sim"]["hash"]) == 16,
                    "hash=%s" % a["sim"]["hash"])
    same_dump = True
    bad = []
    for suf in ("depth", "speed", "foam", "wetness"):
        fa = os.path.join(OUT, "det_w150_run1_sim_%s.png" % suf)
        fb = os.path.join(OUT, "det_w150_run2_sim_%s.png" % suf)
        if not (os.path.isfile(fa) and os.path.isfile(fb)):
            same_dump = False
            bad.append(suf + ":missing")
            continue
        ha = hashlib.sha256(open(fa, "rb").read()).hexdigest()
        hb = hashlib.sha256(open(fb, "rb").read()).hexdigest()
        if ha != hb:
            same_dump = False
            bad.append(suf)
    SUITE.check(tid, "identical runs: byte-identical dump PNGs (depth/speed/foam/wetness)", same_dump, ", ".join(bad) or "4/4 identical")
    sa = os.path.join(OUT, "det_w150_run1.png")
    sb = os.path.join(OUT, "det_w150_run2.png")
    shot_same = os.path.isfile(sa) and os.path.isfile(sb) and open(sa, "rb").read() == open(sb, "rb").read()
    SUITE.check(tid, "identical runs: byte-identical rendered shot PNG", shot_same, "")


def test_timing_and_regressions(preset_runs, fast_timing):
    tid = "T8-timing-regress"
    # ---- frame time measurement (1280x720, preset 1, warmup 5)
    nrep = 1 if fast_timing else 3
    frames = 20
    pairs = []
    for i in range(nrep):
        pair = []
        for tag in ("on", "off"):
            args = ["--bench", str(frames), "--preset", "1", "--width", "1280",
                    "--height", "720", "--warmup", "5"]
            if tag == "off":
                args += ["--exec", "set swash.enabled 0"]
            run = run_exe("timing_%s_%d" % (tag, i), args)
            common_run_checks(tid, run, require_sim=False)
            if tag == "on" and run["perf"]:
                bp = run["perf"]
                SUITE.check(tid, "per-pass GPU timestamp diagnostics present and finite",
                            all(math.isfinite(bp[k]) and bp[k] >= 0.0 for k in
                                ("total", "swash", "sky", "refl", "main", "bloom", "post"))
                            and bp["total"] > 0.0, bp)
            pair.append(check_benchmark(tid, run, 1280, 720, frames))
        if None not in pair:
            pairs.append(pair)
    if len(pairs) == nrep:
        on = statistics.median(a for a, _ in pairs)
        off = statistics.median(b for _, b in pairs)
        delta = statistics.median(a - b for a, b in pairs)
        detail = "on=%.2f ms, off=%.2f ms, paired delta=%.2f ms (%.1f%%)" % (
            on, off, delta, 100 * delta / on)
        if on <= 20.0:
            SUITE.check(tid, "warm median within 20 ms target", True, detail)
        else:
            SUITE.warn(tid, "warm median exceeds 20 ms target", detail)
        SUITE.check(tid, "simulation cost below 12 ms on target or 35% of frame time",
                    (on <= 20.0 and delta < 12.0) or delta < 0.35 * on, detail)
    # ---- regressions: swash on/off at 1280x720 warmup 300 (reuse preset1_w300 shot)
    p1_shot = os.path.join(OUT, "preset1_w300.png")
    have_p1 = any(r["name"] == "preset1_w300" for r in preset_runs) and os.path.isfile(p1_shot)
    if not have_p1:
        run_exe("reg_on_w300", ["--shot", rel_out("reg_on_w300.png"), "--preset", "1", "--width", "1280", "--height", "720", "--warmup", "300"])
        p1_shot = os.path.join(OUT, "reg_on_w300.png")
        check_shot(tid, "reg_on_w300", p1_shot)
    r_off = run_exe("reg_off_w300", ["--shot", rel_out("reg_off_w300.png"), "--preset", "1", "--width", "1280", "--height", "720", "--warmup", "300", "--exec", "set swash.enabled 0"])
    common_run_checks(tid, r_off, expect_wrote=0, require_sim=False)
    if os.path.isfile(p1_shot) and os.path.isfile(os.path.join(OUT, "reg_off_w300.png")) and _np is not None:
        a = png_array(read_png(p1_shot))
        b = png_array(read_png(os.path.join(OUT, "reg_off_w300.png")))
        d = _np.abs(a - b).mean(axis=2)
        h = d.shape[0]
        top = float(d[:h // 4].mean())
        overall = float(d.mean())
        frac = float((d > 0.02).mean())
        maxj = float(_np.abs(_np.diff(a.mean(axis=(1, 2)))).max())
        SUITE.check(tid, "simulation drives rendered look (swash on vs off differs)", overall > 0.0005 and 0.005 < frac < 0.6,
                    "mean|diff|=%.5f, pixels changed>0.02=%.2f%%" % (overall, 100 * frac))
        SUITE.check(tid, "sky/top quarter unchanged by swash simulation (no global exposure regression)", top < 0.002,
                    "top-25%% rows mean|diff|=%.5f (sky identical within tolerance)" % top)
        SUITE.check(tid, "no horizontal seam/step in final frame (row-mean luminance)", maxj < 0.10, "max row jump=%.4f" % maxj)
    # ---- legacy debug views 1-5 (+7) still render and are distinct
    imgs = {}
    for dv in (1, 2, 3, 4, 5, 7):
        name = "dbg%d_legacy" % dv
        r = run_exe(name, ["--shot", rel_out(name + ".png"), "--preset", "1", "--width", "640", "--height", "360",
                           "--warmup", "10", "--exec", "set debug.view %d" % dv])
        common_run_checks(tid, r, expect_wrote=0, require_sim=False)
        fp = os.path.join(OUT, name + ".png")
        if os.path.isfile(fp):
            img = read_png(fp)
            imgs[dv] = img
            st = png_basic(img)
            std_l = sum(x["std"] for x in st) / 3.0
            SUITE.check(tid, "legacy debug.view %d renders non-degenerate" % dv, std_l > 0.02 and img["w"] == 640 and img["h"] == 360, "std=%.3f" % std_l)
    if _np is not None and len(imgs) >= 5:
        arr = {k: png_array(v) for k, v in imgs.items()}
        keys = sorted(arr)
        mind = 1e9
        pair = None
        for ii in range(len(keys)):
            for jj in range(ii + 1, len(keys)):
                dd = float(_np.abs(arr[keys[ii]] - arr[keys[jj]]).mean())
                if dd < mind:
                    mind, pair = dd, (keys[ii], keys[jj])
        SUITE.check(tid, "legacy debug views 1-5,7 are distinct channels", mind > 0.01, "min pairwise mean|diff|=%.4f (%s vs %s)" % (mind, pair[0], pair[1]))
    # ---- new debug views 10-14 (1280x720 warmup 300 preset 1)
    new_imgs = {}
    for dv in (10, 11, 12, 13, 14):
        name = "dbg%d_p1_w300" % dv
        r = run_exe(name, ["--shot", rel_out(name + ".png"), "--preset", "1", "--width", "1280", "--height", "720",
                           "--warmup", "300", "--exec", "set debug.view %d" % dv])
        common_run_checks(tid, r, expect_wrote=0, require_sim=False)
        fp = os.path.join(OUT, name + ".png")
        if os.path.isfile(fp):
            img = read_png(fp)
            new_imgs[dv] = img
            st = png_basic(img)
            std_l = sum(x["std"] for x in st) / 3.0
            SUITE.check(tid, "debug.view %d renders non-degenerate 1280x720 frame" % dv,
                        std_l > 0.02 and img["w"] == 1280 and img["h"] == 720,
                        "std=%.3f mean_rgb=(%.2f,%.2f,%.2f)" % (std_l, st[0]["mean"], st[1]["mean"], st[2]["mean"]))
    if _np is not None and len(new_imgs) >= 5:
        arr = {k: png_array(v) for k, v in new_imgs.items()}
        keys = sorted(arr)
        mind, pair = 1e9, None
        for ii in range(len(keys)):
            for jj in range(ii + 1, len(keys)):
                dd = float(_np.abs(arr[keys[ii]] - arr[keys[jj]]).mean())
                if dd < mind:
                    mind, pair = dd, (keys[ii], keys[jj])
        SUITE.check(tid, "debug views 10-14 are distinct state channels", mind > 0.01,
                    "min pairwise mean|diff|=%.4f (%s vs %s)" % (mind, pair[0], pair[1]))
        if os.path.isfile(p1_shot):
            base = png_array(read_png(p1_shot))
            md = min(float(_np.abs(v - base).mean()) for v in arr.values())
            SUITE.check(tid, "debug views 10-14 differ from final beauty frame", md > 0.003, "min mean|diff| vs final=%.4f" % md)


def test_runtime_edits():
    tid = "T9-runtime-edit"
    # ---- parameter registry
    p = subprocess.run([EXE, "--list-params"], cwd=ROOT, capture_output=True, text=True)
    txt = p.stdout
    with open(os.path.join(LOGS, "list_params.log"), "w", encoding="utf-8", errors="replace") as f:
        f.write(txt)
    missing = [k for k in REQUIRED_SWASH_PARAMS if not re.search(r"^" + re.escape(k) + r"\s*=", txt, re.M)]
    SUITE.check(tid, "all required swash.* / core.gravity / debug.view params registered", len(missing) == 0,
                "missing " + str(missing) if missing else "%d params found" % len(REQUIRED_SWASH_PARAMS))
    reg = {}
    for ln in txt.splitlines():
        m = re.match(r"^(\S+)\s*=\s*(\S+)\s*(.*)$", ln)
        if m and (m.group(1).startswith("swash.") or m.group(1) in ("core.gravity", "debug.view", "wind.speed", "wind.angle")):
            reg[m.group(1)] = (m.group(2), m.group(3))
    SUITE.info(tid, "parameter defaults", json.dumps({k: v[0] for k, v in sorted(reg.items())}))
    base_run = get_base_p1()
    base = base_run["sim"]
    if base is None:
        SUITE.check(tid, "base preset1 run available", False, "no stats")
        return
    def edit_run(name, ex, w=300, init=None):
        args = ["--shot", rel_out(name + ".png"), "--preset", "1", "--width", "640", "--height", "360",
                "--warmup", str(w), "--exec", ex, "--dump-sim", rel_out(name + "_sim")]
        if init:
            args += ["--sim-init", init]
        r = run_exe(name, args)
        common_run_checks(tid, r, expect_wrote=4)
        return r
    # 1) swash.enabled 0: state never steps
    r = edit_run("edit_disabled_w60", "set swash.enabled 0", w=60)
    if r["sim"]:
        s = r["sim"]
        SUITE.check(tid, "edit swash.enabled 0: state frozen at init (no step)", s["now"] == s["init"] and s["drift_pct"] == 0.0 and s["max_speed"] == 0.0 and s["foam"] == 0.0,
                    "now=init=%.3f drift=%.5f%% max_speed=%.4f foam=%.4f" % (s["now"], s["drift_pct"], s["max_speed"], s["foam"]))
    # The layered optical foam saturates with bubble volume. Check the active
    # model's response, then test linear scaling in the scalar model explicitly.
    r = edit_run("edit_no_air", "set swash.foamGen 0")
    if r["sim"]:
        s = r["sim"]
        SUITE.check(tid, "disabling bubble production lowers population foam", 0 <= s["foam"] < base["foam"],
                    "foam %.4f -> %.4f" % (base["foam"], s["foam"]))
        SUITE.check(tid, "foamGen leaves water volume unchanged", abs(s["now"] - base["now"]) < 1e-3,
                    "volume %.5f -> %.5f" % (base["now"], s["now"]))
    scalar = "set swash.foam.population 0; set swash.foamGen 0.05"
    ref = edit_run("edit_scalar", scalar)["sim"]
    gen = edit_run("edit_scalar_gen", scalar + "; set swash.foamGen 0.2")["sim"]
    decay = edit_run("edit_scalar_decay", scalar + "; set swash.foamDecay 8")["sim"]
    if ref and gen and decay:
        ratio = gen["foam"] / max(ref["foam"], 1e-9)
        SUITE.check(tid, "4x scalar foamGen produces 4x foam", 3.7 <= ratio <= 4.3,
                    "foam %.4f -> %.4f (ratio %.3f)" % (ref["foam"], gen["foam"], ratio))
        SUITE.check(tid, "scalar foam decay reduces suspended foam", 0.0 < decay["foam"] < 0.5 * ref["foam"],
                    "foam %.4f -> %.4f" % (ref["foam"], decay["foam"]))
    # 4) waves off: drift collapses to near zero, residual currents small
    r = edit_run("edit_nowaves_w300", "set wind.speed 0; set ocean.swell 0; set swash.infiltration 0; set swash.drainage 0; set swash.evaporation 0", w=300)
    if r["sim"]:
        s = r["sim"]
        SUITE.check(tid, "edit wind/swell/sinks disabled: volume drift ~0 (no swell forcing)", abs(s["drift_pct"]) < 0.05 and s["max_speed"] < 0.05,
                    "drift=%.5f%% (base %.3f%%), max_speed=%.4f m/s, foam=%.2f" % (s["drift_pct"], base["drift_pct"], s["max_speed"], s["foam"]))
    # Exner limits erosion to remaining mobile material and sediment capacity.
    # Compare in the low-flux regime, below the inventory cap.
    r = edit_run("edit_exner_low_w300", "set shore.exner.erode 0.000006", w=300)
    if r["sim"]:
        s = r["sim"]
        ratio = base["sediment"] / max(s["sediment"], 1e-9)
        SUITE.check(tid, "10x Exner erodibility raises suspended sediment roughly tenfold", 5.0 <= ratio <= 15.0,
                    "sediment %.2f -> %.2f (ratio %.1f)" % (s["sediment"], base["sediment"], ratio))
    # 6) wind.angle 1.2: oblique swell changes run-up/foam and state hash
    r = edit_run("edit_angle12_w300", "set wind.angle 1.2", w=300)
    if r["sim"]:
        s = r["sim"]
        changed = s["hash"] != base["hash"] and (abs(s["drift_pct"] - base["drift_pct"]) > 0.1 or abs(s["foam"] - base["foam"]) > 0.2 * base["foam"])
        SUITE.check(tid, "edit wind.angle 1.2: oblique swell changes wave-driven state", changed,
                    "drift %.3f%% -> %.3f%%, foam %.2f -> %.2f, hash %s -> %s" % (base["drift_pct"], s["drift_pct"], base["foam"], s["foam"], base["hash"], s["hash"]))
        # lateral structure: depth rows/wet pattern must change vs base
        d_ang = analyze_dump(os.path.join(OUT, "edit_angle12_w300_sim"))
        d_base = analyze_dump(os.path.join(OUT, base_run["name"] + "_sim"))
        if "depth" in d_ang and "depth" in d_base and _np is not None:
            da = png_array(d_ang["depth"])[..., 0]
            db = png_array(d_base["depth"])[..., 0]
            SUITE.check(tid, "edit wind.angle changes spatial depth field (oblique wave forcing)", float(_np.abs(da - db).mean()) > 0.0005,
                        "mean|depth diff|=%.5f" % float(_np.abs(da - db).mean()))


def image_metrics(img):
    """Luminance/spatial regression metrics for rendered frames (requires numpy)."""
    a = png_array(img)
    if a is None:
        return None
    lum = a.mean(axis=2)
    nb = (lum[:-2, 1:-1] + lum[2:, 1:-1] + lum[1:-1, :-2] + lum[1:-1, 2:]) * 0.25
    iso = float((_np.abs(lum[1:-1, 1:-1] - nb) > 0.18).mean())
    return {
        "mean": float(a.mean()), "std": float(a.std()),
        "rowmax": float(_np.abs(_np.diff(lum.mean(axis=1))).max()),
        "colmax": float(_np.abs(_np.diff(lum.mean(axis=0))).max()),
        "iso": iso, "blown": float((a.min(axis=2) > 0.97).mean()),
    }


def test_world_quality():
    tid = "T10-world"
    shaders = os.path.join(ROOT, "shaders")
    src = os.path.join(ROOT, "src")
    rsrc = open(os.path.join(src, "render", "renderer.cpp"), encoding="utf-8", errors="replace").read()
    terr = open(os.path.join(shaders, "terrain.slang"), encoding="utf-8", errors="replace").read()
    ocean = open(os.path.join(shaders, "ocean.slang"), encoding="utf-8", errors="replace").read()
    common = open(os.path.join(shaders, "common.slang"), encoding="utf-8", errors="replace").read()
    world = open(os.path.join(src, "world", "world.cpp"), encoding="utf-8", errors="replace").read()
    SUITE.check(tid, "terrain mesh non-uniform refined to <=0.6 m across the shore/swash band",
                "buildAxis(-300.0f, 300.0f, -136.0f, 136.0f, 0.50f" in rsrc and
                "buildAxis(-140.0f, 300.0f, -28.0f, 48.0f, 0.55f" in rsrc, "")
    SUITE.check(tid, "ocean fine band (x +-140, z -72..20) covers the shore with 300 m inland flood coverage",
                "buildAxis(-20000.0f, 20000.0f, -140.0f, 140.0f, 1.00f" in rsrc and
                "buildAxis(-20000.0f, 300.0f, -72.0f, 20.0f, 0.70f" in rsrc, "")
    SUITE.check(tid, "ocean vertex drape uses continuous bilinear swash bed (no nearest Load)",
                "swashBedAt" in ocean and "g.x < -0.5" in ocean and
                "lerp(lerp(v00, v10, t.x), lerp(v01, v11, t.x), t.y)" in ocean, "")
    SUITE.check(tid, "ocean VS displacement soft-limits per wave by mesh cell, pixel footprint and distance",
                "oceanVertexHeight" in ocean and "attMesh" in ocean and "attPix" in ocean and "attDist" in ocean and
                "float oceanWaveHeight(" in common, "")
    SUITE.check(tid, "terrain micro normals/sand/grass noise band-limited via noiseAA",
                all(s in terr for s in ["noiseAA(pix, 3.9)", "noiseAA(pix, 17.0)", "noiseAA(pix, 64.0)",
                                        "noiseAA(pix, 13.0)", "noiseAA(pix, 34.0)", "noiseAA(pixFoot, 3.1)",
                                        "aaBlade", "aaBlade2", "shellLag"]), "")
    SUITE.check(tid, "terrain/ocean share haze curve + horizon color (seam continuity)",
                "hazeFadeFactor(dist)" in terr and "hazeColor(skyTex, sampSky, vdir)" in terr and
                "hazeFadeFactor(dist)" in ocean and "hazeColor(skyTex, sampSky, vdir)" in ocean and
                "smoothstep(0.02, 0.34, depthEff)" in ocean and "canonicalCapillaryWetness(wp.y, sea, capLen)" in terr, "")
    SUITE.check(tid, "world.cpp adds meso relief, berm/runnel, drainage gullies and headland terraces",
                all(s in world for s in ["berm", "meso", "gully", "wp_terrace"]), "")
    with open(os.path.join(shaders, "water_packets.slangh"), encoding="utf-8") as source:
        packets = source.read()
    with open(os.path.join(shaders, "rock.slang"), encoding="utf-8") as source:
        rock = source.read()
    SUITE.check(tid, "surface normals and filtered seabed irradiance use the same wave packets",
                all('#include "water_packets.slangh"' in shader for shader in (ocean, terr, rock)) and
                all("focusedSunlight(" in shader for shader in (ocean, terr)) and "causticGain(" in rock and
                "surfaceBand(" in ocean and "bedRayLength(" in ocean and
                all(x in packets for x in ("surfaceBand(", "rayBand(", "beamVariance(", "focusedFlux(",
                                             "footprint*footprint", "unresolvedPower(")), "")

    name = "world_aerial"
    shot = rel_out(name + ".png")
    r = run_exe(name, ["--shot", shot, "--camera", "-4.67", "27.38", "17.32", "37.9", "-60.8",
                       "--width", "1280", "--height", "720", "--warmup", "30"])
    common_run_checks(tid, r, expect_wrote=0, require_sim=False)
    img = check_shot(tid, name, os.path.join(ROOT, shot))
    if r["mesh"]:
        m = r["mesh"]
        SUITE.check(tid, "mesh budget: terrain/ocean refined but total triangles <= 700k",
                    150000 <= m["terrain"] <= 320000 and 120000 <= m["ocean"] <= 320000 and
                    (m["terrain"] + m["ocean"] + m["rocks"]) <= 700000,
                    "terrain=%d ocean=%d rocks=%d total=%d" % (m["terrain"], m["ocean"], m["rocks"], m["terrain"] + m["ocean"] + m["rocks"]))
    else:
        SUITE.check(tid, "mesh line parsed from log", False, "missing [tideline] meshes line")
    if r["perf"]:
        p = r["perf"]
        ok = all(math.isfinite(p[k]) and p[k] >= 0.0 for k in ("total", "swash", "sky", "refl", "main", "bloom", "post")) and p["total"] > 0.0
        SUITE.check(tid, "GPU per-pass timestamp diagnostics emitted", ok,
                    "gpu_total=%.2f ms (swash %.2f sky %.2f refl %.2f main %.2f bloom %.2f post %.2f)" %
                    (p["total"], p["swash"], p["sky"], p["refl"], p["main"], p["bloom"], p["post"]))
    else:
        SUITE.check(tid, "GPU per-pass timestamp diagnostics emitted", False, "missing [perf] line")
    if img is not None:
        met = image_metrics(img)
        if met:
            baseline_check(tid, "aerial frame mean luminance stable", "aerial_mean", met["mean"], 0.06)
            baseline_check(tid, "aerial frame contrast stable", "aerial_std", met["std"], 0.04)
            SUITE.check(tid, "aerial frame has no isolated speckle pixels", met["iso"] < 0.001,
                        "isolated high-contrast fraction=%.5f" % met["iso"])


def test_clouds_sun():
    tid = "T11-clouds-sun"
    shaders = os.path.join(ROOT, "shaders")
    src = os.path.join(ROOT, "src")
    sky = open(os.path.join(shaders, "sky.slang"), encoding="utf-8", errors="replace").read()
    skygen = open(os.path.join(shaders, "sky_gen.slang"), encoding="utf-8").read()
    bloom = open(os.path.join(shaders, "bloom.slang"), encoding="utf-8", errors="replace").read()
    post = open(os.path.join(shaders, "post.slang"), encoding="utf-8", errors="replace").read()
    rsrc = open(os.path.join(src, "render", "renderer.cpp"), encoding="utf-8", errors="replace").read()
    main = open(os.path.join(src, "main.cpp"), encoding="utf-8", errors="replace").read()
    transport = open(os.path.join(shaders, "cloud_transport.slang"), encoding="utf-8").read()
    field = open(os.path.join(shaders, "cloud_field.slang"), encoding="utf-8").read()
    SUITE.check(tid, "sky volumetric cloud raymarch with Beer-Powder, self-shadow march, height profile, erosion, horizon fade",
                '#include "cloud_transport.slang"' in sky and '#include "cloud_transport.slang"' in post and
                '#include "cloud_field.slang"' in transport and "cloudShapeTex" in sky and
                "float cloudCore(" in field and "float cloudProfile(" in field and
                all(s in transport for s in ["marchVolumetricClouds", "cloudDensity", "shadowSteps",
                                             "Beer-Powder", "horizonFade", "phaseHG"]), "")
    SUITE.check(tid, "volumetric clouds run in mirror reflection pass; direct sun disc excluded there",
                "if (u.camFwd.w > 0.5) dir.y = -dir.y;" in sky and "if (u.camFwd.w < 0.5) {\n        col += sunRad * (disc" in sky, "")
    SUITE.check(tid, "3D cloud volume precomputed once at init + atmosphere LUT cached (clouds excluded from LUT)",
                "cloudShapeTex 64^3" in rsrc and "if(skyDirty)" in rsrc and "u.p3.w" not in skygen and "void Renderer::uploadCloudVolumes" in rsrc, "")
    SUITE.check(tid, "physical sun disc + bounded aureole (old pow(cosA,4200) sheet glare removed)",
                "disc * 7.0" in sky and "exp(-ang * ang" in sky and "pow(saturate(cosA), 4200.0)" not in sky, "")
    SUITE.check(tid, "energy-aware bloom prefilter threshold/roll-off + bounded ACES saturation",
                "u.p14.z" in bloom and "u.p14.w" in bloom and "9.0 / max(maxC" in bloom and
                "u.p16.z" in post and "1.20" not in post, "")
    SUITE.check(tid, "subtle lens flare + screen-space god rays gated by HDR sun visibility",
                "lensGhost" in post and "nTaps" in post and "u.p14.x" in post and "u.p14.y" in post and
                "sunLightRadiance" in post, "")
    SUITE.check(tid, "quality tiers + cloud/post parameters registered",
                all(k in main for k in ['P.define("render.quality"', 'P.define("sky.cloud.steps"',
                                        'P.define("post.flare"', 'P.define("post.godrays"',
                                        'P.define("post.bloomThreshold"', 'P.define("perf.log"']), "")

    # ---- visual: volumetric sky-up clouds on vs off
    r_on = run_exe("clouds_up_on", ["--shot", rel_out("clouds_up_on.png"), "--camera", "0", "12", "0", "0", "70",
                                     "--width", "1280", "--height", "720", "--warmup", "20",
                                     "--exec", "set sky.clouds 0.45"])
    common_run_checks(tid, r_on, expect_wrote=0, require_sim=False)
    img_on = check_shot(tid, "clouds_up_on", os.path.join(OUT, "clouds_up_on.png"))
    r_off = run_exe("clouds_up_off", ["--shot", rel_out("clouds_up_off.png"), "--camera", "0", "12", "0", "0", "70",
                                      "--width", "1280", "--height", "720", "--warmup", "20",
                                      "--exec", "set sky.clouds 0"])
    common_run_checks(tid, r_off, expect_wrote=0, require_sim=False)
    if img_on is not None and _np is not None and os.path.isfile(os.path.join(OUT, "clouds_up_off.png")):
        a = png_array(img_on)
        b = png_array(read_png(os.path.join(OUT, "clouds_up_off.png")))
        d = _np.abs(a - b).mean(axis=2)
        met = image_metrics(img_on)
        SUITE.check(tid, "volumetric clouds visibly render in sky-up view", float(d.mean()) > 0.004 and float((d > 0.03).mean()) > 0.02,
                    "mean|diff|=%.4f frac>0.03=%.3f" % (float(d.mean()), float((d > 0.03).mean())))
        SUITE.check(tid, "sun/cloud highlights not blown out (fraction pure-white pixels < 1.5%)",
                    met["blown"] < 0.015, "blown=%.5f" % met["blown"])
        baseline_check(tid, "sky-up volumetric cloud mean stable", "clouds_up_mean", met["mean"], 0.07)
        baseline_check(tid, "sky-up volumetric cloud contrast stable", "clouds_up_std", met["std"], 0.05)

    # ---- reflection coherence: clouds present in planar reflection dump
    r_conf = run_exe("refl_clouds_on", ["--shot", rel_out("refl_clouds_on.png"), "--preset", "1",
                                        "--width", "640", "--height", "360", "--warmup", "10",
                                        "--dump-refl", rel_out("refl_clouds_on_dbg.png"),
                                        "--exec", "set sky.clouds 0.45"])
    r_coff = run_exe("refl_clouds_off", ["--shot", rel_out("refl_clouds_off.png"), "--preset", "1",
                                         "--width", "640", "--height", "360", "--warmup", "10",
                                         "--dump-refl", rel_out("refl_clouds_off_dbg.png"),
                                         "--exec", "set sky.clouds 0"])
    common_run_checks(tid, r_conf, expect_wrote=0, require_sim=False)
    common_run_checks(tid, r_coff, expect_wrote=0, require_sim=False)
    fa = os.path.join(OUT, "refl_clouds_on_dbg.png")
    fb = os.path.join(OUT, "refl_clouds_off_dbg.png")
    if os.path.isfile(fa) and os.path.isfile(fb) and _np is not None:
        da = png_array(read_png(fa))
        db = png_array(read_png(fb))
        dm = float(_np.abs(da - db).mean())
        SUITE.check(tid, "volumetric clouds included coherently in planar reflection pass", dm > 0.002,
                    "reflection dump mean|diff|=%.4f" % dm)
    else:
        SUITE.check(tid, "reflection cloud dumps decoded", False, "missing reflection PNG")

    # ---- sun/bloom/flare energy: no blown highlights, post effects active
    r_def = run_exe("sun_post_on", ["--shot", rel_out("sun_post_on.png"), "--preset", "1",
                                    "--width", "1280", "--height", "720", "--warmup", "15"])
    r_offfx = run_exe("sun_post_off", ["--shot", rel_out("sun_post_off.png"), "--preset", "1",
                                       "--width", "1280", "--height", "720", "--warmup", "15",
                                       "--exec", "set post.flare 0; set post.godrays 0; set post.bloom 0"])
    common_run_checks(tid, r_def, expect_wrote=0, require_sim=False)
    common_run_checks(tid, r_offfx, expect_wrote=0, require_sim=False)
    if os.path.isfile(os.path.join(OUT, "sun_post_on.png")) and os.path.isfile(os.path.join(OUT, "sun_post_off.png")) and _np is not None:
        im_on = read_png(os.path.join(OUT, "sun_post_on.png"))
        met = image_metrics(im_on)
        a = png_array(im_on)
        b = png_array(read_png(os.path.join(OUT, "sun_post_off.png")))
        diff = _np.abs(a - b)
        SUITE.check(tid, "sun/electric highlights not blown out in beauty frame (white pixels < 1.5%, max-channel >0.98 < 3%)",
                    met["blown"] < 0.015 and float((a.max(axis=2) > 0.98).mean()) < 0.03,
                    "white=%.5f maxch>0.98=%.4f" % (met["blown"], float((a.max(axis=2) > 0.98).mean())))
        SUITE.check(tid, "bloom + lens flare + god rays contribute to final frame", float(diff.mean()) > 0.0002,
                    "mean|diff|=%.5f" % float(diff.mean()))
        baseline_check(tid, "sunset preset1 mean luminance stable", "sun_p1_mean", met["mean"], 0.06)
        baseline_check(tid, "sunset preset1 contrast stable", "sun_p1_std", met["std"], 0.04)

    # ---- quality tiers are live hooks
    for q in (0, 2):
        rq = run_exe("quality_%d" % q, ["--shot", rel_out("quality_%d.png" % q), "--preset", "1",
                                        "--width", "640", "--height", "360", "--warmup", "5",
                                        "--exec", "set render.quality %d" % q])
        common_run_checks(tid, rq, expect_wrote=0, require_sim=False)
        qgot = rq["perf"]["quality"] if rq["perf"] else None
        SUITE.check(tid, "render.quality %d tier active and logs perf breakdown" % q, qgot == q,
                    "quality=%s gpu_total=%s" % (qgot, rq["perf"]["total"] if rq["perf"] else None))


def test_shore_seam():
    tid = "T12-shore-seam"
    rsrc = open(os.path.join(ROOT, "src", "render", "renderer.cpp"), encoding="utf-8", errors="replace").read()
    ocean = open(os.path.join(ROOT, "shaders", "ocean.slang"), encoding="utf-8", errors="replace").read()
    terr = open(os.path.join(ROOT, "shaders", "terrain.slang"), encoding="utf-8", errors="replace").read()
    common = open(os.path.join(ROOT, "shaders", "common.slang"), encoding="utf-8", errors="replace").read()
    SUITE.check(tid, "shoreline band refinement <=0.55 m on terrain, <=1.0 m on ocean",
                "-136.0f, 136.0f, 0.50f" in rsrc and "-28.0f, 48.0f, 0.55f" in rsrc and
                "-140.0f, 140.0f, 1.00f" in rsrc and "-72.0f, 20.0f, 0.70f" in rsrc, "")
    SUITE.check(tid, "ocean drape continuous (bilinear) + soft alpha handoff + shared haze/fog",
                "saturate(g - fl)" in ocean and "smoothstep(0.02, 0.34, depthEff)" in ocean and
                "hazeFadeFactor" in ocean and "hazeFadeFactor" in terr and "hazeFadeFactor" in common, "")
    SUITE.check(tid, "terrain capillary damp band + footprint-AA wet sheen removed 1.36 m polygon seam",
                "canonicalCapillaryWetness(wp.y, sea, capLen)" in terr and "roughDist" in terr and "noiseAA(pixFoot, 3.1)" in terr, "")

    name = "seam_p1"
    shot = rel_out(name + ".png")
    r = run_exe(name, ["--shot", shot, "--preset", "1", "--width", "1280", "--height", "720", "--warmup", "30"])
    common_run_checks(tid, r, expect_wrote=0, require_sim=False)
    img = check_shot(tid, name, os.path.join(ROOT, shot))
    if r["mesh"]:
        m = r["mesh"]
        SUITE.check(tid, "preset1 mesh budget within performance envelope", m["terrain"] <= 320000 and m["ocean"] <= 320000 and
                    (m["terrain"] + m["ocean"] + m["rocks"]) <= 700000,
                    "terrain=%d ocean=%d rocks=%d" % (m["terrain"], m["ocean"], m["rocks"]))
    if img is not None:
        met = image_metrics(img)
        if met:
            SUITE.check(tid, "no horizontal or vertical seam/grid step in beauty frame",
                        met["rowmax"] < 0.10 and met["colmax"] < 0.12,
                        "row_max_jump=%.4f col_max_jump=%.4f" % (met["rowmax"], met["colmax"]))
            SUITE.check(tid, "no isolated speckle pixels in beauty frame", met["iso"] < 0.001,
                        "iso=%.5f" % met["iso"])
            baseline_check(tid, "shore seam frame mean luminance stable", "seam_p1_mean", met["mean"], 0.06)
            baseline_check(tid, "shore seam frame contrast stable", "seam_p1_std", met["std"], 0.04)


def write_report(elapsed, quiet=False):
    os.makedirs(OUT, exist_ok=True)
    summary = SUITE.summary()
    data = {
        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
        "elapsed_s": round(elapsed, 1),
        "exe": EXE,
        "exe_mtime": time.ctime(os.path.getmtime(EXE)) if os.path.isfile(EXE) else None,
        "tests": {tid: {"status": st, "checks": SUITE.tests[tid]} for tid, st in summary.items()},
        "rows": SUITE.rows,
    }
    with open(os.path.join(OUT, "results.json"), "w", encoding="utf-8") as f:
        json.dump(data, f, indent=1)
    if quiet:
        return 0
    print("=" * 100)
    print("SWASH VERIFICATION RESULTS  (%s, %.1fs)" % (data["timestamp"], elapsed))
    print("=" * 100)
    for tid, rows in SUITE.tests.items():
        print("[%s] %s" % (summary[tid], tid))
        for r in rows:
            if r["status"] == "INFO":
                print("    info  %-70s %s" % (r["name"][:70], r["detail"]))
            elif r["status"] == "PASS":
                print("    PASS  %-70s %s" % (r["name"][:70], r["detail"]))
            else:
                print("    %-5s %-70s %s" % (r["status"], r["name"][:70], r["detail"]))
    n_fail = sum(1 for r in SUITE.rows if r["status"] == "FAIL")
    n_warn = sum(1 for r in SUITE.rows if r["status"] == "WARN")
    n_pass = sum(1 for r in SUITE.rows if r["status"] == "PASS")
    print("-" * 100)
    print("SUMMARY: %d PASS, %d FAIL, %d WARN | tests: %s" % (n_pass, n_fail, n_warn, json.dumps(summary)))
    print("results.json written to %s" % os.path.join(OUT, "results.json"))
    return n_fail


def main():
    ap = argparse.ArgumentParser(description="Tideline swash simulation verification suite")
    ap.add_argument("--skip-build", action="store_true", help="do not run python build.py --clean")
    ap.add_argument("--only", default="", help="comma-separated test ids / prefixes to run (e.g. T3,T9)")
    ap.add_argument("--resume", action="store_true", help="load existing results.json and skip groups that already PASS/WARN (explicit --only groups are re-run)")
    ap.add_argument("--fast-timing", action="store_true", help="1 timing run instead of 3")
    ap.add_argument("--update-baselines", action="store_true", help="rewrite tests/baselines/render_quality.json from this run")
    args = ap.parse_args()
    global UPDATE_BASELINES
    UPDATE_BASELINES = bool(args.update_baselines)
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(LOGS, exist_ok=True)
    res_path = os.path.join(OUT, "results.json")
    base_elapsed = 0.0
    if args.resume and SUITE.load(res_path):
        try:
            base_elapsed = float(json.load(open(res_path, encoding="utf-8")).get("elapsed_s", 0.0))
        except Exception:
            base_elapsed = 0.0
        print("[suite] resumed %d previously recorded checks from %s" % (len(SUITE.rows), res_path), file=sys.stderr, flush=True)
    t0 = time.time() - base_elapsed
    only_set = set(k.strip().upper() for k in args.only.split(",") if k.strip())

    def skip_if_done(tid):
        if args.only:
            return False
        if args.resume and tid in SUITE.tests:
            st = SUITE.summary().get(tid)
            return st in ("PASS", "WARN")
        return False

    def mark(tid):
        if SUITE.should_run(args.only, tid) and not skip_if_done(tid):
            print("[suite] %s ..." % tid, file=sys.stderr, flush=True)

    def reset_group(tid_full):
        if tid_full in SUITE.tests:
            SUITE.tests.pop(tid_full, None)
            SUITE.rows = [r for r in SUITE.rows if r["test"] != tid_full]

    def save_partial():
        write_report(time.time() - t0, quiet=True)

    preset_runs = []
    global _BASE_P1, _BOWL
    if SUITE.should_run(args.only, "T1"):
        mark("T1")
        if not skip_if_done("T1-build"):
            reset_group("T1-build"); test_build(not args.skip_build)
            if SUITE.summary()["T1-build"] == "FAIL":
                write_report(time.time() - t0)
                return 1
            save_partial()
    if SUITE.should_run(args.only, "T0"):
        mark("T0")
        if not skip_if_done("T0-static"):
            reset_group("T0-static"); test_static()
            save_partial()
    if SUITE.should_run(args.only, "smoke") and not skip_if_done("smoke"):
        mark("smoke")
        reset_group("smoke")
        test_smoke()
        save_partial()
    if SUITE.should_run(args.only, "T2"):
        mark("T2")
        if not skip_if_done("T2-presets"):
            reset_group("T2-presets"); preset_runs, _dumps = test_presets()
            p1 = next((r for r in preset_runs if r["name"] == "preset1_w300"), None)
            if p1 is not None:
                _BASE_P1 = p1
            save_partial()
    if SUITE.should_run(args.only, "T2B"):
        mark("T2B")
        if not skip_if_done("T2b-stranding"):
            reset_group("T2b-stranding"); test_stranding()
            save_partial()
    r_bowl = None
    if SUITE.should_run(args.only, "T3"):
        mark("T3")
        if not skip_if_done("T3-conservation"):
            reset_group("T3-conservation"); r_bowl, _rl, _rc = test_conservation(preset_runs)
            _BOWL = r_bowl
            save_partial()
    if SUITE.should_run(args.only, "T4B"):
        mark("T4B")
        if not skip_if_done("T4b-drydebug"):
            reset_group("T4b-drydebug"); test_dry_debug()
            save_partial()
    if SUITE.should_run(args.only, "T4"):
        mark("T4")
        if not skip_if_done("T4-dry"):
            reset_group("T4-dry"); test_dry()
            save_partial()
    if SUITE.should_run(args.only, "T5"):
        mark("T5")
        if not skip_if_done("T5-bowl"):
            reset_group("T5-bowl"); test_bowl_visual(r_bowl if r_bowl is not None else _BOWL)
            save_partial()
    if SUITE.should_run(args.only, "T6"):
        mark("T6")
        if not skip_if_done("T6-channel"):
            reset_group("T6-channel"); test_channel()
            save_partial()
    if SUITE.should_run(args.only, "T7"):
        mark("T7")
        if not skip_if_done("T7-determinism"):
            reset_group("T7-determinism"); test_determinism()
            save_partial()
    if SUITE.should_run(args.only, "T8"):
        mark("T8")
        if not skip_if_done("T8-timing-regress"):
            reset_group("T8-timing-regress"); test_timing_and_regressions(preset_runs, args.fast_timing)
            save_partial()
    if SUITE.should_run(args.only, "T9"):
        mark("T9")
        if not skip_if_done("T9-runtime-edit"):
            reset_group("T9-runtime-edit"); test_runtime_edits()
            save_partial()
    if SUITE.should_run(args.only, "T10"):
        mark("T10")
        if not skip_if_done("T10-world"):
            reset_group("T10-world"); test_world_quality()
            save_partial()
    if SUITE.should_run(args.only, "T11"):
        mark("T11")
        if not skip_if_done("T11-clouds-sun"):
            reset_group("T11-clouds-sun"); test_clouds_sun()
            save_partial()
    if SUITE.should_run(args.only, "T12"):
        mark("T12")
        if not skip_if_done("T12-shore-seam"):
            reset_group("T12-shore-seam"); test_shore_seam()
            save_partial()
    if UPDATE_BASELINES:
        os.makedirs(os.path.dirname(BASELINE_FILE), exist_ok=True)
        with open(BASELINE_FILE, "w", encoding="utf-8") as f:
            json.dump(baseline_data(), f, indent=1, sort_keys=True)
            f.write("\n")
        print("[suite] baselines updated -> %s (%d metrics)" % (BASELINE_FILE, len(baseline_data())))
    n_fail = write_report(time.time() - t0)
    return 1 if n_fail else 0


_BOWL = None
if __name__ == "__main__":
    sys.exit(main())
