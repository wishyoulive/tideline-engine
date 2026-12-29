#!/usr/bin/env python3
"""Tideline Engine build driver.
Windows uses Zig, Linux uses system C/C++ compilers. Both use Slang for SPIR-V.
Compiles shaders -> embeds SPIR-V -> compiles changed C++ units -> links standalone exe.
"""
from concurrent.futures import ThreadPoolExecutor
import os, sys, subprocess, time, glob, shutil, hashlib
from tools.setup import DEST as SLANG_DIR

ROOT = os.path.dirname(os.path.abspath(__file__))
BUILD = os.path.join(ROOT, "build")
SRC = os.path.join(ROOT, "src")
SHADERS = os.path.join(ROOT, "shaders")
OBJ = os.path.join(BUILD, "obj")

def find_tool(names, extra_dirs=()):
    for n in names:
        p = shutil.which(n)
        if p: return p
    for d in extra_dirs:
        for n in names:
            for ext in ("", ".exe"):
                p = os.path.join(d, n + ext)
                if os.path.isfile(p): return p
    return None

WINDOWS = sys.platform == "win32"
SLANGC = find_tool(["slangc"], [SLANG_DIR / "bin", os.path.join(ROOT, "tools", "bin", "slang")])
STB_INC = os.path.join(ROOT, "third_party")

# (output_name, source_file, entry_point, stage)
SHADER_ENTRIES = [
    ("sky_gen",      "sky_gen.slang",    "sky_gen_main",    "compute"),
    ("sky_vs",       "sky.slang",        "sky_vs_main",     "vertex"),
    ("sky_fs",       "sky.slang",        "sky_fs_main",     "fragment"),
    ("terrain_vs",   "terrain.slang",    "terrain_vs_main", "vertex"),
    ("terrain_fs",   "terrain.slang",    "terrain_fs_main", "fragment"),
    ("ocean_vs",     "ocean.slang",      "ocean_vs_main",   "vertex"),
    ("ocean_fs",     "ocean.slang",      "ocean_fs_main",   "fragment"),
    ("rock_vs",      "rock.slang",       "rock_vs_main",    "vertex"),
    ("rock_fs",      "rock.slang",       "rock_fs_main",    "fragment"),
    ("depth_vs",     "rock.slang",       "depth_vs_main",   "vertex"),
    ("depth_fs",     "rock.slang",       "depth_fs_main",   "fragment"),
    ("particles_sim","particles_sim.slang","particles_sim_main","compute"),
    ("coast_gpu_shore", "coast_gpu_shore.slang", "shore_step_main", "compute"),
    ("coast_gpu_sim",   "coast_gpu_sim.slang",   "swash_step_main", "compute"),
    ("coast_tiles",     "coast_tiles.slang",     "coast_tiles_main", "compute"),
    ("foliage_vs",   "foliage.slang",    "foliage_vs_main", "vertex"),
    ("foliage_fs",   "foliage.slang",    "foliage_fs_main", "fragment"),
    ("foliage_depth_fs", "foliage.slang", "foliage_depth_fs_main", "fragment"),
    ("particles_vs", "particles.slang",  "particles_vs_main","vertex"),
    ("particles_fs", "particles.slang",  "particles_fs_main","fragment"),
    ("bloom_pre",    "bloom.slang",      "bloom_pre_main",  "compute"),
    ("bloom_h",      "bloom.slang",      "bloom_h_main",    "compute"),
    ("bloom_v",      "bloom.slang",      "bloom_v_main",    "compute"),
    ("post_vs",      "post.slang",       "post_vs_main",    "vertex"),
    ("post_fs",      "post.slang",       "post_fs_main",    "fragment"),
]

def run(cmd, **kw):
    r = subprocess.run(cmd, **kw)
    if r.returncode != 0:
        print("FAILED:", " ".join(cmd))
        sys.exit(r.returncode)
    return r

def compile_shaders(force=False):
    os.makedirs(BUILD, exist_ok=True)
    spvdir = os.path.join(BUILD, "spv")
    os.makedirs(spvdir, exist_ok=True)
    if not SLANGC:
        print("slangc not found. Run: python tools/setup.py"); sys.exit(1)
    emb_path = os.path.join(BUILD, "shader_data.cpp")
    hdr_path = os.path.join(BUILD, "shaders_embedded.h")
    any_changed = False
    for name, src, entry, stage in SHADER_ENTRIES:
        srcp = os.path.join(SHADERS, src)
        outp = os.path.join(spvdir, name + ".spv")
        if not os.path.isfile(srcp):
            sys.exit(f"Missing shader source: {srcp}")
        # rebuild if source or any included shader newer than spv
        deps = [srcp] + glob.glob(os.path.join(SHADERS, "*.slang*"))
        newest = max(os.path.getmtime(d) for d in deps)
        if (not force) and os.path.isfile(outp) and os.path.getmtime(outp) >= newest:
            continue
        cmd = [SLANGC, srcp, "-target", "spirv", "-entry", entry, "-stage", stage,
               "-fvk-use-entrypoint-name", "-o", outp, "-I", SHADERS]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            print(f"SHADER FAIL {name} ({src}:{entry}):\n{r.stdout}\n{r.stderr}")
            sys.exit(1)
        if r.stdout.strip(): print(r.stdout.strip())
        any_changed = True
        print(f"  compiled {name} ({entry}/{stage})")
    # Regenerate embedded arrays if any spv changed or data missing
    spv_files = {n: os.path.join(spvdir, n + ".spv") for n,_,_,_ in SHADER_ENTRIES if os.path.isfile(os.path.join(spvdir, n + ".spv"))}
    sig = hashlib.sha1()
    for n,p in sorted(spv_files.items()):
        st = os.stat(p)
        sig.update(f"{n}:{st.st_size}:{int(st.st_mtime)}".encode())
    sig_s = sig.hexdigest()
    sig_file = os.path.join(BUILD, ".shader_sig")
    old = open(sig_file).read().strip() if os.path.isfile(sig_file) else ""
    if any_changed or old != sig_s or not os.path.isfile(emb_path) or not os.path.isfile(hdr_path):
        hdr = ["#pragma once", "#include <cstdint>", "namespace tl {"]
        cpp = ['#include "shaders_embedded.h"', "namespace tl {"]
        for n,p in sorted(spv_files.items()):
            data = open(p, "rb").read()
            words = [int.from_bytes(data[i:i+4], "little") for i in range(0, len(data), 4)]
            hdr.append(f"extern const uint32_t SPV_{n}[]; extern const uint32_t SPV_{n}_size;")
            body = ",".join(str(w) for w in words)
            cpp.append(f"const uint32_t SPV_{n}[] = {{{body}}};")
            cpp.append(f"const uint32_t SPV_{n}_size = {len(words)};")
        hdr.append("}")
        cpp.append("}")
        open(hdr_path, "w").write("\n".join(hdr))
        open(emb_path, "w").write("\n".join(cpp))
        open(sig_file, "w").write(sig_s)
    return any_changed

def newest_mtime():
    newest = 0
    for base in (SRC,):
        for root, dirs, files in os.walk(base):
            for f in files:
                try: newest = max(newest, os.path.getmtime(os.path.join(root, f)))
                except OSError: pass
    for extra in (os.path.join(BUILD, "shaders_embedded.h"),):
        if os.path.isfile(extra): newest = max(newest, os.path.getmtime(extra))
    return newest

def compile_cpp(force=False):
    if WINDOWS:
        zig = find_tool(["zig"])
        if not zig:
            sys.exit("zig not found on PATH")
        cc, cxx = [zig, "cc"], [zig, "c++"]
        defs = ["-DVK_USE_PLATFORM_WIN32_KHR", "-DNOMINMAX", "-DWIN32_LEAN_AND_MEAN", "-D_CRT_SECURE_NO_WARNINGS"]
        libs = ["-luser32", "-lgdi32", "-lshcore", "-lole32", "-lwinmm"]
    elif sys.platform.startswith("linux"):
        cc, cxx = [os.environ.get("CC", "cc")], [os.environ.get("CXX", "c++")]
        for compiler in (cc, cxx):
            if not shutil.which(compiler[0]):
                sys.exit(f"{compiler[0]} not found. Install a C11 and C++20 toolchain or set CC and CXX.")
        defs = ["-DTL_HEADLESS"]
        libs = ["-ldl", "-pthread"]
    else:
        sys.exit("Supported builds: Windows desktop and Linux headless")
    os.makedirs(OBJ, exist_ok=True)
    srcs = []
    for root, dirs, files in os.walk(SRC):
        if not WINDOWS and root == SRC:
            dirs[:] = [d for d in dirs if d not in ("platform", "app", "audio", "ui")]
        for f in sorted(files):
            if f.endswith((".cpp", ".cc", ".c")):
                srcs.append(os.path.join(root, f))
    srcs.append(os.path.join(BUILD, "shader_data.cpp"))
    srcs.append(os.path.join(ROOT, "third_party", "volk.c"))
    newest = max(newest_mtime(), os.path.getmtime(__file__))
    inc = ["-isystem", STB_INC, "-I", SRC, "-I", BUILD]
    def compile_one(s):
        rel = os.path.relpath(s, ROOT).replace("\\", "/").replace(":", "").replace("/", "_")
        o = os.path.join(OBJ, rel + ".o")
        if (not force) and os.path.isfile(o) and os.path.getmtime(o) >= max(os.path.getmtime(s), newest):
            return o
        t0 = time.time()
        if s.endswith(".c"):
            cmd = [*cc, "-c", "-std=c11", "-O2", *defs, *inc, s, "-o", o]
        else:
            cmd = [*cxx, "-c", "-std=c++20", "-O2", "-fno-rtti", "-Wno-unused-function", *defs, *inc, s, "-o", o]
        r = subprocess.run(cmd)
        if r.returncode != 0:
            print("COMPILE FAILED:", s); sys.exit(1)
        print(f"  cc {os.path.basename(s)} ({time.time()-t0:.1f}s)")
        return o
    jobs = max(1, int(os.environ.get("TIDELINE_JOBS", min(4, os.cpu_count() or 1))))
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        objs = list(pool.map(compile_one, srcs))
    exe = os.path.join(BUILD, "tideline.exe" if WINDOWS else "tideline")
    t0 = time.time()
    cmd = [*cxx, "-O2", *objs, "-o", exe, *libs]
    r = subprocess.run(cmd)
    if r.returncode != 0:
        print("LINK FAILED"); sys.exit(1)
    print(f"  link build/{os.path.basename(exe)} ({time.time()-t0:.1f}s, {os.path.getsize(exe)/1e6:.2f} MB)")
    return exe

def main():
    args = sys.argv[1:]
    os.makedirs(BUILD, exist_ok=True)
    if "--clean" in args:
        shutil.rmtree(OBJ, ignore_errors=True)
        for f in ("shader_data.cpp", "shaders_embedded.h"):
            p = os.path.join(BUILD, f)
            if os.path.isfile(p): os.remove(p)
    compile_shaders(force="--shaders" in args or "--clean" in args)
    if "--shaders-only" in args:
        return
    compile_cpp(force="--clean" in args)

if __name__ == "__main__":
    main()
