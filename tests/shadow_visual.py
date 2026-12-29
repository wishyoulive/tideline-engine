#!/usr/bin/env python3
"""Exercise moving and cached shadow tiles and physical atlas limits in Vulkan."""
from argparse import ArgumentParser
from pathlib import Path
from run_swash_tests import EXE, read_png
from subprocess import run
from tempfile import TemporaryDirectory
import re


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--exe", default=EXE)
    args=ap.parse_args()
    with TemporaryDirectory() as temp:
        def render(name, settings="", sun=32):
            out=Path(temp)/f"{name}.png"
            cmd=[args.exe,"--seed","1337","--width","640","--height","360",
                 "--camera","-6","2","5","162","-15","--warmup","3","--bench","13",
                 "--shot",str(out),"--exec",f"set sun.elevation {sun}; set sun.azimuth 150; "
                 f"set post.grain 0; set post.bloom 0; {settings}"]
            task=run(cmd,capture_output=True,text=True,timeout=120)
            log=task.stdout+task.stderr
            if task.returncode or not out.exists():
                raise RuntimeError(log)
            gfx=re.search(r"Texture estimate .* shadow (\d+)",log)
            sizes=re.findall(r"shadow_tiles=(\d+) shadow_pitch_mm=([\d.]+)", log)
            assert gfx and sizes, log[-2048:]
            colors=read_png(str(out))["data"]
            assert max(colors)>60 and len(set(colors))>64
            masks=[int(m) for m,_ in sizes]
            print(name, "atlas",gfx[1],"pitch mm",sizes[-1][1],"updates",masks,flush=True)
            return colors,int(gfx[1]),float(sizes[-1][1]),masks

        def difference(a,b):
            return sum(abs(x-y) for x,y in zip(a,b))/len(a)

        live,_,_,masks=render("live", "set shadow.rate 24")
        assert 0 in masks and 1 in masks and any(m>=3 for m in masks)
        paused,_,_,masks=render("edits", "set shadow.rate 0")
        assert all(v==0 for v in masks[1:])
        off,_,_,_=render("flat","set shadow.strength 0")
        assert difference(live,off)>0.05
        dense,width,pitch,_=render("dense","set shadow.size 32768; set shadow.atlasMax 4096")
        assert 512<=width<=4096 and abs(pitch-56000/32768)<0.001
        compact,width,pitch,_=render("compact","set shadow.size 32768; set shadow.atlasMax 1024")
        assert 512<=width<=1024 and abs(pitch-56000/32768)<0.001
        assert difference(dense,off)>0.03 and difference(compact,off)>0.03
        hill,_,_,_=render("hill","",sun=6)
        clear,_,_,_=render("hill-off","set shadow.terrain 0",sun=6)
        print("Mean byte differences for direct light, terrain, motion",
              difference(live,off),difference(hill,clear),difference(live,paused))
        assert difference(hill,clear)>0.02
        assert difference(live,paused)>0.001


if __name__=="__main__":
    main()
