#!/usr/bin/env python3
"""Render the same roof dry, soaked, torn, snow-covered, folded and removed."""
from pathlib import Path
from run_swash_tests import read_png
from tempfile import TemporaryDirectory
import os
import subprocess
import argparse


def main():
    root=Path(__file__).resolve().parents[1]
    build=root/"build"
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe",type=Path,default=build/"tideline")
    parser.add_argument("--out",type=Path,help="keep fixtures and images in this directory")
    args=parser.parse_args()
    objects=sorted(p for p in (build/"obj").glob("*.o") if p.name!="src_main.cpp.o")
    with TemporaryDirectory(dir=build) as tmp:
        folder=(args.out or Path(tmp)).resolve()
        folder.mkdir(exist_ok=True,parents=True)
        tool=Path(tmp)/"shelter_scene"
        subprocess.run([os.getenv("CXX","c++"),"-std=c++20","-DTL_HEADLESS","-O2",
                        "-Isrc","-isystem","third_party","tests/shelter_scene.cpp",*objects,
                        "-ldl","-pthread","-o",tool],cwd=root,check=True)
        subprocess.run([tool,folder],cwd=root,check=True)
        scenes={}
        for scene in ["empty","dry","wet","torn","snow","folded"]:
            frame=folder/(scene+".png")
            result=subprocess.run([args.exe.resolve(),"--load",folder/(scene+".sav"),
                "--width","640","--height","360","--warmup","2","--bench","6",
                "--validate","--shot",frame,"--save",folder/(scene+"-after.sav"),
                "--exec","set sun.elevation 37; set sun.azimuth 72; set wind.speed 3.5; "
                         "set sky.clouds 0.10; set post.grain 0"],capture_output=True,text=True,timeout=120)
            log=result.stdout+result.stderr
            if result.returncode or "VUID-" in log or "SYNC-HAZARD" in log:
                raise RuntimeError(log)
            scenes[scene]=read_png(str(frame))["data"]
        dry=scenes["dry"]
        def difference(a,b):
            return sum(abs(x-y) for x,y in zip(a,b))/len(a)
        roof=difference(dry,scenes["empty"])
        saturation=difference(dry,scenes["wet"])
        torn=difference(dry,scenes["torn"])
        snow=difference(dry,scenes["snow"])
        folded=difference(dry,scenes["folded"])
        print(f"Mean RGB changes, assembly {roof:.3f}, water {saturation:.3f}, tears {torn:.3f}, "
              f"snow {snow:.3f}, collapse {folded:.3f}")
        assert roof>1 and saturation>0.3 and torn>0.3 and sum(scenes["wet"])<sum(dry)
        assert snow>0.3 and sum(scenes["snow"])>sum(dry)
        assert folded>0.5*roof and difference(scenes["folded"],scenes["empty"])>0.2


if __name__=="__main__":
    main()
