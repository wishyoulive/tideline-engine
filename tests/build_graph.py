"""Regression checks for compiler and Slang dependency files."""
from pathlib import Path
import os
import sys
import tempfile

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from build import dependencies, up_to_date, write_changed, write_command


def main():
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)
        target = str(base/"module.spv")
        obj = Path(target)
        source = base/"one.slang"
        header = base/"shader #2.slangh"
        dep = Path(target+".d")
        command = ["testcompiler", str(source), "-o", target]
        obj.write_bytes(b"module")
        assert not up_to_date(target,command)
        dep.write_text("C:\\output.spv: C:\\src\\a.slang C:\\src\\inc.slang\n")
        assert dependencies(dep) == [r"C:\src\a.slang", r"C:\src\inc.slang"]
        source.touch()
        header.touch()
        quoted = str(header).replace(" ",r"\ ").replace("#",r"\#")
        dep.write_text(f"{target}: {source} \\\n  {quoted}\n")
        assert dependencies(dep) == [str(source),str(header)]
        obj.touch()
        write_command(target,command)
        assert up_to_date(target,command)
        assert not up_to_date(target,command+["--changed"])
        stamp = obj.stat().st_mtime_ns
        write_changed(obj,"module")
        assert obj.stat().st_mtime_ns == stamp
        write_command(target,command,header.stat().st_mtime_ns-1_000_000)
        assert not up_to_date(target,command)
        write_command(target,command)
        assert up_to_date(target,command)
        os.utime(header,ns=(stamp,stamp+2_000_000_000))
        assert not up_to_date(target,command)
        header.unlink()
        assert not up_to_date(target,command)
        dep.write_text("malformed")
        assert not up_to_date(target,command)
    print("Build dependencies passed")


if __name__ == "__main__":
    main()
