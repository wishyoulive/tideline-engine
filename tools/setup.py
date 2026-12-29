#!/usr/bin/env python3
"""Install the pinned Slang compiler locally without changing PATH."""
import hashlib
import platform
from pathlib import Path
import subprocess
import sys
import tempfile
import time
from urllib.request import urlopen
import zipfile

VERSION = "2026.24.2"
# SHA-256 digests from the shader-slang/slang release assets.
PACKAGES = {
    "Linux": ("linux-x86_64-glibc-2.27", "45926df1c6be236a48cd3fe94377cb1ca3b863f0015e4d4d55b34d5ea1fa9102"),
    "Windows": ("windows-x86_64", "fb138ece3d9d67ecd34006a19cd08e60e089e3bbe2fab6949f6ae7f09bada757"),
}
DEST = Path(__file__).resolve().parent / "bin" / f"slang-{VERSION}"
COMPILER = Path("bin") / ("slangc.exe" if sys.platform == "win32" else "slangc")


def download(url, path, expected):
    for attempt in range(3):
        try:
            digest = hashlib.sha256()
            with urlopen(url, timeout=60) as response, path.open("wb") as output:
                while chunk := response.read(1024 * 1024):
                    digest.update(chunk)
                    output.write(chunk)
            if digest.hexdigest() != expected:
                raise OSError("Slang archive SHA-256 mismatch")
            return
        except OSError as error:
            if attempt == 2:
                raise
            print(f"Download failed ({error}), retrying...", file=sys.stderr)
            time.sleep(2 ** attempt)


def main():
    if platform.system() not in PACKAGES or platform.machine().lower() not in ("amd64", "x86_64"):
        sys.exit("Automatic setup supports x86-64 Linux and Windows. Install slangc on PATH instead.")
    if (DEST / COMPILER).is_file():
        subprocess.run([DEST / COMPILER, "-version"], check=True)
        return
    target, checksum = PACKAGES[platform.system()]
    url = f"https://github.com/shader-slang/slang/releases/download/v{VERSION}/slang-{VERSION}-{target}.zip"
    DEST.parent.mkdir(parents=True, exist_ok=True)
    # Verify and test in a sibling directory so interrupted installs never look complete.
    with tempfile.TemporaryDirectory(dir=DEST.parent) as tmp:
        archive = Path(tmp) / "slang.zip"
        stage = Path(tmp) / "package"
        print(f"Downloading {url}", flush=True)
        download(url, archive, checksum)
        with zipfile.ZipFile(archive) as package:
            for name in package.namelist():
                if name.startswith(("bin/", "lib/")):
                    package.extract(name, stage)
        compiler = stage / COMPILER
        compiler.chmod(0o755)
        subprocess.run([compiler, "-version"], check=True)
        stage.rename(DEST)
    print(f"Installed {DEST / COMPILER}")


if __name__ == "__main__":
    try:
        main()
    except (OSError, subprocess.CalledProcessError, zipfile.BadZipFile) as error:
        sys.exit(f"Slang setup failed: {error}")
