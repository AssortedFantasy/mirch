"""Stage one native runtime for a portable archive and a Python 3 platform wheel."""
from pathlib import Path
import argparse
import platform
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import tomllib
import zipfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tools import models

VERSION = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]["version"]
PLATFORMS = {
    ("Linux", "x86_64"): "manylinux_2_28_x86_64",
    ("Linux", "aarch64"): "manylinux_2_28_aarch64",
    ("Darwin", "arm64"): "macosx_15_0_arm64",
}


def notices(ng, stage):
    dest = stage / "licenses"
    shutil.copytree(ROOT / "packaging/licenses", dest)
    for name in ("LICENSE", "THIRD_PARTY.md"):
        shutil.copyfile(ROOT / name, stage / name)
    shutil.copyfile(ng / "COPYING", dest / "ngspice-COPYING")
    header = ng / "src/osdi/osdi.h"
    (dest / "osdi.h").write_bytes(models.checked(header, models.OSDI_HEADER))
    dirs = [ng / "src/include"]
    for suffix in ("", "v5", "v6", "v7"):
        folder = ng / "src/spicelib/devices" / ("bsim4" + suffix)
        shutil.copyfile(folder / "B4TERMS_OF_USE", dest / (folder.name + "-terms"))
        dirs.append(folder)
    # Keep upstream attribution blocks, including per-file notices from
    # each revision. No locally installed model cards enter the bundle.
    with (dest / "ngspice-notices.txt").open("w", encoding="utf8") as out:
        print("ngspice 47", models.NG_VERSION, file=out)
        for folder in dirs:
            for path in sorted(folder.rglob("*")):
                if path.suffix not in (".h", ".c"):
                    continue
                text = path.read_text(encoding="utf8", errors="replace")
                for block in re.findall(r"/\*.*?\*/|//[^\n]*", text, flags=re.S):
                    if re.search(r"copyright|licen[cs]ed under|all rights reserved", block, re.I):
                        print(path.relative_to(ng), block, sep="\n", file=out)


def build(args, scratch):
    tag = "win_amd64" if args.windows else PLATFORMS[platform.system(), platform.machine()]
    name = f"mirch-{VERSION}-{tag}"
    stage = scratch / name
    stage.mkdir()
    models.host_tools(stage)
    notices(args.ngspice, stage)
    for dirname in ("bin", "lib", "examples"):
        (stage / dirname).mkdir()
    if args.windows:
        shutil.copy2(args.build / "mirch.exe", stage / "bin")
        shutil.copyfile(args.mingw_notice, stage / "licenses/mingw-w64.txt")
        suffix = "dll"
    else:
        shutil.copy2(args.build / "mirch-models", stage / "bin/mirch")
        suffix = "dylib" if sys.platform == "darwin" else "so"
    shutil.copy2(args.build / ("libmirch." + suffix), stage / "lib")
    shutil.copy2(ROOT / "lib/mirch.h", stage / "lib")
    shutil.copy2(ROOT / "models/bsim4/mirror.cir", stage / "examples")
    shutil.copy2(ROOT / "examples/filter.mi", stage / "examples")
    for fixture in ("pair.spef", "pair.inc", "pair.cir"):
        shutil.copy2(ROOT / "examples/spef" / fixture, stage / "examples")
    shutil.copy2(ROOT / "examples/pss/track_hold.cir", stage / "examples")
    shutil.copy2(ROOT / "packaging/README.md", stage)
    args.dist.mkdir(parents=True, exist_ok=True)
    if args.windows:
        shutil.make_archive(str(args.dist / name), "zip", scratch, name)
    else:
        with tarfile.open(args.dist / (name + ".tar.gz"), "w:gz") as archive:
            archive.add(stage, arcname=name)

    # Let setuptools construct the entry point and Python metadata. The
    # native payload uses ctypes and exec, with no CPython extension ABI.
    subprocess.run([sys.executable, "-m", "build", "--wheel", "--outdir", scratch],
                   cwd=ROOT, check=True)
    unpack = scratch / "wheel"
    with zipfile.ZipFile(scratch / f"mirch-{VERSION}-py3-none-any.whl") as wheel:
        wheel.extractall(unpack)
    info = unpack / f"mirch-{VERSION}.dist-info"
    (info / "WHEEL").write_text(
        "Wheel-Version: 1.0\nGenerator: mirch\nRoot-Is-Purelib: false\n"
        f"Tag: py3-none-{tag}\n")
    # Host tools invoke python3 in isolation. Keep their private import
    # tree beside the binary even when another Python owns the console script.
    stage.rename(unpack / "mirch/_runtime")
    subprocess.run([sys.executable, "-m", "wheel", "pack", unpack, "-d", args.dist], check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--windows", action="store_true")
    parser.add_argument("--mingw-notice", type=Path, default=Path("/usr/share/doc/mingw-w64-common/copyright"))
    parser.add_argument("--build", type=Path)
    parser.add_argument("--ngspice", type=Path, default=ROOT / "out/model-sources/ngspice")
    parser.add_argument("--dist", type=Path, default=ROOT / "dist")
    with tempfile.TemporaryDirectory(dir=ROOT / "out") as work:
        args = parser.parse_args()
        if args.build is None:
            args.build = ROOT / ("out/windows" if args.windows else "out")
        build(args, Path(work))
