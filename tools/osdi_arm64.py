#!/usr/bin/env python3
"""Cross-compile generic Linux ARM64 OSDI modules with pinned Linux x86-64 OpenVAF."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bench.ihp import build as ihp, r3
from models.osdi import build, build107
from tools import models, pdk_module

TARGET = ("--target", "aarch64-unknown-linux")


def cross(args, work):
    # This OpenVAF release invokes ld even when cross-compiling.
    linker = shutil.which("ld.lld") or shutil.which("ld.lld-18")
    if not linker:
        raise ValueError("Install LLVM LLD (ld.lld or ld.lld-18) on PATH.")
    (work/"ld").symlink_to(Path(linker).resolve())
    os.environ["PATH"] = str(work) + os.pathsep + os.environ["PATH"]

    archive = args.sources/"openvaf.tgz"
    pdk_module.ensure(archive, models.ARCHIVE, pdk_module.OPENVAF, args.fetch)
    for source in (build, build107):
        pdk_module.xyce_sources(args.sources, source, args.fetch)
    ihp.files(args.ihp_cache, args.fetch)
    xyce = args.sources/"Xyce"
    build.build(xyce, models.compiler(archive, work), work/"bsimcmg.osdi", target=TARGET)
    build107.build(xyce, archive, work/"bsimcmg_107.osdi", target=TARGET, local_build=True)
    ihp.compile_verified(args.ihp_cache, archive, work, ["psp103.osdi"], target=TARGET)

    modules = models.ARM64_MODULES.copy()
    if args.r3:
        ihp.ensure_files(args.ihp_cache, r3.pins(), args.fetch)
        r3.compile_verified(args.ihp_cache, archive, work, target=TARGET)
        modules["r3_cmc.osdi"] = r3.ARM64
    pins = {name: models.compiled_digest(work/name, expected, args.local_build)
            for name, expected in modules.items()}
    args.output.mkdir()
    for name, pin in pins.items():
        (work/name).rename(args.output/name)
        print(f"{pin}  {name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("output", type=Path, help="new directory for the three modules")
    parser.add_argument("--sources", type=Path, default=Path("out/model-sources"),
                        help="directory with openvaf.tgz and Xyce/")
    parser.add_argument("--ihp-cache", type=Path, default=Path("out/sg13-source"),
                        help="directory with the pinned IHP PDK inputs")
    parser.add_argument("--fetch", action="store_true", help="download missing verified inputs")
    parser.add_argument("--r3", action="store_true", help="also build the SG13G2 R3_CMC resistor module")
    parser.add_argument("--local-build", action="store_true",
                        help="trust this toolchain and report host-specific output hashes")
    args = parser.parse_args()
    models.require_compiler("copy the resulting modules to the ARM64 machine")
    if args.output.exists() or args.output.is_symlink():
        parser.error("choose a new output directory")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as work:
        cross(args, Path(work).resolve())


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.SubprocessError) as exc:
        sys.exit(f"ARM64 model build failed. {exc}")
