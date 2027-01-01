#!/usr/bin/env python3
"""Cross-compile one Windows x64 OSDI module on Linux x86-64."""
import argparse
from hashlib import sha256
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

TARGET = ("--target", "x86_64-pc-windows-gnu")


def cross(args, work):
    # The pinned OpenVAF invokes "ld" even when targeting Windows. Let
    # MinGW link its Windows CRT and import libraries, scoped to this build.
    if not shutil.which("x86_64-w64-mingw32-gcc-posix"):
        raise ValueError("Install x86_64-w64-mingw32-gcc-posix on PATH.")
    # The PE linker embeds the output basename and uses it to pick the
    # image base. OpenVAF's temporary output includes its process ID.
    # Link under a stable name inside the private work directory.
    linker = work / "ld"
    linker.write_text("""#!/usr/bin/env python3
import os, subprocess, sys
args = sys.argv[1:]
i = args.index("-o") + 1
dest, args[i] = args[i], "device.osdi"
subprocess.run(["x86_64-w64-mingw32-gcc-posix", "-Wl,--no-insert-timestamp", *args], check=True)
os.replace(args[i], dest)
""")
    linker.chmod(0o700)
    archive = args.sources / "openvaf.tgz"
    pdk_module.ensure(archive, models.ARCHIVE, pdk_module.OPENVAF, args.fetch)
    artifact = work / "module.osdi"
    path = os.environ["PATH"]
    os.environ["PATH"] = str(work) + os.pathsep + path
    try:
        if args.va:
            subprocess.run([models.compiler(archive, work), *TARGET, "--target_cpu", "generic",
                            args.va.resolve(), "-o", artifact], cwd=work, check=True)
        elif args.model == "r3":
            ihp.ensure_files(args.ihp_cache, r3.pins(), args.fetch)
            r3.compile_verified(args.ihp_cache, archive, work, target=TARGET)
            artifact = work / "r3_cmc.osdi"
        elif args.model == "psp103":
            ihp.files(args.ihp_cache, args.fetch)
            ihp.compile_verified(args.ihp_cache, archive, work, ["psp103.osdi"], target=TARGET)
            artifact = work / "psp103.osdi"
        else:
            source = build if args.model == "cmg111" else build107
            pdk_module.xyce_sources(args.sources, source, args.fetch)
            if source is build:
                build.build(args.sources / "Xyce", models.compiler(archive, work), artifact, target=TARGET)
            else:
                build107.build(args.sources / "Xyce", archive, artifact, target=TARGET, local_build=True)
    finally:
        os.environ["PATH"] = path
    data = artifact.read_bytes()
    if not data.startswith(b"MZ"):
        raise ValueError("expected a Windows module")
    args.output.hardlink_to(artifact)
    print(f"{sha256(data).hexdigest()}  {args.output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("output", type=Path, help="new file, e.g. out/windows/bsimcmg.osdi")
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--model", choices=("cmg111", "cmg107", "psp103", "r3"))
    source.add_argument("--va", type=Path, help="trusted local Verilog-A source file")
    parser.add_argument("--sources", type=Path, default=Path("out/model-sources"))
    parser.add_argument("--ihp-cache", type=Path, default=Path("out/sg13-source"))
    parser.add_argument("--fetch", action="store_true", help="allow downloading missing pinned inputs")
    args = parser.parse_args()
    models.require_compiler("copy the resulting module to the target machine")
    if args.output.exists() or args.output.is_symlink():
        parser.error("choose a new output file")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        cross(args, Path(tmp).resolve())


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError) as e:
        raise SystemExit(f"Windows OSDI build failed: {e}")
