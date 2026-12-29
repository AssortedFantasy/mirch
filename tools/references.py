#!/usr/bin/env python3
"""Build the optional ngspice 47 comparison engine. Only --fetch downloads sources."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shlex
import shutil
import subprocess
import sys
import tempfile

if __package__:
    from . import models
else:
    import models


ROOT = models.ROOT
NAME = "ngspice-47"
# GCC on AArch64 uses a 64-bit ABI by default and has no x86 -m64 option.
ABI = "" if models.LINUX_ARM64 else "-m64 "
FLAGS = ["--without-x", "--without-fftw3", "--enable-klu", "--enable-xspice",
         "--enable-osdi", "CC=gcc", f"CFLAGS={ABI}-O2", f"LDFLAGS={ABI}-s"]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(prefix):
    exe = prefix / "bin" / NAME
    manifest = prefix / NAME / "build.json"
    if not manifest.is_file():
        raise ValueError(f"missing {manifest}. Run install first. See docs/references.md.")
    record = json.loads(manifest.read_text())
    if not isinstance(record, dict):
        raise ValueError(f"expected a JSON object in {manifest}")
    for field, expected in [("commit", models.NG_VERSION), ("flags", FLAGS)]:
        if record.get(field) != expected:
            raise ValueError(f"{manifest} has unexpected {field}. Expected {expected}.")
    if record.get("sha256") != digest(exe):
        raise ValueError(f"{exe} does not match the recorded SHA-256")
    # Reuse the benchmark's KLU check and independent current, voltage and timing oracles.
    with tempfile.TemporaryDirectory() as tmp:
        command = [sys.executable, str(ROOT / "bench/rc/run.py"), "--refs", str(exe.parent),
                   "--engines", "ngspice", "--paths", "cold", "split"]
        result = subprocess.run([*command, "--output", Path(tmp) / "rc.jsonl"],
                                stderr=subprocess.PIPE, text=True)
        if result.returncode:
            lines = result.stderr.strip().splitlines()
            cause = next((s for s in lines if s.startswith("ValueError:")), result.stderr)
            raise ValueError(f"ngspice RC check failed. {cause}\n"
                             f"Replay with python3 tools/references.py verify --prefix {shlex.quote(str(prefix))}")


def install(prefix, args):
    if not re.fullmatch(r"[-a-zA-Z0-9_./]+", str(prefix)):
        raise ValueError("choose a simple --prefix without spaces or shell metacharacters")
    dest = prefix / NAME
    exe = prefix / "bin" / NAME
    if any(os.path.lexists(p) for p in (dest, exe)):
        raise ValueError(f"installation already exists in {prefix}. Use verify or a fresh --prefix.")
    if platform.system() != "Linux" or not (models.LINUX_ARM64 or platform.machine() == "x86_64"):
        raise ValueError("this reference build targets Linux x86-64 and ARM64")
    tools = ["git", "tar", "gcc", "make", "autoconf", "automake", "libtoolize", "bison", "flex"]
    missing = [tool for tool in tools if not shutil.which(tool)]
    if missing:
        raise ValueError(f"missing {', '.join(missing)}. See docs/references.md.")
    if args.fetch:
        models.fetch_inputs(args.sources, cmg=False, openvaf=None, osdi=None)
    source = args.sources / "ngspice"
    if not (source / ".git").exists():
        raise ValueError(f"expected a Git checkout at {source}. Use --fetch or --sources DIR.")
    git = ["git", "--no-replace-objects", "-C", source]
    commit = subprocess.check_output([*git, "rev-parse", "HEAD"], text=True).strip()
    if commit != models.NG_VERSION:
        raise ValueError(f"{source} at {commit}. Expected {models.NG_VERSION}.")

    exe.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=prefix) as tmp:
        work = Path(tmp)
        src, build, stage = work / "src", work / "build", work / "stage"
        src.mkdir()
        build.mkdir()
        # The same checkout can supply Mirch's BSIM4 sources. Leave it untouched.
        archive = work / "src.tar"
        subprocess.run([*git, "archive", "-o", archive, commit], check=True)
        subprocess.run(["tar", "-xf", archive, "-C", src], check=True)
        archive.unlink()
        with tempfile.NamedTemporaryFile(dir=prefix, prefix=NAME + "-", suffix=".log", delete=False) as log:
            print(f"Building {NAME}. Log at {log.name}", file=sys.stderr)
            commands = [(src, ["./autogen.sh"]),
                        (build, ["../src/configure", f"--prefix={dest}", *FLAGS]),
                        (build, ["make", f"-j{args.jobs}"]),
                        (build, ["make", "install", f"DESTDIR={stage}"])]
            for cwd, cmd in commands:
                result = subprocess.run(cmd, cwd=cwd, env=dict(os.environ, LC_ALL="C"),
                                        stdout=log, stderr=subprocess.STDOUT)
                if result.returncode:
                    raise ValueError(f"{' '.join(cmd)} failed. See {log.name}")
        tree = stage / dest.relative_to("/")
        binary = tree / "bin/ngspice"
        record = dict(commit=commit, flags=FLAGS, sha256=digest(binary),
                      compiler=subprocess.check_output(["gcc", "--version"], text=True).splitlines()[0],
                      version=subprocess.check_output([binary, "-v"], text=True).strip())
        (tree / "build.json").write_text(json.dumps(record, indent=2) + "\n")
        tree.rename(dest)
        exe.symlink_to(f"../{NAME}/bin/ngspice")
    verify(prefix)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    commands = parser.add_subparsers(dest="command", required=True)
    build = commands.add_parser("install", help="build from a pinned Git checkout, then verify",
                                allow_abbrev=False)
    inputs = build.add_mutually_exclusive_group()
    inputs.add_argument("--fetch", action="store_true", help="fetch into out/model-sources if missing")
    inputs.add_argument("--sources", type=Path, default=ROOT / "out/model-sources",
                        help="directory containing the ngspice/ Git checkout")
    build.add_argument("-j", "--jobs", type=int, default=4)
    check = commands.add_parser("verify", help="check the recipe, binary digest and RC response",
                                allow_abbrev=False)
    for command in (build, check):
        command.add_argument("--prefix", type=Path, default=ROOT / "out/references",
                             help="installation directory (default out/references)")
    args = parser.parse_args()
    try:
        prefix = args.prefix.resolve()
        if args.command == "install":
            if args.jobs < 1:
                parser.error("--jobs must be positive")
            install(prefix, args)
        else:
            verify(prefix)
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        parser.exit(1, f"references: {exc}\n")


if __name__ == "__main__":
    main()
