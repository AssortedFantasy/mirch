#!/usr/bin/env python3
"""Enable models in out/mirch and run an example. Only --fetch downloads missing inputs."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tarfile
import tempfile

ROOT = Path(__file__).resolve().parents[1]
KITS = ROOT / "out/models"
PUBLIC = ROOT / "out/mirch"
NG_VERSION = "a80f6e3e95d51534905b1f23410a951802666656"
BSIM_SOURCE = "eb5b5f9917059434906085f2e78ee2b9367d9a52971c1cc26cc9f13efceeb0a0"
OSDI_HEADER = "7854f1653a951b175381efb6bee9af4998f21ef022c4aafcb1d3840a6035f838"
ARCHIVE = "4567e391cbfb5b133a88106f412cb8c296074ed3d68e9a2e29469e064a91ac8f"
OPENVAF = "360a7662833ba171966e84e936d4f0254815b5f9caf4ab3fde94789a0bf01a01"
GENERIC_CMG = "e4f510cc290b127e0ee7b8ed2b55106bc74d163cceb729f7854d6ac623b7540b"
RELEASE = "openvaf-r-v24.0.3mob-linux-x86_64"

# Only the device translation units and their in-process host share this ABI.
# They use GNU C11 and libc. There are no ngspice simulator feature switches.
HOST = """#if !defined(__linux__) || !__STDC_HOSTED__
#error "The standalone BSIM4 build needs a hosted Linux C compiler."
#endif
#define PACKAGE_VERSION "47"
#define STDC_HEADERS 1
#define HAVE_LIMITS_H 1
#define HAVE_FLOAT_H 1
#define HAVE_STRINGS_H 1
#define HAVE_CTYPE_H 1
#define HAVE_SYS_TYPES_H 1
#define HAVE_STDBOOL_H 1
#define HAVE_STDINT_H 1
#define HAVE_UNISTD_H 1
#define HAVE_DECL_ISNAN 1
#define HAVE_DECL_ISINF 1
#define HAVE_ASINH 1
#define HAVE_ACOSH 1
#define HAVE_ATANH 1
#define HAVE_ERFC 1
#define HAVE_STRDUP 1
#define HAVE_SNPRINTF 1
#define HAVE_STDLIB_H 1
#define HAVE_STRING_H 1
#define HAVE__BOOL 1
"""


def checked(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"checksum mismatch for {path}. Expected SHA256 {digest}")
    return data


def bsim_sources(ng, work):
    dirs = [ng / "src/include"] + [ng / "src/spicelib/devices" / ("bsim4"+suffix)
                                   for suffix in ("", "v5", "v6", "v7")]
    digest = sha256()
    files = sorted(p for d in dirs for p in d.rglob("*") if p.suffix in (".c", ".h") and p.is_file())
    for path in files:
        name, data = path.relative_to(ng), path.read_bytes()
        digest.update(str(name).encode() + b"\0" + sha256(data).digest())
        target = work / "ng/src" / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
    if digest.hexdigest() != BSIM_SOURCE:
        raise ValueError(f"expected unmodified ngspice 47 headers and BSIM4 sources in {ng} "
                         f"at {NG_VERSION}. See docs/models.md for the source layout.")
    config = work / "ng/build/src/include/ngspice/config.h"
    config.parent.mkdir(parents=True)
    config.write_text(HOST)


def compiler(path, work):
    if not path.is_file():
        raise ValueError(f"missing OpenVAF release {path}. Give --openvaf PATH to the "
                         "v24.0.3mob archive or executable, or --osdi PATH to a pinned model.")
    if path.stat().st_size > 120_000_000:
        raise ValueError(f"unexpected OpenVAF file size for {path}")
    digest = sha256(path.read_bytes()).hexdigest()
    if digest == OPENVAF:
        return path.resolve()
    if digest != ARCHIVE:
        raise ValueError(f"wrong OpenVAF release at {path}. Expected {RELEASE}.tar.gz "
                         f"with SHA256 {ARCHIVE}")
    # Extract only the compiler by its known name. Verify the payload before execution.
    binary = work / "openvaf-r"
    with tarfile.open(path, "r:gz") as tar:
        with tar.extractfile(f"{RELEASE}/bin/openvaf-r") as stream, binary.open("wb") as out:
            shutil.copyfileobj(stream, out)
    checked(binary, OPENVAF)
    binary.chmod(0o700)
    return binary


def command(work, label, cmd):
    print(label, file=sys.stderr, flush=True)
    result = subprocess.run(cmd, cwd=work, text=True, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, errors="replace")
    if result.returncode:
        log = KITS / (work.name + ".log")
        log.write_text(result.stdout)
        raise ValueError(f"{label} failed. Log at {log}\n{result.stdout[-1000:]}")
    return result.stdout


def fetch_inputs(sources, cmg, openvaf, osdi):
    """Keep downloads separate from any existing user source tree."""
    sources.mkdir(parents=True, exist_ok=True)
    ng = sources/"ngspice"
    if not ng.exists():
        if not shutil.which("git"):
            raise ValueError("install Git for --fetch or supply a local --sources directory")
        print("Fetching ngspice 47", file=sys.stderr)
        with tempfile.TemporaryDirectory(dir=sources) as tmp:
            clone = Path(tmp)/"ngspice"
            url = "https://git.code.sf.net/p/ngspice/ngspice"
            subprocess.run(["git", "clone", "--quiet", "--depth", "1", "--no-checkout",
                            "--branch", "ngspice-47", url, clone], check=True, timeout=240)
            revision = subprocess.check_output(["git", "-C", clone, "rev-parse", "HEAD"], text=True)
            if revision.strip() != NG_VERSION:
                raise ValueError(f"ngspice-47 resolved to {revision.strip()}. Expected {NG_VERSION}")
            subprocess.run(["git", "-C", clone, "checkout", "--quiet", "--detach", NG_VERSION],
                           check=True, timeout=60)
            clone.rename(ng)
    if cmg and not osdi:
        # Import from this checkout even when invoked as tools/models.py.
        sys.path.insert(0, str(ROOT))
        from models.osdi import build
        from tools import pdk_module
        print("Checking BSIM-CMG 111 sources", file=sys.stderr)
        pdk_module.xyce_sources(sources, build, True)
        if not openvaf:
            print("Checking OpenVAF Reloaded", file=sys.stderr)
            pdk_module.ensure(sources/"openvaf.tgz", ARCHIVE, pdk_module.OPENVAF, True)


def source_directory(args, root=ROOT):
    """Keep a download local and select one source tree for an offline build."""
    if args.sources is not None:
        return args.sources
    cache = root / "out/model-sources"
    if args.fetch:
        return cache
    required = ["ngspice"]
    if args.family != "bsim4" and not args.osdi:
        required.append("Xyce")
        if not args.openvaf:
            required.append("openvaf.tgz")

    def complete(directory):
        return all((directory / name).exists() for name in required)

    legacy = root.parent / "mirch-references"
    return cache if complete(cache) or not complete(legacy) else legacy


def make(args, target):
    cmd = ["make", "-s", "-C", ROOT, f"-j{args.jobs}", target]
    if args.family != "cmg":
        cmd.append("NGBUILD=out/models/ng")
    if args.family != "bsim4":
        cmd.append("NGSOURCE=out/models/ng")
    if args.rebuild and target != "out/mirch":
        cmd.append("-B")
    return cmd


def activate(args, family):
    # Use the same dependency graph as the next offline make. An old kit
    # executable never becomes the backend of an edited checkout.
    target = KITS / "active"
    with tempfile.TemporaryDirectory(dir=KITS, prefix="activate-") as tmp:
        work = Path(tmp)
        selection = work / "active"
        selection.write_text(family + "\n")
        command(work, f"Updating {PUBLIC} ({family})",
                [*make(args, "out/mirch"), f"ACTIVE={family}"])
        selection.replace(target)


def prepare_inputs(work):
    # Keep the two families independently usable. Only install files whose
    # bytes we validated. Unchanged headers retain their timestamps.
    for source in (work / "ng").rglob("*"):
        if source.is_file():
            target = KITS / source.relative_to(work)
            if not target.is_file() or target.read_bytes() != source.read_bytes():
                target.parent.mkdir(parents=True, exist_ok=True)
                source.replace(target)


def build_source(root):
    digest = sha256()
    for folder in ("src", "models/bsim4", "models/osdi", "models/mixed"):
        for path in sorted((root / folder).rglob("*")):
            if path.is_file() and path.suffix in (".cpp", ".hpp", ".c", ".h", ".sh", ".py"):
                digest.update(str(path.relative_to(root)).encode() + b"\0" + sha256(path.read_bytes()).digest())
    digest.update((root / "Makefile").read_bytes())
    return digest


def install(args, kit, family):
    cmg = args.family != "bsim4"
    if platform.system() != "Linux" or (cmg and platform.machine() != "x86_64"):
        raise ValueError("This build targets GNU/Linux. The pinned CMG compiler requires x86-64.")
    tools = ["make", "g++", "cc", "ar"]
    missing = [tool for tool in tools if not shutil.which(tool)]
    if missing:
        raise ValueError("Install a C++20 build toolchain and GNU make. Missing " + ", ".join(missing))
    if args.fetch:
        fetch_inputs(args.sources, cmg, args.openvaf, args.osdi)
    ng = args.sources / "ngspice"
    if not ng.is_dir():
        raise ValueError(f"missing {ng}. Supply --sources DIR containing ngspice/ at "
                         f"{NG_VERSION} or pass --fetch. See docs/models.md.")
    KITS.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=KITS, prefix=f"{args.family}-") as tmp:
        work = Path(tmp)
        source = build_source(ROOT)
        stage = work / "kit"
        stage.mkdir()
        if cmg:
            header = Path("src/osdi/osdi.h")
            (work / "ng" / header.parent).mkdir(parents=True)
            (work / "ng" / header).write_bytes(checked(ng/header, OSDI_HEADER))
            library = stage / "bsimcmg.osdi"
            if args.osdi:
                library.write_bytes(checked(args.osdi, GENERIC_CMG))
            else:
                xyce = args.sources / "Xyce"
                if not xyce.is_dir():
                    raise ValueError(f"missing {xyce}. Supply Xyce 7.10.0 sources, --osdi PATH or --fetch.")
                exe = compiler(args.openvaf or args.sources/"openvaf.tgz", work)
                command(work,"Compiling BSIM-CMG 111.2.1",
                        [sys.executable, ROOT/"models/osdi/build.py", xyce, exe, library])
                checked(library, GENERIC_CMG)
            shutil.copy2(library, work / "ng/bsimcmg.osdi")
        if args.family != "cmg":
            bsim_sources(ng, work)
        prepare_inputs(work)
        command(work, f"Building Mirch with {args.family} using {args.jobs} jobs",
                make(args, family))
        # All variants share the same relative layout. The compare
        # command resolves its host scripts relative to the executable.
        solver = "bin/solver"
        (stage / "bin").mkdir()
        (stage / "tools").mkdir()
        for name in ("__init__.py", "decision.py", "decision_cli.py", "pdk.py", "pdk_module.py",
                     "pdk_cells.py", "models.py", "import.py"):
            shutil.copy2(ROOT / "tools" / name, stage / "tools" / name)
        (stage / "tools/import_spice").mkdir()
        for module in (ROOT / "tools/import_spice").glob("*.py"):
            shutil.copy2(module, stage / "tools/import_spice")
        # The same explicit process adapters travel with the offline kit.
        # No downloaded PDK files or locally generated cards go into the kit.
        (stage / "python/mirch").mkdir(parents=True)
        for path in (ROOT / "python/mirch").glob("*.py"):
            shutil.copy2(path, stage / "python/mirch")
        for name in ("models/__init__.py", "models/osdi/build107.py",
                     "bench/__init__.py", "bench/gf180/gf180.py", "bench/asap7/cards.py",
                     "bench/asap7/cdl.py", "bench/asap7/files.sha256",
                     "bench/academic/convert.py", "bench/academic/files.sha256",
                     "bench/ihp/build.py", "bench/ihp/sg13.py",
                     "bench/pdk/sky130.py", "bench/pdk/skyhd.py", "bench/pdk/files.sha256",
                     "bench/pdk/skyfamily.py", "bench/pdk/skyfamily.sha256"):
            (stage/name).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(ROOT/name, stage/name)
        if family == "models":
            fixture = ROOT / "tests" / "mi_device"
            (stage / "cards").mkdir()
            for name in ("buffer.mi", "cards/buffer.cir"):
                shutil.copy2(fixture / name, stage / name)
        shutil.copy2(ROOT / f"out/mirch-{family}", stage / solver)
        example = "buffer.cir" if family == "models" else "inverter.cir"
        folder = "mixed" if family == "models" else family
        shutil.copy2(ROOT / "models" / folder / example, stage / example)
        runner = stage / "mirch"
        # A different module is an explicit caller choice. A deck cannot select it.
        plugin = ('if [ "$1" != --osdi ]; then set -- --osdi "$here/bsimcmg.osdi" "$@"; fi\n'
                  if cmg else '')
        runner.write_text('#!/bin/sh\nset -eu\nhere=${0%/*}\n'
                          f'if [ "$#" = 0 ]; then set -- "$here/{example}"; fi\n'
                          f'{plugin}exec "$here/{solver}" "$@"\n')
        runner.chmod(0o755)
        record = json.loads(command(work, f"Checking {example}", [runner]))
        expected = {
            "models": {"driver_fall": 192.821, "output_rise": 220.876,
                       "driver_rise": 561.719, "output_fall": 598.696},
            "cmg": {"fall_time": 114.437, "rise_time": 421.186},
            "bsim4": {"fall_time": 575.047, "rise_time": 2118.625},
        }
        for crossing, ps in expected[args.family].items():
            value = record["results"][crossing]
            if record["status"] != "ok" or value["unit"] != "s" or not abs(value["value"]*1e12-ps) < 0.1:
                raise ValueError(f"{crossing} outside smoke-test range around {ps} ps")
        # Refuse to publish a portable kit if the checkout changed during
        # compilation. Host scripts come from the staged copies themselves.
        if source.digest() != build_source(ROOT).digest():
            raise ValueError("Solver sources changed during setup. Repeat with --rebuild.")
        for folder in ("tools", "bench", "python"):
            for path in sorted((stage / folder).rglob("*")):
                if path.is_file():
                    source.update(str(path.relative_to(stage)).encode() + b"\0" + sha256(path.read_bytes()).digest())
        manifest = dict(mirch_source_sha256=source.hexdigest(), ngspice_commit=NG_VERSION,
                        inputs_sha256={},
                        artifacts={str(p.relative_to(stage)): sha256(p.read_bytes()).hexdigest()
                                   for p in stage.rglob("*") if p.is_file()})
        if args.family != "cmg":
            manifest["inputs_sha256"]["BSIM4"] = BSIM_SOURCE
        if cmg:
            manifest["inputs_sha256"]["OSDI header"] = OSDI_HEADER
            manifest["xyce_commit"] = "a592a42ae7472151d1c8e3bca0ca62d27476f2f3"
            manifest["openvaf_sha256"] = OPENVAF
        kit.mkdir(exist_ok=True)
        for name in manifest["artifacts"]:
            target = kit / name
            target.parent.mkdir(parents=True, exist_ok=True)
            (stage / name).replace(target)
        meta = stage / "manifest.json"
        meta.write_text(json.dumps(manifest, sort_keys=True, indent=2) + "\n")
        meta.replace(kit/meta.name)
        print(f"Portable example saved in {kit}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("inputs", nargs="*", metavar="[bsim4|cmg] [NAME=VALUE]",
                        help="default links both families. Name one for a smaller build.")
    inputs = parser.add_mutually_exclusive_group()
    inputs.add_argument("--sources", type=Path,
                        help="directory containing pinned ngspice/ and, for CMG, Xyce/ sources")
    inputs.add_argument("--fetch", action="store_true",
                        help="fetch missing pinned build inputs into out/model-sources")
    compiler_input = parser.add_mutually_exclusive_group()
    compiler_input.add_argument("--openvaf", type=Path, help="pinned compiler archive or executable")
    compiler_input.add_argument("--osdi", type=Path, help="pinned precompiled CMG 111.2.1 library")
    parser.add_argument("-j","--jobs", type=int, default=min(4, os.cpu_count() or 1))
    parser.add_argument("--rebuild", action="store_true", help="replace the local kit after testing")
    parser.add_argument("--deck", type=Path, help="run this deck instead of the example")
    parser.add_argument("--inspect", action="store_true", help="show the selected model and geometry")
    args = parser.parse_intermixed_args()
    args.family = args.inputs.pop(0) if args.inputs and args.inputs[0] in ("bsim4", "cmg") else "models"
    args.overrides = args.inputs
    if args.family == "bsim4" and (args.openvaf or args.osdi):
        parser.error("--openvaf and --osdi require a build with CMG")
    if args.jobs < 1 or any("=" not in s or s.startswith("-") for s in args.overrides):
        parser.error("supply positive jobs and overrides in NAME=VALUE form")
    combined = args.family == "models"
    kit = KITS if combined else KITS / args.family
    family = "osdi" if args.family == "cmg" else args.family
    prepared = KITS / "ng"
    example = "buffer.cir" if combined else "inverter.cir"
    ready = (kit/example).is_file() and (kit/"mirch").is_file()
    if family != "osdi":
        ready &= (prepared/"build/src/include/ngspice/config.h").is_file()
    if family != "bsim4":
        ready &= (prepared/"src/osdi/osdi.h").is_file() and (prepared/"bsimcmg.osdi").is_file()
    if args.rebuild or not ready:
        # An older portable installation may already have verified CMG.
        if (not args.sources and not args.fetch and not args.openvaf and not args.osdi
                and family != "bsim4" and (kit/"bsimcmg.osdi").is_file()):
            args.osdi = kit/"bsimcmg.osdi"
        args.sources = source_directory(args).resolve()
        install(args, kit, family)
    elif args.openvaf or args.osdi or args.sources or args.fetch:
        print(f"Using {kit}. Pass --rebuild to use the supplied build inputs.", file=sys.stderr)
    activate(args, family)
    flags = ["--inspect"] if args.inspect else []
    deck = args.deck.absolute() if args.deck else kit/example
    return subprocess.run([PUBLIC, *flags, deck, *args.overrides]).returncode


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, KeyError, OSError, tarfile.TarError, subprocess.SubprocessError) as e:
        sys.exit(f"Model setup failed. {e}")
