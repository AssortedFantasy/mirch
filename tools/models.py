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
# Rebuilt from the same pinned inputs by tools/osdi_arm64.py.
ARM64_MODULES = {
    "bsimcmg.osdi": "fa35ad51638a2f66dd19517b205e96d3332a746e57c8ea973cadac3b144c6070",
    "bsimcmg_107.osdi": "d528db7a2dbe9c26f642be92cd6bec9bee27a4bed1a5cf98cc74bff6977e2c53",
    "psp103.osdi": "2daf10a9f0cb1ad9bcaec8fe10e36ea273cf7a1018333f7b5a030726c880f0f5",
}
# Rebuilt with tools/osdi_windows.py on Ubuntu 24.04, MinGW GCC 13 POSIX.
WINDOWS_X64_MODULES = {
    "asap7": "653e1fec1165ff0195d1a3f0a7db8ddce5b87e03c9c8a26e8e67fb5573ac34a4",
    "sg13g2": "971cbeed656169016ad4623237df27f7ccb11e5c69f4e696dec57af11dcfaa5d",
}
WINDOWS_X64 = platform.system() == "Windows" and platform.machine().lower() in ("amd64", "x86_64")
LINUX_ARM64 = platform.system() == "Linux" and platform.machine() in ("aarch64", "arm64")
APPLE_SILICON = platform.system() == "Darwin" and platform.machine() in ("arm64", "aarch64")
MAKE = "gmake" if APPLE_SILICON else "make"
GENERIC_CMG = (ARM64_MODULES["bsimcmg.osdi"] if LINUX_ARM64 else
               "e4f510cc290b127e0ee7b8ed2b55106bc74d163cceb729f7854d6ac623b7540b")
RELEASE = "openvaf-r-v24.0.3mob-linux-x86_64"

# Only the device translation units and their in-process host share this ABI.
# They use GNU C11 and libc. There are no ngspice simulator feature switches.
if APPLE_SILICON:
    HOST_GUARD = """#if !defined(__APPLE__) || !defined(__aarch64__) || !__STDC_HOSTED__
#error "The standalone Apple Silicon BSIM4 build needs a hosted ARM64 macOS C compiler."
#endif
"""
else:
    HOST_GUARD = """#if !defined(__linux__) || !__STDC_HOSTED__
#error "The standalone BSIM4 build needs a hosted Linux C compiler."
#endif
"""
HOST = HOST_GUARD + """#define PACKAGE_VERSION "47"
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


def file_digest(path):
    digest = sha256()
    with path.open("rb") as file:
        while block := file.read(1024 * 1024):
            digest.update(block)
    return digest.hexdigest()


def checked(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"checksum mismatch for {path}. Expected SHA256 {digest}")
    return data


def digest_arg(value):
    # Pins can become compiler definitions. Never pass arbitrary strings to make.
    if len(value) != 64 or any(c not in "0123456789abcdefABCDEF" for c in value):
        raise argparse.ArgumentTypeError("expected a 64-digit hexadecimal SHA-256")
    return value.lower()


def native_module(path, digest):
    data = checked(path, digest)
    # Catch a trusted library for the wrong machine before rebuilding or loading.
    if WINDOWS_X64:
        pe = int.from_bytes(data[60:64], "little")
        # DOS header, PE signature, AMD64 COFF, DLL flag and PE32+.
        if (data[:2] != b"MZ" or pe < 64 or pe + 26 > len(data)
                or data[pe:pe+6] != b"PE\0\0\x64\x86"
                or not data[pe+23] & 0x20 or data[pe+24:pe+26] != b"\x0b\x02"):
            raise ValueError(f"Expected a Windows x64 shared library at {path}")
        return data
    machine = {"x86_64": 62, "aarch64": 183, "arm64": 183}.get(platform.machine())
    if platform.system() != "Linux" or not machine:
        raise ValueError("Precompiled module setup supports Linux x86-64, Linux ARM64 and Windows x64.")
    if (len(data) < 64 or data[:6] != b"\x7fELF\x02\x01" or
            int.from_bytes(data[16:18], "little") != 3 or
            int.from_bytes(data[18:20], "little") != machine):
        raise ValueError(f"Expected a Linux {platform.machine()} shared library at {path}")
    return data


def require_compiler(alternative):
    if WINDOWS_X64:
        raise ValueError("Compile with tools/osdi_windows.py on Linux x86-64, then "
                         "use pdk init --module FILE with the Windows build.")
    if platform.system() != "Linux" or platform.machine() != "x86_64":
        raise ValueError("The pinned OpenVAF compiler runs on Linux x86-64. "
                         f"For Linux ARM64 use tools/osdi_arm64.py on x86-64, then {alternative}.")


def bsim_sources(ng, work=None, *, windows=False):
    dirs = [ng / "src/include"] + [ng / "src/spicelib/devices" / ("bsim4"+suffix)
                                   for suffix in ("", "v5", "v6", "v7")]
    digest = sha256()
    files = sorted(p for d in dirs for p in d.rglob("*") if p.suffix in (".c", ".h") and p.is_file())
    for path in files:
        name, data = path.relative_to(ng), path.read_bytes()
        digest.update(str(name).encode() + b"\0" + sha256(data).digest())
        if work is not None:
            target = work / "ng/src" / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(data)
    if digest.hexdigest() != BSIM_SOURCE:
        raise ValueError(f"expected unmodified ngspice 47 headers and BSIM4 sources in {ng} "
                         f"at {NG_VERSION}. Supply --sources DIR or pass --fetch. See docs/models.md.")
    if work is None:
        return
    config = work / "ng/build/src/include/ngspice/config.h"
    config.parent.mkdir(parents=True, exist_ok=True)
    guard = """#if !defined(__MINGW64__) || !__STDC_HOSTED__
#error "The Windows BSIM4 build needs a hosted x64 MinGW C compiler."
#endif
"""
    config.write_text(guard + HOST.removeprefix(HOST_GUARD) if windows else HOST)


def compiler(path, work):
    if not path.is_file():
        raise ValueError(f"missing OpenVAF release {path}. Give --openvaf PATH to the "
                         "v24.0.3mob archive or executable, or --osdi PATH to a pinned model.")
    if path.stat().st_size > 120_000_000:
        raise ValueError(f"unexpected OpenVAF file size for {path}")
    data = path.read_bytes()
    digest = sha256(data).hexdigest()
    binary = work / "openvaf-r"
    if digest == OPENVAF:
        # Execute the snapshot we checked even if the supplied path changes.
        binary.write_bytes(data)
        binary.chmod(0o700)
        return binary.resolve()
    if digest != ARCHIVE:
        raise ValueError(f"wrong OpenVAF release at {path}. Expected {RELEASE}.tar.gz "
                         f"with SHA256 {ARCHIVE}")
    # Extract only the compiler by its known name. Verify the payload before execution.
    with tarfile.open(path, "r:gz") as tar:
        with tar.extractfile(f"{RELEASE}/bin/openvaf-r") as stream, binary.open("wb") as out:
            shutil.copyfileobj(stream, out)
    checked(binary, OPENVAF)
    binary.chmod(0o700)
    return binary


def compiled_digest(path, expected, local_build):
    """Allow a host-specific digest only for output fresh from the verified compiler."""
    actual = file_digest(path)
    if actual != expected and not local_build:
        raise ValueError(f"checksum mismatch for {path}. Expected SHA256 {expected}, got {actual}. "
                         "To pin a fresh build on a trusted host, add --local-build.")
    return actual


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
    cmd = [MAKE, "-s", "-C", ROOT, f"-j{args.jobs}", target]
    if args.family != "cmg":
        cmd.append("NGBUILD=out/models/ng")
    if args.family != "bsim4":
        cmd += ["NGSOURCE=out/models/ng", f"CMG_SHA256={args.cmg_sha256}"]
    if args.rebuild and target != "out/mirch":
        cmd.append("-B")
    return cmd


def activate(args, family, kit):
    # Use the same dependency graph as the next offline make. An old kit
    # executable never becomes the backend of an edited checkout.
    target = KITS / "active"
    with tempfile.TemporaryDirectory(dir=KITS, prefix="activate-") as tmp:
        work = Path(tmp)
        selection = work / "active"
        selection.write_text(family + "\n")
        # Preserve the active module until the new kit passes its smoke test
        # and the public link succeeds. The build pin lives with compiler
        # settings, never in a portable snapshot or its manifest.
        if family != "bsim4":
            library = work / "bsimcmg.osdi"
            library.write_bytes(checked(kit/library.name, args.cmg_sha256))
            pin = work / ".cmg-sha256"
            pin.write_text(args.cmg_sha256 + "\n")
        command(work, f"Updating {PUBLIC} ({family})",
                [*make(args, "out/mirch"), f"ACTIVE={family}"])
        if family != "bsim4":
            library.replace(KITS / "ng" / library.name)
            pin.replace(PUBLIC.parent / pin.name)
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


def prepared(ng, family, *, check_module=True):
    """Check the exact build inputs, including a possibly interrupted copy."""
    try:
        if family != "osdi":
            bsim_sources(ng/"src")
            if (ng/"build/src/include/ngspice/config.h").read_bytes() != HOST.encode():
                return False
        if family != "bsim4":
            checked(ng/"src/osdi/osdi.h", OSDI_HEADER)
            if check_module:
                checked(ng/"bsimcmg.osdi", GENERIC_CMG)
        return True
    except (OSError, ValueError):
        return False


def portable_ready(kit, family):
    # The manifest is published last. An interrupted replacement can leave
    # a mix of generations behind even when both the launcher and deck exist.
    meta = kit/"manifest.json"
    example = "buffer.cir" if family == "models" else "inverter.cir"
    if not meta.is_file() and not (kit/"mirch").exists() and not (kit/example).exists():
        return False
    required = {"mirch", "bin/solver", example}
    if family == "models":
        required.update({"buffer.mi", "cards/buffer.cir"})
    if family != "bsim4":
        required.add("bsimcmg.osdi")
    try:
        artifacts = json.loads(meta.read_text())["artifacts"]
        if not isinstance(artifacts, dict) or not required <= artifacts.keys():
            raise ValueError("missing artifact list")
        complete = True
        for name, digest in artifacts.items():
            path = kit/name
            if Path(name).is_absolute() or ".." in Path(name).parts:
                raise ValueError("invalid artifact name")
            if not path.is_file():
                complete = False
            elif file_digest(path) != digest:
                raise ValueError(f"changed file {name}")
        if family != "bsim4" and artifacts["bsimcmg.osdi"] != GENERIC_CMG:
            return False  # A local build must be requested explicitly.
        return complete and all(os.access(kit/name, os.X_OK) for name in ("mirch", "bin/solver"))
    except (OSError, ValueError, KeyError, TypeError) as e:
        raise ValueError(f"Incomplete or changed portable example in {kit} ({e}). "
                         "Save any edits and repeat with --rebuild.") from e


def local_module(kit):
    # The public installation and portable kits have independent copies.
    # Never let a damaged copy hide a verified one in another location.
    for directory in (KITS/"ng", kit, KITS, KITS/"cmg"):
        path = directory/"bsimcmg.osdi"
        if path.is_file() and file_digest(path) == GENERIC_CMG:
            return path
    return None


def host_tools(stage):
    """Install the CLI helpers and their offline process adapters."""
    (stage / "tools").mkdir()
    for name in ("__init__.py", "cli_errors.py", "decision.py", "decision_cli.py", "pdk.py", "pdk_module.py",
                 "pdk_cells.py", "pdk_local.py", "models.py", "import.py", "step.py",
                 "plot.py", "plot.html", "trace_input.py", "fit_channel.py", "spef.py"):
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
                 "bench/__init__.py", "bench/gf180/gf180.py", "bench/gf180/passives.py",
                 "bench/asap7/cards.py",
                 "bench/asap7/cdl.py", "bench/asap7/files.sha256",
                 "bench/academic/convert.py", "bench/academic/files.sha256",
                 "bench/ihp/build.py", "bench/ihp/sg13.py", "bench/ihp/analog.py", "bench/ihp/r3.py",
                 "bench/ihp/detector.mi", "bench/ihp/divider.mi",
                 "bench/pdk/sky130.py", "bench/pdk/skyhd.py", "bench/pdk/files.sha256",
                 "bench/pdk/skyfamily.py", "bench/pdk/skyanalog.py", "bench/pdk/settle.mi",
                 "bench/pdk/skyfamily.sha256"):
        (stage/name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT/name, stage/name)


def install(args, kit, family):
    cmg = args.family != "bsim4"
    tools = [MAKE, "g++", "cc", "ar"]
    if APPLE_SILICON:
        tools = [MAKE, os.environ.get("CXX", "g++-15"), os.environ.get("CC", "gcc-15"), "ar"]
    missing = [tool for tool in tools if not shutil.which(tool)]
    if missing:
        raise ValueError("Install a C++20 build toolchain and GNU make. Missing " + ", ".join(missing))
    offline_default = not args.sources and not args.fetch
    if offline_default and cmg and not args.osdi and not args.openvaf and not args.local_build:
        args.osdi = local_module(kit)
    args.sources = source_directory(args).resolve()
    # Resolve missing explicit inputs before reporting a compiler mismatch,
    # but never download a compiler we cannot execute.
    if cmg and not args.osdi and (args.fetch or offline_default or (args.sources/"ngspice").is_dir()):
        require_compiler("pass --osdi bsimcmg.osdi or select bsim4 alone")
    if args.fetch:
        fetch_inputs(args.sources, cmg, args.openvaf, args.osdi)
    ng = args.sources / "ngspice"
    # A previous --sources tree can be gone. The prepared adapter keeps
    # its BSIM4 source root a level below the OSDI header's source root.
    cache = KITS/"ng"
    cached = (offline_default and not ng.is_dir()
              and (not cmg or (cache/"src/osdi/osdi.h").is_file())
              and (family == "osdi" or (cache/"src/src/include").is_dir()))
    if cached:
        ng = cache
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
                library.write_bytes(native_module(args.osdi, args.cmg_sha256))
            else:
                xyce = args.sources / "Xyce"
                if not xyce.is_dir():
                    raise ValueError(f"missing {xyce}. Supply Xyce 7.10.0 sources, --osdi PATH or --fetch.")
                exe = compiler(args.openvaf or args.sources/"openvaf.tgz", work)
                command(work,"Compiling BSIM-CMG 111.2.1",
                        [sys.executable, ROOT/"models/osdi/build.py", xyce, exe, library])
                args.cmg_sha256 = compiled_digest(library, GENERIC_CMG, args.local_build)
                if args.local_build:
                    print(f"Pinning locally compiled CMG 111 SHA256 {args.cmg_sha256}", file=sys.stderr)
        if args.family != "cmg":
            bsim_sources(ng/"src" if cached else ng, work)
        prepare_inputs(work)
        if not prepared(cache, family, check_module=False):
            raise ValueError(f"Unexpected inputs remain in {cache}. Move that directory aside "
                             "and repeat with --sources DIR or --fetch.")
        command(work, f"Building Mirch with {args.family} using {args.jobs} jobs",
                [*make(args, family), f"ACTIVE={family}"])
        # All variants share the same relative layout. The compare
        # command resolves its host scripts relative to the executable.
        solver = "bin/solver"
        (stage / "bin").mkdir()
        host_tools(stage)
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
        # bin/solver verifies and loads the installed CMG module on demand.
        # The launcher must not inject a second binding before user options.
        runner.write_text('#!/bin/sh\nset -eu\nhere=${0%/*}\n'
                          f'if [ "$#" = 0 ]; then set -- "$here/{example}"; fi\n'
                          f'exec "$here/{solver}" "$@"\n')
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
                        artifacts={str(p.relative_to(stage)): file_digest(p)
                                   for p in stage.rglob("*") if p.is_file()})
        if args.family != "cmg":
            manifest["inputs_sha256"]["BSIM4"] = BSIM_SOURCE
        if cmg:
            manifest["inputs_sha256"]["OSDI header"] = OSDI_HEADER
            if args.osdi_sha256:
                manifest["cmg_build"] = "supplied"
            else:
                manifest["xyce_commit"] = "a592a42ae7472151d1c8e3bca0ca62d27476f2f3"
                manifest["openvaf_sha256"] = OPENVAF
            if args.local_build:
                manifest["cmg_build"] = "local"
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
    parser.add_argument("--osdi-sha256", type=digest_arg, metavar="HASH",
                        help="expected SHA-256 from a trusted builder for the supplied CMG 111 module")
    parser.add_argument("--local-build", action="store_true",
                        help="compile verified CMG inputs on this trusted host and pin the resulting bytes")
    parser.add_argument("-j","--jobs", type=int, default=min(4, os.cpu_count() or 1))
    parser.add_argument("--rebuild", action="store_true", help="replace the local kit after testing")
    parser.add_argument("--deck", type=Path, help="run a deck instead of the example, or - for stdin")
    parser.add_argument("--experiment", help="select a named experiment in a checked deck")
    parser.add_argument("--inspect", action="store_true", help="show the selected model and geometry")
    args = parser.parse_intermixed_args()
    args.family = args.inputs.pop(0) if args.inputs and args.inputs[0] in ("bsim4", "cmg") else "models"
    args.overrides = args.inputs
    if args.experiment is not None and (not args.deck or not args.experiment):
        parser.error("--experiment NAME requires a name and --deck FILE")
    if args.family == "bsim4" and (args.openvaf or args.osdi or args.local_build):
        parser.error("--openvaf, --osdi and --local-build require a build with CMG")
    if args.local_build and args.osdi:
        parser.error("--local-build requires compilation and excludes --osdi")
    if args.osdi_sha256 and not args.osdi:
        parser.error("--osdi-sha256 requires --osdi FILE")
    args.cmg_sha256 = args.osdi_sha256 or GENERIC_CMG
    if args.jobs < 1 or any("=" not in s or s.startswith("-") for s in args.overrides):
        parser.error("supply positive jobs and overrides in NAME=VALUE form")
    if APPLE_SILICON and args.family != "bsim4":
        raise ValueError("OSDI and CMG setup requires Linux. For Apple Silicon use "
                         "python3 tools/models.py bsim4 --fetch or supply --sources DIR.")
    if platform.system() != "Linux" and not APPLE_SILICON:
        raise ValueError("Model setup supports Linux and BSIM4 on Apple Silicon.")
    combined = args.family == "models"
    kit = KITS if combined else KITS / args.family
    family = "osdi" if args.family == "cmg" else args.family
    example = "buffer.cir" if combined else "inverter.cir"
    if args.osdi:
        native_module(args.osdi, args.cmg_sha256)
    if (args.rebuild or not portable_ready(kit, family) or args.local_build
            or args.osdi_sha256 or not prepared(KITS/"ng", family)):
        install(args, kit, family)
    elif args.openvaf or args.osdi or args.sources or args.fetch:
        print(f"Using {kit}. Pass --rebuild to use the supplied build inputs.", file=sys.stderr)
    activate(args, family, kit)
    flags = ["--inspect"] if args.inspect else []
    if args.experiment is not None:
        flags += ["--mi", "--experiment", args.experiment]
    deck = args.deck or kit/example
    if deck != Path("-"):
        deck = deck.absolute()
    return subprocess.run([PUBLIC, *flags, deck, *args.overrides]).returncode


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, KeyError, OSError, tarfile.TarError, subprocess.SubprocessError) as e:
        sys.exit(f"Model setup failed. {e}")
