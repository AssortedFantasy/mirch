"""Run focused Mirch checks. Use make check for integration."""

import argparse
import ast
from dataclasses import dataclass
import difflib
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile
import textwrap
import time

ROOT = Path(__file__).resolve().parents[1]
MIRCH = "out/mirch"


@dataclass(frozen=True)
class Check:
    command: tuple[str, ...]
    build: tuple[str, ...] = ()
    source: str = ""


def catalog():
    """Follow the two Makefile discovery rules. Keep exceptions visible."""
    checks = {}

    def unit(name, path):
        target = f"out/check-{name}"
        checks[f"unit/{name}"] = Check((target,), (target,), path)

    def script(name, path, *args, build=()):
        checks[name] = Check((sys.executable, path, *args), build, path)

    for path in sorted(ROOT.glob("tests/*/check.cpp")):
        unit(path.parent.name, str(path.relative_to(ROOT)))
    unit("linear", "tests/linear/test.cpp")
    unit("mesh", "tests/linear/mesh.cpp")

    for path in sorted(ROOT.glob("tests/*/check.py")):
        script("cli/" + path.parent.name, str(path.relative_to(ROOT)), MIRCH, build=(MIRCH,))
    # CLI_EXTRA is a whitespace-separated list of scripts invoked with out/mirch.
    makefile = (ROOT / "Makefile").read_text().replace("\\\n", " ")
    extras = re.search(r"^CLI_EXTRA[ \t]*:=(.*)$", makefile, re.MULTILINE)
    if extras:
        for path in extras[1].split():
            name = Path(path).relative_to("tests").with_suffix("")
            script(f"cli/{name}", path, MIRCH, build=(MIRCH,))

    # Read GROUPS without importing any test code during discovery.
    smoke = "tests/check.py"
    script("smoke", smoke, MIRCH, build=(MIRCH,))
    try:
        nodes = ast.parse((ROOT / smoke).read_bytes(), smoke).body
    except (OSError, SyntaxError):
        nodes = ()  # The smoke command itself will diagnose a missing or broken driver.
    for node in nodes:
        match node:
            case ast.Assign(targets=[ast.Name(id="GROUPS")], value=ast.Tuple(elts=items)):
                for fn in items:
                    if isinstance(fn, ast.Name):
                        script("smoke/" + fn.id, smoke, MIRCH, fn.id, build=(MIRCH,))

    for name in ("analog", "digital"):
        script("gradients/" + name, f"tests/gradients/{name}.py", build=(MIRCH, "out/sensitivity"))
    for name in ("channel", "cascade", "periodic"):
        script("lab/" + name, f"lab/{name}/check.py")
    for name, binary in (("corner", "out/corner"), ("observability", MIRCH)):
        script("lab/" + name, f"lab/{name}/check.py", binary, build=(binary,))
    script("bench/cell", "bench/cell/check.py", "--mirch", MIRCH, "--step", "10000",
           "--rtol", ".001", "--feed", build=(MIRCH,))
    script("bench/refpaths", "bench/test_refpaths.py")
    script("bench/linear-anchors", "bench/linear/check.py", "--anchors")
    script("bench/rc", "bench/rc/run.py", "--waveforms", "--output", "out/check-rc.jsonl",
           build=(MIRCH,))
    script("tool/links", "tools/guide.py", "check")
    script("tool/challenge", "tools/test_challenge.py")
    script("tool/guide", "tools/test_guide.py")
    script("tool/references", "tools/references_test.py")
    script("tool/runner", "tools/test_runner.py")
    return checks


def selectors(checks):
    by_name = {}
    for name, check in checks.items():
        by_name.setdefault(name, set()).add(name)
        if not name.startswith("smoke/"):
            by_name.setdefault(check.source, set()).add(name)
        kind, _, family = name.partition("/")
        if kind in ("unit", "cli"):
            by_name.setdefault(family.split("/")[0], set()).add(name)
        if kind == "gradients":
            by_name.setdefault(kind, set()).add(name)
    by_name["linear"].add("unit/mesh")
    return by_name


def git(*args):
    result = subprocess.run(["git", *args], cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if result.returncode:
        raise ValueError(os.fsdecode(result.stderr)[:240].strip() or "Git failed")
    return result.stdout


def snapshot():
    """Catch mid-run edits even if a path was already dirty at selection time."""
    files = git("ls-files", "--cached", "--others", "--exclude-standard", "-z")
    times = {}
    for path in os.fsdecode(files).split("\0"):
        if path:
            try:
                times[path] = (ROOT / path).lstat().st_ctime_ns
            except FileNotFoundError:
                pass
    return times


def verify(before):
    if before is None:
        return
    after = snapshot()
    for path in sorted(before.keys() | after.keys()):
        if before.get(path) != after.get(path):
            raise ValueError(f"{path!r} changed during the run. Rerun to test the current tree.")


def changed(base):
    revision = git("rev-parse", "--verify", "--end-of-options", base + "^{commit}").strip()
    tracked = git("diff", "--name-only", "--no-renames", "-z", revision, "--")
    untracked = git("ls-files", "--others", "--exclude-standard", "-z")
    return sorted(set(os.fsdecode(tracked + untracked).split("\0")) - {""})


# Component-level first passes. Changes to shared machinery need a wider review.
SHARED = {"main", "parser", "device", "source", "dc", "linear", "transient", "mirch", "simulate"}
RELATED = {
    "ac": ("ac", "cli/rf", "ports"), "scattering": ("ports",), "ladder": ("ac",), "periodic": ("rf",),
    "extraction": ("extracted",), "rc_pulse": ("pulse",), "pulse": ("pulse",), "race": ("logic",),
    "feed": ("feed", "bench/cell", "gradients/digital"), "sensitivity": ("gradients",), "gradient_cli": ("gradients",),
    "mi": ("mi", "mi_device", "mi_experiment", "mi_derived", "mi_library", "mi_components", "outline"),
}


def affected(path, by_name):
    if not (ROOT / path).is_file():
        return ()  # Deleted sources may have disappeared from the build graph.
    if path.endswith(".md"):
        return ("tool/links",)
    if path in ("tools/references.py", "tools/models.py"):
        return ("tool/references",)
    if path == "tools/challenge.py":
        return ("tool/challenge",)
    if path == "tools/guide.py":
        return ("tool/links", "tool/guide")
    if path == "tools/test.py":
        return ("tool/runner",)
    if path in by_name:
        return (path,)
    if path.startswith("tests/cases/") and path.endswith(".cir"):
        return ("smoke",)
    if path.startswith("examples/mi/probe/"):
        return ("mi_components",)
    if path.startswith("tests/regions/"):
        return ("regions",)
    if path == "tests/logic/race.cir":
        return ("logic",)
    if path.startswith("python/mirch/"):
        return ("python", "session", "study", "decision")
    if path == "bench/session/study.py":
        return ("python", "session", "study")
    if path.startswith(("examples/python/", "tests/python/")):
        return ("python",)
    if path == "tools/study.py":
        return ("study",)
    if path.startswith("tools/import_spice/"):
        return ("import_spice",)
    if path in ("tools/decision.py", "tools/decision_cli.py"):
        return ("decision",)
    if path == "bench/refpaths.py":
        return ("bench/refpaths", "bench/rc")
    if path == "bench/ac/bus.py":
        return ("ac", "ports")
    if path == "bench/ports/rc_bus.py":
        return ("ports",)
    if path == "bench/linear/build.py":
        return ("bench/linear-anchors",)
    if path == "bench/decision/threshold.py":
        return ("threshold",)
    if path.startswith("bench/gradients/"):
        return ("gradients",)
    root, folder, *_ = path.split("/") + [""]
    if root == "lab" and "lab/" + folder in by_name:
        return ("lab/" + folder,)
    if root == "src" and Path(path).suffix in (".hpp", ".cpp"):
        component = Path(folder).stem
        if component in SHARED:
            return ()
        if component in RELATED:
            return RELATED[component]
        family = component.split("_")[0]
        if family in RELATED:
            return RELATED[family]
        if component in by_name:
            return (component,)
        if family in by_name and family not in SHARED:
            return (family,)
    return ()


def select(checks, names, paths):
    by_name = selectors(checks)
    selected = set()
    for name in names:
        if name not in by_name:
            match = difflib.get_close_matches(name, by_name, n=1)
            hint = f"Did you mean {match[0]!r}?" if match else "Use --list."
            raise ValueError(f"Unknown check {name!r}. {hint}")
        selected.update(by_name[name])
    broad = []
    for path in paths:
        mapped = affected(path, by_name)
        if not mapped or any(key not in by_name for key in mapped):
            broad.append(path)
        else:
            for key in mapped:
                selected.update(by_name[key])
    if broad:
        sample = ", ".join(repr(p) for p in broad[:3])
        extra = f" and {len(broad) - 3} more" if len(broad) > 3 else ""
        hint = "Run make check and any affected optional suites."
        if any(not (ROOT / p).is_file() or p == "Makefile" for p in broad):
            hint = "Run make -B check and any affected optional suites."
        raise ValueError(f"Cannot focus {sample}{extra}. {hint}")
    if "smoke" in selected:
        selected = {name for name in selected if not name.startswith("smoke/")}
    return [name for name in checks if name in selected]


def brief(log):
    """Keep a compiler's first error or the end of a Python traceback."""
    log.seek(0)
    tail = []
    while block := log.readline(8192):
        line = block.decode("utf-8", "replace").strip()
        if line:
            tail = tail[-3:] + [line[:200]]
        if re.search(r": (fatal )?error:|undefined reference|Assertion .* failed|^AssertionError: .", line):
            return [line[:200]]
    return tail


def run(name, command, replay, args):
    if args.plan:
        print(f"{name}  {shlex.join(command)}")
        return
    directory = ROOT / "out" / "tests"
    directory.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=directory, prefix=name.replace("/", "-") + "-",
                                     suffix=".log", delete=False) as log:
        failed = False
        try:
            start = time.monotonic()
            proc = subprocess.run(command, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)
            if args.time:
                print(f"{time.monotonic() - start:.3f}s  {name}", file=sys.stderr)
            if proc.returncode:
                failed = True
                print(f"{name} failed (exit {proc.returncode})", *brief(log),
                      "Replay with " + shlex.join(["python3", "tools/test.py", *replay]),
                      "Log " + str(Path(log.name).relative_to(ROOT)), sep="\n", file=sys.stderr)
                raise SystemExit(1)
        finally:
            if not failed:
                Path(log.name).unlink()


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("checks", nargs="*", help="exact ID, test file or component such as feed")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--list", action="store_true", help="show check IDs")
    mode.add_argument("--changed", dest="base", action="store_const", const="HEAD",
                      help="select from tracked and new files since HEAD")
    mode.add_argument("--since", dest="base", metavar="REV", help="compare working tree with REV")
    parser.add_argument("--plan", action="store_true", help="show commands without running them")
    parser.add_argument("--time", action="store_true", help="show elapsed seconds for each command")
    parser.add_argument("--rebuild", action="store_true", help="ask Make to rebuild selected binaries")
    parser.add_argument("-j", metavar="N", type=int, default=4, help="parallel build jobs (default 4)")
    args = parser.parse_args()
    if args.j < 1:
        parser.error("-j must be positive")
    if args.base is None and not (args.checks or args.list):
        parser.error("choose a check, --list, --changed or --since REV")
    if args.list and args.checks:
        parser.error("--list takes no checks")
    before = snapshot() if args.base is not None and not args.plan else None
    checks = catalog()
    if args.list:
        print(textwrap.fill(" ".join(checks), width=96, break_long_words=False))
        return
    paths = changed(args.base) if args.base is not None else []
    chosen = select(checks, args.checks, paths)
    if not chosen:
        verify(before)
        print(f"No changes since {args.base}. No checks selected.", file=sys.stderr)
        return
    if not __debug__ and not args.plan:
        parser.error("Python assertions disabled. Unset PYTHONOPTIMIZE and omit -O.")
    targets = sorted({target for name in chosen for target in checks[name].build})
    options = (["--rebuild"] if args.rebuild else []) + ([f"-j{args.j}"] if args.j != 4 else [])
    if targets:
        make = ["make", "-s", f"-j{args.j}"] + (["-B"] if args.rebuild else [])
        run("build", make + targets, options + chosen, args)
        verify(before)
    for name in chosen:
        run(name, checks[name].command, options + [name], args)
    verify(before)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, SyntaxError) as exc:
        sys.exit(f"test: {exc}")
    except KeyboardInterrupt:
        sys.exit(130)
