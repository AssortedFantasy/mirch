"""Run the opt-in circuit replays and compact-model checks on a supplied CLI.

Use a BSIM4 build for the full set. With --asap7 the CLI also needs OSDI.
Each suite retains its own electrical checks, expected refusals and timeouts.
A passing suite does not imply that all the original circuits solved.
"""
import argparse
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]


def commands(mirch=None, jobs=1, asap7=None):
    parallel = ["--jobs", str(jobs)]
    kit = ["--asap7", asap7] if asap7 else []
    yield "seams", ["tests/seams/replay.py", mirch, "--show"]
    for name in ("exa", "quetta", "ronna"):
        yield name, [f"tests/{name}/replay.py", mirch, *parallel, *kit]
    for name in ("yotta", "quecto", "consolidated"):
        yield name, [f"tests/{name}/replay.py", mirch, *parallel]
    yield "channels", ["tests/consolidated/channels.py", mirch, *parallel]
    yield "quality", ["tests/bdf_quality/check.py", mirch, "--compact"]
    yield "compact", ["tests/transient/compact_feedback.py", mirch]
    yield "driven", ["tests/pss/driven.py", mirch, "--bsim4"]
    yield "rf", ["tests/rf/check.py", mirch]
    yield "gate", ["tests/rf/gate_mixer.py", mirch]
    yield "reuse", ["models/bsim4/reuse.py", mirch]
    yield "plan", ["models/bsim4/plan.py", mirch]
    yield "edges", ["tests/bdf/edges.py", mirch, "bulk", "stack", "--show"]
    yield "contacts", ["tests/transient/contacts.py", asap7, "--mirch", mirch]


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("mirch", help="path to the CLI or command on PATH")
    parser.add_argument("--asap7", type=Path, help="trusted local CMG 107 all-corners kit")
    parser.add_argument("--jobs", type=int, default=2, help="concurrent cases within each parallel replay")
    parser.add_argument("--suite", action="append", choices=dict(commands()),
                        help="select one suite, repeat for several (default: all applicable)")
    parser.add_argument("--show", action="store_true", help="print commands and successful logs")
    args = parser.parse_args()
    binary = shutil.which(args.mirch)
    if not binary:
        parser.error(f"cannot execute {args.mirch}")
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    if args.asap7:
        args.asap7 = args.asap7.resolve()
        for name in ("process.lib", "process.osdi"):
            if not (args.asap7 / name).is_file():
                parser.error(f"missing {args.asap7 / name}")
    elif args.suite and "contacts" in args.suite:
        parser.error("contacts requires --asap7")

    suites = dict(commands(Path(binary).resolve(), args.jobs, args.asap7))
    if not args.asap7:
        del suites["contacts"]
        if not args.suite:
            print("Skipping contacts without --asap7", file=sys.stderr)
    failed = []
    selected = dict.fromkeys(args.suite or suites)
    for name in selected:
        # The suites use assert and local namespace packages. Ignore PYTHONOPTIMIZE
        # and site packages that can shadow the repository's tests directory.
        cmd = [sys.executable, "-E", "-S", *map(str, suites[name])]
        replay = f"cd {shlex.quote(str(ROOT))} && MIRCH_THREADS=1 {shlex.join(cmd)}"
        if args.show:
            print(f"[{name}] {replay}", flush=True)
        result = subprocess.run(cmd, cwd=ROOT, env=dict(os.environ, MIRCH_THREADS="1"),
                                text=True, stdout=None if args.show else subprocess.PIPE,
                                stderr=subprocess.STDOUT)
        if result.returncode:
            failed.append(name)
            print(f"{name} failed (exit {result.returncode})", file=sys.stderr)
            if not args.show:
                print(replay, file=sys.stderr)
                print(result.stdout, end="", file=sys.stderr)
        elif not args.show:
            for line in result.stdout.splitlines():
                if line.startswith("Skipping "):
                    print(f"{name} {line}", file=sys.stderr)
    if args.show:
        print(f"{len(selected)-len(failed)}/{len(selected)} suites passed")
    if failed:
        print("Failed suites:", ", ".join(failed), file=sys.stderr)
    return int(bool(failed))


if __name__ == "__main__":
    raise SystemExit(main())
