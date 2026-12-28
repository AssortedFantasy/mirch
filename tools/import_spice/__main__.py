"""Read only inputs named by the caller. Never run a simulator."""
import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

from . import plan


def describe(project):
    if project.library:
        print(f"{project.status.upper()}  Library definitions. No analysis requested.")
    else:
        print(f"{project.status.upper()}  First line consumed as title  {ascii(project.title)}")
    print("Only caller-supplied inputs read. No commands executed, no dependency lookup.")
    for job in project.jobs:
        print(f"  {job.id}  line {job.line}  .{job.analysis}  {job.status}")
    for row in project.statements:
        span = row.location() + (f"-{row.end_line}" if row.line != row.end_line else "")
        print(f"{span:>6}  {row.scope:<10} {row.status:<10} {ascii(row.text)}")
        if row.detail:
            print(" " * 30 + ascii(row.detail)[1:-1])
    for issue in project.issues:
        print("  " + issue)
    if project.status == "ready":
        if project.library:
            print("Use --emit LIB to inspect the native definitions. Supply a separate circuit and analysis.")
        else:
            print("Use --emit JOB to inspect the standalone native recipe. Check it with out/mirch --check -.")
        print("Numerical methods and interpolation can differ. A recipe does not certify the answer.")
        for job in project.jobs:
            if not job.observations:
                print(f"  {job.id} requests no scalar results. Choose observations before solving.")
            elif not job.requests:
                print(f"  {job.id} includes {len(job.observations)} generated bias or AC observations.")
    else:
        print("No deck emitted. Review every blocked or unhandled line before translating.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("deck", help="ngspice file with title on line 1, or - for standard input")
    parser.add_argument("--library", action="store_true", default=None,
                        help="read definitions starting on line 1, without an analysis or title")
    parser.add_argument("--include", action="append", default=[], metavar="NAME=FILE",
                        help="supply FILE once for an exact .include NAME, no directory search")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--json", action="store_true", help="print the complete inventory as JSON")
    mode.add_argument("--emit", metavar="JOB", help="write one ready job or LIB for native definitions to stdout")
    args = parser.parse_args()
    try:
        text = sys.stdin.read() if args.deck == "-" else Path(args.deck).read_text(encoding="utf-8")
        includes = {}
        for binding in args.include:
            name, sep, path = binding.partition("=")
            if not name or not sep or not path or name in includes:
                parser.error("expected a distinct --include NAME=FILE")
            includes[name] = Path(path).read_text(encoding="utf-8")
        project = plan(text, library=True if args.emit == "LIB" else args.library, includes=includes)
    except (OSError, UnicodeError) as exc:
        parser.error(ascii(str(exc))[1:-1])
    if args.json:
        print(json.dumps(asdict(project), ensure_ascii=True))
    elif args.emit is not None:
        try:
            sys.stdout.write(project.native(args.emit))
        except ValueError as exc:
            print("No deck emitted. " + ascii(str(exc))[1:-1], file=sys.stderr)
            return 1
    else:
        describe(project)
    return 0 if project.status == "ready" else 1


if __name__ == "__main__":
    sys.exit(main())
