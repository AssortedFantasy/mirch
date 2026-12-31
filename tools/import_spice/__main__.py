"""Inspect titled ngspice input without executing commands. Use --emit JOB to
write a native Mirch .cir deck, not a checked .mi file."""
from dataclasses import asdict
import json
from pathlib import Path
import sys

from ..cli_errors import Parser
from . import _plan
from .files import DirectoryIncludes
from .source import Includes


def describe(project, follow_includes):
    if project.library:
        print(f"{project.status.upper()}  Library definitions. No analysis requested.")
    else:
        print(f"{project.status.upper()}  First line consumed as title  {ascii(project.title)}")
    if follow_includes:
        print("Relative includes enabled within the deck directory. No commands executed.")
    else:
        print("Only caller-supplied inputs read. No commands executed, no dependency lookup.")
    for job in project.jobs:
        print(f"  {job.id}  line {job.line}  .{job.analysis}  {job.status}")
    for row in project.statements:
        span = ascii(row.location())[1:-1] + (f"-{row.end_line}" if row.line != row.end_line else "")
        print(f"{span:>6}  {row.scope:<10} {row.status:<10} {ascii(row.text)}")
        if row.detail:
            print(" " * 30 + ascii(row.detail)[1:-1])
    for issue in project.issues:
        print("  " + ascii(issue)[1:-1])
    shown = {row.detail for row in project.statements}
    for warning in project.warnings:
        if warning not in shown:
            print("  Warning: " + ascii(warning)[1:-1])
    if project.status == "ready":
        if project.library:
            print("Use --emit LIB to inspect the native definitions. Supply a separate circuit and analysis.")
        else:
            print("Use --emit JOB to write a native .cir deck. Pipe it to mirch check - before solving.")
        print("Numerical methods and interpolation can differ. A recipe does not certify the answer.")
        for job in project.jobs:
            if not job.observations:
                print(f"  {job.id} requests no scalar results. Choose observations before solving.")
            elif not job.requests:
                print(f"  {job.id} includes {len(job.observations)} generated bias or AC observations.")
    else:
        print("No deck emitted. Review every blocked or unhandled line before translating.")


def main():
    parser = Parser(description=__doc__, allow_abbrev=False,
                    example="import examples/import_spice/sensor.cir --emit J1")
    parser.add_argument("deck", help="ngspice file with title on line 1, or - for standard input")
    parser.add_argument("--library", action="store_true", default=None,
                        help="read definitions starting on line 1, without an analysis or title")
    parser.add_argument("--include", action="append", default=[], metavar="NAME=FILE",
                        help="supply FILE once for an exact .include NAME, no directory search")
    parser.add_argument("--follow-includes", action="store_true",
                        help="read trusted relative .include or .inc files under the deck directory")
    parser.add_argument("--strip-control", action="store_true",
                        help="omit complete .control blocks, including their edits, runs and outputs")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--text", action="store_true", help="print the inventory as text (default)")
    mode.add_argument("--json", action="store_true", help="print the complete inventory as JSON")
    mode.add_argument("--emit", metavar="JOB",
                      help="write a ready job by ID, run for a single job, or LIB for definitions to stdout")
    args = parser.parse_args()
    if args.follow_includes and args.deck == "-":
        parser.error("--follow-includes needs a deck path. Use --include NAME=FILE with standard input.")
    try:
        text = sys.stdin.read() if args.deck == "-" else Path(args.deck).read_text(encoding="utf-8")
        includes, paths = {}, {}
        for binding in args.include:
            name, sep, path = binding.partition("=")
            if not name or not sep or not path or name in includes:
                parser.error("expected a distinct --include NAME=FILE")
            includes[name] = Path(path).read_text(encoding="utf-8")
            if args.follow_includes:
                paths[name] = Path(path).resolve(strict=True)
        inputs = (DirectoryIncludes(Path(args.deck), includes, paths) if args.follow_includes
                  else Includes(includes))
        project = _plan(text, True if args.emit == "LIB" else args.library, inputs, args.strip_control)
    except (OSError, UnicodeError) as exc:
        parser.error(ascii(str(exc))[1:-1], code="E_IO")
    if args.json:
        print(json.dumps(asdict(project), ensure_ascii=True))
    elif args.emit is not None:
        try:
            native = project.native(args.emit)
        except ValueError as exc:
            print("No deck emitted. " + ascii(str(exc))[1:-1], file=sys.stderr)
            return 1
        for warning in project.warnings:
            print("Warning: " + ascii(warning)[1:-1], file=sys.stderr)
        sys.stdout.write(native)
    else:
        describe(project, args.follow_includes)
    return 0 if project.status == "ready" else 1


if __name__ == "__main__":
    sys.exit(main())
