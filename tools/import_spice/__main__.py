"""Read only the deck named by the caller. Never run a simulator."""
import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

from . import plan


def describe(project):
    print(f"{project.status.upper()}  First line consumed as title  {ascii(project.title)}")
    print("Read only this input. No commands executed, no dependencies opened.")
    for job in project.jobs:
        print(f"  {job.id}  line {job.line}  .{job.analysis}  {job.status}")
    for row in project.statements:
        span = str(row.line) if row.line == row.end_line else f"{row.line}-{row.end_line}"
        print(f"{span:>6}  {row.scope:<10} {row.status:<10} {ascii(row.text)}")
        if row.detail:
            print(" " * 30 + ascii(row.detail)[1:-1])
    for issue in project.issues:
        print("  " + issue)
    if project.status == "ready":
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
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--json", action="store_true", help="print the complete inventory as JSON")
    mode.add_argument("--emit", metavar="JOB", help="write one ready native deck to stdout")
    args = parser.parse_args()
    try:
        text = sys.stdin.read() if args.deck == "-" else Path(args.deck).read_text(encoding="utf-8")
        project = plan(text)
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
