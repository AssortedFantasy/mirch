"""Compare generated DC meshes with their reductions and a physical reference."""

import argparse
from collections import Counter
import sys

from .gen import generate
from .runner import check


def minimize(edits, reproduces):
    """Delete blocks, then individual edits, preserving the supplied failure."""
    width = max(1, len(edits) // 2)
    while width:
        for start in range(0, len(edits), width):
            trial = edits[:start] + edits[start + width:]
            if reproduces(trial):
                edits = trial
                break
        else:
            width //= 2
    return edits


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", default="out/mirch")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--count", type=int, default=1)
    parser.add_argument("--reduce", action="store_true", help="print one reduced failing deck")
    args = parser.parse_args()
    if args.count <= 0 or (args.reduce and args.count != 1):
        parser.error("choose a positive count and a single seed for reduction")

    failures = Counter()
    for seed in range(args.seed, args.seed + args.count):
        mesh, edits = generate(seed)
        for selected in ((), edits):
            case = mesh.case(selected)
            issue = check(args.mirch, case)
            if not issue:
                continue
            kind, detail = issue
            key = ("variant" if selected else "control", kind)
            if not failures[key]:
                print(case.name, kind, detail, file=sys.stderr)
            failures[key] += 1
            if args.reduce:
                def reproduces(trial):
                    result = check(args.mirch, mesh.case(trial))
                    return result and result[0] == kind

                reduced = mesh.case(minimize(selected, reproduces))
                print(reduced.name, reduced.targets, file=sys.stderr)
                print(reduced.deck, end="")
                return 1

    if failures:
        print(" ".join(f"{label}/{kind}={n}" for (label, kind), n in failures.items()),
              file=sys.stderr)
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())
