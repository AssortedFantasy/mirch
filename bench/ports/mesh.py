"""Probe real scattering matrices with exact resistive networks and reversed ports."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import sqrt
from pathlib import Path
import random
import shlex
import sys
import tempfile

from check import SolveFailure, Trial, check, mirch


def reference(parts, ports):
    """Single voltage unknown per node. All port terminations are ordinary resistors."""
    n = max(max(p, q) for p, q, _ in parts)
    a = [[Fraction(0)]*(n+len(ports)) for _ in range(n+1)]
    # Solve rows 1 through n, then set ground (row 0) to 0 V.
    for p, q, r in parts + ports:
        for i, j in ((p, q), (q, p)):
            if i:
                a[i][i-1] += 1/r
            if j:
                a[i][j-1] -= 1/r
    # A unit incident voltage wave drives its termination with 2 V in series.
    for j, (p, q, z) in enumerate(ports):
        a[p][n+j] += 2/z
        a[q][n+j] -= 2/z
    # Each network connects to ground through positive resistances.
    for i in range(1, n+1):
        pivot = a[i][i-1]
        a[i] = [x/pivot for x in a[i]]
        for k in range(1, n+1):
            if k != i:
                scale = a[k][i-1]
                a[k] = [x-scale*y for x, y in zip(a[k], a[i])]
    a[0] = [0]*(n+len(ports))
    # Round only after subtracting the incident wave from the terminal drop.
    return [[(a[p][n+j] - a[q][n+j] - (i == j))*sqrt(zj/zi)
             for j, (_, _, zj) in enumerate(ports)]
            for i, (p, q, zi) in enumerate(ports)]


def samples(rng, count, resistors, refs):
    def draw(options):
        return Fraction(str(rng.choice(options)))

    for _ in range(count):
        pairs = list(combinations(range(5), 2))
        rng.shuffle(pairs)
        parts = [(i, i+1, draw(resistors)) for i in (1, 2, 3)]
        parts += [(p, q, draw(resistors)) for p, q in pairs[:rng.randrange(1, 4)]]
        ports = [(0, 1, draw(refs))]
        ports += [(p, q, draw(refs)) for p, q in pairs[:rng.randrange(4, 7)] if (p, q) != (0, 1)]
        yield parts, ports


def cases(seed, wide):
    yield from samples(random.Random(seed), 300, [25, 50, 75, 100], [50, 75, 100])
    if wide:
        rng = random.Random(seed)
        yield from samples(rng, 500, [1e-3, .1, 10, 50, 1e3, 1e8, 1e9], [50, 75, 100])
        yield from samples(rng, 500, [1e-9, 1e-4, 1e-3, 1, 50, 1e6, 1e9, 1e12],
                           [.1, 50, 75, 1e3, 1e9])
        yield from samples(rng, 500, [1e-12, 1e-8, 1e-3, .1, 10, 50, 1e3, 1e8, 1e12],
                           [1e-12, 1e-6, .1, 50, 1e3, 1e8, 1e12])


def bridges():
    # Node 4 sees two equal potentials when the bridge balances. It can have
    # exactly zero current in every leg even without a graph cut vertex.
    for monitor, delta in product((False, True), (0, Fraction(1, 1_000_000))):
        for a, b, c, d in product(map(Fraction, (25, 50, 75, 100)), repeat=4):
            parts = [(1, 2, a), (1, 3, a), (2, 0, b+delta), (3, 0, b), (2, 4, c), (3, 4, d)]
            ports = [(1, 0, Fraction(50)), (4, 2, Fraction(50))]
            if monitor:
                ports.append((2, 3, Fraction(75)))
            yield parts, ports


def scaled_bridges():
    # Hold the second tap resistance at 25 Ω and rescale one whole leg.
    # All products are exact binary fractions for these resistor values.
    for index, (parts, ports) in enumerate(bridges()):
        if index % 4:
            continue
        for ratio in ("1/4", "3/5", "7/5", "3/2", "2", "5/2", "3", "5", "10", "12"):
            scale = Fraction(ratio)
            scaled = [(p, q, r*scale if j in (1, 3) else r) for j, (p, q, r) in enumerate(parts)]
            yield scaled, ports


def variants(parts, ports):
    s = reference(parts, ports)
    yield "original", ports, s
    # Reverse the port order, then reverse alternate terminal pairs as well.
    changed = [(q, p, z) if k % 2 else (p, q, z)
               for k, (p, q, z) in enumerate(reversed(ports))]
    expected = [[(-v if (i+j) % 2 else v) for j, v in enumerate(reversed(row))]
                for i, row in enumerate(reversed(s))]
    yield "reversed", changed, expected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--seed", type=int, default=148250)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--wide", action="store_true", help="add 1500 networks with wider impedance ratios")
    group.add_argument("--bridges", action="store_true", help="replace random meshes by balance tests")
    group.add_argument("--scaled", action="store_true", help="use bridges with proportional divider legs")
    parser.add_argument("--case", type=int, help="run one zero-based case and show its inputs")
    parser.add_argument("--show", action="store_true")
    args = parser.parse_args()
    exe = args.mirch.resolve()
    counts, examples = Counter(), {}
    with tempfile.TemporaryDirectory() as tmp:
        cwd = Path(tmp)
        path = cwd/"mesh.cir"
        suite = cases(args.seed, args.wide)
        if args.bridges or args.scaled:
            suite = scaled_bridges() if args.scaled else bridges()
        for k, (parts, ports) in enumerate(suite):
            if args.case is not None and args.case != k:
                continue
            text = "".join(f"R{i} {p} {q} {float(r)}\n" for i, (p, q, r) in enumerate(parts))
            path.write_text(text + ".ac freq=1Meg\n")
            if args.case is not None:
                print(path.read_text(), end="")
            for label, ordered, expected in variants(parts, ports):
                specs = tuple(f"{p},{q},{float(z)}" for p, q, z in ordered)
                trial = Trial("mesh", "", specs, (1_000_000,), [expected])
                if args.case is not None:
                    print(label, *("--port "+p for p in specs))
                try:
                    points = list(mirch(exe, trial, cwd, deck=path))
                    # Even a perturbed bridge can transmit less than the default limit.
                    check(trial, points, limit=2e-13 if args.bridges or args.scaled else 2e-9)
                except SolveFailure as exc:
                    code, message = exc.args
                except ValueError as exc:
                    code, message = "invalid answer", str(exc)
                else:
                    counts[label, "ok"] += 1
                    continue
                counts[label, code] += 1
                examples.setdefault((label, code), (k, message))
    if not counts:
        parser.error("case outside the requested suite")
    if args.show or examples:
        for (label, code), count in sorted(counts.items()):
            print(label, code, count)
    for (label, code), (k, message) in examples.items():
        cmd = [sys.executable, sys.argv[0], "--mirch", str(args.mirch),
               "--seed", str(args.seed), "--case", str(k)]
        if args.wide:
            cmd.append("--wide")
        if args.bridges:
            cmd.append("--bridges")
        if args.scaled:
            cmd.append("--scaled")
        print(f"{label} {code} in case {k}. {message}\nReplay {shlex.join(cmd)}", file=sys.stderr)
    return int(bool(examples))


if __name__ == "__main__":
    sys.exit(main())
