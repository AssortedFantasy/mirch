"""Reproduce .tf response tests against exact rational node elimination.

Run python3 tests/tf/bridges.py out/mirch for the moderate set. Add
--count 256 --span 8 16 24 32 to exercise near-isolated contacts as well.
The latter campaign includes known E_RESIDUAL refusals. Any refusal or
wrong answer exits nonzero and prints a representative deck for replay.
"""
import argparse
from collections import Counter
from fractions import Fraction
import json
from math import isclose
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory


def draw(rng, span, voltage):
    n = rng.randint(3, 6)
    edges = []
    for k in range(n):
        if not k or rng.random() < .55:
            edges.append((k, -1))
        if k:
            edges.append((k-1, k))
    for _ in range(rng.randrange(1, n+1)):
        edges.append(rng.sample(range(n), 2))

    # Powers of two have exact binary64 values. Avoid giving either
    # solver an advantage from different rounding of its inputs.
    deck = ["Vin 1 0 0" if voltage else "Iin 0 1 0"]
    matrix = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for k, (p, m) in enumerate(edges):
        r = Fraction(2) ** rng.randint(-span, span)
        deck.append(f"R{k} {p+1} {m+1} {float(r):.17g}")
        matrix[p][p] += 1/r
        if m >= 0:
            matrix[m][m] += 1/r
            matrix[p][m] -= 1/r
            matrix[m][p] -= 1/r
    a, b = rng.sample(range(1, n), 2)
    deck.append(f".tf v({a+1},{b+1}) " + ("Vin" if voltage else "Iin"))

    # Compute the open-circuit two-port impedance matrix with 1 A
    # injections, even when the actual deck uses a voltage source.
    for i, row in enumerate(matrix):
        row.extend((Fraction(i == 0), Fraction((i == a) - (i == b))))
    for i in range(n):
        pivot = matrix[i][i]
        matrix[i] = [v / pivot for v in matrix[i]]
        for j in range(n):
            if j != i:
                f = matrix[j][i]
                matrix[j] = [x - f*y for x, y in zip(matrix[j], matrix[i])]
    rin = matrix[0][-2]
    z21 = matrix[a][-2] - matrix[b][-2]
    z22 = matrix[a][-1] - matrix[b][-1]
    # Reciprocity gives Z12=Z21. Shorting the input for the voltage
    # drive changes the output impedance by the Schur complement.
    gain = z21 / rin if voltage else z21
    rout = z22 - z21*z21 / rin if voltage else z22
    return "\n".join(deck) + "\n", dict(gain=float(gain), rin=float(rin), rout=float(rout))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary")
    parser.add_argument("--seed", type=int, default=1729)
    parser.add_argument("--span", type=int, nargs="+", default=[8, 16])
    parser.add_argument("--count", type=int, default=1536)
    args = parser.parse_args()
    if args.count <= 0 or any(not 1 <= n <= 64 for n in args.span):
        parser.error("choose a positive count and exponents between 1 and 64")
    rng = Random(args.seed)
    failed = False
    with TemporaryDirectory() as tmp:
        files = [Path(tmp) / f"{i}.cir" for i in range(args.count)]
        commands = "".join(f'{i} "{path}"\n' for i, path in enumerate(files))
        for span in args.span:
            cases = [draw(rng, span, i % 2 == 0) for i in range(args.count)]
            for path, (deck, _) in zip(files, cases):
                path.write_text(deck)
            run = subprocess.run([args.binary, "--stream"], input=commands,
                                 capture_output=True, text=True, timeout=60)
            if run.returncode < 0:
                raise RuntimeError(run)
            counts = Counter()
            for i, ((deck, expected), line) in enumerate(zip(cases, run.stdout.splitlines(), strict=True)):
                row = json.loads(line)
                assert row["case"] == str(i)
                kind = row.get("error", {}).get("code", row["status"])
                if kind == "ok":
                    for name, value in expected.items():
                        if not isclose(row["results"][name]["value"], value, rel_tol=1e-9, abs_tol=1e-12):
                            kind = f"wrong {name}"
                            break
                if kind != "ok" and not counts[kind]:
                    failed = True
                    print(span, i, kind, "expected", expected, "got", row)
                    print(deck)
                counts[kind] += 1
            print("span", span, dict(counts))
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
