"""Test tiny differential voltages on irregular RC meshes in a stream of edits."""

import argparse
from fractions import Fraction as F
import json
import math
from pathlib import Path
from random import Random
import subprocess
from tempfile import TemporaryDirectory


def draw(rng, large):
    # Two independent electrodes drive an RC mesh with no other return.
    # Equal drives give an exact common mode. By superposition the change
    # in tap difference is the drive change times the response to 0 V, 1 V.
    nodes = rng.randint(8, 9) if large else rng.randint(2, 5)
    right = nodes + 1
    freq = rng.randint(1, 100000)
    graph = [(i, i+1) for i in range(right)]
    for _ in range(rng.randint(int(large), (13 if large else 9)-len(graph))):
        graph.append(rng.sample(range(right+1), 2))
    rng.shuffle(graph)
    lines = [".param drive=1", "Vleft n0 0 ac 1", f"Vright 0 n{right} ac {{-drive}}"]
    m = [[F(0) for _ in range(2*nodes+1)] for _ in range(2*nodes)]
    for j, (a, b) in enumerate(graph):
        cap = rng.choice([True, False])
        value = rng.uniform(1e-10, 1e-8) if cap else rng.uniform(100, 3000)
        lines.append(f"{'C' if cap else 'R'}{j} n{a} n{b} {value!r}")
        y = F(math.tau*freq)*F(value) if cap else 1/F(value)
        # Stamp exact real and imaginary KCL equations independently of Mirch.
        for p, n in [(a, b), (b, a)]:
            if p in (0, right):
                continue
            for axis in (0, 1):
                row = m[2*(p-1)+axis]
                col = axis ^ cap
                factor = -y if cap and axis == 0 else y
                row[2*(p-1)+col] += factor
                if n == right and col == 0:
                    row[-1] += factor
                elif n not in (0, right):
                    row[2*(n-1)+col] -= factor

    for i in range(len(m)):
        j = next(j for j in range(i, len(m)) if m[j][i])
        m[i], m[j] = m[j], m[i]
        m[i] = [x/m[i][i] for x in m[i]]
        for j, row in enumerate(m):
            if j != i and row[i]:
                m[j] = [x - row[i]*y for x, y in zip(row, m[i])]
    a, b = rng.sample(range(1, right), 2)
    lines += [f".ac freq={freq}", f".measure re v(n{a},n{b}) real",
              f".measure im v(n{b},n{a}) imag"]
    gain = complex(*(m[2*(a-1)+i][-1] - m[2*(b-1)+i][-1] for i in (0, 1)))
    return "\n".join(lines) + "\n", gain


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--count", type=int, default=256)
    parser.add_argument("--seed", type=int, default=187)
    parser.add_argument("--large", action="store_true", help="exceed the exact forest work limit")
    args = parser.parse_args()
    rng = Random(args.seed)
    cases = [draw(rng, args.large) for _ in range(args.count)]
    edits = [1., math.nextafter(1., 0), math.nextafter(1., 2), 1.]
    with TemporaryDirectory() as tmp:
        files = [Path(tmp)/f"mesh{i}.cir" for i in range(args.count)]
        for path, (deck, _) in zip(files, cases):
            path.write_text(deck)
        failed = False
        for flag in ("--reuse", "--generic", ""):
            commands = "".join(f"{i}.{j} {path if not j or flag != '--reuse' else '-'} drive={x!r}\n"
                               for i, path in enumerate(files) for j, x in enumerate(edits))
            run = subprocess.run([args.mirch, "--stream", *([flag] if flag else [])], text=True, input=commands,
                                 capture_output=True, timeout=120)
            rows = run.stdout.splitlines()
            if len(rows) != len(edits)*args.count:
                raise AssertionError(run.stderr)
            worst, misses = 0., 0
            for k, line in enumerate(rows):
                i, j = divmod(k, len(edits))
                deck, gain = cases[i]
                response = json.loads(line)
                if response["status"] != "ok":
                    if not misses:
                        print(deck, edits[j], response.get("error"))
                    misses += 1
                    continue
                result = response["results"]
                actual = complex(result["re"]["value"], -result["im"]["value"])
                expected = gain*(edits[j]-1)
                error = abs(actual-expected)
                if error > 1e-10*abs(expected):
                    if not misses:
                        print(deck, f"drive={edits[j]!r}, expected {expected} V, got {actual} V")
                    misses += 1
                if expected:
                    worst = max(worst, error/abs(expected))
            print(f"{flag or 'fresh'} {misses}/{len(rows)} misses, worst nonzero relative error {worst:.3g}")
            failed |= bool(misses)
        if failed:
            raise SystemExit(1)


if __name__ == "__main__":
    main()
