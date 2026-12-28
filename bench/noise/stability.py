"""Generate conductance matrices with a prescribed number of growing modes."""

import argparse
from collections import Counter
import json
from pathlib import Path
import random
import subprocess
import tempfile


def family():
    rng = random.Random(6090)
    for size in range(1, 11):
        for trial in range(20):
            rates = [(-k if rng.random() < .2 and trial >= 4 else k)
                     for k in rng.sample(range(1, 30), size)]
            g = [[rates[i] if i == j else 0 for j in range(size)] for i in range(size)]
            # Conjugate by an elementary shear. The row operation multiplies
            # by S on the left, the column operation by its inverse on the right.
            for _ in range(2 * size if size > 1 else 0):
                x, y = rng.sample(range(size), 2)
                sign = rng.choice((-1, 1))
                for j in range(size):
                    g[x][j] += sign * g[y][j]
                for i in range(size):
                    g[i][y] -= sign * g[i][x]
            # Each node has 1 F to ground, so the poles are -rates in 1/s.
            yield g, sum(k < 0 for k in rates)


def joined():
    # Join each batch by one-way couplings, then hide the triangular
    # ordering with the same permutation of rows and columns.
    rng = random.Random(751)
    examples = list(family())
    for j in range(0, len(examples), 20):
        batch = examples[j:j+20]
        n = sum(len(a) for a, k in batch)
        order = list(range(n))
        rng.shuffle(order)
        g = [[0]*n for _ in range(n)]
        first = 0
        for a, k in batch:
            for i, source in enumerate(a, first):
                row = g[order[i]]
                for col, value in enumerate(source, first):
                    row[order[col]] = value
                if first:
                    row[order[rng.randrange(first)]] = .125
            first += len(a)
        yield g, sum(k for a, k in batch)


def deck(g, single, biased=False):
    lines = [f"Iin{i} 0 x{i} 0 ac {i+1}" for i in range(1 if single else len(g))]
    if biased:
        # Zero DC drive fixes all drains at 0. Each MOS channel then
        # supplies kp*(Vgate-Vto)=2 S on the diagonal at the solved bias.
        lines += ["Vgate gate 0 1", ".model nm nmos (vto=.5 kp=4)"]
    for i, row in enumerate(g):
        if biased:
            lines.append(f"M{i} x{i} gate 0 0 nm w=1u l=1u")
            row = list(row)
            row[i] -= 2
        lines.append(f"C{i} x{i} 0 1")
        lines.extend(f"G{i}_{j} x{i} 0 x{j} 0 {v}" for j, v in enumerate(row) if v)
    return "\n".join([*lines, ".ac freq=.001", ".measure r v(x0) mag", ".end", ""])


def run(exe, path, requests):
    result = subprocess.run([exe.resolve(), "--stream"], cwd=path, text=True,
                            input=requests, capture_output=True, timeout=30)
    if result.returncode not in (0, 1):
        raise RuntimeError(result.stderr[:500])
    return [json.loads(row) for row in result.stdout.splitlines()]


def check(exe, baseline, drive, path):
    expected = []
    single = drive == "first"
    for index, (g, count) in enumerate(joined() if drive.endswith("blocks") else family()):
        (path / f"{index}.cir").write_text(deck(g, single, drive.startswith("biased")))
        expected.append((len(g), count))
    requests = "".join(f"{i} {i}.cir\n" for i in range(len(expected)))
    answers = run(exe, path, requests)
    earlier = run(baseline, path, requests) if baseline else answers
    counts, failures = Counter(), []
    for i, ((size, n), row, old) in enumerate(zip(expected, answers, earlier, strict=True)):
        if row["case"] != str(i) or old["case"] != str(i):
            raise ValueError(f"out of order response at case {i}")
        if row["status"] != old["status"] or row.get("results") != old.get("results"):
            raise ValueError(f"formal result changed at case {i}")
        if row["status"] == "failed" and row["error"] == old["error"] and single:
            if row["error"]["code"] == "E_RESIDUAL":
                failures.append(i)
                continue
        wanted = "unstable" if n else "stable"
        s = row.get("stability", {})
        if (row["status"] != "ok" or s.get("status") != wanted or
                s.get("finite_modes") != size or s.get("growing_modes") != n):
            raise ValueError(f"case {i} expected {n} growing modes, received {row}")
        counts[wanted] += 1
    print(json.dumps(dict(drive=drive, **counts, E_RESIDUAL=failures)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--baseline", type=Path, help="also check unchanged formal results")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        for drive in ("all", "first", "blocks", "biased", "biased_blocks"):
            check(args.mirch, args.baseline, drive, Path(tmp))
