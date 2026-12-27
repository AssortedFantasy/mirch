"""Time a moving pair of edited sections and check every complex probe."""

import argparse
import json
import math
from pathlib import Path
import random
import resource
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "lab/cascade"))
from reference import analytic  # noqa: E402


N = 10**12
DECK = f"""Vin in 0 ac 1
.cascade bus in out sections={N} r=1n c=1e-21
.tap bus {N//2} mid
.ac freq={1e6/math.tau}
.measure vr v(out) real
.measure vi v(out) imag
.measure mr v(mid) real
.measure mi v(mid) imag
.measure ir i(Vin) real
.measure ii i(Vin) imag
"""


def edits(count):
    rng = random.Random(2026)
    yield {}
    for _ in range(count-2):
        k = rng.randrange(1, N)
        yield {k: (100, 2e-10), k+1: (10, 1e-11)}
    yield {}


def worker(exe, count, reuse):
    with tempfile.TemporaryDirectory() as tmp:
        deck = Path(tmp) / "bus.cir"
        deck.write_text(DECK, encoding="ascii")
        commands = []
        for k, changes in enumerate(edits(count)):
            ov = " ".join(f"bus[{i}].r={r} bus[{i}].c={c}" for i, (r, c) in changes.items())
            commands.append(f'{k} {"-" if k and reuse else deck} {ov}\n')
        cmd = [exe, "--batch"] + (["--reuse"] if reuse else [])
        p = subprocess.run(cmd, input="".join(commands), capture_output=True, timeout=120, text=True)
        if p.returncode:
            raise ValueError(p.stderr[:1000])
        rows = []
        for k, line in enumerate(p.stdout.splitlines()):
            r = json.loads(line)
            if r["case"] != str(k) or r["status"] != "ok" or r["stats"]["method"] != "ac-cascade-tree":
                raise ValueError(r)
            rows.append([r["results"][name]["value"] for name in ("vr", "vi", "mr", "mi", "ir", "ii")])
        print(json.dumps(dict(values=rows, child_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss),
                         allow_nan=False))


def benchmark(args):
    expected = []
    for changes in edits(args.cases):
        x = analytic(N, 1e-9, 1e-21, 1e6, (0, N//2, N), changes)
        expected.append((x[N][0], x[N//2][0], -x[0][1]))
    for rep in range(args.reps):
        for reuse in ((False, True) if rep % 2 == 0 else (True, False)):
            cmd = [sys.executable, __file__, "--worker", "--mirch", args.mirch.resolve(),
                   "--cases", str(args.cases)] + (["--reuse"] if reuse else [])
            start = time.perf_counter_ns()
            p = subprocess.run(cmd, capture_output=True, text=True)
            elapsed = time.perf_counter_ns() - start
            if p.returncode:
                raise RuntimeError(p.stderr)
            result = json.loads(p.stdout)
            rows = result.pop("values")
            errors = [0., 0., 0.]
            for k, (row, truth) in enumerate(zip(rows, expected, strict=True)):
                for j, ref in enumerate(truth):
                    error = abs(complex(*row[2*j:2*j+2]) - ref)
                    if not error <= (1e-14 if j == 2 else 1e-12):
                        raise AssertionError(f"case {k} probe {j} error {error}")
                    errors[j] = max(errors[j], error)
            if rows[0] != rows[-1]:
                raise AssertionError("baseline changed after edit sweep")
            result.update(cases=args.cases, rep=rep, reuse=reuse, ns=elapsed,
                          max_error_V=max(errors[:2]), max_error_A=errors[2])
            print(json.dumps(result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--cases", type=int, default=1024)
    parser.add_argument("--reps", type=int, default=5)
    parser.add_argument("--worker", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--reuse", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.cases < 3 or args.reps < 1:
        parser.error("need at least three cases and one repetition")
    if args.worker:
        worker(args.mirch, args.cases, args.reuse)
    else:
        benchmark(args)
