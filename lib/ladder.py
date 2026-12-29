"""Recover a loaded divider's full Jacobian from two equivalent parameterizations."""
import argparse
import json
import math
from pathlib import Path
import statistics
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
from mirch import NativeSession


def trial(path, n, points, loaded, physical, library):
    start = time.perf_counter()
    k = n // 2
    lines = ["V1 x0 0 1"]
    names = []
    for i in range(n):
        node = f"x{i+1}" if i+1 < n else "0"
        lines += [f".param p{i}=1k", f"R{i} x{i} {node} {{p{i}}}"]
        names.append(f"R{i}.r" if physical else f"p{i}")
    if loaded:
        lines.append(f"RL x{k} 0 5k")
    lines += [".op", f".measure tap v(x{k})"]
    path.write_text("\n".join(lines) + "\n")
    worst = 0.
    with NativeSession(path, names, {"tap": "V"}, library=library) as f:
        for j in range(points):
            x = [700. + ((31*i + j*17) % 101)*10 for i in range(n)]
            left, right = sum(x[:k]), sum(x[k:])
            ratio = 5000/(5000+right) if loaded else 1
            bottom = right*ratio
            total = left + bottom
            exact = [bottom/total] + [-bottom/total**2]*k + [left*ratio**2/total**2]*(n-k)
            y, jac = f.evaluate(x)
            error = max(abs(a/b-1) for a,b in zip([*y,*jac], exact, strict=True))
            if not math.isfinite(error) or error > 1e-9:
                raise ValueError(f"point {j} relative error {error}")
            worst = max(worst, error)
        method = f.derivative_scope
    return time.perf_counter()-start, worst, method


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--width", type=int, default=32)
    parser.add_argument("--points", type=int, default=24)
    parser.add_argument("--pairs", type=int, default=7)
    parser.add_argument("--library", type=Path)
    parser.add_argument("--baseline", type=Path, help="optional second build of the same ABI")
    args = parser.parse_args()
    if args.width < 2 or min(args.points, args.pairs) < 1:
        parser.error("choose width >= 2 and positive points and pairs")
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp) / "divider.cir"
        for case, count, load in (("one", 1, False), ("sweep", args.points, False),
                                  ("loaded", args.points, True)):
            cases = {"parameter": (False, args.library), "physical": (True, args.library)}
            if args.baseline:
                cases["old_parameter"] = False, args.baseline
                cases["old_physical"] = True, args.baseline
            samples = {k: [] for k in cases}
            worst = 0.
            methods = {}
            for i in range(args.pairs):
                order = reversed(cases) if i%2 else iter(cases)
                for kind in order:
                    seconds, error, method = trial(path, args.width, count, load, *cases[kind])
                    methods[kind] = method
                    samples[kind].append(seconds)
                    worst = max(worst, error)
            print(json.dumps(dict(case=case, width=args.width, points=count, max_relative_error=worst,
                                  median_s={k:statistics.median(v) for k,v in samples.items()},
                                  samples_s=samples, methods=methods)))


if __name__ == "__main__":
    main()
