"""Check extracted RC transients against a full nodal eigensolve (SciPy).

V, mA, kΩ, fF and ps keep the dense matrices near unit scale. Retain the
whole singular capacitance matrix. The reference uses no RC contraction,
mesh elimination, Krylov subspace or reciprocal projection.
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import random
import subprocess
import tempfile

import numpy as np
from scipy.linalg import eigh


TIMES = (1, 2, 3, 7, 8, 16, 20.25, 30, 40, 67.5, 80, 86.3, 103, 120.2, 150, 200, 300)


def circuit(n, seed, mesh, sparse, currents=False, snapshot=None):
    rng = random.Random(seed * 217 + 57)
    deck = []
    g, c = np.zeros((2, n, n))
    sources = []

    def node(i):
        return "0" if i < 0 else "p0" if i == n else f"x{i}"

    def branch(kind, label, i, j, value):
        mat = g if kind == "R" else c
        unit = str(1000 / value) if kind == "R" else f"{value}f"
        deck.append(f"{kind}{label} {node(i)} {node(j)} {unit}")
        mat[i, i] += value
        if j >= 0:
            mat[j, j] += value
            mat[i, j] -= value
            mat[j, i] -= value

    for i in range(n):
        j = rng.randrange(i) if i else -1
        branch("R", i, i, j, rng.uniform(.25, 3))
        if i and (not sparse or i % 4):
            j = rng.randrange(i) if i % 3 else -1
            branch("C", i, i, j, rng.uniform(2, 20))
    if mesh:
        for k in range(n // 3):
            i, j = rng.sample(range(n), 2)
            branch("R", f"m{k}", i, j, rng.uniform(.5, 3))

    # One PWL can excite an RC pad, capacitive plates and a current
    # injection. Include both polarities and return at another slew.
    for k in range(11):
        drive, plate = np.zeros((2, n))
        i, j = rng.sample(range(n), 2)
        start = 1 + k * 3.5
        duration = (2, 5, 7)[k % 3]
        amp = rng.uniform(-.5, .5)
        points = [(0, 0), (start, 0), (start + duration, amp), (80 + 5*k, amp), (85 + 5*k, 0)]
        if k % 3 == 0 or k % 4 == 0:
            a, b, sign = ("0", f"p{k}", -1) if k % 2 else (f"p{k}", "0", 1)
            pwl = " ".join(f"{t}p {v * sign}" for t, v in points)
            deck.append(f"V{k} {a} {b} pwl({pwl})")
            for pos in (i, j):
                plate[pos] = rng.uniform(.5, 20)
                c[pos, pos] += plate[pos]
                deck.append(f"Cx{k}_{pos} p{k} x{pos} {plate[pos]}f")
        if mesh and k % 3 == 0:
            drive[i] = rng.uniform(.1, 1.1)
            g[i, i] += drive[i]
            deck.append(f"Rpad{k} p{k} x{i} {1000 / drive[i]}")
        else:
            pwl = " ".join(f"{t}p {v}m" for t, v in points)
            if k % 3:
                deck.append(f"I{k} x{j} x{i} pwl({pwl})")
                drive[j] = -1
            else:
                deck.append(f"I{k} 0 x{i} pwl({pwl})")
            drive[i] = 1
        sources.append((drive, plate, points))

    # U^T G U = I, U^T C U = diag(tau). For each finite ramp,
    # phi is the surviving lag fraction and phi/tau the derivative
    # response. The forcing by plates vanishes on zero modes.
    tau, u = eigh(c, g)
    if tau[0] < -1e-12 * tau[-1]:
        raise ArithmeticError(f"negative time constant {tau[0]} ps")
    tau = np.maximum(tau, 1e-20)
    modes = np.zeros((len(TIMES), n))
    t = np.array(TIMES)[:, None]
    for drive, plate, points in sources:
        beta, gamma = u.T @ drive, u.T @ plate
        for (a, x), (b, y) in zip(points, points[1:]):
            if x == y:
                continue
            duration = np.clip(t - a, 0, b - a)
            decay = -np.expm1(-duration / tau) * np.exp(-np.maximum(t - b, 0) / tau)
            modes += (beta * (duration - tau * decay) + gamma * decay) * ((y - x) / (b - a))
    values = np.column_stack((modes @ u.T, np.interp(TIMES, *zip(*sources[0][2]))))
    probes = [(n//5, n//2), (n-1, n//3), (1, n if mesh else 2), (n, 6) if mesh else (7, 0)]
    if currents:
        # Give the grounded return a named zero-volt pad. Split its
        # conductance in two (opposite card directions). The original
        # generalized eigenproblem remains valid, including for a
        # singular capacitance matrix or competing voltage drives.
        r = float(deck[0].split()[-1])
        deck[0] = f"R0 x0 pad {3*r}"
        deck += [f"Rparallel pad x0 {1.5*r}",
                 "Vss 0 pad 0" if seed % 2 else "Vss pad 0 0"]
        probes = [("Vss", 0, -1, (-1 if seed % 2 else 1)/r),
                  ("Rparallel", 0, -1, -1/(1.5*r))]
        cards = {line.split()[0]: line for line in deck if line.startswith("R")}
        for k in ((n//3, n-1) if snapshot is None else range(1, n)):
            name, a, b, resistance = cards[f"R{k}"].split()
            probes.append((name, int(a[1:]), int(b[1:]), 1/float(resistance)))
    elif snapshot is not None:
        probes = [(i, -1) for i in range(n)]
    deck.append(".tran to=300p")
    expected = {}
    for k, time in enumerate(TIMES):
        if snapshot is not None and snapshot != time:
            continue
        for p, probe in enumerate(probes):
            name = f"m{p}_{k}"
            if currents:
                branch, a, b, scale = probe
                signal = f"i({branch})"
                expected[name] = scale*(values[k, a] - (values[k, b] if b >= 0 else 0.))
            else:
                a, b = probe
                signal = f"v({node(a)},{node(b)})"
                expected[name] = values[k, a] - (values[k, b] if b >= 0 else 0.)
            deck.append(f".measure {name} {signal} at={time}p")
    return "\n".join(deck) + "\n", expected


def subdivide(deck, n, seed, currents=False):
    """Replace each R by a chain, keeping the unmodified nodal control."""
    rng = random.Random(seed+n)
    edges, rest = [], []
    for line in deck.splitlines():
        if not line.startswith("R"):
            rest.append(line)
            continue
        name, a, b, resistance = line.split()
        splits = rng.randint(2, 2+2100//n)
        weights = [10**rng.uniform(-3, 3) for _ in range(splits)]
        total = math.fsum(weights)
        for j, w in enumerate(weights):
            idx = len(edges)+1
            end = b if j+1 == splits else f"w{idx}"
            x, y = (a, end) if rng.randrange(2) else (end, a)
            # Keep the original card name and direction on one
            # segment, so its current is still directly observable.
            if currents and j == splits//2:
                x, y, label = a, end, name
            else:
                label = f"Rpart{idx}" if currents else f"R{idx}"
            edges.append(f"{label} {x} {y} {float(resistance)*w/total}")
            a = end
    rng.shuffle(edges)
    return "\n".join(edges+rest)+"\n"


def run(args, case):
    label = "-".join(map(str, case))
    deck, expected = circuit(*case, currents=args.currents, snapshot=args.snapshot_ps)
    if args.snapshot_ps is not None:
        label += f"-snapshot-{args.snapshot_ps}"
    if args.currents:
        label += "-currents"
    if args.subdivide:
        deck = subdivide(deck, *case[:2], currents=args.currents)
        label += "-subdivided"
    path = args.directory / f"irregular-{label}.cir"
    path.write_text(deck)
    cmd = [args.binary, "run", path, "--extract", "--json"]
    if args.wave:
        cmd += ["--trace", str(path.with_suffix(".npy")), "--trace-points", "6001"]
        for i in range(4):
            cmd += ["--trace-probe", f"m{i}_0"]
    info = json.loads(subprocess.check_output(cmd, timeout=60))
    method = info["stats"]["method"]
    actual = info["results"]
    if not all(np.isfinite(v) and np.isfinite(actual[k]["value"]) for k, v in expected.items()):
        raise ArithmeticError(f"nonfinite measurement in {label}")
    worst = max((abs(actual[key]["value"] - v), key, v, actual[key]["value"])
                for key, v in expected.items())
    if args.wave:
        wave = np.load(path.with_suffix(".npy"))
        if len(wave) != 6001 or not np.all(np.diff(wave["time"]) > 0):
            raise ArithmeticError(f"invalid waveform clock in {label}")
        unit = "A" if args.currents else "V"
        for j, time in enumerate(TIMES):
            sample = wave[round(time*20)]
            if abs(sample["time"]-time*1e-12) > 1e-25:
                raise ArithmeticError(f"incorrect sample time in {label}")
            for i in range(4):
                v = sample[f"m{i}_0[{unit}]"]
                key = f"m{i}_{j}"
                if not math.isfinite(v):
                    raise ArithmeticError(f"nonfinite waveform in {label}")
                ref = expected[key]
                worst = max(worst, (abs(ref-v), "trace_"+key, ref, v))
    return method, float(worst[0]), label, worst[1], float(worst[2]), worst[3]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--binary", default="out/mirch")
    p.add_argument("--sizes", type=int, nargs="+", default=[53, 151, 271])
    p.add_argument("--seeds", type=int, default=9)
    p.add_argument("--first", type=int, default=0)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--subdivide", action="store_true", help="split, reverse and shuffle R segments")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--snapshot-ps", type=float, choices=TIMES,
                      help="read all nodes or all tree branches at this time (ps)")
    mode.add_argument("--wave", action="store_true", help="also check the samples of four uniform probe traces")
    p.add_argument("--currents", action="store_true", help="check pad and resistor currents in A")
    p.add_argument("--error-a", type=float, default=1e-12)
    p.add_argument("--keep", type=Path, help="save generated circuits here")
    p.add_argument("--error-v", type=float, default=1e-9)
    args = p.parse_args()
    if min(args.sizes) < 8 or min(args.seeds, args.jobs) < 1:
        p.error("need at least eight nodes, one seed and one worker")
    cases = [(n, seed, mesh, sparse) for n in args.sizes
             for seed in range(args.first, args.first + args.seeds)
             for mesh in (False, True) for sparse in (False, True)]
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(args.jobs) as pool:
        args.directory = args.keep or Path(tmp)
        args.directory.mkdir(exist_ok=True, parents=True)
        rows = list(pool.map(lambda case: run(args, case), cases))
    counts = Counter(r[0] for r in rows)
    unit = "A" if args.currents else "V"
    budget = args.error_a if args.currents else args.error_v
    probes = (len(rows)*len(TIMES)*4 if args.snapshot_ps is None else
              sum(case[0]+int(args.currents) for case in cases))
    print(json.dumps(dict(unit=unit, methods=counts, probes=probes,
                          trace_rows=len(rows)*6001 if args.wave else 0,
                          worst=[max(r for r in rows if r[0] == m) for m in sorted(counts)])))
    if not all(r[1] <= budget for r in rows):
        raise SystemExit(f"exceeded {budget:g} {unit} budget (case is nodes-seed-mesh-sparse)")


if __name__ == "__main__":
    main()
