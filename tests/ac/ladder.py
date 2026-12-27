"""Interleave fresh-process AC ladder runs and emit one JSON record per trial."""

import argparse
import cmath
import csv
import hashlib
import json
import os
from pathlib import Path
import random
import resource
import subprocess
import sys
import tempfile
import time


FREQ = "159154.94309189534"


def reference(n, stride=0):
    if stride:
        # Normalize a trial terminal voltage by marching KCL from the load.
        v, i = 1, 0
        for k in range(n, 0, -1):
            i += v * (1e-3j/n + (1e-7 if k < n and k % stride == 0 else 0))
            v += (1000/n)*i
        return 1/v, -i/v
    # r=1k/n, c=1n/n. Difference equation v[k-1]+v[k+1]=(2+j/n²)v[k],
    # v[0]=1 and open end v[n+1]=v[n]. Avoid subtracting near-equal terms.
    h = 2 * cmath.asinh(cmath.sqrt(1j) / (2*n))
    denom = cmath.cosh((n+0.5) * h)
    v = cmath.cosh(0.5*h) / denom
    i = -(2*n/1000) * cmath.sinh(n*h) * cmath.sinh(0.5*h) / denom
    return v, i


def generate(path, n, engine, stride):
    with path.open("w", encoding="ascii") as f:
        if engine in ("ngspice", "xyce"):
            f.write("RC ladder\n")
        f.write("Vin n0 0 0 ac 1\n")
        r, c = str(1000/n), str(1e-9/n)
        if engine.startswith("compact"):
            f.write(f".cascade bus n0 n{n} sections={n} r={r} c={c}\n")
        else:
            for k in range(1, n+1):
                f.write(f"R{k} n{k-1} n{k} {r}\nC{k} n{k} 0 {c}\n")
        if stride:
            for k in range(stride, n, stride):
                if engine.startswith("compact"):
                    f.write(f".tap bus {k} n{k}\n")
                f.write(f"Rs{k} n{k} 0 10Meg\n")
        if engine == "ngspice":
            f.write(f""".options klu
.control
set numdgt=17
ac lin 1 {FREQ} {FREQ}
print real(v(n{n})) imag(v(n{n})) real(i(Vin)) imag(i(Vin))
quit
.endc
""")
        elif engine == "xyce":
            f.write(f""".ac lin 1 {FREQ} {FREQ}
.print ac format=csv precision=16 VR(n{n}) VI(n{n}) IR(Vin) II(Vin)
""")
        else:
            f.write(f""".ac freq={FREQ}
.measure vr v(n{n}) real
.measure vi v(n{n}) imag
.measure ir i(Vin) real
.measure ii i(Vin) imag
""")
        f.write(".end\n")


def consume(path, n, engine, stdout):
    if engine == "ngspice":
        if "Using KLU as Direct Linear Solver" not in stdout:
            raise ValueError("KLU unavailable")
        names = [f"real(v(n{n}))", f"imag(v(n{n}))", "real(i(vin))", "imag(i(vin))"]
        data = dict(line.split(" = ", 1) for line in stdout.splitlines() if " = " in line)
        return [float(data[name]) for name in names]
    if engine == "xyce":
        with path.with_suffix(".cir.FD.csv").open() as f:
            row, = csv.DictReader(f)
        if float(row["FREQ"]) != float(FREQ):
            raise ValueError("wrong frequency")
        return [float(row[key]) for key in (f"VR(N{n})", f"VI(N{n})", "IR(VIN)", "II(VIN)")]
    data = json.loads(stdout)
    expected = {"tree": "ac-tree", "compact": "ac-cascade-tree", "generic": "ac",
                "compact-generic": "ac-cascade"}[engine]
    if data["status"] != "ok" or data["stats"]["method"] != expected:
        raise ValueError(data)
    return [data["results"][key]["value"] for key in ("vr", "vi", "ir", "ii")]


def worker(n, engine, exe, stride):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "ladder.cir"
        generate(path, n, engine, int(stride))
        flags = {"generic": ["--generic"], "compact-generic": ["--generic"],
                 "ngspice": ["-n", "-b"]}.get(engine, [])
        proc = subprocess.run([exe, *flags, path.name], cwd=tmp, capture_output=True, text=True,
                              timeout=120)
        try:
            proc.check_returncode()
            values = consume(path, n, engine, proc.stdout)
        except Exception:
            print(proc.stdout[-1000:], proc.stderr[-1000:], file=sys.stderr)
            raise
        print(json.dumps(dict(values=values, child_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss),
                         allow_nan=False))


def benchmark():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--ngspice", type=Path)
    parser.add_argument("--xyce", type=Path)
    parser.add_argument("--sizes", type=int, nargs="+", default=[10000, 100000])
    parser.add_argument("--reps", type=int, default=3)
    parser.add_argument("--compact", action="store_true", help="also time a .cascade input")
    parser.add_argument("--compact-only", action="store_true", help="avoid all O(N) deck expansion")
    parser.add_argument("--tap-strides", type=int, nargs="+", default=[0],
                        help="add a 10 MΩ load every K sections, 0 for unloaded")
    parser.add_argument("--skip-generic", action="store_true", help="time selected methods only")
    args = parser.parse_args()
    if min(args.tap_strides) < 0:
        parser.error("tap stride must be nonnegative")
    if args.compact_only and (args.ngspice or args.xyce):
        parser.error("reference engines need explicit decks")
    if min(args.sizes) < 32 or args.reps < 1:
        parser.error("need >=32 sections and >=1 repetition")
    engines = {"generic": args.mirch, "tree": args.mirch}
    if args.skip_generic:
        del engines["generic"]
    if args.compact_only:
        engines = {"compact": args.mirch}
    elif args.compact:
        engines["compact"] = args.mirch
    if "compact" in engines and not args.skip_generic:
        engines["compact-generic"] = args.mirch
    if args.ngspice:
        engines["ngspice"] = args.ngspice
    if args.xyce:
        engines["xyce"] = args.xyce
    hashes = {name: hashlib.sha256(exe.read_bytes()).hexdigest() for name, exe in engines.items()}
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    rng = random.Random(710)
    failed = False
    for repetition in range(args.reps):
        jobs = [(n, engine, stride) for n in args.sizes for engine in engines
                for stride in args.tap_strides]
        rng.shuffle(jobs)
        for n, engine, stride in jobs:
            voltage, current = reference(n, stride)
            row = dict(engine=engine, sections=n, rep=repetition, sha256=hashes[engine])
            if stride:
                row["stride"] = stride
            command = [sys.executable, __file__, "worker", str(n), engine,
                       engines[engine].resolve(), str(stride)]
            start = time.perf_counter_ns()
            proc = subprocess.run(command, capture_output=True, text=True, env=env)
            row["ns"] = time.perf_counter_ns() - start
            if proc.returncode:
                row.update(status="failed", error=proc.stderr[-2000:])
            else:
                row.update(json.loads(proc.stdout))
                vr, vi, ir, ii = row["values"]
                ev = abs(complex(vr, vi) - voltage)
                ei = abs(complex(ir, ii) - current)
                row.update(error_V=ev, error_A=ei,
                           status="ok" if ev <= 1e-7 and ei <= 1e-10 else "wrong")
            failed |= row["status"] != "ok"
            print(json.dumps(row), flush=True)
    return failed


if __name__ == "__main__":
    if sys.argv[1:2] == ["worker"]:
        worker(int(sys.argv[2]), *sys.argv[3:])
    else:
        sys.exit(benchmark())
