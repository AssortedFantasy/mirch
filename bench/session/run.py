"""Cold, repeated edit and changed-topology runs on coupled RC interconnects."""
import argparse
import cmath
import csv
import hashlib
import json
import math
from pathlib import Path
import platform
import re
import resource
import statistics
import subprocess
import sys
import tempfile
from time import perf_counter_ns

FREQ = 1e3
OMEGA = 2j*math.pi*FREQ
NAMES = ("far_re", "far_im", "xtalk_re", "xtalk_im", "drive_re", "drive_im")
BUDGET = [1e-8]*4 + [1e-12]*2


def expected(n, rload, cload, bridge):
    # Symmetric coupled lines diagonalize into even and odd modes. The load
    # is asymmetric, so solve a final two-by-two boundary problem.
    def mode(cap):
        r, y = 1e4/n, OMEGA*cap/n
        theta = 2*cmath.asinh(cmath.sqrt(r*y)/2)
        u = cmath.sinh(n*theta)/cmath.sinh(theta)
        t = cmath.cosh(n*theta)
        # [Vin, Iin] = [[A, B], [C, D]] [Vout, Iload].
        # A*D-B*C = 1, so only A/B, 1/B and D/B are needed.
        return (t + u*r*y/2)/(u*r), 1/(u*r), (t - u*r*y/2)/(u*r)

    a, b, d = mode(1e-8)
    f, g, h = mode(1.6e-8)
    y1, y2 = 1/rload+OMEGA*cload, 1/12000+OMEGA*2e-9
    a += (y1+y2)/2
    f += (y1+y2)/2 + (2/7000 if bridge else 0)
    off = (y1-y2)/2
    det = a*f - off*off
    even = (f*b - off*g)/(2*det)
    odd = (a*g - off*b)/(2*det)
    source = b*even + g*odd - (d+h)/2
    return [x for z in (even+odd, even-odd, source) for x in (z.real, z.imag)]


def cases(question, edits):
    if question == "topology":
        return [(8300., 2e-9, bridge) for bridge in (False, True, False)]
    if question == "cold":
        return [(8300., 2e-9, False)]
    return [(2000 + (1571*i) % 19157, (1 + (349*i) % 1073)*1e-11, False)
            for i in range(edits)]


def network(n, bridge, params=False):
    if params:
        yield ".param rl=8000 cl=1e-9"
    yield "Vdrive x0 0 0 AC 1"
    yield "Vquiet y0 0 0 AC 0"
    r, c, coupling = 1e4/n, 1e-8/n, 3e-9/n
    for i in range(1, n+1):
        for rail in ("x", "y"):
            yield f"R{rail}{i} {rail}{i-1} {rail}{i} {r}"
            yield f"C{rail}{i} {rail}{i} 0 {c}"
        yield f"Cb{i} x{i} y{i} {coupling}"
    yield f"Rload x{n} 0 " + ("{rl}" if params else "8000")
    yield f"Cload x{n} 0 " + ("{cl}" if params else "1e-9")
    yield f"Rquiet y{n} 0 12000"
    yield f"Cquiet y{n} 0 2e-9"
    if bridge:
        yield f"Rpatch x{n} y{n} 7000"


def probes(n):
    return [(probe, mode) for probe in (f"v(x{n})", f"v(y{n})", "i(vdrive)")
            for mode in ("real", "imag")]


def timed(cmd):
    if Path("/usr/bin/time").exists():
        return ["/usr/bin/time", "-f", "%M", "-a", "-o", "rss", *cmd]
    return cmd


def ngspice(exe, n, sweep):
    rows = []
    for group in ([sweep] if not any(b for r,c,b in sweep) else [[s] for s in sweep]):
        lines = ["Coupled pair with asymmetric loads", *network(n, group[0][2]),
                 ".options klu", ".control", "set numdgt=17"]
        names = [f"{mode}({key})" for key, mode in probes(n)]
        for r, c, _ in group:
            lines += [f"alter Rload = {r}", f"alter Cload = {c}", "ac lin 1 1000 1000",
                      "print " + " ".join(names), "destroy all"]
        lines += ["quit", ".endc", ".end"]
        Path("pair.sp").write_text("\n".join(lines)+"\n")
        result = subprocess.run(timed([exe, "-n", "-b", "pair.sp"]), capture_output=True, text=True)
        if result.returncode or "Error" in result.stderr:
            raise RuntimeError(result.stderr[-1000:] or result.stdout[-1000:])
        values = [(name, float(value)) for name, value in
                  re.findall(r"(?m)^((?:real|imag)\(\S+\))\s*=\s*(\S+)", result.stdout)]
        if [name for name,_ in values] != names*len(group):
            raise ValueError("missing ngspice outputs " + result.stdout[-900:])
        rows.extend([[v for _,v in values[i:i+6]] for i in range(0, len(values), 6)])
    return dict(rows=rows)


def xyce(exe, n, sweep):
    rows = []
    for group in ([sweep] if not any(b for r,c,b in sweep) else [[s] for s in sweep]):
        lines = ["Coupled pair with asymmetric loads", *network(n, group[0][2], True),
                 ".data loads rl cl"]
        names = [f"{probe}{part}({node})" for probe, node in
                 (("V", f"X{n}"), ("V", f"Y{n}"), ("I", "VDRIVE")) for part in ("R", "I")]
        lines += [f"+ {r} {c}" for r,c,_ in group]
        lines += [".enddata", ".step data=loads", ".ac LIN 1 1000 1000",
                  ".print AC format=csv precision=16 " + " ".join(names), ".end"]
        path = f"pair{len(rows)}.xy"
        Path(path).write_text("\n".join(lines)+"\n")
        result = subprocess.run(timed([exe, path]), capture_output=True, text=True)
        if result.returncode:
            raise RuntimeError(result.stderr[-1000:] or result.stdout[-1000:])
        with open(path+".FD.csv") as stream:
            file = csv.reader(stream)
            if next(file) != ["FREQ", *names]:
                raise ValueError("unexpected Xyce columns")
            for row in file:
                if float(row[0]) != FREQ:
                    raise ValueError("unexpected Xyce frequency")
                rows.append(list(map(float, row[1:])))
    return dict(rows=rows)


def write_pair(path, n, bridge, params):
    lines = [*network(n, bridge, params), ".ac freq=1k"]
    lines += [f".measure {name} {probe} {metric}"
              for name, (probe, metric) in zip(NAMES, probes(n))]
    Path(path).write_text("\n".join(lines)+"\n")


def client(exe, n, sweep, params, record, batched):
    from itertools import groupby
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "python"))
    from mirch import CaseError, ask_many, study

    rows, times, methods, columns, elapsed = [], [], {}, [], []
    resistance, capacitance = ("rl", "cl") if params else ("Rload.r", "Cload.c")
    # One frozen snapshot per topology. The script timer also counts the
    # Python import and each worker startup, validation and shutdown.
    for bridge, cases in groupby(sweep, key=lambda row: row[2]):
        write_pair("pair.cir", n, bridge, params)
        with study("pair.cir", mirch=exe, record=record) as base:
            designs = (base.edit(resistance, r).edit(capacitance, c) for r, c, _ in cases)
            answers = ask_many(designs) if batched else (design.ask() for design in designs)
            begin = perf_counter_ns()
            for answer in answers:
                if isinstance(answer, CaseError):
                    raise ValueError(str(answer))
                rows.append([answer.value(key, "V" if j < 4 else "A") for j, key in enumerate(NAMES)])
                stats = answer.row["stats"]
                columns.append(stats["factor_columns"])
                elapsed.append(stats["seconds"])
                method = stats["method"]
                methods[method] = methods.get(method, 0) + 1
                if not batched:
                    times.append(perf_counter_ns()-begin)
                    begin = perf_counter_ns()
    return dict(rows=rows, roundtrip_ns=times, methods=methods,
                factor_columns=columns, solver_s=elapsed)


def mirch(exe, mode, n, sweep, params):
    rows, times, methods, columns, elapsed = [], [], {}, [], []
    cmd = [exe, "--batch"]
    if mode != "fresh":
        cmd.append("--reuse")
    if mode == "generic":
        cmd.append("--generic")
    use_snapshot = mode in ("frozen", "generic")
    previous = None
    with subprocess.Popen(timed(cmd), stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          text=True) as worker:
        for i, (r, c, bridge) in enumerate(sweep):
            begin = perf_counter_ns()
            path = "pair.cir"
            if previous != bridge:
                write_pair(path, n, bridge, params)
            elif use_snapshot:
                path = "-"
            previous = bridge
            fields = f"rl={r} cl={c}" if params else f"Rload.r={r} Cload.c={c}"
            worker.stdin.write(f"{i} {path} {fields}\n")
            worker.stdin.flush()
            row = json.loads(worker.stdout.readline())
            if row.get("case") != str(i) or row.get("status") != "ok":
                raise ValueError(f"case {i} failed {row}")
            measurements = row["results"]
            for j, name in enumerate(NAMES):
                if measurements[name]["unit"] != ("V" if j < 4 else "A"):
                    raise ValueError(f"case {i} wrong unit {measurements[name]}")
            rows.append([measurements[name]["value"] for name in NAMES])
            stats = row["stats"]
            columns.append(stats["factor_columns"])
            elapsed.append(stats["seconds"])
            method = stats["method"]
            methods[method] = methods.get(method, 0) + 1
            times.append(perf_counter_ns()-begin)
        worker.stdin.close()
        if worker.wait():
            raise ValueError("batch failed")
    return dict(rows=rows, roundtrip_ns=times, methods=methods,
                factor_columns=columns, solver_s=elapsed)


def worker(mode, exe, n, question, edits, params):
    sweep = cases(question, int(edits))
    if mode == "ngspice":
        record = ngspice(exe, int(n), sweep)
    elif mode == "xyce":
        record = xyce(exe, int(n), sweep)
    elif mode.startswith("client"):
        record = client(exe, int(n), sweep, params == "yes",
                        mode.endswith("-record"), "-batch" in mode)
    else:
        record = mirch(exe, mode, int(n), sweep, params == "yes")
    record["simulator_rss_kib"] = (max(map(int, Path("rss").read_text().splitlines()))
                                   if Path("rss").exists() else
                                   resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
    record["worker_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(json.dumps(record, allow_nan=False))


def score(rows, n, sweep):
    if len(rows) != len(sweep):
        raise ValueError(f"found {len(rows)} answers for {len(sweep)} cases")
    errors = []
    for i, (row, case) in enumerate(zip(rows, sweep)):
        if len(row) != len(NAMES) or not all(map(math.isfinite, row)):
            raise ValueError(f"malformed answer {i} {row}")
        errors.append([y-x for y,x in zip(row, expected(n, *case))])
    ratios = [(abs(e)/BUDGET[j], i, j) for i, err in enumerate(errors) for j,e in enumerate(err)]
    ratio, i, j = max(ratios)
    return dict(errors=errors, worst_ratio=ratio, worst_case=i, worst_metric=NAMES[j],
                status="ok" if ratio <= 1 else "over_budget")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--ngspice", type=Path)
    parser.add_argument("--xyce", type=Path)
    parser.add_argument("--modes", nargs="+", default=["fresh", "generic", "live", "frozen"],
                        choices=["fresh", "generic", "live", "frozen", "client", "client-record",
                                 "client-batch", "client-batch-record"])
    parser.add_argument("--questions", nargs="+", default=["cold", "sweep", "topology"],
                        choices=["cold", "sweep", "topology"])
    parser.add_argument("--n", type=int, default=1000)
    parser.add_argument("--edits", type=int, default=256)
    parser.add_argument("--params", action="store_true")
    parser.add_argument("--repeat", type=int, default=1)
    parser.add_argument("--out", type=Path, default=Path("out/session.jsonl"))
    args = parser.parse_args()
    if min(args.n, args.repeat, args.edits) <= 0:
        parser.error("sizes must be positive")
    engines = {name: args.mirch.resolve() for name in args.modes}
    if args.ngspice:
        engines["ngspice"] = args.ngspice.resolve()
    if args.xyce:
        engines["xyce"] = args.xyce.resolve()
    script = Path(__file__).resolve()
    meta = dict(argv=sys.argv, platform=platform.platform(), python=platform.python_version(),
                binary_sha256={e: hashlib.sha256(p.read_bytes()).hexdigest() for e,p in engines.items()},
                script_sha256=hashlib.sha256(script.read_bytes()).hexdigest(), n=args.n,
                names=NAMES, abs_tolerance=BUDGET, params=args.params)
    if any(key.startswith("client") for key in engines):
        package = script.parents[2] / "python/mirch"
        meta["client_sha256"] = {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                                 for p in sorted(package.glob("*.py"))}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    ok = True
    with args.out.open("w") as out:
        print(json.dumps(meta), file=out)
        for question in args.questions:
            sweep = cases(question, args.edits)
            for repeat in range(args.repeat):
                for mode, exe in engines.items():
                    record = dict(mode=mode, question=question, repeat=repeat, cases=sweep)
                    with tempfile.TemporaryDirectory() as temp:
                        cmd = [sys.executable, "-S", str(script), "worker", mode, str(exe), str(args.n),
                               question, str(args.edits), "yes" if args.params else "no"]
                        begin = perf_counter_ns()
                        child = subprocess.run(cmd, cwd=temp, capture_output=True, text=True)
                        record["wall_ns"] = perf_counter_ns()-begin
                    try:
                        if child.returncode:
                            raise ValueError(child.stderr[-800:])
                        record.update(json.loads(child.stdout))
                        record.update(score(record["rows"], args.n, sweep))
                    except (KeyError, ValueError, TypeError) as exc:
                        record.update(status="failed", reason=str(exc))
                    print(json.dumps(record, allow_nan=False), file=out, flush=True)
                    ok &= record["status"] == "ok"
                    if record["status"] == "failed":
                        print(mode, question, record["reason"], file=sys.stderr)
                        continue
                    times = record.get("roundtrip_ns", [])[1:]
                    warm = (f"  warm {statistics.median(times)/1e3:.1f} us"
                            if question == "sweep" and times else "")
                    print(f"{mode:8} {question:9} {record['wall_ns']/1e6:9.2f} ms"
                          f"  {record['simulator_rss_kib']/1024:7.1f} MiB"
                          f"  error/budget {record['worst_ratio']:.3g}{warm}"
                          f"  {record.get('methods', {})}", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    if sys.argv[1:2] == ["worker"]:
        worker(*sys.argv[2:])
    else:
        sys.exit(main())
