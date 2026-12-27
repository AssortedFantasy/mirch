"""Time whole-script AC sweeps and check the solution by independent spatial modes."""
import cmath
import csv
import json
import math
from pathlib import Path
import resource
import subprocess
import sys
import time


def modes(n, lanes, hz, bridge):
    """Diagonalize the transverse coupling and propagate each mode in closed form."""
    values = [0j] * 4
    r = 1000 / n
    for k in range(lanes):
        theta = math.pi*k/lanes
        near = math.sqrt((2 if k else 1)/lanes)*math.cos(theta/2)
        far = (-1)**k * near
        y = 1j * math.tau * hz * 1e-9 / n * (2 - math.cos(theta))
        h = 2*cmath.asinh(cmath.sqrt(r*y)/2)

        def back(count, v, i):
            # Raise [[1+ry,r],[y,1]] to count using its unit determinant.
            a = cmath.cosh(count*h)
            b = cmath.sinh(count*h)/cmath.sinh(h)
            d = r*y*b/2
            return (a+d)*v + b*r*i, b*y*v + (a-d)*i

        v, i = back(n - n//3, 1, 0)
        if bridge and k % 2:
            i += 2*v/330
        v, i = back(n//3, v, i)
        for j, value in enumerate((near, far, -near*i, far*i)):
            values[j] += near*value/v
    return values


def circuit(n, lanes, bridge):
    lines = ["V0 t0_0 0 0 ac 1"]
    for j in range(1, lanes):
        lines.append(f"V{j} 0 t{j}_0 0 ac 0")
    for k in range(1, n+1):
        for j in range(lanes):
            lines += [f"R{j}_{k} t{j}_{k-1} t{j}_{k} {1000/n}",
                      f"C{j}_{k} t{j}_{k} 0 {1e-9/n}"]
            if j:
                lines.append(f"Cc{j}_{k} t{j-1}_{k} t{j}_{k} {5e-10/n}")
    if bridge:
        for j in range(lanes//2):
            lines.append(f"Rb{j} t{j}_{n//3} t{lanes-1-j}_{n//3} 330")
    return "\n".join(lines) + "\n"


def external(kind, exe, grid, deck, probes):
    body = "Coupled bus\n" + deck
    path = Path("bus.cir")
    if kind == "ngspice":
        path.write_text(body + f""".options klu
.ac {grid}
.control
set numdgt=17
set wr_singlescale
run
wrdata bus.txt {" ".join(probes)}
quit
.endc
.end
""")
        log = subprocess.check_output([exe, "-n", "-b", path], text=True)
        if "Using KLU as Direct Linear Solver" not in log:
            raise ValueError("KLU not enabled")
        data = Path("bus.txt")
        points = [list(map(float, line.split())) for line in data.read_text().splitlines()]
    else:
        fields = " ".join(f"{p[0]}{part}{p[1:]}" for p in probes for part in "ri")
        path.write_text(body + f".ac {grid}\n.print ac format=csv precision=16 {fields}\n.end\n")
        subprocess.run([exe, path], check=True, stdout=subprocess.DEVNULL)
        data = Path("bus.cir.FD.csv")
        with data.open() as f:
            rows = csv.reader(f)
            next(rows)
            points = [list(map(float, line)) for line in rows]
    data.unlink()
    return points


def frequencies(case):
    return [10**(1+j/16) for j in range(1 if case == "cold" else 113)]


def variants(case):
    return (False, True, False) if case == "edit" else (False,)


def worker(exe, kind, case, n, lanes):
    probes = (f"v(t0_{n})", f"v(t{lanes-1}_{n})", "i(V0)", f"i(V{lanes-1})")
    points, requests, methods = [], [], {}
    grid = "lin 1 10 10" if case == "cold" else "dec 16 10 100Meg"
    hz = frequencies(case)
    for j, bridge in enumerate(variants(case)):
        deck = circuit(n, lanes, bridge)
        if kind in ("ngspice", "xyce"):
            points.extend(external(kind, exe, grid, deck, probes))
            continue
        path = Path(f"bus{j}.cir")
        queries = [f".measure p{i}{part} {p} {part}" for i, p in enumerate(probes)
                   for part in ("real", "imag")]
        path.write_text(deck + ".ac freq=10\n" + "\n".join(queries) + "\n.end\n")
        for k, f in enumerate(hz):
            requests.append(f"{len(requests)} {'-' if k else path} ac.freq={f}\n")
    if requests:
        out = subprocess.check_output([exe, "--stream", "--reuse"], text=True,
                                      input="".join(requests))
        for i, line in enumerate(out.splitlines()):
            obj = json.loads(line)
            if obj["case"] != str(i) or obj["status"] != "ok":
                raise ValueError(obj)
            method = obj["stats"]["method"]
            methods[method] = methods.get(method, 0) + 1
            point = [hz[i % len(hz)]]
            for j in range(len(probes)):
                for part in ("real", "imag"):
                    entry = obj["results"][f"p{j}{part}"]
                    if entry["unit"] != ("V" if j < 2 else "A") or entry["status"] != "ok":
                        raise ValueError(entry)
                    point.append(entry["value"])
            points.append(point)
    return dict(points=points, methods=methods,
                peak_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)


def score(n, lanes, case, points):
    hz = frequencies(case)
    expected = [(f, modes(n, lanes, f, b)) for b in variants(case) for f in hz]
    errors = [0., 0.]
    for i, ((f, values), row) in enumerate(zip(expected, points, strict=True)):
        if len(row) != 9 or not math.isclose(row[0], f, rel_tol=1e-12):
            raise ValueError(f"point {i} at {row[0]}, expected {f} Hz and 4 phasors")
        for j, value in enumerate(values):
            err = abs(complex(*row[1+2*j:3+2*j]) - value)
            if not err <= (1e-7 if j < 2 else 1e-10):
                raise ValueError(f"point {i}, probe {j}, complex error {err}")
            errors[j//2] = max(errors[j//2], err)
    if case == "edit":
        if points[:len(hz)] != points[2*len(hz):]:
            raise ValueError("undo failed to restore observations")
        if abs(points[0][3] - points[len(hz)][3]) < .01:
            raise ValueError("bridge changed quiet wire by less than 10 mV at 10 Hz")
    return dict(error_v=errors[0], error_a=errors[1])


def main():
    import argparse
    import hashlib
    import statistics
    import tempfile

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    for kind in ("baseline", "ngspice", "xyce"):
        ap.add_argument("--"+kind, type=Path)
    ap.add_argument("--sections", type=int, default=512)
    ap.add_argument("--lanes", type=int, default=8)
    ap.add_argument("--runs", type=int, default=3)
    ap.add_argument("--output", type=Path, help="optional new JSONL file to keep all points")
    args = ap.parse_args()
    n, lanes = args.sections, args.lanes
    if n < 3 or lanes < 2 or args.runs < 1:
        ap.error("need >=3 sections, >=2 lanes and >=1 run")
    engines = {k: getattr(args,k).resolve() for k in ("mirch", "baseline", "ngspice", "xyce")
               if getattr(args,k)}
    hashes = {k: hashlib.sha256(exe.read_bytes()).hexdigest() for k, exe in engines.items()}
    records = args.output.open("x") if args.output else None
    for case in ("cold", "sweep", "edit"):
        trials = {k: [] for k in engines}
        for rep in range(args.runs):
            for kind in (engines if rep % 2 == 0 else reversed(engines)):
                cmd = [sys.executable, "-S", str(Path(__file__).resolve()), "--worker",
                       str(engines[kind]), kind, case, str(n), str(lanes)]
                with tempfile.TemporaryDirectory() as tmp:
                    t0 = time.perf_counter_ns()
                    raw = subprocess.check_output(cmd, text=True, timeout=180, cwd=tmp)
                    wall = time.perf_counter_ns()-t0
                row = dict(**json.loads(raw), kind=kind, case=case, wall_ns=wall,
                           sha256=hashes[kind], rep=rep, sections=n, lanes=lanes)
                if records:
                    print(json.dumps(row), file=records, flush=True)
                row.update(score(n, lanes, case, row["points"]))
                trials[kind].append(row)
        for kind, rows in trials.items():
            times = [r["wall_ns"]/1e6 for r in rows]
            print(json.dumps(dict(case=case, kind=kind, median_ms=statistics.median(times),
                 range_ms=[min(times),max(times)], methods=rows[0]["methods"],
                 **{k: max(r[k] for r in rows) for k in ("peak_kib","error_v","error_a")})),
                 flush=True)
    if records:
        records.close()


if __name__ == "__main__":
    if sys.argv[1:2] == ["--worker"]:
        print(json.dumps(worker(*sys.argv[2:5], int(sys.argv[5]), int(sys.argv[6]))))
    else:
        main()
