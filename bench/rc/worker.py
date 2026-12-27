"""Timed script. Write decks, run the engine(s), consume results and exit."""

import json
import re
import resource
import subprocess
import sys
from time import perf_counter_ns

# Each case is (resistance in ohms, number of branches, capacitors in pF).
BASE = (1000, 1, [1000])
CASES = {
    "cold": [BASE],
    "wide": [(1000, 1024, [1000])],
    "parameter": [(r, 1, [1000]) for r in (1000, 2000, 500, 1000)],
    "topology": [(1000, n, [1000]) for n in (1, 2, 4, 1)],
    "split": [BASE, (1000, 1, [500, 500]), (1000, 1, [500, 750])],
}


ENV = dict(PATH="/usr/bin:/bin", LC_ALL="C", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           NGSPICE_MEAS_PRECISION="16")
inputs = []


def write(name, lines):
    with open(name, "w", encoding="ascii") as f:
        text = "\n".join(lines) + "\n"
        f.write(text)
    inputs.append((name, text))


def circuit(case):
    r, n, capacitors = case
    lines = ["V1 in 0 1"]
    for j in range(1, n + 1):
        lines.append(f"R{j} in o{j} {r}")
        for k, c in enumerate(capacitors):
            lines.append(f"C{j}x{k} o{j} 0 {c}p ic=0")
    return lines


def probes(n):
    for j in range(1, n + 1):
        yield f"t{j}", f"v(o{j})", "s"
        yield f"vout{j}", f"v(o{j})", "V"
    yield "isrc", "i(V1)", "A"


def measure(n, native=False):
    for name, signal, unit in probes(n):
        if native:
            spec = "rise=1 level=0.5" if unit == "s" else "at=1u"
            yield f".measure {name} {signal} {spec}"
        elif unit == "s":
            yield f"tran {name} when {signal}=0.5 rise=1"
        else:
            yield f"tran {name} find {signal} at=1u"


def mirch(engine, cases, batch, parameters, step, rtol):
    args = ["--generic"] if engine == "generic" else []
    requests = []
    for i, (r, n, caps) in enumerate(cases):
        path = f"rc{0 if parameters else i}.cir"
        if not parameters or i == 0:
            write(path, [*circuit((r, n, caps)), f".tran to=5u init=given maxstep={step} rtol={rtol}",
                         *measure(n, native=True)])
        requests.append(f"c{i} {path}" + (f" R1.r={r}" if parameters else ""))
    if batch:
        stdin = "\n".join(requests) + "\n"
        inputs.append(("stdin", stdin))
        return [*args, "--batch"], stdin
    return [*args, path], None


def ngspice(cases, parameters, step, rtol, control):
    def deck(case):
        return ["RC", *circuit(case), f".tran 1n 5u 0 {step} UIC", f".option klu reltol={rtol}"]

    if not control and len(cases) == 1:
        # Native .measure is much faster than a sequence of interactive meas commands.
        lines = deck(cases[0]) + [f".measure {m}" for m in measure(cases[0][1])]
        write("rc.cir", lines + [".measure tran tstop max time", ".end"])
        return ["-n", "-b", "rc.cir"], None
    reload = len(cases) > 1 and not parameters
    lines = ["RC topology"] if reload else deck(cases[0])
    lines.append(".control")
    for i, case in enumerate(cases):
        if reload:
            write(f"load{i}.cir", deck(case) + [".end"])
            lines.append(f"source load{i}.cir")
        if parameters:
            lines.append(f"alter R1={case[0]}")
        lines.append("run")
        lines.extend(f"meas {m}" for m in measure(case[1]))
        lines.extend(["let tstop = time[length(time)-1]", "print tstop"])
        if reload:
            lines.append("remcirc")
    write("rc.cir", lines + ["quit", ".endc", ".end"])
    return ["-n", "-b", "rc.cir"], None


def xyce(cases, step, rtol):
    lines = ["RC", *circuit(cases[0]), f".tran 1n 5u 0 {step} UIC", f".options timeint reltol={rtol}"]
    if len(cases) > 1:
        lines.append(".step R1:R list " + " ".join(str(c[0]) for c in cases))
    lines.extend(f".measure {m} precision=16" for m in measure(cases[0][1]))
    write("rc.cir", lines + [".end"])
    return ["-quiet", "rc.cir"], None


def parse_reference(engine, stdout, cases):
    if engine != "xyce" and stdout.count("Using KLU as Direct Linear Solver") != len(cases):
        raise ValueError("ngspice did not confirm KLU for every case")
    ends = re.findall(r"(?:^tstop|Measure End Time)\s*=\s*(\S+)", stdout, re.M)
    expected = len(cases) if engine != "xyce" else sum(c[1] for c in cases)
    if len(ends) != expected or not all(abs(float(t) - 5e-6) < 1e-15 for t in ends):
        raise ValueError(f"missing or truncated transient, end times {ends}")
    fields = re.findall(r"^(t\d+|vout\d+|isrc)\s*=\s*(\S+)", stdout, re.M | re.I)
    names = [k for case in cases for k, _, _ in probes(case[1])]
    if [key.lower() for key, _ in fields] != names:
        raise ValueError(f"missing or misordered measurements, expected {names}, got {fields}")
    it = iter(fields)
    return [{k: float(next(it)[1]) for k, _, _ in probes(c[1])} for c in cases]


def parse_mirch(stdout, cases, batch):
    records = [json.loads(line) for line in stdout.splitlines()]
    if len(records) != len(cases):
        raise ValueError("wrong case count")
    values = []
    for i, (record, case) in enumerate(zip(records, cases)):
        if batch and record["case"] != f"c{i}":
            raise ValueError("wrong case ID")
        if record["solve"] != "ok" or record["status"] != "ok":
            raise ValueError(f"failed case {record}")
        row = {}
        for k, _, unit in probes(case[1]):
            result = record["results"][k]
            if result["status"] != "ok" or result["unit"] != unit:
                raise ValueError(f"invalid {k} result {result}")
            row[k] = result["value"]
        values.append(row)
    return values, [r.get("stats") for r in records]


def run(engine, exe, path, step, rtol):
    start = perf_counter_ns()
    scenario = path.removesuffix("-fresh")
    cases = CASES[scenario]
    batch = path == scenario and len(cases) > 1
    if engine == "xyce" and scenario != "parameter":
        batch = False  # Xyce .step varies values, not the number of devices.
    rows, commands, counters, elapsed = [], [], [], []
    for group in ([cases] if batch else [[case] for case in cases]):
        parameters = batch and scenario == "parameter"
        if engine in ("ngspice", "ng-control"):
            args, stdin = ngspice(group, parameters, step, rtol, engine == "ng-control")
        elif engine == "xyce":
            args, stdin = xyce(group, step, rtol)
        else:
            args, stdin = mirch(engine, group, batch, parameters, step, rtol)
        commands.append([exe, *args])
        result = subprocess.run(commands[-1], input=stdin, text=True, capture_output=True, timeout=15)
        if result.returncode:
            raise ValueError(f"exit {result.returncode}: {result.stderr[-500:]} {result.stdout[-500:]}")
        if engine in ("ngspice", "ng-control", "xyce"):
            if re.search(r"(?i)\b(?:error|aborted|fatal)\b", result.stderr):
                raise ValueError(result.stderr[-500:])
            rows.extend(parse_reference(engine, result.stdout, group))
        else:
            values, stats = parse_mirch(result.stdout, group, batch)
            rows.extend(values)
            counters.extend(stats)
        elapsed.append(perf_counter_ns() - start)
    print(json.dumps(dict(inputs=inputs, rows=rows, commands=commands, stats=counters, consumed_ns=elapsed,
                          rss_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss),
                     allow_nan=False))


if __name__ == "__main__":
    run(*sys.argv[1:])
