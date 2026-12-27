"""Time one generated arithmetic deck from a fresh process. Called by check.py."""
import hashlib
import json
import math
from pathlib import Path
import re
import resource
import subprocess
import sys
import tempfile
import time

from adder import FIRST, case_id

EXTERNAL = ("ngspice", "xyce")


def deck(case, engine, step, rel, absolute, audit, ranks, cap):
    if engine not in EXTERNAL:
        source = case.example(step, rel, absolute, ranks)
        if audit:
            # Probe one past the highest expected count on the deck.
            # An unexpected edge fails even when the final rail is right.
            extra = []
            for j, start, end, _, _ in case.transitions():
                for pin in case.pins:
                    for order in range(1, cap+1):
                        for direction in ("rise", "fall"):
                            name = f"a{pin}w{j}_{direction}{order}"
                            extra.append(f".measure {name} v({pin}) {direction}={order} "
                                         f"level=0.9 from={start}p to={end}p")
            source = source.replace(".end\n", "\n".join([*extra, ".end", ""]))
        return source

    ng = engine == "ngspice"
    # Suppress intrinsic junction currents in the reference level 1 cards.
    lines = ["Static CMOS NAND network",
             *[line[:-1] + " is=1e-30)" if line.startswith(".model") else line
               for line in case.core()]]
    signals = " ".join(f"v({p})" for p in case.pins)
    if ng:
        lines += [f".option klu gmin=1e-20 reltol={rel}", f".save {signals} i(vdd)"]
    else:
        lines += [f".options timeint reltol={rel}", ".options device gmin=1e-20"]
    lines.append(f".tran {step}p {case.stop}p 0 {step}p UIC")
    for name, probe, metric, args, _ in case.queries(ranks):
        if metric == "when":
            event, level, start, end = args.split()
            # Both engines support TD. The reader rejects an edge beyond
            # this window, even if an engine reports one in the next.
            op = f"when {probe}={level[6:]} {event} td={start[5:]}"
        else:
            op = f"{'integ' if metric == 'integral' else metric} {probe} {args}"
        if not ng and metric == "find":
            # Xyce treats |time - AT| < MINVAL as equality. The default
            # 1e-12 could return a sample 1 ps before a requested endpoint.
            op += " minval=1e-21"
        lines.append(f".measure tran m{name} {op}")
    if audit:
        if ng:
            lines += [".control", "run", "set wr_singlescale", "set wr_vecnames",
                      "set numdgt=16", f"wrdata wave {signals}", ".endc"]
        else:
            lines += [f".print tran format=csv precision=16 file=wave {signals}"]
    return "\n".join([*lines, ".end", ""])


def trace_counts(case, path):
    counts = {f"{p}w{j}": [0, 0] for j, *_ in case.transitions() for p in case.pins}
    with path.open() as trace:
        header = next(trace).replace(",", " ").lower().split()
        cols = [header.index("time")] + [header.index(f"v({p})") for p in case.pins]
        last = None
        for raw in trace:
            row = raw.replace(",", " ").split()
            t, *values = [float(row[k]) for k in cols]
            if not all(map(math.isfinite, [t,*values])):
                raise ValueError(f"nonfinite trace row at {t}")
            t *= 1e12
            if last is not None:
                if t <= prev:
                    raise ValueError(f"non-increasing trace {prev}→{t}")
                for p, x, y in zip(case.pins, last, values, strict=True):
                    if x < .9 <= y or x > .9 >= y:
                        when = prev + (t-prev)*(.9-x)/(y-x)
                        j = int((when-FIRST)//case.span)
                        if j >= 0:
                            counts[f"{p}w{j}"][int(x>y)] += 1
            last, prev = values, t
    if last is None or abs(t-case.stop) > 1e-5:
        raise ValueError("missing final trace sample")
    return counts


def execute(engine, exe, label, step, rel, absolute, audit, ranks=None, cap=3):
    start = time.perf_counter_ns()
    case = case_id(label)
    source = deck(case, engine, step, rel, absolute, audit, ranks, cap)
    flags = {"ngspice": ["-n","-b"], "xyce": ["-quiet"], "logic": ["--logic"],
             "generic": ["--generic"]}[engine]
    command = [exe, *flags, "adder.cir"]
    stats, counts = {}, {}
    with tempfile.TemporaryDirectory() as path:
        path = Path(path)
        (path / "adder.cir").write_text(source)
        proc = subprocess.run(command, cwd=path, capture_output=True, text=True, timeout=180)
        text = proc.stdout
        expected = 1 if audit and engine not in EXTERNAL else 0
        if proc.returncode != expected or "Error" in proc.stderr:
            raise ValueError(f"exit {proc.returncode}: {proc.stderr[-350:]} {text[-350:]}")
        if engine in EXTERNAL:
            if engine == "ngspice" and "Using KLU" not in text:
                raise ValueError("expected ngspice KLU")
            if engine == "xyce":
                text = (path/"adder.cir.mt0").read_text()
            pairs = re.findall(r"^m([qcsp][0-9a-z]+)\s*=\s*(\S+)", text.lower(), re.M)
            values = {k:float(v) for k,v in pairs}
            if audit:
                counts = trace_counts(case, path / "wave")
        else:
            data = json.loads(text)
            if data["solve"] != "ok" or data["status"] != ("incomplete" if audit else "ok"):
                raise ValueError(f"solver failed: {text[-350:]}")
            stats = data["stats"]
            values = {}
            for name, probe, op, args, unit in case.queries(ranks):
                q = data["results"][name]
                if q["unit"] != unit or q["status"] != "ok":
                    raise ValueError(f"measurement {name}: {q}")
                values[name] = q["value"]
            if audit:
                for j, *_ in case.transitions():
                    for p in case.pins:
                        base = f"{p}w{j}"
                        counts[base] = []
                        for direction in ("rise", "fall"):
                            statuses = [data["results"][f"a{base}_{direction}{n}"]["status"]
                                        for n in range(1, cap+1)]
                            number = statuses.count("ok")
                            if number == cap or statuses != ["ok"]*number + ["no_crossing_in_window"]*(cap-number):
                                raise ValueError(f"unexpected edges {base} {direction} {statuses}")
                            counts[base].append(number)

    expected = {q[0] for q in case.queries(ranks)}
    if values.keys() != expected or not all(map(math.isfinite, values.values())):
        raise ValueError(f"missing or invalid results {sorted(expected-values.keys())[:5]}")
    return dict(values=values, counts=counts, command=command, stats=stats,
                body_ns=time.perf_counter_ns()-start,
                deck_hash=hashlib.sha256(source.encode()).hexdigest(),
                model_hash=hashlib.sha256("\n".join(line for line in source.splitlines()
                                                     if line.startswith(".model")).encode()).hexdigest(),
                worker_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                child_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)


if __name__ == "__main__":
    try:
        request = json.loads(sys.argv[8]) if len(sys.argv)>8 else {}
        result = execute(*sys.argv[1:7], sys.argv[7] == "audit", **request)
        print(json.dumps(result, allow_nan=False))
    except (ValueError, OSError, KeyError, IndexError, subprocess.SubprocessError) as e:
        sys.exit(str(e))
