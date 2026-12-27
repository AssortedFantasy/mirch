"""Independent checks for the fixed-card disturbance fixtures, all times in ps."""

from dataclasses import dataclass
import math
import os
from pathlib import Path
import struct
import subprocess
import tempfile

N = ".model ndev nmos (level=1 vto=0.45 kp=200u lambda=0.04)"
P = ".model pdev pmos (level=1 vto=-0.45 kp=100u lambda=0.04)"


@dataclass
class Observation:
    start: float
    peak: float
    peak_time: float
    entry: float
    recovery: float
    pulses: int
    final: float


def stimulus(wave, t):
    for (a, x), (b, y) in zip(wave, wave[1:]):
        if a <= t <= b:
            return x + (y-x)*(t-a)/(b-a)
    return wave[-1][1]


def number(text):
    scales = {"p": 1e-12, "f": 1e-15, "u": 1e-6, "k": 1e3}
    if text[-1] in scales:
        return float(text[:-1])*scales[text[-1]]
    return float(text)


def read(deck, step):
    # Read the actual serialized deck. Reject any extension to this subset.
    if N not in deck.splitlines() or P not in deck.splitlines():
        raise ValueError("only the two fixed synthetic cards are supported")
    sources = {"0": [(0, 0.)]}
    gates, wires, caps, nodes = [], [], [], {}
    stop = None
    for line in deck.splitlines():
        if not line or line in (N, P) or line.startswith("*"):
            continue
        name, a, b, *rest = line.split()
        if name == ".tran":
            stop = number(a.removeprefix("to="))*1e12
            continue
        nodes[a] = nodes[b] = None
        if name[0] == "V" and b == "0" and a not in sources:
            if len(rest) == 1:
                sources[a] = [(0, number(rest[0]))]
            else:
                if not rest[0].startswith("pwl(") or not rest[-1].endswith(")"):
                    raise ValueError(line)
                data = [number(v) for v in " ".join(rest)[4:-1].split()]
                sources[a] = [(round(t*1e12, 9), v) for t, v in zip(data[::2], data[1::2])]
        elif name[0] in "CR" and len(rest) == 1 and a != b:
            if name[0] == "C":
                caps.append((a,b,number(rest[0])*1e15))
            else:
                wires.append((a,b,number(rest[0])*1e-3))
        elif name[0] == "M":
            s, bulk, model, w, l = rest
            nodes[s] = None
            if s != bulk or model not in ("ndev", "pdev"):
                raise ValueError(line)
            sign, kp = (1,.2) if model == "ndev" else (-1,.1)
            gates.append((a,b,s,sign,kp*number(w.removeprefix("w="))/number(l.removeprefix("l="))))
        else:
            raise ValueError(f"unsupported reference device {line}")
    dynamic = [node for node in nodes if node not in sources]
    ids = {node: i for i, node in enumerate([*dynamic, *sources])}
    # Static initial rails are derived just from the driven inputs. The
    # numerical reference separately checks every KCL row against them.
    initial = {k: v[0][1] for k,v in sources.items()}
    while len(initial) < len(ids):
        prev = len(initial)
        for a,b,_ in wires:
            if a in initial:
                initial[b] = initial[a]
            if b in initial:
                initial[a] = initial[b]
        for d,g,s,sign,_ in gates:
            if g in initial and s in initial and sign*(initial[g]-initial[s]) > .45:
                initial[d] = initial[s]
        if prev == len(initial):
            raise ValueError("unknown initial rail")
    knots = sorted({0,stop} | {t for v in sources.values() for t,_ in v if t < stop})
    rows = [[len(dynamic), len(sources), len(gates), len(wires), len(caps), len(knots)-1, step],
            [initial[node] for node in dynamic]]
    rows += [[ids[d],ids[g],ids[s],sign,beta] for d,g,s,sign,beta in gates]
    rows += [[ids[a],ids[b],value] for a,b,value in wires+caps]
    for a,b in zip(knots, knots[1:]):
        vals = [stimulus(w, t) for w in sources.values() for t in (a,b)]
        rows.append([a,b,*vals])
    return dynamic, "\n".join(" ".join(map(str,row)) for row in rows) + "\n"


def rk4(deck, watch, exe, step):
    names, manifest = read(deck, step)
    proc = subprocess.run([exe], text=True, input=manifest, capture_output=True, timeout=300)
    if proc.returncode:
        raise RuntimeError(f"RK4 {proc.returncode} {proc.stderr[:200]}")
    data = {}
    for name, line in zip(names, proc.stdout.splitlines(), strict=True):
        if name in watch:
            row = [float(s) for s in line.split()]
            data[name] = Observation(*row[:5], int(row[5]), row[6])
    if set(data) != set(watch):
        raise ValueError("RK4 watch mismatch")
    return data


def ngdeck(deck, watch, step, tol, method="trap"):
    """Minimize level-1 extensions absent from the ideal equation check."""
    if method not in ("gear","trap"):
        raise ValueError("unknown ngspice integration method")
    method_option = "method=gear " if method == "gear" else ""
    dev, analysis = deck.split(".tran ")
    stop = analysis.split()[0].removeprefix("to=")
    dev = dev.replace("lambda=0.04)", "lambda=0.04 is=1e-45)")
    save = "\n".join(".save " + " ".join(f"v({name})" for name in watch[i:i+20])
                     for i in range(0, len(watch), 20))
    return f"""Quiet CMOS bank
.option klu {method_option}gmin=1e-20 reltol={tol} abstol=1e-14 vntol=1e-10
{dev}{save}
.tran {step}p {stop} 0 {step}p
.end
""", number(stop)


def simulate_ng(deck, watch, exe, step, tol, method="trap"):
    data, stop = ngdeck(deck, watch, step, tol, method)
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp)
        (root / "in.cir").write_text(data)
        proc = subprocess.run([exe, "-n", "-b", "-r", "out.raw", "in.cir"], cwd=temp,
                              env={**os.environ, "OMP_NUM_THREADS": "1"},
                              capture_output=True, text=True, timeout=300)
        if proc.returncode or "Using KLU" not in proc.stdout:
            raise RuntimeError(f"ngspice {proc.returncode} {proc.stderr[:300]} {proc.stdout[-300:]}")
        with (root / "out.raw").open("rb") as stream:
            header = []
            while (line := stream.readline()) and line.strip() != b"Binary:":
                header.append(line.decode().strip())
            count = int(next(line.split(":")[1] for line in header if line.startswith("No. Points:")))
            columns = [s.split()[1] for s in header[header.index("Variables:")+1:]]
            row = struct.Struct("=" + "d"*len(columns))
            if columns[0] != "time" or set(columns[1:]) != {f"v({w})" for w in watch}:
                raise ValueError(f"ngspice unexpected output {columns[:8]}")
            previous, volt = 0., []
            names = [col[2:-1] for col in columns[1:]]
            stats = []
            for i in range(count):
                time, *values = row.unpack(stream.read(row.size))
                if not math.isfinite(time) or i and time <= previous:
                    raise ValueError("invalid ngspice grid")
                if i == 0:
                    stats = [Observation(value,0.,0.,-1.,-1.,0,value) for value in values]
                for j, (v, obs) in enumerate(zip(values,stats)):
                    if not math.isfinite(v):
                        raise ValueError("nonfinite ngspice voltage")
                    high = obs.start > .9
                    deviation = obs.start-v if high else v-obs.start
                    if deviation > obs.peak:
                        obs.peak, obs.peak_time = deviation, time*1e12
                    if i and (v >= .9) != (volt[j] >= .9):
                        hit = 1e12 * (previous + (time-previous)*(.9-volt[j])/(v-volt[j]))
                        if (v < .9) == high:
                            if obs.pulses == 0:
                                obs.entry = hit
                            obs.pulses += 1
                        elif obs.recovery < 0:
                            obs.recovery = hit
                    obs.final = v
                previous, volt = time, values
            if abs(previous - stop) > 1e-18 or stream.read(1):
                raise ValueError("truncated or extended ngspice trace")
    return dict(zip(names,stats))
