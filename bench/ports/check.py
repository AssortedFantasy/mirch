"""Check complex three-port measurements against closed forms and optionally ngspice."""

import argparse
from cmath import exp
from dataclasses import dataclass
import json
from math import isfinite, sqrt, tau
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from bench.refpaths import ngspice_executable


@dataclass
class Trial:
    deck: str
    edit: str
    ports: tuple
    hz: tuple
    expected: list
    # The ngspice port sources have DC paths. Match the unloaded port voltages.
    dc: tuple = (0, 0, 0)


def tee(f, flight):
    """Match each arm to its own line. Propagate to the junction and back."""
    w = [exp(-1j*tau*f*t) for t in (1e-9, .5e-9, flight)]
    j = [[0, sqrt(.5), sqrt(.5)], [sqrt(.5), -.5, .5], [sqrt(.5), .5, -.5]]
    return [[w[i]*v*w[k] for k, v in enumerate(row)] for i, row in enumerate(j)]


def stage(f, gm):
    """A unilateral stage. Eliminate the reversed monitor via its 100 Ω tap."""
    s = 1j*tau*f
    gate = 2/sqrt(75) / (2/75 + s*4e-12)
    drain_z = 1/(1/200 + 1/50 + 1/(100+100) + s*.7e-12)
    # One drain voltage per unit incident wave on gate, drain, monitor.
    d = [-drain_z*gm*gate, drain_z*2/sqrt(50), -drain_z/sqrt(100)]
    return [[gate/sqrt(75)-1, 0, 0],
            [d[0]/sqrt(50), d[1]/sqrt(50)-1, d[2]/sqrt(50)],
            [-v/(2*sqrt(100)) for v in d]]


def foil(r, p, n, z):
    """Solve the terminated bridge with arbitrary positive reference resistances."""
    y = 1/r + 1/z
    den = 1 + (p+n)*y
    a, b = (1+(n-p)*y)/den, (1+(p-n)*y)/den
    c = 2*sqrt(p*n)*y/den
    left, right = 2*sqrt(p/z)/den, -2*sqrt(n/z)/den
    diff = 2*(p+n)/(z*den) - 1
    s = [[a, c, left], [c, b, right], [left, right, diff]]
    return Trial("foil", f"contact={r}", (f"p,0,{p}", f"n,0,{n}", f"p,n,{z}"),
                 (1_000_000,), [s])


def cases(stress):
    grid = (250_000_000, 500_000_000, 750_000_000, 1_000_000_000)
    for ps in (1500, 1505):
        yield Trial("tee", f"flight={ps}p", ("out,0,50", "a,0,100", "b,0,100"), grid,
                    [tee(f, ps*1e-12) for f in grid])
    grid = (1, 500_000_001, 1_000_000_001)
    for v in (.4, 1., 1.125):
        over = max(v-.5, 0)
        vd = 3.3 - 200*.02*over**2
        if vd <= over:
            raise ValueError("Stage prediction requires saturation or cutoff")
        yield Trial("stage", f"drive={v}", ("g,0,75", "d,0,50", "ref,tap,100"), grid,
                    [stage(f, .04*over) for f in grid], (v, vd, .4-vd))
    yield foil(1e-3, 50, 50, 50)
    if stress:
        yield foil(1e-8, 50, 50, 50)
        yield foil(1, 5e9, 5e9, 5e9)
        yield foil(1e-16, 50, 50, 50)
        yield foil(50, 50, 50, 1e-15)


class SolveFailure(ValueError):
    """The solver explicitly declined to report a matrix."""


def run(cmd, cwd):
    res = subprocess.run(cmd, cwd=cwd, text=True, capture_output=True, timeout=15,
                         env=dict(os.environ, HOME=cwd, LC_ALL="C"))
    if res.returncode:
        if cmd[1] == "ports" and res.returncode == 1:
            reply = json.loads(res.stdout)
            if reply["solve"] == "failed":
                raise SolveFailure(reply["error"]["code"], reply["error"]["message"])
        raise ValueError(f"exit {res.returncode} on {shlex.join(map(str, cmd))}\n"
                         f"{res.stderr[:400]}\n{res.stdout[:300]}")
    return res.stdout


def mirch(exe, case, cwd, *, deck=None):
    cmd = [exe, "ports", deck or HERE/f"{case.deck}.cir"]
    if case.edit:
        cmd.append(case.edit)
    for p in case.ports:
        cmd.extend(["--port", p])
    if len(case.hz) > 1:
        for f in case.hz:
            cmd.extend(["--freq", str(f)])
    reply = json.loads(run(cmd, cwd))
    if reply["solve"] != "ok":
        raise ValueError(f"unsuccessful solve {reply.get('error')}")
    for port, spec in zip(reply["ports"], case.ports, strict=True):
        p, n, z = spec.split(",")
        if (port["p"], port["n"], port["ohms"]) != (p, n, float(z)):
            raise ValueError(f"expected port {spec} got {port}")
    for point in reply["points"]:
        yield point["hz"], [[complex(x, y) for x, y in row] for row in point["s"]]


def ngspice(exe, case, cwd):
    # Use the same devices and parameter values with the native .sp command.
    lines = (HERE/f"{case.deck}.cir").read_text().splitlines()
    param = case.edit.split("=")[0]
    if not lines[0].startswith(f".param {param}=") or not lines[-2].startswith(".ac "):
        raise ValueError("expected an editable parameter followed by the circuit and AC request")
    net = [case.deck, f".param {case.edit}", *lines[1:-2]]
    for i, (port, v) in enumerate(zip(case.ports, case.dc, strict=True), 1):
        p, n, z = port.split(",")
        net.append(f"Vport{i} {p} {n} DC {v} portnum {i} z0 {z}")
    net.extend([f".sp lin {len(case.hz)} {case.hz[0]} {case.hz[-1]}",
                ".options filetype=ascii reltol=1e-10 abstol=1e-15 vntol=1e-12", ".end"])
    (cwd/"case.sp").write_text("\n".join(net)+"\n")
    run([exe, "-n", "-b", "-r", "case.raw", "case.sp"], cwd)
    raw = (cwd/"case.raw").read_text()
    variables, values = raw.split("Variables:\n")[1].split("Values:\n")
    names = [line.split()[1] for line in variables.splitlines()]
    values = values.splitlines()
    for i in range(0, len(values), len(names)):
        row = dict(zip(names, values[i:i+len(names)], strict=True))
        hz = float(row["frequency"].split()[-1].split(",")[0])
        yield hz, [[complex(*map(float, row[f"S_{a}_{b}"].split(",")))
                    for b in (1, 2, 3)] for a in (1, 2, 3)]


def check(case, points, *, limit=2e-9):
    worst = 0.
    for (hz, s), freq, ref in zip(points, case.hz, case.expected, strict=True):
        if hz != freq:
            raise ValueError(f"expected {freq} Hz, got {hz} Hz")
        for i, (measured, predicted) in enumerate(zip(s, ref, strict=True), 1):
            for j, (x, y) in enumerate(zip(measured, predicted, strict=True), 1):
                tol = limit
                if case.deck == "foil" and (i == 3) != (j == 3):
                    # Don't let the absolute budget erase a tiny monitor wave.
                    tol = min(tol, 2e-6*abs(y))
                error = abs(x-y)
                if not isfinite(error) or error > tol:
                    raise ValueError(f"{hz} Hz S{i}{j} got {x}, expected {y}, limit {tol:g}")
                worst = max(worst, error)
    return worst


def observation(case, points):
    first = points[0][1]
    if case.deck == "tee":
        def power(i):
            _, s12, s13 = points[i][1][0]
            return abs(s12+s13)**2/2
        return f"P1/Pin at 500 MHz {power(1):.9g} and 1 GHz {power(3):.9g}"
    if case.deck == "stage":
        return f"|S21| at 1 Hz {abs(first[1][0]):.9g}"
    return f"S31 {first[2][0].real:.9g}  S11 {first[0][0].real:.9g}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--ngspice", type=Path, help="also check an ngspice build supporting .sp")
    parser.add_argument("--stress", action="store_true", help="include extreme contact ratios")
    parser.add_argument("--show", action="store_true")
    args = parser.parse_args()
    engines = {mirch: args.mirch.resolve()}
    if args.ngspice:
        engines[ngspice] = ngspice_executable(parser, args.ngspice)
    failed = False
    for case in cases(args.stress):
        for engine, exe in engines.items():
            label = f"{engine.__name__} {case.deck} {case.edit} {case.ports}"
            try:
                with tempfile.TemporaryDirectory() as tmp:
                    pts = list(engine(exe, case, Path(tmp)))
                error = check(case, pts)
                if args.show:
                    print(f"{label}  max |ΔS| {error:.3g}  {observation(case, pts)}")
            except (ValueError, KeyError, IndexError, TypeError, OSError, subprocess.SubprocessError) as exc:
                print(f"{label} {exc}", file=sys.stderr)
                failed = True
    if failed:
        print("Replay", shlex.join(sys.orig_argv), file=sys.stderr)
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
