"""Replay the coupling and gate-drive regressions against refined ngspice traces."""

import argparse
import json
import math
from pathlib import Path
import subprocess
import tempfile


HERE = Path(__file__).resolve().parent


def ngspice(exe, deck, buck, step):
    devices = deck.partition(".tran")[0]
    if buck:
        # ngspice ignores cgs and cgd on a level 1 card. Represent the
        # physical capacitors explicitly. Suppress its extra MOS body
        # junctions, retaining Dlo and Dhi with the supplied diode law.
        gates = " cgs=500p cgd=200p)"
        if devices.count(gates) != 1:
            raise ValueError("check overlap capacitor mapping against buck.cir")
        devices = devices.replace(gates, """ is=1e-30)
Chs gh sw 500p
Chd gh vin 200p
Cls gl 0 500p
Cld gl sw 200p""")
        method, tol, stop, output = "trap", "1e-6", "20u", "v(out) i(L1)"
    else:
        method, tol, stop, output = "gear", "1e-5", "12u", "v(out)"
    case = devices + f""".options reltol={tol} vntol=1e-8 method={method} maxord=2
.control
set numdgt=17
set wr_vecnames
set wr_singlescale
tran {step} {stop} 0 {step}
wrdata trace.dat {output}
.endc
.end
"""
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "input.cir").write_text(case)
        result = subprocess.run([exe, "-n", "-b", "input.cir"], cwd=tmp, timeout=60,
                                text=True, capture_output=True)
        if result.returncode or result.stderr.strip():
            raise ValueError(f"ngspice {step}: {result.stderr[:500]} {result.stdout[-500:]}")
        with (work / "trace.dat").open() as trace:
            if next(trace).lower().split() != ["time", *output.lower().split()]:
                raise ValueError("unexpected ngspice trace columns")
            begin = 15e-6 if buck else 0
            prev = None
            peak = imax = -math.inf
            trough = math.inf
            for line in trace:
                row = tuple(map(float, line.split()))
                t, v = row[:2]
                if (not all(map(math.isfinite, row)) or
                        (t != 0 if prev is None else t <= prev[0])):
                    raise ValueError(f"invalid ngspice sample {row}")
                if prev and prev[0] < begin < t:
                    u = (begin-prev[0])/(t-prev[0])
                    v0 = prev[1] + u*(v-prev[1])
                    peak, trough = v0, v0
                    imax = prev[2] + u*(row[2]-prev[2])
                if t >= begin:
                    peak, trough = max(peak, v), min(trough, v)
                    if buck:
                        imax = max(imax, row[2])
                prev = row
    if prev is None or abs(prev[0] - (20e-6 if buck else 12e-6)) > 1e-19:
        raise ValueError(f"incomplete ngspice trace, last sample {prev}")
    if buck:
        return dict(vout_end=prev[1], vout_max=peak, vout_min=trough, il_max=imax)
    return dict(vpeak=peak, vtrough=trough)


def compare(label, got, expected, limits, fraction=1):
    if expected.keys() != limits.keys() or got.keys() != limits.keys():
        raise ValueError(f"{label} missing measurements {got.keys()}")
    for name, budget in limits.items():
        if not abs(got[name]-expected[name]) <= fraction*budget:
            raise ValueError(f"{label} {name} got {got[name]:.17g}, "
                             f"expected {expected[name]:.17g} ± {fraction*budget:g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("ngspice", type=Path)
    parser.add_argument("--report", action="store_true")
    args = parser.parse_args()
    for buck in (False, True):
        name = "buck" if buck else "bjt-coupling"
        deck = (HERE / (name + ".cir")).read_text()
        coarse, ref = [ngspice(args.ngspice.resolve(), deck, buck, step)
                       for step in ("0.25n", "0.1n")]
        limits = (dict(vout_end=5e-6, vout_max=5e-6, vout_min=5e-6, il_max=5e-6)
                  if buck else dict(vpeak=2e-5, vtrough=3e-6))
        compare(f"ngspice {name} refinement", coarse, ref, limits, .2)
        for tol in (("1e-3", "1e-5") if buck else ("1e-5", "1e-6")):
            case = deck.replace("rtol=1e-5", "rtol="+tol)
            run = subprocess.run([args.mirch, "--generic", "-"], input=case, timeout=60,
                                 text=True, capture_output=True)
            if run.returncode or json.loads(run.stdout)["status"] != "ok":
                raise ValueError(f"{name} rtol={tol} {run.stderr[:500]} {run.stdout[-500:]}")
            data = json.loads(run.stdout)
            got = {k: item["value"] for k, item in data["results"].items()}
            compare(f"Mirch {name} rtol={tol}", got, ref, limits)
            if args.report:
                print(json.dumps(dict(case=name, rtol=tol, mirch=got, stats=data["stats"],
                                      ngspice_250ps=coarse, ngspice_100ps=ref)))


if __name__ == "__main__":
    main()
