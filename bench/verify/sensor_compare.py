"""Compare AC impedance accuracy on a sensor and its known series drop control."""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import tempfile

from runner import digest, run_command
from sharing import simulate
from weak_ac import SENSORS, TOL, sensor


def circuit(kind, drive, control):
    text, ref = sensor(kind, drive)
    if control:
        # With no other connection to bus, I_contact is exactly the drive.
        # Apply it to p and recover v(bus) with an unloaded ideal voltage source.
        text = text.replace("Iload 0 bus", "Iload 0 p")
        text = text.replace("R1 bus p 1m", f"Vdrop bus p DC 0 AC {1e-3*drive}")
    return text, ref


def parse_wave(rows):
    if len(rows) != 1 or len(rows[0]) != 3:
        raise ValueError(f"Expected one complex sample. Got {rows[:2]}")
    f, real, imag = map(float, rows[0])
    if f != 1. or not math.isfinite(real) or not math.isfinite(imag):
        raise ValueError(f"Invalid 1 Hz phasor {rows[0]}")
    return complex(real, imag)


def external(exe, mode, text):
    body = "* Sensor AC control\n"+text.partition(".ac freq")[0]+".ac lin 1 1 1\n"
    if mode == "Xyce":
        body += ".print AC format=csv precision=16 VR(bus) VI(bus)\n.end\n"
        args = [exe, "sensor.cir"]
    else:
        body += ".options klu\n" if mode == "KLU" else ".options sparse\n"
        body += """.control
set numdgt=17
set wr_singlescale
run
wrdata sensor.dat real(v(bus)) imag(v(bus))
quit
.endc
.end
"""
        args = [exe, "-n", "-b", "sensor.cir"]
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        (folder/"sensor.cir").write_text(body)
        res = run_command(args, cwd=tmp)
        if res["rc"]:
            raise ValueError(f"{mode} exit {res['rc']} {res['stderr'][:240]}")
        if mode == "Xyce":
            with (folder/"sensor.cir.FD.csv").open() as source:
                rows = list(csv.reader(source))
            if not rows or rows[0] != ["FREQ", "VR(BUS)", "VI(BUS)"]:
                raise ValueError(f"Unexpected Xyce headers {rows[:1]}")
            return parse_wave(rows[1:])
        # The default solver varies across ngspice builds.
        if f"Using {mode} as Direct Linear Solver" not in res["stdout"]:
            raise ValueError(f"ngspice did not confirm {mode}. {res['stdout'][:240]}")
        rows = (folder/"sensor.dat").read_text().splitlines()
        return parse_wave([line.split() for line in rows])


def trial(exe, mode, text, ref):
    try:
        if mode == "Mirch":
            obs = simulate(exe, text, dict(vr="V", vi="V"))
            actual = complex(obs["vr"], obs["vi"])
        else:
            actual = external(exe, mode, text)
        error = abs(actual-ref)/abs(ref)
        if not math.isfinite(error):
            raise ValueError(f"Nonfinite relative error for {actual}")
        return dict(passed=error < TOL, relative_error=error,
                    measured_v=[actual.real, actual.imag])
    except (ArithmeticError, OSError, TypeError, ValueError, KeyError) as exc:
        return dict(passed=False, error=str(exc))


def evaluate(paths):
    hashes = {name: digest(path) for name, path in paths.items()}
    cases, unmet, unresolved = {}, [], []
    for label, (kind, drive) in SENSORS.items():
        if kind == "clamp":
            continue  # Compare identical passive laws across simulators.
        for control in (False, True):
            case = f"{label}-{'control' if control else 'original'}"
            text, ref = circuit(kind, drive, control)
            obs = {mode: trial(exe, mode, text, ref) for mode, exe in paths.items()}
            cases[case] = dict(reference_v=[ref.real, ref.imag], mirch_deck=text, results=obs)
            for mode, data in obs.items():
                key = f"{case}/{mode}"
                if "error" in data:
                    unresolved.append(key)
                if not data["passed"]:
                    unmet.append(key)
    changed = [name for name, path in paths.items() if not path.is_file() or hashes[name] != digest(path)]
    return dict(passed=not (unmet or changed), unresolved=unresolved, unmet=unmet,
                changed=changed, sha256=hashes, limit=TOL, cases=cases)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--ngspice", required=True, type=Path, help="ngspice 47 with SPARSE 1.3 and KLU")
    parser.add_argument("--xyce", required=True, type=Path, help="Xyce 7.10")
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    paths = {"Mirch": args.candidate.resolve(), "SPARSE 1.3": args.ngspice.resolve(),
             "KLU": args.ngspice.resolve(), "Xyce": args.xyce.resolve()}
    for name, path in paths.items():
        if not path.is_file():
            parser.error(f"Missing {name} executable {path}")
        if args.report and args.report.resolve() == path:
            parser.error(f"Report would overwrite {name}")
    report = evaluate(paths)
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print("Complex relative error (ppm)")
    print(f"{'Circuit':24}"+"".join(f"{mode:>15}" for mode in paths))
    for name, row in report["cases"].items():
        fields = ["failed" if "error" in d else f"{d['relative_error']*1e6:.6g}"
                  for d in row["results"].values()]
        print(f"{name:24}"+"".join(f"{val:>15}" for val in fields))
    for item in report["unresolved"]:
        name, mode = item.rsplit("/", 1)
        print(item, report["cases"][name]["results"][mode]["error"])
    if report["changed"]:
        print("Executables changed", report["changed"])
    return int(not report["passed"])


if __name__ == "__main__":
    raise SystemExit(main())
