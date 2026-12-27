#!/usr/bin/env python3
"""Probe terminal measurements independently. Exit 1 if any cell lacks a verified answer."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
from mirch._worker import WorkerError, decode

# Each card provides a load from d to ground. C(V) exercises the native
# differential capacitance polynomial without any foundry wrapper.
LOADS = {
    "R": ("R1", "R1 d 0 10k"),
    "VCCS": ("G1", "G1 d 0 d 0 100u"),
    "C": ("C1", "R1 d 0 10k\nC1 d 0 1p"),
    "C(V)": ("C1", "R1 d 0 10k\nC1 d 0 c0=1p vc1=-.25 vc2=.5"),
    "MOS1": ("M1", "Vg g 0 .8\nM1 d g 0 0 n w=1u l=1u\n.model n nmos (level=1 vto=.4 kp=200u)"),
    "BSIM4": ("M1", "Vg g 0 .8\nM1 d g 0 0 n w=1u l=180n\n.model n nmos (level=54 version=4.8.3 vth0=.4 u0=.05)"),
    "CMG": ("M1", "Vg g 0 .8\nM1 d g 0 0 n l=30n nfin=2\n.model n nmos (level=111 rdsmod=2)"),
}
ANALYSES = {
    "dc": ([], ".op", ""),
    "ac": ([], ".ac freq=10meg", " mag"),
    "tran": (["--generic"], ".tran to=20n maxstep=100p rtol=1e-5 atol=1e-9", " at=10n"),
    "noise": (["noise", "--input", "I1"], ".ac freq=10meg", " mag"),
    "adjoint": (["sensitivity", "--json"], ".op", ""),
}
UNITS = {"sense": "V", "voltage": "V", "current": "A", "power": "W"}


def expected(load, analysis):
    """Compute the requested scalar in SI. None means no independent prediction."""
    # A 1 uA source drives Rs in series with the load. Its noise-free
    # small-signal impedance is infinite, so Rs sees only its own noise.
    amp = 1.5e-6 if analysis == "tran" else 1e-6
    voltage = amp * 1e4
    current = amp
    cap = load in ("C", "C(V)")

    def ratio(v):
        return 1 - .25*v + .5*v*v if load == "C(V)" else 1

    wc = math.tau * 1e7 * 1e-12 * ratio(.01) if cap else 0
    impedance = 1 / math.hypot(1e-4, wc)
    if analysis == "noise":
        k4t = 4 * 1.380649e-23 * 300.15
        psd = 0 if load == "VCCS" else None
        if load == "R" or cap:
            psd = k4t * impedance**2 / 1e4
        return dict(sense=k4t * 1000, voltage=psd, current=wc**2 * psd if cap else 0)
    if analysis == "adjoint":
        # d/dRs, holding the current stimulus fixed. Check the primal too.
        return dict(sense=amp, voltage=0, current=0)
    if cap:
        current = 0
        if analysis == "ac":
            voltage = amp * impedance
            current = voltage * wc
        elif analysis == "tran":
            # Explicit midpoint in units of 10 ns. The ramp drives the
            # parallel RC from equilibrium to the sample at one time constant.
            def slope(t, v):
                return (.01 * (1 + t/2) - v) / ratio(v)
            voltage = .01
            h = .001
            for i in range(1000):
                voltage += h * slope((i+.5)*h, voltage + h/2 * slope(i*h, voltage))
            current = amp - voltage/1e4
    elif load == "MOS1":
        # Invert the triode law or use the incremental drain conductance.
        root = math.sqrt(.4**2 - 2*amp/200e-6)
        voltage = amp/(200e-6*root) if analysis == "ac" else .4 - root
    elif load in ("BSIM4", "CMG"):
        voltage = None
    return dict(sense=amp * 1000, voltage=voltage, current=current,
                power=voltage * current if voltage is not None else None)


def command(exe, *args, deck=""):
    proc = subprocess.run([exe, *args], input=deck.encode(), capture_output=True, timeout=5)
    if not proc.stdout:
        raise WorkerError(f"exit {proc.returncode}: {proc.stderr[:300].decode(errors='replace')}")
    return proc.returncode, decode(proc.stdout)


def grade(case, code, row):
    """A clean refusal is still a hole. Bad numbers and failed solves are errors."""
    if "error" in row:
        error = row["error"]["code"]
        missing = error in {"E_PROBE", "E_NOISE_MODEL", "E_NOISE_PROBE", "E_NOISE_UNSUPPORTED",
                            "E_SENSITIVITY", "E_UNSUPPORTED"} or (
            case["model"] == "C(V)" and error == "E_SYNTAX")
        return ("missing" if code and missing else "error"), f"{error} {row['error']['message']}"
    if code or row["status"] != "ok":
        return "error", f"exit {code}, status {row['status']}"
    analysis, probe = case["analysis"], case["probe"]
    m = row["results"]["m"]
    unit = UNITS[probe]
    if m["unit"] != unit:
        return "error", f"expected {unit}, received {m['unit']}"
    if analysis == "noise":
        point, = m["points"]
        if row["spectrum"] != "one_sided" or m["output_psd_unit"] != unit+"^2/Hz" or point["hz"] != 1e7:
            return "error", "wrong spectrum"
        actual = point["output_psd"]
    else:
        if row["solve"] != "ok" or m["status"] != "ok":
            return "error", "incomplete result"
        actual = m["value"]
        if analysis == "adjoint":
            if type(actual) not in (int, float) or not math.isfinite(actual):
                return "error", "invalid primal"
            primal = expected(case["model"], "dc")[probe]
            if primal is not None and not math.isclose(actual, primal, rel_tol=1e-8, abs_tol=1e-18):
                return "error", f"wrong primal {actual}, expected {primal}"
            actual = m["derivatives"]["Rs.r"]
    if type(actual) not in (int, float) or not math.isfinite(actual):
        return "error", "invalid measurement"
    case["actual"] = actual
    target = case["expected"]
    if target is None:
        return "unverified", "no independent reference"
    if not math.isclose(actual, target, rel_tol=2e-4 if analysis == "tran" else 1e-7,
                        abs_tol=1e-32 if analysis == "noise" else 1e-18):
        return "error", f"got {actual}, expected {target}"
    if analysis == "adjoint" and primal is None:
        return "unverified", "no independent DC value"
    return "pass", ""


def matrix(exe, osdi, models):
    for load, (device, card) in LOADS.items():
        skip = ""
        if load == "BSIM4" and not models["bsim4"]:
            skip = "build lacks BSIM4"
        if load == "CMG" and (not osdi or not models["osdi"]):
            skip = "supply --osdi and an OSDI build"
        for analysis, (flags, task, suffix) in ANALYSES.items():
            drive = "pwl(0 1u 20n 2u)" if analysis == "tran" else "1u ac 1u"
            args = (["--osdi", osdi] if load == "CMG" and osdi else []) + flags + ["-"]
            probes = dict(sense="v(a,d)", voltage="v(d)", current=f"i({device})")
            if analysis in ("dc", "tran"):
                probes["power"] = f"p({device})"
            targets = expected(load, analysis)
            for name, expression in probes.items():
                deck = f"I1 0 a {drive}\nRs a d 1k\n{card}\n{task}\n.measure m {expression}{suffix}\n"
                unit = UNITS[name] + {"noise": "^2/Hz", "adjoint": "/Ohm"}.get(analysis, "")
                case = dict(model=load, analysis=analysis, probe=name, unit=unit, args=args,
                            deck=deck, expected=targets[name], status="skipped", detail=skip)
                if not skip:
                    try:
                        case["status"], case["detail"] = grade(case, *command(exe, *args, deck=deck))
                    except (OSError, subprocess.TimeoutExpired, WorkerError, KeyError, ValueError, TypeError) as error:
                        case.update(status="error", detail=str(error))
                yield case


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", default=str(ROOT / "out/mirch"))
    parser.add_argument("--osdi", help="trusted BSIM-CMG 111 module")
    parser.add_argument("--json", action="store_true", help="include each request, reference and reply value")
    args = parser.parse_args(argv)
    try:
        code, build = command(args.mirch, "--version", "--json")
        if code:
            parser.error("cannot identify solver build")
        cases = list(matrix(args.mirch, args.osdi, build["models"]))
    except (OSError, subprocess.TimeoutExpired, WorkerError, KeyError, TypeError) as error:
        parser.error(str(error))
    if args.json:
        print(json.dumps(dict(build=build, cases=cases), allow_nan=False))
    else:
        print("Model    Analysis     Rs drop     Load V      I(device)   P(device)")
        for load in LOADS:
            for analysis in ANALYSES:
                cells = [c for c in cases if c["model"] == load and c["analysis"] == analysis]
                print(f"{load:8} {analysis:12}" + "".join(f"{c['status']:12}" for c in cells).rstrip())
        for c in cases:
            if c["status"] == "error":
                print(c["model"], c["analysis"], c["probe"], c["detail"])
        print("Power is requested only for DC and transient. Use --json for individual decks and reasons.")
    return int(any(c["status"] != "pass" for c in cases))


if __name__ == "__main__":
    sys.exit(main())
