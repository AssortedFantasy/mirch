#!/usr/bin/env python3
"""Check independent probes or design workflows. Exit 1 for any unverified answer."""
import argparse
import json
import math
import os
import re
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "python")]
from tools import boss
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
        elif load == "MOS1":
            # With the gate AC-grounded, channel noise drives only gds.
            # Long-channel square-law transport makes the local overdrive
            # squared linear in distance. Integrate the inversion charge
            # independently of the simulator's closed-form expression.
            beta = 200e-6
            def overdrive(x):
                return math.sqrt(.4**2 - 2*amp*x/beta)
            gds = beta * overdrive(1)
            n = 1024
            mean = math.fsum(overdrive((i+.5)/n) for i in range(n))/n
            psd = k4t * beta * mean / gds**2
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


def ramp_sample(path, step):
    points = [tuple(map(float, line.split())) for line in path.read_text().splitlines()]
    if not points or points[0][0] != 0 or points[-1][0] != 20e-9:
        raise ValueError("truncated reference ramp")
    sample = None
    for (t, v, gate), (end, y, last) in zip(points, points[1:]):
        if not (0 < end-t <= 1.01*step and all(map(math.isfinite, (v, y, gate, last)))):
            raise ValueError("invalid reference ramp")
        if t < 10e-9 <= end:
            u = (10e-9-t)/(end-t)
            sample = v + (y-v)*u, gate + (last-gate)*u
    if sample is None:
        raise ValueError("missing reference sample")
    return sample


def reference(engine, load, osdi):
    """Independent ngspice solve, sharing the compact equations and the CMG module."""
    engine = Path(engine).absolute()
    version = subprocess.check_output([engine, "--version"], timeout=5, text=True)
    if not re.search(r"\bngspice-47\b", version):
        raise ValueError("expected ngspice 47")
    card = LOADS[load][1]
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder)
        setup = ""
        if load == "CMG":
            (path/"model.osdi").symlink_to(Path(osdi).resolve(strict=True))
            setup = "pre_osdi ./model.osdi"
            card = card.replace("M1 d", "N1 d").replace("nmos (level=111", "bsimcmg_111 (type=1")
        # A resistive starting estimate avoids an initially singular CMG
        # tangent at zero bias. A nodeset is released before convergence.
        (path/"load.cir").write_text(f"""compact load voltages
I1 0 a dc 1u ac 1u pwl(0 1u 20n 2u)
Rs a d 1k
{card}
.nodeset v(d)=.01 v(a)=.011
.option reltol=1e-9 abstol=1e-15 vntol=1e-11 method=gear maxord=2 chgtol=1e-21
.control
{setup}
set numdgt=17
set wr_singlescale
op
print v(d)
print i(Vg)
ac lin 1 10meg 10meg
print v(d)
tran 10p 20n 0 10p
wrdata coarse.dat v(d) i(Vg)
tran 5p 20n 0 5p
wrdata fine.dat v(d) i(Vg)
noise v(d) I1 lin 1 10meg 10meg
print frequency onoise_spectrum
quit
.endc
.end
""")
        run = subprocess.run([engine, "-n", "-b", "load.cir"], cwd=path, capture_output=True,
                             text=True, timeout=15, env=dict(os.environ, OMP_NUM_THREADS="1"))
        if run.returncode or re.search("warning|error|aborted", run.stderr + run.stdout, re.I):
            raise ValueError("ngspice failed or warned: " + (run.stderr or run.stdout)[:200])
        dc, phasor = re.findall(r"^v\(d\) = (\S+)$", run.stdout, re.M)
        real, imag = map(float, phasor.split(","))
        # Rs carries the entire imposed current into the drain. With both
        # source and bulk grounded the only other work enters via the gate.
        # The gate supply reports current INTO the supply, including dQ/dt.
        gate, = re.findall(r"^i\(vg\) = (\S+)$", run.stdout, re.M)
        dc_power = float(dc)*1e-6 - .8*float(gate)
        coarse, cg = ramp_sample(path/"coarse.dat", 10e-12)
        fine, fg = ramp_sample(path/"fine.dat", 5e-12)
        if not math.isclose(coarse, fine, rel_tol=1e-7):
            raise ValueError("ngspice ramp did not refine")
        tran_power = fine*1.5e-6 - .8*fg
        if not math.isclose(coarse*1.5e-6 - .8*cg, tran_power, rel_tol=1e-7):
            raise ValueError("ngspice terminal power did not refine")
        hz, = re.findall(r"^frequency = (\S+)$", run.stdout, re.M)
        amplitude, = re.findall(r"^onoise_spectrum = (\S+)$", run.stdout, re.M)
        if float(hz) != 1e7 or not float(amplitude) > 0:
            raise ValueError("invalid ngspice drain noise")
        values = dict(dc=float(dc), ac=math.hypot(real, imag), tran=fine, noise=float(amplitude)**2)
        if not all(math.isfinite(x) and x > 0 for x in values.values()):
            raise ValueError("invalid ngspice voltage")
        if not all(map(math.isfinite, (dc_power, tran_power))):
            raise ValueError("invalid ngspice terminal power")
        values.update(dc_power=dc_power, tran_power=tran_power)
        return values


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
            primal = case["dc_expected"]
            case["dc_actual"] = actual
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


def matrix(exe, osdi, models, ngspice=None):
    for load, (device, card) in LOADS.items():
        skip = ""
        if load == "BSIM4" and not models["bsim4"]:
            skip = "build lacks BSIM4"
        if load == "CMG" and (not osdi or not models["osdi"]):
            skip = "supply --osdi and an OSDI build"
        ref, problem = {}, ""
        if ngspice and not skip and load in ("BSIM4", "CMG"):
            try:
                ref = reference(ngspice, load, osdi)
            except (OSError, subprocess.SubprocessError, ValueError, IndexError, OverflowError) as error:
                problem = str(error)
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
                if analysis == "adjoint":
                    case["dc_expected"] = expected(load, "dc")[name]
                if ref and name == "voltage":
                    case["reference"] = "ngspice-47"
                    if analysis == "adjoint":
                        case["dc_expected"] = ref["dc"]
                    else:
                        case["expected"] = ref[analysis]
                if ref and name == "power":
                    case["reference"] = "ngspice-47"
                    case["balance"] = "V(d)*I1 - 0.8*I(Vg)"
                    case["expected"] = ref[analysis+"_power"]
                if not skip:
                    try:
                        case["status"], case["detail"] = grade(case, *command(exe, *args, deck=deck))
                    except (OSError, subprocess.TimeoutExpired, WorkerError, KeyError, ValueError, TypeError) as error:
                        case.update(status="error", detail=str(error))
                if problem and case["status"] == "unverified":
                    case["detail"] = problem
                yield case


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", default=str(ROOT / "out/mirch"))
    parser.add_argument("--ngspice", help="path to ngspice 47 for external references")
    parser.add_argument("--osdi", help="trusted BSIM-CMG 111 module")
    parser.add_argument("--json", action="store_true", help="include each request, reference and reply value")
    boss.add_options(parser)
    args = parser.parse_args(argv)
    if args.boss is None and (args.process or args.tl072 or args.method or args.control or
                              args.full or args.jobs is not None or args.max_wall):
        parser.error("workflow options require --boss")
    try:
        code, build = command(args.mirch, "--version", "--json")
        if code:
            parser.error("cannot identify solver build")
        if args.boss is not None:
            return boss.run(parser, args, build)
        cases = list(matrix(args.mirch, args.osdi, build["models"], args.ngspice))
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
            if c["status"] == "error" or (args.ngspice and c["status"] == "unverified"):
                print(c["model"], c["analysis"], c["probe"], c["detail"])
        print("Power is requested only for DC and transient. Use --json for individual decks and reasons.")
    return int(any(c["status"] != "pass" for c in cases))


if __name__ == "__main__":
    sys.exit(main())
