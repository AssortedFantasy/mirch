"""Independent electrical tasks. Only newly authored native decks reach the simulator."""
import argparse
import cmath
import hashlib
import json
import math
from pathlib import Path
import shlex
import subprocess
import tempfile


def verify(name, result, expected, tolerance):
    error = abs(result - expected)
    if not error <= tolerance:
        raise ValueError(f"{name}: got {result}, expected {expected} within {tolerance}")
    return error


def run(binary, deck, changes=("",)):
    """One solve per override, with explicit snapshot reuse and ordered responses."""
    with tempfile.TemporaryDirectory() as tmp:
        Path(tmp, "design.cir").write_text(deck + "\n.end\n")
        requests = "".join(f"p{i} {'-' if i else 'design.cir'} {args}\n"
                           for i, args in enumerate(changes))
        proc = subprocess.run([binary, "--batch", "--reuse"], cwd=tmp, input=requests,
                              text=True, capture_output=True, timeout=20)
    if proc.returncode:
        raise ValueError(f"batch exited {proc.returncode}: {proc.stderr[:500]}")
    results = []
    for i, line in zip(range(len(changes)), proc.stdout.splitlines(), strict=True):
        case = json.loads(line)
        if case["case"] != f"p{i}" or case["status"] != "ok" or case["solve"] != "ok":
            raise ValueError(f"expected successful solve for p{i}, got {case}")
        results.append(case["results"])
    return results


def get(row, name, unit="V"):
    field = row[name]
    if field["status"] != "ok" or field["unit"] != unit or not math.isfinite(field["value"]):
        raise ValueError(f"expected a finite {unit} for {name}, got {field}")
    return field["value"]


def sweep(binary):
    settings = [(r*1000, k/10) for r in range(1, 11) for k in range(11)]
    rows = run(binary, """Vbias rail 0 1
Rtop rail tap 1k
Rbase tap 0 1k
.op
.measure answer v(tap)""", [f"Rtop.r={r} Vbias.dc={v}" for r, v in settings])
    curve = [[r, v, get(y, "answer")] for (r, v), y in zip(settings, rows, strict=True)]
    error = max(verify(f"{r} ohm at {v} V", y, v/(1+r/1000), 1e-12) for r, v, y in curve)
    return dict(method="native", bias_points=len(curve), max_error_V=error,
                rows_ohm_V_V=curve)


def startup(binary):
    grid = range(0, 10001, 100)
    samples = "\n".join(f".measure v{t} v(tap) at={t}u\n.measure i{t} i(Vrail) at={t}u"
                        for t in grid)
    row, = run(binary, f"""Vrail rail 0 1
Rcharge rail tap 1k
Cstore tap 0 1u ic=0
.tran init=given to=10m
.measure half v(tap) rise=1 level=0.5
{samples}""")
    curve = [[t, get(row, f"v{t}"), get(row, f"i{t}", "A")] for t in grid]
    half = get(row, "half", "s")
    verify("startup half time", half, math.log(2)*1e-3, 1e-10)
    dv = max(verify(f"{t} us output", y, -math.expm1(-t/1000), 1e-8) for t, y, i in curve)
    di = max(verify(f"{t} us supply", i, -1e-3*math.exp(-t/1000), 1e-11) for t, y, i in curve)
    return dict(method="native", half_s=half, max_error_V=dv, max_error_A=di,
                rows_us_V_A=curve)


def phasors(binary, circuit, frequencies, probes):
    measurements = "\n".join(f".measure {key}_{part} {probe} {part}"
                             for key, probe in probes.items() for part in ("real", "imag"))
    rows = run(binary, f""".param hz=1
{circuit}
.ac freq={{hz}}
{measurements}""", [f"hz={f:.17g}" for f in frequencies])
    units = [(key, "A" if probe.startswith("i(") else "V") for key, probe in probes.items()]
    return [{key: complex(get(y, key+"_real", unit), get(y, key+"_imag", unit))
             for key, unit in units} for y in rows]


def sense(binary):
    grid = [10**(1+i/5) for i in range(16)]
    # The ammeter sees only the resistor, leaving the capacitor across the original pins.
    rows = phasors(binary, """Vdrive rail 0 ac 1
Rlead rail top 1k
Vmeter top sense 0
Rsense sense tap 1k
Cupper top tap 1u
Rbase tap 0 1k
Clower tap 0 1u""", grid,
                   {"upper": "v(top)", "drop": "v(top,tap)", "lower": "v(tap)",
                    "current": "i(Vmeter)"})
    errors, curve = [], []
    for f, y in zip(grid, rows, strict=True):
        z = 1/(1e-3 + 1j*math.tau*f*1e-6)
        target = z/(1000+2*z)
        verify(f"{f} Hz upper", y["upper"], 2*target, 1e-10)
        verify(f"{f} Hz lower", y["lower"], target, 1e-10)
        verify(f"{f} Hz drop", y["drop"], target, 1e-10)
        verify(f"{f} Hz current", y["current"], target/1000, 1e-13)
        resistance = y["drop"]/y["current"]
        errors.append(verify(f"{f} Hz resistor", resistance, 1000, 1e-7))
        curve.append([f, resistance.real, resistance.imag, abs(y["lower"])])
    return dict(method="meter_inserted", max_error_ohm=max(errors),
                rows_Hz_ohm_re_ohm_im_V_mag=curve)


def bandpass(binary, grid, r, c, coupling):
    circuit = f"""Vtest rail 0 ac 1
Rin rail mid {r}
Cshunt mid 0 {c}
Cseries mid load {coupling}
Rload load 0 1k"""
    rows = phasors(binary, circuit, grid, {"out": "v(load)"})
    curve = []
    for f, row in zip(grid, rows, strict=True):
        y = row["out"]
        s = 1j*math.tau*f
        # Independent reduction by series and parallel impedances.
        z = 1000+1/(s*coupling)
        mid = 1/(1+r*(s*c+1/z))
        verify(f"{f} Hz bandpass", y, mid*1000/z, 1e-10)
        curve.append([f, y.real, y.imag, abs(y), 20*math.log10(abs(y))])
    return curve


def plot(binary):
    curve = bandpass(binary, range(20, 1001, 20), 200, 5e-6, 1e-6)
    peak = max(curve, key=lambda y: y[3])
    return dict(method="native", grid_peak_Hz=peak[0], grid_peak_dB=peak[4],
                reference_peak_Hz=1/(math.tau*math.sqrt(200*1000*5e-6*1e-6)),
                rows_Hz_re_V_im_V_mag_V_dB=curve)


def bandwidth(binary):
    def response(grid):
        return bandpass(binary, grid, 1000, 1e-9, 5e-10)

    # Define a 0.1 V MAGNITUDE threshold, without inheriting legacy vector coercions.
    curve = response([10**(3+i/10) for i in range(41)])
    threshold = 0.1
    brackets = [(p[0], q[0]) for p, q in zip(curve, curve[1:])
                if (p[3] < threshold) != (q[3] < threshold)]
    if len(brackets) != 2:
        raise ValueError(f"expected two crossing brackets, got {brackets}")
    coarse = []
    for p, q in zip(curve, curve[1:]):
        if (p[0], q[0]) in brackets:
            coarse.append(p[0]+(q[0]-p[0])*(threshold-p[3])/(q[3]-p[3]))
    for _ in range(36):
        samples = response([(a+b)/2 for a, b in brackets])
        for i, ((a, b), sample) in enumerate(zip(brackets, samples, strict=True)):
            above = sample[3] >= threshold
            brackets[i] = (a, sample[0]) if above == (i == 0) else (sample[0], b)
    low, high = [(a+b)/2 for a, b in brackets]
    # Closed-form roots for H(s) = A*s / (1 + B*s + D*s*s).
    a, b, d = 5e-7, 2e-6, 5e-13
    h = math.sqrt((a/threshold)**2 - b*b)
    q = math.sqrt(h*h+4*d)+h
    verify("low edge Hz", low, 2/q/math.tau, 1e-5)
    verify("high edge Hz", high, q/(2*d*math.tau), 1e-5)
    f, re, im, mag, db = curve[30]
    verify("spot frequency Hz", f, 1e6, 1e-9)
    width = high-low
    return dict(method="caller_refined", low_Hz=low, high_Hz=high,
                from_10k_to_low_sweep_Hz=low-1e4, bandwidth_Hz=width,
                below_100k=width < 1e5, above_500k=width > 5e5,
                linear_interpolation_error_Hz=(coarse[1]-coarse[0])-width,
                spot_1MHz=dict(re_V=re, im_V=im, mag_V=mag, dB=db,
                               phase_deg=math.degrees(cmath.phase(complex(re, im)))),
                rows_Hz_re_V_im_V_mag_V_dB=curve)


def phase(binary):
    # Choose a pulse already running before t=0. The first falling ramp starts at 385 us.
    n = 1024
    sine = " ".join(f"{k*1e-3/n:.17g} {math.sin(math.tau*(k/n+1/8)):.17g}"
                    for k in range(2*n+1))
    pulse = " ".join(f"{t}u {v}" for t, v in [(0, 1), (385, 1), (395, -1), (875, -1),
                                                (885, 1), (1385, 1), (1395, -1), (1875, -1),
                                                (1885, 1), (2000, 1)])
    grid = sorted(set(range(0, 2001, 20)) | {385, 390, 395, 875, 880, 885})
    fields = {"sin": "tone", "periodic": "running", "delay": "late", "count": "train"}
    measurements = "\n".join(f".measure {key}{t} v({node}) at={t}u"
                             for key, node in fields.items() for t in grid)
    row, = run(binary, f"""Vs tone 0 pwl({sine})
Rs tone 0 1k
Vp running 0 pwl({pulse})
Rp running 0 1k
Vd late 0 pulse(-1 1 875u 10u 10u 500u 1m)
Rd late 0 1k
Vc train 0 pulse(-1 1 0 10u 10u 500u 1m)
Rc train 0 1k
.tran to=2m
{measurements}""")

    def trapezoid(t):
        ramp = t % 1000
        return max(-1, min(1, ramp/5-1, (520-ramp)/5-1))

    bound = (math.tau/n)**2/8
    errors, curve = [], []
    for t in grid:
        y, periodic, delayed, count = [get(row, f"{key}{t}") for key in fields]
        errors.append(verify(f"sine at {t} us", y, math.sin(math.tau*t/1000+math.pi/4),
                             bound+1e-10))
        verify(f"running at {t} us", periodic, trapezoid(t+125), 1e-10)
        verify(f"delayed at {t} us", delayed, trapezoid(t+125) if t >= 875 else -1, 1e-10)
        verify(f"train at {t} us", count, trapezoid(t), 1e-10)
        curve.append([t, y, periodic, delayed, count])
    return dict(method="bounded_stimulus", sine_interpolation_bound_V=bound,
                sine_observed_error_V=max(errors), initial_V=dict(zip(fields, curve[0][1:])),
                rows_us_sine_periodic_delayed_train_V=curve)


def noise(binary):
    # Independent Norton sources for each resistor. A 1 A drive converts volts to ohms.
    power = 4*1.380649e-23*300.15
    n = 500
    grid = [10**(5*i/n) for i in range(n+1)]
    modes = ["signal=1 top=0 base=0 test=0", "signal=0 top=1 base=0 test=0",
             "signal=0 top=0 base=1 test=0", "signal=0 top=0 base=0 test=1"]
    changes = [f"hz={f:.17g} {setting}" for f in grid for setting in modes]

    def rms(density):
        # Composite Simpson integration of PSD per log frequency.
        weights = [1] + [4 if i % 2 else 2 for i in range(1, n)] + [1]
        values = (w*f*x*x for w, f, x in zip(weights, grid, density, strict=True))
        return math.sqrt(math.fsum(values)*math.log(grid[-1]/grid[0])/(3*n))

    answers, spectra = {}, {}
    for filtered in (False, True):
        cap = "Cfilter tap 0 1u" if filtered else ""
        rows = run(binary, f""".param signal=1 top=0 base=0 test=0 hz=1
Vdrive rail 0 0 ac {{signal}}
Rtop rail tap 10k
Iupper rail tap 0 ac {{top}}
Rbase tap 0 10k
Ilower 0 tap 0 ac {{base}}
{cap}
Egain out 0 tap 0 5
Itest 0 out 0 ac {{test}}
.ac freq={{hz}}
.measure before v(tap) mag
.measure after v(out) mag
.measure tap_z v(tap) real
.measure out_z v(out) real""", changes)
        pole = math.tau*5000e-6 if filtered else 0
        bandwidth = ((math.atan(pole*grid[-1])-math.atan(pole*grid[0]))/pole
                     if filtered else grid[-1]-grid[0])
        white = math.sqrt(power*5000)
        for probe, gain in [("before", 1), ("after", 5)]:
            curve = []
            for i, f in enumerate(grid):
                start = i*len(modes)
                signal, high, low, active = rows[start:start+len(modes)]
                transfer, upper, lower = [get(y, probe) for y in (signal, high, low)]
                out = math.hypot(upper, lower)*math.sqrt(power/10000)
                referred = out/transfer
                # Nyquist identity at the passive tap. The ideal amplifier output is a
                # negative control, with zero driving impedance and nonzero noise.
                tap_z = get(low, "tap_z")  # volts per 1 A
                verify(f"passive identity at {f} Hz", out**2, gain**2*power*tap_z, 1e-9*out**2)
                verify(f"active output impedance at {f} Hz", get(active, "out_z"), 0, 1e-12)
                target = gain*white/math.hypot(1, pole*f)
                verify(f"{probe} output at {f} Hz", out, target, 1e-9*target)
                verify(f"{probe} input at {f} Hz", referred, 2*white, 1e-9*white)
                curve.append([f, out, referred])
            out_rms = rms([x[1] for x in curve])
            in_rms = rms([x[2] for x in curve])
            for label, actual, expected in (("output RMS", out_rms, gain*white*math.sqrt(bandwidth)),
                                            ("input RMS", in_rms, 2*white*math.sqrt(grid[-1]-grid[0]))):
                verify(label, actual, expected, expected*1e-7)
            key = ("filtered_" if filtered else "plain_")+probe
            answers[key] = dict(out_rms_V=out_rms, in_rms_V=in_rms,
                                out_1Hz_V_per_sqrt_Hz=curve[0][1], in_1Hz_V_per_sqrt_Hz=curve[0][2])
            # Retain every requested DEC 10 point from the denser quadrature grid.
            spectra[key] = curve[::10]
    return dict(method="caller_noise", temperature_K=300.15, answers=answers,
                rows_Hz_out_in_V_per_sqrt_Hz=spectra)


def amplifier(binary):
    # Probe the earliest missing physics with an original minimal model declaration.
    deck = """.model power vdmos
Vtest drain 0 1
Mtest drain drain 0 0 power
.op
.end
"""
    proc = subprocess.run([binary, "-"], input=deck, capture_output=True, text=True, timeout=5)
    result = json.loads(proc.stdout)
    if (proc.returncode <= 0 or result["status"] != "invalid" or result["solve"] != "not_run"
            or result["error"]["code"] != "E_MODEL"
            or "vdmos" not in result["error"]["message"].lower()):
        raise ValueError(f"VDMOS capability changed, reassess the electrothermal profile: {result}")
    return dict(method="blocked", reason=result["error"]["message"],
                unanswered=["15 mA bias trim", "100 W into 8 ohms below 0.1% THD",
                            "phase margin at the loop crossing"])


PROFILES = {
    "wave/rcsim.cir": plot,
    "probe/ac-test.cir": sense,
    "measure/rc-meas-ac.sp": bandwidth,
    "control_structs/if-batchmode.cir": startup,
    "xspice/original-examples/arbitrary_phase.deck": phase,
    "various/param_sweep.cir": sweep,
    "noise/resdiv_gain.cir": noise,
    "vdmos/100W.sp": amplifier,
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, nargs="?", default=Path("out/mirch"))
    parser.add_argument("--examples", type=Path, help="verify public input hashes only")
    parser.add_argument("--details", type=Path, help="write results including data series")
    parser.add_argument("--show", action="store_true", help="print summary")
    parser.add_argument("--only", choices=[f.__name__ for f in PROFILES.values()])
    args = parser.parse_args()
    binary = args.binary.resolve()
    manifest = Path(__file__).with_name("profiles.sha256").read_bytes()
    expected = {name: sha for sha, name in (row.split("  ") for row in manifest.decode().splitlines())}
    if expected.keys() != PROFILES.keys():
        parser.error("profile names disagree with profiles.sha256")
    report = dict(binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
                  manifest_sha256=hashlib.sha256(manifest).hexdigest(),
                  examples_verified=args.examples is not None, questions={})
    for name, task in PROFILES.items():
        if args.only and args.only != task.__name__:
            continue
        try:
            if args.examples and hashlib.sha256((args.examples/name).read_bytes()).hexdigest() != expected[name]:
                raise ValueError("public example changed, review its electrical meaning")
            report["questions"][name] = task(binary)
        except Exception as error:
            replay = [__file__, str(binary), "--only", task.__name__]
            if args.examples:
                replay += ["--examples", str(args.examples)]
            parser.error(f"{name}: {error}\nReplay with python3 {shlex.join(replay)}")
    if report["binary_sha256"] != hashlib.sha256(binary.read_bytes()).hexdigest():
        parser.error("binary changed during evaluation, repeat against a stable build")
    if args.details:
        args.details.parent.mkdir(parents=True, exist_ok=True)
        args.details.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    if args.show:
        for item in report["questions"].values():
            for key in list(item):
                if key.startswith("rows_"):
                    del item[key]
        print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
