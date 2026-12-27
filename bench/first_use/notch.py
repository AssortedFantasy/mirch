"""A passive even-order notch can hide between adjacent samples with nearly equal phase."""
import argparse
import cmath
import json
import math
from pathlib import Path
import subprocess

from workflows import phasors, verify


GRID = [10**(k/10) for k in range(51)]
ZERO_HZ = 1/(math.tau*1e-3)


def network(count):
    elements = []
    caps = []
    for k in range(count):
        left = "in" if k == 0 else "link"
        right = "out" if k+1 == count else "link"
        elements.extend([f"Ra{k} {left} a{k} 1k", f"Rb{k} a{k} {right} 1k", f"Rc{k} b{k} 0 500"])
        caps.extend([(f"a{k}", "0", 2e-6), (left, f"b{k}", 1e-6), (f"b{k}", right, 1e-6)])
    elements.extend(f"C{i} {p} {n} {c}" for i, (p, n, c) in enumerate(caps))
    return "\n".join(elements), caps


def transfer(count, f):
    u = 1e-3j*math.tau*f
    t = 1+u*u
    d = t+4*u
    return t/d if count == 1 else t*t/(2*d*d-t*t)


def nearest(a, b):
    delta = b-a
    if not delta:
        return a
    t = max(0, min(1, -(a/delta).real))
    return a+t*delta


def excluded(a, b, low, high, energy, margin):
    # Project the frequency-dependent radius onto the nearest chord direction.
    near = nearest(low, high)
    if abs(near) <= margin:
        return False
    direction = near/abs(near)
    p, q = (low/direction).real-margin, (high/direction).real-margin
    return p > 0 and q > 0 and (math.sqrt(p*b)+math.sqrt(q*a))**2 > math.tau*energy*(b-a)**2


def port_screen(samples, gain_error, admittance_error, impedance_error, minimum=0):
    """Use only external readings and their absolute error limits. Frequencies in Hz."""
    limits = (gain_error, admittance_error, impedance_error, minimum)
    if len(samples) < 2 or any(not math.isfinite(v) or v < 0 for v in limits):
        raise ValueError("expected at least two samples and finite nonnegative limits")
    intervals = []
    for (a, h, y, z), (b, k, w, t) in zip(samples, samples[1:]):
        # y and w are Im(Yin), z and t are Im(Zout), all at their respective ports.
        if (not all(math.isfinite(value) for value in (a, b, abs(h), abs(k), y, w, z, t))
                or not 0 < a < b or min(y, w) < -admittance_error or max(z, t) > impedance_error):
            raise ValueError("inconsistent passive RC measurements")
        energy = math.sqrt(min((y+admittance_error)*(impedance_error-t),
                               (w+admittance_error)*(impedance_error-z))/(a*b))/math.tau
        if not excluded(a, b, h, k, energy, minimum+gain_error):
            intervals.append([a, b])
    return intervals


def readings(count, f, driven, injected):
    # Quantize each external reading and verify the stated uncertainties
    # against the known two-port equations, outside the screening algorithm.
    h = complex(round(driven["gain"].real, 6), round(driven["gain"].imag, 6))
    y, z = round(-driven["current"].imag, 9), round(injected["impedance"].imag, 3)
    u = 1e-3j*math.tau*f
    t, d = 1+u*u, 1+u*u+4*u
    diag, mutual = d/(2000*(1+u)), t/(2000*(1+u))
    first = t/d if count == 1 else d*t/(2*d*d-t*t)
    yin = diag-mutual*first
    zout = 1/(diag if count == 1 else diag-mutual**2/(2*diag))
    verify("external transfer", h, transfer(count, f), 1e-6)
    verify("external susceptance", y, yin.imag, 1e-9)
    verify("external reactance", z, zout.imag, 1e-3)
    return f, h, y, z


def screen(binary, count, devices, caps):
    probes = {f"drop{k}": f"v({p},{n})" for k, (p, n, c) in enumerate(caps)}
    x = phasors(binary, f"Vin in 0 ac 1\n{devices}", GRID,
                dict(probes, gain="v(out)", current="i(Vin)"))
    z = phasors(binary, f"Vin in 0 0\nItest 0 out ac 1\n{devices}", GRID,
                dict(probes, impedance="v(out)"))

    def norm(y):
        return math.sqrt(math.fsum(c*abs(y[f"drop{k}"])**2 for k, (_, _, c) in enumerate(caps)))

    for f, y in zip(GRID, x, strict=True):
        verify(f"gain at {f} Hz", y["gain"], transfer(count, f), 1e-11)
    loose, unresolved, jumps = [], [], []
    for i, (a, b) in enumerate(zip(GRID, GRID[1:])):
        low, high = x[i]["gain"], x[i+1]["gain"]
        jumps.append(abs(math.degrees(cmath.phase(high/low))))
        factor = min(norm(x[i])*norm(z[i+1]), norm(x[i+1])*norm(z[i]))
        bound = math.tau*(math.sqrt(b)-math.sqrt(a))**2*factor
        # Independent spot checks of the enclosure, including the exact hidden notch.
        for f in [(a+b)/2, min(b, max(a, ZERO_HZ))]:
            chord = low+(high-low)*(f-a)/(b-a)
            verify(f"chord at {f} Hz", chord, transfer(count, f), bound+1e-12)
        near = nearest(low, high)
        if abs(near) <= bound+1e-12:
            loose.append([a, b])
        if not excluded(a, b, low, high, factor, 1e-12):
            unresolved.append([a, b])
    ports = [readings(count, f, driven, injected)
             for f, driven, injected in zip(GRID, x, z, strict=True)]
    external = port_screen(ports, 1e-6, 1e-9, 1e-3)
    mask = port_screen(ports, 1e-6, 1e-9, 1e-3, minimum=0.1)
    if len(port_screen(ports, 1.1, 1e-9, 1e-3)) != len(GRID)-1:
        raise ValueError("gain uncertainty exceeds every sample but a zero was excluded")
    for a, b in zip(GRID, GRID[1:]):
        if [a, b] not in mask:
            for j in range(101):
                if abs(transfer(count, a+(b-a)*j/100)) <= 0.1:
                    raise ValueError(f"false gain floor on [{a}, {b}]")
    for flagged in (loose, unresolved, external, mask):
        if not any(a < ZERO_HZ < b for a, b in flagged) or len(flagged) >= len(GRID)-1:
            raise ValueError(f"ineffective null screen for {count} sections: {flagged}")
    return dict(max_phase_change_deg=max(jumps), constant_radius_intervals=len(loose),
                projected_possible_nulls_Hz=unresolved, port_possible_nulls_Hz=external,
                port_intervals_above_0_1=len(GRID)-1-len(mask))


def native(binary, count, devices):
    deck = f"Vin in 0 ac 1\n{devices}\n.ac freq=1\n.measure tap v(out) mag\n.end\n"
    proc = subprocess.run([binary, "--noise", "--input", "Vin", "--band", "1", "100k", "51", "-"],
                          input=deck, capture_output=True, text=True, timeout=15)
    if proc.returncode != 1:
        raise ValueError(f"{count} sections, expected incomplete, exit {proc.returncode}: "
                         f"{proc.stderr[:300]} {proc.stdout[-500:]}")
    report = json.loads(proc.stdout)
    trace = report["results"]["tap"]
    if (report["status"] != "incomplete" or trace["input_status"] != "possible_gain_null"
            or trace["input_rms"] is not None or not trace["output_rms"] > 0):
        raise ValueError(f"{count} sections, expected retained output and possible-null warning")
    if len(trace["points"]) != len(GRID):
        raise ValueError("unexpected sample count")
    for p, f in zip(trace["points"], GRID, strict=True):
        # Suppressing the input gives an ordinary output driving impedance.
        u = 1e-3j*math.tau*f
        t, d = 1+u*u, 1+u*u+4*u
        zout = 2000*(1+u)/(d if count == 1 else d-t*t/(2*d))
        target = 4*1.380649e-23*300.15*zout.real
        verify("notch output PSD", p["output_psd"], target, 1e-8*target)
        expected = target/abs(transfer(count, f))**2
        verify("sampled input PSD", p["input_psd"], expected, 1e-7*expected)
    return dict(input_integration=trace["input_integration"],
                input_estimate_V=trace["input_rms"], true_band_input_rms="divergent")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, nargs="?", default=Path("out/mirch"))
    parser.add_argument("--ac", type=Path, help="optional separate binary for AC")
    parser.add_argument("--show", action="store_true")
    args = parser.parse_args()
    results = {}
    for count in [1, 2]:
        devices, caps = network(count)
        results[count] = screen((args.ac or args.binary).resolve(), count, devices, caps)
        results[count].update(native(args.binary.resolve(), count, devices))
    if args.show:
        print(json.dumps(results, indent=2))
