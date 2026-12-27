"""How much series resistance keeps two independently heated diodes sharing current?"""
from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass
from itertools import product
import json
import math
from pathlib import Path

from integrators import first_crossing, rk4_ode
from runner import ROOT, digest, run_mirch_json, values

K = 1.380649e-23 / 1.602176634e-19
TNOM = 300.15
EG = 1.11
IS = 1e-14
CTH = 1e-6
STANDBY = 1e-9
RAMP = 1e-6
TRIP = .35
MISMATCH = 1e-6


@dataclass(frozen=True)
class Corner:
    ambient_c: float = 27
    rth: float = 250
    load_a: float = .5

    @property
    def ambient(self):
        return self.ambient_c + 273.15


def saturation(temp):
    return IS * (temp/TNOM)**3 * math.exp(EG/K * (1/TNOM - 1/temp))


def equilibrium(c, i, mismatch=0.):
    """Heat balance at fixed branch current."""
    if i == 0:
        return c.ambient, 0.

    lo, hi = c.ambient, c.ambient + c.rth*i*1.5
    for _ in range(55):
        t = (lo + hi)/2
        s = saturation(t)*(1+mismatch)
        v = K*t*math.log1p(i/s)
        if t-c.ambient > c.rth*i*v:
            hi = t
        else:
            lo = t
    if abs(t-c.ambient-c.rth*i*v) > 1e-10:
        raise ArithmeticError(f"Unbracketed thermal balance at {c}")
    return t, v


def linear(c, freq=1.0):
    """At fixed total current, the balanced pair loses differential stability at -Z(0)."""
    i = c.load_a/2
    t, v = equilibrium(c, i)
    s = saturation(t)
    gv = (i+s)/(K*t)
    it = i*(3/t + EG/(K*t*t)) - (i+s)*v/(K*t*t)
    a = 1/c.rth + 2j*math.pi*freq*CTH
    # Separate the real isothermal resistance to preserve weak thermal phase.
    z = 1/gv - it*(v+i/gv)/(a*gv+i*it)
    critical = (v*it-1/c.rth)/(gv/c.rth+i*it)
    return dict(temp_k=t, drop_v=v, critical_ohm=critical, real=z.real, imag=z.imag)


def rating(c, skew):
    """Ballast giving equal DC bus voltages at exactly the specified current limit."""
    other = c.load_a - TRIP
    if other <= 0:
        return 0.
    _, v1 = equilibrium(c, TRIP, MISMATCH)
    _, v2 = equilibrium(c, other)
    divisor = TRIP*(1-skew) - other*(1+skew)
    if divisor <= 0:
        raise ValueError("No finite DC ballast limit with this mismatch")
    return max(0., (v2-v1)/divisor)


def split(temp, delta, mean, ballast, skew):
    """Solve equal bus voltage in current coordinates.

    Each branch carries mean ± d. Temperatures are temp ± delta. Subtract
    the logarithms analytically to retain the mismatch during startup.
    """
    t1, t2 = temp+delta, temp-delta
    s2 = saturation(t2)
    ratio = (math.log1p(MISMATCH) + 3*math.log1p(2*delta/t2)
             + EG/K*2*delta/(t1*t2))
    ds = s2*math.expm1(ratio)
    s1 = s2+ds
    lo, hi = -mean, mean
    d = 0.
    for _ in range(36):
        a, b = mean+d, mean-d
        logdiff = math.log1p((2*d+ds)/(b+s2)) - ratio
        logsum = math.log1p(a/s1) + math.log1p(b/s2)
        residual = K*(temp*logdiff + delta*logsum) + 2*ballast*(d-skew*mean)
        if abs(residual) < 1e-17 + 1e-14*abs(d):
            return d, K*(temp*logsum + delta*logdiff)/2
        if residual > 0:
            hi = d
        else:
            lo = d
        slope = K*(t1/(a+s1)+t2/(b+s2)) + 2*ballast
        d -= residual/slope
        if not lo < d < hi:
            d = (lo+hi)/2
    raise ArithmeticError(f"Unresolved current split at {temp=} {delta=}")


def transient(c, ballast, skew, stop, resolution, standby):
    """Use Kirchhoff's laws to reduce both circuit branches to two thermal ODEs."""
    def power(t, y):
        mean = (standby + (c.load_a-standby)*min(1., t/RAMP))/2
        d, v = split(c.ambient+y[0], y[1], mean, ballast, skew)
        # The external ballast dissipates no heat in the diode model.
        dv = ballast*(skew*mean-d)
        return mean*v+d*dv, d*v+mean*dv

    def rhs(t, y):
        p, q = power(t, y)
        return [(p-y[0]/c.rth)/CTH, (q-y[1]/c.rth)/CTH]

    y0 = [0., 0.]
    for _ in range(6):
        y0 = [c.rth*p for p in power(0, y0)]
    rise, slew = rk4_ode(rhs, y0, 0, RAMP, steps=32*resolution)
    times, temps = rk4_ode(rhs, slew[-1], RAMP, stop, steps=round(stop/20e-6)*resolution)
    ts = rise[:-1] + times
    currents = []
    for t, (u, delta) in zip(ts, slew[:-1] + temps):
        mean = (standby + (c.load_a-standby)*min(1., t/RAMP))/2
        currents.append(mean+split(c.ambient+u, delta, mean, ballast, skew)[0])
    return dict(end_a=currents[-1], peak_a=max(currents), trip_s=first_crossing(ts, currents, TRIP),
                end_k=temps[-1][0]+temps[-1][1])


NOMINAL = Corner()
COLD = Corner(-40, 325, .65)
# Label, ambient/current corner, ballast per leg, opposing tolerance, stop time.
CASES = [
    ("bare", NOMINAL, 0, 0, .006),
    ("short", NOMINAL, .1, 0, .012),
    ("long", NOMINAL, .1, 0, .06),
    ("matched", NOMINAL, .12, 0, .06),
    ("cold-low", COLD, .22*.95, 0, .15),
    ("cold-high", COLD, .24*.95, 0, .15),
    ("equal", COLD, .24, 0, .006),
    ("opposed", COLD, .24, .05, .006),
    ("near", COLD, .56, .05, .006),
    ("higher", COLD, .62, .05, .006),
]


def single(c):
    return f"""I1 0 n DC {c.load_a/2} AC 1
D1 n 0 device
.model device d is=1e-14 rth={c.rth} cth=1u
.temp {c.ambient_c}
.ac freq=1
.measure real v(n) real
.measure imag v(n) imag
.end
"""


def pair(c, ballast, skew, stop, standby, *, op=False):
    source = str(c.load_a) if op else f"pwl(0 {standby} 1u {c.load_a} {stop} {c.load_a})"
    lines = [f"Iload 0 bus {source}", f".temp {c.ambient_c}"]
    for j, r in enumerate((ballast*(1-skew), ballast*(1+skew)), 1):
        pin = f"p{j}" if r else f"d{j}"
        lines.append(f"V{j} bus {pin} 0")
        if r:
            lines.append(f"R{j} {pin} d{j} {r}")
        lines.append(f"D{j} d{j} 0 law{j}")
        sat = "1.000001e-14" if j == 1 else "1e-14"
        lines.append(f".model law{j} d is={sat} rth={c.rth} cth=1u")
    if op:
        lines += [".op", ".measure dc_a i(V1)", ".measure bus_v v(bus)",
                  ".measure rise1_k v(@D1[dt])", ".measure rise2_k v(@D2[dt])"]
    else:
        lines += [f".tran to={stop} maxstep=20u rtol=1e-6 atol=1e-9",
                  f".measure end_a i(V1) at={stop}", ".measure peak_a i(V1) max",
                  f".measure end_k v(@D1[dt]) at={stop}",
                  f".measure trip_s i(V1) rise=1 level={TRIP}"]
    return "\n".join([*lines, ".end", ""])


def simulate(exe, text, units, transient_case=False):
    rc, rows, err, _ = run_mirch_json(exe, ["-"], stdin_text=text)
    row = rows[0]
    if transient_case and row.get("solve") == "ok" and row.get("status") == "incomplete" and rc == 1:
        trip = row["results"].get("trip_s", {})
        if trip == dict(unit="s", status="no_crossing_in_window"):
            rest = {key: field for key, field in row["results"].items() if key != "trip_s"}
            expected = {key: unit for key, unit in units.items() if key != "trip_s"}
            measured = values(dict(solve="ok", status="ok", results=rest), expected)
            return dict(trip_s=None, **measured)
    if rc:
        raise ValueError(f"exit {rc} {err[:240]} {row.get('status')}")
    return values(row, units)


def voltage(exe, c, i, hot):
    sat = "1.000001e-14" if hot else "1e-14"
    text = f"""I1 0 n {i}
D1 n 0 junction
.model junction d is={sat} rth={c.rth} cth=1u
.temp {c.ambient_c}
.op
.measure v v(n)
.end
"""
    return simulate(exe, text, {"v": "V"})["v"]


def screen(exe, c):
    ref = linear(c)
    ac = simulate(exe, single(c), {"real": "V", "imag": "V"})
    z_error = math.hypot(ref["real"]-ac["real"], ref["imag"]-ac["imag"])
    expected = rating(c, .05)
    measured = 0.
    dc_error = None
    if c.load_a > TRIP:
        v1 = voltage(exe, c, TRIP, True)
        v2 = voltage(exe, c, c.load_a-TRIP, False)
        measured = max(0., (v2-v1)/(.95*TRIP - 1.05*(c.load_a-TRIP)))
        # Clipping the threshold or subtracting drops can hide a wrong DC bias.
        dc_error = max(abs(v1-equilibrium(c, TRIP, MISMATCH)[1]),
                       abs(v2-equilibrium(c, c.load_a-TRIP)[1]))
    return dict(corner=asdict(c), z_error_ohm=z_error, critical_ohm=ref["critical_ohm"],
                dc_error_v=dc_error,
                ac_estimate_ohm=-ac["real"], threshold_ohm=expected, measured_threshold_ohm=measured,
                passed=z_error < 1e-8 and abs(expected-measured) < 1e-8
                       and (dc_error is None or dc_error < 1e-8))


LIMITS = dict(end_a=1e-6, peak_a=1e-6, trip_s=1e-6, end_k=1e-3)


def check_event(data, stop):
    trip = data["trip_s"]
    if (data["peak_a"] >= TRIP) != (trip is not None):
        raise ValueError(f"Peak disagrees with 350 mA crossing {data}")
    if trip is not None and not 0 < trip <= stop:
        raise ValueError(f"Crossing {trip} s outside (0, {stop}]")
    if data["end_a"] > data["peak_a"] + 1e-12:
        raise ValueError(f"End current exceeds peak {data}")


def compare(a, b):
    errors = {}
    for key in LIMITS:
        if a[key] is None or b[key] is None:
            if a[key] != b[key]:
                raise ValueError(f"{key} missing event disagreement {a[key]} vs {b[key]}")
        else:
            errors[key] = abs(a[key]-b[key])
    return errors


def challenge(exe, c, ballast, skew, stop, standby):
    text = pair(c, ballast, skew, stop, standby)
    observed = simulate(exe, text, dict(end_a="A", peak_a="A", end_k="K", trip_s="s"), True)
    coarse = transient(c, ballast, skew, stop, 1, standby)
    fine = transient(c, ballast, skew, stop, 2, standby)
    for data in (observed, coarse, fine):
        check_event(data, stop)
    refinement = compare(coarse, fine)
    errors = compare(observed, fine)
    return dict(corner=asdict(c), resistance_ohm=ballast, skew=skew, stop_s=stop,
                measured=observed, reference=fine, refinement=refinement, errors=errors,
                passed=all(v < .1*LIMITS[k] for k, v in refinement.items())
                       and all(v < LIMITS[k] for k, v in errors.items()))


def attempt(function, *args):
    try:
        return function(*args)
    except (ArithmeticError, AttributeError, OSError, KeyError, TypeError, ValueError) as exc:
        return dict(passed=False, error=str(exc))


def bare_dc(exe, standby):
    # A solver can legitimately find an unstable root. Check both branches
    # against the observed split without prescribing which root it must find.
    text = pair(NOMINAL, 0, 0, 0, standby, op=True)
    data = simulate(exe, text, dict(dc_a="A", bus_v="V", rise1_k="K", rise2_k="K"))
    i = data["dc_a"]
    if not 0 <= i <= NOMINAL.load_a:
        raise ValueError(f"Invalid forward current split at {i} A")
    t1, v1 = equilibrium(NOMINAL, i, MISMATCH)
    t2, v2 = equilibrium(NOMINAL, NOMINAL.load_a-i)
    voltage_error = max(abs(data["bus_v"]-v1), abs(data["bus_v"]-v2))
    heat_error = max(abs(data["rise1_k"]+NOMINAL.ambient-t1), abs(data["rise2_k"]+NOMINAL.ambient-t2))
    return dict(passed=voltage_error < 1e-7 and heat_error < 1e-3,
                voltage_error_v=voltage_error, heat_error_k=heat_error, **data)


def evaluate(exe, standby, *, screen_only=False):
    points = {}
    for temp, rth, load in product((-40, 27, 85), (175, 250, 325), (.35, .5, .65)):
        key = f"{temp}C/{rth}K_per_W/{load}A"
        points[key] = attempt(screen, exe, Corner(temp, rth, load))
    trials = {}
    if not screen_only:
        trials["bare_op"] = attempt(bare_dc, exe, standby)
        for name, c, r, skew, stop in CASES:
            trials[name] = attempt(challenge, exe, c, r, skew, stop, standby)
    unmet = [name for name, data in {**points, **trials}.items() if not data["passed"]]
    return dict(passed=not unmet, unmet=unmet, screen_only=screen_only, standby_a=standby,
                trip_a=TRIP, limits=LIMITS, screen=points, trials=trials)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate", nargs="?", default=ROOT/"out/mirch", type=Path)
    parser.add_argument("--zero-start", action="store_true", help="Remove the 1 nA standby current")
    parser.add_argument("--report", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--screen-only", action="store_true", help="Run the single-branch AC and DC tests only")
    mode.add_argument("--deck", choices=[c[0] for c in CASES], help="Emit one transient deck and exit")
    args = parser.parse_args()
    if args.deck and args.report:
        parser.error("--deck only prints a deck, omit --report")
    if args.zero_start and args.screen_only:
        parser.error("--zero-start requires a transient")
    standby = 0. if args.zero_start else STANDBY
    if args.deck:
        _, c, r, skew, stop = next(t for t in CASES if t[0] == args.deck)
        print(pair(c, r, skew, stop, standby), end="")
        return 0
    exe = args.candidate.resolve()
    if not exe.is_file():
        parser.error(f"Missing candidate {exe}")
    if args.report and args.report.resolve() == exe:
        parser.error("Report would overwrite candidate")
    before = digest(exe)
    result = evaluate(exe, standby, screen_only=args.screen_only)
    result["candidate_sha256"] = before
    if not exe.is_file() or digest(exe) != before:
        result["unmet"].append("candidate_changed")
        result["passed"] = False
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    if args.screen_only:
        print("Single-branch AC and DC only")
    if not all(p["passed"] for p in result["screen"].values()):
        print("Incomplete corner screen")
    else:
        for label, key in [("Local stability", "critical_ohm"), ("Opposing 5% DC limit", "threshold_ohm")]:
            name, point = max(result["screen"].items(), key=lambda p: p[1][key])
            print(f"{label}  {point[key]*1000:.6f} mΩ at {name}")
    for name, trial in result["trials"].items():
        if "measured" in trial:
            measured = trial["measured"]
            trip = measured["trip_s"]
            edge = "no crossing" if trip is None else f"trip {trip*1e3:.6f} ms"
            print(f"{name:12} {measured['end_a']*1e3:10.5f} mA at {trial['stop_s']*1e3:g} ms  {edge}")
        elif "dc_a" in trial:
            print(f"{name:12} {trial['dc_a']*1e3:10.5f} mA")
    for name in result["unmet"]:
        trial = result["screen"].get(name) or result["trials"].get(name, {})
        print(f"Failed {name} {trial.get('error', trial)}")
    return int(not result["passed"])


if __name__ == "__main__":
    raise SystemExit(main())
