"""Match native moving-capacitor traces and adjoints to the analytic references."""
from __future__ import annotations

import math
import tempfile
from pathlib import Path

import moving_cap_oracle as oracle
from runner import run_mirch_json, values


def ramp(clamped=False, reverse=False, ramp_input=False):
    source = "pwl(0 0 1u 1)" if ramp_input else "1"
    drive = f"Vsrc out 0 {source}" if clamped else (
        f"Vsrc src 0 {source}\nR1 src out " + ("250k" if reverse else "500k"))
    coeff = "c0=2p c1=1p" if reverse else "c0=1p c1=2p"
    # The init=given sample at t=0 is the right limit for a moving clamp.
    # init=op would include a pre-motion DC current of zero in the trace.
    ic, init = ("ic=1", "init=given") if clamped else ("", "init=op")
    return f"""{drive}
C1 out 0 {coeff} t1=1u {ic}
.tran to=1u {init} maxstep=5n rtol=1e-6 atol=1e-9
.measure final v(out) at=1u
.measure iend i(Vsrc) at=1u
.measure charge i(Vsrc) integral
.end
"""


def solve(exe, flags, text):
    rc, rows, err, _ = run_mirch_json(exe, [*flags, "-"], stdin_text=text)
    if rc:
        raise ValueError(f"Moving capacitor exit {rc} {err[:240]}")
    return rows[0]


def paired_caps(exe):
    """Build one cyclic capacitor from two positive ramps on disjoint intervals."""
    text = """V1 src 0 1
R1 src n 200k
C1 n 0 c0=.75p c1=1.75p t0=0 t1=.4u
C2 n 0 c0=1.75p c1=.75p t0=.6u t1=1u
.tran to=1u maxstep=5n rtol=1e-6 atol=1e-9
.measure first v(n) at=.4u
.measure second v(n) at=.6u
.measure final v(n) at=1u
.measure charge i(V1) integral
.end
"""
    ref = oracle.piecewise_trapezoid_moving_cap(c_low=2.5e-12, c_high=3.5e-12)
    expected = dict(first=ref["vc_at_t1"], second=ref["vc_at_t2"],
                    final=ref["vc_final"], charge=ref["q_src_integral"])
    units = dict(first="V", second="V", final="V", charge="C")
    # Moving 0.5 pF of fixed capacitance from C2 to C1 preserves C(t).
    variants = [("original", []), ("shifted", ["C1.c0=1.25p", "C1.c1=2.25p", "C2.c0=1.25p", "C2.c1=.25p"])]
    errors = {}
    for label, edits in variants:
        rc, rows, err, _ = run_mirch_json(exe, ["--generic", "-", *edits], stdin_text=text)
        if rc:
            raise ValueError(f"Cyclic capacitor {label} exit {rc} {err[:240]}")
        observed = values(rows[0], units)
        errors[label] = {key: observed[key]-value for key, value in expected.items()}
    limits = dict(first=1e-6, second=1e-6, final=1e-6, charge=1e-18)
    passed = all(abs(run[key]) < lim for run in errors.values() for key, lim in limits.items())
    return dict(passed=passed, errors=errors, limits=limits, expected=expected)


def opposed_clamps(exe):
    """Resolve ±1 fA after cancellation of two opposing microampere currents."""
    text = """V1 n 0 1
C1 n 0 c0=1p c1=2p t1=1u ic=1
C2 n 0 c0=2p c1=1p t1=1u ic=1
.tran to=1u init=given rtol=1e-6 atol=1e-9
.measure current i(V1) at=500n
.measure charge i(V1) integral
.end
"""
    errors = {}
    for target, current in [("1p", 0), ("1.000000001p", -1e-15), (".999999999p", 1e-15)]:
        rc, rows, err, _ = run_mirch_json(exe, ["--generic", "-", f"C2.c1={target}"], stdin_text=text)
        if rc:
            raise ValueError(f"Opposed ramps {target} exit {rc} {err[:240]}")
        observed = values(rows[0], dict(current="A", charge="C"))
        errors[target] = dict(current=observed["current"]-current, charge=observed["charge"]-current*1e-6)
    limits = dict(current=1e-19, charge=1e-25)
    passed = all(abs(run[key]) < lim for run in errors.values() for key, lim in limits.items())
    return dict(passed=passed, errors=errors, limits=limits)


def evaluate(exe):
    cases = {
        "A1_clamped_ramp_forward": ramp(clamped=True),
        "A2_clamped_ramp_reverse": ramp(clamped=True, reverse=True),
        "A3a_series_rc_forward": ramp(),
        "A3b_series_rc_reverse_boost": ramp(reverse=True),
        "A3c_series_rc_ramp_v": ramp(ramp_input=True),
    }
    details = {}
    with tempfile.TemporaryDirectory() as tmp:
        for name, text in cases.items():
            path = Path(tmp) / f"{name}.csv"
            row = solve(exe, ["--generic", "--trace", str(path)], text)
            measured = values(row, dict(final="V", iend="A", charge="C"))
            result = oracle.check_trace_csv(name, path, "v(out)", "i(Vsrc)",
                                            rtol=1e-5, atol_i=1e-12, atol_q=1e-18, atol_e=1e-18)
            clamped = name.startswith(("A1_", "A2_"))
            for field, metric in [("final", "v_cap" if clamped else "vc_final"),
                                  ("iend", "i_src" if clamped else "i_src_final"),
                                  ("charge", "q_src_integral")]:
                check = result["errors"][metric]
                if abs(check["expected"] - measured[field]) > check["limit"]:
                    raise ValueError(f"{name} meter {field}={measured[field]}, expected {check['expected']}")
            result["rejected"] = row["stats"]["rejected"]
            details[name] = result

    details["A4_paired_cycle"] = paired_caps(exe)
    details["opposed_clamps"] = opposed_clamps(exe)
    result = solve(exe, ["sensitivity", "--json"], ramp())
    values(result, dict(final="V", iend="A", charge="C"))
    sensitivities = oracle.moving_cap_sensitivity_oracle()["sensitivities"]
    relative = {}
    for name, key, sign in [("final", "vc_final", 1), ("iend", "i_cap_final", -1),
                            ("charge", "q_delivered", -1)]:
        # The reference uses (C0, delta-C). Convert to independent (C0, C1)
        # derivatives, and change from delivered charge to source polarity.
        deriv = sensitivities[key]
        target = {"C1.c0": deriv["c0"]-deriv["dc"], "C1.c1": deriv["dc"], "R1.r": deriv["r"]}
        for field, ref in target.items():
            value = result["results"][name]["derivatives"][field]
            relative[f"{name}/{field}"] = abs(value/(sign*ref) - 1)
    worst = max(relative.values())
    details["A6_sensitivities"] = dict(passed=math.isfinite(worst) and worst < 1e-5,
                                        relative=relative, limit=1e-5)
    return dict(id="moving_capacitor", passed=all(d["passed"] for d in details.values()), details=details)
