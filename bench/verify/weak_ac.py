"""Can a cold diode's small-signal admittance survive a low-resistance contact?"""
from __future__ import annotations

import argparse
from dataclasses import replace
import json
import math
from pathlib import Path

from runner import ROOT, digest
from sharing import COLD, IS, K, TNOM, attempt, equilibrium, linear, simulate

FREQUENCY = 1e3
TOL = 1e-6
# Both currents in A. AC amplitude is arbitrary in a linearized system.
BIASES = [(0., 1e-22), (1e-17, 1e-22), (2e-16, 1e-18), (1e-14, 1e-17),
          (1e-12, 1e-15), (1e-9, 1e-12), (1e-6, 1e-9), (1e-3, 1e-6)]
CONTACTS = {
    "equal": (.209, .209, False),
    "unequal": (.209, .252, False),
    "probe": (.209, .252, True),
    "split": (.209, 2000., True),
}
CASES = {f"{name}-{i}": (dc, ac, *args) for name, args in CONTACTS.items()
         for i, (dc, ac) in enumerate(BIASES)}
SENSORS = {f"{kind}-{label}": (kind, drive) for kind in ("passive", "resistor", "clamp")
           for label, drive in (("1f", 1e-15), ("100p", 1e-10))}


def sensor(kind, drive):
    """A high impedance readout with optional clamp or its exact AC equivalent."""
    g = IS/(K*TNOM)
    load = {"passive": "", "resistor": f"R3 p 0 {1/g}\n",
            "clamp": "D1 p 0 clamp\n.model clamp d is=1e-14 rth=250 cth=1u\n"}
    y = 1e-11 + (0 if kind == "passive" else g) + 2j*math.pi*1e-12
    text = f"""Iload 0 bus DC 0 AC {drive}
R1 bus p 1m
{load[kind]}R2 p 0 100G
C1 p 0 1p
.ac freq=1
.measure vr v(bus) real
.measure vi v(bus) imag
.end
"""
    return text, drive*(1e-3+1/y)


def reference(dc, ac, r1, r2):
    """Independent single-leg impedances at the actual, generally unequal bias."""
    def bus(i, r):
        return equilibrium(COLD, i)[1]+r*i

    lo, hi = 0., dc
    for _ in range(60):
        mid = (lo+hi)/2
        if bus(mid, r1) > bus(dc-mid, r2):
            hi = mid
        else:
            lo = mid
    i = (lo+hi)/2
    if abs(bus(i, r1)-bus(dc-i, r2)) > 1e-11:
        raise ArithmeticError("Failed to resolve DC branch split")

    def impedance(current, r):
        # linear() uses half of the pair's load as the single-diode bias.
        result = linear(replace(COLD, load_a=2*current), FREQUENCY)
        return complex(result["real"]+r, result["imag"])

    z1, z2 = impedance(i, r1), impedance(dc-i, r2)
    v = ac/(1/z1 + 1/z2)
    return v, v/z1


def deck(dc, ac, r1, r2, probe):
    contact = "V1 bus sense 0\nR1 sense" if probe else "R1 bus"
    current = ".measure ir i(V1) real\n.measure ii i(V1) imag\n" if probe else ""
    return f"""Iload 0 bus DC {dc} AC {ac}
{contact} a {r1}
R2 bus b {r2}
D1 a 0 cold
D2 b 0 cold
.model cold d is=1e-14 rth={COLD.rth} cth=1u
.temp {COLD.ambient_c}
.ac freq={FREQUENCY}
.measure vr v(bus) real
.measure vi v(bus) imag
{current}.end
"""


def check(exe, dc, ac, r1, r2, probe):
    v, i = reference(dc, ac, r1, r2)
    return assess(exe, deck(dc, ac, r1, r2, probe), v, i if probe else None)


def assess(exe, text, v, i=None):
    expected = dict(vr=v.real, vi=v.imag)
    units = dict(vr="V", vi="V")
    if i is not None:
        expected.update(ir=i.real, ii=i.imag)
        units.update(ir="A", ii="A")
    observed = simulate(exe, text, units)
    errors = dict(voltage=abs(complex(observed["vr"], observed["vi"])-v)/abs(v))
    if i is not None:
        errors["current"] = abs(complex(observed["ir"], observed["ii"])-i)/abs(i)
    return dict(passed=max(errors.values()) < TOL, measured=observed,
                reference=expected, relative_errors=errors)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate", nargs="?", default=ROOT/"out/mirch", type=Path)
    parser.add_argument("--sensor", action="store_true", help="Also check six 1 Hz input impedance cases")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--deck", choices=sorted(CASES.keys() | SENSORS.keys()), help="Emit one deck and exit")
    mode.add_argument("--report", type=Path)
    args = parser.parse_args()
    if args.deck:
        print(sensor(*SENSORS[args.deck])[0] if args.deck in SENSORS else deck(*CASES[args.deck]), end="")
        return 0
    exe = args.candidate.resolve()
    if not exe.is_file():
        parser.error(f"Missing candidate {exe}")
    if args.report and args.report.resolve() == exe:
        parser.error("Report would overwrite candidate")
    before = digest(exe)
    results = {}
    for name, data in CASES.items():
        results[name] = dict(frequency_hz=FREQUENCY, dc_a=data[0], ac_a=data[1], r1_ohm=data[2], r2_ohm=data[3],
                             probe=data[4], **attempt(check, exe, *data))
    if args.sensor:
        for name, (kind, drive) in SENSORS.items():
            results[name] = dict(ac_a=drive, frequency_hz=1., device=kind,
                                 **attempt(assess, exe, *sensor(kind, drive)))
    unresolved = [name for name, row in results.items() if "error" in row]
    inaccurate = [name for name, row in results.items() if not row["passed"] and "error" not in row]
    changed = not exe.is_file() or digest(exe) != before
    success = not (unresolved or inaccurate or changed)
    report = dict(passed=success, candidate_sha256=before, candidate_changed=changed,
                  sensor=args.sensor, limit=TOL, unresolved=unresolved,
                  inaccurate=inaccurate, cases=results)
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    if changed:
        print("Candidate changed during replay")
    if unresolved:
        first = unresolved[0]
        print(f"{len(unresolved)} unresolved. First failure {first} {results[first]['error']}")
    if inaccurate:
        first = max(inaccurate, key=lambda n: max(results[n]["relative_errors"].values()))
        print(f"{len(inaccurate)} out of tolerance. Worst case {first} {results[first]}")
    return int(not success)


if __name__ == "__main__":
    raise SystemExit(main())
