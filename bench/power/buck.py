"""Screen a 500 kHz buck at both line extremes, checking each answer against the LC laws."""
import argparse
from itertools import product
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "python"))
from mirch import CaseError, WorkerError, ask_many, study

DECK = ROOT / "examples/power/buck.cir"
# uH -> (mOhm, saturation rating A, price in thousandths of a dollar)
COILS = {2.2: (62, 2.6, 120), 3.3: (45, 3, 180), 4.7: (35, 3.5, 250), 10: (22, 4.6, 440)}
# Derated uF -> (ESR mOhm, price)
BANKS = {11: (8, 35), 28: (3.5, 95), 42: (2.3, 140), 95: (22, 310)}
# Small-signal mOhm at 5 V -> (Cgs pF, Cgd pF, price)
FETS = {115: (80, 22, 70), 45: (190, 55, 140), 18: (460, 140, 260)}
SHORT = [(4.7, 11, 115), (4.7, 11, 45), (10, 11, 115)]
LINES = (10.8, 13.2)
MINIMUM_V = 3.135
RIPPLE_V = .030
# Vout(50 us) must clear brownout and cannot exceed Vout(44 us) by more than ripple.
REQUIRED_AT_44 = MINIMUM_V - RIPPLE_V


def price(parts):
    coil, bank, fet = parts
    return (COILS[coil][2] + BANKS[bank][1] + FETS[fet][2] + 60) / 1000


def startup_ceiling(parts):
    """Upper bound on Vout at 44 us if iL never exceeds the screening limit."""
    coil, bank, _ = parts
    limit = .85*COILS[coil][1]
    # The load takes 11.7 uC by 44 us. The bank starts at zero.
    return (limit*44 - 11.7)/bank + BANKS[bank][0]*1e-3*(limit - .3)


def design(base, parts, vin):
    coil, bank, fet = parts
    gs, gd, _ = FETS[fet]
    return (base.edit("vin", vin).edit("lval", f"{coil}u").edit("dcr", f"{COILS[coil][0]}m")
            .edit("cval", f"{bank}u").edit("esr", f"{BANKS[bank][0]}m")
            .edit("ron", f"{fet}m").edit("cgs", f"{gs}p").edit("cgd", f"{gd}p"))


def grade(parts, vin, answer):
    coil, bank, _ = parts
    inductance, cap = coil*1e-6, bank*1e-6
    dcr, rating, _ = COILS[coil]
    value = answer.value
    i0, i4, i5 = (value(k, "A") for k in ("i0", "i4", "i5"))
    v0, v4, v5 = (value(k, "V") for k in ("v0", "v4", "v5"))
    output = value("output", "V*s")
    q = value("charge", "C")

    # Integrate KVL and KCL independently over five periods, including the bleed.
    i_error = (value("drive", "V*s") - output - dcr*1e-3*q)/inductance - (i5-i0)
    v_error = (q - 1.8*10e-6 - output/1e7)/cap - (v5-v0)
    if not (abs(i_error) < 0.5e-3 and abs(v_error) < 5e-6):
        raise ValueError(f"filter imbalance {i_error} A, {v_error} V")

    line_j = -vin*value("line", "C")
    driver_j = -5*value("driver", "C")
    supply_j = line_j + driver_j
    if not (line_j > 0 and driver_j > 0):
        raise ValueError(f"unexpected supply energies {line_j} J and {driver_j} J")
    stored_j = 0.5*(inductance*(i5**2-i0**2) + cap*(v5**2-v0**2))
    # Test each state too. A rise in one store can hide a fall in the other.
    repeat = (abs(stored_j) <= 0.001*supply_j
              and max(abs(i5-i4), abs(i5-i0)) <= 0.01
              and max(abs(v5-v4), abs(v5-v0)) <= 0.001)
    ratio = 1.8*output/supply_j
    duty = value("gate", "V*s")/(5*10e-6)
    if not (0 < duty < 1 and (not repeat or 0 < ratio <= 1)):
        raise ValueError(f"unphysical duty or steady power ratio {duty}, {ratio}")

    status = answer.status("ready")
    elapsed = None
    if status == "ok":
        elapsed = value("ready", "s") - 50.1e-6
    elif status not in ("not_settled", "uncertain_settling"):
        raise ValueError(f"unknown settling result {status}")
    light = value("light_max", "V") - value("light_min", "V")
    heavy = value("heavy_max", "V") - value("heavy_min", "V")
    droop, peak = value("droop", "V"), value("peak", "A")
    tests = {"light_ripple": light <= RIPPLE_V, "heavy_ripple": heavy <= RIPPLE_V,
             "brownout": droop >= MINIMUM_V, "peak": peak <= .85*rating}
    unavailable = []
    if status == "uncertain_settling":
        unavailable.append("settling")
    else:
        tests["settling"] = elapsed is not None and elapsed <= 18e-6
    if repeat:
        tests["efficiency"] = ratio >= .85
    else:
        unavailable.append("efficiency")
    return dict(vin=vin, light_v=light, heavy_v=heavy, min_v=droop, peak_a=peak,
                ready=status, elapsed_s=elapsed, duty=duty, line_j=line_j, driver_j=driver_j,
                stored_j=stored_j, window_ratio=ratio, efficiency=ratio if repeat else None,
                balance_a=i_error, balance_v=v_error, steps=answer.row["stats"]["steps"],
                failed=[name for name, ok in tests.items() if not ok], unavailable=unavailable)


def compare_reference(row):
    """Pinned ngspice-47 values for the first BOM. Regenerate with buck_reference.py."""
    # Droop V, peak A, gate area / (5 V * window), time from load edge s.
    reference = {10.8: (3.17020, 2.64312, .331786, 1.3417e-6),
                 13.2: (3.20238, 2.56033, .272496, 0)}
    for name, expected, limit in zip(("min_v", "peak_a", "duty", "elapsed_s"),
                                     reference[row["vin"]], (.001, .005, .001, 20e-9), strict=True):
        if row[name] is None or not abs(row[name]-expected) <= limit:
            raise ValueError(f"{name} expected {expected} ± {limit}, got {row[name]}")


def screen(mirch, jobs, full, cheapest):
    start = time.perf_counter()
    if not 1 <= jobs <= 128:
        raise ValueError("Expected 1 to 128 workers")
    parts = sorted(product(COILS, BANKS, FETS), key=price) if full or cheapest else SHORT
    rows = {p: [] for p in parts}
    errors = []
    requested = solved = 0

    def query(base, cases):
        nonlocal requested, solved
        requested += len(cases)
        edits = (design(base, p, vin) for p, vin in cases)
        for (p, vin), answer in zip(cases, ask_many(edits, jobs=jobs), strict=True):
            if isinstance(answer, CaseError):
                errors.append(f"{p} at {vin} V: {answer}")
                continue
            solved += 1
            try:
                row = grade(p, vin, answer)
                if p == SHORT[0]:
                    compare_reference(row)
                if (startup_ceiling(p) < REQUIRED_AT_44 and
                        not {"peak", "brownout", "light_ripple"}.intersection(row["failed"])):
                    raise ValueError("inconsistent startup charge bound")
                rows[p].append(row)
            except (ValueError, KeyError) as error:
                errors.append(f"{p} at {vin} V: {error}")

    def rejected(p):
        return any(r["failed"] for r in rows[p])

    with study(DECK, mirch=mirch, timeout=300) as base:
        if cheapest:
            candidates = [p for p in parts if startup_ceiling(p) >= REQUIRED_AT_44]
            # Test a cheap batch at low line. Only a definite violation rules
            # out its other corner. The first certified price ends the search.
            for i in range(0, len(candidates), jobs):
                batch = candidates[i:i+jobs]
                query(base, [(p, LINES[0]) for p in batch])
                remaining = [p for p in batch if not rejected(p)]
                if remaining:
                    query(base, [(p, LINES[1]) for p in remaining])
                if errors or any(not rejected(p) for p in remaining):
                    break
        else:
            query(base, list(product(parts, LINES)))

    qualified = []
    designs = []
    for p in parts:
        ceiling = startup_ceiling(p)
        if cheapest and ceiling < REQUIRED_AT_44:
            status = "excluded_by_charge"
        elif not rows[p]:
            status = "unexamined"
        elif rejected(p):
            status = "failed"
        elif len(rows[p]) < len(LINES) or any(r["unavailable"] for r in rows[p]):
            status = "unresolved"
            errors.append(f"{p} has no definite verdict")
        else:
            status = "passed"
            qualified.append(p)
        designs.append(dict(coil_uH=p[0], bank_uF=p[1], fet_mOhm=p[2], usd=price(p),
                            status=status, ceiling_at_44us_v=ceiling, corners=rows[p]))
    # Detect a change to the design decision even on a fully solved run.
    if not errors and (not qualified or qualified[0] != SHORT[0]):
        errors.append("expected the 4.7 uH / 11 uF / 115 mOhm stage to be cheapest")
    winner = next((d for d in designs if d["status"] == "passed"), None)
    return dict(requested=requested, solved=solved, errors=errors, verified=not errors,
                seconds=time.perf_counter()-start, designs=designs, passed=len(qualified),
                winner=winner if not errors else None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", default=ROOT / "out/mirch", type=Path)
    parser.add_argument("--jobs", default=1, type=int)
    scope = parser.add_mutually_exclusive_group()
    scope.add_argument("--full", action="store_true", help="both lines for all 48 bills of materials")
    scope.add_argument("--cheapest", action="store_true", help="stop after finding a minimum price")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args()
    result = screen(args.mirch, args.jobs, args.full, args.cheapest)
    if args.json:
        print(json.dumps(result, allow_nan=False))
    else:
        print(f"{result['solved']}/{result['requested']} solved in {result['seconds']:.2f} s")
        if args.cheapest:
            excluded = sum(d["status"] == "excluded_by_charge" for d in result["designs"])
            print(f"{excluded} designs excluded by charge balance")
        else:
            print(f"{result['passed']}/{len(result['designs'])} designs passed")
        for item in result["designs"]:
            if args.cheapest and item != result["winner"]:
                continue
            if args.full and item["status"] != "passed":
                continue
            print(f"${item['usd']:.3f}  {item['coil_uH']} uH / {item['bank_uF']} uF / "
                  f"{item['fet_mOhm']} mOhm")
            for r in item["corners"]:
                efficiency = f"{r['efficiency']:.2%}" if r["efficiency"] is not None else "withheld"
                ready = f"{r['elapsed_s']*1e6:.2f} us" if r["elapsed_s"] is not None else r["ready"]
                if r["elapsed_s"] == 0:
                    ready = "throughout window"
                verdict = r["failed"] + [f"unknown {k}" for k in r["unavailable"]]
                print(f"  {r['vin']} V  min {r['min_v']:.4f} V  peak {r['peak_a']:.3f} A  "
                      f"ready {ready}  efficiency {efficiency}  {', '.join(verdict) or 'pass'}")
        for error in result["errors"]:
            print(error, file=sys.stderr)
    return int(not result["verified"])


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, WorkerError) as error:
        sys.exit(f"Buck study failed: {error}")
