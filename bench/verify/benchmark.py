"""Timed scripts. Compute references and score results outside each interval."""
from __future__ import annotations

import math
import random
import statistics
import sys
import tempfile
import time
from pathlib import Path

from runner import (ROOT, mirch_to_ngspice_cmg, parse_rows, run_command, run_wave,
                    values, wave_crossing, wave_integral)

sys.path.insert(0, str(ROOT))
from bench.linear.generate import deck

RC = ROOT / "examples/filter.mi"
MIXED = ROOT / "models/mixed/buffer.cir"
RC_UNITS = dict(low="s", high="s", rise="s", final="V", charge_in="C", energy="J")
MIXED_UNITS = dict(driver_fall="s", output_rise="s", output_fall="s",
                   driver_rise="s", bulk_charge="C", fin_charge="C")
RC_LIMITS = dict(low=1e-9, high=1e-9, rise=1e-9, final=1e-3, charge_in=1e-12, energy=1e-12)
MIXED_LIMITS = dict(driver_fall=1e-13, output_rise=1e-13, output_fall=1e-13,
                    driver_rise=1e-13, bulk_charge=5e-18, fin_charge=5e-18)


def score(observed, reference, limits):
    errors = {}
    for key, limit in limits.items():
        err = observed[key] - reference[key]
        if not math.isfinite(err):
            raise ValueError(f"Nonfinite measurement or reference for {key}")
        errors[key] = err / limit
    return max(map(abs, errors.values()))


def run_mirch(exe, args, stdin=None, *, count=1, missing=False):
    res = run_command([str(exe), *args], stdin_text=stdin, measure=True)
    rows = parse_rows(res["stdout"])
    if len(rows) != count or res["rc"] != int(missing):
        raise ValueError(f"Expected {count} rows and exit {int(missing)}, got "
                         f"{len(rows)} and {res['rc']} {res['stderr'][:240]}")
    return rows, res["child_rss_kib"]


def cold(exe, args):
    rows, rss = run_mirch(exe, args)
    row = rows[0]
    units = RC_UNITS if args[0] == str(RC) else MIXED_UNITS
    return dict(values=values(row, units), rss_kib=rss, stats=row["stats"])


def external_rc(exe, xyce, step, rtol):
    ts, w, _, rss = run_wave(exe, "V1 src 0 1\nR1 src out 1k\nC1 out 0 1n ic=0",
                             ["v(out)", "i(v1)"], stop=5e-6, step=step, reltol=rtol,
                             uic=True, xyce=xyce, measure=True)
    # ngspice UIC can omit t=0. Xyce's initial current may be the pre-step value.
    # Use the known right limit at startup in both charge quadratures.
    if ts[0] > 0:
        ts.insert(0, 0.0)
        w["v(out)"].insert(0, 0.0)
        w["i(v1)"].insert(0, -0.001)
    else:
        w["i(v1)"][0] = -0.001
    low = wave_crossing(ts, w["v(out)"], 0.1, "rise")
    high = wave_crossing(ts, w["v(out)"], 0.9, "rise")
    q = wave_integral(ts, w["i(v1)"])
    return dict(values=dict(low=low, high=high, rise=high-low, final=w["v(out)"][-1],
                            charge_in=q, energy=-q), rss_kib=rss)


def external_mixed(ngspice, osdi, step, rtol):
    body = mirch_to_ngspice_cmg(MIXED.read_text().partition(".tran")[0])
    ts, w, _, rss = run_wave(ngspice, body, ["v(mid)", "v(out)", "i(vbulk)", "i(vfin)"],
                             stop=850e-12, step=step, reltol=rtol, osdi=osdi, measure=True)
    result = {prefix + "_" + direction: wave_crossing(ts, w[probe], 0.4, direction)
              for prefix, probe in [("output", "v(out)"), ("driver", "v(mid)")]
              for direction in ("rise", "fall")}
    result.update(bulk_charge=wave_integral(ts, w["i(vbulk)"]),
                  fin_charge=wave_integral(ts, w["i(vfin)"]))
    return dict(values=result, rss_kib=rss)


def sweep(jobs, repeats, reference, limits):
    rng = random.Random(479)
    points = [dict(engine=engine, setting=setting, runs=[]) for engine, setting, *_ in jobs]
    order = list(range(len(jobs)))
    for _ in range(repeats):
        rng.shuffle(order)
        for i in order:
            engine, setting, func, args = jobs[i]
            start = time.perf_counter()
            try:
                result = func(*args)
                result["wall_ms"] = (time.perf_counter() - start)*1000
                result["score"] = score(result["values"], reference, limits)
                result["passed"] = result["score"] <= 1
                if not result["passed"]:
                    k = max(limits, key=lambda k: abs(result["values"][k]-reference[k])/limits[k])
                    result["discrepancy"] = dict(metric=k, observed=result["values"][k],
                                                 expected=reference[k], limit=limits[k])
            except (OSError, RuntimeError, ValueError, KeyError) as exc:
                result = dict(passed=False, error=str(exc),
                              wall_ms=(time.perf_counter() - start)*1000)
            points[i]["runs"].append(result)
    for point in points:
        runs = point["runs"]
        point["passed"] = all(r["passed"] for r in runs)
        point["wall_ms"] = statistics.median(r["wall_ms"] for r in runs)
        if all("score" in r for r in runs):
            point["score"] = max(r["score"] for r in runs)
    frontier = []
    for p in sorted(points, key=lambda p: (p["wall_ms"], p.get("score", math.inf))):
        if p["passed"] and (not frontier or p["score"] < frontier[-1]["score"]):
            frontier.append({k: p[k] for k in ("engine", "setting", "wall_ms", "score")})
    # A coarse external point may exceed a budget. An unavailable reference
    # leaves the requested comparison incomplete even if the candidate passed.
    candidates = [p for p in points if p["engine"] == "candidate"]
    passed = bool(candidates) and all(p["passed"] for p in candidates)
    complete = all("score" in p for p in points)
    return dict(passed=passed and complete, candidate_passed=passed,
                comparison_complete=complete, reference=reference, limits=limits,
                points=points, pareto_frontier=frontier)


def engines(args):
    yield "candidate", args.candidate
    if args.baseline:
        yield "baseline", args.baseline


def audit_rc_filter(args):
    final = 1 - math.exp(-5.0)
    exact = dict(low=-1e-6*math.log(.9), high=1e-6*math.log(10), rise=1e-6*math.log(9),
                 final=final, charge_in=-1e-9*final, energy=1e-9*final)
    jobs = []
    for name, exe in engines(args):
        opts = [str(RC), "--experiment", "charge"]
        jobs.append((name, "auto", cold, (exe, opts)))
        for rtol, atol in (("1e-3", "1uV"), ("1e-4", "100nV"), ("1e-5", "10nV"), ("1e-6", "1nV")):
            flags = ["--generic", f"step.rtol={rtol}", f"step.atol={atol}"]
            jobs.append((name, f"generic {rtol} {atol}", cold, (exe, opts + flags)))
    for name, exe in (("ngspice", args.ngspice), ("Xyce", args.xyce)):
        if exe:
            for step, rtol in (("50n", "1e-3"), ("10n", "1e-5")):
                jobs.append((name, f"{step} {rtol}", external_rc, (exe, name == "Xyce", step, rtol)))
    return sweep(jobs, args.repeats, exact, RC_LIMITS)


def audit_mixed_buffer(args):
    # The finest reference is never scored against itself.
    ref = external_mixed(args.ngspice, args.osdi, "0.1p", "1e-7")["values"]
    check = external_mixed(args.ngspice, args.osdi, "0.2p", "1e-7")["values"]
    delta = score(check, ref, MIXED_LIMITS)
    if delta > 0.1:
        raise ValueError(f"Mixed reference changed by {delta:g} budgets on refinement (limit 0.1)")
    jobs = []
    for name, exe in engines(args):
        opts = [str(MIXED), "--osdi", str(args.osdi)]
        jobs.append((name, "default", cold, (exe, opts)))
        for step, rt, at in (("5p", "1e-3", "1e-5"), ("2p", "1e-3", "1e-5"),
                             ("1p", "1e-4", "1e-6"), ("0.5p", "2e-6", "2e-9")):
            flags = [f"tran.maxstep={step}", f"tran.rtol={rt}", f"tran.atol={at}"]
            jobs.append((name, f"{step} {rt} {at}", cold, (exe, opts + flags)))
    for step, rt in (("1p", "1e-5"), ("0.2p", "1e-7")):
        jobs.append(("ngspice", f"{step} {rt}", external_mixed, (args.ngspice, args.osdi, step, rt)))
    result = sweep(jobs, args.repeats, ref, MIXED_LIMITS)
    result["reference_refinement_score"] = delta
    return result


def lifecycle(exe, flags, cases, *, missing=False):
    """Run a batch with edits, then check each observation against a fresh process."""
    start = time.perf_counter()
    script = ""
    prev = None
    for i, (path, edit) in enumerate(cases):
        target = "-" if path == prev else f'"{path}"'
        script += f"r{i} {target} {edit}\n"
        prev = path
    rows, rss = run_mirch(exe, [*flags, "--batch", "--reuse"], script,
                         count=len(cases), missing=missing)
    observations = [r["results"] for r in rows]
    elapsed = (time.perf_counter()-start)*1000
    for i, ((path, edit), row) in enumerate(zip(cases, rows)):
        incomplete = missing and i == 1
        if row["case"] != f"r{i}":
            raise ValueError(f"Wrong batch case {row['case']} at position {i}")
        if incomplete:
            if (row["solve"] != "ok" or row["status"] != "incomplete"
                    or row["results"]["high"]["status"] != "no_crossing_in_window"):
                raise ValueError(f"Expected missing 90% crossing, got {row}")
        else:
            units = RC_UNITS if path == RC else MIXED_UNITS if path == MIXED else None
            values(row, units)
        fresh, _ = run_mirch(exe, [*flags, str(path), *edit.split()], missing=incomplete)
        if (fresh[0]["results"] != row["results"] or fresh[0]["status"] != row["status"]
                or fresh[0]["solve"] != row["solve"]):
            raise ValueError(f"Batch disagrees with fresh run at {path.name} {edit}")
        if observations[i].keys() != observations[0].keys():
            raise ValueError(f"Changed measurement set at {path.name} {edit}")
        if 0 < i < len(rows)-1 and observations[i] == observations[0]:
            raise ValueError(f"No observable change at {path.name} {edit}")
    if observations[-1] != observations[0]:
        raise ValueError("Batch failed to restore baseline")
    return dict(wall_ms=elapsed, rss_kib=rss, observations=observations,
                elaboration=[r["stats"].get("elaboration") for r in rows])


def check_rc_batch(records):
    for fields, c in zip(records, (1e-9, 3e-9, 5e-10, 1e-9), strict=True):
        tau = 1e3*c
        final = 1.0 - math.exp(-5e-6/tau)
        expected = dict(low=-tau*math.log(.9), high=tau*math.log(10), rise=tau*math.log(9),
                        final=final, charge_in=-c*final, energy=c*final)
        for name, value in expected.items():
            field = fields[name]
            if field.get("unit") != RC_UNITS[name]:
                raise ValueError(f"Wrong unit on {name} at C={c}")
            if name in ("high", "rise") and expected["high"] > 5e-6:
                if field["status"] != "no_crossing_in_window" or "value" in field:
                    raise ValueError(f"Expected missing {name} at C={c}, got {field}")
            elif field["status"] != "ok" or abs(field["value"]-value) > RC_LIMITS[name]:
                raise ValueError(f"Wrong {name} at C={c}, got {field} expected {value}")


def audit_edits(args):
    cases = [("filter", ["--generic", "--experiment", "charge"],
              [(RC, e) for e in ("", "dut.c=3nF", "dut.c=500pF", "")])]
    if args.osdi:
        cases.append(("mixed", ["--osdi", str(args.osdi)],
                      [(MIXED, e) for e in ("", "Cload.c=4f", "Mfp.nfin=9 Mbp.w=3u", "")]))
    records = {}
    for name, flags, edits in cases:
        records[name] = lifecycle(args.candidate, flags, edits, missing=name == "filter")
    check_rc_batch(records["filter"]["observations"])
    return dict(passed=True, **records)


def linear_case(exe, family, n, mode, refined=False):
    start = time.perf_counter()
    lines = list(deck(family, n))
    tran = next(i for i, line in enumerate(lines) if line.startswith(".tran "))
    if refined:
        lines[tran] = ".tran to=2n maxstep=10p rtol=.00025 atol=.000025"
    data = "\n".join(lines) + "\n"
    if mode == "cold":
        rows, rss = run_mirch(exe, ["--generic", "-"], data)
        units = dict(sample="V", final="V", charge="C")
        if family == "bus":
            units["victim"] = "V"
        result = dict(rss_kib=rss, values=values(rows[0], units), stats=rows[0]["stats"])
        result["wall_ms"] = (time.perf_counter()-start)*1000
        return result
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp) / "base.cir"
        base.write_text(data)
        if mode == "sweep":
            cases = [(base, e) for e in ("", "Mn0.w=.85u", "Mn0.w=1.15u", "")]
        else:
            tap = n*n//2 if family == "mesh" else n//2*8
            lines[tran:tran] = [f"Rtap y{tap} probe 200", "Ctap probe 0 5f"]
            edit = Path(tmp) / "edit.cir"
            edit.write_text("\n".join(lines)+"\n")
            cases = [(base, ""), (edit, ""), (base, "")]
        generation_ms = (time.perf_counter()-start)*1000
        result = lifecycle(exe, ["--generic"], cases)
        result["wall_ms"] += generation_ms
        return result


def audit_linear(args):
    rng = random.Random(479)
    result = {}
    for family, n in (("mesh", 16), ("bus", 32)):
        reference = linear_case(args.baseline or args.candidate, family, n, "cold", True)["values"]
        records = {}
        for mode in ("cold", "sweep", "topology"):
            runs = {name: [] for name, exe in engines(args)}
            for _ in range(args.repeats):
                order = list(engines(args))
                rng.shuffle(order)
                for name, exe in order:
                    trial = linear_case(exe, family, n, mode)
                    if mode == "cold":
                        trial["refinement_delta"] = {k: trial["values"][k]-v for k, v in reference.items()}
                    runs[name].append(trial)
            records[mode] = {name: dict(wall_ms=statistics.median(r["wall_ms"] for r in trials),
                                         runs=trials) for name, trials in runs.items()}
        result[f"{family}_{n}"] = records
    return dict(passed=True, workloads=result)
