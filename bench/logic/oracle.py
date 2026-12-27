"""Independent electrical reference and fixed measurement limits."""
import math
import os
from pathlib import Path
import subprocess

from adder import VDD, SLEW


def compile_reference(binary):
    subprocess.run([os.getenv("CXX", "c++"), "-std=c++20", "-O3",
                    Path(__file__).with_name("reference.cpp"), "-o", binary], check=True)


def simulate(binary, case, density, trace=None):
    inputs = " ".join(str(x) for pair in case.windows for x in pair)
    commands = (f"{case.bits} {case.span} {density} {case.skew} {int(case.coupled)} "
                f"{int(case.multiply)} {len(case.windows)-1} {inputs}")
    text = subprocess.check_output([binary, *([trace] if trace else [])],
                                   input=commands, text=True, timeout=max(180, 15*len(case.windows)))
    lines = iter(text.splitlines())
    values, wave, counts = {}, [], {}
    ranks = {}
    for j, start, end, prev, nxt in case.transitions():
        index, draw, active, nodes = next(lines).split()
        if int(index) != j:
            raise ValueError(f"reference skipped window {j}")
        values[f"q{j}"] = -1e-15 * float(draw)
        pins = {}
        for pin in case.pins:
            base = f"{pin}w{j}"
            value, low, high, *raw = map(float, next(lines).split())
            events = [(int(code), t) for code, t in zip(raw[::2], raw[1::2], strict=True)]
            half = [code for code, t in events if abs(code) == 50]
            counts[base] = [half.count(50), half.count(-50)]
            target = VDD * nxt[pin]
            if abs(value - target) > .001:
                raise ValueError(f"reference rail {base}: {value} vs {target}")
            pins[pin] = dict(rail=value, lo=low, hi=high, events=events)
            values[base+"rail"] = value
            if prev[pin] == nxt[pin]:
                values[base+"glitch"] = low if nxt[pin] else high
            else:
                # Retain ordinals only. No edge times are given to a timed worker.
                for mark in (20, 50, 80):
                    key = f"{base}t{mark}"
                    times = [t for code, t in events if code == (mark if nxt[pin] else -mark)]
                    if not times or not start <= times[-1] <= end:
                        raise ValueError(f"reference {key} missing final crossing {times}")
                    if len(times) > 1:
                        ranks[key] = len(times)
                    values[key] = times[-1] * 1e-12
        wave.append(dict(launch_ps=start, expected=nxt, active=int(active), nodes=int(nodes),
                         pins=pins))
    if next(lines, None) is not None:
        raise ValueError("excess reference output")
    return dict(values=values, wave=wave, counts=counts, ranks=ranks, density=density)


def metrics(case, raw):
    if not all(math.isfinite(x) for x in raw.values()):
        raise ValueError("nonfinite sample")
    result = {}
    for j, start, end, prev, nxt in case.transitions():
        result[f"energy_w{j}"] = -VDD * raw[f"q{j}"]
        for pin in case.pins:
            base = f"{pin}w{j}"
            result["rail_"+base] = raw[base+"rail"]
            if prev[pin] == nxt[pin]:
                result["glitch_"+base] = abs(raw[base+"glitch"] - VDD*nxt[pin])
            else:
                t20, t50, t80 = (raw[f"{base}t{mark}"] for mark in (20, 50, 80))
                ordered = t20 <= t50 <= t80 if nxt[pin] else t20 >= t50 >= t80
                if not ordered or min(t20, t80) < start*1e-12 or max(t20, t80) > end*1e-12:
                    raise ValueError(f"invalid edge order at {base}, {t20} {t50} {t80}")
                result["delay_"+base] = t50 - (start + SLEW/2)*1e-12
                result["slew_"+base] = abs(t80-t20)
    return result


def errors(case, actual, gold, refining=False):
    ref = metrics(case, gold)
    normalized = {}
    for key, value in metrics(case, actual).items():
        target = ref[key]
        if key.startswith("energy"):
            budget = 1e-17 + .01*abs(target)
        elif key.startswith("glitch"):
            budget = .005
        elif key.startswith("rail"):
            if not refining:
                target = VDD * round(target / VDD)
            budget = .001
        else:
            budget = 1e-12 + .005*abs(target)
        normalized[key] = abs(value-target)/budget
    return normalized


def reference(binary, case, trace=None):
    coarse = simulate(binary, case, 5)
    fine = simulate(binary, case, 10, trace)
    if coarse["counts"] != fine["counts"] or coarse["ranks"] != fine["ranks"]:
        raise ValueError("crossing counts changed under refinement")
    schedule = fine["ranks"] if case.multiply else None
    for key, _, op, args, _ in case.queries(schedule):
        if op == "when":
            rank = int(args.split()[0].split("=")[1])
            if rank != fine["ranks"].get(key, 1):
                raise ValueError(f"{key} query rank {rank} misses last crossing")
    limits = errors(case, coarse["values"], fine["values"], refining=True)
    worst = max(limits, key=limits.get)
    if limits[worst] > .1:
        raise ValueError(f"reference {worst} changed by {limits[worst]:.5g} budgets")
    fine["coverage"] = {
        pin: [sum(fine["counts"][f"{pin}w{j}"][k] for j, *_ in case.transitions())
              for k in (0, 1)]
        for pin in case.pins
    }
    if case.pattern in ("carry", "swap"):
        for pin, edges in fine["coverage"].items():
            if not min(edges):
                raise ValueError(f"{pin} failed bidirectional coverage: {edges}")
    fine["refinement"] = limits[worst]
    return fine
