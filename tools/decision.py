"""Compare transient designs under explicit engineering and model margins.

Read a JSON plan from FILE or stdin. Each candidate supplies a transient deck,
device overrides or both. A candidate must pass any limits and beat remaining
competitors on every objective by more than its margin after allowing for
numerical drift and model uncertainty.
The numerical estimate is empirical. See bench/decision/README.md.
"""

from contextlib import contextmanager
from dataclasses import asdict, dataclass
import json
import math
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "python"), str(ROOT)]
from mirch._worker import Worker, WorkerError, arguments, decode


CONTROLS = {"rtol": "", "atol": "V", "maxstep": "s"}
ANALYTIC = ("exact-rc", "pulse-rc")
PASSIVE_MODES = ("rc-snapshot", "rc-forest", "rc-mesh", "rc-krylov", "rc-mesh-krylov")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique(pairs):
    obj = dict(pairs)
    require(len(obj) == len(pairs), "duplicate JSON field")
    return obj


def fields(obj, required, optional=()):
    require(isinstance(obj, dict), f"expected object with {required}")
    missing = set(required) - obj.keys()
    extra = obj.keys() - set(required) - set(optional)
    require(not missing and not extra, f"missing fields {sorted(missing)}, unknown {sorted(extra)}")


def number(x):
    require(type(x) in (int, float) and math.isfinite(x), f"expected a finite number, got {x!r}")
    return float(x)


def name(x):
    require(isinstance(x, str) and x and not any(c.isspace() for c in x),
            f"expected a single nonempty token, got {x!r}")
    return x


@dataclass(frozen=True)
class Goal:
    probe: str | dict[str, str]
    unit: str
    prefer: str
    margin: float
    model: float | None
    factor: float | dict[str, float]
    output_unit: str
    limit: float | None

    @classmethod
    def parse(cls, label, spec):
        require(isinstance(spec, dict), f"expected goal definition for {label}")
        bound = next((k for k in ("at_most", "at_least") if k in spec), None)
        required = ("unit", bound) if bound else ("unit", "prefer", "margin")
        fields(spec, required, ("probe", "model", "factor", "output_unit"))
        probe = spec.get("probe", label)
        if isinstance(probe, dict):
            probe = {name(key): name(value) for key, value in probe.items()}
        else:
            probe = name(probe)
        if bound:
            prefer = "min" if bound == "at_most" else "max"
            margin, limit = 0., number(spec[bound])
        else:
            prefer = spec["prefer"]
            require(prefer in ("min", "max"), f"{label} needs prefer=min or max")
            margin, limit = number(spec["margin"]), None
        model = number(spec["model"]) if "model" in spec else None
        require(margin >= 0 and (model is None or model >= 0), f"negative margin for {label}")
        factor = spec.get("factor", 1)
        if isinstance(factor, dict):
            factor = {name(k): number(v) for k, v in factor.items()}
        else:
            factor = number(factor)
        unit = name(spec["unit"])
        return cls(probe, unit, prefer, margin, model, factor, name(spec.get("output_unit", unit)), limit)

    def source(self, case):
        return self.probe[case] if isinstance(self.probe, dict) else self.probe

    def value(self, results, case):
        probe = self.source(case)
        require(probe in results, f"{case} missing measurement {probe}")
        item = results[probe]
        require(item.get("status") == "ok" and item.get("unit") == self.unit,
                f"{case} {probe} expected {self.unit}, got {item}")
        factor = self.factor[case] if isinstance(self.factor, dict) else self.factor
        return number(factor * number(item["value"]))


def parse(plan, root):
    fields(plan, ("cases", "goals", "levels"), ("deck",))
    require(isinstance(plan["goals"], dict) and plan["goals"], "supply at least one goal")
    goals = {name(key): Goal.parse(key, value) for key, value in plan["goals"].items()}
    require(any(g.limit is None for g in goals.values()), "include an objective to compare within limits")
    levels = plan["levels"]
    require(isinstance(levels, list) and len(levels) >= 3, "supply at least three refinement levels")
    for i, level in enumerate(levels):
        fields(level, CONTROLS)
        for key in CONTROLS:
            x = number(level[key])
            require(x > 0 and (not i or x < levels[i-1][key]),
                    f"level {i} needs positive and strictly decreasing {key}")
    require(isinstance(plan["cases"], dict) and len(plan["cases"]) >= 2, "supply at least two cases")
    cases = {}
    for label, spec in plan["cases"].items():
        name(label)
        fields(spec, (), ("deck", "set"))
        path = spec.get("deck", plan.get("deck"))
        require(isinstance(path, str) and path, f"{label} needs a deck")
        path = str((root / path).absolute())
        require(all(ord(c) >= 32 for c in path), "deck paths cannot contain control characters")
        tokens = []
        overrides = spec.get("set", {})
        require(isinstance(overrides, dict), f"{label} expected an object for set")
        for key, value in sorted(overrides.items()):
            require("=" not in name(key) and key.lower() not in {"tran." + c for c in CONTROLS},
                    f"invalid or reserved override {key}")
            token = name(value) if isinstance(value, str) else str(number(value))
            tokens.append(f"{key}={token}")
        cases[label] = (path, tuple(tokens))
    for key, goal in goals.items():
        if isinstance(goal.probe, dict):
            require(goal.probe.keys() == cases.keys(), f"{key} needs exactly one probe per case")
        if isinstance(goal.factor, dict):
            require(goal.factor.keys() == cases.keys(), f"{key} needs exactly one factor per case")
    return goals, levels, cases


class Inputs:
    """Each source path may supply only one version during a comparison."""

    def __init__(self):
        self.files = {}

    def check(self, row, path, where):
        files = row.get("record", {}).get("inputs")
        if not files or files[0]["path"] != str(path):
            raise ValueError(f"{where} missing source record for {path}")
        for entry in files:
            # The record describes the bytes parsed by this invocation.
            # Looking at the file on disk now could miss an edit and undo.
            source = entry["path"]
            # A "." component and duplicate separators never change a
            # Linux lookup. Keep ".." verbatim. A symlink before it may
            # lead to an entirely different parent directory.
            if "/./" in source or "//" in source:
                source = str(Path(source))
            digest = entry["sha256"]
            previous, first = self.files.setdefault(source, (digest, where))
            if previous != digest:
                raise ValueError(f"{source} changed between {first} and {where}. "
                                 "Repeat the comparison with stable inputs.")


@contextmanager
def batches(command, timeout, *, inspect=False):
    # Keep one process across refinements, with a fresh deadline per round.
    # Every row still names its deck so even --reuse checks disk changes.
    worker = None
    sent = 0

    def read(groups):
        nonlocal worker, sent
        if worker is None:
            worker = Worker([*command, "--record-inputs"], None)
        requests = [f"d{i} {line}\n" for i, line in enumerate(groups, sent)]
        replies = worker.batch(requests, timeout)
        for line, keys in zip(replies, groups.values(), strict=True):
            row = decode(line, worker.decoder)
            require(row["case"] == f"d{sent}", f"unexpected case for {keys}")
            sent += 1
            expected = "not_run" if inspect else "ok"
            worker.exit_code |= int(row["status"] != "ok" or row["solve"] != expected)
            yield row, keys

    try:
        yield read
        if worker is not None:
            worker.finish(timeout)
    except WorkerError as exc:
        raise ValueError(worker.diagnostic(exc) if worker else str(exc)) from exc
    finally:
        if worker is not None:
            worker.close()


def run_batch(command, selected, goals, cases, levels, history, read, inputs):
    # Multiple measured edges of the same circuit must see exactly the same
    # accepted grid. Group identical requests, including their level.
    groups = {}
    for key in selected:
        settings = levels[len(history[key])]
        path, edits = cases[key]
        typed = path.endswith(".mi") or "--mi" in command
        controls = [f"tran.{k}={settings[k]}" + (unit if typed else "")
                    for k, unit in CONTROLS.items()]
        # Tightening maxstep alone cannot challenge a modal solution.
        # Cross-check its circuit on a real time grid and keep refining
        # that grid. Only auto dispatch can choose these methods.
        if history[key] and history[key][0].get("method") in PASSIVE_MODES:
            edits = tuple(e for e in edits if e.lower() != "tran.method=auto")
            controls.append("tran.method=bdf")
        line = arguments(path, [*edits, *controls])
        groups.setdefault(line, []).append(key)
    for row, keys in read(groups):
        if row["solve"] != "not_run":
            case = keys[0]
            inputs.check(row, cases[case][0], f"{case} level {len(history[case]) + 1}")
        for key in keys:
            item = {"status": row["status"]}
            if row["status"] == row["solve"] == "ok":
                item["method"] = row["stats"]["method"]
                item["steps"] = row["stats"]["steps"]
                if row["stats"].get("feed_ramps"):
                    item["feed_ramps"] = row["stats"]["feed_ramps"]
                    item["feed_step"] = row["stats"]["feed_step"]
                item["values"] = {g: metric.value(row["results"], key) for g, metric in goals.items()}
                sampling = row["stats"].get("sampling", {})
                local = {g: sampling[metric.source(key)] for g, metric in goals.items()
                         if metric.source(key) in sampling}
                if local:
                    item["sampling"] = local
            else:
                item["error"] = row.get("error") or {
                    probe: result["status"] for probe, result in row["results"].items()
                    if result["status"] != "ok"
                }
            history[key].append(item)
    return len(groups)


def worst_limit(samples, expected_ids, *, at_most, reserve=0):
    """Check a one-sided specification over a complete set of named conditions.

    Each sample supplies (estimate, absolute allowance) in consistent units.
    The condition IDs may be tuples. Missing and invalid samples block a pass.
    """
    limit = number(number(at_most) - number(reserve))
    require(reserve >= 0, "reserve cannot be negative")
    ids = list(expected_ids)
    expected = set(ids)
    require(ids and len(expected) == len(ids), "expected IDs must be nonempty and unique")
    missing = [key for key in ids if key not in samples]
    unexpected = [key for key in samples if key not in expected]
    bad = []
    ranges = {}
    for key in ids:
        if key in samples:
            try:
                value, uncertainty = samples[key]
                y, radius = number(value), number(uncertainty)
                require(radius >= 0, "negative allowance")
                ranges[key] = (number(y - radius), number(y + radius))
            except (ValueError, TypeError, OverflowError):
                bad.append(key)
    if missing or unexpected or bad:
        return dict(status="unavailable", witness=None, headroom=None, limit=limit,
                    missing=missing, unexpected=unexpected, invalid=bad)
    lo = max(ids, key=lambda key: ranges[key][0])
    hi = max(ids, key=lambda key: ranges[key][1])
    lower, upper = ranges[lo][0], ranges[hi][1]
    verdict = "fail" if lower > limit else "pass" if upper <= limit else "inconclusive"
    return dict(status=verdict, witness=lo if verdict == "fail" else hi,
                headroom=number(limit - upper), limit=limit, lower=lower, upper=upper)


def effective_levels(samples, goal=None):
    """Keep the last use of a sampling interval or known grid.

    A sampled point, edge or duration must gain local evidence on each
    interpolated input. A time-zero sample or instantaneous jump (zero
    width) has no interpolation to refine. Retain the limiting input's
    indices and preserve all raw values for drift estimation.
    """
    intervals = [item.get("sampling", {}).get(goal, []) for item in samples]
    if any(intervals):
        # On method changes count only the latest contiguous history with
        # matching inputs. A joint solve can replace a two-region difference.
        start = len(samples) - 1
        while start > 0 and len(intervals[start-1]) == len(intervals[-1]):
            start -= 1
        if not intervals[-1]:
            return [start + i for i in effective_levels(samples[start:], goal)]
        levels = []
        for leg in zip(*intervals[start:], strict=True):
            used = {}
            for i, span in enumerate(leg, start):
                if type(span) is int:
                    require(span > 0, "invalid integration step count")
                    used[("segments", span)] = i
                else:
                    begin, end = span
                    require(0 <= number(begin) <= number(end), "invalid interpolation bracket")
                    used[i if begin == end else (begin, end)] = i
            levels.append(sorted(used.values()))
        # A tighter tolerance can force a grid-free RC formula to defer
        # to a sampled solver. The formula had no bracket to refine on
        # any input. Keep those adjacent levels and the drift across the
        # switch, without merging unlike sampled inputs or unknown grids.
        first = start
        while first and not intervals[first-1] and samples[first-1].get("method") in ANALYTIC:
            first -= 1
        return [*range(first, start), *min(levels, key=len)]

    used = {}
    for i, item in enumerate(samples):
        method = item["method"]
        if method in ANALYTIC:
            key = i
        elif "feed_ramps" in item:
            key = method, item["feed_ramps"], item["feed_step"]
        elif goal is not None and method in ("sdirk2", "line-sdirk2"):
            # Older executables report no local sampling information.
            key = method, item["values"][goal]
        else:
            value = tuple(item["values"].values()) if goal is None else item["values"][goal]
            key = method, item["steps"], value
        used[key] = i
    return sorted(used.values())


def estimate(samples, goals):
    """Use absolute changes in each design, never cancellation of two errors."""
    center = samples[-1]["values"]
    estimates = {}
    for key, goal in goals.items():
        c = center[key]
        # More steps over an entire run say little about a point sample.
        # When the grid is unknown, equal adjacent samples cannot retire
        # drift from a preceding movement. A plateau may end abruptly.
        changes = []
        for a, b in zip(samples, samples[1:]):
            step = abs(b["values"][key] - a["values"][key])
            if step or "feed_ramps" in b or b["method"] in ANALYTIC:
                changes.append(step)
        drift = number(2 * max(changes[-2:], default=0) + 16 * math.ulp(c))
        radius = number(drift + (goal.model or 0))
        # Normalize objectives to minimization. Use outward rounding at each edge.
        cost = center[key] if goal.prefer == "min" else -center[key]
        lower = number(math.nextafter(cost - radius, -math.inf))
        upper = number(math.nextafter(cost + radius + goal.margin, math.inf))
        estimates[key] = {"value": c, "numerical": drift, "lower": lower, "upper": upper}
    return estimates


def check_limits(estimates, goals):
    """Normalize both bounds to a maximum cost, as in estimate()."""
    limits = {k: g for k, g in goals.items() if g.limit is not None}
    if not limits:
        return {}
    checks = {}
    for case, values in estimates.items():
        checks[case] = {}
        for key, goal in limits.items():
            item = values[key]
            target = goal.limit if goal.prefer == "min" else -goal.limit
            status = ("fail" if item["lower"] > target else
                      "pass" if item["upper"] <= target else "inconclusive")
            checks[case][key] = dict(status=status, value=item["value"], numerical=item["numerical"],
                                     headroom=number(target - item["upper"]))
    return checks


def dominated(estimates, goals, eligible=None):
    """Return a witness that beats each excluded design strictly on every goal.

    Sweep lower endpoints in the first dimension. Active witnesses pass that
    dimension already. In two dimensions only their lowest upper edge matters.
    """
    first, *rest = goals
    starts = sorted(estimates if eligible is None else eligible,
                    key=lambda k: (estimates[k][first]["upper"], k))
    targets = sorted(estimates, key=lambda k: estimates[k][first]["lower"])
    witnesses = {}
    active = []
    j = 0
    for key in targets:
        while j < len(starts) and estimates[starts[j]][first]["upper"] < estimates[key][first]["lower"]:
            candidate = starts[j]
            if len(rest) > 1 or not active:
                active.append(candidate)
            elif rest and estimates[candidate][rest[0]]["upper"] < estimates[active[0]][rest[0]]["upper"]:
                active[0] = candidate
            j += 1
        for other in active:
            if all(estimates[other][g]["upper"] < estimates[key][g]["lower"] for g in rest):
                witnesses[key] = other
                break
    return witnesses


def compare(left, right, goals, estimates, history):
    """A positive gain favors left, including for maximized and signed probes."""
    details = {}
    for key, goal in goals.items():
        a, b = estimates[left][key], estimates[right][key]
        sign = 1 if goal.prefer == "min" else -1
        gain = number(sign * (b["value"] - a["value"]))
        gains = [number(sign * (y["values"][key] - x["values"][key]))
                 for x, y in zip(history[left], history[right])]
        reversed_order = min(gains) < -goal.margin and max(gains) > goal.margin
        numerical = number(a["numerical"] + b["numerical"])
        model = number(2 * (goal.model or 0))
        if a["upper"] < b["lower"]:
            verdict = "favored"
        elif b["upper"] < a["lower"]:
            verdict = "disfavored"
        elif abs(gain) + numerical + model <= goal.margin:
            verdict = "within_margin"
        elif abs(gain) + numerical <= goal.margin + model and model:
            verdict = "model_overlap"
        else:
            verdict = "unresolved"
        details[key] = dict(gain=gain, initial_gain=gains[0], paired_gains=gains,
                            reversal=reversed_order, sign_changed=min(gains) < 0 < max(gains),
                            numerical=numerical,
                            model=model if goal.model is not None else None,
                            margin=goal.margin, unit=goal.output_unit, verdict=verdict)
    return details


def decide(plan, root, command, *, exhaustive=False, timeout=120, automatic=False, inputs=None):
    with batches(command, timeout) as read:
        return refine(plan, root, command, exhaustive, automatic, inputs or Inputs(), read)


def refine(plan, root, command, exhaustive, automatic, inputs, read):
    goals, levels, cases = parse(plan, root)
    objectives = {k: g for k, g in goals.items() if g.limit is None}
    history = {key: [] for key in cases}
    estimates = {}
    effective = {}
    goal_levels = {}
    failures = {}
    rounds = []
    while True:
        # A borderline design can beat a feasible candidate once refined. Keep
        # it as a challenger but never accept it as an elimination witness.
        checks = check_limits(estimates, goals)
        if checks:
            states = {k: {v["status"] for v in row.values()} for k, row in checks.items()}
            viable = {k: estimates[k] for k, s in states.items() if "fail" not in s}
            feasible = [k for k, s in states.items() if s == {"pass"}]
        else:
            viable, feasible = estimates, estimates.keys()
        excluded = dominated(viable, objectives, feasible)
        remaining = [k for k in viable if k not in excluded]
        finalists = set(remaining)
        winner = remaining[0] if len(remaining) == 1 and remaining[0] in feasible and not failures else None
        if automatic and not exhaustive and len(estimates) == len(cases):
            # Once the empirical intervals settle the question, a finer result
            # may be more accurate but would give the same engineering advice.
            if winner or not viable:
                break
            if len(cases) == len(feasible) == 2:
                a, b = cases
                pair = compare(a, b, objectives, estimates, history)
                if all(d["verdict"] != "unresolved" for d in pair.values()):
                    break
        if len(finalists) == 1 and excluded:
            # Challenge a sole leader with the closest rival in each objective.
            # Recompute after every round so a retired case can be reactivated.
            for g in objectives:
                finalists.add(min(excluded, key=lambda k: (estimates[k][g]["lower"], k)))
        advancing = {cases[k] for k in cases if k not in failures and len(history[k]) < len(levels)
                     and (exhaustive or k not in estimates or k in finalists)}
        # Keep aliases synchronized even if just one edge needs refinement.
        selected = [k for k in cases if cases[k] in advancing]
        if not selected:
            break
        rounds.append(run_batch(command, selected, goals, cases, levels, history, read, inputs))
        for key in selected:
            samples = history[key]
            if samples[-1]["status"] != "ok":
                failures[key] = samples[-1]
                estimates.pop(key, None)
            else:
                by_goal = {g: effective_levels(samples, g) for g in goals}
                goal_levels[key] = by_goal
                effective[key] = min(by_goal.values(), key=len)
                if len(effective[key]) >= 3:
                    estimates[key] = {}
                    for g, indices in by_goal.items():
                        # Refining upstream can change a value on the same
                        # bracket. Keep the larger of raw and local drift.
                        seen = [samples[i] for i in indices]
                        result = estimate(seen, {g: goals[g]})[g]
                        if len(seen) < len(samples) and g in samples[-1].get("sampling", {}):
                            raw = estimate(samples, {g: goals[g]})[g]
                            if raw["numerical"] > result["numerical"]:
                                result = raw
                        estimates[key][g] = result
                else:
                    estimates.pop(key, None)

    for case, row in checks.items():
        for key, check in row.items():
            values = [s["values"][key] for s in history[case]]
            check["crossed_limit"] = min(values) < goals[key].limit < max(values)

    insufficient = {k: len(effective[k]) for k in cases if k not in estimates and k not in failures}
    if insufficient:
        remaining.extend(insufficient)
        winner = None
    status = "unavailable" if failures else "preferred" if winner else (
        "inconclusive" if remaining else "infeasible")
    comparisons = {}
    if viable:
        pivot = remaining[0]
        for key in viable:
            if key != pivot:
                # Retain a concrete explanation even when the frontier is large.
                left = winner or excluded.get(key, pivot)
                detail = compare(left, key, objectives, estimates, history)
                signs = {d["verdict"] for d in detail.values()}
                if "favored" in signs and "disfavored" in signs:
                    relation = "tradeoff"
                else:
                    relation = next(iter(signs)) if len(signs) == 1 else "inconclusive"
                comparisons[key] = dict(against=left, relation=relation, goals=detail)
    return dict(status=status, winner=winner, remaining=remaining, failures=failures, checks=checks,
                insufficient=insufficient, effective_levels=effective, goal_levels=goal_levels,
                evidence="empirical refinement, conditional on the supplied models",
                rounds=rounds, solves=sum(rounds), full_solves=len(set(cases.values())) * len(levels),
                goals={k: asdict(g) for k, g in goals.items()}, levels=levels,
                cases=plan["cases"], deck=plan.get("deck"), history=history, comparisons=comparisons)


def main():
    from tools import decision_cli as cli
    from tools.cli_errors import invalid
    args = cli.options(ROOT / "out/mirch")
    try:
        require(number(args.timeout) > 0, "timeout must be positive")
        require(not args.race or args.mode == "--logic", "--race requires --logic")
        require(not args.osdi or len(args.osdi) == 1 and args.osdi[0], "supply one --osdi FILE")
        inputs = Inputs()
        base = [args.mirch.absolute(), *args.binding]
        if args.threads:
            base.extend(["--threads", args.threads])
        if args.reuse:
            base.append("--reuse")
        if args.direct:
            with batches([*base, "--stream", "--inspect", "--experiment-only"],
                         args.timeout, inspect=True) as read:
                plan, queries, imports = cli.build(args, inputs, read)
            root = Path.cwd()
        else:
            path = Path(args.input)
            text = sys.stdin.read() if args.input == "-" else path.read_text()
            try:
                plan = json.loads(text, object_pairs_hook=unique)
            except json.JSONDecodeError as exc:
                # Plans can have any extension. Only infer intent on a parse failure.
                if (args.input != "-" and path.suffix.lower() != ".json"
                        and not text.lstrip().startswith(("{", "["))):
                    raise ValueError(cli.ALTERNATIVES) from exc
                source = "stdin" if args.input == "-" else str(path)
                raise ValueError(f"invalid JSON plan in {source} at line {exc.lineno}, "
                                 f"column {exc.colno}: {exc.msg}") from exc
            root = path.parent
        pairs = [arg for pair in args.race for arg in ("--race", pair)]
        command = [*base, *([args.mode] if args.mode else []), *pairs, "--batch"]
        result = decide(plan, root, command, exhaustive=args.all, timeout=args.timeout,
                        automatic=args.direct, inputs=inputs)
        if args.binding:
            result.update(experiment=args.experiment, asks=args.ask, force_mi=args.mi)
        if args.legacy:
            result["legacy"] = True
        if args.osdi:
            result["osdi"] = args.osdi[0]
        if args.direct:
            result["queries"] = queries
            if imports:
                result["model_imports"] = imports
        if args.explain or (args.direct and not args.json):
            cli.explain(result)
        else:
            print(json.dumps(result, allow_nan=False))
        return {"preferred": 0, "inconclusive": 1, "infeasible": 1, "unavailable": 2}[result["status"]]
    except (ValueError, OSError, KeyError, OverflowError, subprocess.TimeoutExpired) as exc:
        if args.json:
            invalid("E_COMPARE", exc, winner=None)
        print(f"compare: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
