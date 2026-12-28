"""Screen a fixed set of design edits against named operating conditions."""

from collections import Counter
from copy import deepcopy
from dataclasses import dataclass
from itertools import product
from math import isfinite
from typing import Callable

from . import Answer, ask_many
from ._worker import FrozenInputs, modules, validate_reply


def _number(value):
    if type(value) not in (int, float) or not isfinite(value):
        raise ValueError(f"Expected a finite number, received {value!r}")
    return value


def _combine(verdicts):
    outcomes = set(verdicts)
    if "fail" in outcomes:
        return "fail"
    return "pass" if outcomes == {"pass"} else "unknown"


class _Unavailable(Exception):
    pass


class _Point:
    def __init__(self, rows):
        self.rows = rows

    def result(self, request, probe):
        row = self.rows[request]
        if not row or row["solve"] != "ok":
            status = "pending" if not row else row["error"]["code"]
            raise _Unavailable(request, probe, status)
        return row["results"][probe]

    def value(self, request, probe, unit):
        result = self.result(request, probe)
        if result["status"] != "ok":
            raise _Unavailable(request, probe, result["status"])
        return Answer(self.rows[request]).value(probe, unit)


@dataclass(frozen=True)
class Limit:
    """Inclusive bounds on (request, probe) or a function of value(request, probe, unit)."""

    source: tuple[str, str] | Callable
    unit: str
    at_least: float | None = None
    at_most: float | None = None

    def __post_init__(self):
        if not callable(self.source) and not (isinstance(self.source, tuple) and len(self.source) == 2):
            raise ValueError("Expected (request, probe) or a host function")
        bounds = [_number(x) for x in (self.at_least, self.at_most) if x is not None]
        if not bounds or bounds != sorted(bounds):
            raise ValueError("Expected at least one bound, lower <= upper")

    def specification(self):
        return dict(source="host" if callable(self.source) else list(self.source),
                    unit=self.unit, at_least=self.at_least, at_most=self.at_most)

    def evaluate(self, point):
        value = _number(self.source(point.value) if callable(self.source)
                        else point.value(*self.source, self.unit))
        failed = ((self.at_least is not None and value < self.at_least) or
                  (self.at_most is not None and value > self.at_most))
        return dict(verdict="fail" if failed else "pass", value=value)


@dataclass(frozen=True)
class Absent:
    """Require the specified crossing to be absent within its recorded window."""

    request: str
    probe: str

    def specification(self):
        return dict(source=[self.request, self.probe], expected="no_crossing_in_window", unit="s")

    def evaluate(self, point):
        result = point.result(self.request, self.probe)
        queries = point.rows[self.request]["record"]["experiment"]["queries"]
        if not any(q["name"] == self.probe and q["metric"] in ("rise", "fall")
                   for q in queries):
            raise ValueError(f"{self.probe} must measure a crossing directly")
        if result["status"] == "no_crossing_in_window":
            return dict(verdict="pass", status=result["status"])
        return dict(verdict="fail", value=point.value(self.request, self.probe, "s"))


def _edits(*groups):
    edits = {}
    for group in groups:
        for name, literal in group.items():
            if not name or "=" in name or name in edits or not isinstance(literal, str) or not literal:
                raise ValueError(f"Expected distinct edit names and string literals, got {name}={literal}")
            edits[name] = literal
    return edits


def _read(item, case, args, evidence):
    if not item or item["case"] != case or item["args"] != args:
        raise ValueError(f"Expected request {case} with arguments {args}")
    if "snapshot" in item:
        if "_frozen" in evidence:
            raise ValueError(f"Unexpected snapshot at {case}")
        evidence["_frozen"] = FrozenInputs(item["snapshot"])
    reply = item["reply"]
    if reply is None:
        if item["status"] != "pending":
            raise ValueError(f"Missing reply for {case}")
        return dict(status="pending", problem=item.get("problem"))
    record = reply.get("record")
    if reply["solve"] != "not_run":
        if not record:
            raise ValueError("Use study(..., record=True) for comparisons")
        if (not record["inputs"] or record["schema"] != "mirch.record.v1"
                or record["request"]["reuse"] is not True
                or record["request"]["path"] not in ("-", record["inputs"][0]["path"])):
            raise ValueError(f"Unexpected study binding at {case}")
        hashes = [h for _, h in modules(record)]
        identity = dict(build=record["build"]["sha256"], module=hashes[0] if len(hashes) == 1 else hashes or None,
                        strategy=record["request"]["strategy"],
                        dialect=record["request"]["dialect"])
        if evidence["identity"] is None:
            evidence["identity"] = identity
            if "_frozen" not in evidence:
                evidence["_frozen"] = FrozenInputs(record)
        if identity != evidence["identity"] or not evidence["_frozen"].accepts(record):
            raise ValueError(f"Build or inputs changed at {case}")
    path = record["request"]["path"] if record else "-"
    validate_reply(reply, case, path, args, "", True)
    if reply["status"] != item["status"]:
        raise ValueError(f"Inconsistent status for {case}")
    if reply["solve"] != "ok":
        return dict(status=item["status"], error=reply["error"])
    if "sweep" in reply:
        raise ValueError("A scalar comparison cannot select a sweep point. Use answer.sweep(unit).")
    if item["status"] == "incomplete":
        missing = {k: v["status"] for k, v in reply["results"].items() if v["status"] != "ok"}
        return dict(status="incomplete", missing=missing)
    return None


def _evaluate(rows, checks, issues):
    point = _Point(rows)
    observed = {}
    for key, check in checks.items():
        try:
            observed[key] = check.evaluate(point)
        except _Unavailable as error:
            request, probe, status = error.args
            observed[key] = dict(verdict="unknown", request=request, probe=probe, status=status)
    outcomes = [item["verdict"] for item in observed.values()]
    if any(row is None or row["solve"] != "ok" for row in rows.values()):
        outcomes.append("unknown")
    sampling = {}
    for name, row in rows.items():
        stats = row.get("stats", {}) if row else {}
        if stats.get("sampling"):
            sampling[name] = {k: stats[k] for k in ("method", "sampling", "confirmed_at") if k in stats}
    return dict(verdict=_combine(outcomes), checks=observed, issues=issues, sampling=sampling)


class Comparison:
    """One set of requirements for candidate edits under every named condition."""

    def __init__(self, candidates, conditions, requests, checks, *, revision="", jobs=1):
        if type(jobs) is not int or not 1 <= jobs <= 128:
            raise ValueError("Expected jobs from 1 to 128")
        self._jobs = jobs
        for group in (candidates, conditions, requests, checks):
            if not group or any(not name or "/" in name or any(c.isspace() for c in name)
                                for name in group):
                raise ValueError("Use nonempty names without whitespace or /")
        self._candidates = {k: _edits(v) for k, v in candidates.items()}
        self._conditions = {k: _edits(v) for k, v in conditions.items()}
        self._requests = {k: (experiment, _edits(edits))
                          for k, (experiment, edits) in requests.items()}
        self._checks = dict(checks)
        self._revision = deepcopy(revision)

    def _spec(self):
        return dict(revision=deepcopy(self._revision),
                    requests=[[k, experiment, edits.copy()]
                              for k, (experiment, edits) in self._requests.items()],
                    checks={k: v.specification() for k, v in self._checks.items()})

    def verdict(self, report, candidate):
        """Allow only the same edit, requirements and exact conditions or a tested subset."""
        if not self._revision:
            raise ValueError("Set revision to identify inputs and host formulas before reusing a verdict")
        patch = report["candidates"].get(candidate)
        if (report["schema"] != "mirch.comparison.v1" or report["spec"] != self._spec()
                or patch is None or patch["edits"] != self._candidates.get(candidate)
                or any(report["conditions"].get(k) != v for k, v in self._conditions.items())):
            return "outside_evaluated_set"
        return _combine(patch["points"][k]["verdict"] for k in self._conditions)

    def _cases(self):
        for candidate, condition, name in product(self._candidates, self._conditions, self._requests):
            experiment, extra = self._requests[name]
            edits = _edits(self._candidates[candidate], self._conditions[condition], extra)
            yield f"{candidate}/{condition}/{name}", experiment, edits

    def plan(self):
        """Yield JSON arrays suitable for tools/study.py run."""
        for case, experiment, edits in self._cases():
            args = ["--experiment", experiment] if experiment else []
            yield [case, *args, *(f"{k}={v}" for k, v in edits.items())]

    def live(self, base, *, jobs=None, chunk_size=32):
        """Use an unedited record=True study. Override the plan's worker count with jobs."""
        def designs():
            for _, experiment, edits in self._cases():
                design = base.experiment(experiment) if experiment else base
                for key, value in edits.items():
                    design = design.edit(key, value)
                yield design

        if base.edits or base._experiment or base._analysis or base._seed is not None:
            raise ValueError("Use a fresh base and specify all edits and experiments in the plan")
        responses = ask_many(designs(), jobs=self._jobs if jobs is None else jobs, chunk_size=chunk_size)
        rows = (dict(case=case, args=args, status=answer.row["status"],
                     reply=dict(answer.row, case=case))
                for (case, *args), answer in zip(self.plan(), responses, strict=True))
        return self.report(rows)

    def report(self, rows):
        """Consume all ordered study.py show rows, including any pending cases."""
        evidence = dict(schema="mirch.comparison.v1", spec=self._spec(), identity=None,
                        conditions={k: v.copy() for k, v in self._conditions.items()}, candidates={})
        records = iter(rows)
        plan = self.plan()
        for candidate, patch in self._candidates.items():
            points = {}
            counts = Counter()
            failures = {}
            for condition in self._conditions:
                issues = {}
                results = {}
                for name in self._requests:
                    case, *args = next(plan)
                    item = next(records, None)
                    issue = _read(item, case, args, evidence)
                    if issue:
                        issues[name] = issue
                    if item.get("failures"):
                        failures[case] = item["failures"]
                    results[name] = item["reply"]
                    counts[item["status"]] += 1
                points[condition] = _evaluate(results, self._checks, issues)
            checks = Counter(check["verdict"] for point in points.values()
                             for check in point["checks"].values())
            evidence["candidates"][candidate] = dict(
                edits=patch.copy(), points=points, requested=sum(counts.values()), coverage=dict(counts),
                checks=dict(checks), worker_failures=failures,
                verdict=_combine(point["verdict"] for point in points.values()))
        if next(records, None) is not None:
            raise ValueError("Unexpected extra study rows")
        frozen = evidence.pop("_frozen", None)
        if frozen and evidence["identity"]:
            evidence["identity"]["inputs"] = frozen.inputs
            if len(frozen.sections) > 1:
                evidence["identity"]["bindings"] = [
                    dict(sections=dict(sections), inputs=inputs)
                    for sections, inputs in frozen.sections.items()]
        return evidence
