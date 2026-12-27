"""One missing crossing can be a success, a problem, or merely the wrong probe."""
import copy
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "python"))
from mirch import study, WorkerError
from mirch.comparison import Absent, Comparison, Limit

SOLVER = Path(sys.argv[1]).absolute()
FILTER = Path(__file__).with_name("filter.mi").absolute()
CAPS = {"small": {"c": "1nF"}, "large": {"c": "3nF"}, "bad": {"c": "1s"}}
LOADS = {"fast": {"r": "500Ohm"}, "slow": {"r": "1kOhm"}}
REQUESTS = {"idle": ("bias", {}), "tone": ("response", {}), "edge": ("step", {})}
CHECKS = {
    "bias": Limit(("idle", "voltage"), "V", at_least=1, at_most=1),
    "gain": Limit(("tone", "gain"), "V", at_least=.4),
    "high": Limit(("edge", "high"), "s", at_most=5e-6),
    "missing": Limit(lambda get: 1 - get("edge", "final", "V"), "V", at_most=.2),
    "once": Absent("edge", "extra"),
}


def reject(call, text):
    try:
        call()
    except (ValueError, WorkerError) as exc:
        assert text in str(exc), exc
    else:
        raise AssertionError(f"Expected {text}")


def screen(candidates=CAPS, conditions=LOADS, requests=REQUESTS, checks=CHECKS, revision="rc"):
    return Comparison(candidates, conditions, requests, checks, revision=revision)


def live():
    with study(FILTER, mirch=SOLVER, record=True) as base:
        report = screen().live(base)
        broken = screen(requests=dict(REQUESTS, idle=("conflict", {}))).live(base)
        tight = screen(checks=dict(CHECKS, gain=Limit(("tone", "gain"), "V", at_least=.8)),
                       requests=dict(REQUESTS, idle=("conflict", {}))).live(base)
        unexpected = screen(checks={"none": Absent("edge", "high")}).live(base)
        assert unexpected["candidates"]["small"]["verdict"] == "fail"
        reject(lambda: screen(checks={"x": Absent("edge", "rise")}).live(base),
               "measure a crossing directly")
        reject(lambda: screen(checks={"x": Limit(("edge", "high"), "V", at_most=2)}).live(base),
               "expected V")
    with study(FILTER, mirch=SOLVER) as base:
        reject(lambda: screen().live(base), "record=True")

    # A successful solve with no second edge is good news. A missing first
    # edge blocks a pass even if the final error meets its separate budget.
    report = json.loads(json.dumps(report, allow_nan=False))
    small, large, bad = report["candidates"].values()
    assert small["coverage"] == {"ok": 4, "incomplete": 2}
    assert small["verdict"] == "pass" and small["checks"] == {"pass": 10}
    assert large["verdict"] == "unknown" and large["checks"] == {"pass": 9, "unknown": 1}
    assert bad["coverage"] == {"invalid": 6} and bad["verdict"] == "unknown"
    assert bad["points"]["slow"]["issues"]["idle"]["error"]["code"] == "E_UNIT"
    for sample, c in ((small, 1e-9), (large, 3e-9)):
        for (name, point), r in zip(sample["points"].items(), (500, 1000), strict=True):
            tau = r*c
            checks = point["checks"]
            assert checks["once"] == dict(verdict="pass", status="no_crossing_in_window")
            gain = 1 / math.hypot(1, 2*math.pi*100e3*tau)
            assert math.isclose(checks["gain"]["value"], gain, rel_tol=1e-12)
            assert math.isclose(checks["missing"]["value"], math.exp(-5e-6/tau), rel_tol=1e-11)
            if tau * math.log(10) <= 5e-6:
                assert math.isclose(checks["high"]["value"], tau*math.log(10), rel_tol=1e-12)
            else:
                assert checks["high"]["status"] == "no_crossing_in_window"
                assert "value" not in checks["high"]

    # Tighten the gain requirement while leaving the bad DC solve in place.
    broken_small = broken["candidates"]["small"]
    assert broken_small["verdict"] == "unknown" and broken_small["coverage"]["failed"] == 2
    adverse = tight["candidates"]["large"]["points"]["slow"]
    assert adverse["verdict"] == "fail" and adverse["checks"]["gain"]["verdict"] == "fail"
    assert adverse["checks"]["bias"]["status"] == "E_CONFLICT"
    assert adverse["checks"]["high"]["verdict"] == "unknown"

    assert screen(conditions={"fast": LOADS["fast"]}).verdict(report, "large") == "pass"
    for changed in (screen(conditions={"fast": {"r": "1kOhm"}}), screen(conditions={"new": {}}),
                    screen(candidates={"large": {"c": "2nF"}}), screen(revision="other"),
                    screen(checks={"once": CHECKS["once"]}),
                    screen(requests=dict(REQUESTS, tone=("response", {"ac.freq": "1Hz"})))):
        assert changed.verdict(report, "large") == "outside_evaluated_set"
    reject(lambda: screen(checks={"once": CHECKS["once"]}, revision="").verdict(report, "large"),
           "revision")
    reject(lambda: Limit(("a", "b"), "s", at_least=float("nan")), "finite")
    reject(lambda: list(screen(conditions={"load": {"c": "2nF"}}).plan()), "distinct")
    return report


def durable(directory, original):
    def run(*args, code=0):
        proc = subprocess.run([sys.executable, ROOT / "tools/study.py", *args], cwd=directory,
                              capture_output=True, text=True, timeout=20)
        assert proc.returncode == code, (args, proc.returncode, proc.stderr)
        return [json.loads(line) for line in proc.stdout.splitlines()]

    plan = screen(candidates={"small": CAPS["small"]})
    (directory / "plan").write_text("".join(json.dumps(row) + "\n" for row in plan.plan()))
    # Force each transport timeout before the worker can answer. Recovery
    # should use exactly the original slots, including the missing events.
    run("run", "cases.db", FILTER, "plan", "--experiment", "bias", "--mirch", SOLVER,
        "--timeout", "1e-12", code=2)
    pending = plan.report(run("show", "cases.db"))
    for sample in pending["candidates"].values():
        assert sample["verdict"] == "unknown" and sample["coverage"] == {"pending": 6}
    run("resume", "cases.db", "--mirch", SOLVER, code=1)
    rows = run("show", "cases.db")
    report = plan.report(rows)
    failures = report["candidates"]["small"]["worker_failures"]
    assert failures == {row[0]: 1 for row in plan.plan()}
    report["candidates"]["small"]["worker_failures"] = {}
    assert report["candidates"]["small"] == original["candidates"]["small"]
    run("replay", "cases.db", "replay.db", "--mirch", SOLVER, code=1)
    assert plan.report(run("show", "replay.db")) == report

    reject(lambda: plan.report(rows[:-1]), "Expected request")
    reject(lambda: plan.report(rows + rows[:1]), "extra")
    reject(lambda: plan.report(rows[::-1]), "Expected request")
    wrong = copy.deepcopy(rows)
    wrong[2]["reply"]["record"]["inputs"][0]["sha256"] = "0"*64
    reject(lambda: plan.report(wrong), "changed")
    wrong = copy.deepcopy(rows)
    wrong[2]["reply"]["record"]["request"]["overrides"] = []
    reject(lambda: plan.report(wrong), "different request")
    wrong = copy.deepcopy(rows)
    wrong[2]["reply"]["results"]["extra"]["status"] = "uncertain_crossing"
    changed = plan.report(wrong)["candidates"]["small"]
    assert changed["verdict"] == "unknown"


with TemporaryDirectory() as temp:
    durable(Path(temp), live())
