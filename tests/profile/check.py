"""Reconcile transient profiling counters independently of measured wall times."""
import json
import math
import subprocess
import sys


def run(*args, stdin=None, code=0):
    proc = subprocess.run([sys.argv[1], *args], input=stdin, capture_output=True,
                          text=True, timeout=10)
    assert proc.returncode == code, (args, proc.stderr, proc.stdout[:500])
    return proc.stdout


def check(stats):
    p = stats["profile"]
    times = [p[name + "_seconds"] for name in ("initial", "device", "linear", "other")]
    assert min(times) >= 0 and math.isclose(sum(times), stats["seconds"]), stats
    assert sum(p["accepted"].values()) == stats["steps"], stats
    retries = p["newton_retries"] + p["other_solve_retries"] + p["probe_retries"]
    assert sum(p["rejected"].values()) + retries == stats["rejected"], stats
    return p


# One stamp per trial plus one rounded endpoint check per acceptance.
# Both stages solve once, including on rejected trials. Check row isolation.
flags = ["--generic", "--profile"]
rows = run("--stream", "--reuse", *flags, "--experiment", "charge",
           stdin="base examples/filter.mi\nrepeat -\n")
base, repeat = map(json.loads, rows.splitlines())
for row in base, repeat:
    s = row["stats"]
    p = check(s)
    assert s["rejected"] and p["linear_calls"] == 2 * (s["steps"] + s["rejected"]), s
    assert p["device_evaluations"] == 2 * s["steps"] + s["rejected"], s

# The 4 V first trial exceeds the diode Newton damping budget. Small
# saturation current keeps the final forward current in the mA range.
diode = """V1 out 0 pwl(0 0 1n 4)
D1 out 0 clamp
.model clamp d (is=1e-70)
.tran to=1n rtol=1e-3
.measure drop v(out) at=1n
"""
plain = json.loads(run("--generic", "-", stdin=diode))
timed = json.loads(run(*flags, "-", stdin=diode))
p = check(timed["stats"])
assert p["newton_retries"] and p["rejected"]["state"], p
assert p["device_evaluations"] == p["linear_calls"] + 1, p  # first state plus every correction
del timed["stats"]["profile"]
for row in plain, timed:
    for field in "seconds", "simulated_per_second":
        del row["stats"][field]
assert plain == timed, (plain, timed)

deck = "examples/cell/chain.cir"
assert "Largest error (accepted)" in run("run", *flags, deck)
assert json.loads(run(*flags, "--record", deck))["record"]["request"]["profile"]
# Profiling a general integration needs no extra solver flag. Every
# predictor, rejected solve and projected defect has a cost. Profiling
# may count them but must leave the accepted trajectory unchanged.
for method in ("sdirk2", "bdf", "trap"):
    choice = "tran.method=" + method
    before = json.loads(run(deck, choice))
    after = json.loads(run("--profile", deck, choice))
    stats = after["stats"]
    assert stats["method"] == method
    p = check(stats)
    assert p["device_evaluations"] >= stats["newton"] and p["linear_calls"] >= stats["steps"]
    if method == "bdf":
        assert p["accepted"]["projected"] and p["accepted"]["current"], p
        assert stats["rejected"], p
    del stats["profile"]
    for row in before, after:
        for field in "seconds", "simulated_per_second":
            del row["stats"][field]
    assert before == after, (before, after)
run("--profile", "--feed", deck, code=2)
invalid = json.loads(run(*flags, "tests/line/billion.cir", code=1))
assert invalid["solve"] == "not_run" and invalid["error"]["code"] == "E_OPTION", invalid


def logged(deck, method, status=0):
    command = [sys.argv[1], "--newton-log", "run", "--json", "-", "tran.method="+method]
    p = subprocess.run(command, input=deck, text=True, capture_output=True, timeout=10)
    assert p.returncode == status, (p.stdout, p.stderr[:500])
    trials = [json.loads(s[6:]) for s in p.stderr.splitlines() if s.startswith("trial ")]
    return json.loads(p.stdout), trials


# Even a terminal one-tick failure emits the offending balance before
# unwinding. The ordinary JSON result remains readable on stdout.
start = 1024.
end = math.nextafter(start, math.inf)
edge = f"""V1 x 0 pwl(0 0 {start} 0 {end} 4)
D1 x 0 diode
.model diode d is=1e-100
.tran to={end} maxstep={start}
.measure final v(x) at={end}
"""
for method in ("bdf", "trap", "sdirk2"):
    result, (trial,) = logged(edge, method, 1)
    assert result["error"]["code"] == trial["reason"] == "E_NEWTON"
    assert trial["t"] == start and trial["end"] == end and trial["ticks"] == 1
    assert trial["method"] == method and trial["iteration"] > 0 and trial["row"]
    assert abs(trial["residual"]) > trial["newton_limit"] > 0
    assert math.isclose(trial["flow"] + trial["dynamic"], trial["residual"])

# Match all rejected attempts to the profile and follow recovery from
# the same accepted time through the first passing step.
row, trials = logged(diode, "sdirk2")
assert row["results"] == plain["results"]
assert sum(t["reason"] != "accepted" for t in trials) == row["stats"]["rejected"]
assert trials[0]["reason"] == "E_NEWTON" and trials[0]["retry"] == 0
recovered = next(t for t in trials if t["reason"] == "accepted")
assert recovered["t"] == trials[0]["t"] and recovered["end"] < trials[0]["end"]
assert recovered["retry"] > 0
