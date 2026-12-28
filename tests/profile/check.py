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
