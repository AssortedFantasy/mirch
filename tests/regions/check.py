"""An added circuit can fail on its own merits, but must not corrupt its neighbors."""
from pathlib import Path
import json
import subprocess
import sys

tests = Path(__file__).resolve().parent.parent


def run(deck, status="ok", *args):
    p = subprocess.run([sys.argv[1], *args, "-"], input=deck, capture_output=True,
                       text=True, timeout=8)
    row = json.loads(p.stdout)
    assert row["status"] == status and bool(p.returncode) == (status != "ok"), (p.stderr, row, deck)
    return row


def preserved(deck, extra, status):
    solo = run(deck, status)
    for together in (extra + deck, deck + extra):
        mixed = run(together, status)
        for name, expected in solo["results"].items():
            actual = mixed["results"][name]
            assert actual.pop("method") == solo["stats"]["method"], (name, mixed)
            assert actual == expected, (actual, expected)
    return mixed


pulse = (tests / "pulse/billion.cir").read_text().replace("to=10", "to=10 maxsteps=30")
pair = preserved(pulse, "R2 quiet 0 1k\n", "ok")
assert pair["stats"]["steps"] == 0
assert pair["stats"]["regions"] == {"pulse-rc": 1, "exact-rc": 1}
assert run(pulse, "failed", "--generic")["error"]["code"] == "E_STEPS"

# The second system has a dependent source, private branch variable and
# measurements. Independent clocks must not shift either t=0 or a crossing.
step = (tests / "cases/asymptote.cir").read_text()
preserved(step, "V2 aux 0 0\nR2 aux quiet 1k\nD2 quiet 0 zero\n.model zero d(is=1e-14)\n",
          "incomplete")
extra = """V2 u 0 1
E2 v 0 u 0 3
R2 v 0 1k
.measure current i(E2) at=1u
.measure diff v(u,v) at=2u
"""
mixed = preserved(step, extra, "incomplete")
assert abs(mixed["results"]["current"]["value"] + .003) < 1e-13
assert abs(mixed["results"]["diff"]["value"] + 2) < 1e-12
# Control pins and spanning probes must keep their required variables.
single = run("""V1 in 0 1
E1 out 0 in 0 2
R1 out 0 1k
V2 ref 0 3
.tran to=1u
.measure cross v(ref,out) at=1u
""")
assert abs(single["results"]["cross"]["value"]-1) < 1e-13
broken = run("V2 broken 0 1\nV3 broken 0 2\n" + pulse, "failed")
assert "broken" in broken["error"]["message"]

# An absolute-time difference must not resample a billion pulses to
# accommodate a second reference. Check both signs and traversal orders.
reference = "V2 ref 0 0.25\nR2 ref 0 1k\n"
diffs = """.measure sample_diff v(out,ref) at=10
.measure sample_rev v(ref,out) at=10
.measure area_diff v(out,ref) integral
.measure area_rev v(ref,out) integral
"""
for pair in (reference+pulse, pulse+reference):
    data = run(pair+diffs)
    results = data["results"]
    assert data["stats"]["steps"] == 0
    for name, expected in [("sample", results["sample"]["value"]-.25),
                           ("area", results["avg"]["value"]-2.5)]:
        assert abs(results[name+"_diff"]["value"] - expected) < 1e-14
        assert abs(results[name+"_rev"]["value"] + expected) < 1e-14
        assert results[name+"_diff"]["method"].startswith("difference(pulse-rc,")
