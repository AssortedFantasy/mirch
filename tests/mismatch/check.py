"""Signed threshold gradients under pin reversal, ties, and a timed discharge."""
import json
from math import isclose
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
MIRCH = sys.argv[1]
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "python"))
from mirch import CaseError
from mirch.mismatch import project


def sensitivity(*args, deck="", fail=False):
    p = subprocess.run([MIRCH, "sensitivity", "--json", "--delvto", *args],
                       input=deck, text=True, capture_output=True, timeout=15)
    assert bool(p.returncode) == fail, (args, p.stderr, p.stdout)
    result = json.loads(p.stdout)
    if fail:
        assert result["error"]["code"] == "E_SENSITIVITY", result
    return result


# Source current derivative is +gm for either polarity and pin ordering.
for kind, sign in [("nmos", 1), ("pmos", -1)]:
    for terminals in ("d g 0", "0 g d"):
        deck = f"""Vd d 0 {sign * 2}
Vg g 0 {sign}
M1 {terminals} 0 mos w=2u l=1u
.model mos {kind} (vto={sign * .4} kp=200u)
.op
.measure i i(Vd)
"""
        shift = -.003
        row = sensitivity("-", f"M1.delvto={shift}", deck=deck)
        assert row["parameters"]["M1.delvto"] == shift
        slope = row["results"]["i"]["derivatives"]["M1.delvto"]
        assert isclose(slope, 400e-6 * (.6 - sign * shift)), row

pair = HERE.parent / "threshold_shift" / "pair.mi"
linked = sensitivity(pair, "--wrt", "shift")
for key, over in [("in_n", .592), ("in_p", .608)]:
    assert isclose(linked["results"][key]["derivatives"]["shift"], 200e-6 * over)

# Drain and gate tied, equal drain biases. A common threshold shift cancels
# exactly, including the change in gate bias and channel length modulation.
mirror = HERE.parent / "mi_device" / "mirror.mi"
matched = sensitivity(mirror, "--experiment", "match")
current = matched["results"]["source_current"]
gm = 2e-5 / (matched["results"]["gate_bias"]["value"] - .45)
for field, sign in [("dut.diode.delvto", -1), ("dut.copy.delvto", 1)]:
    assert isclose(current["derivatives"][field], sign * gm)
    selected = sensitivity(mirror, "--experiment", "match", "--wrt", field)
    assert selected["results"]["source_current"]["derivatives"] == {field: current["derivatives"][field]}

# One gradient can screen independent mismatch, a common process shift,
# or both. A differential shared source adds to the independent spread.
left, right = "dut.diode.delvto", "dut.copy.delvto"
common = {"lot": {left: .01, right: .01}}
flat = project(matched, "source_current", "A", shared=common)
assert flat.sigma == flat.variance == 0 and flat.direction is None
spread = project(matched, "source_current", "A", sigma={left: .003, right: .004},
                 shared={**common, "gradient": {left: -.001, right: .001}})
assert isclose(spread.sigma, gm * (.005**2 + .002**2)**.5)
assert isclose(spread.variance, spread.sigma**2)
assert isclose(spread.effects["gradient"], gm*.002)
assert isclose(gm*(spread.direction[right] - spread.direction[left]), spread.sigma)

for changes in [{}, {left: -1}, {left: True}, {left: float("nan")}, {"unknown": 0}]:
    try:
        project(matched, "source_current", "A", sigma=changes)
    except ValueError:
        continue
    raise AssertionError(changes)

# A delvto edit can also move a checked measurement threshold.
ramp = HERE.parent / "threshold_shift" / "ramp.mi"
for selector in [(), ("--wrt", "left.delvto")]:
    shifted = sensitivity(ramp, *selector, "left.delvto=8mV")
    assert isclose(project(shifted, "reach", "s", sigma={"left.delvto": .001}).sigma, 1e-12)
    assert shifted["results"]["reach"]["fixed_experiment_derivatives"]["left.delvto"] == 0

# Saturation throughout, I = 50 uA, gm = 200 uS. dV/dVto = gm*t/C,
# dt/dVto = gm*t/I at a fixed falling threshold.
discharge = """Vg g 0 .8
M1 out g 0 0 nf w=2u l=1u
.model nf nmos (vto=.3 kp=200u)
C1 out 0 1p ic=1.8
.tran to=12n maxstep=.7n init=given
.measure edge v(out) fall=1 level=1.285
.measure sample v(out) at=5n
"""
# One adverse perturbation pushes the crossing beyond the window.
# Never quote a spread for just the subset of events that survived.
with tempfile.TemporaryDirectory() as tmp:
    candidate = Path(tmp) / "discharge.cir"
    candidate.write_text(discharge)
    replay = subprocess.run([sys.executable, ROOT / "bench/gradients/mismatch.py",
                             "--mirch", MIRCH, candidate, "--metric", "edge", "--unit", "s",
                             "--sigma", ".05"], capture_output=True, text=True, timeout=15)
    report = json.loads(replay.stdout)
    assert replay.returncode == 1 and report["failures"] == 1, report
    assert "no_crossing" in report["first_failure"]["reason"] and "nonlinear_sigma" not in report

bad = sensitivity("-", "--feed", deck=discharge, fail=True)
try:
    project(bad, "edge", "s", sigma={"M1.delvto": .003})
except CaseError as error:
    assert error.code == "E_SENSITIVITY"
else:
    raise AssertionError("Projected a failed solve")
fall = sensitivity("-", deck=discharge)["results"]
assert isclose(fall["edge"]["derivatives"]["M1.delvto"], 41.2e-9)
assert isclose(fall["sample"]["derivatives"]["M1.delvto"], 1)
sensitivity("-", "--feed", deck=discharge, fail=True)
sensitivity("-", deck="V1 a 0 1\nR1 a 0 1k\n.op\n.measure i i(V1)\n", fail=True)

# A signed shift changes the AC gm even at a clamped DC gate bias.
# Saturation gm = beta*(|Vgs| - |VTO|), with opposite dgm/dVTO signs.
for kind, sign in [("nmos", 1), ("pmos", -1)]:
    for terminals in ("d g 0", "0 g d"):
        text = f"""Vd d 0 {sign * 2}
Vg g 0 {sign} ac 1
M1 {terminals} 0 mos w=2u l=1u
.model mos {kind} (vto={sign * .4} kp=200u)
.ac freq=1Meg
.measure i i(Vd) real
"""
        r = sensitivity("-", deck=text)["results"]["i"]
        assert isclose(r["derivatives"]["M1.delvto"], sign*400e-6), r
        boundary = text.replace(f"Vg g 0 {sign} ", f"Vg g 0 {sign*.4} ")
        proc = subprocess.run([MIRCH, "sensitivity", "--json", "--delvto", "-"],
                              input=boundary, text=True, capture_output=True, timeout=15)
        result = json.loads(proc.stdout)["results"]["i"]
        assert result["status"] == "nonsmooth_operating_point" and "derivatives" not in result
