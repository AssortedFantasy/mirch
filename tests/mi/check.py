"""Acceptance checks at the boundary between source, dimensions and solver."""
import json
import math
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
FILTER = str(ROOT / "examples" / "filter.mi")
MIRCH = sys.argv[1] if len(sys.argv) > 1 else "out/mirch"

# 1 F versus 1 fF was a 15-order silent error in the original reader.
# Keep stop tied to the exact edited part so each deck spans the same event.
SCRATCH = """net src, out
drive = V(src, 0, 1V)
feed = R(src, out, 1kOhm)
store = C(out, 0, 1F)
step = tran(stop=feed.value * store.value, start=discharged)
half = crossings(step.v(out), rising=500mV).first
"""


def run(*args, text=None, expected="ok"):
    cmd = [MIRCH]
    if text is not None:
        cmd += ["--mi", "-"]
    cmd.extend(args)
    got = subprocess.run(cmd, input=text, capture_output=True, text=True)
    try:
        data = json.loads(got.stdout)
    except ValueError:
        raise AssertionError((cmd, text, got.stderr, got.stdout)) from None
    assert data["status"] == expected and (got.returncode == 0) == (expected == "ok"), (
        cmd, text, got.stderr, data
    )
    return data


def invalid(code, *args, **kwargs):
    data = run(*args, expected="invalid", **kwargs)
    assert data["solve"] == "not_run" and data["error"]["code"] == code, data
    return data["error"]["message"]


def measured(data, name, unit, value):
    item = data["results"][name]
    assert item["unit"] == unit and item["status"] == "ok", item
    assert math.isclose(item["value"], value, rel_tol=1e-12), (item, value)
    return item["value"]


for literal, si in [("1F", 1), ("1fF", 1e-15), ("1nF", 1e-9), ("1e-9F", 1e-9)]:
    data = run(text=SCRATCH.replace("1F", literal))
    measured(data, "half", "s", 1000 * si * math.log(2))
    edit = run("store.value=" + literal, text=SCRATCH)
    assert edit["results"] == data["results"], edit

for literal in ["1", "1f", "1m", "1n", "1FF", "1nV", "1mF+1V"]:
    error = invalid("E_UNIT", text=SCRATCH.replace("1F", literal))
    assert "-:4:" in error, error
assert "fF" in invalid("E_UNIT", "store.value=1f", text=SCRATCH)
assert "expects F" in invalid("E_UNIT", "store.value=1", text=SCRATCH)

# An illegal identifier must still yield decodable diagnostics on both pipes.
for character in ("é", "−", "電", "🔌"):
    message = invalid("E_SYNTAX", text="net caf" + character + "\n")
    assert "-:1:8 " in message and f"'{character}'" in message, message
for malformed in (b"net caf\xc3", b"net x\x80", b"net x\xed\xa0\x80", b"net x\xf4\x90\x80\x80",
                  b'components p from "a\xff"', b"param p = 1\xe0\x80\x80", b"param p = 1[\xc0\x80]"):
    process = subprocess.run([MIRCH, "run", "--mi", "--json", "-"], input=malformed, capture_output=True)
    error = json.loads(process.stdout.decode())["error"]
    assert process.returncode and error["code"] == "E_SYNTAX" and "UTF-8" in error["message"]
    assert error["message"] in process.stderr.decode()
data = run(text=SCRATCH.replace("1kOhm", "1kΩ").replace("1F", "1µF"))
measured(data, "half", "s", .001 * math.log(2))

# Binding precedence, lexical spelling, dimension algebra and closed endpoints.
for expression in ["1kOhm * 1nF", "(1V / 1mA) * 1nF", "1us * (5 - 2^2)",
                   "1us * (5 + -2^2)", "1us * 2^3^2 / 512", "1us * (2^3)^2 / 64",
                   "1us * 2^(3^2) / 512", "1MHz ^ -1", "2us - 1000ns",
                   "-(-10nF) * 100Ohm", "(0.0001s / 1s)^2 * 100s"]:
    data = run("--ask", f"endpoint = at(step.v(out), {expression})",
               text=SCRATCH.replace("1F", "1nF").replace("feed.value * store.value", "1000ns"))
    measured(data, "endpoint", "V", 1 - math.exp(-1))

# Guard digits are not a license to accept a sample one ULP outside the window.
invalid("E_WINDOW", "--ask", "late = at(step.v(out), 1.0000000000000002us)",
        text=SCRATCH.replace("1F", "1nF").replace("feed.value * store.value", "1000ns"))
ask = "a = at(step.v(out), 1s)"
assert "--ask:2:" in invalid("E_UNIT", "--ask", ask, "--ask", "b = at(step.v(out), 1V)", text=SCRATCH)
invalid("E_SYNTAX", "--ask", ask + "; extra = R(src, 0, 1Ohm)", text=SCRATCH)
invalid("E_DUPLICATE", "--ask", ask, "--ask", ask, text=SCRATCH)
invalid("E_DUPLICATE", text=SCRATCH.replace("1F)", "value=1F, value=1F)"))
assert "ideality=" in invalid("E_DUPLICATE", text=SCRATCH+"clamp = D(out, 0, is=10fA, n=1)\n")
assert "ideality=" not in invalid("E_DUPLICATE", text=SCRATCH+"test = R(out, 0, n=1, value=1Ohm)\n")
invalid("E_RANGE", text=SCRATCH.replace("1F", "1F / 0"))
invalid("E_UNIT", text=SCRATCH.replace("1F", "1F ^ 1s"))
invalid("E_SYNTAX", text=SCRATCH.replace("1F", "("*120 + "1F" + ")"*120))
invalid("E_SYNTAX", text=SCRATCH.replace("1F", "1F" + "*1"*600))
invalid("E_SYNTAX", text="component op(a) {}\n" + SCRATCH)

# The shipped example is an executable contract across both named studies.
invalid("E_EXPERIMENT", FILTER)
invalid("E_EXPERIMENT", "--experiment", "typo", FILTER)
for n in [1, 3]:
    override = f"dut.c={n}nF"
    ac = run(FILTER, "--experiment", "bandwidth", override)
    measured(ac, "amplitude", "V", 1 / math.hypot(1, n))
    measured(ac, "lag", "deg", -math.degrees(math.atan(n)))
    tr = run(FILTER, "--experiment", "charge", override, expected="ok" if n == 1 else "incomplete")
    final = 1 - math.exp(-5/n)
    measured(tr, "final", "V", final)
    measured(tr, "charge_in", "C", -n * 1e-9 * final)
    measured(tr, "energy", "J", n * 1e-9 * final)
    if n == 1:
        measured(tr, "rise", "s", 1e-6 * math.log(9))
    else:
        for name in ["high", "rise"]:
            assert tr["results"][name]["status"] == "no_crossing_in_window", tr

# Controls passed by scripts share the trajectory's argument checks.
for owner in ["step", "tran"]:
    run(owner+".rtol=0.0001", owner+".atol=1uV", owner+".maxstep=10s", text=SCRATCH)
    invalid("E_UNIT", owner+".rtol=1V", text=SCRATCH)
    invalid("E_UNIT", owner+".atol=1e-9", text=SCRATCH)
    invalid("E_RANGE", owner+".maxstep=0s", text=SCRATCH)
invalid("E_OVERRIDE", "step.rtol=1e-5", "tran.rtol=1e-6", text=SCRATCH)
collision = """component Alias(p, n; rtol=1) { leak = R(p, n, rtol * 1MOhm) }
tran = Alias(p=src, n=0)
""" + SCRATCH
assert "Ambiguous" in invalid("E_OVERRIDE", "tran.rtol=1e-4", text=collision)

# Replay the original dialect trial, including its refusal to invent tb
# in a narrow window and the signed supply current at one microsecond.
branches = str(ROOT / "examples" / "mi" / "two_branches.mi")
short = run(branches, "right.r=2kOhm", expected="incomplete")
long = run(branches, "right.r=2kOhm", "deadline=5us")
measured(short, "ta", "s", math.log(2)*1e-6)
assert short["results"]["tb"] == {"unit": "s", "status": "no_crossing_in_window"}
measured(long, "tb", "s", math.log(2)*2e-6)
for result in [short, long]:
    measured(result, "current", "A", -math.exp(-1)/1000 - math.exp(-.5)/2000)
assert "right.r expects Ohm, received V" in invalid("E_UNIT", branches, "right.r=2kV")
