"""Check every small-box corner, exact proof replay, and failure decisions."""

from fractions import Fraction
import itertools
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "bench" / "tolerance"))
from verify import verify
from grid import grid

MIRCH = sys.argv[1] if len(sys.argv) > 1 else "out/mirch"


def run(deck, tol, *options, code=0):
    cmd = [MIRCH, "--tolerance", str(tol), str(deck), *map(str, options)]
    proc = subprocess.run(cmd, text=True, capture_output=True, timeout=10)
    if proc.returncode != code:
        raise AssertionError(f"{cmd} got {proc.returncode}, expected {code}\n{proc.stderr}")
    return json.loads(proc.stdout)


def replay(deck, path, p, q="0", tol=.125, varied=None):
    raw = json.loads(subprocess.check_output([MIRCH, "--inspect", deck]))
    proof = json.loads(path.read_text())
    verify(raw, proof, p, q, tol, dict(varied or {}))
    proof["pos"]["global"]["v"][proof["probe"][0]] += 123.0
    try:
        verify(raw, proof, p, q, tol, dict(varied or {}))
    except ValueError:
        return
    raise AssertionError("corrupted voltage proof accepted")


def corners(fractions):
    # Exact solution of two coupled unknowns between unequal fixed rails.
    # Each of 2^5 assignments can be checked without calling a simulator.
    for signs in itertools.product([-1, 1], repeat=5):
        a, b, c, d, e = (1 / (r * (1 + s * Fraction(t))) for r, s, t in
                          zip((1, 2, 3, 4, 5), signs, fractions))
        j1, j2 = a*3/2 - b/4 + Fraction(1, 8), c*3/2 - d/4 - Fraction(1, 8)
        det = (a+b+e)*(c+d+e) - e*e
        yield ((c+d)*j1 - (a+b)*j2)/det


def checked(root):
    deck = ROOT / "bench/fault/divider.mi"
    proof = root / "checked.json"
    setup = ("--experiment", "operating", "--observe", "output")
    vary = ("--vary", "dut.Feed=.125", "--vary", "dut.feed=.25")
    data = run(deck, 0, *setup, *vary, "dut.load.value=2kOhm", "--witness", proof,
               "--min", "1mV", "--max", "3mV")
    assert data["decision"] == "pass"
    # The exact divider denominator varies from Rload + 7/8*R1 + 3/4*R2
    # to Rload + 9/8*R1 + 5/4*R2.
    for side, sign in (("minimum", 1), ("maximum", -1)):
        exact = Fraction(2000, 1001000 + sign*(500000//8 + 499000//4))
        assert data[side]["lower"] <= exact <= data[side]["upper"]
    subprocess.run([sys.executable, ROOT / "bench/tolerance/verify.py", MIRCH, deck,
                    proof, "0", "out", "--experiment", "operating", *vary,
                    "--set", "dut.load.value=2kOhm"], check=True, timeout=10)
    for error, args in [("E_DEVICE", ("--vary", "dut.FEED=.1")),
                        ("E_UNIT", ("--max", "1ns")), ("E_UNIT", ("--vary", "dut.Feed=1V"))]:
        assert run(deck, 0, *setup, *args, code=3)["error"]["code"] == error


def tiny_divider(root):
    # The squared voltage errors in the proof are subnormal on binary64.
    # Check both directions against exact fractions, including every
    # intermediate witness inequality, without rounding the target to a float.
    path = root / "tiny.cir"
    for sign in (-1, 1):
        drive = sign * 2.0**-531
        path.write_text(f"V1 s 0 {drive}\nR1 s x 1\nR2 x 0 2\n.op\n.measure out v(x)\n")
        proof = root / f"tiny{sign}.json"
        data = run(path, .125, "--witness", proof)
        extrema = sorted([Fraction(drive)*14/23, Fraction(drive)*18/25])
        for name, exact in zip(("minimum", "maximum"), extrema):
            lo, hi = data[name]["lower"], data[name]["upper"]
            assert lo <= exact <= hi and hi - lo < .01*abs(drive), data
        replay(path, proof, "x")


def check(root):
    checked(root)
    tiny_divider(root)
    path = root / "input.cir"
    proof = root / "witness.json"
    path.write_text("""Va h 0 1.5
Vb 0 l 0.25
I1 y x .125
Ra h x 1
Rb x l 2
Rc h y 3
Rd y l 4
Re y x 5
.op
.measure out v(x,y)
""")
    opts = ("--vary", "rc=.25", "--vary", "Re=0")
    data = run(path, .125, *opts, "--witness", proof)
    all_values = list(corners([.125,.125,.25,.125,0]))
    lo, hi = data["minimum"], data["maximum"]
    if not (lo["lower"] <= min(all_values) <= lo["upper"]
            and hi["lower"] <= max(all_values) <= hi["upper"]):
        raise AssertionError((lo, hi, float(min(all_values)), float(max(all_values))))
    replay(path, proof, "x", "y", varied={"rc": .25, "re": 0})
    saved = proof.read_bytes()
    run(path, .125, "--witness", proof, code=3)
    if saved != proof.read_bytes():
        raise AssertionError("witness file overwritten")
    for args in [(1,), (-1,), (.1,"--vary","Bad=.2"), (.1,"--vary","RA=.4","--vary","ra=.1"),
                 (.1,"--min","1","--max","0")]:
        run(path, *args, code=3)

    path.write_text("\n".join(grid(3,1,3)))
    # The nominal derivative assignment alone predicts a minimum witness
    # of 0.519444..., which would miss a real violation at 0.518 V.
    data = run(path, .3, "--min", .518, code=1)
    if data["decision"] != "fail" or abs(data["minimum"]["upper"] - .517604570935745) > 1e-12:
        raise AssertionError(data)
    data = run(path, .3, "--min", .5, "--max", 1.2)
    if data["decision"] != "pass":
        raise AssertionError(data)
    # Validate the optional sparse sign proof against an independently
    # constructed exact dense inverse. A broad limit needs no refinement.
    path.write_text("\n".join(grid(6)))
    proof = root / "sign.json"
    data = run(path, .01, "--refine", "--witness", proof)
    for tag in ("minimum", "maximum"):
        side = data[tag]
        if not side["remaining"] or side["remaining"][-1] or side["upper"] - side["lower"] > 1e-12:
            raise AssertionError(data)
    replay(path, proof, "p32", tol=.01)
    proposal = json.loads(proof.read_text())
    proposal["pos"]["steps"][0]["dx"][0] = 1e-30
    inspected = json.loads(subprocess.check_output([MIRCH, "--inspect", path]))
    try:
        verify(inspected, proposal, "p32", "0", .01, {})
    except ValueError:
        pass
    else:
        raise AssertionError("understated sign radius accepted")
    path.write_text("V1 s 0 1\nR1 s a 1000\nR2 a 0 1000\n.op\n.measure o v(a)\n")
    data = run(path, .125, "--min", .4375, code=2)
    if data["decision"] != "unresolved":
        raise AssertionError(data)
    for wrong in [
        "R1 a b 1\n.op\n.measure out v(a)",
        "V1 a b 1\nR1 a 0 1\n.op\n.measure out v(a)",
        "V1 a 0 1\nR1 a 0 1\n.op\n.measure out i(V1)",
        "V1 a 0 1\nR1 a b 1\nC1 b 0 1n\n.op\n.measure out v(b)",
    ]:
        path.write_text(wrong + "\n")
        run(path, .1, code=3)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as location:
        check(Path(location))
