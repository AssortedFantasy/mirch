"""Initial charge, flux, output windows and options on native SPICE cards."""

import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

MIRCH = sys.argv[1]
HOLD = Path(__file__).with_name("hold.cir").read_text()


def run(deck, *args, error="", detail=""):
    cmd = [MIRCH, "-", *args]
    p = subprocess.run(cmd, input=deck, capture_output=True, text=True, timeout=10)
    row = json.loads(p.stdout)
    expected = int(bool(error) or row.get("status") == "incomplete")
    assert p.returncode == expected, (cmd, deck, row, p.stderr)
    if error:
        assert row["error"]["code"] == error and detail in row["error"]["message"], row
    return row


def check(row, name, expected, tol=1e-12):
    result = row["results"][name]
    assert result["status"] == "ok" and abs(result["value"] - expected) < tol, (result, expected)


def storage():
    for args in ((), ("--legacy",), ("tran.method=bdf",)):
        # At 0+ the clamp current vanishes. The supply now sinks the
        # negative of the resistor current through the storage branch.
        row = run(HOLD, *args)
        check(row, "start", .9)
        check(row, "supply", -.9e-3)
        check(row, "sample", .9/math.e, 5e-6)
        clamp = row["stats"]["ic"]["clamps"][0]
        assert abs(clamp["amps_to_ground"] + .9e-3) < 1e-15
        # UIC specifies stored differential voltage. Supplying only
        # the second plate sets the first plate to zero before release.
        uic = HOLD.replace("5u", "5u UIC")
        row = run(uic, *args)
        check(row, "start", 1.9)
        check(row, "supply", -1.9e-3)
        check(row, "sample", 1.9/math.e, 1e-5)
        row = run(uic.replace(".IC ", ".IC v(vdd)=1, "), *args)
        check(row, "start", .9)

    # The load terminal flips sign at release. Inductor current is
    # continuous and decays with tau=L/(R1+R2)=0.5 us.
    rl = """R1 x 0 10
L1 x n 10u
R2 n 0 10
.ic V(x)=1
.tran 2n 2u
.measure initial i(L1) at=0
.measure voltage v(x) at=0
.measure data i(L1) at=.5u
"""
    row = run(rl)
    check(row, "initial", .1)
    check(row, "voltage", -1)
    check(row, "data", .1/math.e, 2e-6)

    # Both MOS channels are off. The two overlaps retain the
    # specified potential. No shunt should decay this stored charge.
    stack = """Vvdd vdd 0 1
Vg a 0 0
M1 vdd a x 0 nm
M2 x a 0 0 nm
.model nm nmos (vto=.4 cgs=1f cgd=.5f)
.ic v(x)=.3
.tran 1n 1u
.measure state v(x) at=1u
"""
    check(run(stack), "state", .3)


def nand():
    # Reuse the charge-sharing decision circuit. Both inputs start low,
    # leaving the hidden node with no conducting path to the rail.
    original = (Path(__file__).parents[1] / "charge" / "nand.cir").read_text()
    text = original.replace(" ic=1", "").replace(" ic={hidden}", "")
    template = text.replace(".tran to=10n init=given maxstep=2p rtol=1e-5",
                            ".ic v(y)=1 v(z)={hidden}\n.tran 2p 10n")
    assert template != text
    for edit, should_dip in (("hidden=0", True), ("hidden=.8", False)):
        reference = run(original, edit)
        for card in (template, template.replace(".tran 2p 10n", ".tran 2p 10n UIC")):
            row = run(card, edit)
            for name in ("low", "read", "final"):
                check(row, name, reference["results"][name]["value"], 1e-4)
            assert (row["results"]["low"]["value"] < .5) == should_dip


def window(folder):
    pulse = """V1 src 0 1
R1 src out 1k
C1 out 0 1n
.param dt=20n
.tran {dt} {5 * 1u} 1u 10n UiC
.measure low v(out) min
.measure area v(out) integral
.measure early v(out) rise=1 level=.5
"""
    trace = folder / "window.csv"
    for args in ((), ("--trace", trace)):
        row = run(pulse, *args)
        check(row, "low", 1 - math.exp(-1), 1e-5)
        check(row, "area", (4 + math.exp(-5) - math.exp(-1))*1e-6, 1e-11)
        assert row["results"]["early"]["status"] == "no_crossing_in_window", row
    with trace.open() as saved:
        times = [float(item["time"]) for item in csv.DictReader(saved)]
    assert times[0] >= 1e-6 and math.isclose(times[-1], 5e-6)
    assert max(b-a for a, b in zip(times, times[1:])) <= 10.000001e-9
    row = run(pulse, "--inspect")
    assert row["tstep"] == 20e-9 and row["tstart"] == 1e-6 and row["maxstep"] == 10e-9
    row = run(pulse.replace("1u 10n", "4.5u"), "--inspect")
    assert math.isclose(row["maxstep"], .5e-6 / 50)
    run(pulse + ".measure bad v(out) at=0", error="E_WINDOW", detail="TSTART")


def options(folder):
    analysis = """.options reltol=2e-6, vntol=1u
+ method=Gear
.option abstol=2p temp=27
"""
    row = run(analysis + HOLD, "--inspect")
    assert row["rtol"] == 2e-6 and row["method"] == "bdf" and row["atol"] == 2e-9, row
    row = run(analysis.replace("vntol=1u", "vntol=1p") + HOLD, "--inspect")
    assert row["atol"] == 1e-12
    row = run(analysis + HOLD, "--inspect", "tran.rtol=1e-5", "tran.atol=5n")
    assert row["rtol"] == 1e-5 and row["atol"] == 5e-9

    # Fixed diode bias at T=TNOM. The temperature shift must be unity.
    temp = """.param ref=50
.options temp=50 tnom={ref}
Vb x 0 .3
D1 x 0 j
.model j D(is=1p)
.op
.measure ib i(Vb)
"""
    expected = -1e-12 * math.expm1(.3 * 1.602176634e-19 / (1.380649e-23 * 323.15))
    check(run(temp), "ib", expected, 1e-17)
    check(run(temp.replace("is=1p", "is=1p tnom=50"), "ref=27"), "ib", expected, 1e-17)
    path = folder / "diode.cir"
    path.write_text(temp)
    stream = subprocess.run([MIRCH, "--stream", "--reuse"], text=True, capture_output=True,
                            input=f'a "{path}"\nb - ref=27\nc -\n', check=True, timeout=10)
    a, b, c = map(json.loads, stream.stdout.splitlines())
    assert a["results"] == c["results"] != b["results"]
    assert b["results"] == run(temp, "ref=27")["results"]


def invalid():
    base = "R1 n 0 1k\nC1 n 0 1n\n"
    for text, code, detail in [
        (".tran 10n", "E_SYNTAX", "TSTOP"),
        (".tran to=1u UIC", "E_SYNTAX", "init=given"),
        (".tran 1n 1u maxstep=2n", "E_SYNTAX", "TMAX"),
        (".tran 1n 2u UIC 1u", "E_SYNTAX", "TSTEP"),
        (".tran 0 1u", "E_RANGE", "TSTEP"),
        (".tran 1n 1u 1u", "E_RANGE", "TSTART"),
        (".tran 1n 1u 0 -2n", "E_RANGE", "maxstep"),
        (".ic v(n)=1\n.op", "E_IC", ".tran"),
        (".ic v(bad)=1\n.tran 1n 1u", "E_IC", "bad"),
        (".ic v(n)=1 v(N)=1\n.tran 1n 1u", "E_DUPLICATE", ".ic"),
        (".ic v(n)=1\n.tran 1n 1u\nV1 n 0 2", "E_CONFLICT", ""),
        (".options gmin=1p\n.tran 1n 1u", "E_OPTION", "leakage"),
        (".options junk\n.tran 1n 1u", "E_OPTION", "junk"),
        (".options abstol=0\n.tran 1n 1u", "E_RANGE", "abstol"),
        (".options temp=27\n.temp 27\n.op", "E_DUPLICATE", "temp"),
        (".option reltol=1e-5\n.tran to=1u rtol=1e-6", "E_DUPLICATE", "rtol"),
        (".option method=gear\n.op", "E_OPTION", ".tran"),
    ]:
        run(base + text, error=code, detail=detail)
    run(base + ".ic V(n)=1\n.tran 1n 2u UIC", "C1.ic=0", error="E_IC", detail="both")
    run("R1 n 0 1k\n.ic v(n)=1\n.tran 1n 1u uic", error="E_IC", detail="capacitor")


if __name__ == "__main__":
    storage()
    nand()
    with tempfile.TemporaryDirectory() as tempdir:
        window(Path(tempdir))
        options(Path(tempdir))
    invalid()
