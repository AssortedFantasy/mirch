"""DC small-signal derivatives, port terminations and open-circuit reporting."""
from fractions import Fraction
import json
import math
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from tools.import_spice import plan

AMP = Path(__file__).with_name("amplifier.cir")
DIVIDER = """Vin in 0 dc 1 ac .125
R1 in out 1k
R2 out ref 3k
Vref ref 0 dc .4 ac 17
"""


def run(deck, *options, status="ok"):
    p = subprocess.run([sys.argv[1], "-", *options], input=deck, text=True,
                       capture_output=True, timeout=10)
    assert p.stdout and p.returncode == int(status != "ok"), (deck, p)
    row = json.loads(p.stdout)
    assert row["status"] == status, (deck, row)
    return row


def check(row, gain, rin, rout, unit="1"):
    values = row["results"]
    assert row["stats"]["method"] == "tf" and row["solve"] == "ok", row
    assert set(values) == {"gain", "rin", "rout"}
    for name, expected in zip(("gain", "rin", "rout"), (gain, rin, rout)):
        r = values[name]
        assert r["unit"] == (unit if name == "gain" else "Ohm"), r
        if expected is None:
            assert r["status"] == "zero_conductance" and "value" not in r, r
        else:
            assert r["status"] == "ok" and math.isclose(r["value"], expected, rel_tol=2e-10), r


def ports():
    # Both independent sources have AC fields. Neither should scale dV/dVin.
    row = run(DIVIDER + ".TF V(OUT) vin\n", "--record")
    check(row, .75, 4000, 750)
    info = row["record"]["experiment"]
    assert info["analysis"] == "tf"
    assert [q["name"] for q in info["queries"]] == ["gain", "rin", "rout"]
    assert info["queries"][0]["probe"] == "v(OUT) / vin"
    check(run(DIVIDER + ".tf v(ref, out) Vin\n"), -.75, 4000, 750)
    check(run(DIVIDER + ".tf v(out) Vref\n"), .25, 4000, 750)
    check(run(DIVIDER + ".tf i(Vin) Vin\n"), -1/4000, 4000, 4000, "S")
    check(run(DIVIDER + ".tf i(Vref) Vin\n"), 1/4000, 4000, 4000, "S")
    check(run(DIVIDER.replace("Vref ref 0", "Vref 0 ref") +
              ".tf i(Vref) Vin\n"), -1/4000, 4000, 4000, "S")

    # The ideal ammeter shorts one leg. For Rout it becomes a test
    # voltage source. The current drive opens, leaving 1k + 1k in series.
    ammeter = """Iin 0 in 1m
R1 in 0 1k
R2 in p 1k
Vs p 0 0
"""
    check(run(ammeter + ".tf i(Vs) Iin\n"), .5, 500, 2000)
    check(run(ammeter + ".tf v(in) Iin\n"), 500, 500, 500, "Ohm")
    check(run(ammeter.replace("0 in", "in 0") +
              ".tf v(in) Iin\n"), -500, 500, 500, "Ohm")
    check(run("I1 p n 1m\nR1 p 0 2k\nR2 n 0 3k\n.tf v(p,n) I1\n"),
          -5000, 5000, 5000, "Ohm")
    check(run("Vin a 0 0\nL1 a b 1u\nC1 b 0 1p\nR1 b 0 1k\n.tf v(b) Vin\n"),
          1, 1000, 0)
    # A rounded endpoint subtraction would return zero gain and an open input.
    check(run("Vin a 0 1\nR1 a b 1e-14\nR2 b 0 1k\n.tf v(a,b) Vin\n"),
          1e-17, 1000, 1e-14)


def idle_ports():
    # No return from the voltage source. A one-bit error in the idle
    # limb can masquerade as finite input conductance. The output test
    # drives only the 256 ohm leaf, leaving the entire ground limb idle.
    check(run("""Vin 1 0 0
R1 6 5 256
R2 5 4 0.00390625
R3 5 3 64
R4 2 3 0.00390625
R5 1 2 8
.tf v(5,6) Vin
""", status="incomplete"), 0, None, 256)

    # The bridge to the dangling contact is weaker than both its wires.
    # The pair is idle under input drive and in series with the bridge
    # for the output test. Its resistance is below one ulp of the total.
    check(run("""Vin 1 0 0
R0 1 0 4096
R1 1 2 262144
R2 2 3 2147483648
R3 3 4 7.4505805969238281e-09
R4 3 4 0.0001220703125
.tf v(4,2) Vin
"""), 0, 4096, 2147483648)

    # With a current drive, the two parallel contacts carry current
    # only in the output test. The input network draws none then.
    check(run("""Iin 0 1 0
R0 1 0 1024
R1 2 0 2048
R2 1 2 0.5
R3 2 3 1.52587890625e-05
R6 3 2 0.015625
.tf v(3,2) Iin
"""), 0, 1/(1/1024 + 1/2048.5), 1/(65536 + 64), "Ohm")


def bridge_nulls():
    # Equal divider ratios, different arm resistances. The usual
    # subtraction of rounded gains loses BOTH adjacent imbalances.
    # Keep auxiliary drive amplitudes and a local return in the test.
    deck = """Vref ret 0 .25 ac 17
{drive} 0 ac 6
Ra in a 10000
Rb a ret 20000
Rc in b {trim}
Rd b ret 30000
Cdiff a b .1n
{meter}
.tf {probe} {source}
"""
    for trim in [15000., math.nextafter(15000., 0), math.nextafter(15000., math.inf)]:
        a, b, c, d = map(Fraction, (10000, 20000, trim, 30000))
        # Open-circuit two-port. Shorting the output gives I = Voc/Rout.
        k = b/(a+b) - d/(c+d)
        rin = (a+b)*(c+d)/(a+b+c+d)
        rout = a*b/(a+b) + c*d/(c+d)
        for drive in ("Vin in ret", "Iin ret in"):
            voltage = drive.startswith("V")
            gain = k if voltage else k*rin
            resistance = rout if voltage else rout + k*k*rin
            for meter, probe, expected in [("", "v(a,b)", gain),
                                            ("Vs b a 0", "i(Vs)", -gain/resistance)]:
                text = deck.format(trim=trim, drive=drive, source=drive.split()[0],
                                   meter=meter, probe=probe)
                actual = run(text)["results"]["gain"]["value"]
                assert math.isclose(actual, float(expected), rel_tol=2e-13), (text, actual, expected)


def loaded_bridge():
    # Seed 4129673, span 8, draw 354. Both dividers sit at 1024/1025.
    # The intervening sense network has nonzero driving resistance yet
    # must draw no current at balance. Keep genuine detuning observable.
    deck = """Vin 1 0 0
R0 1 0 64
R1 2 0 64
R2 1 2 0.0625
R3 2 3 4
R4 3 4 0.00390625
R5 5 0 32
R6 4 5 0.00390625
R7 4 5 128
R8 5 3 64
R9 1 5 0.03125
R10 4 5 32
.tf v(3,5) Vin
"""
    def parallel(*r):
        return 1 / sum(1/x for x in r)

    wire = 1/256 + parallel(1/256, 128, 32)
    rin = parallel(64, 64 + 1/16, 32 + 1/32)
    rout = parallel(64, wire, 4 + parallel(64, 1/16) + parallel(32, 1/32))
    check(run(deck), 0, rin, rout)
    # On this second load the KCL residual already passes, yet rounded
    # divider voltages used to yield a nonzero differential. A one-bit
    # detuning breaks proportionality and must preserve its own sign.
    second = ["R1.r=3", "R5.r=15", "R9.r=7.5"]
    # Split the final load into three parallel paths. Beyond the
    # forest budget, equal boundary rows still prove an idle bridge.
    larger = deck.replace("R10 4 5 32", "R10 4 5 96\nR11 4 5 96\nR12 4 5 96")
    assert run(larger, *second, "R2.r=1.5")["results"]["gain"]["value"] == 0
    for arm in (1.5, math.nextafter(1.5, 0), math.nextafter(1.5, 2)):
        gain = run(deck, *second, f"R2.r={arm}")["results"]["gain"]["value"]
        assert (gain == 0 if arm == 1.5 else gain*(1.5-arm) > 0), (arm, gain)
    for r in (1/16 - 1/65536, 1/16 + 1/65536):
        gain = run(deck, f"R2.r={r}")["results"]["gain"]["value"]
        delta = 64/(64 + Fraction(r)) - Fraction(1024, 1025)
        path = 4 + parallel(wire, 64) + parallel(64, r) + parallel(32, 1/32)
        assert math.isclose(gain, float(delta)*parallel(wire, 64)/path, rel_tol=1e-9), gain


def terminations():
    # At DC the two ends of a lossless line have equal differential
    # voltages even when their return potentials differ.
    check(run("""Vdrive a 0 1
Vref n 0 .3
R1 a p 50
T1 p 0 b n z0=75 td=1n
R2 b n 100
.tf v(b,n) Vdrive
"""), 2/3, 150, 100/3)

    relay = """Vdrive a 0 1
Vgate g 0 1
S1 a b g 0 gate
R1 b 0 1000
.model gate SW(Ron=500 Roff=1Meg VT=0.5 VH=0)
.tf v(b) Vdrive
"""
    check(run(relay), 2/3, 1500, 1000/3)
    check(run(relay, "Vgate.dc=0"), 1/1001, 1001000, 1000000/1001)
    boundary = run(relay, "Vgate.dc=.5", status="failed")
    assert boundary["error"]["code"] == "E_SWITCH"


def active():
    base = "Vin in 0 1\nR1 in 0 1k\nR2 out 0 1k\n"
    check(run(base + "F1 out 0 Vin 3\n.tf v(out) Vin\n"), 3, 1000, 1000)
    check(run(base + "B1 out 0 i={.001*v(in)*v(in)}\n.tf v(out) Vin\n"),
          -2, 1000, 1000)
    check(run(base + "G1 out 0 in 0 1m\nG2 out 0 out 0 -2m\n.tf v(out) Vin\n"),
          1, 1000, -1000)
    # dV/dI = n kT / (q (I + Is)). The ratio V/I would be quite different.
    rd = 1.2 * (1.380649e-23 / 1.602176634e-19) * 300.15 / (.001 + 1e-12)
    check(run("I1 0 n 1m\nD1 n 0 md\n.model md d (is=1p n=1.2)\n.tf v(n) I1\n"),
          rd, rd, rd, "Ohm")
    # Saturated NMOS. gm = kp W/L (Vgs - Vt), gain = -gm Rload.
    text = AMP.read_text()
    check(run(text), -4, 1e5, 2000)
    op = text.split(".tf")[0] + ".op\n.measure sample v(out)\n"
    dv = 1e-5
    lo, hi = [run(op, f"Vin.dc={bias}")["results"]["sample"]["value"]
              for bias in (.8 - dv, .8 + dv)]
    assert math.isclose((hi-lo)/(2*dv), -4, rel_tol=1e-9)

    check(run("V1 in 0 1\nE1 out 0 in 0 3\n.tf v(out) V1\n", status="incomplete"),
          3, None, 0)
    check(run(base + "Vsense s 0 0\n.tf i(Vsense) Vin\n", status="incomplete"),
          0, 1000, None, "S")
    check(run("V1 x 0 1\nR1 x 0 1e30\n.tf v(x) V1\n"), 1, 1e30, 0)


def edits():
    rows = ["", "Vin.dc=.5", "Rload.r=-1", "Rload.r=1000",
            '--ask "extra v(out)"', ""]
    stream = "".join(f'{i} "{AMP}" {row}\n' for i, row in enumerate(rows))
    proc = subprocess.run([sys.argv[1], "--stream", "--reuse"], input=stream,
                          text=True, capture_output=True, timeout=10)
    a, b, bad, c, extra, restored = map(json.loads, proc.stdout.splitlines())
    check(a, -4, 1e5, 2000)
    check(b, -1, 1e5, 2000)
    assert bad["status"] == "invalid" and extra["error"]["code"] == "E_MEASURE"
    check(c, -2, 1e5, 1000)
    assert restored["results"] == a["results"]


def validation():
    for request, code in (("i(R2) Vin", "E_PROBE"), ("v(out) R1", "E_ANALYSIS"),
                          ("v(missing) Vin", "E_PROBE"), ("v(out) Vnone", "E_ANALYSIS"),
                          ("v(out) Vin extra", "E_SYNTAX"),
                          ("v(out) Vin\n.measure x v(in)", "E_MEASURE")):
        row = run(DIVIDER + ".tf " + request + "\n", status="invalid")
        assert row["error"]["code"] == code and row["solve"] == "not_run", row
    row = run(DIVIDER + "C1 floating 0 10p\n.tf v(floating) Vin\n", status="failed")
    assert row["error"]["code"] == "E_SINGULAR" and "results" not in row
    # The result names have no special meaning in other analyses.
    row = run(DIVIDER + ".op\n.measure gain v(in)\n.measure rin v(ref)\n.measure rout i(Vin)\n")
    assert [r["unit"] for r in row["results"].values()] == ["V", "V", "A"]

    title = "Transfer to a biased output\n.tf v(out, ref) Vin\n" + DIVIDER + ".end\n"
    check(run(title, "--legacy"), .75, 4000, 750)
    migrated = plan(title)
    assert migrated.status == "ready", migrated
    check(run(migrated.native()), .75, 4000, 750)
    for bad in ("i(R1) Vin", "v(out) R1", "v(none) Vin", "v(out) Vnone"):
        assert plan(title.replace("v(out, ref) Vin", bad)).status == "blocked"


if __name__ == "__main__":
    ports()
    idle_ports()
    bridge_nulls()
    loaded_bridge()
    terminations()
    active()
    edits()
    validation()
