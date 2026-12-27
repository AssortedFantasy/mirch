"""DC operating-point terminal signs, contacts, state units and diagnostics."""
from collections import defaultdict
import json
from math import fsum, isclose
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent
MIRROR = HERE / "mirror.cir"


def run(*args, deck="", fail=False):
    cmd = [sys.argv[1], *args]
    p = subprocess.run(cmd, input=deck, text=True, capture_output=True, timeout=15)
    assert bool(p.returncode) == fail, (cmd, deck[:300], p.stderr[:500])
    return p.stdout


def bias(deck, *args):
    return json.loads(run("bias", "-", *args, "--json", deck=deck))


def close(a, b, tol=1e-8, atol=0):
    assert isclose(a, b, rel_tol=tol, abs_tol=atol), (a, b)


def balanced(report, tol=1e-13):
    nodes = defaultdict(list)
    for name, device in report["devices"].items():
        pins = device["terminals"].values()
        for p in pins:
            nodes[p["node"]].append(p["i"])
            assert p["v"] == report["nodes"][p["node"]], (name, p)
        assert abs(fsum(p["i"] for p in pins)) < tol, name
        charge = [p.get("q", 0) for p in pins]
        for net, data in device["internal"].items():
            assert report["nodes"][net] == data["v"]
            charge.append(data["q"])
        assert abs(fsum(charge)) <= 1e-27 + 1e-12 * fsum(map(abs, charge)), (name, charge)
    for node, flows in nodes.items():
        assert abs(fsum(flows)) < tol, (node, flows)


def mirror():
    # Ground and a tied D/G must both retain individual I, Q and dI/dV.
    report = json.loads(run("bias", MIRROR, "--json"))
    balanced(report)
    close(report["nodes"]["out"], .2)
    ref = report["devices"]["Mref"]
    close(ref["gm"], 300e-6)
    assert ref["gds"] == 0 and ref["region"] == "saturation"
    pins = ref["terminals"]
    assert pins["g"]["node"] == pins["d"]["node"] == "ref"
    assert pins["g"]["i"] == pins["b"]["i"] == 0
    close(pins["d"]["i"], 90e-6)
    close(pins["s"]["i"], -90e-6)
    close(pins["g"]["q"], 8e-15)
    out = report["devices"]["Mout"]
    assert out["region"] == "triode"
    for key, value in dict(gm=100e-6, gds=200e-6, gm_over_id=2, cgs=8e-15, cgd=2e-15,
                           vds=.2, vgs=1, vth=.4, vdsat=.6, w=2e-6, l=1e-6).items():
        close(out[key], value)
    close(out["terminals"]["d"]["i"], 50e-6)
    edited = json.loads(run("bias", MIRROR, "mOUT", "Rload.r=5k", "--json"))
    assert list(edited["devices"]) == ["Mout"] and "nodes" not in edited
    out = edited["devices"]["Mout"]
    assert out["region"] == "saturation"
    close(out["terminals"]["d"]["i"], 90e-6)
    close(out["vds"], .75)
    summary = run("bias", MIRROR, "Mout")
    assert all(s in summary for s in ["triode", "gm=100 uS", "50 uA", "200 mV", "cgs=8 fF"]), summary
    assert "currents into each terminal" in run("bias", "--help")
    assert json.loads(run(MIRROR))["results"] == {}


def terminal_signs():
    # 2 mA into the primary end of the line. The controlled source also
    # drives a load through L. Its tied sense pins draw zero current.
    deck = """Vin a 0 pwl(0 1 10n 3)
T1 a 0 b 0 z0=50 td=1n
R1 b 0 500
E1 c 0 a 0 2
L1 c d 1u
R2 d 0 1k
G1 b 0 a a .5
I1 a a 100u
C1 d a 3p ic=0
"""
    report = bias(deck.replace(" ic=0", "") + ".tran to=10n\n")
    balanced(report)
    parts = report["devices"]
    assert [round(p["i"], 12) for p in parts["T1"]["terminals"].values()] == [.002, -.002, -.002, .002]
    assert all("q" not in p for p in parts["T1"]["terminals"].values())
    assert parts["G1"]["terminals"]["p"]["i"] == parts["E1"]["terminals"]["cp"]["i"] == 0
    close(parts["L1"]["terminals"]["p"]["i"], .002)
    close(parts["E1"]["terminals"]["p"]["i"], -.002)
    close(parts["I1"]["terminals"]["n"]["i"], -100e-6)
    close(parts["C1"]["terminals"]["p"]["q"], 3e-12)
    assert parts["C1"]["terminals"]["p"]["i"] == 0
    parallel = bias("V1 a 0 1\n.parallel 3 a\nR1 a 0 1k\n.endparallel\n.op\n")
    assert parallel["has_parallel"]
    close(parallel["devices"]["R1"]["terminals"]["p"]["i"], .003)


def transistors():
    # Signed PMOS transconductance changes on physical D/S reversal.
    deck = """Vd d 0 1
Vs s 0 .25
Vg g 0 0
Mp d g s d p w=1u l=1u
.model p pmos (vto=-.4 kp=2m cgd=7f cgs=11f)
.op
"""
    p = bias(deck, "mp")["devices"]["Mp"]
    assert p["type"] == "pmos" and p["region"] == "reverse saturation"
    close(p["gm"], -.0012)
    close(p["terminals"]["d"]["i"], .00036)
    close(p["terminals"]["g"]["q"], -9.75e-15)
    off = bias(deck, "mp", "Vg.dc=1")["devices"]["Mp"]
    assert off["gm"] == 0 and "gm_over_id" not in off
    tied = bias(deck.replace("Mp d g s", "Mp d g d"))["devices"]["Mp"]
    assert tied["terminals"]["d"]["i"] == 0
    close(tied["gds"], .0012)
    for kind, sign in (("npn", 1), ("pnp", -1)):
        # Include RC/RB/RE in local elimination. Compare against fresh
        # source currents with fixed external pins, no device readout.
        deck = f"""Vc c 0 {sign*1.2}
Vb b 0 {sign*.67}
Q1 c b 0 0 q area=2
.model q {kind} (is=2f bf=110 vaf=70 rb=80 rc=10 re=15 cje=15f cjc=10f tf=50p)
.op
.measure ic i(Vc)
"""
        report = bias(deck)
        balanced(report)
        assert set(report["devices"]) == {"Vc", "Vb", "Q1"}
        q = report["devices"]["Q1"]
        assert q["type"] == kind and q["area"] == 2 and len(q["internal"]) == 3
        assert q["terminals"]["b"]["node"] == "b"
        close(q["vbe"], sign*.67)
        for name, source, v in (("gm", "Vb", sign*.67), ("go", "Vc", sign*1.2)):
            h = 1e-6
            values = [json.loads(run("-", f"{source}.dc={v+s*h}", deck=deck))["results"]["ic"]["value"]
                      for s in (-1, 1)]
            close(q[name], (values[0]-values[1])/(2*h), 1e-5, 1e-9)


def states():
    deck = """V1 in 0 2
R1 in d 20
.model dth d (is=1e-14 n=1 rth=250 cth=1u cj0=1p)
D1 d 0 dth
L1 in l l0=10u isat=10m rser=1
R2 l 0 99
C1 d 0 c0=1p c1=3p t1=1n
M1 d in 0 0 ekv w=1u l=1u m=2
.model ekv ekvn (vto=.5)
.op
"""
    report = bias(deck)
    balanced(report, 1e-10)
    assert "@D1[dt]" not in report["nodes"]
    parts = report["devices"]
    d = parts["D1"]
    close(d["rise"], 250*d["v"]*d["terminals"]["p"]["i"])
    close(d["terminals"]["p"]["q"], 1e-12*d["v"])
    close(parts["L1"]["terminals"]["p"]["i"], .02)
    close(parts["C1"]["terminals"]["p"]["q"], d["v"]*1e-12)
    assert parts["M1"]["law"] == "ekv_mos" and parts["M1"]["gm"] > 0
    # Select a discharged transient and a checked, typed component.
    args = [HERE.parents[1]/"examples/filter.mi", "--experiment", "charge"]
    selected = json.loads(run("bias", *args, "dut.store", "dut.c=2nF", "--json"))
    assert selected["ignored_initial_conditions"]
    close(selected["devices"]["dut.store"]["terminals"]["p"]["q"], 2e-9)
    assert "E_DEVICE" in run("bias", "--json", *args, "DUT.store", fail=True)


def diagnostic():
    for text, args, code in [
        ("V1 a 0 1\nV2 a 0 2\n.op\n", [], "E_CONFLICT"),
        ("R1 u v 1k\n.op\n", [], "E_SINGULAR"),
        (MIRROR.read_text(), ["missing"], "E_DEVICE"),
        (MIRROR.read_text(), ["--ask", "other v(out)"], "E_OPTION"),
        ((HERE.parent/"ac/trillion.cir").read_text(), [], "E_BIAS"),
    ]:
        result = json.loads(run("bias", "--json", "-", *args, deck=text, fail=True))
        assert result["error"]["code"] == code and "devices" not in result and "nodes" not in result


if __name__ == "__main__":
    mirror()
    terminal_signs()
    transistors()
    states()
    diagnostic()
