"""Current-controlled sources, branch identity, and a loaded follower."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import tempfile


def run(deck, *args, error=""):
    before = [a for a in args if "=" not in a]
    after = [a for a in args if "=" in a]
    path, text = (deck, None) if isinstance(deck, Path) else ("-", deck)
    cmd = [options.mirch, *before, path, *after]
    proc = subprocess.run(cmd, input=text, text=True, capture_output=True, timeout=20)
    data = json.loads(proc.stdout)
    if error:
        assert proc.returncode and data["error"]["code"] == error, (cmd, data)
    else:
        assert proc.returncode == 0 and not proc.stderr, (cmd, proc.stderr, proc.stdout[:500])
    return data


def close(name, actual, expected, tol=1e-12):
    if not math.isclose(actual, expected, abs_tol=tol, rel_tol=2e-12):
        raise ValueError(f"{name} got {actual:.16g}, expected {expected:.16g} within {tol:g}")


def expect(data, **expected):
    for name, goal in expected.items():
        item = data["results"][name]
        assert item["status"] == "ok", item
        close(name, item["value"], goal)


def binding():
    # A local port named Vsense must never redirect the controller. Each
    # copy resolves its own later child and a top-level reader shares one.
    deck = """.subckt meter Vsense
R1 Vsense tap 1k
Vsense tap 0 0
.ends
.subckt stage a b c params: beta=2
Fcopy 0 b Xm.Vsense {beta}
Hcopy c 0 xm.vsense -3k
Xm a meter
Rb b 0 500
Rc c 0 3k
.ends
Ftop 0 t X2.Xm.Vsense 1
Rt t 0 1k
X1 in b c stage
X2 j x y stage beta=-1
Vinput in 0 1
Vother j 0 -2
.op
.measure b v(b)
.measure c v(c)
.measure x v(x)
.measure y v(y)
.measure t v(t)
.measure branch i(X1.Hcopy)
"""
    expect(run(deck), b=1, c=-3, x=1, y=6, t=-2, branch=.001)
    reverse = deck.replace("Vsense tap 0", "Vsense 0 tap")
    expect(run(reverse), b=-1, c=3, x=-1, y=-6, t=2, branch=-.001)
    expect(run(deck, "X1.Fcopy.gain=0", "x2.Hcopy.gain=1k"), b=0, y=-2)
    items = {d["name"]: d for d in run(deck, "--inspect")["devices"]}
    assert items["Ftop"]["control"] == "i(X2.Xm.Vsense)"
    assert items["X1.Hcopy"]["pins"] == ["c", "0"]
    assert items["X1.Hcopy"]["control"] == "i(X1.Xm.Vsense)"
    assert items["X1.Hcopy"]["type"] == "h" and items["Ftop"]["type"] == "f"
    for control in ["Vabsent", "X1.Rb", "X1.Hcopy", "Ftop"]:
        data = run(deck.replace("X2.Xm.Vsense 1", control + " 1"), "--inspect", error="E_CONTROL")
        message = data["error"]["message"]
        assert "Ftop" in message and control in message and "voltage source" in message, message

    # Refined DC stores wide node voltages only. The true 8 fV drop is
    # well below an ulp at 1024 V. Read the independent current directly.
    tiny = """Vrail in 0 1024
R1 in b 2
I1 b 0 4e-15
H1 out 0 Vrail 1e15
F1 fout 0 Vrail 1e15
Rload fout 0 1
.op
.measure h v(out)
.measure f v(fout)
"""
    expect(run(tiny), h=-4, f=4)
    bias = run(tiny, "bias", "--json")["devices"]
    assert set(bias["F1"]["terminals"]) == {"p", "n"}
    close("bias F1", bias["F1"]["terminals"]["p"]["i"], -4)
    close("bias H1", bias["H1"]["v"], -4)


def jfet():
    # Two nominally identical channels, swapped D/S terminals and both
    # polarities. Compare DC, the AC Jacobian, and depletion charge.
    for family, sign in (("njf", 1), ("pjf", -1)):
        for swap in (False, True):
            drain, source = ("s", "d") if swap else ("d", "s")
            deck = f"""Vd d 0 {sign}
Vg g 0 {-.5*sign} ac 1
Vs s 0 0
J1 {drain} g {source} card 2
.model card {family} (beta=1m lambda=.02 vto=-1 is=15p cgs=1p cgd=2p)
.ac freq=1Meg
.measure gain i(Vd) real
.measure gate i(Vg) imag
"""
            cg, cd = (2e-12, 1e-12) if swap else (1e-12, 2e-12)
            capacitance = 2*(cg/math.sqrt(1.5) + cd/math.sqrt(2.5))
            expect(run(deck), gain=-.00204, gate=-math.tau*1e6*capacitance)
            j = run(deck, "bias", "--json")["devices"]["J1"]
            assert j["type"] == family
            pins = j["terminals"]
            assert pins["d"]["node"] == drain and pins["s"]["node"] == source
            close("drain current", pins["s" if swap else "d"]["i"], sign*.00051, 31e-12)
            close("KCL", sum(pin["i"] for pin in pins.values()), 0, 1e-17)
            close("charge balance", sum(pin["q"] for pin in pins.values()), 0, 1e-25)
            qg = 4*sign*(cg*(1-math.sqrt(1.5)) + cd*(1-math.sqrt(2.5)))
            close("gate charge", pins["g"]["q"], qg, 1e-24)
    run(deck.replace("vto=-1", "fc=.951"), error="E_RANGE")
    run(deck.replace("vto=-1", "pb=.01") + ".temp 125\n", error="E_RANGE")
    run(deck.replace("vto=-1", "level=2"), error="E_MODEL")
    run(deck.replace("vto=-1", "rd=9"), error="E_FIELD")


def pair_start():
    # An ideal voltage gain of 1000 closes the loop around a P-channel
    # pair. A direct start or shunting the nodes can stall in cutoff.
    deck = """Vneg vn 0 -15
Vin in 0 -3
Iref 0 s 1m
Jin l in s pair
Jfb r out s pair
Rl l vn 1k
Rr r vn 1k
Eamp out 0 r l 1000
.model pair pjf (vto=-1 beta=1m is=1p)
.op
.measure vo v(out)
.measure vi v(in)
"""
    data = run(deck)
    expect(data, vi=-3)
    vo = data["results"]["vo"]["value"]
    # In mA the sum of drain currents is 1 and their difference is
    # vo/1000. Both devices saturate. Subtract their square-root laws
    # to eliminate the source potential, allowing pA junction leakage.
    error = math.sqrt((1-vo/1000)/2) - math.sqrt((1+vo/1000)/2)
    close("pair feedback", vo+3, error, 1e-10)
    metered = deck.replace("Iref", "Rmeter in 0 1Meg\nCmeter in 0 10p\nIref")
    expect(run(metered), vi=-3, vo=vo)


def junctions():
    # Probe the channel and both PN junctions, including the continuation
    # of depletion charge beyond FC * PB and a non-default model TNOM.
    from reference import junction
    for family, sign in (("njf", 1), ("pjf", -1)):
        for t in (-40, 27, 125):
            for vd, vg in ((.2, .45), (-.3, -.8), (0, 0), (2, -.4), (3, -2)):
                devices = f"""* gate-driven JFET
.temp {t}
Vd d 0 {vd*sign}
Vg g 0 {vg*sign} ac 1
J1 d g 0 jmod 1.5
.model jmod {family} (beta=.34m lambda=.04 vto=-1.3 is=1p cgs=2p cgd=5p pb=.7 fc=.4 tcv=1m bex=-1.5 xti=2 tnom=23)
"""
                dc = run(devices + ".op\n.measure id i(Vd)\n.measure ig i(Vg)\n")
                ac = run(devices + """.ac freq=1Meg
.measure dr i(Vd) real
.measure di i(Vd) imag
.measure gr i(Vg) real
.measure gi i(Vg) imag
""")
                data = dc["results"] | ac["results"]
                ref = junction(options.ngspice, devices)
                for key, goal in zip(("id", "ig", "dr", "di", "gr", "gi"), ref, strict=True):
                    # ngspice-47 uses older physical constants and nonzero GMIN.
                    tol = 1e-15 + (2e-7 if key in ("di", "gi") else 5e-5) * abs(goal)
                    close(f"{family} {t}C {vd=} {vg=} {key}", data[key]["value"], goal, tol)


def equivalent():
    # The only other path at sense is the 1 kΩ resistor, so KCL gives
    # i(Vin) = -v(sense)/1000. Use this independent E/G realization to
    # compare both signs, including the loaded H output current.
    common = """Rin sense 0 1k
Rf f 0 500
Cf f 0 2n
Rh h 0 1k
"""
    controlled = "F1 f 0 Vin 2\nH1 h 0 Vin 1k\n"
    transformed = "G1 f 0 sense 0 -2m\nE1 h 0 sense 0 -1\n"
    for setup, metric in [
        ("Vin sense 0 1\n.op", ""),
        ("Vin sense 0 ac 1\n.ac freq=100k", "real"),
        ("Vin sense 0 ac 1\n.ac freq=100k", "imag"),
        ("Vin sense 0 pwl(0 0 1u 1)\n.tran to=2u maxstep=5n", "at=1u"),
    ]:
        asks = f"\n.measure f v(f) {metric}\n.measure h v(h) {metric}\n.measure i i(H1) {metric}\n"
        actual = run(common + controlled + setup + asks, "--generic")
        other = run(common + transformed + setup + asks.replace("H1", "E1"), "--generic")
        for key, item in other["results"].items():
            close(key, actual["results"][key]["value"], item["value"], 1e-10)


def dynamics():
    # The control spans otherwise separate regions. F copies up to 2 mA
    # into 500 ohms. H has opposite sign. Change the number of nodes by
    # merging two parallel RC ladders or removing the independent rail.
    deck = """Vdummy a 0 1
Ra a b 1k
Ca b 0 1n
Rd a d 1k
Cd d 0 1n
Rin sense 0 1k
Fout f 0 Vin 2
Rf f 0 500
Hout h 0 Vin 1k
Rh h 0 1k
Vin sense 0 pwl(0 0 1u 1 2u 1)
.tran to=2u maxstep=50n
.measure f v(f) at=.5u
.measure h v(h) at=.5u
.measure hload i(Hout) at=2u
"""
    for args in [(), ("--generic",), ("--fold",)]:
        expect(run(deck, *args), f=.5, h=-.5, hload=.001)
    # A moving capacitor exercises the compiled device path.
    moving = deck.replace("Ca b 0 1n", "Ca b 0 c0=1n c1=2n t1=2u")
    expect(run(moving, "--generic"), f=.5, h=-.5, hload=.001)
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "watch"
        path.write_text("f\n")
        data = run("Ridle idle 0 1k\n" + deck, "--disturb", ".5", "--watch", str(path))
        close("first disturbed", data["disturb"]["time"], .5e-6)

    # Floating at DC, determined at AC. The derivative sign sets phase.
    cap = """Vin sense 0 ac 1
R1 sense 0 1k
F1 out 0 Vin 1
C1 out 0 1n
.ac freq=1Meg
.measure q v(out) imag
"""
    expect(run(cap), q=-1/math.tau)
    hb = cap.split(".ac")[0].replace("ac 1", "tone(0 1 1Meg 0)")
    hb += "R2 out 0 1k\nH1 h 0 Vin 1k\n.hb freq=1Meg harmonics=1\n.measure h v(h) real k=1\n"
    expect(run(hb), h=-1)

    # Contracting an ideal source would miss that the current through it
    # fixes the secondary drive. The perfect winding ratio forces s=u=1 V.
    expect(run("""V1 p 0 ac 1
L1 p 0 1m
L2 s 0 1m
K1 L1 L2 1
F1 u 0 V1 -1
R1 u 0 1k
E1 s 0 u 0 1
.ac freq=1k
.measure q v(s) real
.measure sense i(V1) real
"""), q=1, sense=.001)

    # A clamped node still transmits current feedback. The output grows
    # exponentially even though the sense voltage is always zero.
    growth = """R1 out s 1k
V1 s 0 0
F1 out 0 V1 -2
C1 out 0 1n ic=1e-12
.tran init=given to=30u
.measure q v(out) at=30u
"""
    expect(run(growth), q=math.exp(30)*1e-12)
    run(growth, "--generic", error="E_GROWTH")


EXAMPLE = Path(__file__).resolve().parents[2] / "examples/amplifier"
# Frozen ngspice 47 Gear output, 250 ps max step. Regenerate and
# independently check time refinement with --ngspice --report.
REFERENCE = {
    ("10k", "220p"): dict(high=2.083400980774783, low=-2.0834009807747846,
                          drive=-0.00020802381534112263, rail=9.559984332451554e-05,
                          enters=5.466779295114798e-06, undershoot=.198124317701911,
                          half=7.76792582766293e-07, onehalf=1.63260846638586e-06,
                          recovered=5.466779295114798e-06, final=0.19793532963186336),
    ("1k", "2.2n"): dict(high=1.9949782745453255, low=-1.9949424277023466,
                         drive=-0.00199466999518904, rail=0.00010260097228144008,
                         enters=4.981639628327456e-06, undershoot=.1837856456309564,
                         half=8.776977656192801e-07, onehalf=1.7734700322386627e-06,
                         recovered=5.523394766330767e-06, final=0.19770318414156043),
}
LIMIT = dict(bias=1e-9, gain=1e-8, phase=1e-6, high=5e-6, low=5e-6,
             drive=1e-8, rail=1e-8, enters=250e-12, undershoot=5e-6,
             half=250e-12, onehalf=250e-12, recovered=250e-12, final=5e-6)


def small_signal(resistance, capacitance):
    # Eliminate the input network, sense sources and output loading.
    # Solve one scalar increasing equation for the dominant pole voltage.
    g_in = 1/1_001_000
    gm = .001 * 1_000_000*g_in
    g_out = 1/50 + 1/resistance + g_in
    vt = 300.15 * 1.380649e-23 / 1.602176634e-19
    clamp = 2e-12 * math.exp(-1.6/vt)
    lo, hi = 0., .5
    for _ in range(60):
        pole = (lo+hi)/2
        out = (pole/50 + .2*g_in)/g_out
        mirror = pole/100_000 + clamp*math.sinh(pole/vt)
        error = 2200*mirror
        if mirror + 2e-12*math.sinh(error/vt) > gm*(.2-out):
            hi = pole
        else:
            lo = pole

    # Small-signal conductance of each opposing pair at the solved bias.
    gm /= 1 + 2200*2e-12*math.cosh(error/vt)/vt
    s = 1j*math.tau*500_000
    yp = 1/100_000 + clamp*math.cosh(pole/vt)/vt + s*200e-12
    yo = g_out + s*capacitance
    gain = (gm/50 + yp*g_in)/(gm/50 + yp*yo)
    return dict(bias=out, gain=abs(gain), phase=math.degrees(math.atan2(gain.imag, gain.real)))


def follower():
    for load, transient in REFERENCE.items():
        edit = () if load == ("10k", "220p") else ("Rload.r=1k", "Cload.c=2.2n")
        expected = small_signal(1000, 2.2e-9) if edit else small_signal(10000, 220e-12)
        expected.update(transient)
        bias = run(EXAMPLE / "gain.cir", "bias", "--json", *edit)
        got = dict(bias=bias["nodes"]["out"])
        for name in ("gain.cir", "follower.cir"):
            data = run(EXAMPLE / name, *edit)
            for key, item in data["results"].items():
                assert item["status"] == "ok", item
                got[key] = item["value"]
        assert got.keys() == expected.keys() == LIMIT.keys()
        for key, budget in LIMIT.items():
            close(key, got[key], expected[key], budget)
        assert got["enters"] < 5.5e-6
        assert (got["recovered"] < 5.5e-6) == (not edit)
        row = dict(load=load, mirch=got, expected=expected)
        if options.ngspice:
            from reference import ngspice
            coarse = ngspice(options.ngspice, EXAMPLE, load, "500p")
            fine = ngspice(options.ngspice, EXAMPLE, load, "250p")
            for key, budget in LIMIT.items():
                close("ngspice refinement " + key, coarse[key], fine[key], budget/10)
                close("ngspice " + key, got[key], fine[key], budget)
                close("fixture " + key, expected[key], fine[key], budget)
            row.update(coarse=coarse, fine=fine)
        if options.report:
            print(json.dumps(row))

    # An analog switch family still fails before elaboration. Preserve the
    # first blocker rather than approximating a hysteretic part as gain.
    switch = """V1 p 0 1
S1 out 0 p 0 sel
.model sel sw (ron=1 roff=1Meg vt=.5 vh=.1)
.op
"""
    failure = run(switch, error="E_MODEL")
    assert "model type sw" in failure["error"]["message"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mirch", type=Path)
    parser.add_argument("--ngspice", type=Path)
    parser.add_argument("--report", action="store_true")
    options = parser.parse_args()
    binding()
    jfet()
    pair_start()
    if options.ngspice:
        junctions()
    equivalent()
    dynamics()
    follower()
