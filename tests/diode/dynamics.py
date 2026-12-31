"""Electrical tests of the stored junction law. Called by check.py."""
import cmath
import math
from pathlib import Path
import subprocess
import tempfile


HERE = Path(__file__).resolve().parent
K = 1.380649e-23
Q = 1.602176634e-19
VT = K*300.15/Q


def close(name, value, expected, rtol=1e-9, atol=0):
    if abs(value-expected) > atol + rtol*abs(expected) or not cmath.isfinite(value):
        raise AssertionError(f"{name} got {value!r}, expected {expected!r}")


def storage(run):
    # TT dJ/dt + J = drive(t), where J = IS expm1(u/VT).
    # During reverse recovery J can stay positive with *negative* terminal
    # current. Stop before all charge is removed from this TT-only diode.
    deck = """I1 0 pad pwl(0 1m 1n -1m 3.5n -1m)
D1 pad 0 d
.model d d is=1p tt=5n rs=2
.tran to=3.5n maxstep=5p atol=1e-9 rtol=1e-7
.measure v v(pad) at=3.5n
"""

    def voltage(tau):
        j = -.001 + 2e6*tau*(1-cmath.exp(-1e-9/tau))*cmath.exp(-2.5e-9/tau)
        return VT*cmath.log(1+j/1e-12)-.002

    for method in ("", "method=bdf"):
        row = run("-", text=deck.replace(".tran", ".tran "+method))["results"]["v"]
        close(method+" stored voltage", row["value"], voltage(5e-9), atol=2e-8)
    result = run("sensitivity","--json","-",text=deck)["results"]["v"]
    close("dV/dTT", result["derivatives"]["D1.tt"], voltage(5e-9+1e-25j).imag/1e-25, 1e-6)
    run("-", text=deck.replace(".tran", ".tran init=given"), error="E_IC")

    # Integrate the measured total terminal current, including directly
    # imposed slope jumps, from reverse bias through the FC join.
    deck = """Vdrive p 0 pwl(0 -1 1n -1 3n .5 4n .5)
D1 p 0 d
.model d d is=1e-24 cj0=2p vj=.7 m=.33 fc=.4
.tran to=4n maxstep=2p rtol=1e-6 atol=1e-9
.measure q i(D1) integral
.measure supply i(Vdrive) integral
"""
    vj, grade, fc = .7, .33, .4
    dv = .5-fc*vj
    expected = 2e-12*(vj*((1+1/vj)**(1-grade)-(1-fc)**(1-grade))/(1-grade)
                      + dv*(1-fc)**(-grade)*(1+.5*grade*dv/(vj*(1-fc))))
    for method in ("", "method=bdf", "method=trap"):
        result = run("-", text=deck.replace(".tran", ".tran "+method))
        # 2,000 steps at maxstep. A raw stage current masquerading as
        # an instantaneous sample forced 885,753 at these tolerances.
        assert result["stats"]["steps"] < 10000, (method, result["stats"])
        rows = result["results"]
        close(method+" charge", rows["q"]["value"], expected, 2e-6)
        close(method+" charge balance", rows["q"]["value"], -rows["supply"]["value"])


def internal_contact(run):
    # At 1 MHz both initial natural modes have decayed by the second
    # cycle. IS=1e-24 A and M=0 isolate a linear two-capacitor divider.
    deck = """Vdrive in 0 sin(0 .3 1Meg)
C1 in pad 2p
R1 pad 0 1k
D1 pad 0 dm
.model dm d is=1e-24 m=0 cjo=2p rs=1
.tran to=2u method=sdirk2 maxsteps=15000
.measure v v(pad) at=1u
.measure peak v(pad) max from=1u to=2u
"""
    s = 2j*math.pi*1e6*2e-12
    for resistance in (1, 1000):
        h = .3*s/(s+1/resistance+s/(1+s))
        rows = run("-", f"R1.r={resistance}", text=deck)["results"]
        close("divider phase", rows["v"]["value"], h.imag, 5e-6)
        close("divider peak", rows["peak"]["value"], abs(h), 5e-6)


def switched_windings(run):
    # The first turn-off rings on leakage inductance and Cjo. A slow
    # output alone can hide missed commutation. Check both sides of
    # turn-off against a refined BDF solve and compare the voltage rise.
    deck = """Vrail in 0 12
Vg g 0 pulse(0 10 0 10n 10n 5u 10u)
S1 sw 0 g 0 pass
Lp in sw 100u
Ls s 0 25u
K1 Lp Ls .99
D1 s out rect
Cout out 0 10u
Rload out 0 5
.model pass vswitch(ron=.1 roff=1Meg von=5 voff=1)
.model rect d(is=1e-14 cjo=20p tt=5n)
.tran to=5.1u maxstep=10n rtol=1e-7 atol=1e-8 maxsteps=35000
.measure before v(out) at=5u
.measure after v(out) at=5.1u
"""
    ref = run("-", "tran.method=bdf", "tran.rtol=1e-8", "tran.atol=1e-9", text=deck)["results"]
    for method in ("trap", "sdirk2"):
        rows = run("-", "tran.method="+method, text=deck)["results"]
        for at in ("before", "after"):
            close(method+" "+at, rows[at]["value"], ref[at]["value"], atol=1e-5)
        close(method+" rise", rows["after"]["value"]-rows["before"]["value"], .01651646, atol=2e-6)


def stacked_supply(run):
    # The grounded supply fixes the tap at -0.5 V, the floating one
    # sets top to 0 V. The 10 kΩ load prevents a series-chain reduction.
    deck = """Vtop top mid .5
Vbottom mid 0 -.5
Rmid mid 0 10k
I1 0 pad sin(0 .3m 1Meg)
R1 pad 0 1k
D1 pad top dm
.model dm d is=1e-24 m=0 cjo=2p rs=1
.tran to=2u method=sdirk2
.measure v v(pad) at=1u
.measure peak v(pad) max from=1u to=2u
"""
    s = 2j*math.pi*1e6*2e-12
    h = .3e-3/(.001+s/(1+s))
    reverse = deck.replace("top mid .5", "mid top -.5").replace("mid 0 -.5", "0 mid .5")
    for sign, card in ((1, deck), (-1, reverse)):
        rows = run("-", "tran.maxsteps=4000", text=card)["results"]
        close("stacked phase", rows["v"]["value"], h.imag, 1e-5)
        close("stacked peak", rows["peak"]["value"], abs(h), 5e-6)
        # At a full drive period the input current vanishes. The upper
        # supply carries -Vpad/R and the tap adds 50 µA to the return.
        rows = run("-", text=card+""".measure upper i(Vtop) at=1u
.measure lower i(Vbottom) at=1u
""")["results"]
        close("stacked upper", sign*rows["upper"]["value"], -h.imag/1000, 1e-5)
        close("stacked lower", sign*rows["lower"]["value"], 50e-6-h.imag/1000, 1e-6)


def parallel_charge(run):
    # With RS=0 the diode current crosses zero as the ramp starts
    # discharging both capacitors. Raw SDIRK stages in the sensitivity
    # solve used to stall at 4.74 ns with h below 3 attoseconds.
    deck = """Iexc 0 out pwl(0 1m 100n 500u)
Rload out 0 500
Cq out 0 Q={50p*(x+x^3)}
D1 out 0 dm
.model dm d (is=50f cjo=9p vj=2 m=.5 tt=2n)
.tran to=100n maxstep=60n rtol=1e-5 atol=1e-9 maxsteps=10000
.measure vo v(out) at=100n
"""
    row = run("sensitivity", "--json", "-", "--wrt", "Rload.r", text=deck)
    # Eliminate i(D1). Integrate one scalar ODE with fixed-step RK4
    # and differentiate the initial bias and entire ramp by complex step.
    r = 500+1e-20j
    v = .5
    for _ in range(8):
        j = 50e-15*cmath.exp(v/VT)
        v -= (v/r+j-50e-15-.001)/(1/r+j/VT)

    def rate(t, v):
        j = 50e-15*cmath.exp(v/VT)
        cap = 50e-12*(1+3*v*v) + 9e-12/(1-v/2)**.5 + 2e-9*j/VT
        return (.001-5000*t-v/r-j+50e-15)/cap

    h = 1e-7/256
    for i in range(256):
        t = i*h
        a = rate(t, v)
        b = rate(t+h/2, v+h*a/2)
        c = rate(t+h/2, v+h*b/2)
        d = rate(t+h, v+h*c)
        v += h*(a+2*b+2*c+d)/6
    vo = row["results"]["vo"]
    close("parallel charge voltage", vo["value"], v.real, 1e-6)
    close("parallel charge dV/dR", vo["derivatives"]["Rload.r"], v.imag/r.imag, 1e-6)


def driven_pair(run):
    # Opposed junctions ride on a common-mode ramp. Each sees only the
    # differential slope. D1 crosses the FC join, D2 stays below it at 1.99 ns.
    deck = """Vdrive p n pwl(0 -.3 1n -.3 2n .3 3n .3)
Vcm n 0 pwl(0 1 1n 1 2n 2 3n 2)
D1 p n d
D2 n p d
C1 p n 1p
R1 p n 10k
.model d d is=1p cj0=2p vj=.7 m=.33 fc=.4 tt=1n
.tran to=3n maxstep=5p rtol=1e-5 atol=1e-8
.measure a i(D1) at=1.99n
.measure b i(D2) at=1.99n
.measure s i(Vdrive) at=1.99n
.measure c i(C1) at=1.99n
.measure steady i(D1) at=2.5n
.measure cm i(Vcm) at=1.99n
.measure start i(D1) at=1.001n
"""

    def current(v, slope):
        cap = 2e-12*(1-min(v/.7, .4))**(-.33)*(1+.33*max(v-.28, 0.)/.42)
        diffusion = 1e-9*1e-12*math.exp(v/VT)/VT
        return 1e-12*math.expm1(v/VT) + (cap+diffusion)*slope

    for method in ("sdirk2", "bdf", "trap"):
        result = run("-", "tran.method="+method, text=deck)["results"]
        values = {key: row["value"] for key, row in result.items()}
        close("just after ramp starts", values["start"], current(-.2994, 6e8), 1e-6)
        close("forward", values["a"], current(.294, 6e8), 1e-6)
        close("reverse", values["b"], current(-.294, -6e8), 1e-6)
        close("after ramp stops", values["steady"], current(.3, 0), 1e-7)
        close("parallel capacitor", values["c"], 6e-4)
        close("common mode", values["cm"], 0., atol=1e-15)
        close("drive KCL", values["s"], values["b"]-values["a"]-values["c"]-.294/1e4)

    # An independent current source and two capacitive paths also
    # constrain the instantaneous currents, without any voltage source.
    parallel = """I1 0 p pwl(0 0 1n 1m 3n 1m)
D1 p 0 d
.model d d is=1e-24 cj0=2p vj=.7 m=.33 fc=.4
C1 p 0 1p
.tran to=3n maxstep=2p rtol=1e-6 atol=1e-9
.measure q i(D1) integral
.measure c i(C1) integral
.measure v v(p) at=3n
.measure d_end i(D1) at=3n
.measure c_end i(C1) at=3n
"""
    result = run("-", text=parallel)
    assert result["stats"]["steps"] < 10000, result["stats"]
    values = {key: row["value"] for key, row in result["results"].items()}
    close("injected charge", values["q"]+values["c"], 2.5e-12, 1e-6)
    close("parallel KCL", values["d_end"]+values["c_end"], 1e-3)
    close("parallel charge", values["c"], values["v"]*1e-12)


def optical(run):
    # The ideal controlled source drives Vout = -100 Vsum. The reverse
    # junction bias follows from the DC feedback path and dark current.
    deck = (HERE/"photodiode.cir").read_text()
    rows = run("sensitivity", "--json", "-", text=deck)["results"]
    u = 1e5*(1e-5+1e-12)/101 - 2 + 30e-12
    s = 2j*math.pi*1e7

    def output(cjo):
        y = s*cjo/(1-u/.7)**.4
        yd = y/(1+30*y)
        v = 1e-6/(101*(1e-5+s*150e-15)+yd)
        return -100*v, yd*v

    expected, diode = output(20e-12)
    close("TIA gain", complex(rows["re"]["value"],rows["im"]["value"]), expected)
    close("photodiode", complex(rows["ir"]["value"],rows["ii"]["value"]), diode)
    step = 1e-16
    grad = (output(20e-12+step)[0]-output(20e-12-step)[0])/(2*step)
    close("dVout/dCJO", complex(*(rows[key]["derivatives"]["Dphoto.cjo"]
                                 for key in ("re","im"))), grad, 1e-7)


def noise(run):
    deck = """Vdrive p 0 0 ac 1
D1 p 0 d
.model d d is=1u cjo=2p tt=1n rs=100
.ac freq=500Meg
.measure i i(D1) mag
"""
    args = ("--noise","--input","Vdrive","--contributors","--sampled","-")
    report = run(*args,text=deck)
    assert report["sources"] == ["D1.id","D1.rs"], report
    point = report["results"]["i"]["points"][0]
    g = 1e-6/VT
    y = g+2j*math.pi*500e6*(2e-12+1e-9*g)
    # The fluctuation-dissipation relation provides a check on both
    # generators and their transfer through the contact.
    close("equilibrium PSD", point["output_psd"], 4*K*300.15*(y/(1+100*y)).real)
    shot, thermal = point["source_output_psd"]
    close("shot PSD", shot, 4*Q*1e-6/abs(1+100*y)**2)
    close("RS noise", thermal, 4*K*300.15*100*abs(y/(1+100*y))**2)
    run("--noise","--input","Vdrive","--junction-shot","bidirectional","-",
        text=deck.replace("rs=100","rs=100 bv=5"),error="E_NOISE_MODEL")


def harmonic_balance(run):
    # Replace the explicit parallel 10 pF by a constant junction storage.
    deck = (HERE.parent/"rf"/"diode.cir").read_text()
    explicit = run("-", text=deck)["results"]
    inline = deck.replace("C1 out 0 10p","").replace("n=1)","n=1 m=0 cjo=10p)")
    inline = inline.replace(".end",".measure id i(D1) imag k=2\n.end")
    observed = run("-", text=inline)["results"]
    for key, row in explicit.items():
        close("HB "+key, observed[key]["value"], row["value"])
    close("HB KCL", observed["id"]["value"], -explicit["second_imag"]["value"]/1000)


def commutation(run, reference):
    deck = (HERE/"recovery.cir").read_text()
    result = []
    for method in ("", "method=bdf"):
        rows = run("-", text=deck.replace(".tran", ".tran "+method))["results"]
        result.append({key: row["value"] for key,row in rows.items()})
        close(method+" load line", result[-1]["v"]+50*result[-1]["i"], -1)
        assert result[-1]["v"] > 0 and result[-1]["i"] < 0, result[-1]
    for key,value in result[0].items():
        close("recovery "+key, value, result[1][key], 1e-5)
    if not reference:
        return
    # Record independent voltage-source current, positive in reverse.
    job = "Reverse recovery\n" + deck.split(".tran")[0] + """
.option reltol=1e-8 abstol=1e-16 gmin=1e-20 vntol=1e-11
.control
set numdgt=17
tran .5p 10n 0 .5p
wrdata wave v(out) i(V1)
.endc
.end
"""
    with tempfile.TemporaryDirectory() as folder:
        (Path(folder)/"job.cir").write_text(job)
        p = subprocess.run([reference.resolve(), "-n", "-b", "job.cir"], cwd=folder,
                           capture_output=True, text=True, timeout=20, check=True)
        assert "error" not in p.stderr.lower() and "warning" not in p.stderr.lower(), p.stderr
        wave = [tuple(map(float,line.split())) for line in (Path(folder)/"wave").read_text().splitlines()]
    t = 3e-9
    a,b = next((a,b) for a,b in zip(wave,wave[1:]) if a[0] <= t <= b[0])
    voltage = a[1]+(t-a[0])/(b[0]-a[0])*(b[1]-a[1])
    start = 2.5e-9
    integral = sum((a[3]+b[3])*.5*(b[0]-a[0]) for a,b in zip(wave,wave[1:]) if a[0] >= start-1e-21)
    for row in result:
        close("ngspice reverse voltage", row["v"], voltage, atol=5e-6)
        close("ngspice peak", row["ipeak"], -max(r[3] for r in wave), 2e-6)
        close("ngspice reverse charge", row["q"], -integral, 5e-6)


def floating_returns(run):
    # If all four diodes match, symmetry gives va + vn = vo even
    # during the entire blocking phase. See README for the independent
    # scalar discharge/conduction calculation of the 30-50 ms mean.
    deck = """Vac acp acn sin(0 10 60)
Rser acp a 0.2
D1 a out d
D2 acn out d
D3 0 a d
D4 0 acn d
Cload out 0 100u
Rload out 0 100
.model d d (is=1e-14 n=1.05 {params})
.tran to=50m maxstep=100u method={method}
.measure mean v(out) avg from=30m to=50m
.measure a v(a) at=8m
.measure n v(acn) at=8m
.measure out v(out) at=8m
"""
    # Different ideality factors force a non-midpoint division even
    # though both diode currents round to the same -1 pA.
    stack = """V1 hi 0 pwl(0 0 2m 8 4m 0)
D1 0 m a
D2 m hi b
.model a d n=1 is=1p
.model b d n=1.5 is=1p
C1 hi 0 10p
.tran to=4m maxstep=10u method={method}
.measure mid v(m) at=2m
"""
    for method in ("sdirk2", "bdf", "trap"):
        for params, expected in (("", 6.7187616461), ("rs=.5 cjo=0 tt=0", 6.6468556391)):
            row = run("-", text=deck.format(method=method, params=params))["results"]
            close(method+" bridge mean", row["mean"]["value"], expected, atol=12e-6)
            close(method+" bridge sum", row["a"]["value"]+row["n"]["value"],
                  row["out"]["value"], atol=1e-9)
        row = run("-", text=stack.format(method=method))["results"]
        close(method+" stack", row["mid"]["value"], 8/2.5)
        # A different initial DC solution would invent a switching edge.
        dc = stack.replace("pwl(0 0 2m 8 4m 0)", "8").replace(
            "C1 hi 0 10p", "Iextra m 0 0").replace("at=2m", "at=0")
        row = run("-", text=dc.format(method=method)+".measure minimum v(m) min\n")["results"]
        for probe in ("mid", "minimum"):
            close(method+" static "+probe, row[probe]["value"], 8/2.5)
        buffered = stack.replace("C1 hi 0 10p", "E1 copy 0 m 0 1").replace("v(m)", "v(copy)")
        given = dc.replace("Iextra m 0 0", "C1 hi aux 1p ic=8\nR1 aux 0 1k").replace(
            ".tran", ".tran init=given")
        rail = dc.replace("D2 m", "Rwire m n 1\nRload hi 0 1e9\nD2 n")
        for case in (buffered, given, rail):
            row = run("-", text=case.format(method=method))["results"]
            close(method+" sensed or clamped", row["mid"]["value"], 8/2.5)
        # Equal transit times preserve the *sum* identity, even though
        # the individual terminal currents differ from the static law.
        row = run("-", text=deck.format(method=method, params="rs=.5 tt=1n"))["results"]
        close(method+" diffusion balance", row["a"]["value"]+row["n"]["value"],
              row["out"]["value"], atol=1e-9)



def check(run, reference):
    floating_returns(run)
    storage(run)
    internal_contact(run)
    switched_windings(run)
    stacked_supply(run)
    parallel_charge(run)
    driven_pair(run)
    optical(run)
    noise(run)
    harmonic_balance(run)
    commutation(run,reference)
    reference_bias(run,reference)


def reference_bias(run, reference):
    """Cross-check the actual clamp and photodiode at cold and hot bias."""
    for name in ("photodiode", "zener"):
        deck = (HERE/(name+".cir")).read_text()
        base = deck.split(".ac")[0].split(".op")[0]
        for temp in (-40,27,85,125):
            card = base + f".temp {temp}\n"
            bias = run("-",text=card+".op\n.measure v v(out)\n")["results"]["v"]["value"]
            ac = run("-",text=card+".ac freq=10Meg\n.measure r v(out) real\n.measure i v(out) imag\n")
            voltage = complex(ac["results"]["r"]["value"],ac["results"]["i"]["value"])
            if name == "zener":
                # 5 V is many thermal voltages. The subtracted zero-bias
                # term and the residual forward exponential are negligible.
                t = temp + 273.15
                a = K*t/Q
                sat = 1e-12*(t/300.15)**3*math.exp(1.11/a*(t/300.15-1))
                current = (9-bias)/390
                close("clamp load line",bias,5.1+2*current+a*math.log((current-sat)/(.001-sat)))
            if not reference:
                continue
            job = name+"\n"+card+"""
.option reltol=1e-10 abstol=1e-20 gmin=1e-30 vntol=1e-12
.control
set numdgt=17
op
print v(out)
ac lin 1 10meg 10meg
print v(out)
.endc
.end
"""
            with tempfile.TemporaryDirectory() as folder:
                (Path(folder)/"job.cir").write_text(job)
                p = subprocess.run([reference.resolve(), "-n", "-b", "job.cir"], cwd=folder,
                                   capture_output=True, text=True, timeout=20, check=True)
                assert "error" not in p.stderr.lower() and "warning" not in p.stderr.lower(), p.stderr
            dc, signal = [line.split("=")[1] for line in p.stdout.splitlines() if line.startswith("v(out) =")]
            # ngspice matches an offset breakdown knee iteratively. At
            # high temperature this differs measurably from I(-BV)=-IBV.
            zener = name == "zener"
            close(f"{name} {temp} C bias",bias,float(dc),0,5e-4 if zener else 5e-8)
            close(f"{name} {temp} C AC",voltage,complex(*map(float,signal.split(","))),
                  1e-4 if zener else 2e-9)


def buck_startup(run):
    """Opt in to three switching cycles of the existing feedback converter."""
    example = HERE.parents[1]/"examples"/"power"
    base = (example/"buck.cir").read_text().replace('.include "buck.inc"',(example/"buck.inc").read_text())
    base = "\n".join(line for line in base.splitlines() if not line.startswith((".measure",".end")))
    base = base.replace("to=164u","to=6u").replace(
        "n=1.06)", "n=1.06 cjo=65p vj=.65 m=.45 tt=1n rs=30m bv=40 ibv=1m)")
    base += "\n.measure minimum i(Dfree) min\n.measure v v(out) at=6u\n"
    starts = []
    for method in ("", "method=bdf"):
        result = run("-",text=base.replace(".tran", ".tran "+method))["results"]
        starts.append([result[k]["value"] for k in ("v","minimum")])
    for v, peak in starts:
        assert .65 < v < .69 and -2.4 < peak < -2.2, (v,peak)
    close("buck startup",starts[0][0],starts[1][0],1e-4)
    close("buck reverse peak",starts[0][1],starts[1][1],1e-3)

    # Ideal comparator transitions force a right-limit current solve.
    # Without RS, Dfree shares a capacitive loop with the high-side FET.
    # Test both variants under timing and tolerance refinement.
    pwm = base.replace("2.5+2.5*tanh(100*v(ramp,cmd))", "IF(v(ramp,cmd)>0,5,0)")
    assert "IF(" in pwm
    for contact in (False, True):
        card = "cjo=40p" + (" vj=.65 m=.45 tt=1n rs=30m bv=40 ibv=1m" if contact else "")
        deck = pwm.replace("cjo=65p vj=.65 m=.45 tt=1n rs=30m bv=40 ibv=1m", card)
        trials = []
        for edits in [(), ("tran.rtol=1e-4", "tran.maxstep=25n")]:
            values = run("-", *edits, text=deck)["results"]
            v, peak = (values[k]["value"] for k in ("v", "minimum"))
            assert .65 < v < .69 and peak < 0, (contact,v,peak)
            trials.append((v,peak))
        close("comparator startup", trials[0][0], trials[1][0], 1e-4)
        close("comparator reverse current", trials[0][1], trials[1][1], 1e-3)
