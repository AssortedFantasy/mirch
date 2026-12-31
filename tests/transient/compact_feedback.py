"""A balanced latch, a sub-nV disturbance and charge behind a gate resistor."""
import json
import math
from pathlib import Path
import subprocess
import sys

solver = Path(sys.argv[1]).resolve()
card = "level=54 version=4.8.3 rgatemod=3 rbodymod=1 rdsmod=1 rsh=17 rshg=8"
nmos = f".model n nmos ({card} vth0=.38 u0=.05)"
pmos = f".model p pmos ({card} vth0=-.38 u0=.025)"
cell = f"""Vdd vdd 0 1.2
Mpu1 q qb vdd vdd p w=1u l=180n nrd=1 nrs=1
Mpd1 q qb 0 0 n w=.5u l=180n nrd=1 nrs=1
Mpu2 qb q vdd vdd p w=1u l=180n nrd=1 nrs=1
Mpd2 qb q 0 0 n w=.5u l=180n nrd=1 nrs=1
{pmos}
{nmos}
"""


def run(deck, *args, edits=()):
    p = subprocess.run([solver, *args, "-", *edits], input=deck, capture_output=True,
                       text=True, timeout=15)
    if p.returncode:
        raise AssertionError((deck, args, p.stdout, p.stderr))
    row = json.loads(p.stdout)
    if row.get("status", row.get("solve")) != "ok":
        raise AssertionError(row)
    return row


def prescribed_kink():
    # The ideal drives fix every voltage. Away from the threshold the
    # source current is -Icond - dQ/dVg * Vg'. Differentiate static charge
    # without the transient projection or the adapter's Jacobian.
    dut = """.model n nmos level=54 version=4.8.3 vth0=.4 u0=.04 capmod=0
Mn d g 0 0 n w=1u l=45n
Vdd d 0 1
C1 d 0 5f
"""

    def dc(v):
        return run(dut+f"Vg g 0 {v}\n.op\n", "bias", "--json")["devices"]["Mn"]["terminals"]

    def current(pin, v, slope):
        dv = 1e-5
        cap = (dc(v+dv)[pin]["q"]-dc(v-dv)[pin]["q"])/(2*dv)
        return -dc(v)[pin]["i"] - slope*cap

    for start, stop, ps in ((0, 1, 100), (1, 0, 1000)):
        slope = (stop-start)/(ps*1e-12)
        charge = dc(start)["g"]["q"]-dc(stop)["g"]["q"]
        deck = dut + f"""Vg g 0 pwl(0 {start} {ps}p {stop})
.tran to={ps}p maxstep={ps/100}p
.measure before i(Vg) at={abs(start-.16)*ps}p
.measure after i(Vg) at={abs(start-.17)*ps}p
.measure on i(Vdd) at={abs(start-.9)*ps}p
.measure channel i(Mn) at={abs(start-.9)*ps}p
.measure total i(Vg) integral
.measure edge i(Vg) fall=1 level={-slope*2.5e-15} from={.01*ps}p
"""
        for method in ("sdirk2", "trap", "bdf"):
            row = run(deck, edits=("tran.method="+method,))
            r = {k: a["value"] for k, a in row["results"].items()}
            assert math.isclose(r["channel"], -r["on"], rel_tol=1e-6), r
            for key, v in (("before", .16), ("after", .17)):
                assert math.isclose(r[key], current("g", v, slope), rel_tol=1e-5), r
            assert math.isclose(r["on"], current("d", .9, slope), rel_tol=3e-5), r
            assert math.isclose(r["total"], charge, rel_tol=1e-6), r
            assert abs(start + slope*r["edge"] - .16670032286473) < 1e-8, r

    # A negative body bias can make Q itself discontinuous. Never
    # reinterpret a resolved charge gap as a finite current jump.
    gap = dut.replace("Mn d g 0 0", "Vb b 0 -.2\nMn d g 0 b")
    gap += "Vg g 0 pwl(0 0 100p 1)\n.tran to=100p maxstep=1p\n.measure on i(Vdd) at=90p\n"
    for method in ("sdirk2", "trap", "bdf"):
        child = subprocess.run([solver, "-", "tran.method="+method], input=gap, text=True,
                               capture_output=True, timeout=10)
        assert child.returncode and "gate charge discontinuity" in json.loads(child.stdout)["error"]["message"]


def sine_contacts():
    # A floating drain tracks the gate capacitively during cutoff, then
    # returns close to the grounded source when the channel conducts.
    deck = """Vg g 0 sin(.0794566 1.94812 33.4945meg)
Mn d g 0 0 n w=1.72372u l=.220514u
.model n nmos level=54 version=4.8.3 vth0=.305885 u0=.0580886 rdsmod=1 rsh=20
.tran to=100n method=sdirk2 maxsteps=50000
"""
    run(deck)
    measured = deck + ".measure off v(d) at=17n\n.measure on v(d) at=67n\n"
    r = run(measured)["results"]
    ref = run(measured, edits=("tran.method=bdf", "tran.rtol=1e-7", "tran.atol=1e-10"))["results"]
    assert r["off"]["value"] < -.5 and abs(r["on"]["value"]) < 2e-5, r
    for key in r:
        assert math.isclose(r[key]["value"], ref[key]["value"], rel_tol=1e-5, abs_tol=1e-8), (r, ref)


def gate_partition():
    # One switch and a sample capacitor suffice to reach a subthreshold
    # partition spike. An explicit, constant partition is a separate model.
    deck = """.model n nmos level=54 version=4.8.3 vth0=.35 u0=.045 toxm=2.5n igcmod=1
Vc cm 0 0.6
Vg gate 0 pulse(0 1.2 0 1n 1n 44n 100n)
M1 d gate cm 0 n w=120u l=180n
C1 d 0 200f
.ic v(d)=.58
.tran to=50n method=bdf
.measure end v(d) at=50n
.end
"""
    trial = subprocess.run([solver, "-"], input=deck, text=True, capture_output=True, timeout=10)
    error = json.loads(trial.stdout)["error"]
    assert trial.returncode and error["code"] == "E_NEWTON", error
    for detail in ("M1", "voltage ulp", "computed PIGCD", "changes the model"):
        assert detail in error["message"], error
    control = deck.replace("igcmod=1", "igcmod=1 pigcd=1")
    voltage = run(control)["results"]["end"]["value"]
    ref = run(control, edits=("tran.method=trap",))["results"]["end"]["value"]
    assert .22 < voltage < .24 and abs(voltage-ref) < 5e-6, (voltage, ref)


def loaded_bsim():
    # After the edge the MOS terminal capacitance is small compared
    # with the 5 pF load. Sample twice inside the hold interval so
    # charge injected at turn-off cancels from the decay ratio.
    for p in (False, True):
        deck = ("Vdd rail 0 1.8\n" if p else "") + f""".model sw {'pmos' if p else 'nmos'} level=54 version=4.8.3 vth0={-.38 if p else .38} u0=.04 toxe=2.5n
Vin in 0 .7
Vclk clk 0 pulse({'1.8 0' if p else '0 1.8'} 10n 5n 5n 450n 1u)
M1 out clk in {'rail' if p else '0'} sw w=10u l=180n
Cout out 0 5p
Rout out 0 1meg
.tran to=2u
.measure on v(out) at=440n
.measure early v(out) at=520n
.measure late v(out) at=950n
"""
        row = run(deck)
        assert row["stats"]["method"] == "bdf" and row["stats"]["steps"] < 2000, row
        v = {k: a["value"] for k, a in row["results"].items()}
        assert abs(v["on"]-.7) < .001, v
        assert abs(v["late"]/v["early"] - math.exp(-430e-9/5e-6)) < .001, v
        other = run(deck, edits=("tran.method=sdirk2",))
        assert abs(other["results"]["late"]["value"] - v["late"]) < 2e-5, other

    # Integrate the control voltage independently of the idt coordinate.
    # Its area and the carrier cycles determine the unwrapped phase.
    loop = """.model n nmos level=54 version=4.8.3 vth0=.42 u0=.038 igcmod=1 pigcd=1 rgatemod=3 rshg=10
.model p pmos level=54 version=4.8.3 vth0=-.42 u0=.014 igcmod=1 pigcd=1 rgatemod=3 rshg=10
Vdd vdd 0 1.2
Vref ref 0 sin(0 1 10meg)
Bphi phi 0 v = 2*3.14159265*(10meg*time + 4meg*idt(v(ctrl) - 0.6))
Bdn dn 0 v = .6*(1+tanh(4*v(ref)*sin(v(phi))))
Bup up 0 v = 1.2-v(dn)
Mp ctrl up vdd vdd p w=10u l=180n
Mn ctrl dn 0 0 n w=5u l=180n
Rlf ctrl lf 2k
C1 lf 0 100p
C2 ctrl 0 10p
.ic v(ctrl)=.3
.tran to=300n
.measure voltage v(ctrl) at=290n
.measure area v(ctrl) integral
.measure phase v(phi) at=300n
.end
"""
    row = run(loop)
    assert row["stats"]["method"] == "bdf" and row["stats"]["steps"] < 3000, row
    v = {k: a["value"] for k, a in row["results"].items()}
    phase = math.tau * (3 + 4e6*(v["area"] - .6*300e-9))
    assert abs(phase-v["phase"]) < 2e-6, v
    ref = run(loop, edits=("tran.method=trap",))
    assert abs(v["voltage"]-ref["results"]["voltage"]["value"]) < 3e-6, v
    # Direct behavioral drive of intrinsic charge can stall BDF's
    # instantaneous sine projection. Check dispatch on a short prefix.
    direct = loop.split(".tran")[0].replace("rgatemod=3", "rgatemod=0")
    row = run(direct + ".tran to=20p\n.measure early v(ctrl) at=20p\n")
    assert row["stats"]["method"] == "sdirk2", row


def prescribed_gates():
    # A DC offset separates one of the independent drives from the gate.
    # With or without the choke, the load resistor is the sole discharge
    # path of the series capacitor. Its integrated current is C * delta V.
    for supply in ("Rfeed rail d 200", "Lfeed rail d 200n"):
        deck = f"""Vdd rail 0 1.8
Vrf rf 0 sin(0 .4 100Meg)
Vbias g rf .8
Vlo h 0 sin(.7 .15 20Meg)
{supply}
M1 d g 0 0 n w=10u l=.18u
M2 d h 0 0 n w=5u l=.18u
.model n nmos level=54 version=4.8.3 vth0=.4 u0=.04
C1 d 0 2p
C2 d y 1p
Rload y 0 500
.tran to=25n maxstep=50p
.measure start v(d,y) at=0
.measure end v(d,y) at=25n
.measure charge i(Rload) integral
.measure peak v(y) max
"""
        row = run(deck)
        assert row["stats"]["method"] == "bdf", row
        v = {k: a["value"] for k, a in row["results"].items()}
        assert abs(v["charge"]-1e-12*(v["end"]-v["start"])) < 3e-16, v
        other = run(deck, edits=("tran.method=sdirk2",))
        assert other["stats"]["method"] == "sdirk2", other
        assert abs(other["results"]["peak"]["value"]-v["peak"]) < 2e-4, v
        # An unsupported shortcut must not disable this selection.
        for flag in ("--memory", "--feed", "--logic"):
            assert run(deck, flag)["results"] == row["results"]

        # A short prefix checks the dispatch guards without traversing
        # the possible capMod=0 charge discontinuity.
        short = deck.partition(".tran")[0]+".tran to=5p\n.measure d v(d) at=5p\n"
        for control in (short.replace("u0=.04", "u0=.04 capmod=0"),
                        short.replace("Vbias g rf .8", "Rgate g rf 1k"),
                        short.replace("100Meg)", "100Meg 2p)")):
            assert run(control)["stats"]["method"] == "sdirk2", control

def sample_transfer():
    # A behavioral driver directly supplies channel and displacement
    # current. The stored voltage is proportional to both control
    # voltages. Reference transient from ngspice-47 (see README).
    deck = """Vclk sample 0 pulse(0 1.8 0 10n 10n 450n 1u)
Vclk2 hold 0 pulse(0 1.8 500n 10n 10n 450n 1u)
.model sw nmos level=54 version=4.8.3 igcmod=0
Blevel 0 drive V=.12*tanh(50*v(out))-.20
M1 drive sample bucket 0 sw w=10u l=.5u
M2 bucket hold sense 0 sw w=10u l=.5u
Csample bucket 0 1p
Eamp out 0 sense 0 -1000
Cfb out sense 5p
Rf sense out 10Meg
.tran to=1u
.measure level v(drive) at=800n
.measure output v(out) at=800n
.measure input v(sense) at=800n
.measure storage v(bucket) at=450n
.measure hold v(bucket) at=480n
"""
    for method in ("bdf", "trap", "sdirk2"):
        row = run(deck, edits=("tran.method="+method,))
        v = {k: a["value"] for k, a in row["results"].items()}
        assert abs(v["output"] + .0995123) < 2e-6, v
        assert abs(v["storage"] - .287017) < 2e-6, v
        assert abs(v["hold"] - .275643) < 2e-6, v
        assert abs(v["output"] + 1000*v["input"]) < 1e-10, v
        assert abs(v["level"] + .12*math.tanh(50*v["output"]) - .2) < 1e-8, v


def released_ring():
    # In the rotating wave two inverters delay a rising edge by T/5.
    # This holds even when an individual fall is faster than a rise.
    deck = f"Vdd vdd 0 1.2\n{nmos}\n{pmos}\n"
    for i in range(5):
        j = (i+1) % 5
        deck += f"""Mp{i} x{j} x{i} vdd vdd p w=1u l=180n nrd=1 nrs=1
Mn{i} x{j} x{i} 0 0 n w=.5u l=180n nrd=1 nrs=1
C{i} x{j} 0 5f
"""
    deck += """.ic v(x0)=0
.tran to=4n
.measure first v(x0) rise=3 level=.6
.measure next v(x0) rise=4 level=.6
.measure after v(x2) rise=3 level=.6
"""
    row = run(deck)
    assert row["stats"]["method"] == "bdf" and row["stats"]["steps"] < 15000, row
    ref = run(deck, edits=("tran.method=trap",))
    a = {k: v["value"] for k, v in row["results"].items()}
    period = a["next"] - a["first"]
    assert 1e-9 < period < 1.5e-9 and abs(a["after"]-a["first"]-period/5) < 1e-14, a
    for k in a:
        assert abs(a[k]-ref["results"][k]["value"]) < 1e-14, (a, ref)


def latch(sign, step):
    # Until 1 ns both inputs are constant, even across the redundant
    # knot. A pulse moving positive charge into q should drive q high.
    # Interchanging the nodes reverses the decision at the same time.
    deck = cell + f"""Iseed {'qb q' if sign > 0 else 'q qb'} PWL(0 0 10p 0 1n 0 1001p 100f 1010p 0)
.tran to=6n maxstep={step}p method=sdirk2
.measure initial v(q) at=0
.measure hold v(q) at=950p
.measure before v(q,qb) at=1n
.measure seed v(q,qb) at=1005p
.measure bit v(q,qb) at=6n
.measure write v(q,qb) {'rise' if sign > 0 else 'fall'}=1 level={sign*.1}
"""
    a = {k: v["value"] for k, v in run(deck)["results"].items()}
    assert .5 < a["hold"] == a["initial"] < .7 and abs(a["before"]) < 1e-13, a
    assert 0 < sign*a["seed"] < 1e-9 and sign*a["bit"] > 1.19, a
    assert a["write"] > 1.01e-9, a
    return a["write"]


def mixed_bias():
    # A current-fed BSIM mirror is biased before the supply moves.
    # Hold it across a redundant PWL knot. The other branch starts
    # charging at 1 ns, with a fixed depletion C and negligible leakage.
    devices = [
        ("Q1 0 0 p q\n.model q pnp is=1e-16 cje=.5p mje=0", .5e-12, 0),
        ("Q1 p 0 0 q\n.model q npn is=1e-16 cjc=.5p mjc=0", .5e-12, 0),
        ("D1 0 p d\n.model d d is=1e-16", 0, 0),
        ("D1 0 p d\n.model d d is=1e-16 cjo=.5p m=0 rs=.1", .5e-12, .1),
    ]
    for device, cap, series in devices:
        deck = f"""Vdd rail 0 pwl(0 0 .5n 0 1n 0 2n 18m)
Ibias rail nb 10u
Mb nb nb 0 0 n w=2u l=.5u
.model n nmos (level=54 version=4.8.3 vth0=.384 u0=.0456 rgatemod=3 rbodymod=1 rdsmod=1 rsh=10 rshg=5)
Rload rail p 10k
{device}
Btap tap 0 v={{2*v(p)}}
Etap copy 0 tap 0 .5
.measure copy v(copy) at=2n
.tran to=2n maxstep=10p maxsteps=1000
.measure start v(nb) at=0
.measure bias v(nb) at=1n
.measure supply i(Vdd) at=.5n
.measure load v(p) at=2n
"""
        # Vload = Vrail - Rload * C * slope * (1 - exp(-t/RC)).
        target = .018
        if cap:
            target += 1e4*cap*18e6*math.expm1(-1e-9/((1e4+series)*cap))
        for method in ("bdf", "trap", "sdirk2"):
            values = run(deck, edits=("tran.method="+method,))["results"]
            v = {k: z["value"] for k, z in values.items()}
            assert .58 < v["bias"] == v["start"] < .60, (method, device, v)
            assert abs(v["supply"]+10e-6) < 1e-15, (method, device, v)
            assert abs(v["copy"]-target) < 1e-8, (method, device, v)
            assert abs(v["load"]-target) < 1e-8, (method, device, v)

    # Even a single time-dependent observer rules out holding all rows.
    clock = f"""V1 rail 0 pwl(0 0 1n 0 2n 1)
M1 rail rail 0 0 n w=2u l=.5u
{nmos}
Btap tap 0 v={{v(rail)+1e8*time}}
.tran to=1n maxstep=10p
.measure clock v(tap) at=.5n
"""
    assert abs(run(clock)["results"]["clock"]["value"]-.05) < 1e-12


def access():
    # A 10 ps wordline ramp selects the low bitline on q. Both branch
    # currents are unobserved. Repeat with a tighter relative tolerance.
    deck = cell + """Vw w 0 PWL(0 0 100p 0 110p 1.2)
Vbl bl 0 PWL(0 1.2 100p 1.2 110p 0)
Mal bl w q 0 n w=.4u l=180n nrd=1 nrs=1
Mar vdd w qb 0 n w=.4u l=180n nrd=1 nrs=1
.tran to=600p maxstep=5p method=sdirk2
.measure vq v(q) at=600p
.measure vqb v(qb) at=600p
.measure tc v(qb,q) rise=1 level=.1
"""
    times = []
    for tol in ("1e-5", "1e-6"):
        row = run(deck, edits=(f"tran.rtol={tol}",))
        if tol == "1e-5":
            assert row["stats"]["steps"] < 16000, row["stats"]
        a = {k: v["value"] for k, v in row["results"].items()}
        assert a["vq"] < 1e-6 and a["vqb"] > 1.19, a
        times.append(a["tc"])
    assert 100e-12 < times[0] < 200e-12 and abs(times[0]-times[1]) < 1e-13, times


def gate():
    # With gate leakage disabled, the source delivers the sum of the
    # intrinsic and midgate charge differences. Obtain both independently
    # from static bias. The external terminal alone has zero charge.
    device = f"""Vd d 0 1.2
Mn d g 0 0 n w=.5u l=180n nrd=1 nrs=1
{nmos}
"""

    def stored(voltage):
        point = run(device+f"Vg g 0 {voltage}\n.op\n", "bias", "--json")["devices"]["Mn"]
        assert point["terminals"]["g"]["i"] == point["terminals"]["g"]["q"] == 0
        return sum(point["internal"][f"@Mn[{name}]"]["q"] for name in ("gate", "midgate"))

    expected = stored(0) - stored(1.2)
    deck = device + """Vg g 0 PWL(0 0 100p 0 110p 1.2)
.tran to=500p maxstep=5p
.measure delivered i(Vg) integral
"""
    charge = run(deck, "--stage-charge")["results"]["delivered"]["value"]
    assert abs(charge - expected) < 1e-20, (charge, expected)
    # Sampling only 100 as into the ramp exposes the finite contact
    # charging time even when total delivered charge is correct.
    deck += ".measure early i(Vg) at=100.0001p\n"
    currents = []
    for tol in ("1e-5", "1e-7"):
        result = run(deck, edits=("tran.method=sdirk2", f"tran.rtol={tol}"))["results"]
        assert abs(result["delivered"]["value"] - expected) < 1e-20, result
        currents.append(result["early"]["value"])
    # The earlier 1e-7 estimate with direct contact-current checking was -511.278 nA.
    assert abs(currents[0]+5.11278e-7) < 2e-11 and abs(currents[0]-currents[1]) < 2e-11, currents


def behavioral_gate():
    # A 10 MHz ideal voltage drive feeds a 10 ns low-pass in parallel
    # with a loaded gate. The low-pass voltage is independent of gate Q.
    device = f"""Vd d 0 1.2
Mn d g 0 0 n w=5u l=180n nrd=1 nrs=1
{nmos}
"""
    w = 2*math.pi*1e7
    tau = 1e-8
    k = w*tau

    def filtered(t):
        return .6 + .6*(math.sin(w*t)-k*math.cos(w*t)+k*math.exp(-t/tau))/(1+k*k)

    def driver(pins="g 0", drive=".6+.6"):
        return device + f"""Vbias vb 0 .5
Bphase phi 0 v=6.283185307179586*(8meg*time + 4meg*idt(v(vb)))
Bdrive {pins} v={drive}*sin(v(phi))
R1 g out 1G
C1 out 0 1e-17
.tran to=100n method=sdirk2
.measure filtered v(out) at=79n
"""
    for deck in (driver(), driver("0 g", "-.6-.6")):
        for edits, tol in (((), 2e-6), (("tran.rtol=1e-6", "tran.atol=1e-9"), 2e-7)):
            row = run(deck, edits=edits)
            if not edits:
                assert row["stats"]["steps"] < 3000, row
            assert abs(row["results"]["filtered"]["value"] - filtered(79e-9)) < tol, row

    # Reading the driver current restores the ordinary branch test.
    # Away from a corner compare to the low-frequency prediction
    # -Cgg*dVg/dt - I(filter), estimating Cgg by two independent biases.
    def stored(v):
        point = run(device + f"Vg g 0 {v}\n.op\n", "bias", "--json")["devices"]["Mn"]
        return sum(point["internal"][f"@Mn[{pin}]"]["q"] for pin in ("gate", "midgate"))

    t, dv = 47e-9, 1e-4
    g = .6+.6*math.sin(w*t)
    cap = (stored(g+dv)-stored(g-dv))/(2*dv)
    estimate = -cap*w*.6*math.cos(w*t) - (g-filtered(t))/1e9
    row = run(driver() + ".measure seen i(Bdrive) at=47n\n")
    assert math.isclose(row["results"]["seen"]["value"], estimate, rel_tol=5e-5), row


def ac_coupled_gate():
    # A modulated drive reaches the gate through a large blocking
    # capacitor. Check the RF crest directly and the loaded response
    # against refined BDF, which shares the compact device model.
    deck = """Vdd supply 0 1.2
Vbias bias 0 .35
Bdrive in 0 v=.35*(1+.5*sin(2*pi*100k*time))*sin(2*pi*100Meg*time)
Cblock in gate 10n
Rbias gate bias 100k
Mn supply gate out 0 n w=10u l=180n
.model n nmos (level=54 vth0=.4 u0=.05)
Rload out 0 10k
Cload out 0 50p
.tran to=30n maxstep=2n maxsteps=15000
.measure crest v(in) at=22.5n
.measure mean v(out) avg from=10n to=30n
"""
    ref = run(deck, edits=("tran.method=bdf", "tran.rtol=1e-7", "tran.atol=1e-10"))
    for drive in (deck, deck.replace("in 0 v=.35", "0 in v=-.35")):
        row = run(drive, edits=("tran.method=sdirk2",))
        v = {k: a["value"] for k, a in row["results"].items()}
        assert abs(v["crest"] - .35*(1+.5*math.sin(math.tau*1e5*22.5e-9))) < 6e-6, v
        assert abs(v["mean"] - ref["results"]["mean"]["value"]) < 3e-6, (v, ref)


def sharp_comparator():
    # Opposing gate charges cancel near the second edge. Keep the
    # output-only run separate as extra crossings change the step grid.
    deck = """.model n nmos (level=54 version=4.5 vth0=.45 u0=.05 rbodymod=0)
.model p pmos (level=54 version=4.5 vth0=-.45 u0=.025 rbodymod=0)
Vdd vdd 0 1.2
Vtri tri 0 pwl(0 0 20n 1.2 40n 0)
Vctrl ctrl 0 .6
Bcmp cmp 0 v=.6*(1+tanh((v(ctrl)-v(tri))/1e-5))
Mp1 g1 cmp vdd vdd p w=2u l=130n
Mn1 g1 cmp 0 0 n w=1u l=130n
Mp2 out g1 vdd vdd p w=4u l=130n
Mn2 out g1 0 0 n w=2u l=130n
Cout out 0 20f
.tran to=40n maxstep=.05n maxsteps=20000
.measure down v(out) fall=1 level=.6
.measure up v(out) rise=1 level=.6
"""
    # BDF shares the device model. The comparator width and midpoints
    # follow directly from the tanh law and 60 MV/s input ramp.
    ref = run(deck, edits=("tran.method=bdf", "tran.rtol=1e-6", "tran.atol=1e-9"))
    probes = """.measure width trig v(cmp) rise=1 level=.12 targ v(cmp) rise=1 level=1.08
.measure low v(cmp) fall=1 level=.6
.measure high v(cmp) rise=1 level=.6
"""
    for extra in ("", probes):
        row = run(deck+extra, edits=("tran.method=sdirk2",))
        assert row["stats"]["method"] == "sdirk2", row
        v = {k: a["value"] for k, a in row["results"].items()}
        for edge in ("down", "up"):
            assert abs(v[edge]-ref["results"][edge]["value"]) < 2e-15, v
        if extra:
            assert abs(v["low"]-10e-9) < 1e-17 and abs(v["high"]-30e-9) < 1e-17, v
            expected = 2*math.atanh(.8)*1e-5/60e6
            assert math.isclose(v["width"], expected, rel_tol=1e-5), v


def switched_contact():
    # The inverter is biased high at the gate even with the relay
    # open. A change of resistance alone must leave it there.
    deck = """.model n nmos (level=54 version=4.8.3 vth0=.4 u0=.05)
.model p pmos (level=54 version=4.8.3 vth0=-.4 u0=.02)
.model relay sw vt=.5 vh=.02 ron=10u roff=1G
Vdd dd 0 1.2
Ven en 0 pulse(0 1 20p .5p .5p 50p 150p)
Vin a 0 1.2
S1 a g en 0 relay
Cg g 0 5f
Mn out g 0 0 n w=1u l=180n
Mp out g dd dd p w=2u l=180n
Cout out 0 10f
.tran to=100p maxstep=1p method=bdf rtol=1e-5
.measure gate v(g) at=50p
.measure low v(out) at=50p
"""
    row = run(deck, "--generic")
    assert abs(row["results"]["gate"]["value"]-1.2) < 1e-8, row
    assert abs(row["results"]["low"]["value"]) < 1e-8, row


def contact_samples():
    # The separate biased device enables compact contact handling.
    # The linear RC path has an independent exact current. A 1 V
    # standing bias makes C*V much larger than the delivered charge.
    tau, slope, c = 1e-19, 1e11, 1e-15
    peak = c*slope
    sample = peak*(1-math.exp(-1))
    charge = peak*tau*(29+math.exp(-30))
    network = f"""Vbat raw 0 pwl(0 1 1p 1 2p .9)
Rwire raw mid 100u
Vmeter mid load 0
Cload load 0 1f
Mb other 0 0 0 b w=200n l=180n
Vother other 0 .7
.model b nmos (level=54 version=4.8.3 vth0=.4 u0=.05)
.tran to={1e-12+30*tau} maxstep=.1p method=sdirk2 rtol=1e-5 atol=1e-8
"""
    # Request one quantity at a time. A second measurement could
    # resolve the transient for the wrong reason.
    for expr, scale in (("i(Vbat)", 1), ("i(Rwire)", -1), ("i(Vmeter)", -1),
                        ("v(raw,load)", -1e-4)):
        for query, expected in ((f"at={1e-12+tau}", sample), ("integral from=1p", charge)):
            deck = network + f".measure result {expr} {query}\n"
            actual = run(deck, "--generic")["results"]["result"]["value"]
            assert abs(actual/(scale*expected) - 1) < 3e-5, (expr, query, expected, actual)


def floating_package(coupling):
    # A floating CMOS die tracks a common-mode input edge through four
    # gate resistors. The on-die 200 pF decoupler sees little of this
    # motion. Keep the public network and reverse the first edge.
    root = Path(__file__).resolve().parents[2]
    path = root / "bench/unfamiliar/04_package_pdn_prbs/pdn_damped_prbs.cir"
    lines = path.read_text().split(".tran ")[0].splitlines()
    # At zero coupling the controlled sources remain in place as
    # shorts. Their unused sense pins must not constrain the step.
    for i, line in enumerate(lines):
        if line.startswith("Em_"):
            lines[i] = line.rsplit(" ", 1)[0] + f" {-coupling}"
    data = next(i for i, line in enumerate(lines) if line.startswith("Vdata "))
    for sign in (1, -1):
        lines[data] = f"Vdata in_bus 0 pwl(0 0 2n 0 2.06n {sign*1.2})"
        deck = "\n".join(lines) + """
.tran to=2.0001n maxstep=10p rtol=2e-6 atol=2e-9 method=sdirk2 maxsteps=3500
.measure pre v(vdd_die,vss_die) at=2n
.measure before v(vss_die) at=2n
.measure after v(vss_die) at=2.0001n
.measure post v(vdd_die,vss_die) at=2.0001n
.measure driven i(Vdata) at=2.0001n
.measure power i(Lpkg_vdd) at=2.0001n
.measure ground i(Lpkg_vss) at=2.0001n
.end
"""
        a = {k: v["value"] for k, v in run(deck)["results"].items()}
        delta = sign * .002
        assert abs(a["after"] - a["before"] - delta) < 1e-6, a
        assert abs(a["post"] - a["pre"]) < 1e-8, a
        # Subtract the two KVLs. The winding voltage difference is
        # -2*delta/(1+k), neglecting series drops at onset. Integrate
        # this ramp over the first 100 fs to predict net current.
        current = -delta * 100e-15 / ((1+coupling) * 1.5e-9)
        assert abs(a["driven"]/current - 1) < 1e-3, a
        assert abs(a["power"]-a["ground"]-a["driven"]) < 1e-12, a


def driven_reversal():
    # The falling edge drives both channels through Vds=0 against a
    # smooth sinusoid. Current has two one-sided limits at the reversal.
    deck = """.model nch nmos level=54 version=4.8.2 toxe=2n vth0=.4
.model pch pmos level=54 version=4.8.2 toxe=2n vth0=-.4
Vdd vdd 0 1.2
Vin a 0 pulse(0 1.2 0 100p 100p 5n 10n)
Vsel sel 0 1.2
Vselb selb 0 0
Mn a sel b 0 nch w=2u l=100n
Mp a selb b vdd pch w=4u l=100n
Cl b 0 49f
Rl b 0 1k
Vb b2 0 sin(.6 .6 200Meg)
Rb b b2 99
.tran to=15n maxsteps=90000
.measure before i(Vin) at=5.14579n
.measure after i(Vin) at=5.14582n
.measure left v(a,b) at=5.14579n
.measure right v(a,b) at=5.14582n
.measure bias i(Vb) at=2.5n
.measure load v(b,b2) at=2.5n
"""
    for method in ("trap", "bdf", "sdirk2"):
        for rtol, atol in (("1e-5", "1e-9"), ("1e-6", "1e-10")):
            row = run(deck, edits=("tran.method="+method, "tran.rtol="+rtol, "tran.atol="+atol))
            r = {k: v["value"] for k, v in row["results"].items()}
            assert r["left"] > 0 > r["right"], r
            assert abs(r["before"] - 201.446e-6) < 15e-9, r
            assert abs(r["after"] - 216.189e-6) < 15e-9, r
            assert abs(99*r["bias"] - r["load"]) < 1e-10, r


def reversal():
    # A grounded H sensor must read R*i(Vd) without changing charge
    # delivered by the drive. Drain reversal is a kink in dQ/dV.
    path = Path(__file__).resolve().parents[2] / "bench/pss/reversal.cir"
    source = path.read_text().split(".end")[0]
    meter = "Hsense out 0 Vd 1k"
    for drive in ("sin(0 .1 1Meg)", "pwl(0 .1 1u -.1)"):
        deck = source.replace("sin(0 .1 1Meg)", drive) + ".measure q i(Vd) integral\n"
        ref = run(deck.replace(meter, ""), "--generic",
                  edits=("tran.method=sdirk2", "tran.maxstep=100p", "tran.rtol=1e-6",
                         "tran.atol=1e-9"))["results"]["q"]["value"]
        for connection, gain in (("out 0 Vd 1k", 1e3), ("0 out Vd 100k", -1e5)):
            measured = deck.replace(meter, "Hsense "+connection) + ".measure area v(out) integral\n"
            rows = run(measured, "--generic", edits=("tran.method=sdirk2",))["results"]
            actual = rows["q"]["value"]
            assert math.isclose(actual,ref,rel_tol=2e-5), (drive,gain,actual,ref)
            assert math.isclose(rows["area"]["value"],gain*actual,rel_tol=1e-10), rows
    result = json.loads(subprocess.check_output(
        [solver,"pss",path,"--period","1u","--probe","out"], timeout=15))
    states = result["states"]
    assert result["scaled_residual"] <= 1
    for metric in ("mean", "min", "max"):
        assert math.isclose(states["out"][metric], 1e3*states["i(Vd)"][metric],
                            rel_tol=1e-9), states


prescribed_kink()
sine_contacts()
gate_partition()
loaded_bsim()
prescribed_gates()

sample_transfer()
released_ring()
times = [latch(sign, step) for sign in (-1, 1) for step in (5, 1)]
assert max(times)-min(times) < 1e-12, times
mixed_bias()
access()
gate()
behavioral_gate()
ac_coupled_gate()
sharp_comparator()
floating_package(.4)
floating_package(0)
switched_contact()
contact_samples()
driven_reversal()
reversal()
