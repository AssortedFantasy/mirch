"""State, timing, one-sided current and conservation checks for S and W."""

import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
here = Path(__file__).resolve().parent


def run(deck, *args, error=None, incomplete=False, overrides=()):
    p = subprocess.run([exe, *args, "-", *overrides], input=deck, text=True, capture_output=True, timeout=15)
    row = json.loads(p.stdout)
    if error:
        assert p.returncode and row["error"]["code"] == error, (p.stderr, row, deck)
    elif incomplete:
        assert p.returncode and row["solve"] == "ok" and row["status"] == "incomplete", row
    else:
        assert not p.returncode and row["solve"] == "ok", (p.stderr, row, deck)
    return row


def read(row, label):
    result = row["results"][label]
    assert result["status"] == "ok", (label, result)
    return result["value"]


def close(row, label, target, error):
    actual = read(row, label)
    assert abs(actual-target) <= error, (label, actual, target, error)


dc = """Vrail supply 0 1
Vgate gate 0 0.5
S1 supply out gate 0 pass on
S2 supply copy gate 0 pass off
R1 out 0 100
R2 copy 0 100
.param ron=1
.model pass SW(ron={ron} roff=1Meg vt=0.5 vh=0.1)
.op
.measure on v(out)
.measure off v(copy)
.measure draw i(S1)
"""
on, off = 100/101, 100/1000100
row = run(dc)
close(row, "on", on, 1e-14)
close(row, "off", off, 1e-14)
close(row, "draw", on/100, 1e-14)
parts = run(dc, "bias", "--json")["devices"]
assert parts["S1"]["terminals"]["cp"]["i"] == 0 and parts["S2"]["r"] == 1e6
with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp)/"dc.cir"
    path.write_text(dc)
    commands = f'base "{path}"\nlow - Vgate.dc=0\nhigh - Vgate.dc=1 ron=10\nundo -\n'
    result = subprocess.check_output([exe, "--stream", "--reuse"], input=commands, text=True)
    expected = [(on, off), (off, off), (100/110, 100/110), (on, off)]
    for row, (a, b) in zip(map(json.loads, result.splitlines()), expected, strict=True):
        close(row, "on", a, 1e-14)
        close(row, "off", b, 1e-14)

# 10 microohms closes onto a capacitor at 1.5 ps and opens at 4.5 ps.
# The same drop probe must follow both values of the latched resistance.
fast = """.model relay sw vt=.5 ron=10u roff=1G
Vdd dd 0 1.2
Ven en 0 pulse(0 1 1p 1p 1p 2p 50n)
S1 dd x en 0 relay
Cload x 0 5p
Rload x 0 1k
.tran to=10p rtol=1e-5
.measure before v(dd,x) at=1p
.measure edge v(dd,x) at=1.50005p
.measure on v(x,dd) at=3p
.measure supply i(S1) at=3p
.measure after v(dd,x) at=8p
.measure off i(S1) at=8p
"""
closed = 1.2/(1+1e-5/1e3)
opened = 1.2/(1+1e9/1e3)
edge = closed + (opened-closed)*math.exp(-5e-17*(1/1e-5+1/1e3)/5e-12)
after = opened + (closed-opened)*math.exp(-3.5e-12*(1/1e9+1/1e3)/5e-12)
for method in ("bdf", "sdirk2"):
    row = run(fast, overrides=("tran.method="+method,))
    close(row, "before", 1.2-opened, 1e-12)
    close(row, "edge", 1.2-edge, 1e-5)
    close(row, "on", -1e-5*closed/1e3, 1e-16)
    close(row, "supply", closed/1e3, 1e-11)
    close(row, "after", 1.2-after, 2e-8)
    close(row, "off", (1.2-after)/1e9, 2e-17)


# The natural first step would cross both events. Retrying at the earlier
# event must leave the other latch off. The 2 V common mode cancels.
ramp = """Vrail supply 0 1
Vbase base 0 2
Vgate gate 0 pwl(0 2 10u 3 20u 2)
.subckt pair in cp cn a b
.model vs SW(ron=1 roff=1Meg vt=.3 vh=.1)
.model cs CSW(ron=1 roff=1Meg it=.5m ih=.1m)
Wlate in b Vmonitor cs
Searly in a cp cn vs
Ictrl 0 sense pwl(0 0 10u 1m 20u 0)
Vmonitor sense 0 0
.ends
X1 supply gate base a b pair
Ra a 0 100
Rb b 0 100
.tran to=20u
.measure first v(a) rise=1 level=.5
.measure second v(b) rise=1 level=.5
.measure third v(b) fall=1 level=.5
.measure last v(a) fall=1 level=.5
.measure between v(b) at=5u
.measure q i(X1.Wlate) integral
"""
for limit in ("", " maxstep=117n"):
    row = run(ramp.replace("to=20u", "to=20u"+limit))
    for key, us in zip(("first", "second", "third", "last"), (4, 6, 16, 18)):
        close(row, key, us*1e-6, 1e-18)
        lo, hi = row["stats"]["sampling"][key][0]
        assert lo == hi, (key, lo, hi)
    close(row, "between", off, 1e-14)
    close(row, "q", (on+off)*1e-7, 1e-19)
    assert row["stats"]["rejected"] > 0

# Current through the source jumps because of the imposed C slope.
# A W control must observe the right limit even with a static switch load.
slope = """Vrail in 0 1
Vsense sense 0 pwl(0 0 1u -1 2u 0)
C1 sense 0 1n
Wmain in out Vsense pass
R1 out 0 100
.model pass csw (ron=1 roff=1Meg it=0 ih=.5m)
.tran to=2u
.measure start v(out) rise=1 level=.5
.measure stop v(out) fall=1 level=.5
.measure q i(Wmain) integral
"""
row = run(slope)
close(row, "start", 0, 0)
close(row, "stop", 1e-6, 0)
close(row, "q", (on+off)*1e-8, 1e-20)

# Neither the time of first closure nor the period is present in the input.
# Each mode approaches a different divider voltage with its own RC time.
osc = (here/"oscillator.cir").read_text()
hi, lo = 1e6/(1e6+1000), 500/(500+1000)
up = 1e-5*hi*math.log(hi/(hi-.7))
down = 1e-5*lo*math.log((.7-lo)/(.5-lo))
period = down + 1e-5*hi*math.log((hi-.5)/(hi-.7))
row = run(osc)
close(row, "ceiling", .7, 1e-11)
close(row, "floor", .5, 1e-11)
for key, want in (("first", up), ("release", up+down), ("fifth", up+4*period)):
    close(row, key, want, 5e-6*want)
close(row, "source", -read(row, "sink")-read(row, "stored"), 5e-13)

# With the storage removed the same feedback loop has no valid DC state.
bad = osc.split(".tran")[0] + ".op\n"
run(bad.replace(" ic=0", ""), error="E_SWITCH")
run(dc.replace("vh=0.1", "vh=-0.1"), error="E_RANGE")
run(dc.replace("ron=1", "ron=0"), error="E_RANGE")
run(ramp.replace("Vmonitor cs", "Missing cs"), error="E_CONTROL")
run(ramp.replace("Vmonitor cs", "Vmonitor vs"), error="E_MODEL")

# Smooth VSWITCH has no history. Check both endpoint orientations and
# the full AC law, including the sign of the control derivative.
smooth = """Vd d 0 1
Vctrl c 0 .5 ac 1
S1 d 0 c 0 p
.model p VSWITCH(ron=1 roff=1e8 von=1 voff=0)
.op
.measure draw i(Vd)
.measure amps i(S1)
"""
for reverse in (False, True):
    net = smooth.replace("von=1 voff=0", "von=0 voff=1") if reverse else smooth
    for v in (-1, 0, .125, .25, .5, .75, .875, 1, 1.5):
        answer = run(net.replace(".5 ac 1", f"{v} ac 1"))
        t = max(0, min(1, 1-v if reverse else v))
        h = 3*t*t-2*t**3
        expected = 10**(-8*(1-h))
        close(answer, "amps", expected, 1e-13*expected)
        close(answer, "draw", -expected, 1e-13*expected)
    small = net.replace(".op", ".ac freq=1k").replace("i(S1)", "i(S1) real").replace("i(Vd)", "i(Vd) real")
    for output_drive in (0, .75):
        ac = run(small.replace("Vd d 0 1", f"Vd d 0 1 ac {output_drive}"))
        gm = (-1 if reverse else 1)*1.5*math.log(1e8)*1e-4
        close(ac, "amps", gm + output_drive*1e-4, 1e-14)
        close(ac, "draw", -gm - output_drive*1e-4, 1e-14)
    delta = 1e-6
    plus, minus = (run(net.replace(".5 ac 1", f"{v} ac 1")) for v in (.5+delta, .5-delta))
    fd = (read(plus, "draw")-read(minus, "draw"))/(2*delta)
    close(run(small), "draw", fd, 1e-11)
drive = smooth.replace(".5 ac 1", "pwl(0 0 1u 1)").replace(".op", ".tran to=1u rtol=1e-5 atol=1e-9")
midpoint = run(drive.replace("i(S1)", "i(S1) at=.5u").replace("i(Vd)", "i(Vd) at=.5u"))
close(midpoint, "amps", 1e-4, 1e-9)
close(midpoint, "draw", -1e-4, 1e-9)
run(smooth.replace("von=1", "von=0"), error="E_RANGE")
run(smooth.replace("0 c 0 p", "0 c 0 p on"), error="E_IC")

# A 450 ps pulse hiding inside a 1 us sine. A second drive moves the
# control peak away from both source extrema. Locate its two roots by
# bisection on either side of the analytically stationary phase.
def grazing(secondary, margin, maxstep):
    c = (1-math.sqrt(3))/2 if secondary else 0
    theta = math.acos(c)
    def sense(angle):
        return math.sin(angle)-secondary*math.sin(2*angle)
    level = sense(theta)-margin
    case = f"""Vrail in 0 1
Vgate gate 0 sin(0 1 1Meg)
Vbase base 0 sin(0 {secondary} 2Meg)
S1 in out gate base pass
Rload out 0 100
.model pass sw(ron=1 roff=1Meg vt={level})
.tran to=1u rtol=1e-4 atol=1e-6 maxstep={maxstep}
.measure closed v(out) rise=1 level=.5
.measure opened v(out) fall=1 level=.5
.measure q i(S1) integral
"""
    row = run(case, incomplete=margin <= 0)
    if margin <= 0:
        for key in ("closed", "opened"):
            assert row["results"][key]["status"] == "no_crossing_in_window", row
        close(row, "q", 1e-8*off, 1e-21)
        return
    def crossing(outside):
        inside = theta
        for _ in range(65):
            trial = (inside+outside)/2
            if sense(trial) > level:
                inside = trial
            else:
                outside = trial
        return inside/(2*math.pi*1e6)
    rise, fall = crossing(0), crossing(math.pi)
    close(row, "closed", rise, 1e-17)
    close(row, "opened", fall, 1e-17)
    close(row, "q", 1e-8*off+(fall-rise)*(on-off)/100, 2e-19)


grazing(0, 1e-6, "1u")
grazing(0, 0, "1u")
grazing(.25, 1e-10, "1.377n")
grazing(.25, -1e-10, "1.377n")

# A reverse-biased M=0 depletion junction acts as a known 1 nF capacitor.
# With a series contact, its private Vj holds while its pad can jump.
diode = """D1 a 0 m
.model m d(is=1e-26 cjo=1n m=0 rs={rs})
.tran to=2u
.measure start v(a) at=0
.measure finish v(a) at=2u
"""
for series in [0, 100]:
    load = diode.format(rs=series)
    rc = 1e-9*(1000+series)
    ratio = 1000/(1000+series)
    released = run("R a 0 1k\n.ic v(a)=-.5\n"+load)
    close(released, "start", -.5*ratio, 1e-11)
    close(released, "finish", -.5*ratio*math.exp(-2e-6/rc), 2e-6)
    drive = "Bstep p 0 V={if(time>1u,-.5,0)}\nR p a 1k\n"
    close(run(drive+load), "finish", -.5*(1-ratio*math.exp(-1e-6/rc)), 2e-6)
    if not series:
        # Redundant instantaneous constraints, additive capacitance.
        close(run(drive+"Cextra a 0 1n\n"+load), "finish", -.5*(1-math.exp(-.5)), 2e-6)
    relay = """Vdd p 0 -.5
Vg g 0 pwl(0 0 2u 1)
S1 p a g 0 contact
.model contact SW(ron=1k roff=1e12 vt=.5)
R a 0 1k
"""
    # The on-state Thevenin equivalent is -.25 V in series with 500 ohms.
    target = -.25*(1-500/(500+series)*math.exp(-1000/(500+series)))
    close(run(relay+load), "finish", target, 2e-6)

# A current step changes the pad voltage by RS*delta I. Transit charge
# TT*J stays fixed, then decays with TT*dJ/dt + J = -1 mA.
recovery = run("""B1 0 a I={if(time>1n,-1m,1m)}
D1 a 0 d
.model d d (is=1p tt=5n rs=2)
.tran to=3n maxstep=5p atol=1e-9 rtol=1e-7
.measure v v(a) at=3n
.measure j i(D1) at=2n
""")
vt = 1.380649e-23*300.15/1.602176634e-19
close(recovery, "v", vt*math.log1p((.002*math.exp(-.4)-.001)/1e-12)-.002, 1e-7)
close(recovery, "j", -.001, 1e-13)

# Compare the ideal step against an independent 1 ps ramp, including
# nonreciprocal transfer charge and depletion in a floating gate circuit.
for device in ("Q1 c a 0 m\nR2 c 0 100\n.model m npn(cje=1n cjc=.1n tf=1n)",
               "J1 0 a 0 m\n.model m njf(cgs=.5n cgd=.5n)"):
    body = device+"\nR1 p a 1k\n.tran to=2u\n.measure finish v(a) at=2u\n"
    ramp = run("V1 p 0 pwl(0 0 1u 0 1.000001u -.5)\n"+body)
    close(run("B1 p 0 v={if(time>1u,-.5,0)}\n"+body), "finish", read(ramp,"finish"), 3e-6)

# Unspecified initial charge and impossible ideal impulses remain invalid.
run("R a 0 1k\n"+diode.format(rs=0).replace(".tran",".tran init=given"),error="E_IC")
step = run("Bstep a 0 V={if(time>1u,-.5,0)}\n"+diode.format(rs=0), error="E_SWITCH")
assert all(term in step["error"]["message"] for term in ("Bstep", "-500 mV", "impulse")), step


# At the first closure, 100 S times the rounding error on a 12 V rail
# used to defeat the event KCL check in the presence of series diodes.
# From 15 to 285 ns the switch drives a nearly ideal series-L, shunt-RC
# step. The tiny precharge and diode leakage are below the 0.2 µA budget.
synchronous = (here / "synchronous.cir").read_text()
buck = run(synchronous.replace(".end", ".measure rising i(Lcoil) at=250n"))
damping = (1 + .01)/(2*10e-6)
omega = math.sqrt(1.01/1e-10 - damping**2)
dt = 235e-9
coil = 12/1.01 * (1 - math.exp(-damping*dt) *
                  (math.cos(omega*dt) - damping/omega*math.sin(omega*dt)))
close(buck, "rising", coil, 2e-7)
# The winding integral itself can use endpoint currents. The two legs
# separately still measure the switching waveform by quadrature.
close(buck, "flux", read(buck, "switch_area") - read(buck, "load_area"), 1e-12)
close(buck, "feed", read(buck, "load") + 10e-6*(read(buck, "out") - read(buck, "start")), 1e-12)

# The two phases leave both ends of Cfly isolated except for 1 GΩ
# leakage paths. The 10 µs stop is one binary64 tick after a pulse edge.
# bench/power/survey.py propagates the independent two-state solution.
doubler = (here / "doubler.cir").read_text()
for deck in (doubler, doubler.replace("Cfly a b", "Cfly b a")):
    pump = run(deck)
    close(pump, "out", 3.897025626262333, 3e-6)
    close(pump, "fly", .5990987400939554, 3e-6)
    close(pump, "feed", read(pump, "load") + read(pump, "cap"), 2e-11)

# Finite contacts and nonlinear charge. The winding current remains
# observable even when the two junction currents are internal. Reverse
# the supply and both diodes to exercise the opposite contact sign.
synchronous = synchronous.replace("tt=0 cj=0 stop=3u", "tt=10n cj=100p stop=290n")
watched = run(synchronous.replace(".end", """.measure return i(Vrail) at=288n
.measure high i(D1) at=288n
.measure low i(D2) at=288n"""))
assert read(watched, "high") < 0 < read(watched, "low")
close(watched, "return", read(watched, "high"), 2e-8)
limited = synchronous.replace(".tran ", ".tran maxsteps=18000 ")
reverse = (limited.replace("rail 0 12", "rail 0 -12").replace("D1 sw rail", "D1 rail sw")
           .replace("D2 0 sw", "D2 sw 0"))
for sign, deck in ((1, limited), (-1, reverse)):
    unobserved = run(deck)
    close(unobserved, "out", sign*read(watched, "out"), 2e-9)
    close(unobserved, "ifinal", sign*read(watched, "ifinal"), 2e-7)

# The diode's stored charge rings with the winding after the first
# current zero. Estimate the output independently by integrating KCL on
# a refined run which explicitly measures the winding and switch node.
ringing = """.model d1 d is=1e-14 n=1.05 rs=1 cjo=1p tt=2n
.model sw1 sw vt=.5 vh=.05 ron=.5 roff=1meg
Vbus bus 0 12
Vgate gate 0 pulse(1 0 250n 20n 20n 8u 10u)
S1 bus sw gate 0 sw1
D1 0 sw d1
L1 sw out 50u
Cout out 0 22u
Rload out 0 10
.tran to=6u method=sdirk2
.measure vo v(out) at=6u
"""
output = run(ringing.replace(".tran ", ".tran maxsteps=40000 "))
resolved = run(ringing.replace(".tran ", ".tran rtol=1e-6 ") + """.measure current i(L1) integral
.measure load v(out) integral
.measure swing v(sw) max
""")
assert read(resolved, "swing") > 30, resolved
initial = 12*10/10.5
expected = initial + (read(resolved, "current") - read(resolved, "load")/10)/22e-6
close(resolved, "vo", expected, 1e-6)
close(output, "vo", expected, 1e-6)

# An internal current source moves charge between the plates but
# contributes nothing to their summed KCL. Leakage changes 0.999 V
# by less than 0.1 nV in 10 µs. The two return resistances set the
# common voltage even though both currents are below 1 pA.
for pins in ("x y", "y x"):
    plate = run(f"""I1 y x pwl(0 0 20n .01)
R1 x 0 1G
R2 y 0 1T
Cfly {pins} 100n
.tran to=10u
.measure x v(x) at=10u
.measure y v(y) at=10u
""")
    close(plate, "x", .999/1001, 1e-9)
    close(plate, "y", -.999*1000/1001, 1e-9)

# At turn-on, the contact, diode and 1 kΩ resistor carry the arriving
# current. Their drops remain fixed. The two winding voltages divide
# the source change 1:2 even though the middle network has no reference
# while the winding currents are held.
floating = """Vrail in 0 1
Vg g 0 pulse(0 1 0 2u 1u 20u 40u)
S1 in a g 0 pass
.model pass SW(ron=1 roff=1Meg vt=0.5 vh=0)
Lk a m 1m
D1 m n j
.model j d(is=1p rs=2 cjo=1p tt=1n)
Vprobe n r 0
R1 r u 1k
Lp u 0 2m
.tran to=1.001u
.measure t0 v(u) at=1u
.measure pre v(a) at=1u
.measure launch v(u) at=1.000000001u
.measure vup v(m) at=1.000000001u
.measure current i(Lp) at=0
.measure mid v(m) at=1u
.measure i1 i(Lk) at=1.001u
.measure i2 i(Lp) at=1.001u
"""
for method in ("bdf", "sdirk2", "trap"):
    for probe in (True, False):
        deck = floating if probe else floating.replace("Vprobe n r 0\nR1 r", "R1 n")
        row = run(deck.replace(".tran ", f".tran method={method} "))
        rise = (1 - read(row, "current") - read(row, "pre")) * 2/3
        close(row, "t0", 0, 1e-10)
        close(row, "launch", rise, 1e-8)
        close(row, "vup", read(row, "mid") + rise, 1e-8)
        close(row, "i1", read(row, "i2"), 1e-13)

# At opening, both 1 Meg contacts leave a 0.5 V Thevenin drive.
# During L/R = 20 ps, even 1 uA changes the 10 uF drop by only 2 pV.
# The diode loads an ideal gate, forcing Newton without changing the tank.
tank = """V1 in 0 1
Vg g 0 pwl(0 1 2n 0)
S1 in p g 0 pass
.model pass SW(ron=1 roff=1Meg vt=0.5 vh=0)
R1 p 0 1Meg
C1 {pins} 10u
L1 r 0 10u
D1 0 g d1
.model d1 D(is=1e-14 rs=1 cjo=1p tt=1n)
.tran to=1.02n method={method}
.measure p v(p) at=1.02n
.measure r v(r) at=1.02n
.measure i i(L1) at=1.02n
"""
precharge = 1e6/(1e6+1)
initial = .5-precharge
for method in ("bdf", "trap", "sdirk2"):
    for pins in ("p r", "r p"):
        row = run(tank.format(pins=pins, method=method))
        close(row, "r", initial/math.e, 1e-5)
        close(row, "p", precharge+initial/math.e, 1e-5)
        close(row, "i", initial*(1-1/math.e)/5e5, 2e-11)

# Two equal switches release a charged plate pair into equal 1 GΩ
# returns. Check the common voltage as well as the differential charge.
# With s = elapsed ramp fraction and w = 1 - (Va-Vb)/.6, the ramp
# obeys w' + (1-s+leak) w = leak. Dropping exp(-leak*u) in its
# final integral costs at most leak²/2 in w.
release = """Vclock gate 0 pulse(1 0 10n .2n .2n 40n 60n)
Vrail rail 0 .6
Cs {pins} 1p
Ra a 0 1G
Rb b 0 1G
Bsample a rail I=(v(a)-v(rail))*.01*v(gate)
Breset b 0 I=v(b)*.01*v(gate)
.tran to=11n method={method}
.measure ap v(a) at=10.2n
.measure bp v(b) at=10.2n
.measure a v(a) at=11n
.measure b v(b) at=11n
"""
leak = 1e-7
loss = (leak/(1+leak)*math.exp(-.5-leak)
        + leak*math.sqrt(math.pi/2)*math.erf(math.sqrt(.5)))
plate = .3*(1-loss)
held = plate * math.exp(-.8e-9/.002)
for method in ("bdf", "trap", "sdirk2"):
    for pins in ("a b", "b a"):
        row = run(release.format(pins=pins, method=method))
        close(row, "ap", plate, 1e-9)
        close(row, "bp", -plate, 1e-9)
        close(row, "a", held, 1e-9)
        close(row, "b", -held, 1e-9)

# At turn-on the secondary current is zero, hence its voltage is
# zero too. The primary presents Lp*(1-k^2) to the series divider.
# This fixes the junction voltage even though both currents are held.
series = """Vrail in 0 1
Vg g 0 pulse(0 1 0 2u 1u 20u 40u)
S1 in a g 0 pass
.model pass SW(ron=1 roff=1Meg vt=0.5 vh=0)
Lk a m 1m
Lp m 0 2m
Ls s 0 2m
K1 Lp Ls .5
Rload s 0 1
.tran to=1.001u
.measure peak max v(m)
"""
for ends in ("m 0", "0 m"):
    close(run(series.replace("Lp m 0", "Lp "+ends)), "peak", (1-1e-6)*1.5/2.5, 1e-12)

# With both gates off and no channel capacitance, inductive current
# initially flows backwards through Mn. At extinction both channels
# cut off, requiring zero current and hence zero winding voltage.
dead = """.model nf nmos (level=1 vto=.5 kp=200u lambda=.02)
.model pf pmos (level=1 vto=-.5 kp=100u lambda=.02)
Va a 0 3
Vb b 0 1.5
Voff g 0 pwl(0 0 1n 3)
Mp sw g a a pf w=200u l=1u
Mn sw 0 0 0 nf w=100u l=1u
L1 sw b 2u
.tran to=200n method={method}
.measure vhold v(sw) at=200n
.measure final i(L1) at=200n
"""
for method in ("bdf", "trap"):
    row = run(dead.format(method=method))
    close(row, "vhold", 1.5, 1e-10)
    close(row, "final", 0., 1e-15)

# Interrupt the load current, then reclose one stack with only microvolts
# of common-mode movement. Summed KCL requires b1n + b2n = 0 regardless
# of the individual bridge currents. Recheck the bus after the excursion.
cases = here.parent / "quetta" / "cases"
stack = next(cases.glob("05_*.cir")).read_text().split(".tran")[0]
stack = stack.replace("ron=0.1", "ron=0.2").replace("10Meg", "100Meg") + """
.tran to=6u
.measure ib i(Lload) at=5.1u
.measure first v(b1n) at=5.1u
.measure other v(b2n) at=5.1u
.measure bus v(b1p,b1n) at=5.1u
.end
"""
for method in ("bdf", "trap", "sdirk2"):
    row = run(stack, "run", "--json", overrides=(f"tran.method={method}",))
    close(row, "bus", 24, 1e-10)
    close(row, "first", -read(row, "other"), 1e-10)
    close(row, "ib", 23.8847e-6, 1e-9)

# One transistor-equivalent switch conducts into another open switch.
# The second stage must still account for the weak common return.
buck = next(cases.glob("04_*.cir")).read_text()
close(run(buck, "run", "--json", overrides=("tran.method=sdirk2",)), "vo", .647235770146, 1e-5)

# A high-side gate follows its source, but its Vgs is imposed by a
# signal chain with no electrical feedback. At 1 us the conducting
# channel is still fully enhanced. Solve its triode law against 0.2 ohm.
bridge = (here / "prescribed.cir").read_text()
row = run(bridge, "--profile")
k = 5 * 1e-3 / 1e-6
vds = 48 / (1 + 2*k + math.sqrt((1 + 2*k)**2 - 4*.1*k*24))
close(row, "before", (24-vds)/.2, 1e-7)
assert row["stats"]["steps"] < 6000, row
assert row["stats"]["profile"]["accepted"]["feedback"] == 0, row
# Measure both sides of the filter after commutation. All internal
# capacitor and resistor currents cancel in the cut, down to its leak.
detail = run(bridge, "--ask", "left find i(L1) at=5u", "--ask", "neutral find v(n) at=5u")
close(detail, "left", read(detail, "after") + read(detail, "neutral")/1e5, 1e-10)
close(detail, "after", read(row, "after"), 1e-7)
# Even a weak explicit dependence on a channel voltage must restore
# the regeneration check. The bias change here is negligible.
loop = run(bridge.replace("v=.5+", "v=.5+1e-13*v(sw)+"), "--profile")
assert loop["stats"]["profile"]["accepted"]["feedback"] > 0, loop
close(loop, "after", read(row, "after"), 1e-7)

# Two full bridges share an ideal turns ratio and have 1/8 cycle phase
# shift. The trap test exercises the private series-contact equations.
# On cycle four the nominal 60 us source corners are one double apart.
dab = """.model relay sw(vt=2.5 vh=0 ron=.01 roff=1Meg)
.model free d(rs=.01 is=1p)
Lleak pa m 25u
Lp m pb 20m
Ls sa sb 20m
Kps Lp Ls .999999
Rref sb 0 100Meg
.tran to=80u maxstep=100n
.measure source avg i(Vp) from=60u to=80u
.measure load avg i(Vs) from=60u to=80u
"""
for side, phase in (("p", 0), ("s", 2.5)):
    dab += f"V{side} {side} 0 100\n"
    for leg, shift in (("a", 0), ("b", 10)):
        mid = side + leg
        dab += f"Vg{mid} g{mid} 0 pulse(0 5 {phase+shift}u 20n 20n 9.96u 20u)\n"
        opposite = side + ("b" if leg == "a" else "a")
        dab += f"S{mid}h {side} {mid} g{mid} 0 relay\nD{mid}h {mid} {side} free\n"
        dab += f"S{mid}l {mid} 0 g{opposite} 0 relay\nD{mid}l 0 {mid} free\n"

# A 200 V difference across 25 uH for 2.5 us swings the current by
# 20 A. During the 7.5 us plateau it delivers 10 A in the lossless limit.
ideal = (200 * 2.5e-6 / 25e-6) / 2 * .75
for method in ("bdf", "trap", "sdirk2"):
    row = run(dab, overrides=(f"tran.method={method}", "tran.maxsteps=30000"))
    close(row, "load", ideal, .1)
    # The DC offset is still decaying, so energy can leave the windings.
    close(row, "source", -read(row, "load"), .05)
    if method == "bdf":
        reference = read(row, "load")
    else:
        close(row, "load", reference, .0001)

# A 1 nS neutral shunt carries roughly -0.1 uA between two 20 A
# windings. The current residual of a rounded sample can move n by
# microvolts, even when both stage increments are accurate.
neutral = """Vrail rail 0 12
Vneg neg 0 -11
Vtri tri 0 pulse(-1 1 0 25u 25u 0 50u)
Va ref 0 sin(0 .8 1k)
Bg g 0 V=v(ref)-v(tri)
.model sw SW(Vt=.05 Vh=.01 Ron=.1 Roff=11)
S1 rail a g 0 sw
Rb neg b 1
La a n 1.6m
Lb b n 1.6m
Rn n 0 1G
.tran to=20u maxstep=5u maxsteps=2000
.measure trip v(a) fall=1 level=0
.measure vn v(n) at=20u
.measure ia i(La) at=20u
.measure ib i(Lb) at=20u
"""
# On falling through 40 mV the series resistance goes from 1.1 to
# 12 ohms. Neglecting the tiny shunt gives the series RL solution.
trip = 12e-6
for _ in range(16):
    trip = (.96 + .8*math.sin(2*math.pi*1e3*trip))/8e4
current = 23/12 + (23/1.1-23/12)*math.exp(-12*(20e-6-trip)/3.2e-3)
for extra in ("", ".model clamp D(Is=1p Rs=.02)\nD1 a rail clamp\n"):
    row = run(neutral + extra)
    close(row, "trip", trip, 1e-14)
    close(row, "ia", current, 2e-6)
    close(row, "vn", .5-5*current, 1e-5)
    close(row, "ib", 1e-9*read(row, "vn")-read(row, "ia"), 1e-12)


# At 1 as after cutoff Vov is 1 nV. The first term of L dI/dt
# is 10 uH * 500 A/V² * 1 nV * 1 V/ns * (1 + .01 * 12 V).
turn_on = """.model pass nmos level=1 kp=10 vto=1 lambda=.01
Vrail rail 0 12
{gate}
Mpass rail g x x pass w=50u l=1u
Lstore x z 10u
Cload z 0 10u
Rload z 0 6
.tran to=10n
.measure early v(x) at=1.000000001n
.measure final i(Lstore) at=10n
"""
for method in ("bdf", "trap"):
    for drive in ("Vg g x pulse(0 10 0 10n 10n 1u 2u)", "Vg x g pwl(0 0 10n -10)"):
        row = run(turn_on.format(gate=drive), overrides=(f"tran.method={method}",))
        close(row, "early", .00559958, 1e-7)
        # The remaining 9 ns sustain nearly 12 V across 10 uH.
        close(row, "final", 12 * 9e-9 / 10e-6, 1e-7)
    mirror = turn_on.replace("nmos", "pmos").replace("vto=1", "vto=-1").replace("0 12", "0 -12")
    row = run(mirror.format(gate="Vg g x pwl(0 0 10n -10)"), overrides=(f"tran.method={method}",))
    close(row, "early", -.00559958, 1e-7)
    # A real switching capacitance takes the initial channel current.
    stored = turn_on.format(gate="Vg x g pwl(0 0 10n -10)\nCx x 0 50p")
    row = run(stored, overrides=(f"tran.method={method}",))
    close(row, "early", 0, 1e-8)

# Yocto 52. Before the first edge, this parallel RLC has V(0)=1,
# I_L(0)=0. In one time constant the inductor draws at most 1 µA,
# perturbing exp(-1) by < 0.1 µV across the closed switch.
shunted = """Vgate g 0 pulse(1 0 2n 1n 1n 5n 10n)
S1 s 0 g 0 pass on
.model pass sw(ron=.1 roff=1Meg vt=.5 vh=0)
Csh 0 s 1n ic=-1
L1 s 0 100u ic=0
D1 0 s Dclamp
.model Dclamp d(is=1e-16 rs=.2)
.tran to=5n init=given
.measure drop v(s) at=100p
.measure after v(s) at=5n
"""
for circuit, method in ((shunted,"bdf"), (shunted.replace("rs=.2","rs=0"),"sdirk2")):
    row = run(circuit)
    assert row["stats"]["method"] == method
    close(row, "drop", 0.36787944117, 2e-6)
    # Opening at 2.5 ns allows the ~1 µA winding current to discharge
    # the 1 nF capacitor by another 2.5 µV beyond its −0.1 µV drop.
    close(row, "after", -2.6e-6, 1e-9)


# V8-09. The initialization problem at a switch event also applies
# to given storage. Only the test source can send current through the
# 1 Meg return. Internal currents are several amperes.
held = """L1 n p 100u ic=4
Rref n 0 1Meg
Ra p x .3
Rb x n 4.7
Cload p n 22u ic=8
D1 n p dmod
.model dmod d is=1e-12 n=1.05 rs=0.05
.tran to=1n init=given
.meas n v(n) at=0
.meas v v(p,n) at=1n
"""
for drive, expected in (("", 0), ("Isense 0 n 1n\n", 1e-3)):
    row = run(held + drive)
    close(row, "n", expected, 1e-11)
    # The initial slope is (4 A - 8 V / 5 ohm) / 22 uF. The winding
    # loses under 81 uA while the load gains under 22 uA in 1 ns.
    close(row, "v", 8 + (4 - 8/5)*1e-9/22e-6, 5e-9)


# V8-11. Slew both rails by 104 V in 100 ps. The differential drive
# remains 150 mV. The biased gate junction selects the short-step
# charge calculation but has no path to the winding currents.
series = """Vg g 0 5
Vrail rail 0 pwl(0 100 1n 100 1.1n -4)
Vother return 0 pwl(0 99.85 1n 99.85 1.1n -4.15)
Sdrive rail a g 0 sw
.model sw sw(ron=.05 roff=1Meg vt=2.5 vh=0)
L1 a x 20u
Rlink x y .004
L2 y return 2m
D1 0 g dmod
.model dmod d is=1e-12 n=1.05 rs=0.05 cjo=2n
.tran to=1.1n maxstep=1p
.meas i i(L1) at=1.1n
.meas x v(x) at=1.1n
.meas drop v(x,y) at=1.1n
"""
current = .15 / (.05 + .004)
split = series.replace("Rlink x y .004", "Rlink x m .003\nRtail y m .001")
# Add a differential ramp to the split link. Its volt-seconds change
# I by 3.71 nA. The ramp lasts less than 3e-9 of the RL time constant.
for circuit, extra in ((series, 0), (split.replace("-4.15", "-4.30"), .15)):
    final = current + extra*100e-12/(2*2.02e-3)
    slope = (.15 + extra - .054*final)/2.02e-3
    for method in ("sdirk2", "bdf", "trap"):
        row = run(circuit, overrides=(f"tran.method={method}",))
        close(row, "i", final, 1e-10)
        close(row, "x", -4 - .05*final - 20e-6*slope, 1e-10)
        close(row, "drop", .004*final, 1e-12)

# Yocto V8-03. The sum and difference of the two currents decay
# independently. Only the difference sees the switched return.
neutral = """Rin a 0 10m
L1 a n 10u ic=1
L2 n b 10u ic=.2
K1 L1 L2 .99
Rout b 0 10m
S1 n 0 g 0 shunt
.model shunt sw vt=.5 vh=0 ron=1m roff=1e12
Vg g 0 pwl(0 1 8u 0)
Rref n 0 1e12
.tran to=4.5u init=given rtol=1e-6 atol=1e-9
.measure apex v(n) max from=3.99u to=4.01u
.measure pulse v(n) integral from=4u to=4.01u
.measure mid v(n) at=4.0000000000001u
.measure i1 i(L1) at=4.05u
.measure i2 i(L2) at=4.05u
.measure tail v(n) at=4.05u
"""
# Zepto Z1-03 inserts 1 mΩ between the switch and ground. Reverse
# both the switch and the node order to exercise the other KCL row.
contact = "Rret m 0 1m\n"
offset = neutral.replace("S1 n 0", contact + "S1 n m")
reversed_path = contact + neutral.replace("S1 n 0", "S1 m n")
for circuit, resistance, series_r in ((neutral, 1e9, 0), (neutral, 1e12, 0),
                                      (offset, 1e12, .001), (reversed_path, 1e9, .001)):
    if series_r:
        circuit += ".measure contact v(m) at=4.0000000000001u\n"
    row = run(circuit.replace("1e12", str(resistance)))
    # Use the actual clock tick after checking the threshold location.
    edge = row["stats"]["extremum_at"]["apex"]
    assert abs(edge-4e-6) <= math.ulp(4e-6), row
    def shunt(r):
        return 1/(1/resistance + 1/(r+series_r))

    peak = .8 * shunt(resistance) * math.exp(-(.01+2*shunt(.001))*edge/1e-7)
    tau = 1e-7 / (.01+2*shunt(resistance))
    dt = 4.0000000000001e-6 - edge
    close(row, "apex", peak, 1e-6 * peak)
    area = peak * tau
    close(row, "pulse", area, 2e-6 * area)
    mid = peak * math.exp(-dt/tau)
    close(row, "mid", mid, 1e-6 * peak)
    if series_r:
        close(row, "contact", mid * series_r/(resistance+series_r), 1e-9)
    for label in ("i1", "i2"):
        close(row, label, .6 * math.exp(-.01*4.05e-6/19.9e-6), 1e-8)
    close(row, "tail", 0, 1e-9)
    assert row["stats"]["worst_backward_error"] <= 1e-10, row

# With 250 mΩ in the return, about 1 nA survives cancellation of
# two 0.6 A currents. This is invisible at the closed-shunt voltage
# floor. One pA in the held difference gives 0.5 V at the open node.
for series_r in (.2, .25):
    deck = offset.replace("Rret m 0 1m", f"Rret m 0 {series_r}")
    row = run(deck.replace("to=4.5u", "to=4.5u maxsteps=25000"))
    shunt_on = 1/(1e-12+1/(.001+series_r))
    peak = .4e12*math.exp(-(.01+2*shunt_on)*4e-6/1e-7)
    close(row, "apex", peak, 1.0)

# No representable arrival inside a refined tick.
row = run(neutral + ".measure release v(n) fall=1 level=1e11\n", incomplete=True)
assert row["results"]["release"]["status"] == "uncertain_crossing", row


# Zepto Z1-09. On a 200 V reverse-biased junction a 28 fV rounding
# step across 50 mΩ is 0.57 pA. Freeze the junction drop at the edge.
# Only the supply return and the diode's series resistor limit the
# initial displacement current. C changes by <2e-8 over the 3 µV swing.
blocked = """Vbus rail 0 200
Vgate g 0 pwl(0 0 2n 1)
.model relay sw(vt=.5 vh=0 ron=.03 roff=1Meg)
.model dmod d(is=1e-9 n=1.4 rs=.05 cjo=40p tt=30n)
D1 ret rail dmod
S1 ret 0 g 0 relay
R1 ret 0 .05
I1 0 ret 100u
.tran to=1.01n
.measure peak min i(D1) from=1n to=1.01n
.measure mid i(D1) at=1.000194n
.measure ret v(ret) at=1.01n
"""
r_on = 1/(1/.05+1/.03)
before = (100e-6+1e-9)/(1/.05+1e-6)
after = (100e-6+1e-9)*r_on
pulse = (after-before)/(.05+r_on)
tau = (.05+r_on)*40e-12/math.sqrt(201)
for method in ("sdirk2", "bdf", "trap"):
    row = run(blocked, overrides=(f"tran.method={method}",))
    close(row, "peak", pulse-1e-9, 3e-12)
    close(row, "mid", pulse*math.exp(-194e-15/tau)-1e-9, 3e-9)
    close(row, "ret", after, 1e-13)
