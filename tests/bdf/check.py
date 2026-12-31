"""Production BDF binding, accepted trajectory, regenerative and right-limit checks."""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

from edges import replay

EXE = Path(sys.argv[1] if len(sys.argv)>1 else "out/mirch").resolve()
ROOT = Path(__file__).resolve().parents[2]


def run(deck, *options, status="ok", method="bdf"):
    flags = [item for item in options if "=" not in str(item)]
    edits = [item for item in options if "=" in str(item)]
    trial = subprocess.run([EXE, *flags, "-", *edits], input=deck, text=True,
                           capture_output=True, timeout=15)
    row = json.loads(trial.stdout)
    if row["status"] != status or trial.returncode != int(status != "ok"):
        raise AssertionError((options, row.get("error", trial.stderr), deck, row))
    if status in ("invalid", "failed"):
        return row["error"]["code"]
    work = row["stats"]
    if work["method"] != method:
        raise AssertionError(work)
    if method == "bdf" and (not 0 <= work["scaled_residual"] <= 1 or
                            not 1 <= work["peak_order"] <= work["order_limit"] or
                            work["control"] != "projected"):
        raise AssertionError(work)
    return row


def check(row, key, expected, budget):
    actual = row["results"][key]["value"]
    if not abs(actual-expected) <= budget:
        raise AssertionError(f"{key} got {actual:.17g}, expected {expected:.17g} ± {budget}")


# E1 enforces b = 0.4 a. The alternating current of a forced
# capacitor has no path back to either voltage or to the G output.
# KCL gives y = b - 0.2 (a-b) regardless of the shunt capacitance.
prescribed = """V1 a 0 sin(.8 1.5 20Meg)
E1 b 0 a 0 .4
G1 y 0 a b .2m
R1 y b 1k
C1 b 0 .5p
.tran to=100n rtol=1e-5 atol=1e-8 maxsteps=5000 method=trap
.measure out v(y) at=94n
"""
for stage in ("E1 b 0 a 0 .4", "E1 0 b 0 a .4"):
    row = run(prescribed.replace("E1 b 0 a 0 .4", stage), method="trap")
    check(row, "out", .28*(.8+1.5*math.sin(2*math.pi*20e6*94e-9)), 2e-6)


# A source-referenced MOS1 drives a coupled winding and a charged diode bridge.
def charged_bridge(method="auto", coupling=.99, snubber=False, reverse=False, rtol=1e-5, atol=1e-9,
                   modulation=0, pmos=False):
    driver = "Vgate p g pulse(0 -10" if reverse else "Vgate g p pulse(0 10"
    if pmos:
        driver = "Vgate g in pulse(0 -10"
    deck = f"""Vrail in 0 pulse(0 12 0 5n 5n 500n 1u)
{driver} 0 5n 5n 500n 1u)
.model pass {"pmos" if pmos else "nmos"} level=1 kp=.1 vto={-1 if pmos else 1} lambda={modulation}
Mdrive {"p g in in" if pmos else "in g p p"} pass w=100u l=1u
Lp p 0 10u
{"Rdamp p 0 1k" if snubber else ""}
Ls a b 10u
Klink Lp Ls {coupling}
.model rect d is=1e-14 rs=.1 n=1 cjo=20p tt=0
Dap a bus rect
Dbp b bus rect
Dan 0 a rect
Dbn 0 b rect
Cbus bus 0 10u
Rbus bus 0 10
.tran to=3u method={method} rtol={rtol} atol={atol}
.measure primary v(p) at=509n
.measure secondary v(a,b) at=509n
.measure winding i(Lp) at=509n
.measure first v(bus) at=1u
.measure last v(bus) at=3u
.end
"""
    row = run(deck, "tran.maxsteps=10000", method="trap" if method == "trap" else "bdf")
    if abs(coupling) == .7 and rtol == 1e-5 and method == "auto":
        assert row["stats"]["steps"] < 2200, row["stats"]
    values = {k: v["value"] for k, v in row["results"].items()}
    # On the falling ramp at 509 ns Vd=2.4 V and Vgs-Vto=1 V.
    # The weaker coupling keeps the switch in triode at this time.
    vp = values["primary"]
    vds = 2.4 - vp
    channel = values["winding"] + (vp / 1000 if snubber else 0)
    if abs(coupling) == .7:
        # The triode law gives the expected interpolated voltage in
        # volts. Here a 25 µV error in Vp changes I by over 200 µA.
        assert 0 < channel < 5 and abs(vp - (1.4 + math.sqrt(1 - channel/5))) < 4e-5, values
    elif coupling == .9:
        assert 0 < vds < 1 and abs(channel - 10*vds*(1 - vds/2)) < 2e-4, values
    else:
        assert vds > 1 and abs(channel - 5*(1 + modulation*vds)) < 2e-4, values
        if not snubber and not modulation:
            # i=beta*u^2/2, di/dt=beta*u*(-2 V/ns). Eliminate di_s/dt
            # from the two winding equations, keeping the signed M term.
            leakage = 10e-6 * (1 - coupling**2)
            assert abs(vp - coupling*values["secondary"] - leakage*(-2e10)) < .02, values
    return values["first"], values["last"]


reference = charged_bridge("bdf", rtol=1e-6)
assert .54 < reference[0] < .56 and 1.54 < reference[1] < 1.56, reference
for trial in (charged_bridge(), charged_bridge(reverse=True), charged_bridge("trap"),
              charged_bridge(atol=1e-10)):
    assert max(abs(a-b) for a,b in zip(trial, reference)) < 3e-5, (trial, reference)
for coupling in (.95, .9):
    auto = charged_bridge(coupling=coupling)
    trap = charged_bridge("trap", coupling=coupling)
    assert max(abs(a-b) for a,b in zip(auto, trap)) < 1e-5, (coupling, auto, trap)
charged_bridge(snubber=True)

# Interchanging the source and drain and reversing the gate drive and
# channel polarity preserves the current into the primary. Its voltage
# matters at finite lambda even on the saturation side of the knee.
for modulation in (0, 1e-6, .001):
    nmos = charged_bridge(coupling=.95, modulation=modulation)
    pmos = charged_bridge(coupling=.95, modulation=modulation, pmos=True)
    assert max(abs(a-b) for a,b in zip(nmos, pmos)) < 1e-6, (modulation, nmos, pmos)


# Reversing the secondary exchanges the two legs of the bridge.
# Keep a work bound as the reported one-tick loop had no end.
weak = charged_bridge(coupling=.7)
for trial in (charged_bridge(coupling=.7, rtol=1e-6), charged_bridge(coupling=-.7),
              charged_bridge("trap", coupling=-.7)):
    assert max(abs(a-b) for a,b in zip(trial, weak)) < 1e-6, (trial, weak)


# Active G-C states can amplify a sub-atol ramp. In ns and nV,
# x' = x + min(t,1). A single large implicit step can erase this seed.
growing = """V1 a 0 pwl(0 0 1n 1n)
R1 a b 1k
G1 0 x b 0 1m
G2 0 x x 0 1m
C1 x 0 1p
.tran to=20n maxstep=20n
.measure signal v(x) at=20n
"""
expected = ((math.e-1)*math.exp(19)-1)*1e-9
check(run(growing), "signal", expected, 3e-5)
check(run(growing, "tran.method=sdirk2", method="sdirk2"), "signal", expected, 3e-5)

# Two integrating amplifiers feed a continuously variable switch. Its
# closed control loop used to repeat a six-tick trap step at 5 ns.
# Include both feedback resistor currents in the DAC load.
for sign in (1, -1):
    adc = f"""Vsig in 0 {sign*.25}
Vclk clk 0 pulse(0 1 0 .5n .5n 4.5n 10n)
Rin in a 10k
Ra d a 10k
Ca a x 100p ic=0
Ex x 0 0 a 10k
Rmid x b 10k
Rb d b 5k
Cb b y 100p ic=0
Ey y 0 0 b 10k
Bcmp q 0 v=tanh(50*v(y))
Chold d 0 1p ic=0
Bswitch d q i=(v(d)-v(q))*(1n+.01*v(clk))
.tran to=10n init=given method=trap maxsteps=10000
.measure track v(d) at=5n
.measure decay v(d) at=9n
"""
    row = run(adc, method="trap")
    check(row, "track", sign*126.24079986e-6, 1e-9)
    check(row, "decay", sign*47.15902321e-6, 1e-9)


# A 1 ps output pole with positive feedback. The Thevenin voltage
# constraint carries no storage, even at the input slope reversal.
# Compare both forms to the scalar RC equation in the README.
for drive, pins in (("Bcmp raw 0 V=", "raw out"), ("Bcmp 0 out I=", "out 0")):
    row = run(f"""Vref ref 0 1.65
Vin in 0 pwl(0 0 10u 3.3 20u 0)
Rin in vp 10k
Rf out vp 100k
{drive}1.65+1.65*tanh((v(vp)-v(ref))*200)
Rout {pins} 1
Cout out 0 1p
.tran to=20u maxstep=50n rtol=1e-4 atol=1e-7 method=trap
.measure high v(out) at=10u
.measure up v(out) rise=1 level=1.65
.measure down v(out) fall=1 level=1.65
""", method="trap")
    check(row, "high", 3.3, 1e-8)
    check(row, "up", 5.4518936e-6, 2e-12)
    check(row, "down", 15.4518936e-6, 2e-12)


# All three series capacitors float. Their current sum must vanish
# even during limiting. Test the output floor and the accumulated
# phase independently of the accepted step count.
phase = """Eamp out 0 0 sense 35
Rclip out lim 100
Dpos lim 0 clip
Dneg 0 lim clip
.model clip d(is=1p n=1.5)
Ca lim a 1n
Ra a 0 10k
Cb a b 1n
Rb b 0 10k
Cc b sense 1n
Rc sense 0 10k
Istart 0 sense pwl(0 0 1u 100u 2u 0)
.tran to=1m maxstep=1u method=trap rtol=1e-4 atol=1e-7 maxsteps=20000
.measure fifth v(out) rise=5 level=0
.measure sixth v(out) rise=6 level=0
.measure floor v(out) min
"""
row = run(phase, method="trap")
check(row, "fifth", 699.738682e-6, 20e-9)
check(row, "sixth", 855.912714e-6, 20e-9)
check(row, "floor", -1.71984205, 1e-4)

# Unit capacitor with a buffered voltage law. For ref=t, substituting
# x=tanh(t^2) into x'=ctrl-x gives the exact departing trajectory.
buffered = """Vref ref 0 pwl(0 0 1 1)
Bamp ctrl 0 V=2*v(ref)*(1-v(x)*v(x))+tanh(v(ref)*v(ref))
Rout ctrl x 1
Cx x 0 1
.tran to=1 maxstep=.05
.measure final v(x) at=1
"""
for trial in (run(buffered), run(buffered.replace(" maxstep=.05", ""), method="sdirk2"),
              run(buffered, "tran.rtol=1e-4", method="sdirk2")):
    check(trial, "final", math.tanh(1), 2e-6)

# Charge follows tanh(phase) because the difference obeys d'=-d.
# Each pulse adds half a turn, the first ramp adds .05.
phase = """Vref ref 0 pulse(0 1 0 .1 .1 .4 1)
Bphi ph 0 V=idt(v(ref))
Bclk clk 0 V=tanh(v(ph))
Bcp 0 x I=(1-v(clk)*v(clk))*v(ref)+v(clk)-v(x)
Cx x 0 1 ic=0
.tran to=3 init=given
.measure final v(x) at=3
.measure early v(x) at=.1
"""
trial = run(phase)
check(trial, "early", math.tanh(.05), 2e-6)
check(trial, "final", math.tanh(1.5), 2e-6)
run(phase.replace("v(clk)-v(x)", "v(clk)-v(x)+.1*tanh(ddt(v(x)))"), method="sdirk2")

# Tiny differential over a 1 V common mode. d'=tanh(d), so sinh(d)
# grows exponentially. A per-node tolerance can hide the entire seed.
release = """Cx x 0 1 ic=1.0000000005
Cy y 0 1 ic=.9999999995
Bx 0 x I=.5*tanh(v(x)-v(y))
By 0 y I=-.5*tanh(v(x)-v(y))
.tran to=20 init=given
.measure diff v(x,y) at=20
"""
seed = 1.0000000005 - .9999999995
check(run(release), "diff", math.asinh(math.sinh(seed)*math.exp(20)), 5e-5)

# Quasistatic conduction. Clamp Vbc=0, including at the sine maximum.
junction = """Vb b 0 sin(.55 .05 10k)
Vc b c 0
Q1 c b 0 qn
.model qn npn(is=1f bf=100)
.tran to=200u maxsteps=500
.measure ic i(Vc) max
"""
thermal = 300.15*1.38064852e-23/1.6021766208e-19
check(run(junction), "ic", 1e-15*math.expm1(.6/thermal), 1e-10)

# A current-driven inductor with finite shunt resistance has a real
# transient, even when the shunt carries very little of the AC load.
# Check v(t) at one L/R as well as the late AC amplitude.
for load in ("R1 out 0 100k", "R1 out 0 200k\nR2 out 0 200k", "G2 out 0 out 0 10u"):
    rl = f"""V1 in 0 sin(0 1 100k)
G1 0 out in 0 10m
L1 out 0 1m
{load}
.tran to=50u maxsteps=20000
.measure early v(out) at=10n
.measure swing pp v(out) from=30u to=50u
"""
    w = math.tau*1e5
    z = w*1e-8
    scale = .01*w*1e-3
    rc = run(rl)
    check(rc, "early", scale*(math.cos(z)+z*math.sin(z)-math.exp(-1))/(1+z*z), 1e-4)
    check(rc, "swing", 2*scale/math.hypot(1,z), 1e-4)
    # Do not mistake a current cutset for a dissipative path.
    run(rl.replace(load,"").replace("maxsteps=20000",""), method="sdirk2")

# Rectifier with transit time storage and a smooth sine source.
replay("bridge", EXE)

# A filtered bridge used to take over 90,000 SDIRK2 steps by 100 us.
# Check both sides of the output LC independently of rectifier ripple.
for count, rs, cjo, flags in [(3, ".2", "5p", ()), (4, "0", "1n", ()),
                              (3, ".2", "5p", ("tran.rtol=1e-7", "tran.atol=1e-10")),
                              (3, "0", "5p", ("tran.rtol=1e-6", "tran.atol=1e-10"))]:
    bridge = f".model j d is=1p rs={rs} cjo={cjo}\n"
    for i in range(count):
        bridge += f"""V{i} a{i} 0 sin(0 20 1k 0 0 {360*i/count})
R{i} a{i} p{i} .2
Dp{i} p{i} bus j
Dn{i} lo p{i} j
"""
    bridge += """Rref lo 0 1Meg
Lf bus out 2m
Cf out lo 47u
Rl out lo 50
.tran to=1m maxstep=15u maxsteps=20000
.measure stop v(out,lo) at=1m
.measure start v(out,lo) at=0
.measure feed i(Lf) integral
.measure load i(Rl) integral
.measure first i(Lf) at=0
.measure last i(Lf) at=1m
.measure bus_area v(bus) integral
.measure out_area v(out) integral
"""
    row = run(bridge, *flags)
    data = {key: value["value"] for key, value in row["results"].items()}
    check(row, "stop", data["start"] + (data["feed"]-data["load"])/47e-6, 1e-3)
    # Integrate the two legs separately to stay independent of L*di.
    check(row, "last", data["first"] + (data["bus_area"]-data["out_area"])/2e-3, 1e-3)
    assert 25 < data["stop"] < 35
    if not flags and count == 3:
        # Splitting the resistive leads and reversing each source leaves
        # both the filter voltage and winding current unchanged.
        split = bridge.split(".tran")[0]
        for j in range(count):
            split = split.replace(f"a{j} p{j} .2", f"p{j} t{j} .125\nRx{j} t{j} a{j} .075")
            split = split.replace(f"a{j} 0 sin(0 20", f"0 a{j} sin(0 -20")
        split += """.tran to=125u maxstep=15u maxsteps=20000
.measure vo v(out,lo) at=125u
.measure il i(Lf) at=125u
"""
        forced = run(split, "tran.method=sdirk2", method="sdirk2")
        check(forced, "vo", 32.596791, 2e-5)
        check(forced, "il", .53643468, 2e-6)
    if not flags:
        short = bridge.split(".tran")[0] + ".tran to=1u\n.measure vo v(out,lo) at=1u\n"
        # With zero contact resistance the local drop must preserve
        # sub-ulp plate motion in SDIRK2 as well.
        early = run(short, "tran.method=sdirk2", method="sdirk2")
        check(early, "vo", run(short)["results"]["vo"]["value"], 5e-5)
        run(short, "tran.rtol=1e-3", method="sdirk2")


# Parallel storage around an ideal source needs the exact slope, even
# with a returned diode elsewhere. A current-driven winding cut needs
# it too. Do not use an endpoint current difference on either network.
sine = """.model s d is=1e-16 rs=1 cjo=2p
Vdrive vin 0 sin(0 1 1meg)
R1 vin a 100
D1 a 0 s
L1 a b 1u
R2 b 0 100
.tran to=1u
.measure va v(a) at=1u
"""
for method in ("bdf", "trap"):
    args = [f"tran.method={method}"]
    row = run(sine, *args, method=method)
    # With an independent resistive path, no extra vanishing-step
    # solves should be needed on every accepted step.
    assert row["stats"]["factors"] < 3*row["stats"]["steps"], row["stats"]
    cap = "Cp vin 0 100p\n.measure input i(Vdrive) at=1u\n"
    row = run(cap+sine, *args, method=method)
    check(row, "input", row["results"]["va"]["value"]/100 - 2*math.pi*1e6*100e-12, 2e-9)
    cut = "Ik 0 k sin(0 1m 1meg)\nLk k a 1u\n.measure vl v(k,a) at=1u\n"
    row = run(cut+sine, *args, method=method)
    check(row, "vl", 2*math.pi*1e6*1e-3*1e-6, 2e-8)


# The balanced Y primary drives a closed delta. Phase a starts with zero
# current on both sides. Integrate the source and line drops separately
# from the winding probes to check both mutual fluxes and their signs.
delta = ".model j d is=1e-14 n=1.05 rs=.2 cjo=2p tt=5n\n"
for angle, pin, other in [(0, "a", "b"), (120, "b", "c"), (240, "c", "a")]:
    delta += f"""V{pin} p{pin} 0 sin(0 20 10k 0 0 {angle})
R{pin} p{pin} w{pin} .5
Lp{pin} w{pin} 0 2m
Ls{pin} {pin} r{pin} 1m
Rs{pin} r{pin} {other} .1
K{pin} Lp{pin} Ls{pin} .98
Dp{pin} {pin} bus j
Dn{pin} 0 {pin} j
"""
delta += """Rref a 0 1Meg
Lo bus out 200u
Co out 0 47u
Rl out 0 10
.tran to=5u
.measure vp v(pa) integral
.measure vs v(a,b) integral
.measure qp i(Lpa) integral
.measure qs i(Lsa) integral
.measure ip i(Lpa) at=5u
.measure is i(Lsa) at=5u
.measure feed i(Lo) integral
.measure load v(out) integral
.measure vo v(out) at=5u
"""
for method, steps in (("bdf", 6000), ("trap", 10000), ("sdirk2", 14000)):
    edits = [] if method == "bdf" else [f"tran.method={method}"]
    row = run(delta, f"tran.maxsteps={steps}", *edits, method=method)
    r = {key: result["value"] for key, result in row["results"].items()}
    mutual = .98*math.sqrt(2e-3*1e-3)
    check(row, "vp", .5*r["qp"] + 2e-3*r["ip"] + mutual*r["is"], 2e-12)
    check(row, "vs", .1*r["qs"] + 1e-3*r["is"] + mutual*r["ip"], 2e-12)
    check(row, "feed", r["load"]/10 + 47e-6*r["vo"], 2e-13)
    check(row, "vo", .00052459454, 3e-9)
    check(row, "is", -.01400976, 1e-7)


# Reversing a centre-tapped secondary can commutate two uncharged
# junctions within one time tick. At 8 us the lower diode is off.
# Its current is -Is, while integrated KCL gives the load charge.
secondary = """.model j d(is=1p n=1.1 rs=.05)
Vsw sw 0 pulse(0 400 0 50n 50n 4.95u 10u)
Cr sw n1 22n
Lr n1 pri 35u
Lm pri 0 150u
La a 0 3.75u
Lb 0 b 3.75u
K1 Lm La .98
K2 Lm Lb .98
K3 La Lb .98
Da a out j
Db b out j
Co out 0 100u
Ro out 0 20
.tran to=8u maxstep=20n
.measure vo v(out) at=8u
.measure area v(out) integral
.measure qa i(La) integral
.measure qb i(Lb) integral
.measure off i(Lb) at=8u
"""
for method in ("bdf", "sdirk2"):
    row = run(secondary, f"tran.method={method}", method=method)
    r = {key: result["value"] for key, result in row["results"].items()}
    check(row, "off", -1e-12, 1e-18)
    check(row, "qb", r["qa"] + 100e-6*r["vo"] + r["area"]/20, 2e-9)
    check(row, "vo", 2.62591, 2e-5)


# A separate magnetizing branch saturates as the coupled windings
# feed a half-wave rectifier. Compare integrated primary KVL with
# each flux law and secondary charge with both paths into the load.
magnetizing = """Vline ac 0 sin(0 120 60)
Rfeed ac p 0.5
Rlead p m 0.01
Lm m 0 flux=.2*tanh(x/.6)+.002*x
Lp p 0 .5
Ls s 0 .005
K1 Lp Ls .995
.model j d(is=1n n=1.5 rs=.1 cjo=20p tt=20n)
Dload s out j
Co out 0 330u
Ro out 0 20
.tran to=3.4m maxstep=100u
.measure im i(Lm) at=3.4m
.measure ip i(Lp) at=3.4m
.measure is i(Ls) at=3.4m
.measure vo v(out) at=3.4m
.measure area v(out) integral
.measure qm i(Lm) integral
.measure qp i(Lp) integral
.measure qs i(Ls) integral
.end
"""
omega = 2*math.pi*60
applied = 120*(1-math.cos(omega*.0034))/omega
for method, steps in (("auto", 16000), ("trap", 50000), ("sdirk2", 55000)):
    row = run(magnetizing, f"tran.method={method}", f"tran.maxsteps={steps}",
              method="bdf" if method == "auto" else method)
    r = {key: result["value"] for key, result in row["results"].items()}
    primary = applied - .5*(r["qm"] + r["qp"])
    budget = 2e-7 if method == "trap" else 2e-8
    assert abs(primary - .5*r["ip"] - .995*.05*r["is"]) < budget, r
    assert abs(primary - .01*r["qm"] - .2*math.tanh(r["im"]/.6) - .002*r["im"]) < budget, r
    check(row, "qs", -330e-6*r["vo"] - r["area"]/20, 2e-8)
    check(row, "im", 12.932503, .0001)
    if method == "auto":
        # A grounded return and a full-rank inductance matrix make
        # repeated zero-step slope projections unnecessary.
        assert row["stats"]["factors"] < 2*row["stats"]["steps"], row

# Writing a constant inductance as a flux law must not cost a second
# trajectory of sub-nanosecond steps before the diode turns on.
core = "flux=.2*tanh(x/.6)+.002*x"
for law in (".3", "flux=.3*x", "l0=.3353333333333333 lsat=.002 isat=.6"):
    row = run(magnetizing.replace(core, law), "tran.maxsteps=16000")
    check(row, "im", 12.932503 if law.startswith("l0") else .75543521, 1e-5)


# A weak leakage mode rides on the sinusoid after the diode turns off.
# One full input cycle gives zero applied volt-seconds. Check the
# primary flux against its lead drop and charge into the parallel RC.
high_k = """Vin in 0 sin(0 20 100k)
Rp in p .2
Lp p 0 100u
Ls s 0 25u
K1 Lp Ls .9999
D1 s out j
.model j d(is=1u n=1.1 rs=.05 cjo=10p)
C1 out 0 10u
R1 out 0 20
.tran to=10u maxstep=100n
.measure ip i(Lp) at=10u
.measure is i(Ls) at=10u
.measure qp i(Lp) integral
.measure qs i(Ls) integral
.measure vo v(out) integral
.measure end v(out) at=10u
"""
base = run(high_k, "tran.maxsteps=8000")
r = {key: result["value"] for key, result in base["results"].items()}
check(base, "qp", -(100e-6*r["ip"]+.9999*50e-6*r["is"])/.2, 1e-9)
check(base, "qs", -10e-6*r["end"]-r["vo"]/20, 2e-10)
tight = run(high_k, "tran.atol=5e-10", "tran.rtol=5e-7")
check(tight, "end", r["end"], 4e-6)
check(tight, "is", r["is"], 1e-10)


# Keep a fast ringing voltage and current in view. With a reverse-biased
# diode, negligible lead loss and a 1 TΩ shunt, the secondary obeys
# x'' + w0²*x = k*sqrt(Ls/Lp)*w0²*sin(w*t). Its initial slope is zero.
ringing = """.model j d is=1e-18 rs=.2 cjo=1e-22
Vin in 0 sin(0 1 8Meg)
Rp in p 1m
Voff off 0 20
Lp p 0 2m
Ls s 0 1m
K1 Lp Ls .98
D1 s off j
R1 s 0 1T
C1 s 0 2p
.tran to=400n
.measure vo v(s) at=400n
.measure is i(Ls) at=400n
"""
w = 2*math.pi*8e6
w0 = 1/math.sqrt(39.6e-6*2e-12)
t = 400e-9
scale = .98/math.sqrt(2)/(1-(w/w0)**2)
v = scale*(math.sin(w*t) - w/w0*math.sin(w0*t))
i = -2e-12*scale*w*(math.cos(w*t) - math.cos(w0*t))
for method, volts, amps in (("bdf", 30e-6, 5e-9), ("trap", 230e-6, 75e-9),
                            ("sdirk2", 50e-6, 20e-9)):
    row = run(ringing, f"tran.method={method}", method=method)
    check(row, "vo", v, volts)
    check(row, "is", i, amps)


# A quarter of two ticks can round back to the accepted time. Give the
# last interior timestamp a chance on solve failures as on defect failures.
start = 1024.
tick = math.ulp(start)
stop = start + 4*tick
# The unique trajectory of C*y' = g*(2*x-1)*y from y=0 is y=0. At
# x=1 the final two-tick matrix is singular by design: alpha*C is
# 1/2+1/3 for variable-step BDF2 and 1 for trap. One-tick solves work.
for method, g in (("bdf", .5+1/3), ("trap", 1)):
    row = run(f"""V1 x 0 pwl(0 0 {start} 0 {stop} 1)
C1 y 0 {tick}
B1 0 y i={{{g}*v(y)*(2*v(x)-1)}}
.tran method={method} to={stop} maxstep={start}
.measure ramp v(x) at={start+3*tick}
.measure zero v(y) at={stop}
""", method=method)
    check(row, "ramp", .75, 1e-14)
    check(row, "zero", 0, 1e-14)

# Suppress conduction to isolate junction damping. A 4 V drive exhausts
# the SDIRK2 Newton budget in one step, while two 2 V steps converge.
for ticks in (2, 1):
    stop = start + ticks*tick
    deck = f"""V1 x 0 pwl(0 0 {start} 0 {stop} 4)
D1 x 0 diode
.model diode d is=1e-100
.tran method=sdirk2 to={stop} maxstep={start}
.measure mid v(x) at={start+tick}
.measure final v(x) at={stop}
"""
    if ticks == 1:
        assert run(deck, status="failed", method="sdirk2") == "E_NEWTON"
    else:
        row = run(deck, method="sdirk2")
        check(row, "mid", 2, 1e-14)
        check(row, "final", 4, 1e-14)


# A current cutset determines V = dΦ/di times the prescribed ramp
# slope at each endpoint. At reversal a flux divided difference gives
# a step-average voltage and can force the next defect down to one tick.
for method in ("bdf", "trap"):
    winding = run("""Iforce 0 a pwl(0 0 1u .1 2u -.1)
L1 a 0 l0=2u isat=.1
.tran to=2u maxstep=1n maxsteps=5000
.measure rising v(a) at=.5u
.measure falling v(a) at=1.25u
.measure flux v(a) integral to=1u
""", "tran.method="+method, method=method)
    check(winding, "rising", .2/math.cosh(.5)**2, 2e-7)
    check(winding, "falling", -.4/math.cosh(.5)**2, 2e-7)
    check(winding, "flux", 2e-7*math.tanh(1), 2e-13)


# No smaller retry is representable. An undamped first move from zero
# bias through 1 fA of saturation current overflows the exponential.
corner_time = 5e-12
next_tick = math.nextafter(corner_time, math.inf)
clamp = f"""I1 0 pad pwl(0 0 {corner_time} 0 {next_tick} 1m)
D1 pad 0 model
.model model d(is=1f)
.temp 27
.tran to=20p
.measure drop v(pad) at=20p
.measure before v(pad) at={corner_time}
"""
drop = (1.380649e-23/1.602176634e-19)*300.15*math.log1p(1e-3/1e-15)
for method in ("bdf", "trap"):
    diode = run(clamp, "tran.method="+method, method=method)
    check(diode, "before", 0, 1e-10)
    check(diode, "drop", drop, 1e-10)

# A 10 nV wire drop at 400 V common mode can still carry 1 mA.
# A ramp charges C through R with i(t) = C*slope*(1-exp(-t/RC)).
# After a long dwell the stored energy cancels on the return ramp.
# Include the heating of both tails after each ramp ends.
for resistance, bias, pins, sign in [(1e-5, 400, "d v", -1), (.01, 0, "v d", 1)]:
    tau = resistance * 1e-12
    heat = 2*resistance*1e-6*(1e-9-tau)
    current = 1e-3*(1-math.exp(-1))
    contact_pulse = f"""Voff base 0 {bias}
Vbat v base pwl(0 0 1n 1 4n 1 5n 0 10n 0)
Rwire {pins} {resistance}
Cload d base 1p
.tran to=10n
.measure supply p(Vbat) integral
.measure heat p(Rwire) integral
.measure returned i(Rwire) integral
.measure contact i(Rwire) at={tau}
.measure cap i(Cload) at={tau}
"""
    for method in ("bdf", "trap"):
        row = run(contact_pulse, "--generic", "tran.method="+method, method=method)
        check(row, "supply", -heat, 5e-4*heat)
        check(row, "heat", heat, 5e-4*heat)
        check(row, "returned", 0, 1e-21)
        check(row, "contact", sign*current, 1e-7)
        check(row, "cap", current, 1e-7)

        # Without a wire current predictor the grid can be coarser,
        # but the capacitor probe must still resolve the initial rise.
        cap_only = contact_pulse.split(".measure")[0] + f".measure cap i(Cload) at={tau}\n"
        cap_row = run(cap_only, "--generic", "tran.method="+method, method=method)
        check(cap_row, "cap", current, 3e-6)

# At 1 ms the first time tick is already 2% of this RC constant.
# Projecting even the rounding error of the absolute 401 V KVL row
# back through R can falsely reject that last available step.
slow = """Vin v 0 pwl(0 400 1m 401 2m 401)
Rfeed v d 10u
Cload d 0 1p
.tran to=5m
.measure supply p(Vin) integral
.measure settled i(Vin) at=5m
"""
for method in ("bdf", "trap"):
    row = run(slow, "--generic", "tran.method="+method, method=method)
    check(row, "supply", -.5e-12*(401**2-400**2), 1e-14)
    check(row, "settled", 0, 1e-12)

rc = """net src, y
drive = V(src, 0, 1V)
feed = R(src, y, 1kOhm)
store = C(y, 0, 1nF)
step = tran(stop=5us, start=discharged, method=bdf)
half = crossings(step.v(y), rising=500mV).first
ready = settled(step.v(y), lower=900mV)
delay = elapsed(half, ready)
charge = integral(step.i(drive))
energy = delivered(drive, charge)
stored = integral(step.i(store))
"""
for deck, edits in [(rc, []), (rc.replace(", method=bdf", ""), ["step.method=bdf"])]:
    row = run(deck, "--mi", *edits)
    check(row, "half", math.log(2)*1e-6, 2e-10)
    check(row, "delay", math.log(5)*1e-6, 2e-10)
    for name in ("energy", "stored"):
        check(row, name, 1e-9*(1-math.exp(-5)), 2e-14)
    assert row["stats"]["peak_order"] == 5
run(rc, "--mi", "--generic", "tran.method=auto", method="sdirk2")
# Explicit SDIRK2 bypasses even a matching analytic shortcut.
run(rc, "--mi", "step.method=sdirk2", method="sdirk2")
run(rc.replace("method=bdf", "method=sdirk2"), "--mi", method="sdirk2")
assert run(rc.replace("method=bdf", "method=bad"), "--mi", status="invalid") == "E_OPTION"

corner = """Vin src 0 pwl(0 0 1n 0 2n 1 3n 1)
Vsense src out 0
Cx out 0 1p
.tran to=3n method=bdf
.measure left i(Vsense) at=1n
.measure after i(Vsense) at=1.00000001n
.measure narrow i(Vsense) integral from=1n to=1.00000001n
.measure source i(Vin) integral
.measure width trig i(Vsense) rise=1 level=.5m targ i(Vsense) fall=1 level=.5m
"""
with tempfile.TemporaryDirectory() as tmp:
    trace = Path(tmp) / "ramp.csv"
    row = run(corner, "--trace", trace)
    check(row, "left", 0, 1e-18)
    check(row, "after", .001, 1e-12)
    check(row, "narrow", 1e-20, 1e-27)
    check(row, "source", -1e-12, 1e-24)
    check(row, "width", 1e-9, 1e-23)
    with trace.open() as stream:
        times = [float(point["time"]) for point in csv.DictReader(stream)]
    assert math.nextafter(1e-9, math.inf) in times
    assert all(s < t for s, t in zip(times, times[1:]))

assert run(corner, "--stage-charge", status="invalid") == "E_OPTION"
assert run(corner.replace("method=bdf", "method=x"), status="invalid") == "E_OPTION"
assert run(corner.replace("method=bdf", "method=bdf maxsteps=2"), status="failed") == "E_STEPS"
run(corner+"\n.measure miss v(out) rise=1 level=2\n", status="incomplete")

# The 400 V pulse returns to zero. Only the small residual on out
# contributes to net charge through the two cut capacitors. A series
# ammeter points into the island while Vhigh points out.
island = """Vhigh bus 0 pulse(0 400 20n 10n 10n 2u 5u)
Vsense bus ref 0
Vsignal in ref 1m
Rsignal in out 1k
Cfilter out ref 1n
Cstray out 0 .04p
Cshield 0 out .06p
.tran to=4u
.measure source i(Vhigh) integral
.measure meter i(Vsense) integral
.measure avg i(Vhigh) avg from=1.03u to=3.111u
.measure before v(out) at=1.03u
.measure after v(out) at=3.111u
.measure initial v(out) at=0
.measure final v(out) at=4u
"""
for method in ("bdf", "trap"):
    edit = "tran.method="+method
    for extra in ("", "Dclip out ref d\n.model d d(is=1p cjo=1p)\n"):
        row = run(island+extra, edit, method=method)
        v = {k: r["value"] for k, r in row["results"].items()}
        charge = 1e-13*(v["final"]-v["initial"])
        assert 4e-16 < charge < 6e-16
        check(row, "source", -charge, 1e-23)
        check(row, "meter", charge, 1e-23)
        check(row, "avg", 1e-13*(v["before"]-v["after"])/2.081e-6, 1e-13)
    # A conductive return invalidates that identity. Both 10 ns ramps
    # together add one ramp's width to the 2 us plateau.
    leaky = run(island+"Rleak ref 0 100meg\n", edit, method=method)
    charge = 1e-13*(leaky["results"]["final"]["value"]-.001)
    check(leaky, "source", -400*2.01e-6/1e8-charge, 5e-15)

# The return is clamped through two independent voltage sources. An
# extra positive or negative transconductance across the filter changes
# both its bias and its RC pole. The free input still needs guarding.
for sign, control in ((1, "out ref"), (-1, "ref out")):
    resistance = 1/(1e-3+sign*1e-5)
    tau = resistance*1.0001e-9
    first = resistance*1e-13*(400/10e-9)*math.expm1(-10e-9/tau)
    residual = first*math.expm1(-2.01e-6/tau)*math.exp(-1.96e-6/tau)
    row = run(island+f"Gtap out ref {control} 10u\n", "tran.method=trap", method="trap")
    check(row, "final", 1e-6*resistance + residual, 1e-7)
    check(row, "source", -1e-13*residual, 1e-20)

# Give the local return a finite feed resistance. With x the AC part
# of v(out,ref), x/Vbus = -s R Cstray / ((1+s*slow)*(1+s*fast)).
# Current through the feed is -(1/R + s Cfilter)*x.
for method, feed in (("trap", .001), ("bdf", 1.), ("sdirk2", .01)):
    # A zero-volt series ammeter must preserve the solve and the current.
    deck = island.replace("Vsense bus", f"Rfeed bus link {feed}\nVsense link").replace(
        "i(Vsense) integral", "i(Vsense) at=25n")
    deck += """Gtap out ref out ref 10u
.measure contact i(Rfeed) at=25n
.measure feed v(bus,link) at=25n
.measure tap v(out,ref) at=25n
"""
    row = run(deck, "tran.method="+method, method=method)
    resistance = 1/(1e-3+1e-5)
    tau, stray = 1e-9*resistance, 1e-13
    total, product = tau+(feed+resistance)*stray, tau*feed*stray
    slow = (total+math.sqrt(total*total-4*product))/2
    fast = product/slow

    def response(t):
        voltage = current = 0
        for edge, sign in ((20e-9, 1), (30e-9, -1), (2.03e-6, -1), (2.04e-6, 1)):
            if edge >= t:
                continue
            a, b = math.expm1((edge-t)/slow), math.expm1((edge-t)/fast)
            step = (fast*b-slow*a)/(slow-fast)
            slope = (a-b)/(slow-fast)
            drive = sign*stray*400/10e-9
            voltage -= resistance*drive*step
            current += drive*(step+tau*slope)
        return voltage, current

    tap, current = response(25e-9)
    final, tail = response(4e-6)
    check(row, "tap", 1e-6*resistance+tap, 1e-6)
    check(row, "meter", current, 1e-10)
    check(row, "contact", current, 1e-10)
    check(row, "feed", feed*current, feed*1e-10)
    check(row, "source", -stray*(final-feed*tail), 1e-20)

# Neither a reverse-biased diode nor an off level-1 transistor should
# bury the contact current in a difference of two rounded voltages.
for companion in ("Doff base d rev\n.model rev d(is=1e-30)",
                  "Moff d base base base n w=1u l=1u\n.model n nmos (level=1 vto=.3 kp=1m)"):
    for method in ("bdf", "trap"):
        row = run(f"""Voff base 0 400
Vbat v base pwl(0 0 1n 1 4n 1)
Rwire v d 10u
Cload d base 1p
{companion}
.tran to=2n method={method} maxsteps=5000
.measure rise i(Rwire) at=.5n
.measure drop v(v,d) at=.5n
.measure quiet i(Rwire) at=2n
""", method=method)
        # By mid-ramp the 10 as RC transient has died away.
        ramp_current = 1e-12 * (1/1e-9)
        check(row, "rise", ramp_current, 1e-12)
        check(row, "drop", 10e-6*ramp_current, 1e-17)
        check(row, "quiet", 0, 1e-12)

# The direct capacitor draws C*dV/dt immediately. A junction behind
# 1 kOhm starts at zero current and catches up in 100 fs. Its RC lag
# looks like a voltage jump on the first few projection scales.
parallel = """V1 in 0 sin(0 -1 1k)
C1 in 0 1p
D1 in 0 model
.model model d(is=1e-30 cjo=0.1f m=0 rs=1k)
.tran to=250u maxstep=30u
.measure departing i(V1) at=1e-18
.measure junction i(D1) integral
"""
for method in ("bdf", "trap"):
    row = run(parallel, "tran.method="+method, method=method)
    # At 1 as the junction contributes less than 7e-18 A. By the
    # negative peak it has charged to -1 V, with negligible leakage.
    check(row, "departing", 1e-12*math.tau*1e3, 1e-15)
    check(row, "junction", -1e-16, 2e-20)


# A 100 nH winding carrying +/-1 mA/ns imposes +/-100 mV, even
# though the current and flux are continuous. The tangent of v^2 at
# zero misses the whole 10 mV response, and at reversal predicts the
# wrong sign. No finite right limit exists with an ideal shunt C.
squared = """Iin 0 a pwl(0 0 1n 0 2n 1m 3n 0 4n 0)
L1 a 0 100n
Bcopy b 0 v={v(a)*v(a)}
Rtest b 0 1k
.tran to=4n
.measure before v(a) at=1n
.measure start v(a) at=1.00000001n
.measure copy v(b) at=1.00000001n
.measure reverse v(a) at=2.00000001n
.measure held v(b) at=2.00000001n
.measure end v(b) at=3.00000001n
.measure peak i(L1) at=2n
"""
for method in ("bdf", "trap"):
    edit = "tran.method="+method
    row = run(squared, edit, method=method)
    for name, value in (("before", 0), ("start", .1), ("copy", .01),
                        ("reverse", -.1), ("held", .01), ("end", 0)):
        check(row, name, value, 1e-10)
    check(row, "peak", .001, 1e-15)
    shunt = squared+"Ctest b 0 1p\n"
    assert run(shunt, edit, status="failed") == "E_STEP"
    # Change the output to a finite 10 uA step. Voltage is continuous
    # and the 1 ns pole charges throughout both halves of the ramp.
    current = shunt.replace("b 0 v={v(a)*v(a)}", "0 b i={1e-3*v(a)*v(a)}")
    row = run(current, edit, method=method)
    check(row, "copy", 0, 2e-10)
    check(row, "held", -.01*math.expm1(-1), 2e-7)
    check(row, "end", -.01*math.expm1(-2), 2e-7)


for name in ("latch", "common"):
    deck = (ROOT / "bench" / "analog" / (name+".cir")).read_text()
    row = run(deck, "tran.method=bdf")
    check(row, "edge", math.log(.1/2e-9)*1e-9, 1e-12)
    check(row, "last", 2e-9*math.exp(20) if name=="common" else 1, 1e-4)

# An unrelated knot one tick before a ramp ends used to discard both
# the slope and the post-corner step scale. At the 12 V offset the two
# drive samples round to the same value. The true dV/dt is still 1 V/s.
row = run("""V1 node 0 pwl(0 12 1 13 2 13)
Vdummy aux 0 pwl(0 0 .9999999999999999 0 1 0 2 0)
Eout out 0 node 0 2
C1 out 0 1p
.tran to=2 method=bdf maxsteps=500 rtol=1e-5 atol=1e-12
.measure left i(Eout) at=1
.measure after i(Eout) at=1.000000000000001
.measure local i(Eout) integral from=.9999999999999999 to=1
.measure release i(Eout) rise=1 level=-1p
""")
check(row, "left", -2e-12, 1e-24)
check(row, "after", 0, 1e-24)
check(row, "local", -2e-12*(1-math.nextafter(1, 0)), 1e-38)
check(row, "release", 1, 0)


# Two inverters with resistive feedback store one differential voltage.
# At release the absolute gate voltage can jump, but C retains its bias.
# Settling the low side to zero must transfer C * (3.3 - 3.1) through R.
# Reversing every clamp complements all voltages and reverses that charge.
for low, high, sign in ((.1, 3.2, 1), (3.2, .1, -1)):
    latch = f"""Vdd vdd 0 3.3
.model n nmos vto=.7 kp=200u lambda=.02
.model p pmos vto=-.7 kp=100u lambda=.02
Mp1 q g vdd vdd p w=40u l=1u
Mn1 q g 0 0 n w=20u l=1u
Mp2 y q vdd vdd p w=40u l=1u
Mn2 y q 0 0 n w=20u l=1u
R1 g y 10k
C1 g q 50p
.ic v(g)={low} v(q)={high} v(y)={low}
.tran to=20u maxstep=5n rtol=1e-6 atol=1e-9
.measure held v(q,g) at=0
.measure end v(q,g) at=20u
.measure bit v(q,y) at=20u
.measure area i(R1) integral
"""
    for row in (run(latch), run(latch, "tran.method=trap", method="trap")):
        check(row, "held", sign*3.1, 1e-12)
        check(row, "end", sign*3.3, 1e-9)
        check(row, "bit", sign*3.3, 1e-9)
        check(row, "area", sign*1e-11, 2e-16)


# Both channels are off. Their two constant Miller capacitors double
# the load, making tau = 2 ns. A ramp ending at 1 ns leaves a deficit
# 2*(1-exp(-.5)) which then decays exponentially. The high gate's
# supply receives +Cgd*dV in the source-current sign convention.
driven = """Vrail rail 0 1
Vin in 0 pwl(0 0 1n 1)
Rin in y 1k
C1 y 0 1p
Mn y 0 0 0 n
Mp y rail rail rail p
.model n nmos (vto=.45 cgd=.5p)
.model p pmos (vto=-.45 cgd=.5p)
.tran to=5n
.measure edge v(y) rise=1 level=.5
.measure end v(y) at=5n
.measure feed i(Vrail) integral
"""
deficit = -2*math.expm1(-.5)
final = 1-deficit*math.exp(-2)
# Split each device into 32 parallel copies, keeping the total gate
# capacitance constant. Device count does not select a different solver.
small = driven
single = run(small)
# These shortcuts all decline. The CMOS charge path stays available
# with the same Miller capacitance, step control and measurements.
for strategy in ("--extract", "--fold", "--logic", "--memory", "--feed"):
    assert run(small, strategy)["results"] == single["results"]
    assert run(small, strategy, "tran.method=bdf", status="invalid") == "E_OPTION"
driven = driven.replace("cgd=.5p", "cgd=15.625f")
for line in ("Mn y 0 0 0 n", "Mp y rail rail rail p"):
    driven = driven.replace(line, "\n".join(line[:2]+str(i)+line[2:] for i in range(32)))
run(driven, "tran.rtol=1e-6")
run(driven, "tran.atol=1e-9")
ordinary = run(driven)
assert "CMOS" in ordinary["stats"]["dispatch"]
assert ordinary["results"] == run(driven, "tran.method=bdf")["results"]
assert ordinary["results"] == run(driven, "--profile")["results"]
for row in (single, ordinary, run(driven, "tran.method=sdirk2", method="sdirk2")):
    check(row, "edge", 1e-9 + 2e-9*math.log(2*deficit), 2e-14)
    check(row, "end", final, 2e-6)
    check(row, "feed", .5e-12*final, 2e-18)

# With R=1 kOhm, an injected 1 mA ramp and a grounded resistor
# are the Norton equivalent of the voltage ramp and series resistor.
current = small.replace("Vin in 0 pwl(0 0 1n 1)\nRin in y",
                        "Iin 0 y pwl(0 0 1n 1m)\nRin 0 y")
check(run(current), "edge", 1e-9 + 2e-9*math.log(2*deficit), 2e-14)
kick = "Iseed 0 y pwl(0 0 .1p 1n .2p 0)\n" + small
assert run(kick)["results"] == run(kick, "tran.method=bdf")["results"]

# Add high-impedance observers, leaving the original pole untouched.
# The behavior, dependent sources and junction must all be evaluated.
for parts in ("""Ecopy out 0 y 0 1
Dclamp 0 out clamp
.model clamp d(is=1f cjo=5f rs=1)""",
              """Ecopy out 0 y 0 1
Jload out 0 0 field
.model field njf(vto=-1 beta=300u cgd=2f cgs=2f)
Qload out 0 0 bipolar
.model bipolar npn(is=1f cjc=5f)""",
              "Bcopy out 0 v={v(y)}\nRout out 0 1k",
              "Gcopy 0 out y 0 1m\nRout out 0 1k",
              """Gcopy 0 tap y 0 1m
Vsense tap 0 0
Fcopy 0 out Vsense 1
Rout out 0 1k
Hcopy replica 0 Vsense 1k
Rtest replica 0 1k"""):
    deck = small + parts + "\n.measure copied v(out) at=5n\n"
    check(run(deck), "copied", final, 2e-6)

# Sinusoidal steady forcing with zero initial capacitor voltage.
# tau*omega=1 gives y(t)=(sin(wt)-cos(wt)+exp(-wt))/2.
sinusoid = small.replace("pwl(0 0 1n 1)", "sin(0 1 79577471.54594767)")
check(run(sinusoid), "end", .5*(math.sin(2.5)-math.cos(2.5)+math.exp(-2.5)), 2e-6)

# A step cap belongs to the chosen method. Surface the failure.
failure = subprocess.run([EXE, "-"], text=True, capture_output=True, timeout=5,
                         input=driven.replace("to=5n", "to=5n maxsteps=2"))
error = json.loads(failure.stdout)["error"]
assert failure.returncode and error["code"] == "E_STEPS" and "BDF" in error["message"], error
assert "2 accepted," in error["message"] and "Last 2 accepted intervals" in error["message"]

# Report accepted motion separately from rejected trials. A ramp into an
# RC load has curvature at y even when the drive is exactly linear.
limited = """V1 in 0 pwl(0 0 1n 1)
R1 in y 1k
C1 y 0 1p
.tran to=5n maxsteps=80
.measure final v(y) at=5n
"""
for method in ("bdf", "trap", "sdirk2"):
    messages = []
    for flags in ([], ["--profile"]):
        p = subprocess.run([EXE, *flags, "-", "tran.method="+method], input=limited,
                           text=True, capture_output=True, timeout=5)
        err = json.loads(p.stdout)["error"]
        assert p.returncode and err["code"] == "E_STEPS", err
        messages.append(err["message"])
    assert messages[0] == messages[1], messages
    assert "80 accepted," in messages[0] and "Last 64 accepted intervals" in messages[0], messages
    assert ("state test at y" if method == "sdirk2" else "projected test") in messages[0], messages

# Direct voltage controls permit exact threshold location. A sensed
# control or a delayed line still needs event or propagation history.
coil = driven.replace("Rin in y", "Llead in mid 1n\nRin mid y")
check(run(coil), "end", run(coil, "tran.method=sdirk2", method="sdirk2")["results"]["end"]["value"], 2e-6)
relay = driven.replace("Rin in y 1k", "S1 in y rail 0 onoff\n.model onoff sw(ron=1k roff=1Meg vt=.5)")
run(relay, method="sdirk2")
check(run(relay, "tran.method=bdf"), "end", run(driven)["results"]["end"]["value"], 2e-6)
feedback = relay.replace("S1 in y rail", "S1 in y y")
assert run(feedback, "tran.method=bdf", status="failed") == "E_OPTION"

# An RC load driven through a hysteretic switch has time constants
# 0.5 us on and 1/1.001 us off. Exercise opposite control orientation,
# a dwell exactly at threshold, a corner departure and a current jump.
gated = """V1 vi 0 1
V2 ctl 0 pulse(0 1 0 1u 1u 1u 5u)
S1 vi out ctl 0 m
.model m sw(ron=1k roff=1Meg vt=.5 vh=.1)
R1 out 0 1k
C1 out 0 1n
.tran to=5u maxstep=4u
.measure hold v(out) at=.6u
.measure rise v(out) at=1.1u
.measure fall v(out) at=4.6u
.measure incoming i(V1) at=.6u
.measure outgoing i(V1) at=.600001u
.measure q i(V1) integral from=.6u to=2.6u
"""
reverse = gated.replace("ctl 0 pulse(0 1 0 1u 1u 1u 5u)",
                        "0 ctl pwl(0 0 .2u -.6 .6u -.6 1u -1 2u -1 3u 0)")
off = 1/1001
peak = .5-(.5-off)*math.exp(-4)
for method in ("bdf", "trap"):
    for circuit in (gated, reverse):
        row = run(circuit, "tran.method="+method, method=method)
        check(row, "hold", off, 1e-10)
        check(row, "rise", .5-(.5-off)*math.exp(-1), 1e-5)
        check(row, "fall", off+(peak-off)*math.exp(-2.002), 1e-5)
        check(row, "incoming", -(1-off)/1e6, 1e-13)
        check(row, "outgoing", -(1-off)/1e3, 2e-9)
        check(row, "q", -1e-9*(1+.5*(peak-off)), 2e-14)

line = """Vdrive d 0 pwl(0 0 0.5n 0 0.6n 1)
Rs d a 50
T1 a 0 b 0 z0=50 td=1n
Rl b 0 100
.tran to=4n
.measure far v(b) at=2n
"""
run(line, method="line-pwl")
run(line, "tran.method=sdirk2", method="line-sdirk2")
assert run(line, "tran.method=bdf", status="failed") == "E_OPTION"


# A floating high-side gate, short Miller time constants and a slow LC
# output. Complementing every channel and excitation must negate both
# delivered charge and volt-seconds, without changing their magnitudes.
def buck(sign):
    return f"""Vin in 0 {12*sign}
Vhi drive sw pulse(0 {10*sign} 0 20n 20n 550n 2u)
Vlo low 0 pulse(0 {10*sign} 600n 20n 20n 1350n 2u)
Rhi drive gh 5
Rlo low gl 5
Mhi in gh sw sw power w=2m l=1u
Mlo sw gl 0 0 power w=2m l=1u
.model power {'nmos' if sign > 0 else 'pmos'} (vto={sign*1.5} kp=.5 cgs=200p cgd=50p)
L1 sw tap 10u
Rw tap out .05
C1 out 0 22u
Rload out 0 3.3
.tran to=20u maxstep=50n maxsteps=200000 rtol=1e-4 atol=1e-6
.measure mean v(out) avg from=18u
.measure peak i(L1) {'max' if sign > 0 else 'min'}
.measure v v(out) at=20u
.measure i i(L1) at=20u
.measure charge i(L1) integral
.measure flux v(sw,out) integral
.measure area v(out) integral
"""


ref = run(buck(1), "tran.method=trap", "tran.rtol=1e-6", "tran.atol=1e-8", method="trap")
for sign in (1, -1):
    trial = run(buck(sign))
    assert trial["stats"]["steps"] < 50000, trial["stats"]
    observed = {k: q["value"] for k, q in trial["results"].items()}
    check(trial, "mean", sign*ref["results"]["mean"]["value"], 1e-5)
    check(trial, "peak", sign*ref["results"]["peak"]["value"], 1e-5)
    # DC equilibrium has zero winding current and load voltage.
    check(trial, "charge", 22e-6*observed["v"] + observed["area"]/3.3, 1e-10)
    check(trial, "flux", 10e-6*observed["i"] + .05*observed["charge"], 1e-10)

# Set omega*RC=1. At 159 MHz each constant junction capacitance
# gives 1 pF total with negligible leakage (< 1e-21 A). Replacing
# it by a transconductor halves gain and quarters the time constant.
for device, tau, gain in (
    ("D1 x 0 d\n.model d d(is=1e-24 cjo=.5p m=0)", 1e-9, .1),
    ("Q1 0 x 0 q\n.model q npn(is=1e-24 cje=.5p mje=0)", 1e-9, .1),
    ("B1 x 0 I={1m*v(x)}", .25e-9, .05),
):
    deck = f"""Vin in 0 sin(0 .1 {1/(math.tau*tau)})
R1 in x 1k
C1 x 0 .5p
{device}
.tran to={200*tau}
.measure early v(x) at={.2*tau}
.measure late v(x) at={200*tau}
.measure peak v(x) max from={100*tau}
"""
    trial = run(deck)
    idle = run(deck.replace(deck.splitlines()[0], "Vin in 0 0"), "--generic", method="sdirk2")
    check(idle, "late", 0, 1e-18)
    for name, u in (("early", .2), ("late", 200)):
        check(trial, name, .5*gain*(math.sin(u)-math.cos(u)+math.exp(-u)), 3e-7)
    check(trial, "peak", gain/math.sqrt(2), 3e-7)

# Opposite offsets, two B-E junctions in parallel, and 1 pF total to
# fixed collectors. In ns, y' + y = .1*cos(t). The input source sees
# neither junction directly. Its current also supplies both Cbc.
pair = """Vcc vcc 0 .2
Vee vee 0 -.2
Vin in 0 sin(0 .1 159154943.09189534)
Vp bp in .03
Vn in bn .03
Q1 vcc bp y qn
Q2 vee bn y qp
R1 y 0 1k
.model qn npn (is=1e-30 cje=.5p cjc=.5p mje=0 mjc=0)
.model qp pnp (is=1e-30 cje=.5p cjc=.5p mje=0 mjc=0)
.tran to=50n rtol=1e-5 atol=1e-8 maxsteps=20000
.measure early v(y) at=1n
.measure late v(y) at=50n
"""


def follower(t):
    return .05*(math.sin(t)+math.cos(t)-math.exp(-t))


for bias in ("Vp bp in .03", "Vp in bp -.03"):
    deck = pair.replace("Vp bp in .03", bias)
    for trial in (run(deck), run(deck, "tran.method=sdirk2", method="sdirk2")):
        check(trial, "early", follower(1), 1e-6)
        check(trial, "late", follower(50), 1e-6)
    measured = run(deck + ".measure base i(Vin) at=1n\n")
    check(measured, "base", -1e-3*(.1*math.cos(1)+follower(1)), 2e-9)

orbit = json.loads(subprocess.check_output(
    [EXE, "pss", "-", "--period", "6.283185307179586n", "--warmup", "30n", "--probe", "y"],
    input=pair, text=True, timeout=8))
assert abs(orbit["mean_v"]) < 1e-7 and abs(orbit["ripple_pp_v"]-.1*math.sqrt(2)) < 1e-6, orbit

short = pair.split(".measure")[0].replace("to=50n", "to=.1n")
for deck in (short.replace("159154943.09189534)", "159154943.09189534 .01n)"), short.replace("mje=0", "cjs=1f mje=0"),
             short.replace("rtol=1e-5", "rtol=1e-3")):
    run(deck, method="sdirk2")
sampled = run(short + ".measure base i(Vin) at=.1n\n", "tran.method=sdirk2", method="sdirk2")
check(sampled, "base", -1e-3*(.1*math.cos(.1)+follower(.1)), 2e-9)

# The intrinsic base-emitter capacitance sees 2 kOhm through both
# contacts. With L=1 uH this is critical damping at 1/ns. During
# the voltage ramp the current is the second-order step response
# times C*dV/dt. Subtract a delayed step after the ramp ends.
contact = """Vin in 0 pwl(0 0 1n .1)
L1 in x 1u
Q1 0 x 0 q
.model q npn(is=1e-30 cje=1p mje=0 rb=1k rc=50 re=1k)
.tran to=4n
.measure x v(x) at=1n
.measure i i(L1) at=1n
.measure late i(L1) at=4n
"""
def response(t):
    return 1e-4 * (1 - (1+t)*math.exp(-t))


# The same 2 kOhm damping can sit outside the BJT. The zero-volt
# sensor in series with the drive must not change eligibility.
external = contact.replace(" rb=1k rc=50 re=1k", "").replace(
    "L1 in x", "Vsense in tap 0\nR1 tap lead 2k\nL1 lead x")
for deck in (contact, external):
    trial = run(deck)
    check(trial, "i", response(1), 1e-10)
    check(trial, "late", response(4)-response(3), 1e-10)
    run(deck, "tran.rtol=1e-3", method="sdirk2")
run(contact.replace("rb=1k", "rb=0"), method="sdirk2")

# Norton and Thevenin drives produce the same one-pole ramp with
# tau = 1 kOhm * (1 + 1) pF = 2 ns and a 100 mV final value.
junction = """C1 b 0 1p
Q1 0 b 0 q
.model q npn(is=1e-30 cje=1p mje=0)
.tran to=4n
.measure mid v(b) at=2n
.measure late v(b) at=4n
"""
voltage = "Vin a 0 pwl(0 0 2n .1)\nVsense a tap 0\n"
for drive in ("Iin 0 b pwl(0 0 2n .1m)\nR1 0 b 1k\n", voltage + "R1 tap b 1k\n"):
    for method in ("auto", "bdf", "sdirk2", "trap"):
        trial = run(drive + junction, "tran.method=" + method,
                    method="bdf" if method == "auto" else method)
        check(trial, "mid", .1/math.e, 5e-7)
        check(trial, "late", .1*(1-(1-1/math.e)/math.e), 5e-7)
    run(drive + junction.replace("mje=0", "mje=0 cjs=1p"), method="sdirk2")

# Releasing the same two capacitors from a DC clamp gives pure
# exponential decay. A slope change or winding stays on SDIRK2.
release = ".ic v(b)=.1\nR1 0 b 1k\n" + junction
for method in ("auto", "sdirk2"):
    trial = run(release, "tran.method="+method, method="bdf" if method == "auto" else method)
    check(trial, "mid", .1/math.e, 5e-7)
    check(trial, "late", .1/math.exp(2), 5e-7)
run(release, "tran.rtol=1e-3", method="sdirk2")
run(release.replace("mje=0", "mje=0 cjs=1p"), method="sdirk2")
run(release.replace("R1 0 b", "L1 0 x 10n\nR1 x b"), method="sdirk2")
run(voltage + "R2 tap b 1k\n" + release, method="sdirk2")

# Follow the ideal sensor through either orientation. A direct or
# capacitive connection still exposes junction charge to a corner.
for sense in ("a tap", "tap a"):
    source = voltage.replace("a tap", sense)
    run(source.replace("tap", "b") + junction, method="sdirk2")
    run(source + "Ckick tap b 1p\nR1 0 b 1k\n" + junction, method="sdirk2")

# Series windings carry the same current. Their integrated voltage
# must be (L1+L2+2M)*I regardless of diode conduction. Perfect
# coupling adds a voltage constraint and keeps the previous path.
coupled = """Vin in 0 sin(0 1 1Meg)
R1 in x 5
L1 x y 10u
L2 y z 10u
K1 L1 L2 .5
D1 z 0 j
.model j d is=1p rs=.2 cjo=1n
C1 z 0 10n
R2 z 0 1k
.tran to=1u
.measure phi v(x,z) integral
.measure i i(L1) at=1u
"""
for k in (.5, -.5, 1):
    trial = run(coupled.replace("L2 .5", f"L2 {k}"), method="bdf" if k != 1 else "sdirk2")
    current = trial["results"]["i"]["value"]
    assert current < -1e-3
    check(trial, "phi", 20e-6*(1+k)*current, 5e-12)


# The gate stays reverse biased. With the clock low the 10 MOhm
# load discharges 1 nF plus Cgs=2 pF/sqrt(1 + 5 + Vout). Its value
# moves by less than 0.02% over the measured 28 us. Reverse leakage
# adds at most 0.3 nV to the drop.
hold = """Vin in 0 sin(.5 .25 10k)
Vclk clk 0 pulse(-5 0 0 100n 100n 20u 50u)
J1 in clk out field
Ch out 0 1n
Rl out 0 10Meg
.model field njf(beta=2m vto=-2 cgd=2p cgs=2p)
.tran to=200u maxstep=1u
.measure acquired v(out) at=21u
.measure held v(out) at=49u
.measure input i(Vin) integral
"""
trial = run(hold)
acquired = trial["results"]["acquired"]["value"]
assert .72 < acquired < .75, trial
tau = 1e7*(1e-9 + 2e-12/math.sqrt(6+acquired))
check(trial, "held", acquired*math.exp(-28e-6/tau), 2e-8)
check(trial, "input", run(hold, "tran.method=sdirk2", method="sdirk2")["results"]["input"]["value"], 5e-14)

# A single depletion junction across the gate and drain reproduces
# tests/transient's bipolar corner. The last pulse ends one binary64
# tick before stop. The current divides in proportion to Cgd and C1.
gate = """Vdd r 0 .7
Vb b 0 pulse(.2 .5 5p 5p 5p 10p 50p)
Rd r d 1200
C1 d 0 12f
J1 d b d test
.model test njf (is=1e-30 cgd=.5f pb=.75)
.tran to=25p maxstep=1p
.measure vc v(d) at=25p
.measure ib i(Vb) at=25p
"""
for deck, method in ((gate, "sdirk2"), (gate.replace(".7\n", "sin(.7 1m 1Meg)\n"), "bdf")):
    trial = run(deck, method=method)
    vc = trial["results"]["vc"]["value"]
    cgd = .5e-15/math.sqrt(1+(vc-.2)/.75)
    supply = .7 + (.001*math.sin(math.tau*1e6*25e-12) if "sin(" in deck else 0)
    check(trial, "ib", cgd/(cgd+12e-15)*(supply-vc)/1200, 1e-14)


# Clamp the output to absolute ground while its return floats on a
# resistor. On release only differential storage survives. Integrating
# the secondary voltage must also recover both contributions to flux.
isolated = """.model sw nmos vto=1 kp=.5
.model rect d is=1e-16 rs=.05 cjo=60p
Vs in 0 12
Vg gate drain pulse(0 5 10n 20n 20n .4u 1u)
M1 in gate drain 0 sw w=100u l=1u
D1 0 drain rect
Lp drain 0 10u
Ls sec ret 2.5u
K12 Lp Ls .9
D2 sec out rect
C2 out ret 20u
R2 out ret 10
Rref ret 0 1k
.ic v(out)=10
.tran to=3u
.measure drop v(out,ret) at=0
.measure ref max v(ret)
.measure refmin min v(ret)
.measure ip0 i(Lp) at=0
.measure ip i(Lp) at=3u
.measure is0 i(Ls) at=0
.measure isec i(Ls) at=3u
.measure area v(sec) integral
.measure vo v(out,ret) at=3u
"""
row = run(isolated)
values = {key: item["value"] for key, item in row["results"].items()}
check(row, "drop", 10*10/1010, 1e-11)
check(row, "ref", 0, 1e-14)
check(row, "refmin", 0, 1e-14)
flux = 2.5e-6*(values["isec"]-values["is0"]) + .9*5e-6*(values["ip"]-values["ip0"])
check(row, "area", flux, 1e-9)
check(run(isolated, "tran.method=sdirk2", method="sdirk2"), "vo", values["vo"], 3e-6)
# A capacitor to ground defeats the isolation proof. The output drop
# stays the same and the return follows its own 1 ms RC decay.
probe = run(isolated.replace(".ic", "Cprobe ret 0 1u\n.ic"))
check(probe, "ref", 10*1000/1010, 1e-10)
check(probe, "refmin", (10*1000/1010)*math.exp(-.003), 1e-6)
check(probe, "vo", values["vo"], 3e-6)

# Over a full back-EMF cycle the sine contributes zero volt-seconds.
# Measure the switch node and the resistive drop independently of L*di.
motor = """.model sw nmos vto=1.5 kp=2
.model fw d is=1n rs=.05 cjo=100p
Vdc rail 0 24
Vgh g1 a pulse(0 10 0 100n 100n 2u 5u)
Vgl g2 0 pulse(0 10 2.5u 100n 100n 2u 5u)
M1 rail g1 a 0 sw w=400u l=1u
M2 a g2 0 0 sw w=400u l=1u
D1 a rail fw
D2 0 a fw
R1 a b 1
L1 b c 100u
Vemf c 0 sin(0 3 100k)
.tran to=10u
.measure start i(L1) at=0
.measure end i(L1) at=10u
.measure area v(a) integral
.measure charge i(L1) integral
"""
row = run(motor)
values = {key: item["value"] for key, item in row["results"].items()}
check(row, "end", values["start"] + (values["area"]-values["charge"])/100e-6, 1e-5)
check(run(motor, "tran.method=trap", method="trap"), "end", values["end"], 1e-5)


# A floating gate with overlap capacitance sees the derivative of
# the feedback law. Check the compensator by integrating its own drive.
regulated = (ROOT / "tests/pss/feedback_gate.cir").read_text().replace("to=500u", "to=20u")
row = run(regulated)
values = {key: item["value"] for key, item in row["results"].items()}
check(row, "last", values["first"]+values["area"]/50e-6, 1e-5)
check(run(regulated, "tran.method=trap", method="trap"), "out", values["out"], 1e-5)
check(run(regulated, "tran.method=sdirk2", method="sdirk2"), "out", values["out"], 1e-5)


# The command clips at 4/7 of the ramp. Integrating the missing
# triangle checks the internal controller knot as well as its endpoints.
bridge_pwm = """.model sw nmos vto=1.5 kp=2
.model fw d is=1n rs=.05 cjo=100p
Vdc rail 0 24
Vtri tri 0 pulse(0 1 0 2.45u 2.45u 50n 5u)
Vref ref 0 pwl(0 .3 10u 1)
Bcmd cmd 0 v=min(.7,v(ref))
Bg1 g1 a v=5*(1+tanh(20*(v(cmd)-v(tri)-.05)))
Bg2 g2 0 v=5*(1+tanh(20*(v(tri)-v(cmd)-.05)))
M1 rail g1 a a sw w=400u l=1u
M2 a g2 0 0 sw w=400u l=1u
D1 a rail fw
D2 0 a fw
R1 a b 1
L1 b c 100u
C1 c 0 1u
R2 c 0 20
.tran to=10u
.measure area v(cmd) integral
.measure out v(c) at=10u
"""
row = run(bridge_pwm, "--profile")
assert row["stats"]["profile"]["probe_retries"] > 0, row
check(row, "area", 10e-6*(.7-.5*.4*(4/7)), 1e-14)
check(run(bridge_pwm, "tran.method=sdirk2", method="sdirk2"), "out", row["results"]["out"]["value"], 2e-5)
loaded = bridge_pwm.replace("C1 c", "Cg g1 a 10p\nC1 c")
assert run(loaded, "tran.method=bdf", status="failed") == "E_OPTION"


# A saturated PI controller comes off its upper clamp as the load charges.
# Check the integrator against the independently metered error area, including
# the interval on the clamp. Put the controller in reverse dependency order.
pwm = """.model turn nmos level=1 kp=10m vto=1
.model slow d rs=5 cjo=50p tt=1n
Vcc cc 0 pulse(0 5 0 100n 100n 10u 20u)
Vcycle saw 0 pulse(0 1 0 1.8u 100n 10n 2u)
Vcmd set 0 160m
Bdrive gate 0 V=2.5*(1+tanh(10*(v(duty)-v(saw))))
Bpi duty 0 V=limit(.57+.2*v(error)+1k*idt(v(error)),.2,.6)
Berr error 0 V=v(set)-v(load)
L1 cc drain 50u
L2 0 sec 12.5u
Kcore L1 L2 .85
M1 drain gate 0 0 turn w=100u l=1u
C1 drain 0 1n
R1 cc drain 1k
D1 sec load slow
C2 load 0 1u
R2 load 0 20
.tran to=6u
.measure first v(duty) at=.5u
.measure last v(duty) at=6u
.measure area v(error) integral
.measure peak v(drain) max
.measure out v(load) at=6u
"""
response = run(pwm, "--profile")
assert response["stats"]["profile"]["probe_retries"] > 0, response
check(response, "first", .6, 1e-10)
vout = response["results"]["out"]["value"]
area = response["results"]["area"]["value"]
check(response, "last", .57 + .2*(.16-vout) + 1e3*area, 2e-8)
assert .45 < vout < .47, response
reference = run(pwm, "tran.method=sdirk2", method="sdirk2")
for metric, budget in [("out", 2e-6), ("peak", 5e-4), ("last", 1e-6)]:
    check(response, metric, reference["results"][metric]["value"], budget)

# An output capacitor or a discrete predicate can change the branch current
# when the clamp switches. Keep these on the one-sided event solver.
for outside in (pwm.replace("C2 load", "Cgate gate 0 1p\nC2 load"),
                pwm.replace(".2*v(error)", "if(v(error)>0,.04,.01)")):
    assert run(outside, "tran.method=bdf", status="failed") == "E_OPTION"

# Here a smooth driver across gate and source carries displacement
# current. A PI knee upstream must still split the integration step.
floating_pi = """.model sw nmos vto=1.5 kp=50m lambda=.01 cgs=20p cgd=5p
.model catch d is=1u n=1.1 rs=.05 cjo=10p
Vin rail 0 12
Vsaw saw 0 pulse(0 1 0 1.98u 10n 10n 2u)
Berr err 0 v=11.8-v(out)
Bpi cmd 0 v=limit(.25*v(err)+20k*idt(v(err)),.05,.95)
Bdriver gate x v=5*(1+tanh(50*(v(cmd)-v(saw))))
M1 rail gate x x sw w=500u l=1u
D1 0 x catch
L1 x out 10u
C1 out 0 20u
R1 out 0 5
.tran to=8u maxstep=50n
.measure start v(cmd) at=0
.measure cmd v(cmd) at=8u
.measure area v(err) integral
.measure out v(out) at=8u
"""
row = run(floating_pi, "--profile")
assert row["stats"]["profile"]["probe_retries"] > 0, row
check(row, "start", .05, 1e-10)
output = row["results"]["out"]["value"]
area = row["results"]["area"]["value"]
check(row, "cmd", .25*(11.8-output)+2e4*area, 2e-8)
assert .17 < row["results"]["cmd"]["value"] < .19, row
check(run(floating_pi, "tran.rtol=1e-6", "tran.atol=1e-9"), "out", output, 2e-6)
for outside in (floating_pi.replace("Bdriver gate x", "Bdriver gate 0"),
                floating_pi.replace("C1 out", "Rgate gate x 1Meg\nC1 out"),
                floating_pi + ".measure peak i(Vin) max\n"):
    assert run(outside, "tran.method=bdf", status="failed") == "E_OPTION"


# The ideal driver charges Cgs locally. Only Cgd can move the output.
# Reusing the incoming BDF polynomial can add millivolts to a clamped
# voltage just after a change of slope.
clipped_gate = """.model sw nmos level=1 kp=10m vto=1 cgs=50p cgd=20p
.model catch d is=1p rs=.05 cjo=10p
Vin rail 0 10
L1 rail x 10u
Vtri tri 0 pulse(0 5 0 100n 100n 500n 1u)
Bdrive gate x v=10*limit((v(tri)-2.5)*2,0,1)
M1 rail gate x x sw w=100u l=1u
D1 0 x catch
C1 x 0 1u
R1 x 0 10
.tran to=2u rtol=1e-5 atol=1e-8
.measure rise v(gate,x) at=50.01n
.measure high v(gate,x) at=60.01n
.measure fall v(gate,x) at=640.01n
.measure low v(gate,x) at=1650.01n
.measure area v(gate,x) integral
.measure dip v(x) at=60n
.measure peak v(x) at=650n
"""
row = run(clipped_gate)
for key, value in (("rise", .01), ("high", 10), ("fall", 9.99), ("low", 0)):
    check(row, key, value, 1e-8)
check(row, "area", 2*590e-9*10, 1e-14)
# Put the clamp at an accepted carrier sample on the original grid.
# Even if no clipping retry fires, Vgs must rise by 10 mV in 10 ps.
threshold = .40304239225387839
aligned = (clipped_gate.replace("v(tri)-2.5", f"v(tri)-{threshold}")
           .replace("at=50.01n", f"at={threshold*100e-9/5 + 10e-12}"))
check(run(aligned), "rise", .01, 1e-8)
nested = clipped_gate.replace("limit((v(tri)-2.5)*2,0,1)", "min(1,max(0,(v(tri)-2.5)*2))")
fine = run(nested, "tran.method=bdf", "tran.rtol=1e-7", "tran.atol=1e-10")
local = run(clipped_gate.replace("cgd=20p", "cgd=0"))
for key in ("dip", "peak"):
    check(row, key, fine["results"][key]["value"], 1e-8)
    check(local, key, 10, 1e-10)
for outside in (clipped_gate + ".measure current i(Bdrive) max\n",
                clipped_gate.replace("limit((v(tri)-2.5)*2,0,1)", "if(v(tri)>2.5,1,0)")):
    assert run(outside, "tran.method=bdf", status="failed") == "E_OPTION"

# With the channel off and diode on the fixed rail, the rising ramp
# draws Cgd*dVgs/dt = 20 mA from a parallel RLC for exactly 10 ns.
linear_gate = (clipped_gate.replace("vto=1 ", "vto=12 ").replace("D1 0 x", "D1 0 rail")
               .replace("C1 x 0 1u", "C1 x 0 1n").replace("R1 x 0 10", "R1 x 0 100"))
cap = 1e-9 + 20e-12
decay = 1/(2*100*cap)
omega = math.sqrt(1/(10e-6*cap) - decay**2)
dip = .02*math.exp(-decay*10e-9)*math.sin(omega*10e-9)/(omega*cap)
check(run(linear_gate), "dip", 10-dip, 1e-7)

# High-side PMOS. The falling carrier leaves the clamp with the gate
# near 0 V but Vgs near -10 V. Rounding that subtraction can swamp
# displacement-current corrections on a single time tick.
def high_side(deck):
    return (deck.replace("nmos", "pmos").replace("vto=", "vto=-")
            .replace("Bdrive gate x v=10", "Bdrive gate rail v=-10")
            .replace("M1 rail gate x x", "M1 x gate rail rail")
            .replace("v(gate,x)", "v(gate,rail)"))


for cgd in ("20p", "0"):
    row = run(high_side(clipped_gate).replace("cgd=20p", f"cgd={cgd}"), "tran.method=bdf")
    for key, value in (("rise", -.01), ("high", -10), ("fall", -9.99), ("low", 0)):
        check(row, key, value, 1e-8)
    check(row, "area", -2*590e-9*10, 1e-14)
    if cgd == "0":
        for key in ("dip", "peak"):
            check(row, key, 10, 1e-10)
# The opposite polarity and swapped pins still draw 20 mA from x.
check(run(high_side(linear_gate)), "dip", 10-dip, 1e-7)


# With no trigger the DC solution is constant, even on the unstable
# middle branch of the comparator. A 1 mV input ramp selects a side.
relay = """.model sw nmos vto=1.5 kp=50m lambda=.01 cgs=20p cgd=5p
.model catch d is=1u n=1.1 rs=.05 cjo=10p
Vin rail 0 12
Vref ref 0 5
Bcomp raw 0 v=.5+.5*tanh(50*(v(ref)-v(out)+.2*(v(q)-.5)))
Rq raw q 1k
Cq q 0 10p
Bdriver gate x v=10*v(q)
M1 rail gate x x sw w=500u l=1u
D1 0 x catch
L1 x out 10u
C1 out 0 10u
R1 out 0 5
.tran to=200u maxstep=50n maxsteps=5000
.measure start v(q) at=0
.measure finish v(q) at=100n
.measure first v(out) at=0
.measure last v(out) at=200u
"""
direct = relay.replace("Rq raw q 1k\nCq q 0 10p\n", "").replace("Bcomp raw", "Bcomp q")
for method in ("bdf", "trap", "sdirk2"):
    for deck in (direct, relay):
        row = run(deck, f"tran.method={method}", method=method)
        bias = row["results"]["first"]["value"]
        q = .5+.5*math.tanh(50*(5-bias+.2*(row["results"]["start"]["value"]-.5)))
        check(row, "finish", q, 1e-12)
        check(row, "last", bias, 1e-12)
    if method != "sdirk2":
        for level, target in ((5.001, 1.), (4.999, 0.)):
            ramp = relay.replace("ref 0 5", f"ref 0 pwl(0 5 1n {level})")
            ramp = ramp.replace("200u", "100n")
            check(run(ramp, f"tran.method={method}", method=method), "finish", target, .01)
        # The clock or integral alone can move the comparator, even
        # when every independent source remains constant.
        for signal in ("time", "idt(1)"):
            ramp = relay.replace("Vref ref 0 5", f"Bref ref 0 v=5+10k*{signal}")
            check(run(ramp.replace("200u", "100n"), f"tran.method={method}", method=method),
                  "finish", 1., .01)


# Reversing the kick interchanges the primary ends. Interchanging the
# observations must preserve the envelope, including the late peak.
royer = next((ROOT / "tests/ronna/cases").glob("04_*.cir")).read_text()
for deck in (royer, royer.replace("0 d1 pwl", "0 d2 pwl").replace("v(d1)", "v(d2)")):
    row = run(deck)
    check(row, "vd1_max", 157.752, .04)
    check(row, "vd1_min", 6.319, .001)
    assert row["stats"]["steps"] < 70000, row["stats"]

# One tick at 100 us already takes the channel past the absolute
# turn-on guard. At a 1 mV overdrive it supplies 60 mA on top of 1 A.
# Removing the resistor leaves no independent current scale.
knee = """Vd d 0 1
Rfeed d 0 1
Vg g 0 pulse(0 2.001 100u .1p 1p 2n 200u)
.model nf nmos level=1 kp=15 vto=2
M1 d g 0 0 nf l=1u w=8m
Cload d 0 10p
.tran to=100.001u
.measure supply i(Vd) at=100.001u
"""
for method in ("bdf", "trap"):
    option = "tran.method="+method
    check(run(knee, option, method=method), "supply", -1.06, 1e-10)
    quiet = knee.replace("Rfeed d 0 1\n", "")
    assert run(quiet, option, status="failed", method=method) == "E_STEP"

# Each line sees 10 fF to ground and 2 * 5 fF of mutual capacitance
# in the odd mode. The parallel contacts cannot both be lifted to MNA
# currents. At 220 ps their drop is about 2.6 fV on a 1 V rail.
contacts = """Va sa 0 pulse(0 1 10p 10p 10p 2n 5n)
Vb sb 0 pulse(1 0 10p 10p 10p 2n 5n)
Ra sa ta 500
Rb sb tb 500
Rca ta a 1.5m
Rpa a ta 3m
Rcb tb b 1.5m
Rpb b tb 3m
Ca a 0 10f
Cb b 0 10f
Cab a b 5f
.tran to=250p rtol=1e-7 atol=1e-10 maxsteps=6000 method=bdf
.measure con i(Rca) at=220p
.measure par i(Rpa) at=220p
.measure feed i(Ra) at=220p
.measure drop v(a,ta) at=220p
.measure loss p(Rpa) at=220p
"""
tau = 500.001 * 20e-15
tail_current = 20e-15/10e-12 * -math.expm1(-10e-12/tau) * math.exp(-200e-12/tau)
with tempfile.TemporaryDirectory() as directory:
    trace = Path(directory) / "contact.csv"
    names = ["con", "par", "feed", "drop", "loss"]
    row = run(contacts, "--trace", trace, *(a for n in names for a in ("--trace-probe", n)))
    check(row, "feed", tail_current, 3e-14)
    series = row["results"]["feed"]["value"]
    check(row, "con", 2*series/3, 1e-18)
    check(row, "par", -series/3, 1e-18)
    check(row, "drop", -series*1e-3, 1e-21)
    check(row, "loss", series**2 * 1e-3/3, 1e-32)
    with trace.open() as samples:
        rows = csv.reader(samples)
        next(rows)
        for values in rows:
            t, con, par, feed, drop, loss = map(float, values)
            assert abs(feed-(con-par)) < 1e-17, values
            assert math.isclose(drop, 3e-3*par, rel_tol=1e-13), values
            assert math.isclose(loss, drop*par, rel_tol=1e-13), values
    check(run(contacts, "tran.method=trap", method="trap"), "feed", tail_current, 6e-14)
    check(run(contacts, "tran.atol=1e-12", "tran.rtol=1e-9"), "feed", tail_current, 1e-15)

# Retain a nonzero DC bias drop smaller than half an ulp at both pins.
leak = """V1 s 0 1
Ra s tap 500
Rvia tap a 10u
Rleak a 0 300G
C1 a 0 10f
.tran to=10p method=bdf rtol=1e-7 atol=1e-10
.measure first i(Rvia) at=0
.measure last i(Rvia) at=10p
.measure quiet i(C1) at=10p
"""
# Without the low word in the slope solve a DC leakage becomes a
# fictitious -3.33 pA discharge. A monotone ramp can even report
# a negative-current crossing on a one-pole network. Check without
# any resistor probe helping the current error estimate.
ramp = """V1 s 0 pwl(0 0 10p 0 20p 1)
Ra s tap 500
Rvia tap a 10u
C1 a 0 10f
.tran to=200p method=bdf rtol=1e-7 atol=1e-10
.measure cap i(C1) at=115p
.measure loss p(C1) at=115p
.measure lowest i(C1) min from=100p
.measure false_alarm i(C1) fall=1 level=-5p from=100p
"""
tau = 500.00001 * 10e-15
tail_current = 1e-3 * -math.expm1(-10e-12/tau) * math.exp(-95e-12/tau)
for method in ("bdf", "trap"):
    row = run(leak, "tran.method="+method, method=method)
    for key in ("first", "last"):
        check(row, key, 1/(300e9+500+1e-5), 1e-16)
    check(row, "quiet", 0, 1e-16)
    row = run(ramp, "tran.method="+method, method=method, status="incomplete")
    check(row, "cap", tail_current, 1e-13)
    check(row, "loss", tail_current*(1-500.00001*tail_current), 1e-13)
    assert row["results"]["lowest"]["value"] >= -1e-13
    assert row["results"]["false_alarm"]["status"] == "no_crossing_in_window"
