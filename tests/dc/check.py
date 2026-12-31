"""Run python3 tests/dc/check.py out/mirch to exercise DC proofs and failures."""

import itertools
import json
import math
from pathlib import Path
import subprocess
import sys

import stacks
import sweep


def run(binary, deck, expected=None, error=None, *, rel_tol=1e-10, abs_tol=1e-13):
    proc = subprocess.run([binary, "--generic", "-"], text=True, input=deck,
                          capture_output=True, timeout=10)
    data = json.loads(proc.stdout)
    if error is not None:
        if proc.returncode <= 0 or data["solve"] != "failed" or data["error"]["code"] != error:
            raise AssertionError(f"expected {error}, got {data}")
        return data["error"]
    if proc.returncode or data["status"] != "ok":
        raise AssertionError(f"{deck[:150]} ... {proc.stderr}")
    for name, target in expected.items():
        measured = data["results"][name]["value"]
        if not math.isclose(measured, target, rel_tol=rel_tol, abs_tol=abs_tol):
            raise AssertionError(f"{name} measured {measured} expected {target}")
    return data["stats"]


def chain(stages, drive, modulation):
    parts = ["VDD rail 0 1.8", f"Vin n0 0 {drive}",
             f".model mn nmos (level=1 vto=0.45 kp=200u lambda={modulation})",
             f".model mp pmos (level=1 vto=-0.45 kp=100u lambda={modulation})"]
    # Reverse declaration order to expose a single forward pass.
    for k in reversed(range(stages)):
        parts += [f"Mn{k} n{k+1} n{k} 0 0 mn w=1u l=180n",
                  f"Mp{k} n{k+1} n{k} rail rail mp w=2u l=180n"]
    parts += [".op"] + [f".measure v{k} v(n{k})" for k in range(1, stages+1)]
    return "\n".join(parts) + "\n"


def differential_steps(binary):
    # Choose the current first, invert Shockley's law, then add a known IR
    # drop. The split and unsplit resistors have exactly the same endpoints.
    thermal = 300.15 * 1.380649e-23 / 1.602176634e-19
    junction = 1.25 * thermal * math.log1p(0.75 / 2e-13)
    for sign in (-1, 1):
        i, v = sign * 0.75, sign * junction
        pins = "a 0" if sign > 0 else "0 a"
        base = f""".model dmod d (is=2e-13 n=1.25)
Vdrive in 0 {v+2048*i}
D1 {pins} dmod
"""
        probes = ".op\n.measure drop v(a)\n.measure supply i(Vdrive)\n"
        expected = {"drop": v, "supply": -i}
        whole = base + "R1 in a 2048\n"
        run(binary, whole + probes, expected)
        run(binary, base + "R1 in mid 768\nR2 mid a 1280\n" +
            probes + ".measure tap v(mid)\n", {**expected, "tap": v + 1280*i})
        # A second grounded network must also reach its own bias.
        run(binary, whole + f"""Vaux ref 0 {sign*4096}
R3 ref out 30k
R4 out 0 10k
""" + probes + ".measure out v(out)\n.measure aux i(Vaux)\n",
            {**expected, "out": sign*1024, "aux": -sign*4096/40000})

    # At -350 V the usual relative step test permits a 35 nV correction.
    # Reverse current is -IS, so the shunted divider rises by IS * 1 kOhm.
    run(binary, """.model dmod d (is=1e-15 n=1)
V1 in 0 -700
R1 in a 2k
R2 a 0 2k
D1 a 0 dmod
.op
.measure va v(a)
""", {"va": -350 + 1e-12}, rel_tol=1e-14)

    # All three channel terminals move about 1 kV together. At the root
    # Vgs=1 V, Vds=0.5 V, Id=KP*(Vgs-Vt)^2/2=100 uA. Bulk is inactive.
    run(binary, """.model mn nmos (level=1 vto=0.5 kp=800u)
Vbase ref 0 1000
Vdrain bias ref 0.7
Vgate ctrl ref 1.1
Rd bias d 1k
Rg ctrl g 1k
Rs s ref 1k
M1 d g s 0 mn
.op
.measure vgs v(g,s)
.measure vds v(d,s)
.measure supply i(Vdrain)
""", {"vgs": 1, "vds": 0.5, "supply": -1e-4})


def junction_seed(binary):
    # Invert an antiparallel pair, including its resistive load. A floating
    # source fixes the offset between two free nodes throughout the shift.
    scale = 1.25 * 300.15 * 1.380649e-23 / 1.602176634e-19
    v = -scale * math.asinh(1e-4 / (2 * 2e-13))
    total = -1e-4 + v/47000
    for shift in (0, 10, -100, 1500):
        run(binary, f""".model dmod d (is=2e-13 n=1.25)
Vdrive in ref {v+0.25+12000*total}
R1 in tap 12k
Voffset tap a 0.25
R2 a ref 47k
D1 a ref dmod
D2 ref a dmod
Vshift ref 0 {shift}
.op
.measure drop v(a,ref)
.measure tap v(tap,ref)
.measure load i(Voffset)
.measure ground i(Vshift)
""", {"drop": v, "tap": v+0.25, "load": total, "ground": 0})

    # Two equal diodes in series cannot both start unbiased while preserving
    # their total voltage. Each drops half the imposed voltage at the root.
    run(binary, """.model dmod d (is=2e-13 n=1.25)
Vdrive in ref 1.25
Vshift ref 0 1600
D1 in a dmod
D2 a ref dmod
.op
.measure drop v(a,ref)
.measure supply i(Vdrive)
""", {"drop": 0.625, "supply": -2e-13 * math.expm1(0.625/scale)})

    # A genuinely imposed overvoltage must still fail at full bias.
    run(binary, """.model dmod d (is=2e-13 n=1.25)
V1 a 0 100
D1 a 0 dmod
.op
.measure supply i(V1)
""", error="E_DEVICE")


def sub_ulp_drops(binary):
    # At 1024 V both endpoints round to 1024 in binary64. Directly probing
    # their difference must still recover 2 ohm * 4 fA. At this magnitude
    # half the downward spacing of 64-bit-significand voltages is 2^-55 V.
    load = """V1 in 0 1024
R1 in b 2
I1 b 0 4f
E1 diff 0 in b 1
G1 0 gout in b 1
R2 gout 0 1
.op
.measure vi v(in)
.measure vb v(b)
.measure drop v(in,b)
.measure supply i(V1)
.measure diff v(diff)
.measure gout v(gout)
"""
    stats = run(binary, load, {"vi": 1024, "vb": 1024, "drop": 8e-15,
                               "supply": -4e-15, "diff": 8e-15, "gout": 8e-15},
                abs_tol=2**-55, rel_tol=0)
    if stats["method"] != "op-refined":
        raise AssertionError(f"expected extended precision on 8 fV drop {stats}")

    # Full reverse saturation through 1.5 ohm. The same drop must drive
    # the nonlinear balance and appear in the requested differential.
    run(binary, """.model dmod d (is=3.45p n=1)
V1 in 0 -1024
R1 in b 1.5
D1 b 0 dmod
.op
.measure drop v(b,in)
.measure supply i(V1)
""", {"drop": 1.5 * 3.45e-12, "supply": 3.45e-12}, abs_tol=2**-55)

    # One binary64 ulp at the drain changes the contact current by
    # 11.1 pA. Only the actual drop gives 10 pA. Starting the transient
    # also requires the rounded state to fit the transient KCL budget.
    contact = """V1 in 0 .7
R1 in out 10u
I1 out 0 10p
C1 out 0 2f
"""
    run(binary, contact+".op\n.measure drop v(in,out)\n.measure current i(V1)\n",
        {"drop": 1e-16, "current": -1e-11}, abs_tol=0)
    # At 1 pV the single feed now keeps an independent branch current.
    run(binary, contact+""".tran to=2p maxstep=1p rtol=1e-6 atol=1e-12
.measure drop v(in,out) at=2p
.measure current i(V1) at=0
.measure feed i(R1) at=2p
""", {"drop": 1e-16, "current": -1e-11, "feed": 1e-11}, abs_tol=0)
    # Two parallel contacts preserve the exact resistance but require
    # the original nodal formulation. Preserve its startup diagnostic.
    parallel = contact.replace("R1 in out 10u", "R1 in out 20u\nR2 in out 20u")
    for tol in ("1e-6", "1e-12"):
        report = run(binary, parallel+f""".tran to=2p maxstep=1p rtol=1e-6 atol={tol}
.measure out v(out) at=2p
.measure current i(V1) at=0
""", {"out": .7, "current": -1e-11}, abs_tol=0,
            error="E_RESIDUAL" if tol=="1e-12" else None)
        if tol == "1e-12":
            dc = report["dc"]
            assert dc["stage"] == "rounding" and dc["iterations"] == 0 and "update" not in dc, dc
            kcl = dc["residual"]
            rounded = math.ulp(0.7)/1e-5
            limit = 0.5 * (1e-15 + 1e-6 * (rounded + 1e-11))
            assert (kcl["name"], kcl["unit"]) == ("in", "A"), kcl
            assert math.isclose(kcl["value"], rounded-1e-11) and math.isclose(kcl["limit"], limit), kcl
            assert math.isclose(kcl["ratio"], (rounded-1e-11)/limit), kcl

    # The drop disappears again when even extended precision is exhausted.
    run(binary, load.replace("1024", "1e24"), error="E_CONVERGENCE")


def transient_handoff(binary):
    # Vds = 10 pA / 48 kS is smaller than one ulp of either endpoint.
    # Both the channel probe and the supply must carry the load at t=0.
    for sign, model in ((1, "nmos"), (-1, "pmos")):
        deck = f""".model sw {model}(vto={sign*2} kp=15)
Vdd rail 0 {sign*48}
Vg gate out {sign*10}
Msw rail gate out 0 sw w=400u l=1u
Rload out 0 4.8T
Cload out 0 1p
.tran to=1n method=METHOD
.measure start i(Msw) at=0
.measure supply i(Vdd) at=0
.measure end i(Msw) at=1n
"""
        current = sign*1e-11
        for method in ("bdf", "trap"):
            run(binary, deck.replace("METHOD", method),
                {"start": current, "supply": -current, "end": current}, abs_tol=1e-21)
        # An integrator without compensated channel drops must still refuse.
        run(binary, deck.replace("METHOD", "sdirk2"), error="E_RESIDUAL")

    # A voltage-controlled floating gate drives two 10 pA loads in
    # parallel at DC. Loading the controller defeats the leaf proof.
    floating = """.model sw nmos(vto=2 kp=15)
Vdd rail 0 48
Vref ref 0 sin(0 0.5 1k)
Vtri tri 0 pulse(-1 1 0 1u 1u 1n 3u)
Bgate gate top v={5*(1+tanh(12*(v(ref)-v(tri))))}
Msw rail gate top 0 sw w=400u l=1u
Rbleed top 0 4.8T
L1 top out 1u
C1 out 0 1p
Rload out 0 4.8T
.tran to=1n
.measure start i(Msw) at=0
.measure supply i(Vdd) at=0
.measure end i(Msw) at=1n
"""
    stats = run(binary, floating, {"start": 2e-11, "supply": -2e-11, "end": 2e-11},
                rel_tol=1e-6, abs_tol=0)
    assert stats["method"] == "bdf"
    run(binary, "Cgate gate top 2p\n"+floating, error="E_RESIDUAL")

    # The 10 V clamp drives two return paths. On release the
    # differential voltage decays through 2 ohm alone.
    clamp = """Rload cl g 2
Rreturn g 0 1Meg
Rg g s .02
Rtap s 0 1G
Cstore cl g 220u
.ic v(cl)=10
.tran to=1u
.measure start v(cl,g) at=0
.measure end v(cl,g) at=1u
"""
    g = 1e-6 + 1/(1e9+.02)
    amps = 10*g/(1+2*g)
    stats = run(binary, clamp, {"start": 2*amps, "end": 2*amps*math.exp(-1/440)})
    assert math.isclose(stats["ic"]["clamps"][0]["amps_to_ground"], -amps, rel_tol=1e-10)
    error = run(binary, clamp.replace("to=1u", "to=1u atol=1e-12 rtol=1e-7"),
                error="E_RESIDUAL")
    assert error["dc"]["stage"] == "rounding"

    # At startup the winding holds zero current. The closed switch then
    # feeds only Roff. A rounded 300 nV drop leaves ~2.92 fA of imbalance.
    for initial in (-6, 6):
        start = f"""Vg gate 0 5
.model sw sw(vt=2.5 ron=.05 roff=1e6)
S1 a out gate 0 sw
Roff a 0 1Meg
C1 out 0 47u ic={initial}
Rload out 0 10
L1 a 0 47u
.tran to=5n init=given
.measure tap v(a) at=0
.measure start v(out) at=0
.measure winding i(L1) at=0
.measure load i(Roff) at=0
"""
        tap = initial * 1e6/(1e6+.05)
        for method in ("sdirk2", "bdf", "trap"):
            run(binary, start.replace("to=5n", f"to=5n method={method}"),
                {"tap": tap, "start": initial, "winding": 0, "load": tap/1e6}, abs_tol=0)
        error = run(binary, start.replace("to=5n", "to=5n rtol=1e-12 atol=1e-12"),
                    error="E_RESIDUAL")
        dc = error["dc"]
        assert (dc["phase"], dc["stage"]) == ("initialization", "rounding"), dc
        check = dc["residual"]
        assert (check["name"], check["unit"]) == ("a", "A"), dc
        assert math.isclose(check["value"], (tap-initial)*20+tap*1e-6), dc
        assert math.isclose(check["limit"], .5*(1e-15+2e-12*abs(tap)*1e-6)), dc


def small_sources(binary):
    # No prescribed current. The 70 aA load and series sensor agreed
    # while the 10 microohm contact reported zero current and zero drop.
    run(binary, """V1 in 0 0.7
Rpdn in mid 10u
Vmeter mid b 0
Rload b 0 1e16
.op
.measure drop v(in,mid)
.measure feed i(Rpdn)
.measure load i(Rload)
.measure sense i(Vmeter)
.measure supply i(V1)
""", {"drop": 7e-22, "feed": 7e-17, "load": 7e-17, "sense": 7e-17, "supply": -7e-17},
        abs_tol=0)

    # No ammeter to anchor the current, and a contact whose grid at
    # one volt would look harmless against a 1 fA absolute floor.
    run(binary, """V1 rail 0 10
R1 rail load 1
R2 load 0 1e17
.op
.measure drop v(rail,load)
.measure feed i(R1)
.measure supply i(V1)
""", {"drop": 1e-16, "feed": 1e-16, "supply": -1e-16}, abs_tol=0)

    # A warm start must release the tiny supply current at zero.
    for grid in ("-.5 .5 .25", ".5 -.5 -.25", "1.27 -1.27 -1.27"):
        deck = f"""V1 rail 0 0
R1 rail load .31
R2 load 0 1e18
.dc V1 {grid}
.measure feed i(R1)
.measure supply i(V1)
"""
        proc = subprocess.run([binary, "--generic", "-"], text=True, input=deck,
                              capture_output=True, check=True, timeout=10)
        for point in json.loads(proc.stdout)["sweep"]["points"]:
            current = point["value"]/1e18
            for key, want in (("feed", current), ("supply", -current)):
                if not math.isclose(point["results"][key]["value"], want, rel_tol=1e-10):
                    raise AssertionError(f"stale {key} current at {point}")

    # A grounded source can also lose a sub-ulp endpoint when
    # correcting a warm start from the previous full-volt drive.
    deck = """V1 rail 0 0
R1 rail load 1k
R2 load 0 1k
.dc V1 1 1e-20 -1
.measure rail v(rail)
.measure load v(load)
"""
    proc = subprocess.run([binary, "--generic", "-"], text=True, input=deck,
                          capture_output=True, check=True, timeout=10)
    last = json.loads(proc.stdout)["sweep"]["points"][-1]
    assert last["value"] == 1e-20
    assert math.isclose(last["results"]["rail"]["value"], 1e-20), last
    assert math.isclose(last["results"]["load"]["value"], 5e-21), last

    # The imposed 100 aV is below the voltage equation floor. At 48 V
    # the pins round to the same binary64 value. Check the voltage, the
    # current and a separately reconstructed terminal charge.
    load = """Vcm n 0 48
Vtiny p n 1e-16
Rload p n 1
Cact p n 1p
.op
.measure drop v(p,n)
.measure load i(Vtiny)
"""
    run(binary, load, {"drop": 1e-16, "load": -1e-16}, abs_tol=0)
    bias = subprocess.run([binary, "bias", "-", "Cact", "--json"], text=True, input=load,
                          capture_output=True, timeout=10, check=True)
    terminal = json.loads(bias.stdout)["devices"]["Cact"]["terminals"]["p"]
    if not math.isclose(terminal["q"], 1e-28, rel_tol=1e-10):
        raise AssertionError(f"incorrect capacitor charge {terminal}")
    # The imposed offset is unresolved even in the wider representation.
    run(binary, load.replace("n 0 48", "n 0 1e22"), error="E_CONVERGENCE")

    run(binary, """Vrail in 0 1024
R1 in b 2
I1 b 0 4e-16
.op
.measure drop v(in,b)
.measure current i(Vrail)
""", {"drop": 8e-16, "current": -4e-16}, abs_tol=0)

    # A lone source between opposing resistor currents must reach the
    # probe, even if that signal is below the ULP of either load.
    run(binary, """Vpos high 0 2
Vbias rail 0 1
Vmeter tap rail 0
Rneg tap 0 1
Isignal 0 tap 1e-16
Rpos high tap 1
.op
.measure signal i(Vmeter)
""", {"signal": 1e-16}, abs_tol=0)


def weak_returns(binary):
    # The external divider balances leakage. Getting only the voltage
    # across the 1 mOhm shunt right does not locate either terminal.
    deck = Path(__file__).with_name("shunt.cir").read_text()
    v = .001 / (2 + .001 / 1e12)
    run(binary, deck, {"plus": v, "minus": -v, "drop": 2*v}, abs_tol=0)
    run(binary, deck.replace("Ra a 0 1t", "Ra z 0 1t").replace("Rb b 0 1t", ""),
        error="E_SINGULAR")
    # The same bias is the starting point of a transient. Both nodes
    # remain stationary when the drive and leakage are unchanged.
    run(binary, deck.split(".op")[0] + """Ca a 0 1p
Cb b 0 1p
.tran to=1n maxstep=10p
.measure initial v(a) at=0
.measure end v(b) at=1n
""", {"initial": v, "end": -v}, abs_tol=0)

    # A 1 uA load returns through 2 nS total at -500 V. The cubic
    # has the same unique operating point and a different slope.
    # A floating 1 V source instead gives b + (b-1) = -1000 V.
    for load, bias in (("Rret b 0 1G\nB1 b 0 I=1n*V(b)", -500),
                       ("Rret b 0 1G\nB1 0 b I=-4e-15*V(b)*V(b)*V(b)", -500),
                       ("Rret b 0 1G\nB1 b ref V=1\nR2 ref 0 1G", -499.5),
                       ("B1 b 0 I=2n*V(b)", -500),
                       ("G1 b 0 b 0 2n", -500)):
        run(binary, f"""I1 a 0 1u
Rwire a b 1u
{load}
.op
.measure bias v(b)
.measure drop v(a,b)
""", {"bias": bias, "drop": -1e-12}, abs_tol=0)

    # Change both arms of the return, insert an ammeter and read the
    # shunt with a differential amplifier. From the two return currents,
    # Va + Vb/2 = 100 mV and I_shunt = 1 A + Vb / (2 TOhm).
    run(binary, """I1 b a 1
Rlead x b 1m
Vammeter a x 0
Ra a 0 1t
Rb b 0 2t
Ibias 0 a 1e-13
Eread read 0 a b 30
.op
.measure plus v(a)
.measure minus v(b)
.measure shunt i(Vammeter)
.measure out v(read)
""", {"plus": .067, "minus": .066, "shunt": 1, "out": .03}, rel_tol=1e-12)

    # Two common voltages coupled by a 100 GOhm bridge. Values from
    # the independent rational solve in bench/verify/dc_returns.py.
    run(binary, """I1 b a 1
I2 d c .5
R0 a b .001
R1 c d .05
R2 a 0 1e12
R3 b 0 5e12
R4 c 0 1e12
R5 d 0 1e13
R6 b c 1e11
.op
.measure ma v(a)
.measure mb v(b)
.measure mc v(c)
.measure md v(d)
""", {"ma": .0015715460526315732, "mb": .0005715460526315747,
       "mc": .0007401315789473635, "md": -.024259868421052516})

    # Exercise sparse LU. Replacing a 1 Ohm shunt by a thousand short
    # sections must leave its ends at opposite signs.
    n = 1000
    wire = "".join(f"R{k} n{k} n{k+1} 1m\n" for k in range(n))
    run(binary, f"""Iload n0 n{n} 1
Ra n0 0 1t
Rb n{n} 0 1t
{wire}.op
.measure start v(n0)
.measure end v(n{n})
""", {"start": -1/(2+1e-12), "end": 1/(2+1e-12)})

    # Opposing independent currents must not erase the third source
    # before the solve, even with no group of interconnected nodes.
    for order in itertools.permutations(("Ia 0 p 1", "Ib p 0 1", "Ic 0 p 1e-16")):
        run(binary, "\n".join(order) + "\nRbias p 0 1e16\n.op\n.measure signal v(p)\n",
            {"signal": 1})

    # A nonlinear sensor with a prescribed operating point. The external
    # current equals the lead current, regardless of the bias voltage.
    thermal = 300.15 * 1.380649e-23 / 1.602176634e-19
    current = .1/1e12 + 1e-15*math.expm1(.1/thermal)
    run(binary, f"""I1 0 src {current}
Rlead src sensor .1
Rreturn sensor 0 1t
Da sensor 0 mod
.model mod d (is=1e-15 n=1)
.op
.measure bias v(sensor)
.measure diff v(src,sensor)
""", {"bias": .1, "diff": .1*current}, abs_tol=0)


def transistor_contacts(binary):
    # A DC common-mode shift must leave both the channel current and
    # the linearized transconductance unchanged. The implicit drain drop
    # is v = 0.1 - R*beta*v*(0.5 - v/2). Iterate the scalar load line,
    # whose slope magnitude is bounded by 5e-12 on [0, 0.1].
    lead, beta = 1e-6, 1e-5
    v = .1
    for _ in range(3):
        current = beta*v*(.5 - v/2)
        v = .1 - lead*current
    ac_current = beta*v/(1 + lead*beta*(.5-v))
    for sign, kind in ((1, "nmos"), (-1, "pmos")):
        for base, pins in ((48, "d g s"), (-1024, "s g d")):
            network = f"""Vbase s 0 {base}
Vdrain rail s {sign*.1}
Vgate g s {sign*.9} ac 1
Rlead rail d 1u
M1 {pins} s m
.model m {kind} (level=1 vto={sign*.4} kp=10u gamma=.25 phi=.6)
"""
            run(binary, network + """.op
.measure lead v(rail,d)
.measure vds v(d,s)
.measure supply i(Vdrain)
""", {"lead": sign*lead*current, "vds": sign*v, "supply": -sign*current}, abs_tol=0)
            run(binary, network + ".ac freq=1k\n.measure gain i(Vdrain) real\n",
                {"gain": -ac_current}, abs_tol=0)

        # At fixed gate and source, an off or saturated drain has an
        # affine current even if its voltage changes by hundreds of volts.
        for gate in (0, .51):
            sat = 100e-6*max(gate-.5, 0)**2/2
            target = (600 - 1000*sat)/(1 + .002*1000*sat)
            run(binary, f"""Vdd rail 0 {sign*1200}
Vgate in 0 {sign*gate}
Rd rail d 2k
Rs d 0 2k
M1 d in 0 0 m
.model m {kind} (level=1 vto={sign*.5} kp=100u lambda=.002)
.op
.measure out v(d)
""", {"out": sign*target}, rel_tol=1e-13)

    # At the intrinsic bipolar terminals Vbc is zero. Add the calculated
    # drop of the collector contact to the external voltage.
    vt = 300.15*1.38064852e-23/1.6021766208e-19
    forward = 1e-16*math.expm1(.65/vt)
    for sign, kind in ((1, "npn"), (-1, "pnp")):
        run(binary, f"""Vbase e 0 48
Vc c e {sign*(.65 + lead*forward)}
Vb b e {sign*.65}
Q1 c b e q
.model q {kind} (is=1e-16 bf=100 rc=1u)
.op
.measure collector i(Vc)
.measure base i(Vb)
""", {"collector": -sign*forward, "base": -sign*forward/100}, abs_tol=0)


def reverse_bipolar(binary):
    # With BR=1 and no Early effect, Ie/IS = r - f*(1+1/BF).
    # Invert the normalized junction law on both sides of its cubic knee.
    vt = 300.15*1.38064852e-23/1.6021766208e-19
    knee = math.exp(-3)
    r = knee*(3*vt/388)**3 - 1
    for sign, kind in ((1, "npn"), (-1, "pnp")):
        for beta, sat in ((5, 1e-14), (30, 1e-14), (100, 1e-12)):
            circuit = f"""Vc c 0 {sign*400}
Vb b 0 {sign*12}
Q1 c b e q
.model q {kind} (is={sat} bf={beta} re=.2)
.op
.measure base i(Vb)
.measure collector i(Vc)
.measure be v(b,e)
"""
            for load in (0, -1e-21, 1e-21):
                f = (r + load/sat)*beta/(beta+1)
                z = math.log1p(f) if 1+f >= knee else -3*(knee/(1+f))**(1/3)
                run(binary, f"Iload e 0 {sign*load}\n" + circuit,
                    {"base": -sign*sat*(r+f/beta), "collector": -sign*sat*(f-2*r),
                     "be": sign*(z*vt+.2*load)}, abs_tol=0, rel_tol=1e-12)

            # Even a wide voltage cannot resolve a 2e-32 V drop
            # at 12 V to the prescribed current's relative tolerance.
            run(binary, "Iload e 0 1e-31\n" + circuit, error="E_CONVERGENCE")


def main(binary):
    stacks.run(binary)
    sweep.run(binary)
    small_sources(binary)
    transistor_contacts(binary)
    reverse_bipolar(binary)
    weak_returns(binary)
    sub_ulp_drops(binary)
    transient_handoff(binary)
    differential_steps(binary)
    junction_seed(binary)
    for drive, modulation in [(0, 0), (1.8, 0.04)]:
        rails = {f"v{k}": (1.8-drive if k % 2 else drive) for k in range(1, 1025)}
        stats = run(binary, chain(1024, drive, modulation), rails)
        if stats["solves"] or stats["newton"]:
            raise AssertionError(f"unnecessary linear solves on unloaded CMOS chain {stats}")

    # The analog midpoint has both devices conducting. It cannot use the proof.
    stats = run(binary, chain(1, 0.9, 0.04), {"v1": 0.9})
    if not stats["solves"]:
        raise AssertionError("missed CMOS contention")
    # An off channel has zero current but cannot anchor the drain.
    run(binary, """Vg g 0 0
M1 d g 0 0 m
.model m nmos (level=1 vto=0.45)
.op
.measure v v(d)
""", error="E_SINGULAR")

    # A tiny drop on a large common mode can pass a matrix residual
    # check even though the physical resistor currents disagree.
    def divider(series, load):
        return f'''V1 in 0 1
R1 in out {series}
R2 out 0 {load}
.op
.measure supply i(V1)
'''
    run(binary, divider("1m", "1k"), {"supply": -1/1000.001})
    # These three drops formerly exceeded the precision of long double.
    for series, load, amps in [("1e-16", "1", 1), ("1u", "10g", 1e-10), ("1e-7", "1g", 1e-9)]:
        run(binary, divider(series,load)+".measure drop v(in,out)\n",
            {"supply": -amps, "drop": 1e-16}, abs_tol=0)
    for series, load in [("1e-35", "1"), ("1e-26", "10g"), ("1e-27", "1g")]:
        run(binary, divider(series,load), error="E_CONVERGENCE")

    # Redundant constraints still carry current. One 1 nF capacitor in
    # parallel with a series pair of 2 nF gives 2 A under a 1 V/ns ramp.
    caps = """V1 in 0 pwl(0 0 1n 1)
C1 in 0 1n
C2 a in 2n
C3 a 0 2n
.tran to=1n init=given
.measure initial i(V1) at=0
.measure end v(a) at=1n
"""
    run(binary, caps, {"initial": -2, "end": 0.5})
    run(binary, caps.replace("C3 a 0 2n", "C3 a 0 2n ic=1m"), error="E_IC")
    run(binary, """V1 in 0 5
L1 in a 100u ic=0
C1 a 0 2n ic=1
.tran to=1n init=given
.measure v v(a) at=0
.measure current i(L1) at=0
""", {"v": 1, "current": 0})
    for devices, code in [("V1 a 0 1\nV2 0 a -1", "E_SINGULAR"),
                          ("V1 a 0 1\nV2 a 0 2", "E_CONFLICT"),
                          ("C1 a 0 1n", "E_SINGULAR")]:
        run(binary, devices + "\n.op\n.measure v v(a)\n", error=code)

    # A single 1 mS -> 10 uS jump once produced near-unit backward
    # error on n2. The final, unshunted state has no load or rail drop.
    parts = ["Vhi src 0 1.2", "Rwire src rail 100", "Vin n0 0 0",
             ".model mn nmos (level=1 vto=.39 gamma=.1 kp=1m)",
             ".model mp pmos (level=1 vto=-.39 gamma=.1 kp=1m)"]
    for k in range(6):
        parts += [f"Mn{k} n{k+1} n{k} 0 0 mn w=1u l=180n",
                  f"Mp{k} n{k+1} n{k} rail rail mp w=1u l=180n"]
    parts += [".op", ".measure supply i(Vhi)"]
    expected = {"supply": 0}
    for k in range(1, 7):
        parts.append(f".measure v{k} v(n{k})")
        expected[f"v{k}"] = 1.2 if k % 2 else 0
    stats = run(binary, "\n".join(parts) + "\n", expected)
    assert stats["dc_shunt_attempts"] >= 4, stats
    if stats["worst_backward_error"] > 1e-10:
        raise AssertionError(f"inaccurate Newton correction accepted {stats}")


if __name__ == "__main__":
    main(sys.argv[1])
