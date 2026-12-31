"""Asymmetric drives, algebraic taps and a nominally unobserved RC region."""
import json
import math
import subprocess

DECK = """Va a 0 pwl(0 0 10p 0 20p 1 500p 1 510p 0)
Vb 0 b pwl(0 0 160p 0 190p -1 710p -1 740p 0)
Ra a t 400
R2 t y 900
R3 y t 1800
Rb z b 1000
Ca y 0 100f
Cb z 0 100f
Cm z y 50f
Cx x 0 1f
Rx a x 2.3k
.tran to=1n
.measure first v(y,z) rise=1 level=.25
.measure second v(y,z) fall=1 level=.25
.measure mid v(t) at=300p
.measure sample v(z) at=15p
.measure area v(y) integral from=12p to=400p
.measure peak v(y) max
"""
# Each path to a receiver is 1 kOhm. The common-mode response has
# tau=100 ps and the differential mode tau=200 ps. Keep units in ps.
RAMPS = [(10, 10, 1, 1), (160, 30, 1, -1), (500, 10, -1, -1), (710, 30, -1, 1)]


def voltage(t, leg=0, area=False):
    def ramp(a, w, tau):
        u = min(w, max(0, t-a))
        y = (u+tau*math.expm1(-u/tau)*math.exp(-(t-a-u)/tau))/w
        # Integrate tau*y' + y = ramp directly.
        return u*(t-a-u/2)/w - tau*y if area else y

    return sum((common*ramp(a, w, 100)+leg*diff*ramp(a, w, 200))/2
               for a, w, common, diff in RAMPS)


def forest(binary, check):
    def solve(deck, *args, success=True):
        proc = subprocess.run([binary, "-", *args], input=deck, capture_output=True, text=True, timeout=10)
        data = json.loads(proc.stdout)
        assert (proc.returncode == 0) == success, (deck, data)
        return data

    # A chain of zero-ohm joins spanning the input, tap and sense
    # points must preserve the pulse. A nonzero source between free
    # nodes and a conflicting rail must not be silently contracted.
    tied = DECK.replace("Ra a t", "Vzero a x0 0\nRa x0 t").replace(
        "Ca y 0", "Vstrap u y 0\nVsense tap u 0\nCsh tap y 1f\nRsh y u 1k\nCa tap 0")
    tied = tied.replace(".measure peak v(y)", ".measure peak v(tap)")
    actual = solve(tied, "--extract")
    base = solve(DECK, "--extract")
    assert actual["stats"]["method"] == "rc-forest"
    for key, value in actual["results"].items():
        assert abs(value["value"]-base["results"][key]["value"]) < 1e-14
    err = solve(tied+"Vforce x0 0 1\n", success=False)["error"]
    assert err["code"] == "E_CONFLICT", err

    # The source tree is deliberately backwards. The reference moves
    # at 2 V/ns, a at 3 V/ns and b at 1.5 V/ns. The cross resistor
    # draws from one child and delivers to the other, so its current
    # cancels at their parent. Observe all three signed source cuts.
    supplies = """Vdown ref b pwl(0 0 1n .5)
Vup a ref pwl(0 0 1n 1)
Vref 0 ref pwl(0 0 1n -2)
Rout a o 1k
Co o 0 1p
Rb b 0 2k
Rcross a b 10k
Rref ref 0 1k
.tran to=2n
.measure out v(o) at=500p
.measure drive i(Vup) at=500p
.measure back i(Vdown) at=500p
.measure all i(Vref) at=500p
.measure late i(Vref) at=2n
"""
    r = solve(supplies, "--extract")
    assert r["stats"]["method"] == "rc-forest", r["stats"]
    current = -3e-3*math.expm1(-.5)
    check(r["results"], "out", "V", 1.5-1e3*current, 1e-13)
    check(r["results"], "drive", "A", -current-75e-6, 1e-15)
    check(r["results"], "back", "A", 375e-6-75e-6, 1e-15)
    check(r["results"], "all", "A", 1.375e-3+current, 1e-15)
    check(r["results"], "late", "A", 2.75e-3-3e-3*math.expm1(-1)*math.exp(-1), 1e-15)

    # Capacitor current cancels inside a cut, but cannot be dropped
    # when a child meter separates its plates.
    cap = supplies+"Cplate a b 1p\n"
    row = solve(cap, "--extract")
    assert not row["stats"]["method"].startswith("rc-"), row["stats"]
    check(row["results"], "drive", "A", -current-75e-6-1.5e-3, 5e-8)
    outer = "\n".join(line for line in cap.splitlines() if
                      not line.startswith((".measure drive", ".measure back")))+"\n"
    row = solve(outer, "--extract")
    assert row["stats"]["method"] == "rc-forest", row["stats"]
    check(row["results"], "all", "A", 1.375e-3+current, 1e-15)

    def crossing(a, b):
        def high(t):
            return voltage(t, 1)-voltage(t, -1) >= .25
        assert high(a) != high(b)
        for _ in range(60):
            if high((a+b)/2) == high(a):
                a = (a+b)/2
            else:
                b = (a+b)/2
        return (a+b)/2 * 1e-12

    deck = DECK
    times = (10, 15, 20, 160, 180, 190, 412, 500, 505, 700, 730, 900)
    for i, t in enumerate(times):
        deck += f".measure tap{i} v(y,z) at={t}p\n"
    deck += ".end\n"
    row = solve(deck)
    assert row["stats"]["method"] == "rc-forest", row["stats"]
    assert row["stats"]["active_states"] == 3
    values = row["results"]
    check(values, "first", "s", crossing(20, 160), 1e-20)
    check(values, "second", "s", crossing(190, 500), 1e-20)
    check(values, "mid", "V", .6+.4*voltage(300, 1), 1e-10)
    check(values, "sample", "V", voltage(15, -1), 1e-10)
    for i, t in enumerate(times):
        check(values, f"tap{i}", "V", voltage(t, 1)-voltage(t, -1), 1e-10)

    area = (voltage(400, 1, True) - voltage(12, 1, True))*1e-12
    check(values, "area", "V*s", area, 1e-21)

    # A different integration scheme checks the overshoot.
    ref = solve(deck, "tran.method=bdf", "tran.rtol=1e-8", "tran.atol=1e-11")["results"]
    check(values, "peak", "V", ref["peak"]["value"], 1e-7)

    # Rewire just the skipped load. A capacitor which touches the measured
    # region must be retained even though its far side is never queried.
    linked = deck.replace("Cx x 0 1f", "Cx x y 50f")
    obs = solve(linked, "--extract")
    assert obs["stats"]["active_states"] == 4
    assert abs(obs["results"]["first"]["value"] - values["first"]["value"]) > 1e-12
    ref = solve(linked, "tran.method=bdf", "tran.rtol=1e-8", "tran.atol=1e-11")
    check(obs["results"], "first", "s", ref["results"]["first"]["value"], 1e-16)
    broken = solve(deck.replace("Rx a", "Rx open"), success=False)
    assert broken["error"]["code"] == "E_SINGULAR"
    loop_body = deck.replace("Rx a x 2.3k", "Rx a x 2.3k\nRextra x b 1k")
    loop = solve(loop_body)
    # X has two known supplies but shares no free node with a probe.
    assert loop["stats"]["method"] == "rc-forest" and loop["results"] == values
    observed = loop_body.replace(".end", ".measure divider v(x) at=35p\n.end")
    mesh = solve(observed, "--extract")
    assert mesh["stats"]["method"] == "rc-mesh", mesh
    ref = solve(observed, "tran.method=bdf", "tran.rtol=1e-8", "tran.atol=1e-11")
    check(mesh["results"], "divider", "V", ref["results"]["divider"]["value"], 2e-7)
    # A supply-current measurement spans all branches on the shared rail.
    load = solve(deck.replace(".end", ".measure rail i(Va) at=15p\n.end"))
    assert load["stats"]["method"] != "rc-forest"

    # At 15 ps the driver is 0.5 V. Its two branches charge the
    # coupled pair and the previously unobserved 2.3 ps load.
    sensed = deck.replace(".end", """.measure total i(Va) at=15p
.measure wire i(Ra) at=15p
.measure spur i(Rx) at=15p
.end""")
    measured = solve(sensed, "--extract")
    assert measured["stats"]["method"] == "rc-forest"
    drive = (.5-voltage(15, 1))/1000
    spur = -.23*math.expm1(-5/2.3)/2300
    for name, expected in (("total", -drive-spur), ("wire", drive), ("spur", spur)):
        check(measured["results"], name, "A", expected, 1e-15)
    flipped = sensed.replace("Va a 0", "Va 0 a").replace("20p 1 500p 1", "20p -1 500p -1")
    check(solve(flipped, "--extract")["results"], "total", "A", drive+spur, 1e-15)

    # With only a floating internal capacitor, the branch follows
    # its junction at all times. A resistor meter cannot load it.
    # A terminal injection, a second DC path or a grounded capacitor
    # each defeats that argument in a different way.
    stub = """Vd p 0 pwl(0 0 10p 1)
Rd p hub 1k
Rmeter hub stub 1k
Rring stub tap 3
Cfloat stub tap 7f
.tran to=200p
.measure branch i(Rmeter) at=20p
.measure ring i(Rring) at=20p
"""
    quiet = solve(stub, "--extract")
    for name in ("branch", "ring"):
        assert quiet["results"][name]["value"] == 0., quiet
    for extra, branch, ring in (
            ("Iout tap 0 2u", 2e-6, 2e-6),
            ("Iloop tap stub 1u", 0., 1e-6),
            ("Rreturn stub 0 1k", 1/3000, 0.),
            ("Creturn stub 0 50f", -10*math.expm1(-.1)*math.exp(-.1)/2000, 0.)):
        active = solve(stub+extra+"\n", "--extract")
        check(active["results"], "branch", "A", branch, 1e-15)
        check(active["results"], "ring", "A", ring, 1e-15)

    # The stored drop is 1e-21 V, invisible as a difference of two
    # node voltages on a 1 V rail. Check a tree and a pad-to-pad path.
    for extra, slope in (("", 0.), ("Rleak x 0 1e12", 1e-12)):
        contact = f"""V1 pad 0 1
Rcontact pad x 1e-12
{extra}
I1 x 0 1n
C1 x 0 1p
.tran to=1n
.measure into i(Rcontact) at=1n
.measure source i(V1) at=0
"""
        data = solve(contact, "--extract")
        assert data["stats"]["method"] == ("rc-mesh" if extra else "rc-forest")
        check(data["results"], "into", "A", 1e-9+slope, 5e-17)
        check(data["results"], "source", "A", -1e-9-slope, 5e-17)

    # Opposing currents of exactly 2^20 A leave zero at the pad.
    # A rounded reciprocal used to invent a violation (116 pA).
    balanced = """Va a 0 3
Vb b 0 8
R1 a 0 2.86102294921875u
R2 a b 4.76837158203125u
.tran to=1
.measure pad i(Va) at=0
.measure held i(Va) settled lower=-1e-11 upper=1e-11
.measure arm i(R1) at=0
"""
    for arm in ("R2 a b 4.76837158203125u", "R2 a t 2.86102294921875u\nR3 t b 1.9073486328125u"):
        values = solve(balanced.replace("R2 a b 4.76837158203125u", arm), "--extract")["results"]
        check(values, "arm", "A", 2**20, 1e-15)
        check(values, "pad", "A", 0, 1e-20)
        check(values, "held", "s", 0, 1e-20)

    # Equal slopes formed from different widths must stay equal even
    # in the presence of a faster unrelated launch. Moving one start
    # by 1e-20 s changes the width below the precision of a 3 s clock.
    for start, tail in (("", "6 2"), ("1e-20 0 ", "3 1")):
        ramps = f"""Va a 0 pwl(0 0 3 1)
Vb b 0 pwl(0 0 {start}{tail})
Vc c 0 pwl(0 0 3 5)
R1 a b 1p
.tran to=4
.measure arm i(R1) at=2
.measure end i(R1) at=3
.measure dummy v(c) at=0
"""
        if start:
            ramps += ".measure falls i(R1) fall=1 level=2n\n"
        row = solve(ramps, "--extract")
        check(row["results"], "arm", "A", 1e-8/9 if start else 0, 1e-20)
        check(row["results"], "end", "A", 0, 1e-20)
        if start:
            # 1e-20 A at a slope of 1e-8/9 A/s is 9 ps.
            check(row["results"], "falls", "s", 1.2, 9e-12)

    # Current through a contact flows into the receiving plate.
    # Reconstructing it from the two nearly equal absolute voltages
    # can lose all of that charge, even if the DC drop is exact.
    for shunt in ("", "Rleak b 0 1e18"):
        body = f"""V1 pad 0 pwl(0 0 1n 1)
Rdrv pad a 100k
Ca a 0 1p
Rcontact a b 1e-12
Cb b 0 1p
{shunt}
.tran to=10u
.measure received i(Rcontact) integral
.measure delivered i(V1) integral
.measure early i(Rcontact) at=1n
"""
        data = solve(body, "--extract")
        assert data["stats"]["method"] == ("rc-mesh" if shunt else "rc-forest")
        check(data["results"], "received", "C", 1e-12, 2e-23)
        check(data["results"], "delivered", "C", -2e-12, 2e-23)
        check(data["results"], "early", "A", -.001*math.expm1(-1/200), 1e-16)

    # A 1e-24 s time constant sees a 1 ns ramp. A step would
    # draw 1 TA. The actual peak C*dV/dt is 1 mA.
    ramp = """V1 p 0 pwl(0 0 1n 1)
R1 p x 1e-12
C1 x 0 1p
.tran to=2n
.measure charging i(R1) at=1n
.measure stored i(R1) integral
"""
    data = solve(ramp, "--extract")
    assert data["stats"]["method"] == "rc-forest"
    check(data["results"], "charging", "A", .001, 1e-15)
    check(data["results"], "stored", "C", 1e-12, 1e-24)

    # A fixed-to-fixed path may disappear from the free equations.
    # All three taps and the shunt still contribute to the driver.
    chain = """V1 pad 0 pwl(0 0 10p 1)
V2 ref 0 .25
Ra pad a 200
Rb b a 1e-6
Rc b ref 800
Rshunt pad 0 2k
.tran to=1n
.measure input i(V1) at=1n
.measure output i(V2) at=1n
.measure middle i(Rb) at=1n
.measure area i(Rc) integral
"""
    end = .75/1000.000001
    data = solve(chain, "--extract")
    assert data["stats"]["method"] == "rc-mesh" and not data["stats"].get("active_states"), data
    for name, value in (("input", -end-.0005), ("output", end), ("middle", -end)):
        check(data["results"], name, "A", value, 1e-15)
    check(data["results"], "area", "C", .745e-9/1000.000001, 1e-24)

    # A guard charged on every later ramp once allowed max < level <
    # v(at) on this one-pole response. Use the actual stationary point
    # during the final falling ramp for an independent peak prediction.
    pulses = """V1 a 0 pulse(-0.15772565 0.84227435 0 10p 10p 30p 100p)
R1 a tap 0.001
R2 tap y 1k
C1 y 0 12p
R3 a z 1000
C2 z 0 1f
.tran to=6000p
.measure peak v(y) max from=5900p
.measure here v(y) at=5948.4p
.measure edge v(y) rise=1 from=5900p level=0
"""
    tau = 1000.001*12  # ps
    decay = math.exp(-10/tau)
    phi = -math.expm1(-10/tau)*tau/10
    v = 0.
    for _ in range(60):
        v = 1 + (v*decay-phi)*math.exp(-30/tau)
        delay = tau*math.log1p((1-v)*10/tau)
        v = ((v-1)*decay+phi)*math.exp(-50/tau)
    data = solve(pulses + ".measure low v(0,y) min from=5900p\n.measure flat v(a) max from=5920p to=5930p\n")
    t = data["stats"]["extremum_at"]
    assert abs(t["peak"]-(5940+delay)*1e-12) < 1e-17 and t["peak"] == t["low"], t
    assert t["flat"] == float("5920e-12"), t
    row = data["results"]
    check(row, "peak", "V", .84227435-delay/10, 1e-8)
    assert row["peak"]["value"] + 1e-8 >= row["here"]["value"] > 0
    assert row["edge"]["value"] < 5948.4e-12

    # Both ramps last one clock tick. The RC peak is between ticks,
    # where no double can serve as a replayable timestamp. Keep its
    # full amplitude, including with the general graph realization.
    shift = 2**52
    for wire in ("R1 x y 1000", "R1 x via 900\nR2 via y 100"):
        sub_tick = f"""V1 x 0 pwl(0 0 {shift} 0 {shift+1} 1 {shift+2} 0)
{wire}
C1 y 0 1m
.tran to={shift+4}
.measure peak v(y) max
.measure left v(y) at={shift+1}
.measure right v(y) at={shift+2}
"""
        row = solve(sub_tick, "--extract")
        check(row["results"], "peak", "V", 1-math.log(2-1/math.e), 1e-12)
        assert "peak" not in row["stats"].get("extremum_at", {})
        assert max(row["results"][k]["value"] for k in ("left","right")) < .4

    invalid = """Va a 0 pwl(0 0 1m 1)
Vb b 0 pulse(0 1 1 1e-18 1e-18 1n 10n)
R1 a y 1k
C1 y 0 1u
R2 a w 10k
R3 b z 1k
C2 z w 1p
.tran to=1.2
.measure y v(y) at=1.1
"""
    assert solve(invalid, success=False)["error"]["code"] == "E_TIME_RESOLUTION"

    # Both sources change by exactly 1 V in binary64. Clipping their
    # common ramp half a ps in must not create a differential edge.
    quiet = """Va a 0 pwl(0 1.9 10p 2.9)
Vb b 0 pwl(0 2 10p 3)
Ra a y 100
Rb b z 100
Ca y 0 1f
Cm y z .1f
Cb z 0 1f
Rx a x 1k
Cx x 0 1f
.tran to=0.5p
.measure end v(z,y) at=.5p
.measure event v(z,y) fall=1 level=.1
"""
    for form in (quiet, quiet.replace("pwl(0 1.9 10p 2.9)", "pulse(1.9 2.9 0 10p 10p 20p 50p)")
                            .replace("pwl(0 2 10p 3)", "pulse(2 3 0 10p 10p 20p 50p)")):
        row = solve(form, success=False)
        assert row["stats"]["method"] == "rc-forest"
        assert row["results"]["event"]["status"] == "no_crossing_in_window", row
        assert row["results"]["end"]["value"] == 2.0-1.9
        grid = form.replace("Rx a x 1k\nCx x 0 1f\n", "")
        row = solve(grid, "--extract", success=False)
        assert row["stats"]["method"] == "coupled-pwl"
        assert row["results"]["event"]["status"] == "no_crossing_in_window", row
        assert row["results"]["end"]["value"] == 2.0-1.9

    # A tiny launch skew changes the slopes, but after both PWL
    # sources arrive their DC difference vanishes. Accumulating the
    # rounded widths instead gave a definite band violation at 2 ms.
    skew = ["Va a0 0 pwl(0 0 1m 1)", "Vb b0 0 pwl(0 0 10p 0 1m 1)"]
    for side in "ab":
        for k in range(1,26):
            skew.extend([f"R{side}{k} {side}{k} {side}{k-1} 1k", f"C{side}{k} {side}{k} 0 100f"])
    skew += [".tran to=2m", ".measure gap v(a25,b25) at=2m",
             ".measure held v(a25,b25) settled lower=-1e-17 upper=1e-17 from=1.9m"]
    row = solve("\n".join(skew)+"\n", "--extract")
    check(row["results"], "gap", "V", 0., 1e-18)
    check(row["results"], "held", "s", .0019, 1e-17)

    # The query opens far after an abrupt but resolved input. The
    # finite ramp leaves a difference of two aged ramp errors. Counting
    # them at their individual peaks sent this line to time integration.
    n = 256
    line = ["Va s0 0 pwl(0 0 1p 0 1.01p 1)"]
    for j in range(1, n+1):
        line += [f"R{j} s{j-1} s{j} 100", f"C{j} s{j} 0 10f"]
    line += [".tran to=45n", f".measure end v(s{n}) at=40n",
             f".measure start v(s{n}) at=0", f".measure mid v(s{n}) at=25n"]
    exact = solve("\n".join(line)+"\n", "--extract")
    assert exact["stats"]["method"] == "ladder-pwl", exact
    # Preserve the same network but split the first resistor to
    # force the general projection to recover the same answer.
    line[1] = "R1 s0 contact 99\nRcontact contact s1 1"
    row = solve("\n".join(line)+"\n", "--extract")
    assert row["stats"]["method"] == "rc-krylov", row["stats"]
    check(row["results"], "start", "V", 0., 1e-12)
    # A much sharper edge after the last sample changes neither the
    # selected method nor any prior observation, including t=0.
    later = "\n".join(line).replace("1.01p 1)", "1.01p 1 44.99999n 1 45n 0)")+"\n"
    replay = solve(later, "--extract")
    assert replay["stats"]["method"] == "rc-krylov" and replay["results"] == row["results"]
    initial = solve("\n".join(line[:-3]+[line[-2]])+"\n", "--extract")
    check(initial["results"], "start", "V", 0., 1e-12)
    for name, t in (("end", 40000), ("mid", 25000)):
        terms = []
        for k in range(n):
            angle = (2*k+1)*math.pi/(2*n+1)
            rate = 4*math.sin(angle/2)**2
            factor = 2*math.sin(n*angle)/((2*n+1)*math.tan(angle/2))
            terms.append(factor*math.exp(-rate*(t-1.01))*(-math.expm1(-rate*.01))/(rate*.01))
        check(row["results"], name, "V", 1-math.fsum(terms), 2e-10)
        check(exact["results"], name, "V", 1-math.fsum(terms), 2e-10)

    # A prescribed far plate injects C*dV/dt. The taps make C
    # singular without changing the analytic one-pole response. Include
    # a separate fixed-to-fixed capacitor that draws source current.
    for count, method in ((1, "rc-forest"), (57, "rc-krylov")):
        for drive in ("0", "ag"):
            deck = ["Va 0 ag pwl(0 0 10p 0 20p -1)", "Cs 0 ag 2p",
                    f"R1 {drive} y 1k", "Cx ag y 50f"]
            deck += [f"Rtap{j} tap{j} tap{j+1} 1k" for j in range(count-1)]
            deck.append(f"Rend tap{count-1} y 1k")
            if drive == "0":
                deck.append("Cy 0 y 100f")
            deck += [".tran to=400p", ".measure early v(y) at=15p",
                     ".measure high v(tap0) at=20p", ".measure late v(y) at=170p"]
            body = "\n".join(deck)+"\n"
            row = solve(body)
            if drive == "0":
                assert row["stats"]["method"] == method, row["stats"]
                sample = -5*math.expm1(-5/150)
                peak = -5*math.expm1(-10/150)
                tail = peak/math.e
            else:
                # Common drive follows exactly, including algebraic taps.
                assert row["stats"]["steps"] == 0
                sample, peak, tail = .5, 1, 1
            for key, value in (("early", sample), ("high", peak), ("late", tail)):
                check(row["results"], key, "V", value, 1e-10)
            if count==1:
                current = solve(body+".measure src i(Va) at=15p\n")
                assert current["stats"]["method"] not in ("rc-forest", "rc-krylov")
                # The 2 pF fixed capacitor alone draws 200 mA.
                assert abs(current["results"]["src"]["value"]) >= .2-1e-9

    # Bridge driven through two series 500 ohm resistors per arm.
    # By symmetry no current traverses the bridge resistor, even with
    # a very small resistance connecting the arm midpoints. Each
    # arm is 1 kOhm, feeding 200 fF through their parallel combination.
    for via in ("1u", "100", "1g"):
        bridge = f"""Va a 0 pwl(0 0 10p 1)
Ra a x 500
Rb a z 500
Rvia z x {via}
Rc x y 500
Rd y z 500
Cy y 0 200f
.tran to=200p
.measure edge v(y) rise=1 level=.5
.measure arm v(x,z) at=20p
.measure branch v(x) at=70p
"""
        row = solve(bridge, "--extract")
        assert row["stats"]["method"]=="rc-mesh"
        deficit = -10*math.expm1(-.1)
        check(row["results"], "arm", "V", 0., 1e-10)
        check(row["results"], "branch", "V", 1-.5*deficit*math.exp(-.6), 1e-10)
        check(row["results"], "edge", "s", (10+100*math.log(2*deficit))*1e-12, 1e-20)

    # Both endpoints of an independent load see equal and opposite
    # current. Dropping the unobserved side must leave the other side
    # unchanged. Include bias and exercise orientation and signs.
    pair = """Ra a 0 10
Rb b 0 20
Ca a 0 1p
Cb b 0 500f
Iload a b pulse(1m 11m 10p 1p 1p 100p 1n)
.tran to=200p
.measure a v(a) at=11p
"""
    delta=.01+.1*(1+10*math.expm1(-.1))
    check(solve(pair, "--extract")["results"], "a", "V", -delta, 1e-11)
    pair += ".measure b v(b) at=11p\n.measure ba v(b,a) at=11p\n"
    joined = solve(pair, "--extract")
    check(joined["results"], "b", "V", 2*delta, 1e-11)
    check(joined["results"], "ba", "V", 3*delta, 1e-11)

    # 100 aA in parallel with cancelling ampere-scale sources. The
    # 1.5 A ramp also tests normalization by a nonbinary mantissa.
    small = """I1 0 x pwl(0 1 1 2)
Is 0 x pwl(0 1e-16 1 2e-16)
I2 0 x pwl(0 .5 1 1)
I3 x 0 pwl(0 1.5 1 3)
R1 x 0 1e15
C1 x 0 1f
.tran to=3
.measure dc v(x) at=0
.measure ramp v(x) at=1
.measure hold v(x) at=3
"""
    row = solve(small, "--extract")
    assert row["stats"]["method"] == "rc-forest", row
    check(row["results"], "dc", "V", .1, 1e-13)
    check(row["results"], "ramp", "V", .1*(1+math.exp(-1)), 1e-13)
    check(row["results"], "hold", "V", .2+.1*math.expm1(-1)*math.exp(-2), 1e-13)

    # KCL is exactly zero despite the unequal ramp widths. Change
    # an endpoint by 10 zA, or a launch by 10 zs. The two different
    # perturbations produce opposite signals on this one-second pole.
    for first in ("0 0", "0 1e-20", "0 0 1e-20 0"):
        ramps = [f"I1 0 x pwl({first} 3 1)", "I2 0 x pwl(0 0 3 .5)", "I3 x 0 pwl(0 0 4 2)"]
        body = ["R1 x 0 1e15", "C1 x 0 1f", ".tran to=2",
                ".measure one v(x) at=1", ".measure two v(x) at=2"]
        if first == "0 0":
            body += [".measure hit v(x) rise=1 level=1e-6"]
        def verify(row, tolerance):
            if first == "0 0":
                assert row["results"]["hit"]["status"] == "no_crossing_in_window"
            for key, t in (("one", 1), ("two", 2)):
                step = -math.expm1(-t)
                ramp = t-step
                shift = {"0 0": 0., "0 1e-20": 1-ramp/3, "0 0 1e-20 0": -step/3+ramp/9}
                check(row["results"], key, "V", 1e-5*shift[first], tolerance)

        for order in (ramps, ramps[::-1]):
            row = solve("\n".join(order+body)+"\n", "--extract", success=first!="0 0")
            assert row["stats"]["method"] == "rc-forest", row
            verify(row, 2e-16)

        # A trace or an explicit method takes the same KCL data
        # through time integration. Force each path independently.
        for method in ("bdf", "trap", "sdirk2"):
            row = solve("\n".join(ramps+body)+"\n", "tran.method="+method,
                        "tran.maxsteps=5000", success=first!="0 0")
            assert row["stats"]["method"] == method, row
            verify(row, 1e-8)

    # Branch currents only cancel after reaching the common root.
    # KCL over all the free nodes eliminates Iab, Cf and all internal
    # resistors. During the ramp x' + x = 1 + 1e-5 t. On hold the RHS
    # is 1e-5. Change the elimination order and the injection point.
    bridge = """Rhub x 0 1e15
Ra x a 1
Rb x b 1
Iab b a pwl(0 0 1 1)
Is 0 x pwl(0 0 1 1e-20)
Vag ag 0 pwl(0 0 1 1)
Cx ag x 1f
Cf a b 1f
.tran to=3
.measure ramp v(x) at=1
.measure hold v(x) at=3
"""
    value = 1 - (1-1e-5)*math.exp(-1)
    loop = "Rxa a r 1.911\nRxb r b 1.292\nRxy r x 2.711\n"
    for extra, solver in (("", "rc-forest"), (loop, "rc-mesh")):
        for taps in (0, 46):
            pad = ""
            if taps:
                pad = "".join(f"Rtap{i} t{i} t{i+1} 1k\n" for i in range(taps-1))
                pad += f"Rend t{taps-1} a 1k\n"
            pad += f".measure port v({'t0' if taps else 'a'}) at=0\n"
            for pin in ("x", "a"):
                row = solve(bridge.replace("Is 0 x", "Is 0 "+pin)+extra+pad, "--extract")
                method = ("rc-mesh-krylov" if extra else "rc-krylov") if taps else solver
                assert row["stats"]["method"] == method, row
                check(row["results"], "ramp", "V", value, 1e-12)
                check(row["results"], "hold", "V", (value-1e-5)*math.exp(-2)+1e-5, 1e-12)

    # The other ports of a floating loop need no simulation if only
    # the hub is probed. Even an imbalanced bridge cannot change the
    # crossing. A single extra grounded capacitor invalidates the cut.
    forks = ["Rhub x 0 1e15", "Is 0 x pwl(0 0 1 1e-20)", "Vag ag 0 pwl(0 0 1 1)",
             "Cx ag x 1f", ".tran to=3", ".measure ramp v(x) at=1",
             ".measure cross v(x) rise=1 level=.632122"]
    for i in range(24):
        forks += [f"Ra{i} x a{i} {1+.1*i}", f"Rb{i} x b{i} {2+.01*i}", f"Cf{i} a{i} b{i} 1f",
                  f"Iab{i} b{i} a{i} pwl(0 0 1 1)", f"Rm{i} a{i} b{i} {1+.14*i}"]
    row = solve("\n".join(forks)+"\n")
    assert row["stats"]["active_states"] == 1
    check(row["results"], "ramp", "V", value, 1e-12)
    check(row["results"], "cross", "s", .99999391763315282, 1e-12)

    # Currents incident on single-port components move to the port,
    # including nested blocks. Inter-block currents still transfer.
    net = """R1 x 0 1k
R2 y 0 3k
Rx x a 2k
Ry y b 4k
Cx x 0 1p
Cy y 0 1p
Ra a c 1k
Rb a d 1k
Rc c d 1k
Cc c d 2p
I1 c b 1m
I2 0 d 2m
.tran to=50n
.measure x v(x) at=0
.measure y v(y) at=0
.measure d v(x,y) at=35n
"""
    for add, states in (("", 2), ("Cg c 0 10f\n", 5),
                        ("Cback c b 10f\n", 6), (".measure tap v(d) at=0\n", 5)):
        row = solve(net+add, "--extract")
        assert row["stats"]["active_states"] == states, row
        for name, want in (("x", 1.), ("y", 3.), ("d", -2.)):
            check(row["results"], name, "V", want, 1e-11)
    assert solve(net.replace("Rx x", "Rx open"), "--extract", success=False)["error"]["code"] == "E_SINGULAR"

    # Monitor both a known rail and its drop without adding the
    # other supply branches to the solve. An independent input pad
    # changes inside the measurement window, but drives no loads.
    rail = """Vdd pad 0 1
Vcontrol 0 clk pwl(0 0 20p 0 24p -1)
R1 pad y 10
C1 y 0 1p
R2 pad x 40
C2 x 0 25p
Iload y 0 pulse(1m 11m 10p 1p 1p 100p 1n)
.tran to=200p
.measure bias v(pad) at=70p
.measure input v(clk) rise=1 level=.5
.measure early v(clk,pad) at=21p
.measure sag v(pad,y) at=11p
.measure low v(y,pad) at=11p
.measure gap v(clk,y) at=23p
"""
    row = solve(rail, "--extract")
    assert row["stats"]["method"] == "rc-forest" and row["stats"]["active_states"] == 1
    for name, expected in (("bias", 1.), ("early", -.75), ("sag", delta), ("low", -delta),
                           ("gap", .75-.89+10*.1*math.exp(-1.2)*math.expm1(-.1))):
        check(row["results"], name, "V", expected, 1e-11)
    check(row["results"], "input", "s", 22e-12, 1e-22)

    # A 191-pin bus with independently timed launches at opposite ends.
    # Grounded conductances are identical (some split between two vias).
    # The path Laplacian of the mutual plates has known cosine modes.
    # There are more modes than the largest allowed reduction.
    count = 191
    bus = ["Va a 0 pulse(0 1 5p 10p 8p 20p 80p)",
           "Vb 0 b pulse(0 .6 20p 10p 8p 20p 80p)"]
    for i in range(count):
        source = "a" if i == 0 else "b" if i == count-1 else "0"
        bus.append(f"C{i} n{i} 0 5f")
        if i % 3:
            bus.append(f"R{i} n{i} {source} 1k")
        else:
            bus.extend(f"R{i}_{side} n{i} {source} 2k" for side in range(2))
        if i:
            bus.append(f"Cc{i} n{i} n{i-1} 10f")
    bus += [".tran to=360p", ".measure fifth v(n0) rise=5 level=.5"]
    samples = [(0, 12), (1, 15), (count-2, 30), (count-1, 37),
               (1, 49), (4, 72), (0, 189), (count-1, 330), (0, 360)]
    for i, (node, t) in enumerate(samples):
        bus.append(f".measure v{i} v(n{node}) at={t}p")

    def exact(node, t):
        def pulse(t, tau):
            def segment(age, width):
                if age <= 0:
                    return 0
                dt = min(width, age)
                return (dt + tau*math.expm1(-dt/tau)*math.exp((dt-age)/tau))/width
            return sum(segment(t-j*80, 10)-segment(t-j*80-30, 8) for j in range(5))

        total = 0
        for k in range(count):
            angle = math.pi*k/count
            tau = 5 + 20*(1-math.cos(angle))
            forcing = pulse(t-5, tau) - (-1)**k*.6*pulse(t-20, tau)
            total += (2 if k else 1)*math.cos((node+.5)*angle)*math.cos(.5*angle)*forcing
        return total/count

    bus.append(".measure ready v(n0) settled lower=.5 to=355p")
    body = "\n".join(bus)+"\n"
    row = solve(body)
    assert row["stats"]["method"] == "rc-krylov", row["stats"]
    assert row["stats"]["active_states"] == count
    for i, (node, t) in enumerate(samples):
        check(row["results"], f"v{i}", "V", exact(node, t), 2e-10)
    t = row["results"]["fifth"]["value"]*1e12
    assert 325 < t < 355 and abs(exact(0, t)-.5) < 2e-9, t
    check(row["results"], "ready", "s", t*1e-12, 1e-21)
    assert solve(body, "tran.method=bdf")["stats"]["method"] == "bdf"
    # A response whose compression alone exceeds the requested budget
    # must be recomputed on the sampled path, even under --extract.
    strict = body.split(".tran")[0]+".tran to=19p atol=1e-14\n.measure tap v(n0) at=12p\n"
    replay = solve(strict, "--extract")
    assert replay["stats"]["steps"] > 0
    check(replay["results"], "tap", "V", exact(0, 12), 1e-5)

    # A one-mode proposal rounds this weak victim to zero. Its actual
    # excursion near 10 ps is (1-exp(-1))*Cc/Ca, above the threshold.
    # Empty pole sets still carry the full residual uncertainty.
    tiny = "Va a 0 pwl(0 0 10p 1)\nRa a x 1k\nCa x 0 10f\nRy y 0 1k\nCc x y 1e-29\n"
    tiny += "".join(f"R{i} tap{i} tap{i+1} 1k\n" for i in range(46))
    tiny += "Rend tap46 x 1k\n.tran to=100p\n.measure event v(y) rise=1 level=1e-16\n"
    tiny += ".measure port v(tap0) at=0\n"
    row = solve(tiny, success=False)
    assert row["results"]["event"]["status"] == "uncertain_crossing", row

    # Each 80 ps cycle uses one spatial direction, even when absolute
    # timestamps round the width of synchronized ramps differently.
    amps = [1, .6, .7, .8, .9]
    train = []
    for i, amp in enumerate(amps):
        train += [f"V{i} a{i} 0 pulse(0 {amp} 5p 10p 8p 20p 80p)",
                  f"R{i} a{i} x{i} 1k", f"C{i} x{i} 0 5f"]
        if i:
            train.append(f"Cm{i} x{i} x{i-1} 10f")
    train += [f"Rt{i} t{i} t{i+1} 1k" for i in range(43)]
    train += ["Rend t43 x0 1k", ".measure quiet v(t0) at=0"]
    train += [".tran to=960p"] + [f".measure p{i} v(x{i}) at=905p" for i in range(5)]
    row = solve("\n".join(train)+"\n")
    assert row["stats"]["method"] == "rc-krylov", row["stats"]
    # Sum KCL over all five loads. Mutual currents cancel identically.
    def lag(age):
        return 5/10*math.exp(-(age-10)/5)*(-math.expm1(-10/5))
    end = 0
    for i in range(12):
        end *= math.exp(-5/5)
        sample = 1-lag(20)+end*math.exp(-20/5)
        high = 1-lag(30)+end*math.exp(-30/5)
        end = ((high-1)*math.exp(-8/5)+5/8*(-math.expm1(-8/5)))*math.exp(-37/5)
    assert abs(sum(r["value"] for r in row["results"].values())-sample*sum(amps)) < 1e-10

    # A quiet receiver leaves its band BETWEEN source corners and
    # returns. After the 10 ps ramp, v(z) = (B*u-A*u²)/2 for
    # u = exp(-(t-10)/200), t in ps. Both segment ends are in range.
    a = -math.expm1(-.1)/.1
    b = -math.expm1(-.05)/.05
    peak = b*b/(8*a)
    when = (10-200*math.log((b-math.sqrt(b*b-.8*a))/(2*a)))*1e-12
    glitch = f"""Va a 0 pwl(0 0 10p 1)
Ra a y 1k
Rb z 0 1k
Ca y 0 100f
Cb z 0 100f
Cm y z 50f
.tran to=1n
.measure ready v(z) settled lower=-.01 upper=.1
.measure final v(z) settled lower=.04
.measure before v(z) settled upper=.1 to=40p from=5p
.measure inside v(z) settled upper=.1 from=800p
.measure touch v(z) settled upper={peak:.17g}
.measure recovered v(z) settled lower=.04 upper=.1 to=350p
"""
    uniform = solve(glitch+".measure supply i(Va) min\n", success=False)
    assert uniform["stats"]["method"] == "coupled-pwl"
    check(uniform["results"], "ready", "s", when, 1e-20)
    assert uniform["results"]["touch"]["status"] == "uncertain_settling"
    row = solve(glitch.replace("Ra a y 1k", "Ra a tee 700\nRa2 tee y 300"), success=False)
    assert row["stats"]["method"] == "rc-forest"
    result = row["results"]
    check(result, "ready", "s", when, 1e-20)
    check(result, "recovered", "s", when, 1e-20)
    check(result, "before", "s", 5e-12, 1e-23)
    check(result, "inside", "s", 8e-10, 1e-22)
    assert result["touch"]["status"] == "uncertain_settling", row
    assert result["final"]["status"] == "not_settled", row

    # A series reduction must stop for independent current, storage
    # and a voltage probe. The open end reads the capacitor voltage.
    # Adding a return makes a divider and changes its time constant.
    # A ramp of 2 mA at the 250 ohm tap adds 0.5 V at the Thevenin port.
    for mesh in (False, True):
        for reverse in (False, True):
            path = ["Vdrive w0 0 pwl(0 0 10p 1)", "Iinject 0 w250 pwl(0 0 10p 2m)",
                    "Cstore w1000 0 100f", "Rend w1000 z 1k", ".tran to=70p",
                    ".measure port v(z) at=70p", ".measure tap v(w750) at=70p"]
            if mesh:
                path.append("Rload z 0 1k")
            for i in range(1000):
                a, b = (i+1, i) if reverse else (i, i+1)
                path.append(f"R{i} w{a} w{b} 1")
            if reverse:
                path.reverse()
            row = solve("\n".join(path)+"\n", "--extract")
            assert row["stats"]["active_states"] == 4, row
            assert row["stats"]["method"] == ("rc-mesh" if mesh else "rc-forest"), row
            tau = 200/3 if mesh else 100
            y = (1 if mesh else 1.5)*(1+tau/10*math.expm1(-10/tau)*math.exp(-60/tau))
            check(row["results"], "port", "V", y/2 if mesh else y, 1e-11)
            check(row["results"], "tap", "V", y+.25*(1.5-y), 1e-11)

    # The short falling edge on the long wire demands more modes
    # after the first rise has already been counted. Every plateau
    # lasts over 36 slow time constants. The integral deficit is the
    # Elmore moment sum of R_i times all downstream capacitances.
    n = 1024
    wire = ["Va a 0 pwl(0 0 10p 1 1500p 1 1500.01p 0 3000p 0 3010p 1)",
            "Rb a b 10", "Cb b 0 1p",
            ".tran to=4500p maxsteps=40", ".measure other v(b) integral"]
    prev = "a"
    for i in range(n):
        wire += [f"R{i} {prev} w{i} {1000/n}", f"C{i} w{i} 0 {100/n}f"]
        prev = f"w{i}"
    wire += [f".measure area v({prev}) integral", f".measure first v({prev}) rise=1 level=.5",
             f".measure second v({prev}) rise=2 level=.5"]
    row = solve("\n".join(wire)+"\n")
    assert row["stats"]["method"] == "rc-krylov", row["stats"]
    result = row["results"]
    check(result, "other", "V*s", (2990.005-10)*1e-12, 1e-21)
    check(result, "area", "V*s", (2990.005-50*(n+1)/n)*1e-12, 1e-20)
    check(result, "second", "s", result["first"]["value"]+3e-9, 1e-20)

    # Ten 1 kΩ arms meet at a single 1 pF hub. The uncharged taps
    # make the storage matrix rank one. Distinct overlapping launches
    # plus a pulse of current give eleven independent drive patterns.
    star = ["Ch h 0 1p", "Iload 0 h pulse(0 2m 9p 4p 4p 1n 3n)"]
    for i in range(10):
        star.append(f"Vs{i} s{i} 0 pulse(0 {1 if i%3 else -1} {i+1}p 6p 6p 1n 3n)")
        prev = f"s{i}"
        for j in range(8):
            node = "h" if j == 7 else f"e{i}_{j}"
            star.append(f"Rs{i}_{j} {prev} {node} 125")
            prev = node
    star.append(".tran to=200p")
    samples = (2, 9, 11, 25, 55, 170)
    for t in samples:
        for tag, pins in (("rail", "h"), ("diff", "h,s0"), ("neg", "s0,h"), ("same", "h,h")):
            star.append(f".measure {tag}{t} v({pins}) at={t}p")
    row = solve("\n".join(star)+"\n")
    assert row["stats"]["method"] == "rc-mesh-krylov" and "reciprocity" in row["stats"]["dispatch"]

    def charged(t, start, width):
        length = max(0, min(width, t-start))
        return (length+100*math.expm1(-length/100)*math.exp(-(t-start-length)/100))/width

    def ideal(t):
        return .2*charged(t, 9, 4)+sum((1 if i%3 else -1)*charged(t, i+1, 6) for i in range(10))/10

    for t in samples:
        hub = ideal(t)
        rail = -min(1, (t-1)/6)
        for tag, target in (("rail", hub), ("diff", hub-rail), ("neg", rail-hub), ("same", 0.)):
            check(row["results"], f"{tag}{t}", "V", target, 1e-11)

    # The same 11 independent drives can be observed through either
    # side. Five taps used to exhaust a fixed receiver quota. Observe
    # all ten arm ends, plus another internal tap on every arm, to
    # make a projection per drive cheaper than one per receiver.
    for count in (5, 20):
        taps = [s for s in star if not s.startswith(".measure")]
        for i in range(count):
            taps.append(f".measure tap{i} v(e{i%10}_{i//10}) at=11p")
        taps.append(".measure area v(h) integral")
        row = solve("\n".join(taps)+"\n", "--extract")
        assert row["stats"]["method"] == "rc-mesh-krylov", row
        assert ("reciprocity" in row["stats"]["dispatch"]) == (count == 5)
        for i in range(count):
            supply = (1 if (i%10)%3 else -1)*min(1, (10-i%10)/6)
            v = supply+(ideal(11)-supply)*(1+i//10)/8
            check(row["results"], f"tap{i}", "V", v, 1e-11)

    # Hold the two ends of each arm and ask for the whole state on
    # three common clocks. Repeated readings share a state. Preserve
    # the earlier continuous calculation when an integral is present.
    batch = [s for s in star if not s.startswith(".measure")]
    for t in (11, 25, 170):
        for i in range(10):
            batch += [f".measure mid{i}_{t} v(e{i}_3) at={t}p",
                      f".measure diff{i}_{t} v(e{i}_1,e{i}_5) at={t}p"]
    data = solve("\n".join(batch)+"\n", "--extract")
    assert data["stats"]["method"] == "rc-snapshot", data
    for t in (11, 25, 170):
        for i in range(10):
            supply = (1 if i%3 else -1)*min(1, (t-i-1)/6)
            check(data["results"], f"mid{i}_{t}", "V", (supply+ideal(t))/2, 1e-11)
            check(data["results"], f"diff{i}_{t}", "V", (supply-ideal(t))/2, 1e-11)

    # More than 256 distinct knots across the pads. Sum the KCL rows
    # to cancel every coupling, leaving a known 1 ns common mode. A
    # partially switched pad and a large common bias exercise the
    # instantaneous DC contribution to a differential reading.
    bus = ["Vref ref 0 1e9"]
    lanes = 136
    for i in range(lanes):
        bus += [f"V{i} a{i} 0 pulse(1e9 1000000001 {1+2*i}p .5p .5p 2n 5n)",
                f"R{i} a{i} y{i} 1k", f"C{i} y{i} 0 1p"]
        if i:
            bus.append(f"Cc{i} y{i} y{i-1} {i}f")
    bus.append(".tran to=400p")
    for j, t in enumerate((267.123, 400)):
        for i in range(lanes):
            bus.append(f".measure at{j}y{i} v(y{i},ref) at={t}p")
            bus.append(f".measure at{j}r{i} i(R{i}) at={t}p")
    data = solve("\n".join(bus)+"\n", "--extract")
    assert data["stats"]["method"] == "rc-snapshot", data["stats"]
    for j, t in enumerate((267.123, 400)):
        def common(dt):
            w = min(.5, max(0, dt))
            return (w+1000*math.expm1(-w/1000)*math.exp((w-dt)/1000))/.5
        mean = math.fsum(data["results"][f"at{j}y{i}"]["value"] for i in range(lanes))/lanes
        target = math.fsum(common(t-1-2*i) for i in range(lanes))/lanes
        assert abs(mean-target) < 1e-12, (t, mean, target)
        for i in range(lanes):
            pad = min(1., max(0., (t-1-2*i)/.5))
            expected = (pad-data["results"][f"at{j}y{i}"]["value"])/1000
            check(data["results"], f"at{j}r{i}", "A", expected, 1e-15)

    # One drive direction, either many knots or many simultaneous
    # readouts. Coupling sees no drop and each tap follows a 1 ns pole.
    for width, stride, sample in ((60, 1, 157.25), (512, 300, 300)):
        knots = " ".join(f"{i}p {i/1000}" for i in range(0, 301, stride))
        aligned = [f"Vpad a 0 pwl({knots})", ".tran to=300p"]
        for i in range(width):
            aligned += [f"R{i} a z{i} 1k", f"C{i} z{i} 0 1p",
                        f".measure tap{i} v(z{i}) at=300p"]
            if i:
                aligned.append(f"Cm{i} z{i} z{i-1} {i}f")
        aligned.append(f".measure supply i(Vpad) at={sample}p")
        result = solve("\n".join(aligned)+"\n", "--extract")
        assert result["stats"]["method"] == "rc-snapshot", result["stats"]
        for i in range(width):
            check(result["results"], f"tap{i}", "V", .3+math.expm1(-.3), 1e-12)
        current = width*math.expm1(-sample/1000)/1000
        check(result["results"], "supply", "A", current, 1e-14)

    # A high DC pedestal and an alternating differential drive.
    # Cross links give even/odd time constants of 1 and 1.6 ns.
    # Same-colour bypasses draw zero current by symmetry.
    pair = ["Vp p ref pwl(0 0 10p 0 20p 1)", "Vn ref n pwl(0 0 10p 0 20p .5)",
            "Vref ref 0 4096", ".tran to=2n"]
    for i in range(512):
        rail = "n" if i%2 else "p"
        pair += [f"R{i} {rail} x{i} 1k", f"C{i} x{i} ref 1p",
                 f"Cm{i} x{i} x{(i+1)%512} 150f",
                 f".measure tap{i} v(x{i},ref) at=811p", f".measure arm{i} i(R{i}) at=811p"]
        if i%4<2:
            pair.append(f"Rb{i} x{i} x{i+2} 500")
    data = solve("\n".join(pair)+"\n", "--extract", "tran.rtol=1e-8", "tran.atol=1e-11")
    assert data["stats"]["method"] == "rc-snapshot", data["stats"]

    def mode(tau):
        return 1 + tau/10*math.expm1(-10/tau)*math.exp(-791/tau)

    for i in range(512):
        tap = .25*mode(1000) + (-.75 if i%2 else .75)*mode(1600)
        check(data["results"], f"tap{i}", "V", tap, 2e-12)
        check(data["results"], f"arm{i}", "A", ((-.5 if i%2 else 1)-tap)/1000, 2e-15)

    # KCL fixes the difference on the last arm at R*i, even with a
    # moving hub. A purely algebraic differential observation must
    # not force the dynamic observations back to time stepping.
    for steps in (2, 8):
        closed = [s for s in star if not s.startswith("Rs") and not s.startswith(".measure")]
        for i in range(10):
            prev = f"s{i}"
            for j in range(steps):
                node = "h" if j == steps-1 else f"e{i}_{j}"
                closed.append(f"Rs{i}_{j} {prev} {node} {1000/steps}")
                prev = node
        closed += ["Rmeter tap h 123", "Isense 0 tap pwl(0 0 25p 2m 75p 1m)",
                   ".measure drop v(tap,h) at=50p", ".measure hub v(h) at=50p"]
        row = solve("\n".join(closed)+"\n", "--extract")
        assert row["stats"]["method"] == ("rc-mesh" if steps==2 else "rc-mesh-krylov"), row
        check(row["results"], "drop", "V", 123*.0015, 1e-12)
        expected = ideal(50)+.2*charged(50, 0, 25)-.1*charged(50, 25, 50)
        check(row["results"], "hub", "V", expected, 1e-11)

    # Move each drive from its resistive arm to one 50 fF plate. The
    # hub still sees 1 pF and 100 ohm. xf,yf form a floating capacitive
    # island with no plate injection, and must not need a C inverse.
    # Attach it at two distinct, symmetry-related taps so neither
    # terminal can be removed as an unobserved one-port.
    plates = ["Ch h 0 500f", "Rxf e0_6 xf 30", "Ryf e1_6 yf 30", "Cf xf yf 40f"]
    for line in star[2:]:
        if line.startswith("Rs") and line.split()[0].endswith("_0"):
            head, supply, *tail = line.split()
            plates.append(" ".join([head, "0", *tail]))
            plates.append(f"C{head} h {supply} 50f")
        else:
            plates.append(line)
    row = solve("\n".join(plates)+"\n")
    assert row["stats"]["method"] == "rc-mesh-krylov"
    for t in samples:
        def injection(i):
            length = max(0, min(6, t-i-1))
            step = -100*math.expm1(-length/100)*math.exp(-(t-i-1-length)/100)/6
            return (1 if i%3 else -1)*.05*step
        hub = sum(injection(i) for i in range(10))
        check(row["results"], f"rail{t}", "V", hub, 1e-11)
        check(row["results"], f"same{t}", "V", 0., 1e-11)
