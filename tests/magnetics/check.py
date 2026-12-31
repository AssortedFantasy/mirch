"""Independent checks for native K binding, power, polarity and corners."""
import cmath
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


binary = Path(sys.argv[1]).resolve()


def run(deck, *args, error="", incomplete=False):
    cmd = [binary] + [a for a in args if "=" not in a] + ["-"] + [a for a in args if "=" in a]
    p = subprocess.run(cmd, input=deck, text=True, capture_output=True, timeout=10)
    assert p.stdout, (deck, cmd, p.stderr)
    data = json.loads(p.stdout)
    if error:
        assert p.returncode and data["error"]["code"] == error, (deck, p.stdout, p.stderr)
    elif incomplete:
        assert p.returncode == 1 and data["solve"] == "ok" and data["status"] == "incomplete", data
    else:
        assert p.returncode == 0 and not p.stderr, (deck, p.stdout, p.stderr)
    return data


def expect(data, **values):
    for name, goal in values.items():
        actual = data["results"][name]["value"]
        assert math.isclose(actual, goal, rel_tol=2e-11, abs_tol=1e-13), (name, goal, data)


def binding():
    base = "L1 a 0 1m\nL2 b 0 4m\nL3 c 0 9m\nR4 d 0 1\n.op\n"
    for body in ["K1 L1 L1 .1", "K1 L1 l4 .1", "K1 L1 R4 .1",
                 "K1 L1 L2 -1.01", "K1 L1 L2 1.001", "K1 L1 L2 .5\nK2 L2 L1 .5",
                 # Missing pairs are zero. Pairwise |k| <= 1 is insufficient.
                 "K1 L1 L2 .8\nK2 L1 L3 .8",
                 "K1 L1 L2 .9\nK2 L1 L3 .9\nK3 L2 L3 -.9",
                 # A zero pivot with a nonzero remainder is also indefinite.
                 "K1 L1 L2 1\nK2 L1 L3 .3\nK3 L2 L3 .31"]:
        run(base + body + "\n", "--inspect", error="E_COUPLING")
    run(base + "K1 L1 L2 .6\nK2 L1 L3 .8\n", "--inspect")
    run(base + "K1 L1 L2 1\nK2 L1 L3 -.4\nK3 L2 L3 -.4\n", "--inspect")
    run(base + "K1 L1 L2 .1\n.measure bad i(K1)\n", "--inspect", error="E_PROBE")
    run(base + "Lsat y 0 l0=1m isat=1\nK1 L1 Lsat .9\n", "--inspect", error="E_COUPLING")
    # Dots are electrical terminal conventions. No path to a reference
    # can be inferred through a magnetic link.
    run("L1 a 0 1m\nL2 b c 1m\nK1 L1 L2 1\n.op\n", error="E_SINGULAR")
    # A winding name can coincide with a subcircuit port name.
    deck = """.subckt pair lp s params: k=.5
Kx Lp ls {k}
Lp lp 0 1m
Ls s 0 4m
.ends
X1 p s pair
X2 a b pair k=-.5
.op
"""
    devices = run(deck, "--inspect", "X1.Kx.k=-.25")["devices"]
    a,b = devices[0], devices[3]
    assert a["pins"] == [] and a["windings"] == ["X1.Lp","X1.Ls"] and a["mutual"] == -.0005, a
    assert b["windings"] == ["X2.Lp","X2.Ls"] and b["mutual"] == -.001, b
    link = run("Ktop X1.Ls x2.ls .1\n" + deck,"--inspect")["devices"][0]
    assert link["windings"] == ["X1.Ls","X2.Ls"] and link["mutual"] == .0004, link


def diode_peak(y, step):
    # On the 10 V plateau, y is the positive reverse junction voltage.
    # Evolve in ds = dt / Linc(i) to remove the small magnetic time
    # scale. Stop on the first sign change in the winding voltage.
    vt = 1.380649e-23*300.15/1.602176634e-19

    def rate(i, y):
        v = (10-i+10*y)/11
        inductance = 1e-5/math.cosh(i)**2
        cap = 5e-12/math.sqrt(1+y)
        reverse = -1e-12*math.expm1(-y/(1.05*vt))
        return v-.1*i, inductance*((v-y)/.1-reverse)/cap

    i = 4.5
    for _ in range(24000):
        a,b = rate(i,y)
        if a <= 0:
            return i
        # Early, dy/ds is stiff in proportion to Linc. Increase ds
        # inversely as the magnetic slope falls, then bound it.
        h = step*min(100, math.exp(2*(i-4.5)))
        c,d = rate(i+h*a/2,y+h*b/2)
        e,f = rate(i+h*c/2,y+h*d/2)
        g,k = rate(i+h*e,y+h*f)
        i += h*(a+2*c+2*e+g)/6
        y += h*(b+2*d+2*f+k)/6
    raise AssertionError("independent winding trajectory missed the peak")


def deep_saturation():
    # Both absolute fluxes round to 1 Wb-turn, but the 50 mA rise
    # takes a finite time. Integrate dt/di independently. Delaying an
    # ideal step by the full ramp duration gives an upper bound.
    h = .05/1000
    instant = math.fsum(h/(math.cosh(x)**2*(20.1-x))
                        for x in (20+(i+.5)*h for i in range(1000)))
    for method in ("sdirk2", "bdf", "trap"):
        for sign in (1, -1):
            drive = f"""V1 in 0 pwl(0 {sign*20} 1e-21 {sign*20.1})
R1 in a 1
L1 a 0 l0=1 isat=1
.tran method={method} to=3e-17 maxstep=1e-19 rtol=1e-7 atol=1e-10 maxsteps=5000
.measure edge i(L1) {"rise" if sign>0 else "fall"}=1 level={sign*20.05}
"""
            response = run(drive)
            edge = response["results"]["edge"]["value"]
            assert instant <= edge <= instant+1e-21, (instant, response)
            if method == "sdirk2":
                # Differentiate dt/di under the integral. The finite
                # ramp and crossing interpolation still affect the time.
                grad = run(drive, "sensitivity", "--json")["results"]["edge"]["derivatives"]
                di = math.fsum(h*2*x*math.tanh(x)/(math.cosh(x)**2*(20.1-x))
                               for x in (20+(i+.5)*h for i in range(1000)))
                for key, want in [("l0", instant), ("isat", di)]:
                    assert math.isclose(grad["L1."+key], want, rel_tol=.001), grad

        pulse = f"""Vin in 0 pulse(0 10 0 10n 10n 5u 20u)
Rser in a 1
L1 a 0 l0=10u isat=1
.tran method={method} to=10u maxstep=50n maxsteps=20000
.measure peak i(L1) max
.measure flux v(a) integral from=0 to=4u
"""
        row = run(pulse)
        assert abs(row["results"]["peak"]["value"]-10) < 1e-6, row
        assert abs(row["results"]["flux"]["value"]-10e-6*math.tanh(10)) < 1e-10, row

    # A reverse-biased junction adds a fast oscillatory mode. The
    # winding drop masks the mode on the plateau, where i = 10/1.1.
    # Bound the unknown y at 4.5 A by the two rails. Check both
    # endpoints and halve the RK4 step before checking the DAE.
    peaks = [diode_peak(y,h) for h in (.0001,.00005) for y in (0,10)]
    assert max(peaks)-min(peaks) < 1e-7, peaks
    for method in ("sdirk2", "bdf", "trap"):
        limit = 190000 if method == "sdirk2" else 10000
        flywheel = f"""Vin in 0 pulse(0 10 0 10n 10n 5u 20u)
Rser in a 1
L1 a 0 l0=10u isat=1 rser=.1
D1 0 a df
.model df d (is=1e-12 n=1.05 rs=.1 cjo=5p)
.tran method={method} to=10u maxstep=50n maxsteps={limit}
.measure peak i(L1) max
.measure plateau i(L1) at=4u
"""
        row = run(flywheel)
        assert abs(row["results"]["peak"]["value"]-peaks[-1]) < 1e-3, row
        assert abs(row["results"]["plateau"]["value"]-10/1.1) < 1e-5, row


def compare_reuse(path, edits):
    requests = "".join(f'{i} "{path if i == 0 else "-"}" {edit}\n'
                       for i,edit in enumerate(edits))
    p = subprocess.run([binary,"--stream","--reuse"], input=requests, capture_output=True,
                       text=True, timeout=10)
    assert p.returncode and len(p.stdout.splitlines()) == len(edits), (p.stdout,p.stderr)
    rows = list(map(json.loads,p.stdout.splitlines()))
    for data,edit in zip(rows,edits):
        fresh = subprocess.run([binary,path,*edit.split()], text=True, capture_output=True, timeout=10)
        ref = json.loads(fresh.stdout)
        for field in ["solve","status","error","results"]:
            assert data.get(field) == ref.get(field), (edit,data,ref)
    return rows


def weak_saturation():
    # At 1 rad/s and a 1 A phasor, dX/dLsat = tanh²(I/Isat).
    # Probe both sides of the small-current series boundary.
    for bias in (1e-9, -1e-9, -.009, .01, .011):
        ac = f"""I1 0 a dc {bias} ac 1
L1 a 0 l0=1 isat=1 lsat=.2 rser=.5
.ac freq=0.15915494309189535
.measure z v(a) imag
"""
        grad = run(ac, "sensitivity", "--json")["results"]["z"]["derivatives"]
        expected = 1.6*bias*math.tanh(bias)/math.cosh(bias)**2
        assert math.isclose(grad["L1.lsat"], math.tanh(bias)**2, rel_tol=1e-10), grad
        assert math.isclose(grad["L1.isat"], expected, rel_tol=1e-10), grad

    # For a step to 2I through 1 ohm, integrate the leading quadratic
    # correction to the time to reach I. Integral x²/(2-x) on [0,1]
    # is 4 log(2)-5/2. At 1 nA, subtracting two order-one slopes
    # erased these partials and even reversed the sign of dT/dIsat.
    for current in (1e-9, -1e-9, 1e-6):
        pulse = f"""V1 in 0 pwl(0 0 1p {2*current})
R1 in a .5
L1 a 0 l0=1 isat=1 lsat=.2 rser=.5
.tran method=sdirk2 to=.8 rtol=1e-7 atol=1e-17 maxstep=.002
.measure edge i(L1) {"rise" if current>0 else "fall"}=1 level={current}
"""
        grad = run(pulse, "sensitivity", "--json")["results"]["edge"]["derivatives"]
        expected = (4*math.log(2)-2.5)*current**2
        assert math.isclose(grad["L1.lsat"], expected, rel_tol=.001), grad
        assert math.isclose(grad["L1.isat"], 1.6*expected, rel_tol=.001), grad


def residual_inductance():
    ac = """I1 0 a dc 1 ac 1
L1 a 0 l0=10u isat=1 rser=.1
.ac freq=159154.94309189535
.measure z v(a) imag
.measure loss v(a) real
"""
    # Reuse after an invalid edit must restore the original core.
    slope = 1/math.cosh(1)**2
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory)/"core.cir"
        path.write_text(ac)
        changes = ["", "L1.lsat=2u", "L1.lsat=-1u", "L1.lsat=2u L1.l0=1u",
                   "L1.lsat=10u", "L1.lsat=0", ""]
        rows = compare_reuse(path, changes)
        for row, lsat in zip(rows, [0, 2, None, None, 10, 0, 0]):
            if lsat is None:
                assert row["error"]["code"] == "E_RANGE", row
            else:
                expect(row, z=lsat+(10-lsat)*slope, loss=.1)
    grad = run(ac, "sensitivity", "--json", "L1.lsat=2u")["results"]["z"]["derivatives"]
    for key, want in [("l0", 1e6*slope), ("lsat", 1e6*(1-slope)),
                      ("isat", 16*slope*math.tanh(1))]:
        assert math.isclose(grad["L1."+key], want, rel_tol=1e-12), grad

    # Under a 2 V step, dt/di = (lsat + Lc sech²(i))/(2-i).
    # Differentiate directly with respect to lsat, holding l0 fixed.
    pulse = """V1 in 0 pwl(0 0 1p 2)
R1 in a .5
L1 a 0 l0=10u isat=1 lsat=2u rser=.5
.tran method=sdirk2 to=8u rtol=1e-7 maxstep=20n
.measure edge i(L1) rise=1 level=1
"""
    grad = run(pulse, "sensitivity", "--json")["results"]["edge"]["derivatives"]
    derivative = math.fsum(.001*math.tanh(x)**2/(2-x)
                           for x in ((i+.5)*.001 for i in range(1000)))
    assert math.isclose(grad["L1.lsat"], derivative, rel_tol=.001), grad

    # Prescribed current makes voltage depend on dPhi/di. Integrate
    # terminal power to recover the energy integral of i dPhi.
    for method in ("sdirk2", "bdf", "trap"):
        row = run(f"""I1 0 a pwl(0 0 1u 10 2u 10)
L1 a 0 l0=10u isat=1 lsat=2u
.tran method={method} to=2u maxstep=1n rtol=1e-6
.measure flux v(a) integral
.measure energy p(L1) integral
.measure corner v(a) at=1u
""")
        energy = 100e-6 + 8e-6*(10*math.tanh(10)-math.log(math.cosh(10)))
        expect(row, corner=20+80/math.cosh(10)**2)
        for key, want in [("energy", energy), ("flux", 20e-6 + 8e-6*math.tanh(10))]:
            assert math.isclose(row["results"][key]["value"], want, rel_tol=2e-7), row


def ac_and_reuse():
    # Open secondary. One ampere primary excitation implies v2 = jwM.
    deck = """.param coupling=.5
Klink l1 l2 {coupling}
I1 0 p ac 1
L1 p 0 1m
L2 s 0 4m
.ac freq=1k
.measure secondary v(s) imag
.measure i1 i(l1) real
.measure i2 i(l2) real
"""
    for prefix in ["", "T1 x 0 y 0 z0=50 td=1n\nRx x 0 50\nRy y 0 50\n"]:
        expect(run(prefix + deck), secondary=math.tau, i1=1, i2=0)
    # Mutual inductance transfers the signal without a dissipative element.
    noise = run(deck.split(".measure")[0] + ".measure noise v(s) mag\n",
                "--noise", "--input", "I1")
    point, = noise["results"]["noise"]["points"]
    assert point["output_psd"] == 0 and point["input_psd"] == 0
    assert math.isclose(point["gain_imag"], math.tau, rel_tol=1e-12)
    # The same voltage phasor in the Fourier solver after removing
    # a nonlinear branch from the linear device list.
    hb = deck.split(".ac")[0].replace("ac 1", "tone(0 1 1k 0)")
    hb += ".hb freq=1k harmonics=1\n.measure secondary v(s) mag k=1\n"
    for extra in ["", "Daux z 0 test\nRaux z 0 1k\n.model test d\n"]:
        expect(run(extra + hb), secondary=math.tau)
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "linked.cir"
        path.write_text(deck)
        edits = [("",1), ("L1.l=4m",2), ("coupling=-.5",-1), ("Klink.k=1",2),
                 ("Klink.k=1.1",None), ("Klink.k=0",0), ("",1)]
        rows = compare_reuse(path,[edit for edit,_ in edits])
        for data,(edit,scale) in zip(rows,edits):
            if edit == "coupling=-.5":
                assert data["stats"]["elaboration"] == "patch", data
            if scale is None:
                assert data["error"]["code"] == "E_COUPLING", data
            else:
                expect(data, secondary=math.tau*scale, i1=1, i2=0)

        # Compare a valid simultaneous pair edit whose intermediate matrix
        # would be indefinite, a failed matrix and a change below numeric range.
        body = """L1 x 0 1
L2 y 0 1
L3 z 0 1
K1 L1 L2 .3
K2 L1 L3 .9
.op
.measure first i(L1)
"""
        path.write_text(body)
        edits = ["", "K1.k=.9 K2.k=.3", "K1.k=.9", "", "K1.k=1e-300", "K1.k=1e-300 L1.l=1e-100", ""]
        rows = compare_reuse(path,edits)
        assert [row["status"] for row in rows] == ["ok","ok","invalid","ok","ok","invalid","ok"]


def floating():
    path = Path(__file__).with_name("isolated.cir")
    deck = path.read_text() + """.measure re v(s,r) real
.measure im v(s,r) imag
.measure current i(Ls) real
"""
    # Eliminate the secondary using its load impedance. A pair of
    # capacitors to ground appears in series across the floating pair.
    def expected(hz, capacitance):
        jw = 1j*math.tau*hz
        z = 1/(.01 + jw*capacitance)
        self_z, mutual = jw*.001, jw*.00099
        ip = 1/(10 + self_z - mutual**2/(self_z+z))
        secondary = -mutual*ip/(self_z+z)
        v = -secondary*z
        return dict(output=abs(v), re=v.real, im=v.imag, current=secondary.real,
                    primary=math.degrees(math.atan2(ip.imag,ip.real)))

    signal = "Cs s 0 1n\n"
    bond = "Vbond r 0 0\n"
    for hz in (1e4, 1e6):
        for extra, cap in (("", 0), (bond, 0), ("Vbond s 0 0\n", 0), (signal, 0),
                           (signal+"Cr r 0 1n\n", .5e-9), (signal+bond, 1e-9),
                           (signal+"Cr r 0 3n\n.measure hot v(s) real\n", .75e-9)):
            data = run(deck+extra, f"ac.freq={hz}")
            goal = expected(hz,cap)
            expect(data, **goal)
            if "hot" in extra:
                expect(data,hot=.75*goal["re"])
            assert data["stats"].get("ac_references") == (None if extra else ["s"]), data

        # Move one plate to the primary. The series capacitance now
        # carries jw C (Vp - Vsecondary), not simply jw C Vsecondary.
        extra = "Cps s p 1n\nCr r 0 3n\n.measure hot v(s) real\n"
        data = run(deck+extra, f"ac.freq={hz}")
        jw = 1j*math.tau*hz
        y = 1/(jw*.001*(1-.99**2))
        cap = jw*.75e-9
        det = (.1+y+cap)*(.01+y+cap)-(.99*y+cap)**2
        p = .1*(.01+y+cap)/det
        v = .1*(.99*y+cap)/det
        expect(data, re=v.real, im=v.imag, hot=(.75*v+.25*p).real)

    # A redundant source loop survives removal of the common shift.
    run(deck+"V1 s r ac 1\nV2 s r ac 1\n", error="E_SINGULAR")

    # The extra dangling capacitor once gave a spurious successful
    # absolute 0 V with a backward error below 1e-14.
    probes = ".measure absolute v(s) mag\n.measure cross v(r,p) real\n"
    stray = "C0 s t 46u\nC3 u s 89p\nC4 t r 53p\n"
    data = run(deck+probes+stray,"--generic","ac.freq=1Meg",incomplete=True)
    expect(data, **expected(1e6,1/(1/46e-6+1/53e-12)))
    for name in ("absolute","cross"):
        assert data["results"][name] == {"unit":"V","status":"undefined_reference"}, data

    # A dangling terminal on a floating winding must track b exactly.
    leaf = """Vin in 0 ac 1
Rs in p 10
Lp p 0 1m
Ls a b 1m
Kcore Lp Ls .99
R0 b a 739
R1 c b 1152
C0 a b 296p
C1 b c 263p
I0 a b ac 149u
.ac freq=2Meg
.measure idle v(b,c) mag
.measure output v(a,b) mag
"""
    expect(run(leaf), idle=0, output=run(leaf+"Vref c 0 0\n")["results"]["output"]["value"])

    # Reorder the secondary nodes to move the local voltage origin.
    swapped = "Rfirst r s 100\n" + deck.replace("Rload s r 100\n","")
    data = run(swapped)
    expect(data, **expected(1e4,0))
    assert data["stats"]["ac_references"] == ["r"], data
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "floating.cir"
        path.write_text(deck+probes)
        rows = compare_reuse(path, ["", "ac.freq=1Meg", "ac.freq=10k"])
        for row in rows:
            assert row["stats"]["method"] == "ac-floating" and row["status"] == "incomplete", row


def corners():
    deck = """I1 0 p PWL(0 0 1m 0 2m 1 3m 1)
K1 L1 L2 -.5
L1 p 0 1m
L2 s 0 4m
.tran to=3m
.measure left v(s) at=1m
.measure right v(s) at=1.000000001m
.measure end v(s) at=2m
.measure after v(s) at=2.000000001m
.measure flux v(s) integral
.measure tap i(l1) at=1.5m
"""
    # An unrelated region forces renumbering even on automatic paths.
    for args in [(),("--generic",),("--fold",)]:
        expect(run("Rdummy x 0 1k\n" + deck, *args), left=0, right=-1,
               end=-1, after=0, flux=-.001, tap=.5)
    # An independent rank-one transformer inside a resistive island must
    # not make the corner matrix singular, even without region splitting.
    fixed = "L3 a 0 1m\nL4 b 0 1m\nK2 L3 L4 1\nR3 a 0 1\nR4 b 0 1\n"
    expect(run(fixed + deck, "--generic"), right=-1)
    # A moving capacitor forces the direct compiled path.
    moving = "Vrail r 0 1\nCmov r 0 c0=1n c1=2n t1=2m\n"
    expect(run(moving + deck, "--generic"), left=0, right=-1, tap=.5)
    # With a loaded secondary its initial voltage cannot jump. The primary
    # immediately sees L1 - M^2/L2 = 0.75 mH.
    loaded = deck.split(".measure")[0] + "R2 s 0 10\n.measure leak v(p) at=1.000000001m\n"
    expect(run(loaded), leak=.75 + .25*(-math.expm1(-2.5e-9)))
    run(deck, "sensitivity", "--json", error="E_SENSITIVITY")


def sensitivity():
    # The K card precedes both L cards. Even with zero induced
    # voltage at k=0, dV/dk is nonzero. Flip the dot and the probe.
    ramp = """V1 v 0 pwl(0 0 1u 1)
K1 L1 L2 -.5
R1 v p 10
L1 p 0 10u
L2 s 0 40u
R2 s 0 100
.tran to=1u maxstep=1n
.measure flux v(s) integral
.measure rev v(0,s) integral
.measure tap v(s) at=700n
"""
    for k in (-.5,0,.5):
        deck = ramp.replace("-.5",str(k))
        adj = run(deck,"sensitivity","--json")
        rows = adj["results"]
        assert rows["tap"]["derivatives"]["K1.k"] > .5
        for field, value in adj["parameters"].items():
            h = .0005*(abs(value) or 1)
            lo,hi = [run(deck,"--generic",f"{field}={value+sign*h:.17g}")["results"]
                     for sign in (-1,1)]
            for key in ("tap","flux"):
                expected = (hi[key]["value"]-lo[key]["value"])/(2*h)
                assert math.isclose(rows[key]["derivatives"][field],expected,rel_tol=.0002), (field,key,rows)
            assert rows["rev"]["derivatives"][field] == -rows["flux"]["derivatives"][field]
    run(ramp.replace("-.5","1"),"sensitivity","--json",error="E_SENSITIVITY")

    # The default independent grids give inconsistent lp slopes at
    # small offsets. Refine the grid for an independent, larger edit.
    transformer = """.param lp=10u
Vin in 0 sin(0 5 100k)
Rs in n1 10
L1 n1 0 {lp}
L2 out 0 40u
K12 L1 L2 .9
Rload out 0 100
C1 out 0 10n
.tran to=25u
.measure v_at v(out) at=17u
"""
    adj = run(transformer,"sensitivity","--json","--wrt","lp")
    assert adj["derivative_scope"]["method"] == "direct_adjoint"
    assert adj["derivative_scope"]["binding"]["field_derivatives"] == {"L1.value":1}
    value = adj["results"]["v_at"]["derivatives"]["lp"]
    fine = transformer.replace("25u","25u maxstep=250p rtol=1e-7")
    lo,hi = [run(fine,"--generic",f"lp={x}u")["results"]["v_at"]["value"] for x in (9.99,10.01)]
    assert math.isclose(value,(hi-lo)/2e-8,rel_tol=2e-5), (value,lo,hi)


def degeneracy():
    # Rounding sqrt(2) before forming jwM can fake a nonzero leakage
    # pivot. Both branch currents are indeterminate even at a compatible
    # drive ratio. A physical series resistor fixes the ambiguity.
    forced = """L1 p 0 1m
L2 s 0 2m
K1 L1 L2 1
V1 p 0 ac 1
V2 s 0 ac 1
.ac freq=100
.measure i i(l1) mag
"""
    run(forced, error="E_SINGULAR")
    run(forced.replace("V2 s", "R2 y s 1\nV2 y"))
    # An ideal behavioral voltage law also permits a circulating
    # current. Sensing the primary current instead fixes it at zero:
    # v(s) = v(p) = 10 V requires i(V1) = 0, so L2 takes the full ramp.
    driven = """V1 p 0 10
B2 s 0 V={10}
L1 p 0 1m
L2 s 0 1m
K1 L1 L2 1
.tran to=5u init=given
.measure primary i(L1) at=5u
.measure secondary i(L2) at=5u
"""
    for source in ("B2 s 0 V={10}", "V2 s 0 10"):
        data = run(driven.replace("B2 s 0 V={10}", source), error="E_SINGULAR")
        assert "zero-flux current loop" in data["error"]["message"], data
    expect(run(driven.replace("{10}", "{10+10*i(V1)}")), primary=0, secondary=.05)
    # Each ideal pair is well posed on its own. Identical ratios permit
    # a common circulating mode. Different ratios constrain both voltages.
    parallel = """L1 p 0 1m
L2 s 0 4m
L3 p 0 1m
L4 s 0 4m
K1 L1 L2 1
K2 L3 L4 1
I1 0 p ac 1
.ac freq=100
.measure i i(l1) real
"""
    run(parallel, error="E_SINGULAR")
    expect(run(parallel.replace("L4 s 0 4m","L4 s 0 9m")), i=-2)
    deck = """V1 a 0 1
R1 a p 1
L1 p 0 1m
K1 L1 L2 1
L2 s 0 1m
R2 s 0 1
.tran to=1m init=given
.measure primary i(L1) at=1m
"""
    run(deck, error="E_IC")
    # One null-flux mode sets an algebraic winding ratio. The ramp
    # starts compatibly and gives v2=1-exp(-t/2ms) during the ramp.
    ramp = deck.replace("V1 a 0 1","V1 a 0 pwl(0 0 1m 1)") + ".measure out v(s) at=1m\n"
    result = run(ramp, "tran.rtol=1e-7")
    assert math.isclose(result["results"]["out"]["value"], -math.expm1(-.5), rel_tol=1e-6), result


def coupled_ringing():
    # The two windings in each pair carry equal current. Each load sees
    # a single inductance L(1+k), including when negative coupling makes
    # its ringing period much shorter than the requested maximum step.
    couplings = (.6, -.6, .01, -.98)
    lines = ["Vsrc in 0 PWL(0 0 31.25p 1)"]
    expected = {}
    rise = 31.25e-12
    for j, k in enumerate(couplings):
        for side in "ab":
            name = f"{j}{side}"
            lines += [f"R{name} in x{name} 1", f"L{name} x{name} y{name} 1n",
                      f"C{name} y{name} 0 1p"]
        lines.append(f"K{j} L{j}a L{j}b {k}")
    lines.append(".tran to=1.125n maxstep=500p")
    for j, k in enumerate(couplings):
        inductance = (1 + k) * 1e-9
        damping = .5 / inductance
        omega = math.sqrt(1e12 / inductance - damping**2)
        pole = complex(-damping, omega)
        # Convolve the unit step 1-Re(A exp(p t)) with a rectangular
        # derivative of the input. For t > rise the amplitude is constant.
        amp = (1 - 1j*damping/omega) / (pole * rise)

        def volts(t):
            return (min(t/rise, 1) - (amp * (cmath.exp(pole*t)
                    - cmath.exp(pole*max(0, t-rise)))).real)

        for i, ps in enumerate((12.5, 31.25, 51.3, 187.1, 1111)):
            lines.append(f".measure v{j}_{i} v(y{j}a) at={ps}p")
            expected[f"v{j}_{i}"] = volts(ps*1e-12)
        phase = cmath.phase(amp * pole * (1 - cmath.exp(-pole*rise)))
        times = [40e-12, 225e-12]
        for n in range(-1, math.ceil(omega*times[1]/math.pi) + 2):
            t = ((n + .5)*math.pi - phase) / omega
            if times[0] < t < times[1]:
                times.append(t)
        for metric, fn in [("min", min), ("max", max)]:
            lines.append(f".measure {metric}{j} v(y{j}b) {metric} from=40p to=225p")
            expected[f"{metric}{j}"] = fn(map(volts, times))

    deck = "\n".join(lines) + "\n"
    row = run(deck)
    assert row["stats"]["method"] == "radau6" and row["stats"]["rejected"], row
    for key, want in expected.items():
        got = row["results"][key]["value"]
        assert abs(want-got) <= 1e-7, (key, got, want)
    # An open secondary develops voltage but draws exactly zero current.
    # Preserve this algebraic constraint on every polynomial coefficient.
    opened = run(deck + "Lextra sense 0 2n\nKextra L0a Lextra .1\n")
    assert opened["stats"]["method"] == "radau6", opened
    for key, want in expected.items():
        got = opened["results"][key]["value"]
        assert abs(want-got) <= 1e-7, (key, got, want)
    # A current or a crossing requires the ordinary trajectory.
    row = run(deck + ".measure i i(L0a) at=50p\n")
    assert row["stats"]["method"] == "sdirk2", row


coupled_ringing()
deep_saturation()
weak_saturation()
residual_inductance()
binding()
ac_and_reuse()
floating()
corners()
sensitivity()
degeneracy()


def rectifier_commutation():
    # At turn-off the bare secondary diode enters reverse saturation
    # within one time tick. An apparent precise -100 V crossing would be
    # spurious. The state on each side, however, remains measurable.
    deck = """Vin vin 0 18
Vpwm gate 0 pulse(0 5 1u 20n 20n 4u 10u)
Lleak vin p1 1u
Lp p1 sw 100u
Ls sec 0 25u
Kxf Lp Ls 0.98
S1 sw 0 gate 0 vswmod
Dsec sec out dsecmod
Cout out 0 47u
Rload out 0 3.3
.model vswmod vswitch (ron=0.1 roff=1Meg von=4.5 voff=0.5)
.model dsecmod d (is=10n n=1.05)
.tran to=10u maxstep=100n maxsteps=20000
.measure secondary i(Ls) at=6u
.measure early v(out) at=6u
.measure late v(out) at=10u
.measure dot v(sec) at=6u
.measure primary v(sw) at=6u
.measure edge v(sec) fall=1 level=-100 from=5.02u
"""
    for method in ("bdf", "trap", "sdirk2"):
        row = run(deck, f"tran.method={method}", incomplete=True)
        assert row["results"]["edge"]["status"] == "uncertain_crossing", row
        expect(row, secondary=1e-8, dot=0, primary=18)
        # C dV/dt = -V/R - Is after the primary has settled.
        early = row["results"]["early"]["value"]
        late = row["results"]["late"]["value"]
        assert 1.0754 < early < 1.0756, row
        want = (early + 3.3e-8) * math.exp(-4e-6 / (3.3 * 47e-6)) - 3.3e-8
        assert abs(late - want) < 1e-8, row


    # A few fA of alternating error in the series current can produce
    # several fictitious volts between windings at a one-tick handoff.
    # Reverse the primary and its mutual sign, and declare it out of order.
    probes = """.measure split v(p1) at=5.0325u
.measure sense v(sec) at=5.0325u
.measure drain v(sw) at=5.0325u
.measure leak i(Lleak) at=5.0325u
.measure prim i(Lp) at=5.0325u
.measure vp v(vin,sw) integral to=4u
.measure rectifier v(sec,out) integral to=4u
.measure load v(out) integral to=4u
.measure ip i(Lp) at=4u
.measure isec i(Ls) at=4u
.measure ip0 i(Lp) at=0
.measure is0 i(Ls) at=0
"""
    for vin, k in ((16, .988), (16, .995), (35, .995)):
        case = deck.replace("vin 0 18", f"vin 0 {vin}").replace("out 0 3.3", "out 0 5")
        outputs = []
        for sign in (1, -1):
            test = case.replace("Lp Ls 0.98", f"Lp Ls {sign*k}")
            if sign < 0:
                test = test.replace("Lleak vin p1 1u\nLp p1 sw 100u\nLs sec 0 25u",
                                    "Ls sec 0 25u\nLp sw p1 100u\nLleak vin p1 1u")
            row = run(test + probes, "tran.method=trap", incomplete=True)
            assert row["results"]["edge"]["status"] == "uncertain_crossing", row
            z = {name: item.get("value") for name, item in row["results"].items()}
            # Integrate each winding voltage, including the 1 µH in series.
            m = k * 50e-6
            dp = sign * (z["ip"] - z["ip0"])
            ds = z["isec"] - z["is0"]
            assert abs(101e-6 * dp + m * ds - z["vp"]) < 3e-10, z
            # Take the secondary path through the diode and the load,
            # independent of flux linkage inferred from winding currents.
            assert abs(25e-6 * ds + m * dp - z["rectifier"] - z["load"]) < 3e-10, z
            # Eliminate both current slopes at turn-off to predict V(p1).
            l_eff = 100e-6 - m*m / 25e-6
            split = (l_eff*vin + 1e-6 * (z["drain"] + m/25e-6 * z["sense"])) / (l_eff + 1e-6)
            assert abs(z["split"] - split) < 1e-5 and z["split"] > 1000, z
            assert abs(z["leak"] - sign*z["prim"]) < 1e-12, z
            outputs.append(z["late"])
        assert abs(outputs[0] - outputs[1]) < 1e-7, outputs


def winding_charge_history():
    # No partial dQ/dx, even structurally, yet dQ/dt injects 1000*t A.
    # The 1 mH / 1 kΩ parallel pair has a 1 µs time constant.
    row = run("""Bdrive 0 n i={ddt(500*time*time)}
Rshunt n 0 1k
L1 n 0 1m
.tran to=8u maxstep=10n rtol=1e-7 atol=1e-10
.measure v1 v(n) at=1u
.measure i1 i(L1) at=1u
.measure v8 v(n) at=8u
.measure i8 i(L1) at=8u
""", "tran.method=trap")
    for t in (1, 8):
        volts = 1 - math.exp(-t)
        assert abs(row["results"][f"v{t}"]["value"] - volts) < 1e-6, row
        assert abs(row["results"][f"i{t}"]["value"] - (t - volts)*1e-3) < 1e-9, row


def voltage_area():
    # At T=L/R the 1 V ramp gives i(T)=1/(e R). Check the direct L
    # derivative as well as the endpoint state part of the adjoint.
    ramp = """V1 src 0 pwl(0 0 1u 1)
R1 src n 1k
L1 n 0 1m
.tran to=1u maxstep=2n
.measure flux v(n) integral
.measure reverse v(0,n) integral
.measure i1 i(L1) at=1u
"""
    values = run(ramp, "sensitivity", "--json")["results"]
    for name, sign in (("flux", 1), ("reverse", -1)):
        result = values[name]
        assert math.isclose(result["value"], sign*1e-6/math.e, rel_tol=1e-6), result
        assert math.isclose(result["value"], sign*1e-3*values["i1"]["value"], rel_tol=1e-12)
        slope = sign*1e-3*(3/math.e - 1)
        for key, expected in (("L1.l", slope), ("R1.r", -1e-6*slope)):
            assert math.isclose(result["derivatives"][key], expected, rel_tol=5e-6), result

    # A clipped window may need quadrature. Never use the entire ramp.
    lo = .123456
    clip = run(ramp + ".measure clip v(n) integral from=123.456n\n")
    expected = 1e-6*(1/math.e - lo + 1 - math.exp(-lo))
    assert math.isclose(clip["results"]["clip"]["value"], expected, rel_tol=2e-6), clip

    # M = -0.5 mH. The induced term reverses the first winding's area.
    coupled = run("""I1 0 a pwl(0 0 1u 1m)
I2 0 b pwl(0 0 1u 3m)
L1 a 0 1m
L2 b 0 4m
K1 L1 L2 -0.25
.tran to=1u
.measure a1 v(a) integral
.measure a2 v(b) integral
.measure a3 v(0,b) avg
""")
    expect(coupled, a1=-.5e-6, a2=11.5e-6, a3=-11.5)

    # At 1 A bias each 1 fs step adds only 0.52 ulp of current. Rounding
    # every increment up makes the apparent voltage nearly twice too high.
    # The actual voltage is 0.115 exp(-t) V, t in seconds.
    biased = """V1 src 0 1.115
Rs src n 1
L1 n 0 1 ic=1
.tran to=1p maxstep=1f init=given
.measure direct v(n) integral
"""
    for step in ("1f", "2f"):
        deck = biased.replace("maxstep=1f", "maxstep="+step)
        result = run(deck, "sensitivity", "--json")["results"]["direct"]
        assert math.isclose(result["value"], -.115*math.expm1(-1e-12), rel_tol=2e-12), result
        assert math.isclose(result["derivatives"]["L1.l"], 5.75e-26, rel_tol=1e-5), result
        expect(run(deck.replace("integral", "avg"), "tran.method=sdirk2"), direct=.115)

    # Imposed voltage through an ammeter. Positive and negative lobes
    # give a mean of 1/2 - (3/8)*1.3333333 = 12.5 nV.
    imposed = """Vdrive src 0 pwl(0 0 .25p 1 .5p 1 .75p -1.3333333 1p -1.3333333)
Vsense src n 0
L1 n 0 1 ic=0
.tran to=1p maxstep=2f init=given
.measure direct v(n) avg
.measure indirect v(src) avg
"""
    for method in ("bdf", "sdirk2", "trap"):
        expect(run(imposed, "tran.method="+method), direct=12.5e-9, indirect=12.5e-9)


rectifier_commutation()
winding_charge_history()
voltage_area()


def secondary_return():
    # M = 1 uH, dIp/dt = 1 A/us. Hence the secondary sees a 1 V
    # step through 4 uH. Neither a subthreshold insulated gate nor
    # a junction in parallel with its ideal driver loads this port.
    tank = """Ip 0 p pwl(0 0 10u 10)
Lp p 0 1u
Ls s ref 4u
Kx Lp Ls .5
Cout s ref 47u
Rload s ref 10
Vg g ref pulse(0 1 0 50n 50n 4u 10u)
.model off nmos level=1 vto=2 kp=1
Moff s g ref ref off
Dg ref g cap
.model cap d is=1e-14 rs=.1 cjo=100p
.tran to=10u
.measure vout v(s,ref) at=10u
.measure vg v(ref) at=10u
"""
    run(tank, error="E_SINGULAR")
    for two in (False, True):
        # A sole reference resistor has exactly zero current. Two
        # equal returns instead divide the voltage and load the tank.
        returns = "Riso 0 ref 100k\nRother s 0 100k" if two else "Riso ref 0 1Meg"
        deck = tank + returns + "\n.measure ir i(Riso) at=10u\n"
        t, c = 10e-6, 47e-6
        decay = (.1 + (1/200e3 if two else 0))/(2*c)
        omega = math.sqrt(1/(4e-6*c)-decay**2)
        target = 1-math.exp(-decay*t)*(math.cos(omega*t)+decay/omega*math.sin(omega*t))
        for method in ("bdf", "trap", "sdirk2"):
            data = run(deck, "tran.method="+method)
            v = data["results"]["vout"]["value"]
            assert abs(v-target) < 4e-6, (target, data)
            if two:
                assert abs(data["results"]["vg"]["value"]+v/2) < 2e-9, data
                expect(data, ir=-data["results"]["vg"]["value"]/1e5)
            else:
                expect(data, vg=0, ir=0)


secondary_return()


def split_secondary():
    # The two series winding currents coincide. Subtract the integral
    # of the contact drop from the outer-terminal volt-seconds to get
    # the sum of the winding fluxes from a zero-current start.
    deck = """Vdrive in 0 sin(0 10 100k)
Rp in p 1
Lp p 0 100u
Ls1 a x 100u
Rmid x z 2m
Ls2 z b 100u
K1 Lp Ls1 .99
K2 Lp Ls2 .99
K3 Ls1 Ls2 .9801
.model rect d is=1e-14 rs=.1 n=1 cjo=10p
D1 a bus rect
D2 b bus rect
D3 0 a rect
D4 0 b rect
Cbus bus 0 1u
Rbus bus 0 100
.tran to=1u rtol=1e-6 atol=1e-9
.measure ip i(Lp) at=1u
.measure i1 i(Ls1) at=1u
.measure i2 i(Ls2) at=1u
.measure drop v(x,z) at=1u
.measure outer v(a,b) integral
.measure contact v(x,z) integral
"""
    for r in (.002, 100):
        data = run(deck, f"Rmid.r={r}")
        y = {k: v["value"] for k, v in data["results"].items()}
        assert y["i1"] < -.05, y
        expect(data, i2=y["i1"], drop=r*y["i1"])
        phi = 2e-4*(.99*y["ip"] + 1.9801*y["i1"])
        assert abs(y["outer"]-y["contact"]-phi) < 5e-12, y
        assert data["stats"]["worst_backward_error"] <= 1e-10, data


split_secondary()


def snubber_transient():
    # On each ramp with the switch fixed, L i' + R i = [v,0].
    # Subtract the affine particular solution p = R^-1([v,0] - L p').
    # The remaining two modes decay at the eigenvalues of A = L^-1 R.
    def advance(i, k, r, v, slope, h):
        a, b, m, s = 10e-6, 2.5, .005*k, 5e6
        det = a*b*(1-k)*(1+k)
        fast = (r*b+s*a + math.hypot(r*b-s*a, 2*math.sqrt(r*s)*m))/(2*det)
        slow = r*s/(det*fast)
        x = i[0]-v/r+slope*a/r**2
        y = i[1]+slope*m/(r*s)

        def decay(z, az):
            high = (az-slow*z)/(fast-slow)
            return high*math.exp(-fast*h)+(z-high)*math.exp(-slow*h)

        return (decay(x, (r*b*x-s*m*y)/det) + (v+slope*h)/r-slope*a/r**2,
                decay(y, (s*a*y-r*m*x)/det) - slope*m/(r*s))

    # The 100 ohm snubber remains in parallel with both switch states.
    off, on = .02+100/1.001, .02+.05/1.0005
    for k, delay in ((.99999, 1e-12), (-.999999, 1e-13)):
        i = (0, 0)
        for r, v, slope, h in ((off, 0, 2e7, 55e-9), (on, 1.1, 2e7, 45e-9),
                               (on, 2, 0, 40e-6), (on, 2, -2e7, 55e-9)):
            i = advance(i, k, r, v, slope, h)
        target = advance(i, k, off, .9, -2e7, delay)
        at = 40.155e-6 + delay
        deck = f"""Vref ref 0 pulse(0 2 0 100n 100n 40u 100u)
.model gate sw(vt=1 vh=.1 ron=.05 roff=1e5)
S1 ref x ref 0 gate
Rsnub ref x 100
R1 x p .02
L1 p 0 10u
L2 s 0 2.5
R2 s 0 5Meg
K12 L1 L2 {k}
.tran to=41u maxstep=200n
.measure primary i(L1) at={at:.17g}
.measure secondary i(L2) at={at:.17g}
"""
        for method in ("bdf", "trap"):
            data = run(deck, "tran.method="+method)
            for name, want in zip(("primary", "secondary"), target):
                assert math.isclose(data["results"][name]["value"], want, rel_tol=1e-5), (want, data)
            assert data["stats"]["scaled_residual"] <= 1, data


snubber_transient()

def bare_switch():
    # Once the diode carries only leakage, V(L) = L beta Vgs'² (t-t0).
    # At 60 as past threshold this gives 6 V, within the 12 V supply.
    buck = """Vrail in 0 12
Vgate g sw pulse(0 10 0 10n 10n 5u 10u)
M1 in g sw sw pass w=10m l=1u
.model pass nmos level=1 vto=2 kp=1
L1 sw out 10u
C1 out 0 10u
R1 out 0 5
D1 0 sw catch
.model catch d is=1e-14 n=1
.tran to=20u maxstep=10n rtol=1e-5 maxsteps=50000
.measure ramp v(sw) at=2.00000006n
.measure late v(out) at=15u
"""
    reverse = buck.replace("g sw pulse(0 10", "sw g pulse(0 -10").replace("L1 sw out", "L1 out sw")
    for deck, ramp, late in ((buck, 6, 6.146837), (reverse, 6, 6.146837),
                             (buck.replace("kp=1", "kp=.5"), 3, 6.146793)):
        for method in ("sdirk2", "bdf", "trap"):
            row = run(deck, "tran.method="+method)
            result = row["results"]
            assert abs(result["ramp"]["value"]-ramp) < 1e-4, row
            assert abs(result["late"]["value"]-late) < 1e-5, row


def bare_rectifier():
    # Over one closed period the net flux and capacitor charge vanish.
    source = """Vdrive p 0 sin(0 5 1Meg)
R1 p a 10
L1 a 0 10u
L2 b 0 40u
K1 L1 L2 .95
D1 b out rect
R2 out 0 500
C1 out 0 10n
.model rect d is=1e-14 n=1.1 rs=1
.tran to=40u maxstep=5n rtol=1e-7 atol=1e-12
"""
    args = [binary, "pss", "-", "--period", "1u", "--warmup", "20u", "--probe", "out"]
    trial = subprocess.run(args, input=source, text=True, capture_output=True, timeout=30)
    row = json.loads(trial.stdout)
    assert trial.returncode == 0 and row["stats"]["commutation_steps"] > 0, row
    states = row["states"]
    for node in ("a", "b"):
        assert abs(states[node]["mean"]) < 1e-8, row
    assert abs(states["i(L2)"]["mean"]+row["mean_v"]/500) < 1e-10, row
    assert abs(row["mean_v"]-5.959761) < 5e-6, row
    settled = run(source+".measure late v(out) at=40u\n")
    assert abs(settled["results"]["late"]["value"]-states["out"]["start"]) < 2e-6, settled


bare_switch()
bare_rectifier()


def push_pull():
    # Grounded channels drive tightly coupled split windings. At 9.03595 us
    # M1 has 25 mV overdrive falling at 0.5 V/ns and M2 is off. The two
    # secondary voltages eliminate both unknown secondary current slopes.
    deck = """Vrail rail 0 24
.model sw nmos level=1 vto=2 kp=10
.model catch d is=1n n=1.5 rs=.05
Ra rail a .05
Rb rail b .05
La a p 100u
Lb b q 100u
Ls u 0 100u
Lt 0 v 100u
Kab La Lb .998
Kas La Ls .995
Kat La Lt .995
Kbs Lb Ls .995
Kbt Lb Lt .995
Kst Ls Lt .998
Ma p ga 0 0 sw w=1m l=1u
Mb q gb 0 0 sw w=1m l=1u
Va ga 0 pulse(0 10 1u 20n 20n 8u 20u)
Vb gb 0 pulse(0 10 11u 20n 20n 8u 20u)
Da u bus catch
Db v bus catch
Lf bus out 50u
Co out 0 47u
Ro out 0 10
.tran to=12u maxstep=50n
.measure primary v(a,p) at=9.03595u
.measure current i(La) at=9.03595u
.measure secondary v(u,v) at=9.03595u
.measure off v(q) at=9.03595u
.measure last v(out) at=12u
"""
    for method in ("auto", "trap"):
        data = run(deck, f"tran.method={method}")
        y = {name: item["value"] for name, item in data["results"].items()}
        assert y["off"] > 0 and abs(y["current"]-3.125) < 1e-6, y
        leakage = 100e-6*(1 - 2*.995**2/1.998)
        assert abs(y["primary"] - .995/1.998*y["secondary"] - leakage*(-1.25e11)) < .01, y
        assert abs(y["last"]-.530023) < 2e-6, y


push_pull()


def clocked_windings():
    # A clocked voltage equation needs stage times. All six windings
    # are fixed. A 1:500 turns ratio and near-unity coupling make the
    # absolute flux a particularly poor way to compute its increment.
    base = """Vref ref 0 pulse(0 2 0 100n 100n 40u 100u)
.model sw_m sw(vt=1 vh=.1 ron=.05 roff=1e5)
S1 ref p1 ref 0 sw_m
R1 p1 a .02
L1 a 0 10u
L2 b 0 2.5
R2 b 0 5Meg
E3 e 0 ref 0 5
R3 e c 50
L3 c 0 1m
B4 v 0 V=1e5*time
R4 v d 20
L4 d 0 250u
L5 f 0 100u
R5 f 0 100
L6 g 0 40u
R6 g 0 40
"""
    coils = (10e-6, 2.5, 1e-3, 250e-6, 100e-6, 40e-6)
    # Upper triangle in units of 10 ppm below perfect coupling.
    for i, offsets in enumerate(((1,1,2,1,3), (1,2,1,3), (2,1,3), (2,4), (3,)), 1):
        for j, loss in enumerate(offsets, i+1):
            base += f"K{i}{j} L{i} L{j} {1-loss*1e-5:.5f}\n"
    base += ".tran to=75n maxsteps=15000\n.measure flux v(a) integral\n"
    base += "".join(f".measure i{i} i(L{i}) at=75n\n" for i in range(1,7))
    control = base.replace("B4 v 0 V=1e5*time", "V4 v 0 pwl(0 0 75n 7.5m)")
    for method in ("sdirk2", "bdf"):
        rows = [run(d, "tran.method="+method)["results"] for d in (base, control)]
        for key in rows[0]:
            assert math.isclose(*(r[key]["value"] for r in rows), rel_tol=2e-6), rows
        # Starting from rest, integral V1 dt is the total primary flux
        # linkage. Large terms of opposite sign cancel in this sum.
        k = (1, .99999, .99999, .99998, .99999, .99997)
        for r in rows:
            phi = math.fsum(a*math.sqrt(coils[0]*l)*r[f"i{i}"]["value"]
                            for i, (a,l) in enumerate(zip(k,coils),1))
            assert abs(phi - r["flux"]["value"]) < 1e-16, r
            assert abs(phi - 3.111185e-8) < 2e-13, r


clocked_windings()
