"""Check the public noise command with closed-form transfer functions."""

import json
import math
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
MIRCH = Path(sys.argv[1] if len(sys.argv) > 1 else "out/mirch").resolve()
B = ROOT / "bench/noise"
K = 1.380649e-23
T = 300.15


def run(*args, deck=None, code=0):
    cmd = [str(MIRCH), "--noise", *map(str, args)]
    proc = subprocess.run(cmd, input=deck, capture_output=True, text=True, timeout=15)
    if proc.returncode != code:
        raise AssertionError((cmd, deck, code, proc.returncode, proc.stderr, proc.stdout[:300]))
    return json.loads(proc.stdout)


def close(actual, target, tol=1e-11):
    if not math.isclose(actual, target, rel_tol=tol):
        raise AssertionError((actual, target, tol))


def check_channel():
    # Reversed thresholds. Mid-control gives the geometric mean resistance.
    for bias, resistance in [(-1, 1), (.5, 1000), (2, 1e6)]:
        deck = f"""I1 0 x ac 1
Vg gate 0 {bias}
S1 x 0 gate 0 sw
.model sw VSWITCH(ron=1 roff=1Meg von=0 voff=1)
.temp 126.85
.ac freq=1
.measure tap v(x) mag
"""
        row = run("--input", "I1", "--contributors", "-", deck=deck)
        assert row["sources"] == ["S1.thermal"]
        point = row["results"]["tap"]["points"][0]
        close(point["gain_real"], resistance)
        close(point["input_psd"], 4*K*400/resistance)
        close(point["output_psd"], 4*K*400*resistance)


def check_noiseless():
    # Two 1k resistors in parallel damp the tank, only one contributes noise.
    # Integrating all dissipation on the passive contour would double the power.
    deck = """I1 0 a ac 1
.subckt load p
Rquiet p 0 cold 1k
.model cold RES (T_ABS=-273.15)
.ends
X1 a load
Rhot a 0 1k
C1 a 0 1u
.ac freq=1
.measure tap v(a) mag
"""
    trace = run("--input", "I1", "--band", 1, 10, 3, "--contributors", "-", deck=deck)
    assert trace["sources"] == ["Rhot"]
    tap = trace["results"]["tap"]
    assert tap["output_integration"] == "trapezoidal_psd_hz"
    close(tap["input_rms"], math.sqrt(4*K*T*9/1000))
    for point in tap["points"]:
        close(point["input_psd"], 4*K*T/1000)
        close(point["output_psd"], 4*K*T*250/(1+(.0005*math.tau*point["hz"])**2))
    err = run("--difference", "tap", "tap", "1u", "-", deck=deck, code=3)
    assert err["error"]["code"] == "E_NOISE_UNSUPPORTED"


def check_resonance():
    # Differential measurement across two grounded parallel RLC tanks.
    # Their independent spectra add. Neither peak is a requested grid point.
    lines = ["I1 b a 0 ac 1"]
    c, r = 1e-6, 1e6
    total = 0
    for name, f0 in [("a", 10**3.05), ("b", 17320)]:
        l = 1/((math.tau*f0)**2*c)
        lines += [f"R{name} {name} 0 1Meg", f"C{name} {name} 0 1u",
                  f"L{name} {name} 0 {l:.17g}"]
        q = math.tau*f0*c*r
        a = .5/q
        b = math.sqrt(1-a*a)

        def primitive(f):
            x = f/f0
            log = math.log(((x-b)**2+a*a)/((x+b)**2+a*a))/(8*b)
            angle = (math.atan((x-b)/a)+math.atan((x+b)/a))/(4*a)
            return f0*(log+angle)/(q*q)

        total += 4*K*T*r*(primitive(1e5)-primitive(1))
    deck = "\n".join(lines+[".ac freq=1", ".measure diff v(a,b) mag"])+"\n"
    args = ("--input", "I1", "--band", 1, "100k", 2)
    measured = run(*args, "-", deck=deck)["results"]["diff"]
    close(measured["output_rms"], math.sqrt(total), 1e-8)
    assert measured["output_integration"] == measured["input_integration"] == "passive_contour"
    sampled = run(*args, "--sampled", "-", deck=deck)["results"]["diff"]
    assert sampled["output_integration"] == "trapezoidal_psd_hz"
    assert sampled["output_rms"] < measured["output_rms"]/20
    # With Ra omitted the first mode has no damping. Counting its contour
    # residue would create noise absent from all resistor sources.
    lossless = deck.replace("Ra a 0 1Meg\n", "")
    raw = run(*args, "-", deck=lossless, code=1)["results"]["diff"]
    assert raw["output_integration"] == "trapezoidal_psd_hz"
    assert raw["input_integration"] == "possible_gain_null"


def check_windings():
    # The series secondary has Q=10,000 before coupling. None of the
    # requested points resolves the peak. The secondary loop, including
    # reflected loss, has Re Z <= R(1+k²). Bound |Im Z| in the two tails
    # by 1/(wC)-wL below and wL(1-k²)-1/(wC) above the band. Integrating
    # 4kT Re(1/Z) then misses <2e-7 of kT (L^-1)[2,2], and dividing the
    # spectrum by (wC)^2 misses <1e-8 of kT/C.
    args = ("--input", "Vin", "--band", 100, "10G", 3, "-")
    resistance = math.sqrt(1e-6/1e-9)/10000

    def transformer(k, load):
        return f"""Vin in 0 ac 1
Rp in p {resistance}
Lp p 0 1u
Ls s 0 1u
K1 Lp Ls {k}
{load}
C1 out 0 1n
.ac freq=1Meg
.measure cap v(out) mag
.measure winding i(Ls) mag
"""

    load = f"Rs s out {resistance}"
    for k in (0, .8, -.8):
        deck = transformer(k, load)
        traces = run(*args, deck=deck, code=1)["results"]
        for t in traces.values():
            assert t["output_integration"] == "passive_contour"
            assert t["input_status"] == ("possible_gain_null" if k else "zero_gain")
        close(traces["cap"]["output_rms"]**2, K*T/1e-9, 1e-8)
        close(traces["winding"]["output_rms"]**2, K*T/(1e-6*(1-k*k)), 2e-7)
    sampled = run("--sampled", *args, deck=transformer(.8, load))["results"]["cap"]
    assert sampled["output_integration"] == "trapezoidal_psd_hz"
    assert sampled["output_rms"]**2 < K*T/1e-9/4

    # With no secondary resistance the primary still damps the mode:
    # Ip=Vp=0 would force Is=0 through the mutual flux term.
    induced = transformer(.8, "Vs s out 0")
    t = run(*args, deck=induced)["results"]["cap"]
    assert t["output_integration"] == "passive_contour"
    close(t["output_rms"]**2, K*T/1e-9, 1e-8)

    # But M = Ls permits a lossless oscillation with Ip = V(n) = 0
    # and both winding voltages equal to V(x). Treating Lp as an
    # uncoupled branch would infer V(x)=0 and integrate a false residue.
    hidden = """Itest 0 n 0 ac 1
R1 n 0 4
Lp x n 4u
Ls x 0 1u
C1 x 0 1n
K1 Lp Ls .5
.ac freq=1k
.measure diff v(n,x) mag
"""
    diff = run("--input", "Itest", "--band", 100, "10G", 3, "-", deck=hidden)["results"]["diff"]
    assert diff["output_integration"] == "trapezoidal_psd_hz"

    # The open secondary sees k times the primary voltage. Subtracting
    # the two leaves only one millionth of the primary RL high-pass.
    k = .999999
    near = f"""Vin in 0 ac 1
Rp in p {resistance}
Lp p 0 1u
Ls s 0 1u
K1 Lp Ls {k}
.ac freq=1Meg
.measure diff v(p,s) mag
"""
    diff = run(*args, deck=near)["results"]["diff"]
    assert diff["output_integration"] == "passive_contour"
    a = math.tau*1e-6/resistance
    bw = 1e10-100 - (math.atan(a*1e10)-math.atan(a*100))/a
    close(diff["output_rms"]**2, 4*K*T*resistance*bw*(1-k)**2, 2e-8)

    # Series-connected windings reduce to L=sum(Li)+2 sum(Mij).
    # Integrate the real part of 1/(R+jwL) over the actual finite band.
    for mutual in (.25, -.25):
        series = f"""Vin in 0 ac 1
R1 in a 10
L1 a b 1u
L2 b c 4u
L3 c 0 9u
K12 L1 L2 .4
K23 L2 L3 .4
K13 L1 L3 {mutual}
.ac freq=1k
.measure amps i(L3) mag
"""
        t = run(*args, deck=series)["results"]["amps"]
        assert t["output_integration"] == "passive_contour"
        inductance = (14 + 2*(.4*2 + .4*6 + mutual*3))*1e-6
        scale = math.tau*inductance
        angle = math.atan(scale*1e10/10) - math.atan(scale*100/10)
        close(t["output_rms"]**2, 4*K*T*angle/scale)


def check_series():
    # 519 MHz bond-wire resonance between samples. A lossless L separates
    # the observed node from the only dissipative element in the filter.
    deck = """Vin in 0 0 ac 1
Rloss in n 1
Lbond n o 47n
Cload o 0 2p
.ac freq=1Meg
.measure load v(o) mag
"""
    args = ("--input", "Vin", "--band", "1Meg", "10G", 11, "-")
    trace = run(*args, deck=deck)["results"]["load"]
    assert trace["output_integration"] == "passive_contour"
    assert trace["input_integration"] == "constant_port_loss"
    # The full band holds kT/C. Here the two omitted tails hold <1.1e-5
    # of the variance. bench/noise/series.py gives the finite-band integral.
    close(trace["output_rms"]**2, K*T/2e-12, 1.1e-5)
    close(trace["input_rms"]**2, 4*K*T*(1e10-1e6))
    sampled = run(*args, "--sampled", deck=deck)["results"]["load"]
    assert sampled["output_rms"] < trace["output_rms"]/5

    # Every part in the loop carries the same thermal current. Its
    # integrated variance tends to kT/L, including direct R noise.
    meter = deck.replace("Lbond n", "Vm n tap 0\nLbond tap")
    currents = meter.split(".measure")[0] + "".join(
        f".measure {key} i({part}) mag\n" for key, part in
        zip("vrlcm", ("Vin", "Rloss", "Lbond", "Cload", "Vm")))
    series = run(*args, deck=currents)["results"]
    for item in series.values():
        assert item["output_integration"] == "passive_contour"
        assert item["input_integration"] == "constant_port_loss"
        close(item["output_rms"]**2, K*T/47e-9, 3e-4)
        close(item["output_rms"], series["m"]["output_rms"])
        close(item["input_rms"], trace["input_rms"])

    # Across the *series pair*, the voltage vanishes at resonance. A
    # reciprocal contour through this hidden pole would invent input noise.
    null = run(*args, deck=deck.replace("v(o)", "v(n)"), code=1)["results"]["load"]
    assert null["output_integration"] == "passive_contour"
    assert null["input_integration"] == "possible_gain_null"
    assert null["input_rms"] is None


def check_passive_currents():
    # A real current divider. Only the source and feed resistor carry
    # identical current. Both resistors contribute directly to their own
    # thermal spectrum. The capacitor sees their parallel combination.
    deck = """Vin in 0 0 ac 1
R1 in n 1k
R2 n 0 2.2k
C1 n tip 10n
Vm tip 0 0
.ac freq=1k
.measure source i(Vin) mag
.measure feed i(R1) mag
.measure load i(R2) mag
.measure cap i(C1) mag
.measure meter i(Vm) mag
"""
    args = ("--input", "Vin", "--band", 1, "1Meg", 19, "-")
    traces = run(*args, deck=deck)["results"]
    a, b, c = 1000, 2200, 1e-8
    r = a*b/(a+b)
    span = 1e6-1

    def lowpass(res):
        tau = math.tau*res*c
        return (math.atan(tau*1e6)-math.atan(tau))/tau

    band = lowpass(r)
    for name, x, y in [("source", a, b), ("feed", a, b), ("load", b, a)]:
        t = traces[name]
        assert t["output_integration"] == "passive_contour"
        close(t["output_rms"]**2, 4*K*T/x*(span-y/(x+y)*band))
    for name in ["source", "feed"]:
        assert traces[name]["input_integration"] == "passive_contour"
        close(traces[name]["input_rms"]**2, 4*K*T*(a*span+b*lowpass(b)))
    for name in ["cap", "meter"]:
        close(traces[name]["output_rms"]**2, 4*K*T/r*(span-band))

    # Far below an RC corner the port current is almost purely reactive.
    # The first neglected relative term is bounded by (2 pi R C f_hi)^2.
    low = """Vin in 0 0 ac 1
R1 in n .1
C1 n 0 1p
.ac freq=1k
.measure source i(Vin) mag
"""
    t = run("--input", "Vin", "--band", 100, "10k", 7, "-", deck=low)["results"]["source"]
    close(t["output_rms"]**2, 4*K*T*.1*(math.tau*1e-12)**2*(1e12-1e6)/3)

    # A parallel tank has a current null even though R damps the
    # original network. Opening the drive leaves a lossless mode.
    anti = low.replace("C1 n 0 1p", "C1 n 0 1u\nL1 n 0 1m")
    t = run(*args, deck=anti, code=1)["results"]["source"]
    assert t["output_integration"] == "passive_contour"
    assert t["input_integration"] == "possible_gain_null"


def check_frontend():
    args = ("--input", "drive", ROOT / "examples/filter.mi", "--experiment", "bandwidth")
    # The design asks for both magnitude and phase. Do not silently drop phase.
    assert run(*args, code=3)["error"]["code"] == "E_NOISE_PROBE"
    assert run(*args, "--observe", "Amplitude", code=3)["error"]["code"] == "E_PROBE"
    assert run(*args, "--legacy", code=3)["error"]["code"] == "E_OPTION"
    assert run(*args, "--observe", "amplitude", "--band", "1V", "2Hz", 2,
               code=3)["error"]["code"] == "E_UNIT"
    data = run("--band", "1Hz", "100kHz", 11, *args, "dut.r=2kOhm",
               "--ask", "branch = mag(tone.i(drive.p))",
               "--observe", "amplitude", "--observe", "branch", "--contributors")
    assert data["sources"] == ["dut.feed"]
    assert set(data["results"]) == {"amplitude", "branch"}
    assert data["results"]["branch"]["unit"] == "A"
    for trace in data["results"].values():
        close(trace["input_rms"], math.sqrt(4*K*T*2000*99999))

    # A voltage source and an idle current source share one folded spelling.
    deck = """net src, out
Drive = V(src, 0, 0V, ac=1V)
drive = I(out, 0, 0A)
Feed = R(src, out, 10kOhm)
feed = R(out, 0, 10kOhm)
tone = ac(freq=1Hz)
signal = mag(tone.v(out))
Signal = mag(tone.v(src, out))
"""
    typed = ("--mi", "-", "--input", "Drive", "--contributors", "--observe", "signal")
    data = run(*typed, "--mute-noise", "Feed", "--inject-current-noise", "drive", "2pA", deck=deck)
    assert data["input_unit"] == "V" and data["sources"] == ["feed", "drive"]
    assert list(data["results"]) == ["signal"]
    point = data["results"]["signal"]["points"][0]
    close(point["gain_real"], .5)
    close(point["output_psd"], 4*K*T*2500 + (5000*2e-12)**2)
    for flags, error in [
        (("--mute-noise", "FEED"), "E_NOISE"),
        (("--inject-current-noise", "Drive", "2pA"), "E_NOISE_SOURCE"),
        (("--inject-current-noise", "drive", "2pV"), "E_UNIT"),
        (("--observe", "signal"), "E_NOISE_PROBE"),
    ]:
        assert run(*typed, *flags, deck=deck, code=3)["error"]["code"] == error
    native = run("--input", "v1", "--legacy", "--observe", "NoIsE", B / "divider.cir")
    assert list(native["results"]) == ["noise"]


def check_cross():
    args = ("--input", "Vsig", B / "bridge.cir", "--contributors", "--cross", "LEFT", "right")
    baseline = run(*args)
    opposite = run(*args, "coupling=-.01")
    # Both per-source powers and signal gains match. The correct intervention
    # differs because the disturbance changes sign on only one arm.
    assert baseline["results"] == opposite["results"]
    assert baseline["stats"] == run(*args[:-3])["stats"]
    for sign, data in ((1, baseline), (-1, opposite)):
        x = data["cross"][0]
        assert (x["unit"], x["first"], x["second"]) == ("V^2/Hz", "left", "right")
        scale = 4*K*T*1000/(1+(.1*math.tau)**2)
        close(x["points"][0]["real"], sign*100*scale)
        close(x["points"][0]["difference_psd"], (2+100*(1-sign)**2)*scale)
    changed = run(*args, "--cross", "right", "left", "Cb.c=2n", "--band", 1, "1Meg", 9,
                  "--ask", "diff v(a,b) mag")
    for xy, yx, diff in zip(*(pair["points"] for pair in changed["cross"]),
                            changed["results"]["diff"]["points"], strict=True):
        w = math.tau*xy["hz"]
        target = 4*K*T*1000*100 / ((1+1j*w*1e-6)*(1-1j*w*2e-6))
        close(xy["real"], target.real)
        close(xy["imag"], target.imag)
        close(xy["imag"], -yx["imag"])
        close(xy["difference_psd"], diff["output_psd"])
    # Independent channel noise is still observable below one ULP of the
    # common-mode powers. Subtracting the printed powers gives zero.
    huge = (B / "bridge.cir").read_text().replace(".01", "1Meg")
    data = run("--input", "Vsig", "--cross", "left", "right", "-", deck=huge)
    x = data["cross"][0]["points"][0]
    close(x["difference_psd"], 2*scale)
    assert x["real"] == data["results"]["left"]["points"][0]["output_psd"]
    for flags in (("--cross", "left", "right"), ("--observe", "left"), ("--cross", "foo", "right")):
        assert run(*args, *flags, code=3)["error"]["code"] == "E_NOISE_PROBE"
    flat = run("--input", "V1", "--cross", "noise", "noise", "--band", 10, 100, 3, B / "divider.cir")
    assert flat["stats"]["solves"] == 2 and len(flat["cross"][0]["points"]) == 3
    assert all(p["difference_psd"] == 0 for p in flat["cross"][0]["points"])
    typed = ("--input", "drive", ROOT / "examples/filter.mi", "--experiment", "bandwidth",
             "--ask", "branch = mag(tone.i(drive.p))", "--observe", "amplitude", "--observe", "branch")
    x = run(*typed, "--cross", "branch", "amplitude")["cross"][0]
    assert x["unit"] == "A*V/Hz" and "difference_psd" not in x["points"][0]
    assert run(*typed, "--cross", "Branch", "amplitude", code=3)["error"]["code"] == "E_NOISE_PROBE"


def check_receiver():
    # The pin is open for each noise generator. The package resistor's
    # thermal voltage appears at the pin, but cannot drive the pad.
    deck = """Vtt mid 0 .6
Ical 0 pin 0
Lpkg pin lead 1.4n
Rpkg lead rx .4
Cpad rx 0 1p
Rterm rx mid 50
Irx rx 0 1m
.ac freq=1G
.measure pad v(rx) mag
.measure tip v(pin) mag
"""
    args = ("--input", "Ical", "--contributors")
    data = run(*args, "--band", "100Meg", "3G", 129, "-", deck=deck)
    assert data["sources"] == ["Rpkg", "Rterm"]
    pad, tip = (data["results"][name] for name in ("pad", "tip"))
    tau = 50*1e-12
    for p, t in zip(pad["points"], tip["points"], strict=True):
        w = math.tau*p["hz"]
        z = 50/(1+1j*w*tau)
        close(p["gain_real"], z.real)
        close(p["gain_imag"], z.imag)
        close(p["input_psd"], 4*K*T/50)
        assert p["source_output_psd"][0] == 0
        close(p["output_psd"], 4*K*T*z.real)
        close(t["source_output_psd"][0], 4*K*T*.4)
        close(t["output_psd"], 4*K*T*(z.real+.4))
    angle = math.atan(math.tau*3e9*tau)-math.atan(math.tau*1e8*tau)
    close(pad["output_rms"]**2, 4*K*T*50*angle/(math.tau*tau), 4e-6)

    # A weak return makes package noise small but real. A numerical
    # threshold for "open" would silently erase it.
    loaded = deck.replace("Lpkg pin lead 1.4n\nRpkg lead", "Rleak pin 0 100k\nRpkg pin")
    data = run(*args, "-", deck=loaded)
    z = 1/(1/50 + 1j*math.tau*1e9*1e-12 + 1/100000.4)
    package = data["sources"].index("Rpkg")
    close(data["results"]["pad"]["points"][0]["source_output_psd"][package],
          4*K*T*.4*abs(z/100000.4)**2, 1e-7)


def check_biased_storage():
    # A noiseless bias source changes dQ/dV but supplies no dissipation.
    # Test both polarities so replacing C by c0 or Q/V cannot pass.
    for bias in (-2, 0, 2):
        deck = f"""Vdc rail 0 {bias}
Itest 0 x 0 ac 1
R1 rail x 1k
C1 x 0 c0=1n vc1=-.25 vc2=.5
.ac freq=1k
.measure pad v(x) mag
"""
        result = run("--input", "Itest", "--contributors", "--band", .001, "100G", 4097, "-", deck=deck)
        assert result["sources"] == ["R1"]
        assert result["noise_laws"] == ["lossless_voltage_cap"]
        trace = result["results"]["pad"]
        cap = 1e-9*(1 - .25*bias + .5*bias**2)
        close(trace["output_rms"]**2, K*T/cap, 2e-5)
        for p in trace["points"][::128]:
            close(p["output_psd"], 4*K*T*1000/(1+(math.tau*p["hz"]*1000*cap)**2))


def check_coupled_equilibrium():
    # C = [[3,-2],[-2,5]] nF. Equipartition gives covariance kT inv(C),
    # hence (1,-1) inv(C) (1,-1)^T = 4/11 per nF. Varying the losses
    # moves the poles but cannot change this total differential variance.
    for resistance, saturation in (("47k", "1u"), ("470", "10u")):
        deck = f"""Itest b a 0 ac 1
Ra a 0 {resistance}
Rb b 0 1k
Dbridge a b j
.model j d(is={saturation} n=1)
Ca a 0 1n
Cb b 0 3n
Cab a b 2n
.ac freq=1k
.measure diff v(a,b) mag
"""
        r = run("--input", "Itest", "--band", .001, "100G", 4097, "-", deck=deck)
        diff = r["results"]["diff"]
        close(diff["output_rms"]**2, K*T*4/(11e-9), 2e-5)
        # Fluctuation-dissipation at the same electrical port.
        for p in diff["points"][::128]:
            close(p["output_psd"], 4*K*T*p["gain_real"], 1e-8)


def check_equilibrium():
    # A junction at equilibrium has no net current. Its differential
    # conductance still damps the capacitor and must supply kT/C variance.
    deck = """Itest 0 x 0 ac 1
D1 x 0 ideal
.model ideal d (is=1u n=1)
C1 x 0 1n
.ac freq=1
.measure v v(x) mag
"""
    q = 1.602176634e-19
    c = 1e-9
    g = 1e-6*q/(K*T)
    fc = g/(math.tau*c)
    args = ("--input", "Itest", "-")
    data = run(*args, "--band", fc*1e-7, fc*1e7, 7001, deck=deck)
    assert data["noise_laws"] == ["diode_bidirectional_shot"]
    trace = data["results"]["v"]
    for point in trace["points"][::100]:
        close(point["input_psd"], 4*K*T*g)
        close(point["output_psd"], 4*K*T/g/(1+(point["hz"]/fc)**2))
    close(trace["output_rms"]**2, K*T/c, 4e-6)
    # Explicit conventional net shot power is zero here.
    net = run(*args, "--junction-shot", "net", deck=deck)
    assert net["results"]["v"]["points"][0]["output_psd"] == 0
    assert "no_equilibrium_noise" in net["noise_laws"][0]
    fitted = deck.replace("n=1", "n=1.3")
    auto = run(*args, deck=fitted)
    assert auto["noise_laws"] == net["noise_laws"]
    assert "net_diode_shot_omits_equilibrium_fluctuations" in auto["assumptions"]
    bad = run(*args, "--junction-shot", "bidirectional", deck=fitted, code=3)
    assert bad["error"]["code"] == "E_NOISE_MODEL" and "n=1" in bad["error"]["message"]
    bad = run(*args, "--junction-shot", "other", deck=deck, code=3)
    assert bad["error"]["code"] == "E_OPTION"


def check_device_currents():
    # The same noise current drives R and C in opposite directions. A
    # noiseless VCCS sees the node voltage, independent of its output load.
    deck = """I1 0 d 10u ac 1
R1 d 0 1k
C1 d 0 1n
G1 load 0 d 0 2m
Rload load 0 10
.ac freq=10k
.measure r i(R1) mag
.measure c i(C1) mag
.measure g i(G1) mag
"""
    for nonlinear in (False, True):
        card = deck.replace("1n", "c0=1n vc1=10 vc2=40") if nonlinear else deck
        cap = 1e-9*(1 + .1 + .004 if nonlinear else 1)
        data = run("--input", "I1", "--contributors", "--cross", "r", "c",
                   "--band", "1k", "1Meg", 7, "--reference", "17k", "-", deck=card)
        for k, x in enumerate(data["cross"][0]["points"]):
            wc = math.tau*x["hz"]*cap
            z = 1/(.001 + 1j*wc)
            floor = 4*K*T/1000
            loop = floor*abs(1j*wc*z)**2
            close(x["real"], -loop)
            close(x["difference_psd"], 4*loop)
            for name, gain in (("r", z*.001), ("c", z*1j*wc), ("g", z*.002)):
                p = data["results"][name]["points"][k]
                close(p["gain_real"], gain.real)
                close(p["gain_imag"], gain.imag)
                close(p["output_psd"], floor*abs(gain)**2 if name == "g" else loop)
                assert p["source_output_psd"][1] == 0
        close(data["results"]["c"]["reference_gain"],
              abs(1j*math.tau*17e3*cap/(.001+1j*math.tau*17e3*cap)))

    # Under a perfect current bias, the resistor's thermal and excess
    # currents cancel their own induced voltage response. A voltage clamp
    # exposes both spectra independently of that cancellation.
    card = """I1 0 d 1m ac 1
R1 d 0 film w=1u l=1u
.model film R (rsh=1k kf=1e-30 af=2)
.ac freq=100
.measure r i(R1) mag
"""
    p = run("--input", "I1", "--contributors", "-", deck=card)["results"]["r"]["points"][0]
    close(p["gain_real"], 1)
    assert p["output_psd"] < 1e-50
    err = run("--input", "I1", "--source-resistor", "R1", "-", deck=card, code=3)
    assert err["error"]["code"] == "E_NOISE_SOURCE"
    clamp = card.replace("I1 0 d 1m", "V1 d 0 1")
    p = run("--input", "V1", "--contributors", "-", deck=clamp)["results"]["r"]["points"][0]
    thermal, excess = p["source_output_psd"]
    close(thermal, 4*K*T/1000)
    close(excess, 1e-30*.001**2/(1e-12*100))

    # At Vds=0 each MOS has the Johnson floor of its own conductance.
    # Two opposite drains share external nodes but have independent paths.
    deck = """Vdrive d 0 0 ac 1
Vg g 0 .8
M1 d g 0 0 n
M2 0 g d 0 n
.model n nmos (kp=200u vto=.4 cgd=1p)
.ac freq=1meg
.measure a i(M1) mag
.measure b i(M2) mag
.measure clamp i(Vdrive) mag
"""
    data = run("--input", "Vdrive", "--contributors", "--cross", "a", "clamp",
               "--cross", "b", "clamp", "-", deck=deck)
    floor = 4*K*T*80e-6
    for i, q in enumerate(("a", "b")):
        p = data["results"][q]["points"][0]
        close(p["gain_real"], (1-2*i)*80e-6)
        close(p["output_psd"], floor)
        assert p["source_output_psd"][1-i] == 0
        close(data["cross"][i]["points"][0]["real"], (2*i-1)*floor)

    # A channel with both ends grounded transfers no noise to the
    # network. Its drain is still noisy. Cgd makes the signal measurable.
    tied = """Vdrive g 0 .8 ac 1
M1 0 g 0 0 n
.model n nmos (kp=200u vto=.4 cgd=1p)
.ac freq=1meg
.measure a i(M1) mag
"""
    p = run("--input", "Vdrive", "-", deck=tied)["results"]["a"]["points"][0]
    close(p["gain_imag"], -math.tau*1e6*1e-12)
    close(p["output_psd"], floor)


def check_compact_currents(osdi):
    # A series 0 V source exposes the same terminal through an independent
    # MNA row. Exercise noise-only contact rebinding and correlated paths.
    models = [
        ((), f"w=1u l=180n\n.model n nmos (level=54 version=4.8.3 vth0=.4 u0=.05 tnoimod={i})")
        for i in range(3)
    ]
    models.append((("--osdi", osdi), "l=30n nfin=2\n.model n nmos (level=111 rdsmod=2)"))
    for flags, card in models:
        for drain, source in (("d", "0"), ("0", "d"), ("d", "d"), ("0", "0")):
            v = 0 if drain == source else .12
            base = f"Vg g 0 .8 ac 1\nVd d 0 {v}\n"
            mos = f" g {source} 0 n {card}\n.ac freq=10meg\n"
            args = (*flags, "--input", "Vg", "--band", "1k", "100G", 9, "-")
            bare = base + f"M1 {drain}" + mos + ".measure tap i(M1) mag\n"
            meter = base + f"Vsense {drain} x 0\nM1 x" + mos + ".measure tap i(Vsense) mag\n"
            a, b = (run(*args, deck=text)["results"]["tap"]["points"] for text in (bare, meter))
            for direct, series in zip(a, b, strict=True):
                assert series["output_psd"] > 0
                for key in ("gain_real", "gain_imag", "output_psd"):
                    close(direct[key], series[key], 1e-8)


def check_devices():
    q = 1.602176634e-19
    args = ("--input", "Vbias", "--contributors", "--band", 1, 100, 3, "-")
    deck = (ROOT / "tests/noise/diode.cir").read_text()
    for v in (.2, 0, -.2):
        diode = deck.replace("0.2", str(v)).replace("n=1)", "n=1 kf=1e-17 af=1.2)")
        physical = run(*args, "--junction-shot", "bidirectional", deck=diode)
        point = physical["results"]["test"]["points"][0]
        close(point["source_output_psd"][0], 2*q*1e-14*(1+math.exp(v*q/(K*T))))
        report = run(*args, "--junction-shot", "net", deck=diode)
        assert report["sources"] == ["D1.id", "D1.1overf"]
        current = abs(1e-14*math.expm1(v*q/(K*T)))
        for point in report["results"]["test"]["points"]:
            shot, flicker = point["source_output_psd"]
            close(shot, 2*q*current)
            close(flicker, 1e-17*current**1.2/point["hz"])

    # Ideal voltage clamps give each intrinsic current source unit transfer
    # to its own meter and zero transfer to the other. Vbc = 0 by design.
    for kind, v in (("npn", .65), ("pnp", -.65)):
        deck = f"""Vbias b 0 {v} ac 1
Vc c 0 {v}
Q1 c b 0 x area=3
.model x {kind} (is=1e-16 bf=80 kf=5e-19 af=1.1)
.ac freq=1
.measure ic i(Vc) mag
.measure ib i(Vbias) mag
"""
        report = run(*args, deck=deck)
        assert report["sources"] == ["Q1.ic", "Q1.ib", "Q1.1overf"]
        vt = 1.38064852e-23*T/1.6021766208e-19
        ic = 3e-16*math.expm1(abs(v)/vt)
        ib = ic/80
        for terminal, expected in (("ic", 2*q*ic), ("ib", 2*q*ib)):
            for p in report["results"][terminal]["points"]:
                c, b, flicker = p["source_output_psd"]
                close(c if terminal == "ic" else b, expected)
                close(b if terminal == "ic" else c, 0.)
                close(flicker, 5e-19*ib**1.1/p["hz"] if terminal == "ib" else 0.)

        # Extrinsic RB, RC and RE must contribute exactly once, each
        # divided by area. Compare to a hand-expanded network.
        series = deck.replace("bf=80", "bf=80 rb=30 rc=6 re=3")
        explicit = deck.replace("Q1 c b 0", "Rb b bi 10\nRc c ci 2\nRe ei 0 1\nQ1 ci bi ei")
        expanded, manual = [run(*args, deck=d) for d in [series, explicit]]
        assert expanded["sources"][:3] == ["r(Q1.c)", "r(Q1.b)", "r(Q1.e)"]
        for name in ["ic", "ib"]:
            for x, y in zip(expanded["results"][name]["points"],
                            manual["results"][name]["points"], strict=True):
                close(x["output_psd"], y["output_psd"])

    # The gate source sets gm. Reversing D/S and changing polarity
    # preserve power. --kelvin only affects explicit resistors.
    for kind, sign in (("n", 1), ("p", -1)):
        for pins in ("d g 0", "0 g d"):
            for element, model, gm in [
                ("M1", f"{kind}mos vto={sign*.4} kp=1m kf=1e-25 noise_cox=.01", .0006),
                ("J1", f"{kind}jf vto=-1 beta=100u", .0002),
            ]:
                mos = element == "M1"
                deck = f"""Vbias g 0 {sign if mos else 0} ac 1
Vd d 0 {sign*3}
{element} {pins} {"0" if mos else ""} dev
.model dev {model}
.ac freq=1
.measure i i(Vd) mag
"""
                report = run(*args, "--kelvin", 77, deck=deck)
                close(report["device_kelvin"], T)
                for point in report["results"]["i"]["points"]:
                    power = 4*K*T*(2/3)*gm
                    if mos:
                        power += 1e-25*gm**2/(.01*1e-12*point["hz"])
                    close(point["output_psd"], power)

    # At Vds = 0 the default must reproduce the channel's Johnson floor.
    # Older gm-only models predicted zero regardless of the conductance.
    deck = """Vbias d 0 0 ac 1
Vg g 0 1
M1 d g 0 0 dev
.model dev nmos (kp=1m nlev=3)
.ac freq=1
.measure i i(Vbias) mag
"""
    limitation = "gm_only_mos1_omits_zero_bias_channel_noise"
    for choice in ("", "nlev=3", "nlev=2", "nlev=1", "nlev=0"):
        report = run(*args, deck=deck.replace("nlev=3", choice))
        thermal = choice in ("", "nlev=3")
        assert (limitation in report["assumptions"]) == (not thermal)
        close(report["results"]["i"]["points"][0]["output_psd"], 4*K*T*.001 if thermal else 0.)
    # A pass transistor at rest is the only discharge path. Changing
    # polarity or channel width changes bandwidth but leaves kT/C intact.
    for kind, gate, width in (("nmos", 1, 1), ("pmos", -1, 4)):
        cell = f"""Itest 0 x 0 ac 1
Vg g 0 {gate}
M1 x g 0 0 dev w={width}u l=1u
.model dev {kind} (kp=1m vto=0)
C1 x 0 1n
.ac freq=1k
.measure v v(x) mag
"""
        report = run("--input", "Itest", "--band", .01, "1T", 4097, "-", deck=cell)
        assert report["noise_laws"] == ["mos1_channel_nlev3"]
        trace = report["results"]["v"]
        close(trace["output_rms"]**2, K*T/1e-9, 2e-5)
        for p in trace["points"][::128]:
            close(p["output_psd"], 4*K*T*p["gain_real"], 1e-8)
    for bad in ["kf=-1", "af=-.1", "nlev=4", "nlev=2.5", "noise_cox=0"]:
        failure = run(*args, deck=deck.replace("nlev=3", bad), code=3)
        assert failure["error"]["code"] == "E_RANGE", failure


def behavioral_control():
    # Independent 50 and 25 ohm resistors feed gains 3 and +/-6.
    # An ideal voltage buffer and a transconductance into 1 ohm
    # give the same result. The latter uses a noiseless termination.
    for amp in ("B1 out 0 V={3*V(in) + 6*V(ctrl)}",
                "B1 out 0 V={3*V(in) - 6*V(ctrl)}",
                "B1 0 out I={3*V(in) - 6*V(ctrl)}\nGload out 0 out 0 1"):
        deck = f"""Vin src 0 0 ac 1
Rs src in 50
Rn ctrl 0 25
{amp}
.ac freq=1Meg
.measure y v(out) mag
"""
        row = run("--input", "Vin", "--source-resistor", "Rs", "--contributors", "-", deck=deck)
        point = row["results"]["y"]["points"][0]
        close(point["gain_real"], 3)
        close(point["output_psd"], 4*K*T*(9*50 + 36*25))
        assert row["sources"] == ["Rs", "Rn"]


def test():
    behavioral_control()
    check_cross()
    check_frontend()
    result = run("--input", "v1", "--band", 1, "100k", 501, "--contributors", B / "divider.cir")
    t = result["results"]["noise"]
    assert result["sources"] == ["R1", "R2"] and result["stats"]["solves"] == 2
    full = math.sqrt(4*K*T*5000*99999)
    close(t["output_rms"], full)
    close(t["input_rms"], 2*full)
    half = run("--input", "V1", "--mute-noise", "r2", B / "divider.cir")
    h = half["results"]["noise"]
    assert "output_rms" not in h and half["muted_resistors"] == ["r2"]
    close(h["points"][0]["output_psd"], 2*K*T*5000)
    close(h["points"][0]["gain_real"], .5)
    for temp in (77, 300, 516):
        r = run("--input", "V1", "--kelvin", temp, B / "divider.cir", "R2.r=20k")
        close(r["results"]["noise"]["points"][0]["output_psd"], 4*K*temp*20000/3)

    # Keep every sample at physical frequencies when assessing integration.
    y = run("--input", "v1", "--band", 1, "100k", 1001, B / "filter.cir")["results"]["noise"]
    w = 2*math.pi*.005
    band = (math.atan(w*1e5)-math.atan(w))/w
    close(y["output_rms"], math.sqrt(4*K*T*5000*band), 2e-5)
    close(y["input_rms"], 2*full)
    for p in y["points"]:
        gain = .5 / (1+1j*w*p["hz"])
        close(p["gain_real"], gain.real)
        close(p["gain_imag"], gain.imag)
        close(p["input_psd"], 4*K*T*20000)
        close(p["output_psd"], p["input_psd"] * abs(gain)**2)

    assert y["output_integration"] == "passive_contour"
    assert y["input_integration"] == "constant_port_loss"
    close(y["output_rms"], math.sqrt(4*K*T*5000*band))
    wide = run("--input", "V1", "--band", 1, "1e28", 3, B / "filter.cir",
               "R1.r=2k", "R2.r=2k", "C1.c=100u")["results"]["noise"]
    low = math.tau*.1
    close(wide["output_rms"], math.sqrt(4*K*T*1000*(math.pi/2-math.atan(low))/low))
    check_resonance()
    check_series()
    check_windings()
    check_passive_currents()
    check_noiseless()

    tia = run("--input", "Iphoto", "--inject-current-noise", "Iphoto", "2p",
              "--contributors", B / "tia.cir")
    p = tia["results"]["noise"]["points"][0]
    assert tia["input_psd_unit"] == "A^2/Hz" and tia["sources"] == ["Rf", "Iphoto"]
    close(p["input_psd"], 4*K*T/1e5+4e-24)
    close(sum(p["source_output_psd"]), p["output_psd"])

    # The two divider gains cancel. Real resistor noise survives subtraction.
    balanced = """V1 in 0 0 ac 1
R1 in a 1k
R2 a 0 2k
R3 in b 2k
R4 b 0 4k
.ac freq=1
.measure diff v(a,b) mag
.measure single v(a) mag
"""
    bridge = run("--input", "V1", "--band", 1, 10, 2, "-", deck=balanced, code=1)
    d = bridge["results"]["diff"]
    assert d["input_status"] == "zero_gain" and d["input_rms"] is None
    assert all(p["input_psd"] is None for p in d["points"])
    close(d["output_rms"], math.sqrt(4*K*T*2000*9))
    assert bridge["status"] == "incomplete" and bridge["results"]["single"]["input_rms"]

    # A weak asymmetry is real even when gain is too poorly conditioned
    # for input referral. The adjoint and its residual are both complex.
    for cap in (0, 1e-6):
        deck = """V1 in 0 ac 1
R1 in a 1
R2 in b 1
R3 a 0 1
R4 b 0 1
R5 a 0 1e21
E1 out 0 a b 1
Rload out 0 1k
.ac freq=1k
.measure sense v(out) mag
"""
        if cap:
            deck += f"Ca a 0 {cap}\nCb b 0 {cap}\n"
        row = run("--input", "V1", "-", deck=deck, code=1)
        point = row["results"]["sense"]["points"][0]
        assert point["input_psd"] is None and point["input_status"] == "uncertain_gain", point
        expected = -1e-21/(2+1j*math.tau*1e3*cap)**2
        actual = complex(point["gain_real"], point["gain_imag"])
        assert abs(actual-expected) <= 1e-9*abs(expected), point

    # Add a reactive coupling. Phase cancellation can leave a roundoff
    # residue where the two voltage gains are mathematically identical.
    coupled = balanced.replace("R1 in a 1k", "R1 in a 2k").replace(
        "R4 b 0 4k", "R4 b 0 2k\nCc a b 100n")
    r = run("--input", "V1", "--band", 1, "100k", 9, "-", deck=coupled, code=1)
    for point in r["results"]["diff"]["points"]:
        assert point["input_psd"] is None and point["input_status"] in ("zero_gain", "uncertain_gain")
        assert point["output_psd"] > 0

    for source, feed in [("V1", "V1 feed 0 0 ac 1\nE1 in 0 feed 0 1"),
                         ("V1", "V1 feed 0 0 ac 1\nL1 feed in 500u"),
                         ("I1", "I1 0 in 0 ac 1")]:
        shifted = coupled.replace("V1 in 0 0 ac 1", feed)
        r = run("--input", source, "--band", 1, "100k", 9, "-", deck=shifted, code=1)
        assert all(p["input_psd"] is None for p in r["results"]["diff"]["points"])

    tiny = """Vin signal 0 0 ac 1
Eatten rail 0 signal 0 1e-20
R1 rail mid 10k
R2 mid 0 10k
.ac freq=1234
.measure tiny v(mid) mag
"""
    r = run("--input", "Vin", "-", deck=tiny)
    close(r["results"]["tiny"]["points"][0]["gain_real"], 5e-21)

    for case, expected in [
        (["--band", 1, 0, 2, B / "divider.cir"], "E_NOISE_FREQ"),
        (["--mute-noise", "X", B / "divider.cir"], "E_NOISE"),
        (["--inject-current-noise", "V1", "2p", B / "divider.cir"], "E_NOISE_SOURCE"),
        (["--kelvin", 0, B / "divider.cir"], "E_NOISE"),
        (["--band", "1", "1k", "1.5", B / "divider.cir"], "E_NOISE_FREQ"),
    ]:
        assert run("--input", "V1", *case, code=3)["error"]["code"] == expected
    check_devices()
    check_channel()
    check_device_currents()
    if "--osdi" in sys.argv:
        check_compact_currents(sys.argv[sys.argv.index("--osdi")+1])
    check_equilibrium()
    check_receiver()
    check_biased_storage()
    check_coupled_equilibrium()
    folded = """V1 in 0 0 ac 1
.parallel 2 in
R1 in a 1k
R2 a 0 1k
.endparallel
.ac freq=1
.measure a v(a) mag
"""
    assert run("--input", "V1", "-", deck=folded, code=3)["error"]["code"] == "E_NOISE_UNSUPPORTED"


if __name__ == "__main__":
    test()
