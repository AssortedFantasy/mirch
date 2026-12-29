"""Coupled DC+AC adjoint sensitivity checks across linear, nonlinear, RF and Physics IR circuits."""
import json
import math
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
MIRCH = sys.argv[1] if len(sys.argv) > 1 else str(ROOT / "out/mirch")


def run_mirch(*args, text=None, ok=True):
    p = subprocess.run([MIRCH, *args], input=text, capture_output=True, text=True, timeout=30)
    assert (p.returncode == 0) == ok, (args, p.returncode, p.stderr, p.stdout)
    return [json.loads(line) for line in p.stdout.splitlines()]


def ac_grad(deck, *extra, mi=False, ok=True):
    flags = ["sensitivity", "--json"] + (["--mi"] if mi else []) + ["-", *extra]
    return run_mirch(*flags, text=deck, ok=ok)[0]


def ac_eval(deck, *extra, mi=False):
    flags = ["--generic"] + (["--mi"] if mi else []) + ["-", *extra]
    return run_mirch(*flags, text=deck, ok=True)[0]["results"]


def check_close(label, got, ref, atol=1e-9, rtol=1e-5):
    tol = atol + rtol * max(abs(got), abs(ref))
    assert abs(got - ref) <= tol, f"{label}: got={got!r}, ref={ref!r}, diff={abs(got-ref):.3e}, tol={tol:.3e}"


def verify_vs_fd(label, deck, params=None, eps=1e-6, atol=1e-8, rtol=2e-5, mi=False, units=None):
    report = ac_grad(deck, mi=mi)
    assert report["status"] == "ok", report
    names = list(report["parameters"].keys()) if params is None else list(params)
    for name in names:
        nom = report["parameters"][name]
        step = eps * abs(nom) if nom != 0 else eps
        u = (units or {}).get(name, "")
        plus = ac_eval(deck, f"{name}={nom + step:.17g}{u}", mi=mi)
        minus = ac_eval(deck, f"{name}={nom - step:.17g}{u}", mi=mi)
        for qname, item in report["results"].items():
            assert item["status"] == "ok", (label, qname, item)
            got = item["derivatives"][name]
            ref = (plus[qname]["value"] - minus[qname]["value"]) / (2.0 * step)
            # Scale tolerance by nominal value when parameter is tiny (e.g. fF/um).
            scale = abs(nom) if nom != 0 else 1.0
            check_close(f"{label}/{qname}/d({name})", got * scale, ref * scale, atol=atol, rtol=rtol)
    return report


def test_filter_mi_and_frequency():
    deck = ROOT / "examples/filter.mi"
    # Base AC sensitivity on examples/filter.mi
    rows = run_mirch("sensitivity", "--experiment", "bandwidth", "--json", str(deck))
    r = rows[0]
    assert r["method"] == "ac" and r["reverse_factors"] == 1 and r["reverse_solves"] == 2
    assert r["parameters"] == {"dut.feed.value": 1000.0, "dut.store.value": 1e-9}
    amp = r["results"]["amplitude"]
    lag = r["results"]["lag"]
    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    check_close("filter/amp", amp["value"], inv_sqrt2, atol=1e-14, rtol=1e-14)
    check_close("filter/lag", lag["value"], -45.0, atol=1e-12, rtol=1e-12)
    # At wRC = 1: d|H|/d(log R) = d|H|/d(log C) = -1/(2*sqrt(2)), d(phase)/d(log R) = -90/pi deg
    for field, nom in r["parameters"].items():
        check_close(f"filter/amp/{field}", amp["derivatives"][field] * nom, -0.5 * inv_sqrt2, atol=1e-13, rtol=1e-13)
        check_close(f"filter/lag/{field}", lag["derivatives"][field] * nom, -90.0 / math.pi, atol=1e-12, rtol=1e-12)

    # Exact frequency derivative (--wrt tone.freq and --wrt ac.freq) -> exact group delay!
    for alias in ("tone.freq", "ac.freq"):
        rf = run_mirch("sensitivity", "--experiment", "bandwidth", "--json", "--wrt", alias, str(deck))[0]
        assert rf["derivative_scope"]["parameter"] == "checked_binding"
        assert rf["derivative_scope"]["linked_inputs"] == [{"field": alias, "target": "tone", "input": "freq"}]
        # d|H|/df = -pi*RC/sqrt(2), d(phase)/df = -180*RC deg/Hz (group delay = RC/2 = 0.5 us)
        check_close(f"filter/amp/{alias}", rf["results"]["amplitude"]["derivatives"][alias],
                    -math.pi * 1e-6 * inv_sqrt2, atol=1e-18, rtol=1e-13)
        check_close(f"filter/lag/{alias}", rf["results"]["lag"]["derivatives"][alias],
                    -180.0 * 1e-6, atol=1e-18, rtol=1e-13)
        assert rf["results"]["amplitude"]["fixed_experiment_derivatives"][alias] == 0.0

    # --wrt original_tau (parameter entering tone.freq)
    rt = run_mirch("sensitivity", "--experiment", "bandwidth", "--json", "--wrt", "original_tau", str(deck))[0]
    check_close("filter/amp/tau", rt["results"]["amplitude"]["derivatives"]["original_tau"] * 1e-6,
                +0.5 * inv_sqrt2, atol=1e-13, rtol=1e-13)
    check_close("filter/lag/tau", rt["results"]["lag"]["derivatives"]["original_tau"] * 1e-6,
                +90.0 / math.pi, atol=1e-12, rtol=1e-12)

    # --wrt drive.ac (AC excitation amplitude)
    ra = run_mirch("sensitivity", "--experiment", "bandwidth", "--json", "--wrt", "drive.ac", str(deck))[0]
    check_close("filter/amp/ac", ra["results"]["amplitude"]["derivatives"]["drive.ac"], inv_sqrt2, atol=1e-14, rtol=1e-14)
    check_close("filter/lag/ac", ra["results"]["lag"]["derivatives"]["drive.ac"], 0.0, atol=1e-14, rtol=1e-14)

    # Linked corner frequency: freq tracks 1/(2*pi*dut.feed.value*dut.store.value)
    # -> total d/d(dut.c) is IDENTICALLY ZERO while fixed_experiment_derivatives is nonzero!
    tracking = """component Filter(input, output, ref; r=1kOhm, c=1nF) {
    feed = R(input, output, r)
    store = C(output, ref, c)
}
net src, out
dut = Filter(input=src, output=out, ref=0)
drive = V(src, 0, 0V, ac=1V)
tone = ac(freq=1 / (6.283185307179586 * dut.r * dut.c))
amplitude = mag(tone.v(out))
lag = phase(tone.v(out))
"""
    trk = ac_grad(tracking, "--wrt", "dut.c", mi=True)
    check_close("tracking/amp/total", trk["results"]["amplitude"]["derivatives"]["dut.c"] * 1e-9, 0.0, atol=1e-13)
    check_close("tracking/lag/total", trk["results"]["lag"]["derivatives"]["dut.c"] * 1e-9, 0.0, atol=1e-12)
    check_close("tracking/amp/fixed", trk["results"]["amplitude"]["fixed_experiment_derivatives"]["dut.c"] * 1e-9,
                -0.5 * inv_sqrt2, atol=1e-13, rtol=1e-13)
    check_close("tracking/lag/fixed", trk["results"]["lag"]["fixed_experiment_derivatives"]["dut.c"] * 1e-9,
                -90.0 / math.pi, atol=1e-12, rtol=1e-12)

    # --stream --reuse frequency sweep + edit + undo
    stream = f'base "{deck}"\nhigh - tone.freq=1MHz\nwide - dut.c=2nF\nundo -\n'
    srows = run_mirch("sensitivity", "--experiment", "bandwidth", "--stream", "--reuse", "--json", text=stream)
    assert len(srows) == 4
    assert srows[0]["results"] == srows[3]["results"]
    assert srows[1]["results"]["amplitude"]["value"] < srows[0]["results"]["amplitude"]["value"]
    assert srows[2]["parameters"]["dut.store.value"] == 2e-9


def test_twin_t_notch_singularity():
    # Exact passive twin-T notch at f = 1/(2*pi*1k*1u) = 159.15494309189535 Hz
    f0 = 1.0 / (2.0 * math.pi * 1e3 * 1e-6)
    notch = f"""V1 in 0 0 ac 1
R1 in a 1k
R2 a out 1k
C3 a 0 2u
C1 in b 1u
C2 b out 1u
R3 b 0 500
.ac freq={f0:.17g}
.measure re v(out) real
.measure im v(out) imag
.measure mg v(out) mag
.measure ph v(out) phase
"""
    # Exact null: real & imag are differentiable, mag & phase must refuse cleanly
    # (note: with exact binary64 f0, v(out) may be ~1e-16; force exact 0 with balanced bridge too!)
    bridge = """V1 in 0 0 ac 1
R1 in a 1k
R2 a 0 1k
R3 in b 1k
R4 b 0 1k
.ac freq=1k
.measure re v(a,b) real
.measure im v(a,b) imag
.measure mg v(a,b) mag
.measure ph v(a,b) phase
"""
    b = ac_grad(bridge, ok=False)
    assert b["status"] == "incomplete"
    assert b["results"]["mg"]["status"] == "singular_magnitude"
    assert "derivatives" not in b["results"]["mg"]
    assert b["results"]["ph"]["status"] == "undefined_phase"
    assert "derivatives" not in b["results"]["ph"]
    assert b["results"]["re"]["status"] == "ok"
    assert b["results"]["im"]["status"] == "ok"
    # At balanced bridge v(a,b) = 0: d(v(a)-v(b))/dR1 = -0.25/R1 = -2.5e-4 V/Ohm
    check_close("bridge/re/R1", b["results"]["re"]["derivatives"]["R1.r"], -2.5e-4, atol=1e-14, rtol=1e-12)
    check_close("bridge/re/R3", b["results"]["re"]["derivatives"]["R3.r"], +2.5e-4, atol=1e-14, rtol=1e-12)

    # The response is (39-b)/(D + E/L). An exactly balanced bridge is
    # insensitive to its load. Moving b a single ulp recovers a real slope.
    for b in [39., math.nextafter(39., 0)]:
        loaded = f"""V1 v 0 ac 1
R1 v a 1
R2 a 0 3
R3 v b 13
R4 b 0 {b!r}
R5 a b 5
.ac freq=1
.measure re v(a,b) real
"""
        re = ac_grad(loaded)["results"]["re"]
        d, e = 4*(b+13), 3*(b+13)+4*13*b
        ref = (39-b)/(d+e/5)
        check_close("bridge loaded", re["value"], ref, atol=0, rtol=1e-14)
        check_close("bridge load derivative", re["derivatives"]["R5.r"],
                    ref*e/(25*(d+e/5)), atol=0, rtol=1e-14)
        assert re["frequency_derivative"] == 0, re

    # Off-notch twin-T: all four metrics match FD to high precision
    off = notch.replace(f"freq={f0:.17g}", f"freq={1.05*f0:.17g}")
    verify_vs_fd("twin_t_off", off, atol=1e-9, rtol=1e-5)


def test_nonlinear_mos_bias_shift():
    # 1. Self-biased common-source stage with AC-bypassed Rbias:
    #    Rbias is shorted at AC through Cbypass, so its ONLY effect on AC gain
    #    and phase is via the DC bias shift of M1 (gm, gds)!
    #    Without the DC-bias-shift adjoint, d(gain)/d(Rbias) would be falsely ~0!
    cs_bypass = """Vdd vdd 0 2.5
Vin in 0 0 ac 1
Cin in g 1u
Rbias1 vdd g 150k
Rbias2 g 0 100k
M1 out g s b nmod w=10u l=1u
Rs s 0 200
Cs s 0 10u
Rd vdd out 2k
Cload out 0 5p
Vb b 0 -0.4
.model nmod nmos (level=1 vto=0.5 kp=200u lambda=0.03 gamma=0.4 phi=0.7 cgs=40f cgd=15f)
.ac freq=5Meg
.measure re v(out) real
.measure im v(out) imag
.measure gain v(out) mag
.measure ph v(out) phase
.measure isup i(Vdd) mag
"""
    rep = verify_vs_fd("cs_mos_bias", cs_bypass, atol=1e-8, rtol=2e-5)
    # Confirm Rbias1/Rbias2 actually have strong nonzero DC-bias-shift derivatives!
    assert abs(rep["results"]["gain"]["derivatives"]["Rbias1.r"] * 150e3) > 1.0
    assert abs(rep["results"]["ph"]["derivatives"]["Rbias1.r"] * 150e3) > 1e-3

    # 2. Two-stage Miller-compensated NMOS+PMOS op-amp (16+ parameters)
    opamp = """Vdd rail 0 1.8
Vref ref 0 0.9
Vsignal input ref 0 ac 1
Rfeed out feedback 30k
Rref feedback ref 30k
Rbias rail bias 40k
Mref bias bias 0 0 n w=5u l=500n
Mtail tail bias 0 0 n w=10u l=500n
Mminus left feedback tail 0 n w=12u l=500n
Mplus right input tail 0 n w=12u l=500n
Mcopy left left rail rail p w=16u l=500n
Mload right left rail rail p w=16u l=500n
Mdrive out right rail rail p w=60u l=500n
Msink out bias 0 0 n w=20u l=500n
Rzero right zero 2k
Cmiller zero out 1.2p
Cload out 0 2.5p
.model n nmos (level=1 vto=0.42 kp=220u lambda=0.04 gamma=0.35 phi=0.7 cgs=20f cgd=8f)
.model p pmos (level=1 vto=-0.44 kp=110u lambda=0.05 gamma=0.3 phi=0.7 cgs=25f cgd=10f)
.ac freq=2Meg
.measure gain v(out) mag
.measure ph v(out) phase
.measure re v(out) real
.measure im v(out) imag
"""
    verify_vs_fd("opamp_2stage", opamp, atol=1e-7, rtol=3e-5)

    # 3. Triode + reversed-drain + forward-body-bias NMOS and PMOS
    triode_rev = """Vdd vdd 0 1.2
Vg g 0 1.15
Vb b 0 0.3
Vs src 0 0.1 ac 1
R1 vdd d 5k
R2 src s 4k
Mn d g s b nmod w=4u l=1u
Mp p g vdd vdd pmod w=6u l=1u
R3 p 0 8k
C1 d p 2p
.model nmod nmos (level=1 vto=0.35 kp=180u lambda=0.03 gamma=0.4 phi=0.65 cgs=10f cgd=5f)
.model pmod pmos (level=1 vto=-0.35 kp=90u lambda=0.04 gamma=0.35 phi=0.65 cgs=12f cgd=6f)
.ac freq=10Meg
.measure vd v(d) mag
.measure phd v(d) phase
.measure vp v(p) mag
"""
    verify_vs_fd("mos_triode_fwd_body", triode_rev, atol=1e-8, rtol=3e-5)

    # Reversed drain-source (V_source > V_drain on NMOS, V_drain > V_source on PMOS)
    reversed_mos = """Vhi hi 0 1.8
Vg g 0 1.2
Vin in 0 0.2 ac 1
Rs hi s 2k
Rd d in 3k
Mn d g s 0 nmod w=5u l=1u
Rps lo ps 2k
Rpd pd hi 3k
Vlo lo 0 0.1
Mp pd g ps hi pmod w=8u l=1u
C1 d pd 5p
.model nmod nmos (level=1 vto=0.4 kp=200u lambda=0.04 gamma=0.4 phi=0.7 cgs=10f cgd=5f)
.model pmod pmos (level=1 vto=-0.4 kp=100u lambda=0.05 gamma=0.3 phi=0.7 cgs=12f cgd=6f)
.ac freq=5Meg
.measure vd v(d) mag
.measure phd v(d) phase
.measure vpd v(pd) mag
"""
    verify_vs_fd("mos_reversed", reversed_mos, atol=1e-8, rtol=3e-5)

    # 4. Checked .mi with --wrt on DC rail (pure DC bias shift!)
    mi_amp = """param rail = 2.0V
param gain_r = 3kOhm
nch = NMOS(vto=0.4V, kp=200[uA/V^2], lambda=0.03[1/V], cgs=20fF, cgd=10fF)
net vdd, g, out
sup = V(vdd, 0, rail)
sig = V(g, 0, 0.8V, ac=1V)
load = R(vdd, out, gain_r)
cap = C(out, 0, 2pF)
m1 = MOS(d=out, g=g, s=0, b=0, model=nch, w=8um, l=1um)
tone = ac(freq=10MHz)
amp = mag(tone.v(out))
ph = phase(tone.v(out))
"""
    rep_rail = ac_grad(mi_amp, "--wrt", "rail", mi=True)
    p_hi = ac_eval(mi_amp, "rail=2.0001V", mi=True)
    p_lo = ac_eval(mi_amp, "rail=1.9999V", mi=True)
    for key in ("amp", "ph"):
        got = rep_rail["results"][key]["derivatives"]["rail"]
        ref = (p_hi[key]["value"] - p_lo[key]["value"]) / 2e-4
        check_close(f"mi_amp/rail/{key}", got, ref, atol=1e-8, rtol=2e-5)
    assert abs(rep_rail["results"]["amp"]["derivatives"]["rail"]) > 1e-2


def test_diode_and_mi_params():
    # Native Shockley diode AC attenuator at 125 C
    diode_deck = """Vbias vdd 0 1.2
Vac in 0 0 ac 1
Rb vdd a 1k
Cin in a 10u
D1 a 0 dmod
Cload a 0 10p
.model dmod d (is=1e-14 n=1.2 eg=1.11 xti=3 tnom=27)
.temp 125
.ac freq=5Meg
.measure mag_a v(a) mag
.measure ph_a v(a) phase
"""
    verify_vs_fd("diode_125c", diode_deck, atol=1e-9, rtol=2e-5)

    # Checked .mi diode parameters via --wrt (is, ideality, eg, xti, tnom) at 125 C
    mi_diode = """param p_is = 1e-14A
param p_n = 1.2
param p_eg = 1.11V
param p_xti = 3
param p_tnom = 300.15K
net vdd, in, a
vb = V(vdd, 0, 1.2V)
vac = V(in, 0, 0V, ac=1V)
rb = R(vdd, a, 1kOhm)
cin = C(in, a, 10uF)
d1 = D(a, 0, is=p_is, ideality=p_n, eg=p_eg, xti=p_xti, tnom=p_tnom)
cl = C(a, 0, 10pF)
tone = ac(freq=5MHz, temperature=398.15K)
m = mag(tone.v(a))
ph = phase(tone.v(a))
"""
    for pname, nom, unit in (
        ("p_is", 1e-14, "A"),
        ("p_n", 1.2, ""),
        ("p_eg", 1.11, "V"),
        ("p_xti", 3.0, ""),
        ("p_tnom", 300.15, "K"),
    ):
        rep = ac_grad(mi_diode, "--wrt", pname, mi=True)
        step = 1e-5 * nom
        hi = ac_eval(mi_diode, f"{pname}={nom + step:.17g}{unit}", mi=True)
        lo = ac_eval(mi_diode, f"{pname}={nom - step:.17g}{unit}", mi=True)
        for q in ("m", "ph"):
            got = rep["results"][q]["derivatives"][pname] * nom
            ref = (hi[q]["value"] - lo[q]["value"]) / (2e-5)
            check_close(f"mi_diode/{pname}/{q}", got, ref, atol=1e-8, rtol=5e-5)


def test_bipolar_gummel_poon():
    # Full Gummel-Poon NPN and PNP with Early effect, high-level injection,
    # non-ideal base currents, internal RB/RC/RE, nonlinear depletion caps
    # (both below and above FC knee!), transit time modulation, and substrate!
    for kind, sgn, vcc, vbe in (("npn", 1, 5.0, 0.72), ("pnp", -1, -5.0, -0.72)):
        deck = f"""Vcc cc 0 {vcc}
Vbb bb 0 {vbe}
Vac in 0 0 ac 1
Cin in b 1u
Rb_ext bb b 10k
Rc_ext cc c 1.5k
Re_ext e 0 120
Ce e 0 20n
Cload c 0 5p
Q1 c b e 0 qmod
.model qmod {kind} (is=2e-15 bf=120 nf=1.02 vaf=45 var=15 ikf=5m ikr=2m nkf=0.6
+ ise=1e-14 ne=1.6 isc=2e-14 nc=1.8 br=4 nr=1.05
+ rb=25 rc=5 re=2
+ cje=2p vje=0.75 mje=0.35 cjc=1p vjc=0.65 mjc=0.33 fc=0.5
+ tf=0.3n xtf=2 vtf=5 itf=2m tr=5n
+ iss=1e-16 cjs=0.8p vjs=0.7 mjs=0.3 subs=1)
.ac freq=20Meg
.measure re v(c) real
.measure im v(c) imag
.measure mag v(c) mag
.measure ph v(c) phase
"""
        verify_vs_fd(f"bjt_{kind}_full", deck, atol=1e-7, rtol=3e-5)


def test_physics_ir_hessian():
    # 1. EKV MOS (ekvn + ekvp) amplifier with charge-conserving nonlinear C and body bias
    ekv = """Vdd vdd 0 1.8
Vg g 0 0.85 ac 1
Rd vdd out 4k
Rs s 0 200
Cload out 0 2p
M1 out g s 0 emod w=10u l=0.5u
M2 out g vdd vdd pmod w=8u l=0.5u
.model emod ekvn vto=0.4 kp=250u cox=12m gamma=0.35 phi=0.7 lambda=0.05 theta=0.1 ucrit=2e6 cgso=200p cgdo=200p
.model pmod ekvp vto=-0.4 kp=120u cox=12m gamma=0.35 phi=0.7 lambda=0.05 theta=0.1 ucrit=2e6 cgso=200p cgdo=200p
.ac freq=15Meg
.measure re v(out) real
.measure im v(out) imag
.measure mag v(out) mag
.measure ph v(out) phase
"""
    verify_vs_fd("ekv_mos", ekv, params=["Rd.r", "Rs.r", "Cload.c", "M1.w", "M1.l", "M2.w", "M2.l"],
                 atol=1e-7, rtol=3e-5)

    # 2. Electro-thermal self-heating diode + shared thermal case in AC!
    #    Changing heater resistance or thermal resistance shifts DC self-heating
    #    -> shifts sensor diode dynamic conductance -> shifts AC voltage & phase!
    thermal = """Vheat vh 0 1.4
Rheat vh h 30
Dheat h 0 power
Vbias vb 0 1.1
Vac in 0 0 ac 1
Rsrc in s 50
Cin s a 10u
Rb vb a 200
Cload a 0 50p
Dsense a 0 sensor
.model power d is=1e-13 n=1.1 rth=40 cth=50u
.model sensor d is=1e-13 n=1.1 rth=80 cth=10u
Ycase Dheat Dsense rth=120 cth=20u
.ac freq=5Meg
.measure re v(a) real
.measure im v(a) imag
.measure mg v(a) mag
.measure ph v(a) phase
"""
    rep_th = verify_vs_fd("thermal_diode_case_ac", thermal,
                          params=["Rheat.r", "Rsrc.r", "Rb.r", "Cin.c", "Cload.c"],
                          atol=1e-8, rtol=3e-5)
    # Cross-coupled thermal path: Rheat ONLY touches Dheat, which heats Dsense via Ycase!
    assert abs(rep_th["results"]["mg"]["derivatives"]["Rheat.r"] * 30.0) > 1e-4
    assert abs(rep_th["results"]["mg"]["derivatives"]["Ycase.rth"] * 120.0) > 1e-4

    # 3. Nonlinear saturating inductor under DC bias current (examples/physics/coil.cir + biased RL)
    coil = (ROOT / "examples/physics/coil.cir").read_text()
    rep_coil = ac_grad(coil)
    # Exact analytical reactance X = omega * L0 / cosh(I/Isat)^2 = 10 / cosh(1)^2 at I=Isat:
    # dX/dL0 = 1e6 / cosh(1)^2, dX/dIsat = +20 * tanh(1) / (cosh(1)^2 * 0.01)
    c1 = math.cosh(1.0)
    check_close("coil/dX_dL0", rep_coil["results"]["reactance"]["derivatives"]["L1.l0"],
                1e6 / (c1 * c1), atol=1e-9, rtol=1e-10)
    check_close("coil/dX_dIsat", rep_coil["results"]["reactance"]["derivatives"]["L1.isat"],
                2000.0 * math.tanh(1.0) / (c1 * c1), atol=1e-9, rtol=1e-10)

    sat_ind = """Vdc vdc 0 2.0
Vac in 0 0 ac 1
Rdc vdc a 150
Cin in a 100u
L1 a 0 l0=10u isat=10m rser=1
.ac freq=100k
.measure re v(a) real
.measure im v(a) imag
.measure mg v(a) mag
.measure ph v(a) phase
"""
    rep_sat = verify_vs_fd("sat_inductor_ac", sat_ind, params=["Rdc.r", "Cin.c"], atol=1e-8, rtol=3e-5)
    assert abs(rep_sat["results"]["mg"]["derivatives"]["Rdc.r"] * 150.0) > 1e-3


def test_coupled_transformer_and_tline():
    # Coupled linear transformer with k > 0 and k < 0
    for k_val in (0.85, -0.6):
        xfmr = f"""Vin in 0 0 ac 1
Rsrc in p 10
Lp p 0 1m
Ls s 0 2m
Kcore Lp Ls {k_val}
Rload s 0 100
Csec s 0 10n
.ac freq=10k
.measure vs_mag v(s) mag
.measure vs_ph v(s) phase
.measure ip_re i(Lp) real
.measure ip_im i(Lp) imag
"""
        verify_vs_fd(f"xfmr_k_{k_val}", xfmr, atol=1e-9, rtol=2e-5)

    # At k = 0 secondary voltage vanishes: real/imag stay differentiable (nonzero d/dk!),
    # while mag/phase honestly report singular_magnitude / undefined_phase!
    xfmr0 = """Vin in 0 0 ac 1
Rsrc in p 10
Lp p 0 1m
Ls s 0 2m
Kcore Lp Ls 0
Rload s 0 100
Csec s 0 10n
.ac freq=10k
.measure vs_re v(s) real
.measure vs_im v(s) imag
.measure vs_mag v(s) mag
.measure vs_ph v(s) phase
"""
    r0 = ac_grad(xfmr0, ok=False)
    assert r0["status"] == "incomplete"
    assert r0["results"]["vs_mag"]["status"] == "singular_magnitude"
    assert r0["results"]["vs_ph"]["status"] == "undefined_phase"
    p_hi = ac_eval(xfmr0, "Kcore.k=1e-6")
    p_lo = ac_eval(xfmr0, "Kcore.k=-1e-6")
    for q in ("vs_re", "vs_im"):
        got = r0["results"][q]["derivatives"]["Kcore.k"]
        ref = (p_hi[q]["value"] - p_lo[q]["value"]) / 2e-6
        check_close(f"xfmr_k0/{q}/dk", got, ref, atol=1e-9, rtol=1e-6)
        assert abs(got) > 0.1

    # Unbiased lossless transmission line matching network
    tline = """Vin in 0 0 ac 1
Rs in a 50
T1 a 0 b 0 z0=75 td=1.3n
Rl b 0 100
C1 b 0 2p
.ac freq=200Meg
.measure vb_mag v(b) mag
.measure vb_ph v(b) phase
.measure va_re v(a) real
.measure ia_im i(Vin) imag
"""
    tline_rep = verify_vs_fd("tline_linear", tline, atol=1e-9, rtol=2e-5)
    assert set(tline_rep["parameters"]) == {"Rs.r", "T1.z0", "T1.td", "Rl.r", "C1.c"}

    # DC-biased nonlinear MOS amplifier WITH a lossless transmission line matching stub!
    rf_amp = """Vdd vdd 0 2.0
Vg g 0 0.85 ac 1
Rd vdd d 150
M1 d g 0 0 nmod w=40u l=0.5u
T1 d 0 out 0 z0=65 td=0.6n
Rl out 0 50
Cout out 0 1p
.model nmod nmos (level=1 vto=0.4 kp=200u lambda=0.03 cgs=25f cgd=10f)
.ac freq=300Meg
.measure vo_mag v(out) mag
.measure vo_ph v(out) phase
.measure vd_re v(d) real
"""
    rf_rep = verify_vs_fd("rf_mos_tline", rf_amp, atol=1e-8, rtol=3e-5)
    assert set(rf_rep["parameters"]) == {"Rd.r", "M1.w", "M1.l", "T1.z0", "T1.td", "Rl.r", "Cout.c"}
    # Zero-cost frequency_derivative matches centered FD on ac.freq.
    f0 = 300e6
    df = 1e-5 * f0
    hi_f = ac_eval(rf_amp, f"ac.freq={f0 + df:.17g}")
    lo_f = ac_eval(rf_amp, f"ac.freq={f0 - df:.17g}")
    for q in ("vo_mag", "vo_ph", "vd_re"):
        got = rf_rep["results"][q]["frequency_derivative"] * f0
        ref = (hi_f[q]["value"] - lo_f[q]["value"]) / (2e-5)
        check_close(f"rf_mos_tline/df/{q}", got, ref, atol=1e-8, rtol=3e-5)


def test_compensated_ac_and_adjoint_drops():
    # The same drive decomposition must reach the forward and adjoint paths.
    balanced = ac_grad("""Iplus 0 x AC 1
Iminus x 0 AC 0.9999999999999999
Irest x 0 AC 1.1102230246251565e-16
Isense 0 x AC 1e-33
Rload x 0 1e32
.ac freq=1k
.measure out v(x) real
""")["results"]["out"]
    check_close("parallel drives", balanced["value"], .1, atol=1e-15, rtol=0)
    check_close("parallel drives/slope", balanced["derivatives"]["Rload.r"],
                1e-33, atol=0, rtol=1e-13)

    # Both endpoints of the R/G pair move. For gain 1 S,
    # V = I R/(1-R) and dV/dR = I/(1-R)^2 on the parsed inputs.
    r = math.nextafter(1., 0.)
    cancelled = ac_grad(f"""Vb b 0 AC 1
I0 b x AC 1e-17
R1 x b {r}
Gneg b x x b 1
.ac freq=1000
.measure out v(x,b) real
""")["results"]["out"]
    check_close("opposing G/value", cancelled["value"], 1e-17*r/(1-r),
                atol=1e-14, rtol=0)
    check_close("opposing G/adjoint", cancelled["derivatives"]["R1.r"], 1e-17/(1-r)**2,
                atol=0, rtol=1e-13)

    # 1. Forward extreme contact ratio (1e-30 ohm wire): check raw SI d(drop)/d(Rw.r) == 1.0 V/Ohm!
    fwd_stress = """V1 a 0 ac 1
Rw a b 1e-30
Rl b 0 1
.ac freq=1
.measure drop v(a,b) real
"""
    r_fwd = ac_grad(fwd_stress)
    assert set(r_fwd["parameters"]) == {"Rw.r", "Rl.r"}
    check_close("fwd_1e-30/drop", r_fwd["results"]["drop"]["value"], 1e-30, atol=0.0, rtol=1e-12)
    check_close("fwd_1e-30/dRw", r_fwd["results"]["drop"]["derivatives"]["Rw.r"], 1.0, atol=1e-12, rtol=1e-12)
    check_close("fwd_1e-30/dRl", r_fwd["results"]["drop"]["derivatives"]["Rl.r"], -1e-30, atol=1e-42, rtol=1e-12)

    # 2. Adjoint-only extreme ratio: forward has v(a)=1, v(b)=0 (zero x_tail),
    #    while adjoint has lam(a)=1e18+1, lam(b)=1e18 (drop lives solely in lam_tail!).
    adj_stress = """I1 b a ac 1
R1 a b 1
R2 b 0 1e18
.ac freq=1
.measure v v(a) real
"""
    r_adj = ac_grad(adj_stress)
    assert set(r_adj["parameters"]) == {"R1.r", "R2.r"}
    check_close("adj_1e18/v", r_adj["results"]["v"]["value"], 1.0, atol=1e-14, rtol=1e-14)
    check_close("adj_1e18/dR1", r_adj["results"]["v"]["derivatives"]["R1.r"], 1.0, atol=1e-12, rtol=1e-12)
    check_close("adj_1e18/dR2", r_adj["results"]["v"]["derivatives"]["R2.r"], 0.0, atol=1e-12, rtol=1e-12)

    # 3. Reactive adjoint-only stress: floating capacitor over 1e18 ohm ground leg
    #    exercises compensated C and frequency_derivative contractions!
    cap_stress = """I1 b a ac 1
C1 a b 1u
R2 b 0 1e18
.ac freq=1k
.measure v v(a) imag
"""
    r_cap = ac_grad(cap_stress)
    w = 2.0 * math.pi * 1e3
    c1 = 1e-6
    check_close("cap_1e18/v", r_cap["results"]["v"]["value"], -1.0 / (w * c1), atol=1e-12, rtol=1e-12)
    check_close("cap_1e18/dC1", r_cap["results"]["v"]["derivatives"]["C1.c"], 1.0 / (w * c1 * c1), atol=1e-9, rtol=1e-12)
    check_close("cap_1e18/df", r_cap["results"]["v"]["frequency_derivative"],
                1.0 / (2.0 * math.pi * 1e6 * c1), atol=1e-12, rtol=1e-12)

    # 4. Reciprocal parallel-RC pair up to 1e30 ratio in both port orientations and pin orders
    #    (matching bench/gradients/reciprocal.py analytic complex formulas).
    omega_rec = 2.0 * math.pi * 1e6
    for r_val in (1.0, 80.0):
        for ratio in (1e10, 1e18, 1e30):
            for transpose in (False, True):
                for reverse in (False, True):
                    i_pin, sense = ("b", "a") if transpose else ("0", "a,b")
                    ends = "b a" if reverse else "a b"
                    rec_deck = f"""Iexc {i_pin} a ac 1
Rlink {ends} {r_val:.17g}
Clink {ends} 1n
Rret b 0 {ratio * r_val:.17g}
.ac freq=1Meg
.measure re v({sense}) real
.measure im v({sense}) imag
"""
                    rr = ac_grad(rec_deck)
                    re_r, im_r = rr["results"]["re"], rr["results"]["im"]
                    z = 1.0 / (1.0 / r_val + 1j * omega_rec * 1e-9)
                    got_v = complex(re_r["value"], im_r["value"])
                    got_dr = complex(re_r["derivatives"]["Rlink.r"], im_r["derivatives"]["Rlink.r"])
                    got_dc = complex(re_r["derivatives"]["Clink.c"], im_r["derivatives"]["Clink.c"])
                    got_df = complex(re_r["frequency_derivative"], im_r["frequency_derivative"])
                    ref_dr = (z / r_val) ** 2
                    ref_dc = -1j * omega_rec * (z ** 2)
                    ref_df = -1j * (2.0 * math.pi) * 1e-9 * (z ** 2)
                    assert abs(got_v / z - 1.0) < 1e-12
                    assert abs(got_dr / ref_dr - 1.0) < 1e-12
                    assert abs(got_dc / ref_dc - 1.0) < 1e-12
                    assert abs(got_df / ref_df - 1.0) < 1e-12

    # 5. Split weak AC drive (1 A internal + 1e-30 A return on 1e30 ohm shunt)
    split_deck = """I1 a b ac 1
I2 0 b ac 1e-30
R1 a b 2
Rret b 0 1e30
.ac freq=1
.measure va v(a) real
.measure vb v(b) real
"""
    rs = ac_grad(split_deck)
    check_close("split_weak/vb", rs["results"]["vb"]["value"], 1.0, atol=1e-12, rtol=1e-12)
    check_close("split_weak/va", rs["results"]["va"]["value"], -1.0, atol=1e-12, rtol=1e-12)
    check_close("split_weak/dva_dR1", rs["results"]["va"]["derivatives"]["R1.r"], -1.0, atol=1e-12, rtol=1e-12)
    check_close("split_weak/dvb_dRret", rs["results"]["vb"]["derivatives"]["Rret.r"], 1e-30, atol=1e-42, rtol=1e-12)


def test_line_poles_and_refined_dc_drops():
    # Exact open quarter-wave line must report E_SINGULAR (matching ac.cpp::line_phasor)
    open_qw = """V1 a 0 ac 1
T1 a 0 b 0 z0=50 td=.25
.ac freq=1
.measure v v(b) real
"""
    r_sing = ac_grad(open_qw, ok=False)
    assert r_sing["error"]["code"] == "E_SINGULAR", r_sing

    # Near-pole open quarter-wave line within roundoff must report E_LINE_POLE
    detuned_qw = open_qw.replace("td=.25", f"td={math.nextafter(0.25, 1.0):.17g}")
    r_pole = ac_grad(detuned_qw, ok=False)
    assert r_pole["error"]["code"] == "E_LINE_POLE", r_pole

    # Resistively terminated exact quarter-wave line is well-posed:
    # v(b) = -j * (R1 / Z0) at exact quarter wave -> imag = -2, d/dZ0 = +0.04, d/dR1 = -0.02, d/dtd = 0
    term_qw = """V1 a 0 ac 1
T1 a 0 b 0 z0=50 td=.25
R1 b 0 100
.ac freq=1
.measure vim v(b) imag
.measure vre v(b) real
"""
    r_term = ac_grad(term_qw)
    check_close("qw_term/vim", r_term["results"]["vim"]["value"], -2.0, atol=1e-13, rtol=1e-13)
    check_close("qw_term/dZ0", r_term["results"]["vim"]["derivatives"]["T1.z0"], 0.04, atol=1e-13, rtol=1e-13)
    check_close("qw_term/dR1", r_term["results"]["vim"]["derivatives"]["R1.r"], -0.02, atol=1e-13, rtol=1e-13)
    check_close("qw_term/dtd", r_term["results"]["vim"]["derivatives"]["T1.td"], 0.0, atol=1e-12, rtol=1e-12)
    # Verify vre/dtd directly against FD
    hi_td = ac_eval(term_qw, "T1.td=0.250001")
    lo_td = ac_eval(term_qw, "T1.td=0.249999")
    check_close("qw_term/vre_dtd_fd", r_term["results"]["vre"]["derivatives"]["T1.td"],
                (hi_td["vre"]["value"] - lo_td["vre"]["value"]) / 2e-6, atol=1e-8, rtol=1e-5)

    # Refined DC drop in Level-1 MOS (tiny contact resistor on a high common-mode bias)
    refined_mos = """Vcm cm 0 1e5
Vdd vdd cm 1.8
Vg g cm 0.9 ac 1
Rwire cm s 1e-10
Rd vdd d 2k
M1 d g s s nmod w=10u l=1u
.model nmod nmos (level=1 vto=0.4 kp=200u lambda=0.04 cgs=10f cgd=5f)
.ac freq=1Meg
.measure gain v(d,cm) mag
"""
    r_rmos = ac_grad(refined_mos)
    # Compare against identical circuit referenced directly to ground (cm = 0)
    base_mos = """Vdd vdd 0 1.8
Vg g 0 0.9 ac 1
Rwire 0 s 1e-10
Rd vdd d 2k
M1 d g s s nmod w=10u l=1u
.model nmod nmos (level=1 vto=0.4 kp=200u lambda=0.04 cgs=10f cgd=5f)
.ac freq=1Meg
.measure gain v(d) mag
"""
    r_bmos = ac_grad(base_mos)
    check_close("refined_mos/gain", r_rmos["results"]["gain"]["value"],
                r_bmos["results"]["gain"]["value"], atol=1e-12, rtol=1e-11)
    for k in ("Rd.r", "M1.w", "M1.l"):
        check_close(f"refined_mos/{k}",
                    r_rmos["results"]["gain"]["derivatives"][k] * r_rmos["parameters"][k],
                    r_bmos["results"]["gain"]["derivatives"][k] * r_bmos["parameters"][k],
                    atol=1e-10, rtol=1e-10)


def test_balanced_electrothermal_zero_bias():
    # Exact zero-DC-bias electrothermal diode: first-order thermal adjoint vanishes
    # at V = 0, so d(hot)/d(R1.r) relies purely on the second-order Hessian through
    # zero-valued intermediate adjoints!
    deck = """V1 p 0 1 ac 1
V2 n 0 -1
R1 p x 1
R2 n x 1
D1 x 0 d
.model d d is=.01 rth=1
.ac freq=1
.measure hot v(@D1[dt]) real
"""
    rep = ac_grad(deck)
    assert rep["status"] == "ok", rep
    # Exact closed form: g = Is / Vt with Vt = k_B * 300.15 / q, d(hot)/dR1 = -2*g / (2+g)^2
    vt = 1.380649e-23 * 300.15 / 1.602176634e-19
    g = 0.01 / vt
    exact = -2.0 * g / ((2.0 + g) ** 2)
    got_r1 = rep["results"]["hot"]["derivatives"]["R1.r"]
    got_r2 = rep["results"]["hot"]["derivatives"]["R2.r"]
    check_close("thermal_zero_bias/dR1_exact", got_r1, exact, atol=1e-12, rtol=1e-10)
    check_close("thermal_zero_bias/dR2_exact", got_r2, -exact, atol=1e-12, rtol=1e-10)
    # Also verify directly against centered FD
    hi = ac_eval(deck, "R1.r=1.00001")
    lo = ac_eval(deck, "R1.r=0.99999")
    check_close("thermal_zero_bias/dR1_fd", got_r1, (hi["hot"]["value"] - lo["hot"]["value"]) / 2e-5,
                atol=1e-9, rtol=1e-6)

    # Complex electrothermal benchmark at z in (-1, 0, +1.5) with cth=1u, cj0=1u
    # matching bench/gradients/thermal_zero.py analytic complex slopes.
    k_boltz = 1.380649e-23 / 1.602176634e-19
    s_jw = 2j * math.pi * 1000.0
    for z in (-1.0, 0.0, 1.5):
        i_dc = 0.01 * math.expm1(z)
        t_j = 300.15 / (1.0 - 100.0 * k_boltz * z * i_dc)
        v_dc = k_boltz * t_j * z
        supply = 1.0 + 2.0 * v_dc + i_dc
        g_j = 0.01 * math.exp(z) / (k_boltz * t_j)
        h_j = -g_j * v_dc / t_j

        def lin_solve(s_val, elec, therm):
            a, b = 2.0 + g_j + s_val * 1e-6, h_j
            c_m, d_m = -i_dc - v_dc * g_j, 0.01 - v_dc * h_j + s_val * 1e-6
            det = a * d_m - b * c_m
            return (d_m * elec - b * therm) / det, (a * therm - c_m * elec) / det

        ac_v, heat = lin_solve(s_jw, 1.0, 0.0)
        dv, dt = lin_solve(0.0, v_dc - supply, 0.0)
        dz = (dv - k_boltz * z * dt) / (k_boltz * t_j)
        dg = g_j * (dz - dt / t_j)
        dh = -k_boltz * (g_j * dz + z * dg)
        di = g_j * dv + h_j * dt
        _, ref_slope = lin_solve(
            s_jw,
            -1.0 + (1.0 - dg) * ac_v - dh * heat,
            (di + dv * g_j + v_dc * dg) * ac_v + (dv * h_j + v_dc * dh) * heat,
        )
        cdeck = f"""Vp p 0 {supply:.17g} ac 1
Vn n 0 -1
R1 p x 1
R2 n x 1
D1 x 0 sensor
.model sensor d is=.01 eg=0 xti=0 rth=100 cth=1u cj0=1u
.ac freq=1k
.measure re v(@D1[dt]) real
.measure im v(@D1[dt]) imag
"""
        crep = ac_grad(cdeck)
        got_heat = complex(crep["results"]["re"]["value"], crep["results"]["im"]["value"])
        got_slope = complex(crep["results"]["re"]["derivatives"]["R1.r"],
                            crep["results"]["im"]["derivatives"]["R1.r"])
        assert abs(got_heat - heat) < 1e-12, (z, got_heat, heat)
        assert abs(got_slope - ref_slope) / abs(ref_slope) < 1e-12, (z, got_slope, ref_slope)


def test_cli_parameter_identity_and_scope():
    # Resistor literally named "ac" must NEVER rewrite "--wrt ac.freq" into "ac.value"!
    deck = """net src, out
ac = R(src, out, 1kOhm)
c = C(out, 0, 1nF)
v = V(src, 0, 0V, ac=1V)
tone = ac(freq=159.15494309189535kHz)
m = mag(tone.v(out))
"""
    r_json = ac_grad(deck, "--wrt", "ac.freq", mi=True)
    assert list(r_json["parameters"].keys()) == ["ac.freq"], r_json["parameters"]
    assert r_json["derivative_scope"]["binding"]["name"] == "ac.freq"
    assert r_json["derivative_scope"]["binding"]["unit"] == "Hz"
    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    check_close("ac_named_r/ac.freq", r_json["results"]["m"]["derivatives"]["ac.freq"],
                -math.pi * 1e-6 * inv_sqrt2, atol=1e-18, rtol=1e-12)
    check_close("ac_named_r/freq_deriv", r_json["results"]["m"]["frequency_derivative"],
                r_json["results"]["m"]["derivatives"]["ac.freq"], atol=1e-18, rtol=1e-14)

    # Human --text mode must not falsely claim frequency stays fixed when --wrt ac.freq
    p_freq = subprocess.run(
        [MIRCH, "sensitivity", "--mi", "--text", "--wrt", "ac.freq", "-"],
        input=deck, capture_output=True, text=True, timeout=30
    )
    assert p_freq.returncode == 0, p_freq.stderr
    assert "temperature and frequency stay fixed" not in p_freq.stdout, p_freq.stdout
    assert "Operating frequency and AC excitations stay fixed" not in p_freq.stdout, p_freq.stdout

    # Human --text mode must not falsely claim AC drive stays fixed when --wrt v.ac
    p_vac = subprocess.run(
        [MIRCH, "sensitivity", "--mi", "--text", "--wrt", "v.ac", "-"],
        input=deck, capture_output=True, text=True, timeout=30
    )
    assert p_vac.returncode == 0, p_vac.stderr
    assert "AC drive, temperature and frequency stay fixed" not in p_vac.stdout, p_vac.stdout
    assert "Operating frequency and AC excitations stay fixed" not in p_vac.stdout, p_vac.stdout


def test_bode_sweep_reuse_and_invalidation():
    import tempfile
    opamp = """Vdd rail 0 1.8
Vref ref 0 0.9
Vsignal input ref 0 ac 1
Rfeed out feedback 30k
Rref feedback ref 30k
Rbias rail bias 40k
Mref bias bias 0 0 n w=5u l=500n
Mtail tail bias 0 0 n w=10u l=500n
Mminus left feedback tail 0 n w=12u l=500n
Mplus right input tail 0 n w=12u l=500n
Mcopy left left rail rail p w=16u l=500n
Mload right left rail rail p w=16u l=500n
Mdrive out right rail rail p w=60u l=500n
Msink out bias 0 0 n w=20u l=500n
Rzero right zero 2k
Cmiller zero out 1.2p
Cload out 0 2.5p
.model n nmos (level=1 vto=0.42 kp=220u lambda=0.04 gamma=0.35 phi=0.7 cgs=20f cgd=8f)
.model p pmos (level=1 vto=-0.44 kp=110u lambda=0.05 gamma=0.3 phi=0.7 cgs=25f cgd=10f)
.ac freq=1Meg
.measure gain v(out) mag
.measure ph v(out) phase
"""
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "opamp.cir"
        path.write_text(opamp)
        freqs = [1e6, 2e6, 5e6, 10e6]
        stream_lines = [
            f'f0 "{path}" ac.freq=1Meg',
            "f1 - ac.freq=2Meg",
            "f2 - ac.freq=5Meg",
            "f3 - ac.freq=10Meg",
            "bias_edit - ac.freq=5Meg Rbias.r=60k",
            "bias_f2 - ac.freq=10Meg Rbias.r=60k",
            "undo - ac.freq=5Meg",
        ]
        srows = run_mirch("sensitivity", "--stream", "--reuse", "--json",
                          text="\n".join(stream_lines) + "\n")
        assert len(srows) == len(stream_lines)
        # Cold first frequency solves DC and factors DC adjoint
        assert srows[0]["elaboration"] == "read"
        assert srows[0]["forward_newton"] > 0
        assert srows[0]["reverse_factors"] == 2
        # Retuned frequencies skip DC solve and reuse DC adjoint factorization!
        for row in srows[1:4]:
            assert row["elaboration"] == "frequency", row
            assert row["forward_newton"] == 0, row
            assert row["reverse_factors"] == 1, row
        # Bias edit MUST invalidate cache and re-solve DC
        assert srows[4]["elaboration"] != "frequency"
        assert srows[4]["forward_newton"] > 0
        # Subsequent frequency at the NEW bias reuses the new bias!
        assert srows[5]["elaboration"] == "frequency"
        assert srows[5]["forward_newton"] == 0
        assert srows[5]["reverse_factors"] == 1
        # Undo restores original bias and matches f2 to machine precision!
        assert srows[6]["forward_newton"] > 0
        for q in ("gain", "ph"):
            check_close(f"undo/{q}/val", srows[6]["results"][q]["value"],
                        srows[2]["results"][q]["value"], atol=1e-13, rtol=1e-13)
            check_close(f"undo/{q}/df", srows[6]["results"][q]["frequency_derivative"],
                        srows[2]["results"][q]["frequency_derivative"], atol=1e-18, rtol=1e-12)
            for p_name, p_nom in srows[2]["parameters"].items():
                check_close(f"undo/{q}/{p_name}",
                            srows[6]["results"][q]["derivatives"][p_name] * p_nom,
                            srows[2]["results"][q]["derivatives"][p_name] * p_nom,
                            atol=1e-13, rtol=1e-12)
        # Compare reused frequency and edited bias against completely fresh cold solves
        cold_f3 = run_mirch("sensitivity", "--json", str(path), "ac.freq=10Meg")[0]
        cold_edit = run_mirch("sensitivity", "--json", str(path), "ac.freq=10Meg", "Rbias.r=60k")[0]
        for q in ("gain", "ph"):
            check_close(f"reuse_f3/{q}/val", srows[3]["results"][q]["value"],
                        cold_f3["results"][q]["value"], atol=1e-14, rtol=1e-13)
            check_close(f"reuse_f3/{q}/df", srows[3]["results"][q]["frequency_derivative"],
                        cold_f3["results"][q]["frequency_derivative"], atol=1e-18, rtol=1e-13)
            for p_name, p_nom in cold_f3["parameters"].items():
                check_close(f"reuse_f3/{q}/{p_name}",
                            srows[3]["results"][q]["derivatives"][p_name] * p_nom,
                            cold_f3["results"][q]["derivatives"][p_name] * p_nom,
                            atol=1e-13, rtol=1e-13)
                check_close(f"reuse_edit/{q}/{p_name}",
                            srows[5]["results"][q]["derivatives"][p_name] * cold_edit["parameters"][p_name],
                            cold_edit["results"][q]["derivatives"][p_name] * cold_edit["parameters"][p_name],
                            atol=1e-13, rtol=1e-13)


def test_controlled_sources_and_errors():
    # Controlled sources E & G + V & I DC/AC checked --wrt
    ctrl = """param k = 1.5
net a, b, c, d
v1 = V(a, 0, k*0.8V, ac=k*10mV)
i1 = I(0, b, k*0.2mA, ac=k*0.1mA)
r1 = R(b, 0, 1kOhm)
e1 = E(p=c, n=0, cp=a, cn=b, value=k)
g1 = G(p=0, n=d, cp=c, cn=0, value=k*2mS)
rl = R(d, 0, 500Ohm)
cl = C(d, 0, 5pF)
d1 = D(d, 0, is=1e-14A, ideality=1.1)
tone = ac(freq=20MHz)
vd_mag = mag(tone.v(d))
vd_ph = phase(tone.v(d))
ie_re = real(tone.i(e1))
"""
    rep = ac_grad(ctrl, "--wrt", "k", mi=True)
    step = 1e-6 * 1.5
    hi = ac_eval(ctrl, f"k={1.5 + step:.17g}", mi=True)
    lo = ac_eval(ctrl, f"k={1.5 - step:.17g}", mi=True)
    for q in ("vd_mag", "vd_ph", "ie_re"):
        got = rep["results"][q]["derivatives"]["k"]
        ref = (hi[q]["value"] - lo[q]["value"]) / (2.0 * step)
        check_close(f"ctrl_egvi/{q}", got, ref, atol=1e-8, rtol=3e-5)

    # Error handling: --feed on .ac, cascade on .ac, moving_cap on .ac, temperature link
    rc_ac = "V1 a 0 0 ac 1\nR1 a b 1k\nC1 b 0 1n\n.ac freq=1k\n.measure m v(b) mag\n"
    r_feed = run_mirch("sensitivity", "--feed", "--json", "-", text=rc_ac, ok=False)[0]
    assert r_feed["error"]["code"] == "E_SENSITIVITY"

    cascade_ac = "V1 a 0 0 ac 1\n.cascade L1 a b sections=10 r=1 c=1p\n.ac freq=1Meg\n.measure m v(b) mag\n"
    r_casc = run_mirch("sensitivity", "--json", "-", text=cascade_ac, ok=False)[0]
    assert r_casc["error"]["code"] == "E_SENSITIVITY"

    temp_mi = """param t = 300.15K
net a, b
v = V(a, 0, 0V, ac=1V)
r = R(a, b, 1kOhm)
c = C(b, 0, 1nF)
tone = ac(freq=1kHz, temperature=t)
m = mag(tone.v(b))
"""
    r_temp = ac_grad(temp_mi, "--wrt", "t", mi=True, ok=False)
    assert r_temp["error"]["code"] == "E_SENSITIVITY"


def test_dc_adjoint_weak_return_and_reuse():
    import tempfile
    # Gate biased via 1 A across 1 ohm floating on a 1e10..1e30 ohm return resistor:
    # d(i(Vd))/d(R1.r) = -5e-5 A/ohm independently of Rret, pin order, declaration order,
    # and repeated frequency reuse!
    for rret in (1e10, 1e14, 1e15, 1e18, 1e24, 1e30):
        for r1_pins in ("a b", "b a"):
            for reverse_decl in (False, True):
                lines = [
                    "I1 b a DC 1",
                    f"R1 {r1_pins} 1",
                    f"Rret b 0 {rret:.17g}",
                    "Vd d 0 1 ac 1",
                    "M1 d a 0 0 nmod w=1u l=1u",
                ]
                if reverse_decl:
                    lines.reverse()
                deck = "\n".join(lines) + (
                    "\n.model nmod nmos (level=1 vto=.5 kp=1m lambda=.1)\n"
                    ".ac freq=1k\n.measure out i(Vd) real\n"
                )
                rep = ac_grad(deck)
                check_close(f"dc_adj/{rret:g}/{r1_pins}/{reverse_decl}/dR1",
                            rep["results"]["out"]["derivatives"]["R1.r"], -5e-5, atol=1e-17, rtol=1e-12)
                check_close(f"dc_adj/{rret:g}/{r1_pins}/{reverse_decl}/dRret",
                            rep["results"]["out"]["derivatives"]["Rret.r"], 0.0, atol=1e-24, rtol=0.0)

    # Repeated frequency with --stream --reuse (adding a drain cap so AC matrix changes each freq
    # while DC bias and compensated DC adjoint factor are reused!).
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "dc_adj_reuse.cir"
        path.write_text(
            "I1 b a DC 1\nR1 a b 1\nRret b 0 1e18\nVd d 0 1 ac 1\n"
            "M1 d a 0 0 nmod w=1u l=1u\nCd d 0 10n\n"
            ".model nmod nmos (level=1 vto=.5 kp=1m lambda=.1)\n"
            ".ac freq=1k\n.measure out i(Vd) real\n"
        )
        stream = f'f0 "{path}" ac.freq=1k\nf1 - ac.freq=10k\nf2 - ac.freq=100k\n'
        rows = run_mirch("sensitivity", "--stream", "--reuse", "--json", text=stream)
        assert rows[0]["forward_newton"] > 0 and rows[0]["reverse_factors"] == 2
        for row in rows[1:]:
            assert row["elaboration"] == "frequency"
            assert row["forward_newton"] == 0
            assert row["reverse_factors"] == 1
        for row in rows:
            check_close("dc_adj_reuse/dR1", row["results"]["out"]["derivatives"]["R1.r"],
                        -5e-5, atol=1e-17, rtol=1e-12)


def test_level1_mos_kinks():
    # Exact threshold kink: R2=1000 puts Vgs == Vto == 0.5 V where one-sided slopes
    # are 0 (below) and -2.5e-7 A/Ohm (above). Must report nonsmooth_operating_point
    # on 'out' while retaining valid derivatives on unaffected 'vg', and smooth
    # neighbors R2=999.999 and 1000.001 stay ok with exact slopes!
    def kink_deck(r2):
        return f"""Vs in 0 1 ac 2
R1 in g 1k
R2 g 0 {r2}
Vd d 0 1
M1 d g 0 0 nmod w=1u l=1u
.model nmod nmos (level=1 vto=.5 kp=1m lambda=0)
.ac freq=1k
.measure out i(Vd) real
.measure vg v(g) real
"""

    r_lo = ac_grad(kink_deck(999.999), ok=True)
    assert r_lo["status"] == "ok" and r_lo["results"]["out"]["status"] == "ok"
    check_close("kink/below/dR2", r_lo["results"]["out"]["derivatives"]["R2.r"], 0.0, atol=1e-18)

    r_at = ac_grad(kink_deck(1000.0), ok=False)
    assert r_at["status"] == "incomplete"
    assert r_at["results"]["out"]["status"] == "nonsmooth_operating_point"
    assert "derivatives" not in r_at["results"]["out"]
    assert r_at["results"]["vg"]["status"] == "ok"
    check_close("kink/at/vg_dR2", r_at["results"]["vg"]["derivatives"]["R2.r"], 5e-4, atol=1e-12, rtol=1e-12)

    r_hi = ac_grad(kink_deck(1000.001), ok=True)
    assert r_hi["status"] == "ok" and r_hi["results"]["out"]["status"] == "ok"
    check_close("kink/above/dR2", r_hi["results"]["out"]["derivatives"]["R2.r"], -2.5e-7, atol=1e-14, rtol=1e-6)

    # Checked .mi directional kink behavior:
    #   --wrt r2_val crosses over=0 -> nonsmooth_operating_point
    #   --wrt r_both keeps Vg = 0.5 identically (d(over)/dr_both = 0) -> smooth ok!
    #   --wrt m1.w does not move over -> smooth ok!
    mi_kink = """param r_both = 1kOhm
param r2_scale = 1
nch = NMOS(vto=0.5V, kp=1[mA/V^2], lambda=0[1/V])
net in, g, d
vs = V(in, 0, 1V, ac=2V)
r1 = R(in, g, r_both)
r2 = R(g, 0, r_both * r2_scale)
vd = V(d, 0, 1V)
m1 = MOS(d=d, g=g, s=0, b=0, model=nch, w=1um, l=1um)
tone = ac(freq=1kHz)
out = real(tone.i(vd))
"""
    rk_cross = ac_grad(mi_kink, "--wrt", "r2_scale", mi=True, ok=False)
    assert rk_cross["results"]["out"]["status"] == "nonsmooth_operating_point"
    rk_both = ac_grad(mi_kink, "--wrt", "r_both", mi=True, ok=True)
    assert rk_both["results"]["out"]["status"] == "ok"
    check_close("kink_mi/r_both", rk_both["results"]["out"]["derivatives"]["r_both"], 0.0, atol=1e-18)
    rk_w = ac_grad(mi_kink, "--wrt", "m1.w", mi=True, ok=True)
    assert rk_w["results"]["out"]["status"] == "ok"
    check_close("kink_mi/m1.w", rk_w["results"]["out"]["derivatives"]["m1.w"], 0.0, atol=1e-18)

    # Pinch-off kink (Vds == Vgs - Vto == 0.5 V > 0): moving Vds across pinch-off jumps d^2Id!
    pinch = """Vs in 0 2 ac 1
R1 in g 1k
R2 g 0 1k
Vd d 0 0.5
M1 d g 0 0 nmod w=1u l=1u
.model nmod nmos (level=1 vto=.5 kp=1m lambda=0)
.ac freq=1k
.measure out i(Vd) real
"""
    rp = ac_grad(pinch, ok=False)
    assert rp["status"] == "incomplete" and rp["results"]["out"]["status"] == "nonsmooth_operating_point"


def test_channel_boundaries():
    # Hold Vds at zero with a symmetric divider. Moving R2 through 1 kΩ
    # exchanges drain and source. Check both sides using only forward runs.
    def slopes(deck, left, right):
        center = ac_eval(deck)["out"]["value"]
        for step, ref in ((-0.001, left), (0.001, right)):
            y = ac_eval(deck, f"R2.r={1000+step}")["out"]["value"]
            check_close("one-sided slope", (y-center)/step, ref, atol=0, rtol=3e-6)
        result = ac_grad(deck, ok=left == right)["results"]["out"]
        if left == right:
            check_close("smooth reversal", result["derivatives"]["R2.r"], left, atol=0, rtol=1e-12)
        else:
            assert result["status"] == "nonsmooth_operating_point", result
            assert "derivatives" not in result

    for sign, model in ((1, "nmos"), (-1, "pmos")):
        channel = f"""Vp p 0 {sign} ac 1
Vn n 0 {-sign}
Vg g 0 {sign}
R1 p d 1k
R2 d n 1k
M1 d g 0 0 nmod w=1u l=1u
.model nmod {model} (level=1 vto={sign*0.5} kp=1m lambda=0)
.ac freq=1k
.measure out v(d) real
"""
        slopes(channel, 2.24e-4, 2.24e-4)
        slopes(channel.replace("lambda=0", "lambda=1"), 2.88e-4, 1.60e-4)

    # At Vsb=0 the body effect switches from a square root to its tangent.
    body = """Vp p 0 1 ac 2
Vn n 0 -1
Vg g 0 1
Vd d 0 1
R1 p b 1k
R2 b n 1k
M1 d g 0 b nmod w=1u l=1u
.model nmod nmos (level=1 vto=.5 kp=1m lambda=0 gamma=.4 phi=1)
.ac freq=1k
.measure out i(Vd) real
"""
    slopes(body, -9.5e-8, -7e-8)

    # One representable step above threshold is a conducting channel.
    vg = math.nextafter(0.5, 1.0)
    weak = f"""Vd d 0 1
Vg g 0 {vg:.17g} ac 1
M1 d g 0 0 nch w=1u l=1u
.model nch nmos level=1 vto=.5 kp=1m
.ac freq=1k
.measure out i(Vd) real
"""
    value = ac_grad(weak)["results"]["out"]
    check_close("weak gm width", value["derivatives"]["M1.w"],
                -1e3 * (vg - 0.5), atol=0, rtol=1e-12)


def main():
    test_filter_mi_and_frequency()
    test_twin_t_notch_singularity()
    test_nonlinear_mos_bias_shift()
    test_diode_and_mi_params()
    test_bipolar_gummel_poon()
    test_physics_ir_hessian()
    test_coupled_transformer_and_tline()
    test_compensated_ac_and_adjoint_drops()
    test_line_poles_and_refined_dc_drops()
    test_balanced_electrothermal_zero_bias()
    test_cli_parameter_identity_and_scope()
    test_bode_sweep_reuse_and_invalidation()
    test_dc_adjoint_weak_return_and_reuse()
    test_level1_mos_kinks()
    test_channel_boundaries()
    test_controlled_sources_and_errors()


if __name__ == "__main__":
    main()
