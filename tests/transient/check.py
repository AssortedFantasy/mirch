"""Differential feedback and precision analog regressions against exact solutions."""

import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

MIRCH = Path(sys.argv[1] if len(sys.argv) > 1 else "out/mirch").resolve()
DECKS = Path(__file__).resolve().parents[2] / "bench/analog"


def run(deck, status="ok", generic=True):
    cmd = [MIRCH, "--generic", "-"] if generic else [MIRCH, "-"]
    trial = subprocess.run(cmd, input=deck, capture_output=True, text=True, timeout=8)
    if (trial.returncode == 0) != (status == "ok"):
        raise AssertionError(f"{deck}\n{trial.stderr}\n{trial.stdout}")
    report = json.loads(trial.stdout)
    if report["status"] != status:
        raise AssertionError(report)
    return report


def close(result, key, target, budget):
    got = result["results"][key]["value"]
    if not abs(got - target) <= budget:
        raise AssertionError(f"{key} got {got:.17g}, expected {target:.17g} ± {budget:.5g}")


def late_sine():
    # An ideal feedback amplifier has gain A/(1+A+sRC). At late
    # zero crossings a rounded SDIRK stage time used to exhaust h.
    deck = """Vin in 0 sin(0 0.1 10k)
Eamp err 0 in out 1e4
R1 err out 1k
Cp out 0 1.5915u
Cload out 0 100p
.tran to=0.5m method=sdirk2 maxstep=1u rtol=1e-5 atol=1e-8
.measure peak v(out) max from=0.3m
.measure bottom v(out) min from=0.3m
"""
    expected = 1000 / math.hypot(10001, 2*math.pi*1e4*1e3*1.5916e-6)
    row = run(deck)
    close(row, "peak", expected, 1e-8)
    close(row, "bottom", -expected, 1e-8)


def driven_capacitors():
    # Eliminate the upper resistor. The tap sees a ramp scaled by
    # k - R*g*(1-k) and a single RC pole. The buffer supplies both
    # that load and its own constant shunt charging current.
    row = run("""Vin drive 0 pwl(0 0 150n .8)
Rtop a b 6k
Rbot b out 1.9k
C1 b 0 110p
C2 out 0 17p
Eamp out 0 drive 0 .796
Gload a 0 drive out 1.64m
.tran to=180n method=sdirk2
.measure tap v(b) at=80n
.measure amp i(Eamp) at=80n
""")
    slope, gain, r, t = .8/150e-9, .796, 1900, 80e-9
    tau = r*110e-12
    tap = (gain-r*.00164*(1-gain))*slope*(t+tau*math.expm1(-t/tau))
    close(row, "tap", tap, 2e-7)
    close(row, "amp", -17e-12*gain*slope-(gain*slope*t-tap)/r, 2e-10)

    # A behavioral source fixes the voltage sensed by G. The load
    # current and the derivative of the imposed signal determine i(B).
    for method in ("bdf", "trap"):
        for driver in ("Bbuf out 0 V={.4*v(in)}",
                       "Bbuf out 0 V={.8*v(midpoint)}\nBhalf midpoint 0 V={.5*v(in)}"):
            row = run(f"""Vin in 0 sin(.3 1.2 250k)
R1 top mid 440
R2 mid out 5.5k
Cpar out 0 87p
{driver}
Gload top 0 in out 1.8m
.tran to=8u method={method}
.measure driver i(Bbuf) at=100n
.measure load v(mid) at=100n
""")
            w = math.tau*250e3
            time = 100e-9
            vin = .3 + 1.2*math.sin(w*time)
            load = .0018*.6*vin
            close(row, "driver", -load-.4*87e-12*1.2*w*math.cos(w*time), 3e-9)
            close(row, "load", .4*vin-5500*load, 2e-5)


def biased_sine():
    # At the crest, the remaining RC drop is A*(w*RC)^2/(1+(w*RC)^2).
    # The startup term has decayed for 250,000 time constants.
    x = math.tau*1e3*1e-9
    drop = .001*x*x/(1+x*x)
    for method in ("sdirk2", "bdf", "trap"):
        for pins, sign in (("in 0", 1), ("0 in", -1)):
            row = run(f"""V1 {pins} sin(1Meg 1m 1k)
R1 in out 1
C1 out 0 1n
.tran to=500u maxstep=1u method={method}
.measure drop v(in,out) at=250u
.measure drive i(V1) at=250u
.measure supply v(in) at=250u
.measure energy p(C1) integral from=0 to=250u
""")
            close(row, "drop", sign*drop, 4e-15)
            close(row, "drive", -drop, 4e-15)
            close(row, "supply", sign*(1e6+.001), 1e-8)
            close(row, "energy", 1e-9*(1e6+.0005)*(.001-drop), 1e-11)


def point_current():
    # A tiny reverse current rides on a large junction bias. Only the
    # brackets containing requested times need pointwise interpolation.
    # Rs*C < 0.11 ps, much shorter than the 10 us to the first sample.
    deck = """Va a 0 sin(-100 50 60)
Da a 0 d
.model d d is=1e-12 n=1.05 rs=0.05 cjo=20p
.tran to=100u maxsteps=60 method=sdirk2
"""
    for probe in ("i", "p"):
        row = run(deck+f""".measure later {probe}(Va) at=74u
.measure first {probe}(Va) at=10u
""")
        for name, t in (("first", 10e-6), ("later", 74e-6)):
            phase = 2*math.pi*60*t
            v = -100+50*math.sin(phase)
            i = 1e-12 - 20e-12/math.sqrt(1-v)*50*(2*math.pi*60)*math.cos(phase)
            scale = v if probe == "p" else 1
            close(row, name, i*scale, 12e-12*abs(scale))


def static_stage_agreement():
    # One emitter area split across four branches. Both SDIRK stages
    # correct the same rounded DC bias. Also try a loaded collector,
    # an unrelated rail capacitance and the shooting replay.
    for contacts in ("", "rb=40 rc=20 re=8"):
        devices = f""".model qn npn(is=1e-15 bf=100 {contacts})
Vcc vcc 0 5
Vin in 0 .72
Rb in b 1k
Rc vcc c 1k
"""
        parallel = "".join(f"Q{i} c b 0 qn\n" for i in range(4))
        dc = run(devices + "Q0 c b 0 qn area=4\n.op\n.measure bias v(c)\n")
        expected = dc["results"]["bias"]["value"]
        for load in ("", "Cx vcc 0 1p", "Cx c 0 1p"):
            deck = devices + parallel + load + "\n.tran to=3u method=sdirk2\n"
            for generic in (False, True):
                row = run(deck + ".measure collector v(c) at=3u\n", generic=generic)
                close(row, "collector", expected, 1e-8)
        drive = "Vdrive dummy 0 sin(0 1u 1Meg)\nRd dummy 0 1k\n"
        report = json.loads(subprocess.check_output(
            [MIRCH, "pss", "-", "--warmup", "1u", "--period", "1u", "--probe", "c", "--json"],
            input=devices + parallel + drive + ".tran to=3u\n", text=True, timeout=8))
        assert abs(report["mean_v"] - expected) < 1e-8 and report["ripple_pp_v"] < 1e-8, report


def differential(generic=True):
    # In both cases d' = d/(1 ns) through |d|=0.1. The latch stays
    # exponential only while all channels remain saturated (|d| <= VTO).
    crossing = math.log(0.1 / 2e-9) * 1e-9
    for name in ["common", "latch"]:
        deck = (DECKS / f"{name}.cir").read_text()
        for polarity in (1, -1):
            if polarity < 0:
                deck = deck.replace("v(a,b)", "v(b,a)")
                p, q = (("0.500000001", "0.499999999") if name == "latch" else ("1n", "-1n"))
                deck = deck.replace("ic="+p, "ic=TEMP").replace("ic="+q, "ic="+p)
                deck = deck.replace("ic=TEMP", "ic="+q)
            result = run(deck, generic=generic)
            close(result, "edge", crossing, 1e-12)
            target = math.exp(20)*2e-9 if name == "common" else 1
            close(result, "last", target, 1e-4)
            if name == "common":
                close(result, "a", 1+polarity*target/2, 5e-5)
                close(result, "b", 1-polarity*target/2, 5e-5)
        if name == "latch":
            zero = deck.replace("0.500000001", "0.5").replace("0.499999999", "0.5")
            result = run(zero, "incomplete", generic=generic)
            if result["results"]["edge"]["status"] != "no_crossing_in_window":
                raise AssertionError(result)
            close(result, "last", 0, 0)



def high_side():
    # The 100 nV input and filter sit entirely on the local bus. With
    # one time constant of input ramp the 1 V normalized output is 1/e
    # at 2 us. Moving the entire receiver leaves the response unchanged.
    missing = 1-math.exp(-1)
    for bus, sign in (("48", 1), ("pwl(0 -48 15u -47)", -1),
                      ("pulse(0 400 20n 10n 10n 2u 5u)", 1)):
        drive = f"""Vbus ref 0 {bus}
Vin in ref pwl(0 0 1u 0 2u {sign*100}n)
Rfilter in tap 10k
Cfilter tap ref 100p
.tran to=15u method=sdirk2
.measure ramp v(amp) at=2u
.measure recovery v(amp) at=3u
.measure crossing v(amp) rise=1 level=.5
.measure delivered i(Vin) integral
"""
        # A 1 mS transconductor and a 10 GΩ load have the same gain.
        # The iterated linear solve visits a different residual path.
        for stage in (f"Eread amp 0 tap ref {sign*1e7}\nRload amp 0 10k\n",
                      f"Gread 0 amp tap ref {sign}m\nRload amp 0 10g\n"):
            result = run(drive+stage)
            close(result, "ramp", math.exp(-1), 5e-6)
            close(result, "recovery", 1-missing*math.exp(-1), 5e-6)
            close(result, "crossing", 1e-6*(2+math.log(2*missing)), 5e-12)
            close(result, "delivered", -sign*1e-17*(1-missing*math.exp(-13)), 1e-21)


def contact_current():
    # Two 1 pF loads behind 100 ohms. The voltage ramp lasts five
    # common-mode time constants. With a micro-ohm between them, the
    # charging current approaches zero on the plateau while each absolute
    # potential approaches 1 V. The old rounded difference fails KCL at 2 ns.
    for ohms in (1e-6, 1e-16):
        for reverse in (False, True):
            result = run(f"""Vin in 0 PWL(0 0 1n 1)
Rdriver in a 100
Ca a 0 1p
Rwire {"b a" if reverse else "a b"} {ohms}
Cb b 0 1p
.tran to=5n
.measure mid v(b) at=500p
.measure drop v(a,b) at=500p
.measure reverse v(b,a) at=500p
.measure wire i(Rwire) at=500p
.measure final v(b) at=5n
""")
            # The denominator is (1+s*slow)*(1+s*fast) with sum
            # (2*Rdriver+Rwire)*C and product Rdriver*Rwire*C^2.
            slow = 0.5e-12 * (200 + ohms + math.hypot(200, ohms))
            fast = 1e-22 * ohms / slow
            def step(tau):
                return -tau * math.expm1(-500e-12 / tau)
            amps = 1e-3 * (step(slow) - step(fast)) / (slow-fast)
            voltage = 0.5 - 1e9 * (slow*step(slow) - fast*step(fast)) / (slow-fast)
            close(result, "mid", voltage, 2e-6)
            close(result, "final", 1, 2e-8)
            close(result, "wire", -amps if reverse else amps, 1e-8)
            close(result, "drop", ohms * amps, ohms * 1e-8)
            close(result, "reverse", -ohms * amps, ohms * 1e-8)

    # A total current cannot certify a parallel split. Keep the original
    # refusal until the solver can check the independent loop equation.
    split = run("""Vin in 0 PWL(0 0 1n 1)
Rdriver in a 100
Ca a 0 1p
Rwire a b 1e-16
Rparallel a b 2e-16
Cb b 0 1p
.tran to=5n
.measure wire i(Rwire) at=500p
""", "failed")
    assert split["error"]["code"] == "E_RESIDUAL", split


def transistor_feed():
    # Neither the drain nor the collector has an external capacitor.
    # At 100 V one binary64 step across 1 mOhm is about 14 pA.
    for mos in (True, False):
        load = """.model pass nmos (level=1 vto=.4 kp=200u lambda=.05)
M1 d in out 0 pass w=2u l=1u""" if mos else """.model pass npn (is=1e-15 bf=100 cje=2p cjc=1p)
Rb in b 10k
Q1 d b out pass"""
        for pins, sign in (("rail d", 1), ("d rail", -1)):
            row = run(f"""Vdd rail 0 100
Rfeed {pins} 1m
Vin in 0 pwl(0 0 1n {5 if mos else 2} 10n {5 if mos else 2})
{load}
Rload out 0 1k
Cload out 0 10p
.tran to=10n rtol=1e-5
.measure out v(out) at=10n
.measure drop v(rail,d) at=10n
.measure feed i(Rfeed) at=10n
.measure draw i(Vdd) at=10n
.measure charge i(Vdd) integral
.measure control i(Vin) integral
.measure area v(out) integral
""")
            assert row["stats"]["method"] == "bdf", row
            values = {k: v["value"] for k, v in row["results"].items()}
            amps = -values["draw"]
            close(row, "feed", sign*amps, 1e-12)
            close(row, "drop", 1e-3*amps, 1e-15)
            # All transistor terminal currents cancel, including
            # displacement. The two sources must supply R and C.
            charge = 1e-3*values["area"] + 10e-12*values["out"]
            close(row, "charge", -charge-values["control"], 1e-5*charge)
            if mos:
                vds = 100-values["drop"]-values["out"]
                over = 5-values["out"]-.4
                assert 0 < over < vds, values
                close(row, "draw", -200e-6*over**2*(1+.05*vds), 1e-12)
            else:
                # At 10 ns the rising base is still charging Cbc.
                assert amps < 0 and .08 < values["out"] < .09, values


def driven():
    # The inactive channel contributes its Miller capacitance. Subtract
    # the two KCL rows to obtain 3 ns d' + d = Vin, with d(0) = 0.
    deck = """Vin in 0 pwl(0 0 1n 1)
R1 in x 1k
R2 y 0 1k
C1 x 0 1p
C2 y 0 1p
M1 y x 0 0 n w=1u l=1u
.model n nmos (vto=2 kp=2m cgd=1p)
.tran to=1n
.measure d v(x,y) at=1n
"""
    close(run(deck), "d", 1 + 3*math.expm1(-1/3), 2e-7)

    # A large independent ramp must not hide a tiny regenerative seed.
    latch = (DECKS / "latch.cir").read_text() + "V2 unused 0 pwl(0 0 30n 1)\n"
    close(run(latch), "edge", math.log(0.1/2e-9)*1e-9, 1e-12)


def quiet_feedback():
    # Pick a physical current so Shockley's law and a 1 uS feedback
    # path give a known DC voltage. No transient forcing or storage.
    vt = 1.380649e-23 * 300.15 / 1.602176634e-19
    for voltage in (.55, .61, .73):
        amps = 1e-14*math.expm1(voltage/vt) + 1e-6*voltage
        deck = f"""I0 0 x {amps}
D1 x 0 d
.model d d (is=1e-14)
G1 x 0 x 0 1u
.tran to=1n
.measure initial v(x) at=0
.measure final v(x) at=1n
"""
        trial = run(deck)
        for key in ("initial", "final"):
            close(trial, key, voltage, 1e-15)


def contact_corner():
    # High pass with 9 as time constant. The 1 V/ns ramp drives a
    # continuous 9 nV (1 - exp(-t/RC)) response after the breakpoint.
    for sign in (-1, 1):
        deck = f"""Vdrive a 0 pwl(0 0 1n 0 2n {sign})
Cfeed a b 9e-22
Rload b 0 10k
.tran to=2n maxstep=1n rtol=1e-3 atol=1e-8
.measure end v(b) at=2n
.measure extremum v(b) {'max' if sign > 0 else 'min'}
"""
        for atol in (1e-8, 1e-10):
            trial = run(deck.replace("atol=1e-8", f"atol={atol}"))
            close(trial, "end", sign*9e-9, 1e-18)
            close(trial, "extremum", sign*9e-9, atol)
        # At 1 s the next binary64 timestamp is more than 24 RC away.
        # The same interpolation target is now genuinely unreachable.
        late = deck.replace("1n 0 2n", "1 0 1.000000001")
        late = late.replace("maxstep=1n", "maxstep=1").replace("=2n", "=1.000000001")
        failure = run(late, "failed")["error"]
        assert failure["code"] == "E_TIME_RESOLUTION", failure
        assert "state test at b" in failure["message"] and "h=" in failure["message"], failure


def smooth_controller():
    # For v = (t/ns)^2/2 the chord error peaks at (h/ns)^2/8.
    # A 1 uV interpolation budget requires at least 354 steps. A
    # consistent local prediction lets this trajectory fit into 400.
    deck = """Idrive 0 p pwl(0 0 1n 1m)
C1 p 0 1p
.tran to=1n maxstep=1n init=given method=sdirk2 rtol=1e-10 atol=1e-6 maxsteps=400
.measure last v(p) at=1n
"""
    samples = range(1, 62)
    deck += "".join(f".measure q{i} v(p) at={i/62}n\n" for i in samples)
    result = run(deck)
    close(result, "last", .5, 1e-13)
    for i in samples:
        close(result, f"q{i}", .5*(i/62)**2, 1e-6)


def quadratic_feedback():
    # With the diode-connected MOS off, C x' = I gives x = 50 mV (t/ns)^2.
    # The control voltage starts from rest. Its relative slope change
    # diverges towards t=0, even though its acceleration is constant.
    deck = """I1 0 x pwl(0 0 1n 100u)
Cx x 0 1p ic=0
M1 x x 0 0 n w=1u l=1u
.model n nmos (vto=.25 kp=2m)
.tran to=1n init=given maxsteps=750
.measure end v(x) at=1n
.measure mid v(x) at=.375n
.measure when v(x) rise=1 level=.0125
"""
    result = run(deck)
    close(result, "end", .05, 1e-13)
    close(result, "mid", .05*.375**2, 9e-8)
    close(result, "when", .5e-9, 1e-15)

    # A nominally balanced latch also departs quadratically, then
    # grows exponentially. Up to 12 ns all channels stay saturated.
    # With t in ns, d = Va - Vb obeys d' = d + 2000 I(t).
    latch = (DECKS / "latch.cir").read_text().partition(".tran")[0]
    latch = latch.replace("0.500000001", "0.5").replace("0.499999999", "0.5")
    latch += """Idrive b a pwl(0 0 6n .5n 12n 0)
.tran to=12n init=given
.measure kink v(a,b) at=6n
.measure last v(a,b) at=12n
"""

    def ramp(t):
        return 1e-6/6 * (math.expm1(t) - t)

    for sign in (1, -1):
        drive = latch if sign > 0 else latch.replace("Idrive b a", "Idrive a b")
        for controls, tol in (("", 2e-6), (" rtol=1e-6", 2e-7)):
            result = run(drive.replace("init=given", "init=given" + controls))
            close(result, "kink", sign*ramp(6), tol/500)
            close(result, "last", sign*(ramp(12) - 2*ramp(6)), tol)


def balanced_ramps():
    # Opposite 1 V/ns ramps deliver equal and opposite currents. The
    # supply sees only reverse leakage, including on 2 fs timesteps.
    deck = """Vref r 0 12
Vhi a 0 pwl(0 0 10n 10)
Vlo b 0 pwl(0 10 10n 0)
C1 a r 200p
C2 b r 200p
.tran to=200f maxstep=2f rtol=1e-5 atol=1e-8
.measure high i(Vhi) at=20f
.measure low i(Vlo) at=20f
.measure supply_max i(Vref) max
.measure supply_min i(Vref) min
.measure level v(b) at=200f
"""
    for leakage in (0, 1e-12):
        diode = "D1 0 r dm\n.model dm d(is=1p)\n" if leakage else ""
        data = run(diode + deck)
        close(data, "high", -.2, 1e-13)
        close(data, "low", .2, 1e-13)
        close(data, "supply_max", -leakage, 1e-14)
        close(data, "supply_min", -leakage, 1e-14)
        close(data, "level", 9.9998, 1e-12)


def ramp_current():
    # No forward transit storage. The derivative of depletion charge is
    # Cje / sqrt(1 - Vbe / Vje). The conduction current is below 1 aA.
    # Vary the time origin and an unrelated capacitor that swings a full
    # volt during the same interval. Equal c0 and c1 select the compiled
    # plan while keeping the capacitor fixed.
    for start in (0., 125e-12):
        for ticks in (1, 100, 4096):
            stop = start + ticks * math.ulp(125e-12)
            ramp = f"Vextra p 0 pwl({'0 0 ' if start else ''}{start} 0 {stop} 1)"
            deck = f"""Vbase b 0 pulse(-.2 0 {start} 15p 15p 600p 2n)
Q1 0 b 0 test
.model test npn (is=1e-30 cje=1f vje=.75 mje=.5)
.tran to={stop} maxstep=2p
.measure initial i(Vbase) at={start}
.measure base i(Vbase) at={stop}
"""
            slope = .2 / ((start + 15e-12) - start)
            vbe = -.2 + slope * (stop - start)
            expected = -1e-15 * slope / math.sqrt(1 - vbe / .75)
            for cap in ("", "1f", "c0=1f c1=1f t1=1p"):
                other = f"""{ramp}
Cextra p 0 {cap}
.measure ir i(Vextra) at={stop}
""" if cap else ""
                data = run(deck + other)
                close(data, "initial", 0., 1e-15)
                close(data, "base", expected, 1e-14)
                if cap:
                    ir = -1e-15 / (stop - start)
                    close(data, "ir", ir, abs(ir)*1e-12)
            # Extending the run beyond the sample should preserve the
            # current. With every voltage prescribed, KCL on the two
            # known slopes locates the whole current jump at start.
            probe = deck.replace(f"to={stop}", "to=150p")
            probe += ".measure drop i(Vbase) fall=1 level=-5u\n"
            data = run(probe)
            close(data, "base", expected, 1e-14)
            close(data, "drop", start, 0.)


def adjacent_knots():
    # This pulse returns low one representable time before stop. A real
    # ramp occupies that same last interval on an unrelated capacitor.
    stop = 25e-12
    edge = math.nextafter(stop, 0)
    deck = f"""Vdd r 0 .7
Vb b 0 pulse(.2 .5 5p 5p 5p 10p 50p)
Rd r d 1200
C1 d 0 12f
Q1 d b 0 test
.model test npn (is=1e-30 cjc=.5f vjc=.75 mjc=.5)
Vr p 0 pwl(0 0 {edge!r} 0 25p 1)
Cr p 0 1f
.tran to=25p maxstep=1p rtol=.001 atol=1e-6
.measure vc v(d) at=25p
.measure arrival i(Vb) at={edge!r}
.measure ib i(Vb) at=25p
.measure vr v(p) at=25p
.measure ir i(Vr) at=25p
"""
    data = run(deck)
    # At departure the collector current divides between C1 and the
    # reverse-biased depletion junction. During arrival add C1 |dVb/dt|.
    vc = data["results"]["vc"]["value"]
    cbc = .5e-15 / math.sqrt(1 + (vc - .2)/.75)
    fraction = cbc / (cbc + 12e-15)
    supply = (.7 - vc) / 1200
    close(data, "arrival", fraction * (supply + 12e-15*.3/5e-12), 1e-7)
    close(data, "ib", fraction * supply, 1e-15)
    close(data, "vr", 1, 0)
    close(data, "ir", -1e-15/(stop-edge), .01)


def mixed_storage():
    # Refined ngspice samples, reproduced by reference.py. Keep both
    # ramp departures and the near-coincident last pulse and stop time.
    folder = Path(__file__).resolve().parent
    amplifier = run((folder / "bjt-coupling.cir").read_text())
    close(amplifier, "vpeak", 2.5133017053, 2e-5)
    close(amplifier, "vtrough", -4.7268251722, 3e-6)
    buck = (folder / "buck.cir").read_text()
    data = run(buck.replace("rtol=1e-5", "rtol=1e-3"))
    close(data, "vout_end", 5.8684179030, 5e-6)
    close(data, "vout_max", 5.8684179030, 5e-6)
    close(data, "vout_min", 4.1014198083, 5e-6)
    close(data, "il_max", 4.7975887305, 5e-6)


def skew():
    # x = (1,2)*t/(20 ns) + (2,-1)*exp(t/(1 ns))*1 nV. Neither
    # single-ended control cancels the neutral drift. Inject an unrelated
    # diode to exercise Newton as well as the linear stamp.
    deck = (DECKS / "skew.cir").read_text()
    mixed = deck + "R1 aux 0 1k\nD1 aux 0 d\n.model d d(is=1e-15)\n"
    for result in [run(deck), run(mixed), run(deck,generic=False)]:
        close(result,"last",1+2e-9*math.exp(20),1e-4)
        close(result,"b",2-1e-9*math.exp(20),1e-4)
        close(result,"edge",19.39565061878e-9,1e-12)


def flow(deck, status="ok"):
    data = run(deck, status, generic=False)
    if data["stats"]["method"] != "linear-flow" or data["stats"]["steps"]:
        raise AssertionError(data)
    return data


def feedback():
    # Two cascaded single-pole stages. The transfer denominator is
    # (1 + s * 1ms) (1 + s * 10ns) +/- 100000.
    settle = (DECKS / "settle.cir").read_text()
    data = flow(settle)
    alpha = (1e3+1e8)/2
    omega = math.sqrt(100001*1e11-alpha**2)
    dc = 1e-3*100000/100001
    peak = dc*(1+math.exp(-5*math.pi*alpha/omega))
    close(data, "fifth", peak, 1e-16)
    close(data, "enter", 165.3200940466e-9, 1e-18)
    close(data, "exit", 176.6073722078e-9, 1e-18)
    close(data, "settle", 187.0722380276e-9, 1e-18)
    for name in ["inside", "recovered"]:
        if abs(data["results"][name]["value"]-dc) >= 1e-7:
            raise AssertionError(data)
    tangent = settle.replace("0.001000090000099999", f"{peak:.17g}")
    for delta, expected in [(0, "uncertain_crossing"), (-1e-12, "ok"),
                            (1e-12, "no_crossing_in_window")]:
        changed = tangent.replace(f"{peak:.17g}", f"{peak+delta:.17g}")
        result = flow(changed, "ok" if expected == "ok" else "incomplete")
        if result["results"]["exit"]["status"] != expected:
            raise AssertionError(result)

    regen = (DECKS / "regen.cir").read_text()
    omega = math.sqrt(alpha**2+99999*1e11)
    for polarity in (-1,0,1):
        deck = regen.replace("drive=1n", f"drive={polarity}n")
        if polarity < 0:
            deck = deck.replace("rise=1 level=0.1", "fall=1 level=-0.1")
        result = flow(deck, "ok" if polarity else "incomplete")
        final = 1e-9*polarity*100000/99999 * (math.exp(-alpha*320e-9) *
                  (math.cosh(omega*320e-9) + alpha/omega*math.sinh(omega*320e-9))-1)
        close(result, "final", final, 1e-14)
        if polarity:
            close(result, "latch", 303.2906600766e-9, 1e-18)
        elif result["results"]["latch"]["status"] != "no_crossing_in_window":
            raise AssertionError(result)


def tank():
    data = flow((DECKS / "osc.cir").read_text())
    close(data, "nth", math.pi*(2e9-1.5)*1e-8, 2e-14)
    close(data, "peak", .01, 1e-15)
    close(data, "valley", -1, 1e-15)
    # The decimal components are rounded to doubles at input. A relative
    # frequency perturbation of 1e-16 becomes 6.3e-7 rad at this time.
    close(data, "end", math.cos(63e8), 1e-6)
    close(data, "area", 1e-10*(1-data["results"]["end"]["value"]), 2e-25)


    # The final amplitude for the middle case is about 1e-274 V.
    # Recovering the equilibrium by subtracting modal amplitudes can
    # introduce a fictitious DC tail around 1e-19 V and lose this edge.
    for r in [1e6, 5e5, 2e5]:
        result = flow(f"""C1 q 0 100p ic=1
L1 q 0 1u
R1 q 0 {r}
.tran to=63m init=given
.measure nth v(q) fall=1000000 level=0
.measure end v(q) at=63m
""")
        alpha = 1/(2*r*1e-10)
        omega = math.sqrt(1e16-alpha*alpha)
        phase = math.atan2(omega,alpha)
        close(result,"nth",(phase+2*math.pi*999999)/omega,3e-17)
        t = .063
        amplitude = math.exp(-alpha*t)
        v = amplitude*(math.cos(omega*t)-alpha/omega*math.sin(omega*t))
        close(result,"end",v,amplitude*2e-9)


def spirals():
    # Independent exhaustive oracle for x = exp(h*t)*cos(w*t+phase).
    # Enumerate all extrema. The solver instead skips spans by parity.
    w, phase = 17.4, 0.567
    for h in [-.21, 0, .16]:
        deck = f"""C1 x 0 1 ic={math.cos(phase)}
C2 y 0 1 ic={math.sin(phase)}
Ga 0 x x 0 {h}
Gb 0 y y 0 {h}
Gc x 0 y 0 {w}
Gd 0 y x 0 {w}
.tran to=20 init=given
"""
        expected = {}
        def value(t):
            return math.exp(h*t)*math.cos(phase+w*t)
        turns = [(k*math.pi+math.atan(h/w)-phase)/w for k in range(1,120)]
        for a,b in [(0,20), (.4,3.25), (11.2,18.6), (9.31,9.35)]:
            ts = [a]+[t for t in turns if a < t < b]+[b]
            def request(metric, target):
                name = f"q{len(expected)}"
                expected[name] = target
                return f".measure {name} v(x) {metric} from={a} to={b}\n"
            deck += request("min",min(map(value,ts)))
            deck += request("max",max(map(value,ts)))
            for sign, label in [(1,"rise"),(-1,"fall")]:
                for level in [-.53,0,.17,2.5]:
                    events = []
                    for left,right in zip(ts,ts[1:]):
                        if sign*(value(left)-level) < 0 <= sign*(value(right)-level):
                            for _ in range(60):
                                mid = (left+right)/2
                                if sign*(value(mid)-level) < 0:
                                    left = mid
                                else:
                                    right = mid
                            events.append(right)
                    for k in sorted({1,2,len(events),len(events)+1}-{0}):
                        deck += request(f"{label}={k} level={level}",
                                        events[k-1] if k <= len(events) else None)
        data = flow(deck, "incomplete")
        for key,target in expected.items():
            if target is None:
                if data["results"][key]["status"] != "no_crossing_in_window":
                    raise AssertionError((h,key,data["results"][key]))
            else:
                close(data,key,target,1e-12)


def projection():
    # A measured difference and an ideal VCVS reading it must agree.
    # Adding either must leave pre-existing measurements unchanged.
    for seed,stop in [(1e-15,35),(1e-30,70)]:
        deck = f"""Elink bridge 0 x y 1
G1 x 0 x 0 1
G2 0 y y 0 1
C1 x 0 1 ic=1
C2 y 0 1 ic={seed}
.tran to={stop} init=given
.measure final v(y) at={stop}
.measure bit v(y) rise=1 level=.5
"""
        alone = flow(deck)
        both = flow(deck+f".measure diff v(x,y) at={stop}\n.measure tap v(bridge) at={stop}\n")
        for key,entry in alone["results"].items():
            if both["results"][key] != entry:
                raise AssertionError((key,entry,both))
        close(both,"final",seed*math.exp(stop),1e-14)
        for key in ["tap","diff"]:
            close(both,key,math.exp(-stop)-seed*math.exp(stop),1e-14)

    # x'+y'/2 = x+y/2 + I. Starting on the exact stable manifold,
    # the only seed of the growing component is the injected current.
    result = flow("""C1 x 0 1 ic=-.5
C2 y 0 1 ic=1
Gx 0 x x 0 1
Gy 0 x y 0 1
G2 y 0 y 0 1
I1 0 x 1e-30
.tran to=70 init=given
.measure x v(x) at=70
.measure edge v(x) rise=1 level=.1
""")
    close(result,"x",1e-30*math.expm1(70)-.5*math.exp(-70),1e-14)
    close(result,"edge",math.log(1e29),1e-13)


def growth_checks():
    # The generic integrator may improve. Accept an accurate state or a
    # useful failure, never a solve that silently loses its growing mode.
    decks = [(DECKS / "cancel.cir").read_text(), """C1 x 0 1
G1 0 x x 0 1
Iplus 0 x 1
Ismall 0 x 1e-30
Iminus x 0 1
.tran to=70 init=given
.measure x v(x) at=70
.measure edge v(x) rise=1 level=.1
"""]
    for deck in decks:
        exact = 1e-30*math.expm1(70)
        reference = flow(deck)
        close(reference,"x",exact,1e-14)
        for trace in [False,True]:
            with tempfile.TemporaryDirectory() as directory:
                args = ["--trace",str(Path(directory)/"wave.csv")] if trace else ["--generic"]
                trial = subprocess.run([MIRCH,*args,"-"],input=deck,capture_output=True,
                                       text=True,timeout=10)
                data = json.loads(trial.stdout)
                if data["status"] == "ok" and not trial.returncode:
                    close(data,"x",exact,.02)
                elif (not trial.returncode or data["solve"] != "failed" or
                      data["error"]["code"] != "E_GROWTH" or
                      not all(k in data["error"]["message"] for k in ["C1","projected","--trace"])):
                    raise AssertionError((deck,data))


def startup_witness():
    def observed(deck, flags=("--generic",)):
        trial = subprocess.run([MIRCH,"run","-",*flags,"--json"],input=deck,text=True,
                               capture_output=True,timeout=10)
        data = json.loads(trial.stdout)
        if not trial.returncode and data["status"] == "ok":
            return data
        if (trial.returncode and data["solve"] == "failed" and data["error"]["code"] == "E_GROWTH" and
                "startup mode" in data["error"]["message"]):
            return None
        raise AssertionError(data)

    # For the complementary latch in saturation, write the output
    # voltages as 0.5+x and 0.5+y. In ns, the difference grows at
    # (1 + lambda*(3/8 + 2*x*y))/(1 + 2*Cc/C). The nonlinear correction
    # in these modulated cases is below 1 ppm over the whole interval.
    core = (DECKS / "latch.cir").read_text().split("C1 a")[0]
    for lm, cc, stop in [(0,0,24), (.05,0,20), (0,.2,20), (.05,.2,20)]:
        rate = (1+.375*lm)/(1+2*cc)
        for seed in [0, 2**-39 if stop == 24 else 2**-40, 2**-50, -2**-50]:
            deck = core.replace("kp=2m",f"kp=2m lambda={lm}")
            deck += f"C1 a 0 1p ic={.5+seed}\nC2 b 0 1p ic=.5\n"
            if cc:
                deck += f"Cab b a {cc}p ic={-seed}\n"
            deck += f".tran to={stop}n init=given\n.measure diff v(a,b) at={stop}n\n"
            expected = seed*math.exp(rate*stop)
            flags = [(), ("--generic",)]
            if abs(seed) == 2**-50:
                flags += [("--memory",), ("tran.method=bdf",), ("tran.method=trap",)]
            for args in flags:
                result = observed(deck,args)
                if result:
                    close(result,"diff",expected,.01*abs(expected))
                    if not args and result["stats"]["method"] != "memory":
                        raise AssertionError(result)
                elif abs(seed) != 2**-50:
                    raise AssertionError((deck,args,"lost a resolved or balanced latch"))

    # In saturation d'=d/ns+I/C. A 1 aA drive must become visible.
    latch = (DECKS / "latch.cir").read_text()
    latch = latch.replace("0.500000001","0.5").replace("0.499999999","0.5").replace("30n","65n")
    for amp in [1e-18,1e-22]:
        for ramp in [False,True]:
            drive = f"pwl(0 0 1n 0 1.1n {amp})" if ramp else str(amp)
            delay = 1.1-math.log(math.expm1(.1)/.1) if ramp else 0
            result = observed(f"I1 0 a {drive}\n"+latch)
            if result:
                close(result,"edge",(math.log1p(1e-4/amp)+delay)*1e-9,1e-11)
                close(result,"last",1,1e-4)

    # Equal common-mode currents do not alter d' through saturation.
    # A sum of per-device absolute curvature bounds loses this fact.
    for amp in [1e-18,1e-22]:
        for common in [1e-10,1e-8,1e-6]:
            drive = f"Iac 0 a {common}\nIbc 0 b {common}\n"
            result = observed(f"I1 0 a {amp}\n"+latch+drive)
            if result:
                close(result,"edge",math.log1p(1e-4/amp)*1e-9,1e-11)

    # An even loop of one-sided current-biased inverters. For z_i equal to
    # alternating signed displacements from 0.5 V, inside the 50 mV box
    # every z_i stays nonnegative and sum(z)' >= .45e9*sum(z) + I/C.
    # Thus the driven trajectory must leave the box within 130 ns.
    for n in [4,12]:
        deck = ".model lo nmos (vto=.25 kp=2m)\n"
        for j in range(n):
            deck += (f"M{j} q{j} q{(j+1)%n} 0 0 lo w=1u l=1u\n"
                     f"I{j} 0 q{j} 62.5u\nC{j} q{j} 0 1p ic=.5\n")
        deck += ".tran to=130n init=given\n"
        deck += "".join(f".measure p{i} v(q{i}) {'max' if i%2 == 0 else 'min'}\n"
                        for i in range(n))
        balanced = run(deck)
        for i in range(n):
            close(balanced,f"p{i}",.5,1e-14)
        result = observed("Ikick 0 q0 1e-18\n"+deck)
        if result and max(abs(r["value"]-.5) for r in result["results"].values()) < .049:
            raise AssertionError(result)


def extreme_ratio():
    # Many early trial points have exactly zero derivative by underflow.
    # Keep the bracket, and retain arrival at a closed left boundary.
    data = flow("""C1 y 0 1 ic=1
G1 y 0 y 0 1
.tran to=1e100 init=given
.measure half v(y) fall=1 level=.5 from=0.6931471805599453
.measure late v(y) fall=1 level=1e-300
.measure last v(y) at=1e100
""")
    close(data,"half",math.log(2),1e-16)
    close(data,"late",-math.log(1e-300),1.2e-13)
    close(data,"last",0,0)


def eligibility():
    # Validate orientation and source branch polarity. R and C both span a
    # non-grounded reference. A gain-two E buffer supplies an independent load.
    deck = """Vbias ref 0 .75
I1 ref out 1m
C1 ref out 1p ic=.25
R1 ref out 1k
E1 sense 0 out ref 2
R2 sense 0 1k
.tran to=5n init=given
.measure pos v(out,ref) at=1n
.measure current i(E1) at=1n
.measure charge i(E1) integral from=1n to=2n
"""
    data = flow(deck)
    close(data, "pos", 1-1.25/math.e, 1e-15)
    close(data, "current", -2e-3*(1-1.25/math.e), 1e-17)
    close(data, "charge", -2e-12*(1-1.25*(1/math.e-math.exp(-2))), 1e-26)
    for changed in [
        deck.replace("1m", "pwl(0 0 5n 1m)"),
        deck+"C2 ref out 3p ic=.25\n",  # dependent but consistent IC
        deck+"C2 b 0 3p\nC3 c 0 2p\nR3 b c 1k\n",
        deck+"D1 sense 0 d\n.model d d(is=1e-20)\n",
        deck.replace("init=given","init=op").replace(" ic=.25",""),
        "C1 a 0 1p ic=1\nL1 a 0 1u\nR1 a 0 500\n"
        ".tran to=1n init=given\n.measure test v(a) at=1n\n",  # critically damped
    ]:
        result = run(changed, generic=False)
        if result["stats"]["method"] == "linear-flow":
            raise AssertionError((changed, result))
    bad = deck+"C2 ref out 3p ic=.125\n"
    if run(bad, "failed", generic=False)["error"]["code"] != "E_IC":
        raise AssertionError("conflicting IC bypassed")


def polynomial_events():
    # Both controls deliberately hide a pulse from endpoint interpolation.
    for name in ("hidden","alias"):
        deck = (DECKS / "observe" / f"{name}.cir").read_text()
        generic = run(deck,"incomplete")
        if generic["results"]["hit"]["status"] != "no_crossing_in_window":
            raise AssertionError(("expected a one-step counterexample",generic))
        data = run(deck,"incomplete",generic=False)
        if (data["stats"]["method"] != "polynomial-kcl" or
            data["results"]["above_peak"]["status"] != "no_crossing_in_window"):
            raise AssertionError(data)
        if name == "hidden":
            close(data,"hit",.25e-6,1e-15)
            close(data,"peak",1.000001,1e-14)
        else:
            # Integrate the two KCL rows analytically, retaining the
            # parsed IC rather than substituting its rounded idealization.
            g = 1-math.sqrt(.5)
            x0 = 1.0000003431457505-1
            def delta(s):
                return x0*s + 4e-6*(-g*s*s+s**3/6)
            a,b = 0,.15
            for _ in range(60):
                m = (a+b)/2
                if delta(m) > 1.000000015-1:
                    b = m
                else:
                    a = m
            close(data,"hit",m*1e-6,1e-15)
            close(data,"peak",1+delta((2-math.sqrt(2))*g),1e-14)

    # y=t-t²/2 on the first segment. Later segments alternate sign.
    deck = """C1 0 y 1 ic=0
I1 0 y pwl(0 1 2 -1 4 1 6 -1 8 1)
V1 0 ref -1
G1 ref 0 y 0 1
.tran to=8 init=given
.measure rise v(y) rise=1 level=.25
.measure fall v(y) fall=1 level=.25
.measure rank v(y) rise=2 level=.25
.measure window v(y) rise=1 level=.25 from=2 to=7
.measure high v(y) max
.measure low v(y) min
.measure charge i(V1) integral to=2
.measure area v(y) integral from=.5 to=1.5
.measure current i(V1) at=1
.measure difference v(ref,y) at=1
.measure tangent v(y) rise=1 level=.5
.measure near v(y) rise=1 level=.5001
"""
    data = run(deck,"incomplete",generic=False)
    for name,value in [("rise",1-math.sqrt(.5)),("fall",1+math.sqrt(.5)),
                       ("rank",5-math.sqrt(.5)),("window",5-math.sqrt(.5)),
                       ("high",.5),("low",-.5),("charge",2/3),("area",11/24),
                       ("current",.5),("difference",.5)]:
        close(data,name,value,1e-13)
    assert data["results"]["tangent"]["status"] == "uncertain_crossing", data
    assert data["results"]["near"]["status"] == "no_crossing_in_window", data

    # A degree-eight voltage built in reverse declaration order.
    lines = ["I2 0 x2 pwl(0 0 1 2)","C2 x2 0 1"]
    for k in range(3,9):
        lines.extend([f"G{k} 0 x{k} x{k-1} 0 {k}", f"C{k} x{k} 0 1"])
    ladder = "\n".join(reversed(lines))+"\n.tran to=1 init=given\n.measure e v(x8) rise=1 level=.1\n"
    close(run(ladder,generic=False),"e",.1**(1/8),1e-13)
    for extra in ("Gfb x2 0 x8 0 .01\n","R1 x8 0 100\n"):
        if run(ladder+extra,generic=False)["stats"]["method"] == "polynomial-kcl":
            raise AssertionError("feedback accepted as feed-forward")


def saturating_flux():
    # A current cutset fixes i(t). Integrate the output voltage to check
    # endpoint flux independently of the differential inductance.
    deck = """I1 0 a pwl(0 0 100n .2 300n -.2)
L1 a 0 l0=1u isat=100m rser=1
.tran to=300n maxstep=1n rtol=1e-6 atol=1e-9
.measure up v(a) at=50n
.measure corner v(a) at=100n
.measure down v(a) at=150n
.measure reverse v(a) at=250n
.measure integral v(a) integral
"""
    for generic in (True,False):
        result = run(deck,generic=generic)
        d = 2/math.cosh(1)**2
        close(result,"up",.1+d,1e-6)
        close(result,"corner",.2+2/math.cosh(2)**2,1e-10)
        close(result,"down",.1-d,1e-6)
        close(result,"reverse",-.1-d,1e-6)
        close(result,"integral",1e-8-1e-7*math.tanh(2),1e-13)


def moving_storage():
    # The one-sided jump belongs at the knot, even on a single-step ramp.
    clamp = """V1 a 0 1
C1 a 0 c0=1p c1=2p t0=0 t1=1u
.tran to=2u rtol=1e-7 atol=1e-10
.measure mid i(V1) at=.5u
.measure left i(V1) at=1u
.measure after i(V1) at=1.5u
.measure charge i(V1) integral
"""
    for generic in (True,False):
        for deck,mid,left,q in [
            (clamp, -1e-6, -1e-6, -1e-12),
            (clamp.replace("c0=1p c1=2p","c0=2p c1=1p"), 1e-6, 1e-6, 1e-12),
            (clamp.replace("V1 a 0 1","V1 a 0 pwl(0 1 1u 2)"), -3e-6, -4e-6, -3e-12),
            (clamp.replace("t0=0","t0=.25u"), -1e-6/.75, -1e-6/.75, -1e-12),
            (clamp.replace("t0=0","ic=1").replace(".tran",".tran init=given"), -1e-6,-1e-6,-1e-12),
        ]:
            result = run(deck,generic=generic)
            close(result,"mid",mid,1e-15)
            close(result,"left",left,1e-15)
            close(result,"after",0,1e-15)
            close(result,"charge",q,1e-21)
    with tempfile.TemporaryDirectory() as tmp:
        trace = Path(tmp)/"moving.csv"
        trial = subprocess.run([MIRCH,"-","--trace",trace,"C1.c1=3p"],
                               input=clamp,text=True,capture_output=True,check=True)
        close(json.loads(trial.stdout),"charge",-2e-12,1e-21)
        samples = [list(map(float,s.split(","))) for s in trace.read_text().splitlines()[1:]]
        assert all(a[0] < b[0] for a,b in zip(samples,samples[1:])), samples
        assert abs(samples[1][2]+2e-6) < 1e-15 and abs(samples[-1][2]) < 1e-15, samples

    # A moving and a fixed capacitor in series with fixed total voltage. Internal
    # charge is conserved and the induced source current must split by KCL.
    series = """V1 a 0 1
C1 a b c0=1p c1=2p t1=1u ic=.5
C2 b 0 1p ic=.5
.tran to=1u init=given rtol=1e-7 atol=1e-11
.measure v v(b) at=1u
.measure left i(V1) at=1u
.measure charge i(V1) integral
"""
    result = run(series)
    close(result,"v",2/3,1e-8)
    close(result,"left",-1e-6/9,1e-13)
    close(result,"charge",-1e-12/6,1e-19)
    if run(series.replace("ic=.5","ic=.7",1),"failed")["error"]["code"] != "E_IC":
        raise AssertionError("moving IC conflict missed")

    # A 200 kOhm series resistor gives v=5/6 + (1+t/1us)^-6/6.
    rc = """V1 in 0 1
R1 in a 200k
C1 a 0 c0=1p c1=2p t1=1u
.tran to=1u maxstep=1u rtol=1e-7 atol=1e-11
.measure mid v(a) at=.5u
.measure end v(a) at=1u
.measure charge i(V1) integral
"""
    result = run(rc)
    if not result["stats"]["rejected"]:
        raise AssertionError("moving RC no longer forces a retry")
    for trial in (result,run(rc.replace("maxstep=1u","maxstep=.1n"))):
        close(trial,"mid",5/6+1.5**-6/6,1e-7)
        close(trial,"end",5/6+2**-6/6,1e-7)
        close(trial,"charge",-6.71875e-13,1e-19)
    grad = subprocess.run([MIRCH,"sensitivity","--json","-"],input=rc,
                          text=True,capture_output=True,check=True)
    derivatives = json.loads(grad.stdout)["results"]["end"]["derivatives"]

    def exact(c0,c1):
        k = 200e3*(c1-c0)/1e-6
        return (1+k*(c1/c0)**(-1-1/k))/(1+k)

    h = 1e-17
    for field,a,b in (("C1.c0",h,0),("C1.c1",0,h)):
        expected = (exact(1e-12+a,2e-12+b)-exact(1e-12-a,2e-12-b))/(2*h)
        assert math.isclose(derivatives[field],expected,rel_tol=1e-5), (field,expected,derivatives)

    ac = rc.split(".tran")[0] + ".ac freq=1Meg\n.measure gain v(a) mag\n"
    if run(ac,"failed")["error"]["code"] != "E_AC_MODEL":
        raise AssertionError("AC silently froze motion")
    dependent = "Vr r 0 1\n" + clamp.replace("V1 a 0 1","E1 a 0 r 0 1").replace("i(V1)","i(E1)")
    result = run(dependent)
    close(result,"left",-1e-6,1e-15)
    close(result,"after",0,1e-15)
    close(result,"charge",-1e-12,1e-21)
    tap = dependent.replace("Vr r 0 1","Vr in 0 1\nRtap in r 1k")
    if run(tap,"failed")["error"]["code"] != "E_STORAGE":
        raise AssertionError("unsupported moving clamp accepted")
    close(run("Vr r 0 1\nEcopy copy 0 r 0 1\n" + rc),"end",5/6+2**-6/6,1e-7)


if __name__ == "__main__":
    try:
        polynomial_events()
        saturating_flux()
        moving_storage()
        late_sine()
        driven_capacitors()
        biased_sine()
        point_current()
        static_stage_agreement()
        differential()
        differential(generic=False)
        high_side()
        contact_current()
        transistor_feed()
        driven()
        quiet_feedback()
        contact_corner()
        smooth_controller()
        quadratic_feedback()
        balanced_ramps()
        adjacent_knots()
        ramp_current()
        mixed_storage()
        skew()
        feedback()
        tank()
        spirals()
        projection()
        growth_checks()
        startup_witness()
        extreme_ratio()
        eligibility()
    except Exception:
        print(f"Replay with python3 tests/transient/check.py {MIRCH}", file=sys.stderr)
        raise
