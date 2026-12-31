"""AC integration checks. Run python3 tests/ac/check.py [path/to/mirch]."""

import cmath
from fractions import Fraction
import json
import math
from pathlib import Path
import random
import subprocess
import sys
import tempfile


MIRCH = Path(sys.argv[1] if len(sys.argv) > 1 else "out/mirch").resolve()


def run(deck, incomplete=False, *, generic=False, method=None):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "test.cir"
        path.write_text(deck + "\n.end\n", encoding="utf-8")
        args = [MIRCH, "--generic", path] if generic else [MIRCH, path]
        proc = subprocess.run(args, capture_output=True, text=True, timeout=10)
    if (proc.returncode == 0) == incomplete:
        raise AssertionError(f"unexpected exit {proc.returncode}\n{deck}\n{proc.stdout}{proc.stderr}")
    response = json.loads(proc.stdout)
    status = "incomplete" if incomplete else "ok"
    if response["status"] != status or response["solve"] != "ok":
        raise AssertionError(f"{deck}\n{response}")
    if method and response["stats"]["method"] != method:
        raise AssertionError(f"expected {method}, got {response['stats']}")
    return response["results"]


def value(results, name, unit):
    entry = results[name]
    if entry["unit"] != unit or entry["status"] != "ok" or not math.isfinite(entry["value"]):
        raise AssertionError(f"{name} expected a finite {unit} result, got {entry}")
    return entry["value"]


def close(name, actual, expected, limit):
    if not abs(actual - expected) <= limit:
        raise AssertionError(f"{name} got {actual}, expected {expected} within {limit}")


def phasor(devices, omega, probe="v(out)", unit="V", **options):
    results = run(f"""{devices}
.ac freq={omega / math.tau:.17g}
.measure re {probe} real
.measure im {probe} imag""", **options)
    return complex(value(results, "re", unit), value(results, "im", unit))


def corner():
    # The static offset must have no effect on the linear AC solution.
    results = run(f"""Vin in 0 3 ac 1
R1 in out 1k
C1 out 0 1n
.ac freq={1e6 / math.tau:.17g}
.measure gain v(out) mag
.measure lag v(out) phase
.measure re v(out,in) real
.measure im v(out,in) imag
.measure ir i(Vin) real
.measure ii i(Vin) imag""")
    close("RC magnitude", value(results, "gain", "V"), math.sqrt(0.5), 1e-12)
    close("RC phase", value(results, "lag", "deg"), -45, 1e-10)
    for name in ("re", "im"):
        close(f"voltage difference {name}", value(results, name, "V"), -0.5, 1e-12)
    for name in ("ir", "ii"):
        close(f"input current {name}", value(results, name, "A"), -5e-4, 1e-15)


def nulls():
    # The twin-T transfer is (1-w²)/(1-w² + j4w). The in-phase voltage
    # is positive on *both* sides and smaller than the quadrature by
    # another sixteen orders of magnitude.
    center = 1/math.tau
    for freq in [center, math.nextafter(center, 0), math.nextafter(center, 1)]:
        w = math.tau*freq
        u = (1-w)*(1+w)
        ref = u/complex(u, 4*w)
        for generic in (False, True):
            got = run(f"""V1 in 0 ac 1
R1 in a 1
R2 a out 1
C3 a 0 2
C1 in b 1
C2 b out 1
R3 b 0 .5
.ac freq={freq!r}
.measure re v(out) real
.measure im v(out) imag
.measure phi v(out) phase
.measure db vdb(out)""", incomplete=not ref, generic=generic)
            for name, expect in [("re", ref.real), ("im", ref.imag)]:
                close(name, value(got, name, "V"), expect, 1e-14*abs(expect))
            if not ref:
                assert got["phi"]["status"] == "undefined_phase", got
                assert got["db"]["status"] == "undefined_db", got
            else:
                close("phase", value(got, "phi", "deg"), math.degrees(cmath.phase(ref)), 1e-11)
                close("dB", value(got, "db", "dB"), 20*math.log10(abs(ref)), 1e-11)

    # AC current probes on a loaded bridge must use the same drop as
    # voltage probes, even when the tap voltages round to the same double.
    low = math.nextafter(39., 0)
    ref = (39-low) / (4*(low+13) + (3*(low+13)+4*13*low)/5)
    got = run(f"""V1 x 0 ac 1
R1 x a 1
R2 a 0 3
R3 x b 13
R4 b 0 {low}
R5 a b 5
.ac freq=1
.measure v v(b,a) real
.measure i i(R5) real""")
    close("reversed bridge", value(got, "v", "V"), -ref, 1e-14*ref)
    close("load current", value(got, "i", "A"), ref/5, 1e-14*ref)


def opposing_conductances():
    # Use exact arithmetic on the binary64 inputs before dividing by
    # the small difference. R=3 even has 1/R rounded exactly to G.
    for r, g, current in [(1 - 10.**-k, 1., 10.**(-1-k)) for k in (8, 12, 15, 16)] + [
            (3., 1/3, 1e-18), (math.nextafter(1., 2.), 1., 1e-17)]:
        net = 1/Fraction(r) - Fraction(g)
        expected = float(Fraction(current)/net)
        devices = f"I0 0 out AC {current}\nR1 out 0 {r}\nGneg 0 out out 0 {g}"
        close(f"opposing G at {r}", phasor(devices, 1e3), expected, 1e-14)
        cap = abs(float(net)) / 1e3
        reactive = current / complex(float(net), 1e3*cap)
        close(f"opposing G with C at {r}", phasor(devices + f"\nC1 out 0 {cap}", 1e3,
                                                  generic=True), reactive, 1e-14)

    # Keep the same total negative conductance but move a contribution
    # to another column via a follower or another row via an ammeter.
    for k in (12, 13, 16):
        r, current = 1 - 10.**-k, 10.**(-1-k)
        target = float(Fraction(current)/(1/Fraction(r)-1))
        alternatives = [f"R1 out 0 {r}\nEcopy y 0 out 0 1\nGneg 0 out y 0 1",
                        f"R1 y 0 {r}\nVsense y out 0\nGneg 0 out out 0 1"]
        if k < 16:
            alternatives.append(f"R1 out 0 {r}\nEcopy y 0 out 0 .5\nGneg 0 out y 0 2")
        for branch in alternatives:
            devices = f"I0 0 out AC {current}\n{branch}"
            close(devices, phasor(devices, 1e3), target, 1e-11)


def parallel_drives():
    # Strong and weak sets have equal and opposite totals except for
    # the sensor. Rounding either solve before summing loses its signal.
    sources = ["Ibig 0 out AC 1", "Ireturn out 0 AC 0.9999999999999999",
               f"Irest out 0 AC {2.**-53}", "Isensor 0 out AC 1e-33"]
    for order in (sources, list(reversed(sources)), sources[1::2] + sources[::2]):
        devices = "\n".join(order + ["Rload out 0 1e32"])
        close("parallel source cancellation", phasor(devices, 1e3), .1, 1e-15)


def near_short():
    devices = "Vin in 0 ac 1\nR1 in out 1e-16\nR2 out 0 1"
    for generic in (False, True):
        result = run(devices + """
.ac freq=1
.measure i i(Vin) real
.measure diff v(in,out) real
.measure reversed v(out,in) real""", generic=generic, method="ac" if generic else "ac-tree")
        close("stiff divider", value(result, "i", "A"), -1, 1e-14)
        close("sub-ulp drop", value(result, "diff", "V"), 1e-16, 1e-30)
        close("reversed sub-ulp drop", value(result, "reversed", "V"), -1e-16, 1e-30)

    # Two parallel 2 nΩ resistors form a cycle. Gathering coefficients
    # lost part of a 100 Ω branch, despite a tiny matrix residual.
    bridge = """V1 a 0 ac 1
Ra a b 100
Rb b c 2n
Rc c b 2n
Rd c out 100
Rl out 0 1k"""
    close("lost conductance", phasor(bridge, 1e3), 1e3/(1200+1e-9), 1e-10)


def reciprocal_returns():
    # Swap the ports used for the 1 A drive and the voltage probe. Driving
    # b -> a sends no current through the weak return, so b must be at 0 V.
    omega = math.tau * 1e6
    expected = 1 / (1 + 1j*omega*1e-9)
    for generic in (False, True):
        for start, probe in (("0", "v(a,b)"), ("b", "v(a)")):
            devices = f"I1 {start} a ac 1\nRlink a b 1\nRret b 0 1e18\nClink a b 1n"
            actual = phasor(devices, omega, probe, generic=generic)
            close(f"reciprocal {probe}", actual, expected, 1e-12)
        # The entire current through Rret is smaller than one ulp of
        # either injection from I1. Move that current to the other node
        # and change the order in which the two drives are assembled.
        for node in ("a", "b"):
            for first in (True, False):
                sources = ["I1 b a ac 1", f"I2 0 {node} ac 1e-18"]
                if first:
                    sources.reverse()
                for link in ("Rlink a b 1\nClink a b 1n", "Clink a b 1u", "Llink a b 1u"):
                    devices = "\n".join(sources) + "\nRret b 0 1e18\n" + link
                    actual = phasor(devices, omega, "v(b)", generic=generic)
                    close("net current through Rret", actual, 1, 1e-12)

    # An idle loop hangs from b. Driving c forces a real drop in that
    # same loop, even though that drive is 21 decades below I1.
    loop = """I1 b a ac 1
R1 a b 3.7
C1 a b 230n
R2 b c 2
R3 c d 3
R4 d b 5
Rret a 0 1e21"""
    close("idle loop", phasor(loop, omega, "v(c,b)"), 0, 0)
    active = loop + "\nI2 0 c ac 1e-21"
    close("active loop", phasor(active, omega, "v(c,b)"), 1.6e-21, 1e-32)
    close("remote return", phasor(active, omega, "v(a)"), 1, 1e-12)


def ideal_bridges():
    # An unloaded current sensor hangs off the RC node. Its two
    # terminals follow a exactly, even when it shorts a capacitor.
    # Rounding one side independently used to give E_RESIDUAL at q
    # with binary64 long double (and at p with the parallel return).
    base = """Vin in 0 0 ac 1
Ra in a 1k
Ca a 0 1n
Vf p q 0
Cp p q 1n
Cq q a 1n
"""
    y = 1j * math.tau * 1e5 * 1e-9

    def response(extra):
        result = run(base + extra + """
.ac freq=100k
.measure ar v(a) real
.measure ai v(a) imag
.measure ir i(Vf) real
.measure ii i(Vf) imag""")
        a = complex(value(result, "ar", "V"), value(result, "ai", "V"))
        current = complex(value(result, "ir", "A"), value(result, "ii", "A"))
        return a, current

    for extra in ("", "Rp p a 330", "Vg r p 0\nRg r q 730",
                  "G1 out 0 a 0 1m\nRo out 0 1k", "Vb b 0 ac .5\nRb a b 3k"):
        a, current = response(extra)
        g = 1/3000 if extra.startswith("Vb") else 0
        close("buffered RC", a, (.001 + .5*g) / (.001 + g + y), 1e-12)
        close("idle bridge", current, 0, 0)

    # A second connection invalidates the equality, even for a tiny
    # current. The return admittance is Cq in series with Rp.
    for r in (1000, 1e12):
        a, current = response(f"Rp p 0 {r}")
        load = y / (1 + r*y)
        expected = .001 / (.001 + y + load)
        close("loaded RC", a, expected, 1e-12)
        close("loaded bridge", current, -expected*load, abs(expected*load)*1e-10)
    _, current = response("Itest 0 p ac 1p")
    close("current injection", current, 1e-12, 1e-22)

    # The load draws finite current through Vf. A second sensor V2
    # bridges an already shorted loop. Only the latter is idle.
    for hz, load_r, drive in ((1e8, 1000, 1), (1e8, 1e10, 1e6)):
        network = f"""Vin in 0 ac {drive}
Ra in a 1k
Ca a 0 1n
Vf q p 0
Cp p q 20n
Cq q a 10n
V2 r p 0
R2 r q 730
Rp p 0 {load_r}"""
        omega = math.tau * hz
        admittance = 1 / (load_r + 1/(1j*omega*1e-8))
        expected = .001*drive*admittance / (.001 + 1j*omega*1e-9 + admittance)
        close("loaded sensor", phasor(network,omega,"i(Vf)","A"), expected, 1e-10*abs(expected))
        close("nested sensor", phasor(network,omega,"i(V2)","A"), 0, 0)


def bridged_pair():
    # Equal series drives leave the bridge idle. For each arm the
    # supernode equation is D*pf + g*(pf-nf) = -Y. Add an independent
    # load to both inputs or a transconductance to just the N arm.
    pair = """Vp po pf ac 1
Vn no nf ac 1
Rp po 0 1k
Rn no 0 1k
Cp po 0 1u
Cn no 0 1u
Gp po 0 pf 0 2m
Gn no 0 nf 0 2m
Rtail pf nf 500
"""
    g = 1/500
    # At 70 Hz the first solve gave exactly zero bridge current despite
    # a real perturbation below one ulp of gm. At 1 Hz it was 4.7% off.
    for hz, shunt, extra in ((1, 0, 0), (1, 1e-4, 0), (1, 0, 1e-4),
                             (1, 0, 1e-21), (70, 0, 1e-21)):
        y = 1e-3 + 1j*math.tau*hz*1e-6
        devices = pair
        if shunt:
            devices += "Rpd pf 0 10k\nRnd nf 0 10k\n"
        if extra:
            devices += f"Gextra no 0 nf 0 {extra}\n"
        d = y + .002 + shunt
        det = d*(d+2*g) + extra*(d+g)
        pf = -y*(d+2*g+extra)/det
        drop = -y*extra/det
        current = g*drop + shunt*pf
        for generic in (False, True):
            def read(probe, unit="V"):
                return phasor(devices, math.tau*hz, probe, unit, generic=generic)
            close("bridged output", read("v(po)"), 1+pf, 1e-13)
            close("bridged feedback", read("v(pf)"), pf, 1e-13)
            close("bridge drop", read("v(pf,nf)"), drop, 1e-13 if shunt else abs(drop)*1e-10)
            close("sense current", read("i(Vp)", "A"), current, abs(current)*1e-10)


def sensed_bridge():
    # One volt across two matched dividers. A tiny shunt at a shifts
    # the open-circuit voltage or drives the short-circuit ammeter.
    bridge = """Vin in 0 ac 1
R1 in a 1
R2 in b 1
R3 a 0 1
R4 b 0 1
Rload out 0 1k
"""
    for sensor in ("E1 out 0 a b 1", "B1 out 0 V=V(a,b)", "G1 0 out a b 1m",
                   "Vs a b 0\nF1 0 out Vs 1m", "Vs a b 0\nH1 out 0 Vs 1"):
        for g, cap in ((0, 0), (1e-16, 0), (1e-21, 0), (1e-21, 1e-6)):
            extra = f"R5 a 0 {1/g}\n" if g else ""
            if cap:
                extra += f"Ca a 0 {cap}\nCb b 0 {cap}\n"
            omega = math.tau*1e3
            y = 2+1j*omega*cap
            expected = -g/(2*y+g) if sensor.startswith("Vs") else -g/(y*(y+g))
            close(sensor, phasor(bridge+extra+sensor, omega), expected, 1e-9*abs(expected))


def weak_returns():
    # With at most 1e-12 A of bias the change in junction temperature
    # and electrothermal feedback is negligible here. Each leg sees
    # g = (I/2 + Is(T))/(kT/q) in series with one contact.
    k = 1.380649e-23 / 1.602176634e-19
    temp, nominal = 233.15, 300.15
    saturation = 1e-14 * (temp/nominal)**3 * math.exp(1.11/k*(1/nominal-1/temp))
    tests = [(0,1e-22,.209), (1e-17,1e-22,.209), (2e-16,1e-12,.209)]
    # The contact must first carry 0.5 pA in DC and then 0.5 fA in AC.
    tests += [(1e-12,1e-15,r) for r in (20e-6,2e-9,2e-13)]
    for bias, amplitude, resistance in tests:
        result = run(f"""Iload 0 bus DC {bias} AC {amplitude}
Vprobe bus sense 0
R1 sense a {resistance}
R2 b bus {resistance}
D1 a 0 cold
D2 b 0 cold
.model cold d is=1e-14 rth=325 cth=1u
.temp -40
.ac freq=1k
.measure bus v(bus) real
.measure drop v(bus,a) real
.measure sense i(Vprobe) real""")
        expected = amplitude/2 * (resistance + k*temp/(bias/2+saturation))
        close("cold common voltage", value(result, "bus", "V"), expected, expected*1e-8)
        close("cold contact drop", value(result, "drop", "V"),
              resistance*amplitude/2, resistance*amplitude*1e-9)
        close("cold probe", value(result, "sense", "A"), amplitude/2, amplitude*1e-9)

    # Shift the return so the scalar retry must preserve the electrical
    # difference while leaving the private thermal rise independent.
    pair = """Vref ref 0 10
Iload ref bus DC 1p AC 1f
R1 bus a 20u
R2 bus b 20u
D1 a ref cold
D2 b ref cold
.model cold d is=1e-14 rth=325 cth=1u
.temp -40"""
    shifted = phasor(pair,math.tau*1e3,"v(bus,ref)")
    expected = .5e-15 * (20e-6 + k*temp/(.5e-12+saturation))
    close("raised thermal return",shifted,expected,expected*1e-8)

    # A reference source terminates the weak return. A unilateral readout
    # must see the same impedance as the uninstrumented input.
    sensor = """R1 bus p 1m
R2 p rail 100G
Vref rail 0 0
C1 p 0 1p
Gbuf 0 out bus 0 1m
Rload out 0 1k"""
    z = .001 + 1/(1e-11 + 1j*math.tau*1e-12)
    for a in (1e-22, 1e-15, 1e-10, 1.):
        response = phasor(f"Iload 0 bus AC {a}\n{sensor}",math.tau)
        close("sensor impedance", response/a, z, abs(z)*1e-11)
    # An additional 1 Ohm return can make the full resistive component
    # look well grounded while the local contact remains ill conditioned.
    split = sensor.replace("Vref rail 0 0", "Rref rail 0 1").replace("p 1m", "p 1u")
    expected = 1e-6 + 1/(1/(1e11+1) + 1j*math.tau*1e-12)
    close("split return", phasor(f"Iload 0 bus AC 1f\n{split}",math.tau)/1e-15,
          expected, abs(expected)*1e-11)
    result = run(f"""Iload 0 bus tone(1f 1f 1 0)
{sensor}
.hb freq=1 harmonics=1
.measure dc v(out) real
.measure re v(out) real k=1
.measure im v(out) imag k=1""", method="hb-linear")
    close("sensor DC", value(result,"dc","V"), (1e11+.001)*1e-15, 1e-15)
    close("sensor tone", complex(value(result,"re","V"),value(result,"im","V")),
          z*1e-15, 1e-15)

    # A coupling capacitor can erase the return even with no series R.
    # Keep the tiny coupling drop. An actual floating pair stays singular.
    floating = "I1 0 bus AC 1e-22\nC1 bus p 10u\n"
    queries = ".ac freq=1\n.measure vr v(p) real\n.measure vi v(p) imag\n.measure drop v(bus,p) imag"
    for shunt, g in (("",0.), ("R1 p 0 1e20",1e-20)):
        result = run(f"{floating}C2 p 0 1e-21\n{shunt}\n{queries}")
        expected = 1e-22 / (g+1j*math.tau*1e-21)
        close("capacitive return", complex(value(result,"vr","V"), value(result,"vi","V")),
              expected, abs(expected)*1e-12)
        close("coupling drop", value(result,"drop","V"), -1e-22/(math.tau*1e-5), 1e-30)
    proc = subprocess.run([MIRCH, "-"], text=True, capture_output=True, input=floating+queries+"\n")
    if not proc.returncode or json.loads(proc.stdout).get("error", {}).get("code") != "E_SINGULAR":
        raise AssertionError(f"floating capacitor accepted: {proc.stdout}")

    # The solve and the check must both see a small net drive between
    # opposing large independent sources.
    drive = "I1 0 out AC 1\nI2 0 out AC 1e-22\nI3 out 0 AC 1\nR1 out 0 1"
    close("net source", phasor(drive,1), 1e-22, 1e-35)
    # A controlled device senses a voltage much smaller than an ulp of
    # either input terminal, with neither pin at the output potential.
    tiny = """Vin in 0 AC 1
R1 in mid 1e-30
R2 mid 0 1
G1 0 out in mid 1
R3 out 0 1"""
    close("remote contact", phasor(tiny,1), 1e-30, 1e-43)


def resonance():
    # Include the Q=10000 case in docs/research/periodic.md. At resonance
    # its tiny resistive drop is recovered beside 10000 V reactive voltages.
    for resistance in (10, 0.01):
        devices = f"""V1 in 0 0 ac 1
L1 in mid 1u
C1 mid out 100p
R1 out 0 {resistance}"""
        for omega in (1e8, 2e8):
            expected = resistance / (resistance + 1j * (omega * 1e-6 - 1 / (omega * 1e-10)))
            close(f"RLC R={resistance}, omega={omega}", phasor(devices, omega), expected, 1e-9)


def controlled():
    # Two-pole amplifier from docs/research/analog.md, with a gain-2
    # output monitor. Flip from open to closed loop via the G1 input pin.
    for feedback in (False, True):
        devices = f"""V1 in 0 0 ac 1
G1 0 x in {'y' if feedback else '0'} 100u
R1 x 0 10Meg
C1 x 0 100p
G2 0 y x 0 1m
R2 y 0 100k
C2 y 0 100f
E1 out 0 y 0 2"""
        for omega in (math.tau * 0.1, 1e8):
            denom = (1 + 1j * omega * 1e-3) * (1 + 1j * omega * 1e-8)
            expected = 2e5 / (denom + (1e5 if feedback else 0))
            close(f"feedback={feedback}, omega={omega}", phasor(devices, omega),
                  expected, abs(expected) * 1e-10)


def currents():
    # Two simultaneous, opposed excitations give a net 1 mA injection.
    devices = """Iin 0 out 0 ac 2m
Iout out 0 0 ac 1m
C1 out 0 1n"""
    close("current drive", phasor(devices, 1e6), -1j, 1e-12)
    results = run("""V1 in 0 0 ac 1
R1 in out 1k
.ac freq=1
.measure missing v(out,out) phase
.measure good v(out) mag""", incomplete=True)
    missing = results["missing"]
    if missing["status"] != "undefined_phase" or "value" in missing:
        raise AssertionError(f"undefined phase at zero magnitude, got {missing}")
    close("retained voltage", value(results, "good", "V"), 1, 1e-12)


def biased_stage():
    # Check the common-source stage against independent centered differences
    # at two steps, then test the complex charge contribution at high frequency.
    stage = """Vdd vdd 0 1.8
R1 vdd out 2k
M1 out in 0 0 nmod w=4u l=1u
.model nmod nmos (level=1 kp=200u vto=0.45 lambda=0.1 cgd=1p)"""
    def dc(v):
        return value(run(f"{stage}\nV1 in 0 {v}\n.op\n.measure bias v(out)"), "bias", "V")

    driven = f"{stage}\nV1 in 0 0.95 ac 1"
    gain = phasor(driven, 1)
    for h in (1e-3, 5e-4):
        slope = (dc(0.95 + h) - dc(0.95 - h)) / (2*h)
        close(f"biased MOS DC slope h={h}", gain, slope, 2e-6)
    omega = 5e8
    beta = 4 * 200e-6
    gm = beta * 0.5 * (1 + 0.1 * dc(0.95))
    gds = 0.5 * beta * 0.5**2 * 0.1
    yc = 1j * omega * 1e-12
    close("Miller capacitor", phasor(driven, omega), (yc - gm) / (5e-4 + gds + yc), 1e-7)


def ladder():
    # An independent sequence of impedance dividers also exercises sparse LU.
    devices = ["V1 n0 0 0 ac 1"]
    count = 256
    for k in range(1, count + 1):
        devices += [f"R{k} n{k-1} n{k} 1k", f"C{k} n{k} 0 1p"]
    omega = 2e4
    downstream, expected = 0, 1
    for _ in range(count):
        shunt = downstream + 1j * omega * 1e-12
        ratio = 1 / (1 + 1000 * shunt)
        downstream = shunt * ratio
        expected *= ratio
    for generic in (False, True):
        response = phasor("\n".join(devices), omega, f"v(n{count})",
                          generic=generic, method="ac" if generic else "ac-tree")
        close(f"RC ladder generic={generic}", response, expected, 1e-9)


def branched_tree():
    # Reversed source, mixed edge types, shuffled devices and a cyclic edit.
    devices = ["Vin 0 n0 0 ac 1"]
    for k in range(1, 64):
        parent = (k-1) // 2
        edge, size = ("R", "100") if k % 3 else ("C", "3p")
        devices += [f"{edge}{k} n{k} n{parent} {size}", f"Rs{k} 0 n{k} 10k"]
    random.Random(708).shuffle(devices)
    queries = """.ac freq=200Meg
.measure ir i(Vin) real
.measure ii i(Vin) imag
.measure re v(n37,n22) real
.measure im v(n37,n22) imag"""
    for edit in ("", "Cextra n22 n37 2p"):
        deck = "\n".join(devices + [edit, queries])
        baseline = run(deck, generic=True, method="ac")
        actual = run(deck, method="ac-mesh" if edit else "ac-tree")
        for key, unit in (("ir", "A"), ("ii", "A"), ("re", "V"), ("im", "V")):
            close(f"tree {edit} {key}", value(actual, key, unit),
                  value(baseline, key, unit), 1e-11)



def mesh():
    # Two paths share 1 A equally. Individual contacts and a nonadjacent
    # probe all have finite drops far below the resolution of either node.
    result = run("""Vsrc 0 a ac -1
R1 a b 1e-20
R2 b c 1e-20
R3 c d 1e-20
R4 d e 1e-20
R5 a e 4e-20
R6 e 0 1
.ac freq=1
.measure first v(a,b) real
.measure pair v(a,c) real
.measure drop v(d,b) real
.measure flow i(Vsrc) real""", method="ac-mesh")
    close("first contact", value(result, "first", "V"), 5e-21, 1e-34)
    close("two contacts", value(result, "pair", "V"), 1e-20, 1e-34)
    close("reversed pair", value(result, "drop", "V"), -1e-20, 1e-34)
    close("contact flow", value(result, "flow", "A"), 1, 1e-14)

    # Opposing 1 A branches leave only the leakage into a parallel resistor.
    biased = """V1 a 0 ac 1
V2 b 0 ac 2
Rtiny a 0 1e20
R1 a 0 1
R2 b a 1"""
    close("source leakage", phasor(biased, 1, "i(V1)", "A", method="ac-mesh"),
          -1e-20, 1e-34)

    # Grounded injection into a balanced bridge with a reversed ammeter.
    for a, b, sign in (("0", "x", 1), ("x", "0", -1)):
        bridge = f"""I1 {a} {b} ac 1
R1 x b 1
R2 x a 1
R3 b c 1
R4 a c 1
R5 a b 2
C1 x 0 1m
V1 0 c ac 0"""
        close("bridge current", phasor(bridge, 1000, "i(V1)", "A", method="ac-mesh"),
              -sign/(1+1j), 1e-14)

    # Too many live neighbors for one star. Their average is exact.
    hub = "\n".join(f"V{i} n{i} 0 ac {int(i == 0)}\nR{i} out n{i} 1"
                    for i in range(129))
    close("wide star", phasor(hub, 1, method="ac"), 1/129, 1e-13)


def mesh_sweep():
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from bench.ac import bus

    # Unordered frequencies, a wiring change, then an exact undo.
    sections, lanes = 13, 5
    f = [2e6, 7e3, 125e6, 2e6]
    probes = ("v(t0_13)", "v(t4_13)", "i(V0)", "i(V4)")
    queries = "\n".join(f".measure p{i}{part} {p} {part}" for i, p in enumerate(probes)
                        for part in ("real", "imag"))
    with tempfile.TemporaryDirectory() as tmp:
        requests, expected = [], []
        for j, bridge in enumerate((False, True, False)):
            path = Path(tmp) / f"bus{j}.cir"
            path.write_text(bus.circuit(sections, lanes, bridge) + ".ac freq=10\n" + queries + "\n")
            for k, hz in enumerate(f):
                requests.append(f"{len(requests)} {'-' if k else path} ac.freq={hz}\n")
                expected.append(bus.modes(sections, lanes, hz, bridge))
        raw = subprocess.check_output([MIRCH, "--stream", "--reuse"], text=True,
                                      input="".join(requests), timeout=10)
    rows = []
    for k, (line, truth) in enumerate(zip(raw.splitlines(), expected, strict=True)):
        row = json.loads(line)
        if row["case"] != str(k) or row["status"] != "ok" or row["stats"]["method"] != "ac-mesh":
            raise AssertionError(row)
        rows.append(row["results"])
        for i, ref in enumerate(truth):
            z = complex(*(value(rows[-1], f"p{i}{p}", "V" if i < 2 else "A")
                          for p in ("real", "imag")))
            close(f"bus point {k} {probes[i]}", z, ref, 1e-12 if i < 2 else 1e-14)
    if rows[:4] != rows[8:] or rows[0] != rows[3] or rows[0] == rows[4]:
        raise AssertionError("bus sweep did not reflect and undo its edits")

    # A single asymmetric chord breaks the modal decomposition. Compare
    # both full complex solves at a nonadjacent differential output.
    changed = bus.circuit(sections, lanes, False) + "Rextra t1_2 t4_8 200"
    probe = "v(t2_3,t3_10)"
    close("chord", phasor(changed, 1e7, probe, method="ac-mesh"),
          phasor(changed, 1e7, probe, generic=True), 1e-12)


def transmission():
    # Matched 50-ohm source. The load reflects once, then the source absorbs.
    # Include quarter-, half-, and full-wave cases, reversed receiving pins
    # and a DC component, forcing the separate bias equations.
    for load in (25, 50, 100):
        for freq in (1e6, 250e6, 500e6, 1e9):
            reverse = load == 25
            deck = f"""Vin src 0 1 ac 1
Rs src in 50
T1 in 0 {'0 out' if reverse else 'out 0'} z0=50 td=1n
Rl out 0 {load}"""
            omega = math.tau * freq
            expected = load / (50 + load) * cmath.exp(-1j * omega * 1e-9)
            actual = phasor(deck, omega, method="ac-line")
            close(f"line R={load}, f={freq}", actual, -expected if reverse else expected, 1e-12)


def compact():
    # Independent closed form over the two unedited runs. These inputs also
    # exercise a pair of adjacent probes and typed indexed batch overrides.
    path = Path(__file__).with_name("trillion.cir").resolve()
    n = 10**12
    h = 2 * cmath.asinh(cmath.sqrt(1j)/(2*n))

    def uniform(k, v, i):
        a = cmath.cosh(k*h)
        b = cmath.sinh(k*h)/cmath.sinh(h)
        d = 0.5j*b/n**2
        return ((a+d)*v + 1e-9*b*i, 1e-15j*b*v + (a-d)*i)

    restore = " ".join(f"bus[{k}].r=1n bus[{k}].c=1e-21" for k in (n//2, n//2+1))
    cases = [("edited", ""), ("plain", restore), ("again", "")]
    proc = subprocess.run([MIRCH, "--batch"], check=True, text=True, capture_output=True,
                          input="".join(f"{name} {path} {overrides}\n" for name, overrides in cases))
    for (name, overrides), line in zip(cases, proc.stdout.splitlines(), strict=True):
        response = json.loads(line)
        if (response["case"] != name or response["status"] != "ok" or
                response["stats"]["method"] != "ac-cascade-tree"):
            raise AssertionError(response)
        result = response["results"]
        v, i = uniform(n//2-1, 1, 0)
        vn = v
        for r, c in ([(1e-9, 1e-21)]*2 if overrides else [(10, 1e-11), (100, 2e-10)]):
            vm = v
            i += 1j*1e6*c*v
            v += r*i
        source, current = uniform(n//2-1, v, i)
        for probe, voltage in (("mid", vm), ("next", vn), ("far", 1)):
            close(f"{name} {probe}", value(result, probe, "V"), abs(voltage/source), 1e-12)
        close(name + " phase", value(result, "phase", "deg"), math.degrees(cmath.phase(1/source)), 1e-10)
        close(name + " current", complex(value(result, "ir", "A"), value(result, "ii", "A")),
              -current/source, 1e-14)


def loaded_taps():
    # Compare against ordinary R,C devices, including a tap load, a return
    # bridge between taps, an externally driven endpoint and a biased diode.
    compact = """.param n=17
.tap bus 11 n11
.edit bus 8 r=90
.cascade bus n0 n17 sections={n} r=20 c=8p
.tap bus 3 n3
.edit bus 17 c=100p
.edit bus 1 c=2p r=30"""
    flat = []
    for k in range(1, 18):
        r = {1: 30, 8: 90}.get(k, 20)
        c = {1: 2, 17: 100}.get(k, 8)
        flat += [f"R{k} n{k-1} n{k} {r}", f"C{k} n{k} 0 {c}p"]
    ordinary = """Vin in 0 0.8 ac 1
Rs in n0 35
Rtap n3 0 2k
Ctap n11 0 10p
Rbridge n3 n11 200
Rout n17 0 800
Iback 0 n17 0 ac 2m
.model dm d (is=1e-14)
Dload n17 0 dm"""
    for freq in (0.01, 1e6, 1e8):
        probes = ("i(Vin)", "v(n3,n11)", "v(n17)")
        query = f".ac freq={freq}\n" + "\n".join(
            f".measure q{k}{mode} {probe} {mode}"
            for k, probe in enumerate(probes) for mode in ("real", "imag"))
        full = run("\n".join([ordinary, *flat, query]), generic=True)
        reduced = run("\n".join([ordinary, compact, query]), method="ac-cascade")
        for name, x in full.items():
            close(f"{freq} Hz loaded tap {name}", value(reduced, name, x["unit"]),
                  x["value"], 2e-9 if x["unit"] == "V" else 2e-11)


def dense_taps():
    # Every tap has an actual load. Numbering all voltages before all
    # segment currents caused quadratic work in the initial LU approach.
    n = 128
    deck = ["Vin in 0 ac 1", "Rsrc in n0 50",
            f".cascade bus n0 n{n} sections={n} r=10 c=1p"]
    for k in range(1, n):
        deck += [f".tap bus {k} n{k}", f"Rs{k} n{k} 0 10Meg"]
    deck += [f"Cout n{n} 0 2p", ".ac freq=1Meg",
             f".measure fv v(n{n}) imag", ".measure si i(Vin) real"]
    v, i = 1, 2e-12j*math.tau*1e6
    for k in range(n, 0, -1):
        i += v * (1e-12j*math.tau*1e6 + (1e-7 if k < n else 0))
        v += 10*i
    vin = v + 50*i
    for generic in (False, True):
        result = run("\n".join(deck), generic=generic,
                     method="ac-cascade" if generic else "ac-cascade-tree")
        close("dense tap far voltage", value(result, "fv", "V"), (1/vin).imag, 1e-12)
        close("dense tap source current", value(result, "si", "A"), (-i/vin).real, 1e-14)


def floating_drives():
    # The first island has a balanced pair of external current drives.
    # The second has only a local drive. No voltage relates the two.
    deck = """R1 a b 50
I1 0 a ac 1
I2 b 0 ac 1
I3 y x ac .01
R2 x y 10
.ac freq=1k
.measure first v(a,b) real
.measure second v(x,y) real
.measure cross v(x,b) mag
.measure ground v(0,a) real"""
    result = run(deck, incomplete=True, method="ac-floating")
    close("floating first",value(result,"first","V"),50,1e-12)
    close("floating second",value(result,"second","V"),.1,1e-12)
    for name in ("cross","ground"):
        if result[name] != {"unit":"V","status":"undefined_reference"}:
            raise AssertionError(result)
    # The low part of -1 + 0.1 at a needs the main solve to balance.
    rounded = """R1 a b 50
R2 b c 25
R3 c a 100
I1 a b ac 1
I2 c a ac .1
.ac freq=1k
.measure drop v(a,b) real"""
    close("combined return",value(run(rounded),"drop","V"),-230/7,1e-12)
    # Even a drive lost to ordinary summation is inconsistent with KCL.
    bad = deck.replace("I2 b", "Iextra 0 a ac 1e-30\nI2 b")
    p = subprocess.run([MIRCH, "-"], input=bad, text=True, capture_output=True, timeout=10)
    error = json.loads(p.stdout).get("error",{})
    if not p.returncode or error.get("code") != "E_SINGULAR" or "balance" not in error["message"]:
        raise AssertionError(p.stdout)


def nonunique_bias():
    def request(deck, command="run", *args, error=None):
        proc = subprocess.run([MIRCH, command, "-", "--json", *args], input=deck,
                              capture_output=True, text=True, timeout=10)
        data = json.loads(proc.stdout)
        if error:
            assert proc.returncode and data["error"]["code"] == error, (deck, data)
        else:
            assert not proc.returncode and data.get("status", data.get("solve")) == "ok", (deck, data)
        return data

    # The DC circulating current is free. Its phasor is fixed by jωL.
    winding = """V1 p 0 0 ac 1
L1 p 0 1u
Rref ref 0 1k
Vref ref 0 1u
"""
    probe = ".ac freq=10Meg\n.measure current i(L1) imag\n"
    for dc in ("0", "1u"):
        deck = winding.replace("ref 0 1u", "ref 0 " + dc) + probe
        row = request(deck)
        close("winding current", value(row["results"], "current", "A"), -1/(10*math.tau), 1e-16)
        assert row["stability"]["reason"] == "zero_mode", row
    mi = """net p, ref
Vref = V(ref, 0, 1uV)
V1 = V(p, 0, 0V, ac=1V)
L1 = L(p, 0, 1uH)
tone = ac(freq=10MHz)
current = imag(tone.i(L1))
"""
    row = request(mi, "run", "--mi")
    close("MI winding current", value(row["results"], "current", "A"), -1/(10*math.tau), 1e-16)
    request(mi, "sensitivity", "--mi", "--wrt", "V1.value", error="E_SINGULAR")
    request(winding + ".op\n.measure current i(L1)\n", error="E_SINGULAR")
    request(winding.replace("0 ac", "1u ac") + probe, error="E_CONFLICT")
    request(winding + "Vdup p 0 0 ac 1\n" + probe, error="E_SINGULAR")

    # Equal offsets across a winding cancel. An extra 10^-30 V still
    # precludes equilibrium, even when rounded node voltages coincide.
    loop = "V1 p 0 1 ac 1\nV2 n 0 1\nL1 p n 1u\n"
    row = request(loop + probe, "run", "--generic")
    close("balanced loop", value(row["results"], "current", "A"), -1/(10*math.tau), 1e-16)
    request(loop.replace("p n", "p a") + "V3 a n 1e-30\n" + probe, error="E_CONFLICT")

    # Two equal capacitors divide the AC voltage even though their
    # midpoint charge is unspecified. A net DC current would ramp it.
    divider = """V1 x 0 1 ac 1
C1 p x 1n
C2 p 0 1n
R1 x 0 1k
.ac freq=10Meg
.measure mid v(p) mag
"""
    balanced = "Ia 0 p 1\nIb p 0 1\n"
    close("divider", value(request(balanced+divider)["results"], "mid", "V"), .5, 1e-15)
    request("Ic 0 p 1e-30\n"+balanced+divider, error="E_SINGULAR")
    request(divider.replace("C2 p 0 1n", "C2 p 0 Q={1e-9*(x+x^3)}"), error="E_SINGULAR")
    gradient = request(divider, "sensitivity")["results"]["mid"]["derivatives"]
    close("divider slope", gradient["C1.c"]*1e-9, .25, 1e-15)
    point = request(divider, "noise", "--input", "V1")["results"]["mid"]["points"][0]
    close("noise gain", point["gain_real"], .5, 1e-15)
    film = "R1 x 0 film w=1u l=1u\n.model film R (rsh=1k kf=1e-30 af=2)"
    request(divider.replace("R1 x 0 1k", film), "noise", "--input", "V1", error="E_SINGULAR")
    wave = request(divider.replace(" ac 1", ""), "ports", "--port", "p,0,50")
    y = 1j*math.tau*1e7*2e-9*50
    close("port reflection", complex(*wave["points"][0]["s"][0][0]), (1-y)/(1+y), 1e-14)

    # At AC the dangling capacitor draws no current. The return ratio
    # is -2g/(2g + 2g) for equal shunts and cross conductance g.
    feedback = """Vref ref 0 1
Vloop p r 0
R1 p 0 1k
R2 r 0 1k
R3 p r 1k
C1 p q 1n
.ac freq=10Meg
"""
    loop = request(feedback, "stb", "--probe", "Vloop")
    assert loop["dc_status"] == "E_SINGULAR" and loop["dc_return_ratio"] is None, loop
    close("AC return ratio", loop["points"][0]["real"], -.5, 1e-15)


def invalid_compact():
    base = "V1 a 0 ac 1\n.cascade bus a b sections=17 r=1k c=1p\n"
    for extra in (".tap bus 17 b", ".edit bus 18 c=1", ".edit bus 3 r=0", ".tap unknown 1 n",
                  ".tap bus 2 n\n.tap bus 2 m", ".edit bus 1 c=1p\n.edit bus 1 r=1"):
        proc = subprocess.run([MIRCH, "-"], input=base + extra + "\n.ac freq=1e6\n",
                              text=True, capture_output=True)
        if not proc.returncode or json.loads(proc.stdout).get("status") != "invalid":
            raise AssertionError(f"accepted {extra}: {proc.stdout}")
    proc = subprocess.run([MIRCH, "-"], text=True, capture_output=True,
                          input=base.replace("17", "1000000000000") + ".ac freq=1e9\n")
    if not proc.returncode or json.loads(proc.stdout).get("error", {}).get("code") != "E_AC_RANGE":
        raise AssertionError(f"silent transmission underflow: {proc.stdout}")


if __name__ == "__main__":
    try:
        corner()
        nulls()
        opposing_conductances()
        parallel_drives()
        near_short()
        reciprocal_returns()
        ideal_bridges()
        bridged_pair()
        sensed_bridge()
        weak_returns()
        resonance()
        controlled()
        currents()
        biased_stage()
        ladder()
        branched_tree()
        mesh()
        mesh_sweep()
        transmission()
        compact()
        loaded_taps()
        dense_taps()
        floating_drives()
        nonunique_bias()
        invalid_compact()
    except Exception:
        print(f"Replay with python3 tests/ac/check.py {MIRCH}", file=sys.stderr)
        raise
