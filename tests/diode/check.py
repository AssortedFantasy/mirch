"""Compare a temperature sweep with an analytic clamp and optionally ngspice-47."""
import argparse
import cmath
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
CHECKED = HERE / "clamp.mi"
CARD = ".model junction d (is=10f n=1.2 eg=1.09 xti=2.8 tnom=25)"
BASE = f"""I1 0 pad 1m ac 1m
D1 pad 0 junction
{CARD}
"""
JOBS = {
    "bias": ".op\n.measure drop v(pad)",
    "response": ".ac freq=3G\n.measure re v(pad) real\n.measure im v(pad) imag",
    "charge": """.tran to=1.2n init=given maxstep=0.25p rtol=1e-8 atol=1e-10
.measure middle v(pad) at=750p
.measure late v(pad) at=1.2n""",
}
KQ = 1.380649e-23 / 1.602176634e-19


def expected(temp, saturation=1e-14, n=1.2, eg=1.09, xti=2.8, tn=298.15, kq=KQ):
    # Integrating C*dV/dt = I - IS*(exp(V/a)-1) from V(0)=0 gives
    # a linear first-order equation for exp(-V/a), with a = n*kT/q.
    t = temp + 273.15
    sat = saturation * (t/tn)**(xti/n) * cmath.exp(eg/(n*kq)*(1/tn-1/t))
    scale = n*kq*t
    total = .001+sat
    drop = scale*cmath.log(total/sat)
    ac = .001 / (total/scale + 2j*math.pi*3e9*1e-12)

    def sample(seconds):
        return scale * cmath.log(total / (sat + .001*cmath.exp(-total*seconds/(scale*1e-12))))

    return dict(drop=drop, re=ac.real, im=ac.imag, middle=sample(750e-12), late=sample(1.2e-9))


def run(*args, text=None, error=None):
    p = subprocess.run([opt.mirch, *args], text=True, input=text, capture_output=True, timeout=10)
    result = json.loads(p.stdout)
    if error:
        assert p.returncode and result["error"]["code"] == error, (args, text, result)
    elif p.returncode:
        raise AssertionError((args, text, result, p.stderr))
    return result


def compare(temp, name, actual, target, *, atol=0, rtol=1e-10):
    if not math.isclose(actual, target.real, abs_tol=atol, rel_tol=rtol):
        raise AssertionError(f"{temp} C, {name} got {actual:.17g}, expected {target.real:.17g}")


def sweep(temp):
    values = {}
    exact = expected(temp)
    for job, analysis in JOBS.items():
        source = f"{BASE}C1 pad 0 1p\n.temp {temp}\n{analysis}\n"
        native = run("-", text=source)["results"]
        args = ["--experiment", job, CHECKED, f"{analysis[1:].split()[0]}.temperature={temp+273.15:.2f}K"]
        checked = run(*args)["results"]
        assert native == checked, (temp, job, native, checked)
        for key, row in checked.items():
            assert row["unit"] == "V" and row["status"] == "ok", row
            values[key] = row["value"]
            compare(temp, key, values[key], exact[key], atol=5e-9 if job == "charge" else 0)
        if job == "response":
            continue
        # Complex-step derivatives of the closed form, including the
        # reference temperature but holding the operating control fixed.
        for field, k, base in [("ideality", "n", 1.2), ("is", "saturation", 1e-14),
                                ("xti", "xti", 2.8), ("tnom", "tn", 298.15), ("eg", "eg", 1.09)]:
            name = "clamp."+field
            grad = run("sensitivity", "--json", "--wrt", name, *args)
            assert grad["parameters"] == {name: base}, grad
            step = base*1e-18
            oracle = expected(temp, **{k: base+step*1j})
            for key, row in grad["results"].items():
                slope = row["derivatives"][name]
                compare(temp, name+" "+key, slope*base, oracle[key].imag/step*base,
                        rtol=2e-5 if job == "charge" else 1e-10, atol=3e-10)
    return values


def replay():
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder)/"clamp.mi"
        (path.parent/"models.lib").write_text(CARD+"\n")
        path.write_text('models cards from "models.lib"\n' +
                        re.sub(r"clamp = .*", "clamp = D(pad, 0, model=cards.junction)", CHECKED.read_text()))
        edits = ["", "op.temperature=233.15K", "op.temperature=1K", "point.temperature=398.15K", ""]
        commands = "".join(f'case{i} "{path if i == 0 else "-"}" {s}\n' for i,s in enumerate(edits))
        p = subprocess.run([opt.mirch, "--stream", "--reuse", "--experiment", "bias"],
                           input=commands, capture_output=True, text=True, timeout=10)
        assert p.returncode == 1, (p.stdout, p.stderr)
        for i,(row,temp) in enumerate(zip(map(json.loads,p.stdout.splitlines()), [27,-40,None,125,27], strict=True)):
            assert row["case"] == f"case{i}", row
            if temp is None:
                assert row["error"]["code"] == "E_RANGE" and row["solve"] == "not_run", row
            else:
                compare(temp, "replay", row["results"]["drop"]["value"], expected(temp)["drop"])


def subnormal_return():
    # A weak return and C/h force a change of voltage coordinates.
    # The diode has reached -Is to working precision, but its derivative
    # is still nonzero. One time step drives less than half a current ulp
    # at the origin. KCL still fixes the full reference and load drops.
    deck = """Vdrive supply 0 PWL(0 18.6 1n 18.602)
Drev top supply dmod
L1 top out 1m
Rload out neg 100
C1 out neg 1u
Rref neg 0 1Meg
.model dmod d is=1p n=1 rs=0.05
.tran to=1n maxstep=50p rtol=1e-6
.meas id i(Drev) at=1n
.meas vout v(out,neg) at=1n
.meas vref v(neg) at=1n
"""
    for method in ("sdirk2", "bdf", "trap"):
        row = run("run", "-", "--json", "tran.method="+method, text=deck)
        for key, value in {"id": -1e-12, "vout": 1e-10, "vref": 1e-6}.items():
            compare(27, key, row["results"][key]["value"], value, rtol=1e-8)
        assert row["stats"]["underflow_rows"] > 0, row
        assert row["stats"]["worst_backward_error"] == 1, row


def cold_return():
    # Through a cold diode, even 10 zA gives a readily measurable bias.
    # The thermal rise at these drives is below one ulp of ambient.
    t = 233.15
    vt = KQ*t
    sat = 1e-14 * (t/300.15)**3 * math.exp(1.11/KQ*(1/300.15 - 1/t))
    for thermal in ("", " rth=325 cth=1u"):
        for count in (1, 20):  # exercise both dense and sparse elimination
            wire = "".join(f"R{k} n{k} n{k+1} .209\n" for k in range(count))
            for amps in (0., 1e-25, -1e-20, 1e-20, 1e-17):
                deck = f"""Iload 0 bus {amps}
Vprobe bus n0 0
{wire}D1 n{count} 0 cold
.model cold d (is=1e-14{thermal})
.temp -40
.op
.measure drop v(bus)
.measure i i(Vprobe)
"""
                out = run("-", text=deck)["results"]
                voltage = vt*math.log1p(amps/sat) + amps*count*.209
                compare(-40, "cold drop", out["drop"]["value"], voltage, atol=1e-12)
                compare(-40, "probe", out["i"]["value"], amps)

    # A thermal return alone cannot set the circuit's absolute potential.
    bare = """Iload 0 bus 0
R1 bus a .209
D1 a 0 cold
.model cold d is=1e-14 rth=325 cth=1u
.temp -40
.op
.measure v v(bus)
"""
    compare(-40, "off", run("-", text=bare)["results"]["v"]["value"], 0)
    run("-", text=bare.replace("D1 a 0", "D1 a bus"), error="E_SINGULAR")
    # At this temperature even the diode's zero-bias derivative underflows.
    run("-", text=bare.replace("-40", "-272"), error="E_SINGULAR")

    # Conversely the wire itself can be the weaker path. The receiving
    # node is tiny, so reconstructing it as a difference loses precision.
    weak_wire = """I1 0 a 1u
R1 a b 1e18
D1 a 0 d
D2 b 0 d
.model d d is=1n
.op
.measure v v(b)
"""
    va = KQ*300.15*math.log1p(1e-6/1e-9)
    # Ignoring b and the wire current in the drive changes Vb by <1e-10 relative.
    vb = KQ*300.15*math.log1p(va/1e18/1e-9)
    compare(27, "remote", run("-", text=weak_wire)["results"]["v"]["value"], vb)

    # Equal contacts split a current ramp in half by symmetry. The first
    # stage starts at the cold zero-current tangent. Both junctions heat.
    pair = """Iload 0 bus pwl(0 0 1u .65)
V1 bus p 0
V2 bus q 0
R1 p a .209
R2 q b .209
D1 a 0 cold
D2 b 0 cold
.model cold d is=1e-14 rth=325 cth=1u
.temp -40
.tran to=1u maxstep=50n rtol=1e-5 atol=1e-8
.measure i1 i(V1) at=1u
.measure i2 i(V2) at=1u
.measure d1 v(@D1[dt]) at=1u
.measure d2 v(@D2[dt]) at=1u
.measure trip i(V1) rise=1 level=.2
"""
    out = run("-", text=pair)["results"]
    for name in ("i1", "i2"):
        compare(-40, name, out[name]["value"], .325)
    compare(-40, "trip", out["trip"]["value"], 1e-6*.2/.325)
    assert 0 < out["d1"]["value"] < .325
    compare(-40, "rise", out["d2"]["value"], out["d1"]["value"])


def high_side():
    # Reverse leakage drives a series drop below one binary64 ulp at
    # -1024 V. The refined stamp must keep the temperature adjustment.
    deck = """V1 in 0 -1024
R1 in b 2
D1 b 0 junction
.model junction d (is=3.45f eg=0 xti=2 tnom=25)
.temp 125
.op
.measure drop v(b,in)
.measure supply i(V1)
"""
    result = run("-", text=deck)
    sat = 3.45e-15*(398.15/298.15)**2
    compare(125, "reverse drop", result["results"]["drop"]["value"], 2*sat, atol=2**-55)
    compare(125, "supply", result["results"]["supply"]["value"], sat, atol=2**-55)


def array_edit():
    bank = """net p
pin = V(p, 0, 0.4V)
clamp[4] = D(p, 0, is=1pA, ideality=2, tnom=298.15K)
point = op(temperature=398.15K)
current = point.i(pin)
"""
    info = run("--inspect", "--mi", "-", "clamp[1].tnom=273.15K", text=bank)
    assert [d["tnom"] for d in info["devices"] if d["type"] == "d"] == [25, 0, 25, 25]


def limits():
    source = BASE + ".op\n.measure drop v(pad)\n"
    device = run("--inspect", "-", text=source+".temp 125\n")["devices"][1]
    assert (device["is"],device["eg"],device["xti"],device["tnom"]) == (1e-14,1.09,2.8,25)
    compare(125, "nvt", device["nvt"], 1.2*KQ*398.15)
    compare(125, "I", device["is_at_temp"]*math.expm1(expected(125)["drop"].real/device["nvt"]), .001)
    for token, code in [("tnom=-273.15", "E_RANGE"), ("eg=-.1", "E_RANGE"),
                        ("tnom=-272", "E_RANGE"), ("xti=1e6 tnom=25", "E_RANGE"),
                        ("cjo=-1p", "E_RANGE"), ("cj0=1p cjo=1p", "E_DUPLICATE"),
                        ("tt=-1n", "E_RANGE"), ("bv=-2", "E_RANGE"), ("rs=-1", "E_RANGE"),
                        ("bv=5 ibv=1e-20", "E_RANGE"), ("ibv=1m", "E_MODEL"),
                        ("vj=0", "E_RANGE"), ("fc=1", "E_RANGE"), ("m=1", "E_RANGE"),
                        ("rth=1 tt=1n", "E_FIELD"), ("cth=1", "E_FIELD")]:
        run("-", text=source.replace(CARD, f".model junction d ({token})"), error=code)
    run("-", text=source+".model fet nmos\nM1 pad pad 0 0 fet\n.temp 75\n", error="E_MODEL")
    for edit, code in [("tnom=27C", "E_UNIT"), ("tnom=0K", "E_RANGE"),
                       ("eg=1A", "E_UNIT"), ("eg=-1V", "E_RANGE"), ("xti=1K", "E_UNIT")]:
        run(CHECKED, "--experiment", "bias", "clamp."+edit, error=code)
    # Large temperature multiplier above exp(709) but finite IS(T).
    edge = source.replace(CARD, ".model junction d (is=1e-300 eg=0 xti=1050)")
    d = run("--inspect", "-", text=edge+".temp 327.15\n")["devices"][1]
    compare(327.15, "scaled IS", d["is_at_temp"], math.ldexp(1e-300, 1050))
    # The bare model card uses the documented temperature coefficients.
    for temp in [-40,125]:
        default = source.replace(CARD, ".model junction d") + f".temp {temp}\n"
        drop = run("-", text=default)["results"]["drop"]["value"]
        compare(temp, "default drop", drop, expected(temp,n=1,eg=1.11,xti=3,tn=300.15)["drop"])


def breakdown():
    # Pin the internal junction precisely to -BV with its specified IBV.
    # Series drop and contact temperature scaling belong outside this law.
    deck = """I1 pad 0 1m
D1 pad 0 z
.model z d bv=5.1 ibv=1m rs=10 trs=1m tcv=2m cjo=20p tt=2n
.temp 77
.op
.measure drop v(pad)
.measure junction v(@D1[vj])
.measure amps i(D1)
"""
    response = run("sensitivity", "--json", "-", text=deck)["results"]
    compare(77, "terminal", response["drop"]["value"], -5.0105)
    compare(77, "junction", response["junction"]["value"], -5.)
    compare(77, "current", response["amps"]["value"], -.001)
    grad = response["drop"]["derivatives"]
    compare(77, "dV/dBV", grad["D1.bv"], -1.)
    compare(77, "dV/dRS", grad["D1.rs"], -.00105)
    # A 500 V clamp operates thousands of thermal voltages from zero.
    high = deck.replace("5.1","500").replace("pad 0 1m","pad 0 2m").replace(".temp 77",".temp 27")
    voltage = run("-", text=high)["results"]["drop"]["value"]
    compare(27, "500 V", voltage, -500.02-KQ*300.15*math.log(2))
    checked = """net pad
drive = I(pad, 0, 1mA)
clamp = D(pad, 0, bv=5.1V, ibv=1mA, rs=10Ohm, tt=2ns, cjo=20pF)
point = op()
drop = point.v(pad)
"""
    compare(27, "checked breakdown", run("--mi","-",text=checked)["results"]["drop"]["value"],-5.11)
    run("--mi", "-", text=checked.replace("2ns","2V"), error="E_UNIT")
    # Leakage exceeds IBV at the library default temperature but falls
    # below IBV in the actual cold experiment. Validate only after binding.
    cold = checked.replace("1mA","1nA").replace("bv=5.1V","is=1uA, bv=5.1V")
    run("--mi","-",text=cold,error="E_RANGE")
    cold = cold.replace("op()","op(temperature=233.15K)")
    compare(-40, "checked cold", run("--mi","-",text=cold)["results"]["drop"]["value"],-5.10000001)


def ngspice(temp):
    deck = f"""Diode clamp at {temp} C
{BASE}C1 pad 0 1p ic=0
.temp {temp}
.option reltol=1e-9 abstol=1e-18 gmin=1e-30 vntol=1e-12
.control
set numdgt=17
op
print v(pad)
ac lin 1 3e9 3e9
print v(pad)
tran .2p 1.2n 0 .2p uic
wrdata wave v(pad)
.endc
.end
"""
    with tempfile.TemporaryDirectory() as folder:
        (Path(folder)/"job.cir").write_text(deck)
        p = subprocess.run([opt.ngspice.resolve(), "-n", "-b", "job.cir"], cwd=folder,
                           capture_output=True, text=True, timeout=20, check=True)
        assert "error" not in p.stderr.lower() and "warning" not in p.stderr.lower(), p.stderr
        dc, ac = re.findall(r"^v\(pad\) = (.*)$",p.stdout,re.M)
        rows = (Path(folder)/"wave").read_text().splitlines()
        wave = [tuple(map(float, row.split())) for row in rows]
    mid = 750e-12
    (t0,v0),(t1,v1) = next((a,b) for a,b in zip(wave,wave[1:]) if a[0] <= mid <= b[0])
    assert math.isclose(wave[-1][0],1.2e-9), wave[-1]
    re_v, im_v = map(float, ac.split(","))
    return dict(drop=float(dc), re=re_v, im=im_v, middle=v0+(v1-v0)*(mid-t0)/(t1-t0), late=wave[-1][1])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("--ngspice", type=Path)
    parser.add_argument("--buck", action="store_true", help="exercise three converter switching cycles")
    parser.add_argument("--report", action="store_true")
    opt = parser.parse_args()
    import dynamics
    import layout
    layout.check(run)
    dynamics.check(run,opt.ngspice)
    if opt.buck:
        dynamics.buck_startup(run)
    limits()
    breakdown()
    array_edit()
    replay()
    high_side()
    cold_return()
    subnormal_return()
    for t in (-40, 25, 27, 85, 125):
        measured = sweep(t)
        result = dict(temperature=t, mirch=measured, analytic={k:v.real for k,v in expected(t).items()})
        if opt.ngspice:
            reference = result["ngspice"] = ngspice(t)
            # ngspice-47 src/include/ngspice/const.h retains older values.
            legacy = expected(t, kq=1.38064852e-23/1.6021766208e-19)
            for key, value in reference.items():
                compare(t, "ngspice "+key, measured[key], value, atol=6e-7)
                compare(t, "ngspice equation "+key, value, legacy[key],
                        atol=1e-7 if key in ("middle", "late") else 1e-10)
        if opt.report:
            print(json.dumps(result, allow_nan=False))
