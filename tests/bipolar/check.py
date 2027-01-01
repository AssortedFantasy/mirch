"""An exact storage-time tradeoff. Run with out/mirch and optionally --report."""

import argparse
import json
import math
from pathlib import Path
import subprocess

import spreading


# Both base junctions see v. Between the high and low crossings the pull
# current is fixed, so the pulse edge and initial history disappear.
HIGH, LOW, OFF = 200e-6, 10e-6, 50e-6
A = 1/100 + 1/4
S = A*7e-15
VT = 300.15*1.38064852e-23/1.6021766208e-19
VH = VT*math.log1p(HIGH/S)
VL = VT*math.log1p(LOW/S)
LOG = math.log((HIGH+OFF)/(LOW+OFF))
ALPHA = VT/(OFF-S)*(math.log((HIGH+S)/(LOW+S))-LOG)
BETA = LOG/A
TF = 200e-12
PAIR = ((20e-12, 1e-9), (19e-12, 1.1478e-9))


def thermal_change(celsius):
    # Thresholds are fixed voltages, so their current equivalents move
    # even when we retain the same device geometry and transit times.
    ratio = (celsius+273.15)/300.15
    vt = VT*ratio
    sat = S*math.exp((ratio-1)*1.11/vt)*ratio**3
    high, low = (sat*math.expm1(v/vt) for v in (VH, VL))
    decay = math.log((high+OFF)/(low+OFF))
    alpha = ((VH-VL)-vt*decay)/(OFF-sat)
    beta = decay/A
    return alpha*(PAIR[1][0]-PAIR[0][0]) + beta*(PAIR[1][1]-PAIR[0][1])


def duration(exe, load, tr, rtol, step="2n", extra="", temp=27):
    deck = f"""Q1 0 b 0 sw
.model sw npn (is=7f bf=100 br=4 tf={TF} tr={tr} {extra})
Cload b 0 {load}
.temp {temp}
Iin 0 b pwl(0 1m 1n 1m 1.001n -50u)
.tran to=160n rtol={rtol} maxstep={step}
.measure high v(b) fall=1 level={VH} from=1.001n
.measure low v(b) fall=1 level={VL} from=1.001n
"""
    proc = subprocess.run([exe, "--generic", "-"], input=deck, capture_output=True,
                          text=True, timeout=10)
    if proc.returncode:
        raise ValueError(f"{deck}\n{proc.stderr} {proc.stdout}")
    row = json.loads(proc.stdout)
    result = row["results"]
    if row["solve"] != "ok" or row["status"] != "ok" or any(
            result[key]["unit"] != "s" or result[key]["status"] != "ok" for key in ("high", "low")):
        raise ValueError(row)
    return result["low"]["value"] - result["high"]["value"]


def close(label, observed, expected, limit):
    if not abs(observed-expected) <= limit:
        raise ValueError(f"{label} observed {observed:.17g} expected {expected:.17g} ± {limit:g}")


def check_coupling(exe, source, peak):
    for polarity in (1, -1):
        deck = source
        if polarity < 0:
            deck = deck.replace(" pnp ", " npn ").replace("1.8", "-1.8").replace("200u", "-200u")
        for method in ("bdf", "trap", "sdirk2"):
            proc = subprocess.run([exe, "-", "tran.method="+method], input=deck,
                                  text=True, capture_output=True, timeout=10)
            row = json.loads(proc.stdout)
            if proc.returncode or row["status"] != "ok" or row["stats"]["method"] != method:
                raise ValueError(f"{method} {deck} {row}")
            v = {k: polarity*r["value"] for k, r in row["results"].items()}
            close("mirror rail", v["init"], 1.15019, 5e-6)
            close("first ramp", v["peak"], peak, 5e-6)
            close("next ramp", v["last"], v["peak"], 2e-7)
            close("rail recovery", v["rail"], v["init"], 2e-7)
            # Vin feeds only Ckick. The source current returns the
            # negative change in capacitor charge over the first ramp.
            close("coupling charge", v["area"], 5e-15*(v["peak"]-v["init"]-1.8), 1e-20)


def check_temperature_range(exe):
    # The temperature factor exp(-816) alone rounds to zero. The scaled
    # saturation current and forward junction current both fit binary64.
    deck = """Vb b 0 1
Vc c 0 5
Q1 c b 0 q
.model q npn (is=1e200 bf=100 eg=1.11 xti=3 tnom=27)
.temp -258
.op
.measure collector i(Vc)
"""
    ratio = (273.15-258)/300.15
    # Combine the activation and applied voltages independently of the
    # implementation. Reverse leakage is negligible at this bias.
    ic = 1e200*ratio**3*math.exp((1+(ratio-1)*1.11)/(ratio*VT))
    proc = subprocess.run([exe, "--generic", "-"], input=deck, capture_output=True,
                          text=True, timeout=10)
    row = json.loads(proc.stdout)
    if proc.returncode or row["status"] != "ok":
        raise ValueError(f"{deck}\n{row}")
    close("cold collector current", row["results"]["collector"]["value"], -ic, 1e-12*ic)
    # With ordinary nominal IS even the final saturation current vanishes.
    proc = subprocess.run([exe, "--generic", "-"], input=deck.replace("1e200", "1e-14"),
                          capture_output=True, text=True, timeout=10)
    if not proc.returncode or json.loads(proc.stdout)["error"]["code"] != "E_RANGE":
        raise ValueError(proc.stdout)


def check_transit_range(exe):
    # Zepto Z3-10. Keep Vbc/VTF fixed while reducing the other factors
    # enough to bring the final charge and its derivatives back in range.
    deck = """Vb b 0 0.75 ac 1
Vc c 0 -0.75
Q1 c b 0 q
.model q npn (is=1e-14 tf=100p xtf=10 vtf=0.001)
.ac freq=1Meg
.measure ib i(Vb) imag
"""
    proc = subprocess.run([exe, "--generic", "-"], input=deck, capture_output=True,
                          text=True, timeout=10)
    error = json.loads(proc.stdout).get("error", {})
    if not proc.returncode or error.get("code") != "E_DEVICE" or "VTF" not in error["message"]:
        raise ValueError(proc.stdout)
    deck = deck.replace("tf=100p xtf=10", "tf=1e-100 xtf=1e-190 itf=1e85")
    proc = subprocess.run([exe, "sensitivity", "--json", "--wrt", "Vc.dc", "-"],
                          input=deck, capture_output=True, text=True, timeout=10)
    row = json.loads(proc.stdout)
    if proc.returncode or row["status"] != "ok":
        raise ValueError(f"{deck}\n{row}")
    # Here IF/(IF+ITF) equals IF/ITF to machine precision. The modulated
    # term dominates and scales as IF^3 exp(Vbc/s). Vc varies only Vbc.
    f = 1e-14*math.expm1(0.75/VT)
    s = 0.00144
    q = 1e-100*f*math.exp(1.5/s+math.log(1e-190))*(f/1e85)**2
    ib = -2*math.pi*1e6*q*(3*(1+1e-14/f)/VT+1/s)
    result = row["results"]["ib"]
    close("modulated base AC current", result["value"], ib, 2e-12*abs(ib))
    close("collector bias derivative", result["derivatives"]["Vc.dc"],
          -ib/s, 2e-12*abs(ib/s))


def area_scale(exe):
    for model, instance in [("npn", "Q1 c b 0 device"), ("njf", "J1 c b 0 device")]:
        currents = []
        for suffix in ("", " 2", " area=2"):
            deck = f"""Vc c 0 1
Vb b 0 .6
.model device {model}
{instance}{suffix}
.op
.measure supply i(Vc)
"""
            result = subprocess.run([exe,"-"], input=deck, capture_output=True,
                                    text=True, timeout=5, check=True)
            currents.append(json.loads(result.stdout)["results"]["supply"]["value"])
        assert currents[0]<0 and currents[1]==currents[2]
        assert math.isclose(currents[1],2*currents[0],rel_tol=1e-10), currents


def temperature_laws(exe):
    # Construct a second card nominal at the new measurement temperature.
    # Use nonunit area, all contact resistances and a driven substrate.
    nominal = dict(is_=3e-16, ise=1e-15, isc=2e-16, iss=1e-16, bf=150, br=2, ne=1.5,
                   nc=1.8, nf=1.01, nr=1.03, ikf=.03, ikr=.04, vaf=70, var=30,
                   rb=35, rc=2, re=.8, tf=2e-10, tr=4e-9, cje=1e-12, cjc=4e-13,
                   cjs=2e-13, vje=.78, vjc=.7, vjs=.6, mje=.33, mjc=.4, mjs=.2)
    nominal["is"] = nominal.pop("is_")
    fitted = dict(tbf1=0, tbr2=4e-6, tnf1=1e-4, tnr1=2e-5, tne1=.0004, tnc2=-1e-6,
                  tikf1=-.003, tikr1=.002, tvaf2=1e-5, tvar1=.001, trb1=.001,
                  tre1=.003, trc2=2e-6, ttf1=.0001, ttr1=-.002, tmje1=.001,
                  tmjc1=.0005, tmjs1=-.0005)
    junction = dict(tlevc=1, cte=1e-3, ctc=2e-3, cts=-.001, tvje=.0015, tvjc=.002, tvjs=.001)

    def ac(card, t, sign, error=None):
        kind = 'npn' if sign > 0 else 'pnp'
        args = ' '.join(f'{k}={v}' for k,v in card.items())
        deck = f""".temp {t}
.model cell {kind} subs=1 {args}
Vc c 0 {sign*1.5}
Vb b 0 {sign*.62} ac 1
Vs sub 0 {-sign*.15} ac .1
Q1 c b 0 sub cell area=3
.ac freq=25Meg
.measure ic i(Vc) real
.measure qc i(Vc) imag
.measure ib i(Vb) real
.measure qb i(Vb) imag
.measure qs i(Vs) imag
"""
        p = subprocess.run([exe, '-'], input=deck, text=True, capture_output=True, timeout=10)
        if error:
            assert p.returncode and error in p.stderr, p
            return
        assert p.returncode == 0, p.stderr
        return {k:r['value'] for k,r in json.loads(p.stdout)['results'].items()}

    for t, sign in [(-40, 1), (125, -1), (75, 1)]:
        dt = t-25
        ratio = (t+273.15)/298.15
        vt = VT*(t+273.15)/300.15
        factor = math.exp(1.11*dt/(298.15*vt))*ratio**3
        for mode in (0,1):
            card = nominal | fitted | junction | dict(tref=25, xtb=.003, tlev=mode)
            adjusted = nominal | dict(tnom=t)
            beta = 1+.003*dt if mode else ratio**.003
            for key in ('is','iss'):
                adjusted[key] *= factor
            for key in ('e','c'):
                adjusted['is'+key] *= factor**(1/nominal['n'+key])/beta
            for key, value in fitted.items():
                adjusted[key[1:-1]] *= 1+value*dt**int(key[-1])
            for key in ('e','c','s'):
                adjusted['cj'+key] *= 1+dt*junction['ct'+key]
                adjusted['vj'+key] -= dt*junction['tvj'+key]
            actual, predicted = ac(card,t,sign), ac(adjusted,t,sign)
            for k, v in actual.items():
                assert math.isclose(v,predicted[k],rel_tol=2e-10,abs_tol=1e-19), (t,mode,k,v,predicted[k])
    ac(dict(tref=25, tnom=27),27,1,'E_DUPLICATE')
    ac(dict(tlevc=2),27,1,'E_MODEL')
    ac(dict(cte=.001),27,1,'E_MODEL')
    ac(dict(tref=25, rb=5, trb1=-.01),125,1,'E_RANGE')


def main(exe, report):
    temperature_laws(exe)
    spreading.check(exe)
    area_scale(exe)
    check_transit_range(exe)
    check_temperature_range(exe)
    source = (Path(__file__).parent / "cases/coupled.cir").read_text()
    check_coupling(exe, source, 1.15147)
    # The 10 ps edge used to exhaust even 30,000 BDF steps. A shorted
    # level-1 channel with the same total overlap is a second realization
    # of the 5 fF capacitor. Both must obey the same source charge law.
    fast = source.replace("80p", "10p").replace(".08n", ".01n")
    check_coupling(exe, fast, 1.15150725)
    check_coupling(exe, fast.replace("Ckick in out 5f",
                   "Mkick out in out out z w=2u l=1u\n.model z nmos level=1 cgs=3f cgd=2f"),
                   1.15150725)
    exact = [ALPHA*c + BETA*(TF+tr) for c, tr in PAIR]
    change = exact[1]-exact[0]
    if report:
        print(f"Exact duration change {change*1e12:+.6f} ps")
        print(f"Break-even TR change {1e12*ALPHA*(PAIR[0][0]-PAIR[1][0])/BETA:.6f} ps")
        print(f"Break-even load uncertainty {1e15*abs(change)/ALPHA:.6f} fF")
    for rtol, step in [(1e-3, "2n"), (1e-5, "2n"), (1e-6, "1n")]:
        values = [duration(exe, *case, rtol, step) for case in PAIR]
        delta = values[1]-values[0]
        errors = [abs(v-e) for v, e in zip(values, exact)]
        if report:
            print(f"rtol={rtol:g} maxstep={step} change {delta*1e12:+.6f} ps, "
                  f"worst absolute duration error {max(errors)*1e12:.6f} ps")
        # Keep the coarse run as a counterexample. Future solvers may
        # resolve the pair even there. Never require them to be wrong.
        for i in range(2):
            close(f"duration {i}", values[i], exact[i], 20e-12)
        if rtol <= 1e-5:
            close("difference", delta, change, 0.06e-12)
    # Check that the reported numerical winner also reverses when the
    # temperature moves across the analytically predicted tie.
    lo, hi = 27., 27.01
    if not thermal_change(lo) < 0 < thermal_change(hi):
        raise ValueError("missing temperature crossover")
    a, b = [duration(exe, *case, 1e-6, "1n", temp=hi) for case in PAIR]
    close("warm difference", b-a, thermal_change(hi), 0.06e-12)
    if report:
        print(f"Exact change at {hi:g} °C {thermal_change(hi)*1e12:+.6f} ps, "
              f"measured {(b-a)*1e12:+.6f} ps")
        for _ in range(45):
            mid = (lo+hi)/2
            if thermal_change(mid) > 0:
                hi = mid
            else:
                lo = mid
        print(f"Tie near {lo:.7f} °C in this model")
    # The TR contribution survives arbitrary common depletion and
    # forward storage laws. Only the absolute-duration formula changes.
    common = "vaf=50 var=25 ikf=25m ikr=20m xtf=0.7 itf=8m vtf=5 cje=5p cjc=3p"
    for load in (20e-12, 60e-12):
        a, b = [duration(exe, load, tr, 1e-6, "1n", common) for tr in (0.,2.6e-9)]
        close("storage identity", b-a, BETA*2.6e-9, 0.2e-12)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch")
    parser.add_argument("--report", action="store_true")
    args = parser.parse_args()
    main(args.mirch, args.report)
