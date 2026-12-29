"""A digital receiver and a high-side sensor with a moving local return."""
import argparse
from itertools import product
import math
from pathlib import Path

from workflows import get, phasors, run, verify


METHODS = ("auto", "bdf", "trap")
# Two routings straddle a hypothetical 200 mV input disturbance limit.
# Keep the small stray to check signed charge after a full pulse.
STRAYS_PF = (0.1, 0.4, 0.6, 1.0)


def receiver(binary):
    # A scope on pad sees a pulse before the data arrives. The local
    # receiver has no coupling to ground so it must see only the data.
    rows = run(binary, """Vbounce ref 0 pulse(0 .65 1n 100p 100p .8n 20n)
Vdriver drv ref pulse(0 1 3n 100p 100p 5n 20n)
Rline drv pad 1k
Cload pad ref 100f
.tran to=5n
.measure fake v(pad) rise=1 level=.5
.measure bit v(pad) rise=2 level=.5
.measure receiver v(pad,ref) rise=1 level=.5
.measure local v(pad,ref) max to=2.5n""", [f"tran.method={m}" for m in METHODS])
    # The data ramp is one RC long. At its end the local voltage is 1/e.
    first = 1e-9+1e-10*.5/.65
    data = 3e-9+1e-10*(1+math.log(2*(1-math.exp(-1))))
    for method, row in zip(METHODS, rows, strict=True):
        verify(method+" local glitch V", get(row, "local"), 0, 1e-9)
        verify(method+" scope s", get(row, "fake", "s"), first, 1e-15)
        for key in ("bit", "receiver"):
            verify(method+" "+key+" s", get(row, key, "s"), data, 1e-15)
    return get(rows[0], "fake", "s"), get(rows[0], "receiver", "s")


def sensor(binary):
    runs = list(product(METHODS, STRAYS_PF, (1e-5, 1e-6)))
    rows = run(binary, """Vbus ref 0 pulse(0 400 20n 10n 10n 2u 5u)
Vsignal in ref 1m
Rfilter in out 1k
Cfilter out ref 1n
Cstray out 0 1p
.tran to=4u
.measure low v(out,ref) min
.measure high v(out,ref) max
.measure end v(out,ref) at=4u
.measure net i(Vbus) integral""",
               [f"tran.method={m} Cstray.c={pf}p tran.rtol={tol}" for m, pf, tol in runs])
    trips = set()
    worst = 0
    for (method, pf, tol), row in zip(runs, rows, strict=True):
        name = f"{method} {pf} pF at rtol {tol}"
        cap = pf*1e-12
        tau = 1e3*(1e-9+cap)
        # For local displacement x, tau*x' + x = -R*Cstray*dVbus/dt.
        # Integrate once on each ramp, then decay exponentially on flats.
        first = 1e3*cap*(400/10e-9)*math.expm1(-10e-9/tau)
        second = first*math.expm1(-2.01e-6/tau)
        final = second*math.exp(-1.96e-6/tau)
        low = get(row, "low")-.001
        high = get(row, "high")-.001
        # Resolve 100 ppm of the 200 mV trip threshold at default rtol.
        budget = 2e-5 if tol == 1e-5 else 1e-5
        worst = max(worst, verify(name+" low V", low, first, budget),
                    verify(name+" high V", high, second, budget))
        verify(name+" final V", get(row, "end")-.001, final, 1e-6)
        verify(name+" charge C", get(row, "net", "C"), -cap*final, 1e-4*cap*final)
        if max(-low, high) > .2:
            trips.add(pf)
    return sorted(trips), worst


def injection(binary):
    frequencies = [1e3, 1e5, 1e6, 1e7, 1e9]
    worst = 0
    for pf in STRAYS_PF:
        rows = phasors(binary, f"""Vbus ref 0 0 ac 400
Vsignal in ref 1m ac 1m
Rfilter in out 1k
Cfilter out ref 1n
Cstray out 0 {pf}p""", frequencies, {"tap": "v(out,ref)", "feed": "i(Vsignal)"})
        for f, row in zip(frequencies, rows, strict=True):
            s = 2j*math.pi*f
            cap = pf*1e-12
            expected = (.001-400*s*1e3*cap)/(1+s*1e3*(1e-9+cap))
            name = f"{pf} pF at {f} Hz"
            worst = max(worst, verify(name+" tap V", row["tap"], expected, 1e-9))
            verify(name+" current A", row["feed"], (expected-.001)/1e3, 1e-12)
    return worst


def precision(binary):
    # Every circuit has the same differential transfer. Vary the absolute
    # scale, return trajectory, polarity and transducer law independently.
    buses = {"dc": "{bus}", "ramp": "pwl(0 {bus} 15u {bus+10})",
             "pulse": "pulse(0 {bus} 20n 10n 10n 2u 5u)"}
    stages = {"E": "Eread amp 0 tap ref {gain}\nRload amp 0 10k",
              "G": "Gread 0 amp tap ref 1m\nRload amp 0 {1000*gain}"}
    variants = list(product((0, 48, -48, 400, -400, 800), (3, 5, 6, 7, 8, 9), (-1, 1)))
    cases = [f"bus={bus} amplitude={sign}e-{n} gain=1e{n}" for bus, n, sign in variants]
    missing = 1-math.exp(-1)
    worst = charge_error = 0
    for kind, source in buses.items():
        for model, stage in stages.items():
            rows = run(binary, f""".param bus=48 amplitude=100n gain=1e7
Vbus ref 0 {source}
Vin in ref pwl(0 0 1u 0 2u {{amplitude}})
Rfilter in tap 10k
Cfilter tap ref 100p
{stage}
.tran to=15u method=sdirk2 maxsteps=5000
.measure ramp v(amp) at=2u
.measure recovery v(amp) at=3u
.measure delivered i(Vin) integral""", cases)
            for (bus, n, sign), row in zip(variants, rows, strict=True):
                name = f"{kind} {bus} V {model} {sign}e-{n} V"
                # One RC of input ramp then thirteen RCs of recovery.
                y = get(row, "ramp")*sign
                z = get(row, "recovery")*sign
                worst = max(worst, verify(name+" ramp V", y, math.exp(-1), 1e-4),
                            verify(name+" recovery V", z, 1-missing*math.exp(-1), 1e-4))
                q = -sign*10.**(-n-10)*(1-missing*math.exp(-13))
                ratio = get(row, "delivered", "C")/q
                charge_error = max(charge_error, verify(name+" charge ratio", ratio, 1, 5e-4))
    return len(cases)*len(buses)*len(stages), worst, charge_error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, nargs="?", default=Path("out/mirch"))
    parser.add_argument("--show", action="store_true")
    parser.add_argument("--precision", action="store_true",
                        help="also sweep high-gain readouts down to 1 nV input")
    args = parser.parse_args()
    binary = args.binary.resolve()
    fake, data = receiver(binary)
    trips, peaks = sensor(binary)
    worst = injection(binary)
    if args.precision:
        count, volts, charge = precision(binary)
    if args.show:
        print(f"First scope edge {1e9*fake:.6f} ns, receiver edge {1e9*data:.6f} ns")
        print(f"Strays exceeding 200 mV {trips} pF")
        print(f"Largest transient peak error {1e6*peaks:.3g} µV")
        print(f"Largest AC voltage error {worst:.3g} V")
        if args.precision:
            print(f"{count} high-gain runs, worst sample error {volts*1e6:.3g} µV, "
                  f"worst charge error {charge*1e6:.3g} ppm")


if __name__ == "__main__":
    main()
