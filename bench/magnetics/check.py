"""Choose a series resistor on linear data and challenge the startup decision."""
import argparse
import cmath
import json
import math
from pathlib import Path
import shlex
import subprocess
import sys

from reference import V, W, N, P, LM, KNEE, extrema, first_cycle, response, resistances, retained

DECK = Path(__file__).with_name("loaded.cir").read_text(encoding="utf-8")


def check(binary, label, deck, targets, **edits):
    cmd = [binary, "-", *(f"{name}={x}" for name, x in edits.items())]
    run = subprocess.run(cmd, input=deck, text=True, capture_output=True, timeout=15)
    if run.returncode:
        raise ValueError(f"{label} exit {run.returncode} {run.stderr[:500] or run.stdout[:500]}")
    row = json.loads(run.stdout)
    if row["status"] != "ok" or row["solve"] != "ok":
        raise ValueError(f"{label} {row}")
    values = {}
    for name, (unit, expected, budget) in targets.items():
        entry = row["results"][name]
        if (entry["unit"] != unit or entry["status"] != "ok"
                or not abs(entry["value"] - expected) <= budget):
            raise ValueError(f"{label} {name} expected {expected:.17g} ± {budget} {unit}, got {entry}")
        values[name] = entry["value"]
    return values


def ac(binary, ballast=1.1, load=4, hz=50, k=.98, reverse=False, tertiary=False):
    # Reflect each secondary to a common magnetizing branch. Equal |k|
    # on every pair is essential for this particular equivalent.
    deck = DECK
    if reverse:
        deck = deck.replace("Ls s ref", "Ls ref s")
    n = N if (k > 0) != reverse else -N
    r, q = resistances(ballast, load)
    z = 1j*math.tau*hz*.1
    leakage = z*(1-abs(k))
    y = 1/(z*abs(k)) + n*n/(q+n*n*leakage)
    if tertiary:
        deck = deck.replace(".ac freq", """Lt aux 0 6.25m
Raux aux 0 3
K13 Lp Lt {coupling}
K23 Ls Lt {coupling}
.measure aux v(aux) mag
.ac freq""")
        y += .25**2/(3 + .25**2*leakage)
    core = V/(1+(r+leakage)*y)
    output = n*core*load/(q+n*n*leakage)
    targets = {"output": ("V", abs(output), 1e-9),
               "phase": ("deg", math.degrees(cmath.phase(output)), 1e-8),
               "primary": ("A", abs(core*y), 1e-10),
               "isolation": ("A", 0., 1e-11)}
    if tertiary:
        targets["aux"] = "V", abs(.25*core*3/(3+.25**2*leakage)), 1e-9
    label = f"AC {hz=} {ballast=} {load=} {k=} {reverse=} {tertiary=}"
    return check(binary, label, deck, targets, ballast=ballast, load=load, hz=hz, coupling=k)


def drive(crest, count):
    # Exact time zero, with both L initial currents zero by init=given.
    wave = math.cos if crest else math.sin
    pairs = " ".join(f"{i/(50*count):.17g} {V*wave(math.tau*i/count):.17g}"
                     for i in range(count + 1))
    prefix = DECK.split(".ac freq")[0].replace("hz=50 ", "").replace(" ac 3", "")
    prefix = prefix.replace("ac 12", f"pwl({pairs})")
    return prefix + f""".tran to=20m maxstep={.01/count} init=given rtol=1e-7 atol=1e-9
.measure high i(Lp) max
.measure low i(Lp) min
.measure ip i(Lp) at=3.5m
.measure isec i(Ls) at=3.5m
.measure linkage v(p) integral to=3.5m
.measure upper i(Vref) max
.measure lower i(Vref) min
.end
"""


def startup(binary, ballast, load, crest=False, count=512):
    at, _, curvature = response(ballast, load)
    low, high = extrema(at, curvature, crest)
    if not crest and abs(first_cycle(ballast, load)[1] - high) > 1e-7:
        raise ValueError(f"worst closing phase disagrees with rising zero at {ballast=} {load=}")
    ip, isec = at(.0035)
    ip, isec = (ip.real, isec.real) if crest else (ip.imag, isec.imag)
    linkage = P*ip + LM*(ip+N*isec)
    targets = {"ip": ("A", ip, 3e-5), "isec": ("A", isec, 4e-5),
               "high": ("A", high, 3e-5), "low": ("A", low, 3e-5),
               "linkage": ("V*s", linkage, 1e-6),
               "lower": ("A", 0., 1e-10), "upper": ("A", 0., 1e-10)}
    label = f"startup {ballast=} {load=} {crest=} {count=}"
    return check(binary, label, drive(crest, count), targets, ballast=ballast, load=load)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", default="out/mirch")
    parser.add_argument("--show", action="store_true")
    parser.add_argument("--deck", action="store_true", help="emit the nominal rising-zero transient deck and exit")
    args = parser.parse_args()
    if args.deck:
        print(drive(False, 512), end="")
        return

    for hz in (5, 50, 5000, 500000):
        out = ac(args.mirch, hz=hz)
        ac(args.mirch, hz=hz, k=-.98)
        ac(args.mirch, hz=hz, reverse=True)
        if args.show:
            print(f"{hz:6d} Hz  {out['output']:.6f} V peak  {out['phase']:+.4f}°")
    ac(args.mirch, hz=5000, k=.999999, tertiary=True)
    passing = []
    for part in (1., 1.1, 1.2):
        voltage = ac(args.mirch, ballast=1.05*part)["output"]
        zero = startup(args.mirch, .95*part, 4)
        peak = max(zero["high"], -zero["low"])
        if voltage >= 5 and peak <= 1:
            passing.append(part)
        if args.show:
            print(f"{part:.1f} Ω ±5%   low R {peak:.6f} A peak   high R {voltage:.6f} V peak")
    if passing != [1.1]:
        raise ValueError(f"expected only 1.1 Ω, got {passing}")

    for load in (4, 8):
        out = ac(args.mirch, load=load)
        peak = startup(args.mirch, 1.1, load, count=1024)["high"]
        crest = startup(args.mirch, 1.1, load, crest=True, count=1024)
        if args.show:
            print(f"1.1 Ω with {load} Ω load   steady {out['primary']:.6f} A peak"
                  f"   rising zero {peak:.6f} A peak   crest {max(crest['high'], -crest['low']):.6f} A peak")
    time, peak, bound = first_cycle(1.1, 4)
    knee, target, end = retained()
    if args.show:
        print(f"Linear reference   {peak:.8f} A at {time*1000:.6f} ms"
              f"   linkage ≤ {math.ceil(bound*1e6)/1000:.3f} mV·s < {KNEE*1000:g} mV·s")
        print(f"Retained linkage counterexample   knee at {knee*1000:.6f} ms"
              f"   ≥ {target:g} A by {end*1000:g} ms")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError, subprocess.SubprocessError) as error:
        sys.exit(f"Transformer check failed: {error}\nReplay with {shlex.join([sys.executable, *sys.argv])}")
