"""Cross-check finite-ramp ring startup, oscillation drift and supply charge."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import tempfile

DECK = Path(__file__).with_suffix(".cir")
LIMITS = {"r1": 3e-14, "r5": 3e-14, "r10": 3e-14, "q": 1e-17}


def native(engine, *options):
    run = subprocess.run([engine, "--generic", DECK, *options],
                         capture_output=True, text=True, check=True, timeout=30)
    row = json.loads(run.stdout)
    return {k: row["results"][k]["value"] for k in LIMITS}, row["stats"]


def reference(engine, step):
    # Each pair contributes 2 fF of Miller coupling. The two gate-source
    # capacitors return separately to the rails, including supply current.
    deck = DECK.read_text().partition(".tran")[0].replace(" cgd=1f cgs=1f", "")
    deck += """Cab a b 2f
Cbc b c 2f
Cac a c 2f
Cga a 0 1f
Cgb b 0 1f
Cgc c 0 1f
Cpa a vdd 1f
Cpb b vdd 1f
Cpc c vdd 1f
.options reltol=1e-8 abstol=1e-15 vntol=1e-10 chgtol=1e-20 gmin=1e-18 method=gear maxord=2
.control
set wr_singlescale
set numdgt=16
tran STEP 4n 0 STEP
wrdata ring.dat v(a) i(Vdd)
quit
.endc
.end
""".replace("STEP", step)
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder)
        (path / "ring.cir").write_text(deck)
        subprocess.run([engine, "-n", "-b", "ring.cir"], cwd=path, check=True,
                       capture_output=True, timeout=30)
        crossings = {}
        with (path / "ring.dat").open() as data:
            t0, v0, i0 = map(float, next(data).split())
            if t0 != 0:
                raise AssertionError("missing initial ring operating point")
            count = 0
            charge = 0
            for line in data:
                t, v, i = map(float, line.split())
                if not t > t0:
                    raise AssertionError(f"non-increasing reference time at {t}")
                if v0 < .9 <= v:
                    count += 1
                    if count in (1, 5, 10):
                        crossings[f"r{count}"] = t0 + (t-t0)*(.9-v0)/(v-v0)
                charge += (t-t0)*(i+i0)/2
                t0, v0, i0 = t, v, i
            if not math.isclose(t0, 4e-9) or count < 10:
                raise AssertionError(f"incomplete ring response at {t0} with {count} rising edges")
    return crossings | {"q": charge}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch")
    parser.add_argument("ngspice")
    parser.add_argument("--report", action="store_true")
    args = parser.parse_args()
    engine = str(Path(args.ngspice).resolve()) if "/" in args.ngspice else args.ngspice
    baseline, stats = native(args.mirch)
    fine, _ = native(args.mirch, "tran.rtol=1e-5", "tran.atol=1e-8")
    ng = reference(engine, "100f")
    target = reference(engine, "20f")
    if args.report:
        print(json.dumps(dict(native=baseline, stats=stats, fine=fine, ngspice=ng, target=target)))
    for solver, result in (("native", baseline), ("refined native", fine), ("ngspice", ng)):
        for name, budget in LIMITS.items():
            if not abs(result[name]-target[name]) <= budget:
                raise AssertionError(f"{solver} {name} got {result[name]:.17g}, "
                                     f"expected {target[name]:.17g} ± {budget}")


if __name__ == "__main__":
    main()
