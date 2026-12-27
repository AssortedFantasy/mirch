"""Check native channel reduction against analytic echoes and ordinary Mirch."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess
from random import Random
from tempfile import TemporaryDirectory

from eye import Lane, deck, read, solve
from network import Network, inspect

HERE = Path(__file__).resolve().parent


def require(label, truth):
    if not truth:
        raise ValueError(label)


def reject(phrase, fn):
    try:
        fn()
    except ValueError as exc:
        if phrase not in str(exc):
            raise
    else:
        raise ValueError(f"expected rejection containing {phrase}")


def generated(fixture):
    random = Random(979)
    for i in range(30):
        text = f"""Va a0 0 0
Vb b0 0 0
RsA a0 an {random.randrange(20, 81, 10)}
RsB b0 bn {random.randrange(20, 81, 10)}
Ta an 0 af 0 z0={random.choice([35,50,65])} td={random.choice([250,375,500])}p
Tb bn 0 bf 0 z0={random.choice([35,50,65])} td={random.choice([250,375,500])}p
RloadA af 0 {random.choice([45,75,95,115])}
RloadB bf 0 {random.choice([45,75,95,115])}
Rcross1 an bn {random.choice([10,80,130,200])}
Rcross2 af bf {random.choice([15,60,210,500])}
"""
        lanes = {"Va": Lane("tx", (), ".15"),
                 "Vb": Lane(random.choice(["tx", "other"]), (), ".1", Q(random.randrange(-3, 4), 10))}
        net = fixture(text, lanes, ["af", random.choice(["0", "bf"])])
        yield i, dict(lanes=lanes, target="Va", network=net, aperture=[".7", "1.2"], jitter=".08")


def check(exe, sweep):
    def verify(spec):
        result = solve(**spec)
        for side in ("low", "high"):
            text = deck(spec["lanes"], result, side, spec["network"])
            row = json.loads(subprocess.check_output([exe, "-"], input=text, text=True, timeout=10))
            expected = float(result[side]["witness_V"])
            error = row["results"]["sample"]["value"] - expected
            require(f"{side} replay error {error} V\n{text}", abs(error) < 1e-10)
        return result

    for edits in ([], ["Rc.r=50"]):
        spec = read(HERE/"stubs.json", circuit=HERE/"stubs.cir", mirch=exe, edits=edits)
        result = verify(dict(spec, mask=[Q(".12"), Q(".31")]))
        require("unresolved stub eye", result["status"] == "bounded")
        if not edits:
            require("initial closure", result["network"]["closure_flights"] == 3)
            require("negative opening", result["opening_V"][1] < Q("-.0875"))
            a, b = result["guaranteed_UI"][0]
            require("late mask", Q("1.11208") < a < Q("1.11209") and b == Q("1.4"))
        else:
            require("positive opening", result["opening_V"][0] > Q(".01"))
            require("unreachable thresholds", not result["possible_UI"])

    with TemporaryDirectory() as tmp:
        path = Path(tmp)/"line.cir"

        def fixture(text, sources=("Vtx",), probe=("b", "0")):
            path.write_text(text+".op\n")
            return Network(inspect(exe, path, []), sources, probe, Q("1e-9"))

        # Two 50 ohm branches make the first junction voltage 1/3.
        # The open stub returns all the incident wave. At every return
        # transmit 2/3 to the matched load and send -1/3 back up the stub.
        base = """Vtx s 0 0
Rs s a 50
Tmain a 0 b 0 z0=50 td=500p
Rload b 0 50
"""
        stub = fixture(base+"Tstub a 0 tap 0 z0=50 td=250p\n")
        taps, lo, hi = stub.taps(Q(2))
        require("open stub echo train", taps["Vtx"] == [
            (Q(1, 2), Q(1, 3)), (1, Q(2, 9)), (Q(3, 2), Q(-2, 27)), (2, Q(2, 81))])
        require("finite history has no tail", lo == hi == 0)
        reject("resistor, line", lambda: fixture(base+"Cx b 0 1p\n"))
        reject("zero DC", lambda: fixture(base.replace("Vtx s 0 0", "Vtx s 0 1")))
        reject("voltage sources", lambda: fixture(base, ["Vwrong"]))
        reject("unknown probe", lambda: fixture(base, probe=["missing", "0"]))

        # Moving return cancels from the differential probe. The VCCS
        # initially sees 50 || 100 ohms and pulls the load down. After
        # a 1 UI round trip, multiply by -1/3 and then 4/3 at the load.
        drivers = {"Vx": Lane("other", (), "1/8", "-1/10"),
                   "Vsig": Lane("tx", (), "1/10"), "Vreturn": Lane("tx", (), "1/8")}
        active = fixture("""Vsig d 0 0
Vreturn r 0 0
Vx x 0 0
Edrive plus r d 0 2
Rs plus t 25
Tsum t r b r z0=50 td=500p
Rl b r 100
Gload b r x 0 .0078125
""", drivers, ["b", "r"])
        taps, _, _ = active.taps(Q("1.5"))
        require("CM cancellation", not taps["Vreturn"])
        require("far crosstalk", taps["Vx"] == [(0, Q(-25, 96)), (1, Q(25, 216))])
        require("launch and echo", taps["Vsig"] == [(Q(1, 2), Q(16, 9)), (Q(3, 2), Q(-16, 81))])
        verify(dict(lanes=drivers, network=active, aperture=[".68", "1.2"],
                    jitter=".05", target="Vsig"))

        # y(t)=s(t-1/2)/2 + 3 y(t-1/2)/2 diverges. Never turn a short
        # history into an all-history guarantee.
        feedback = fixture(base.replace("Rs s a 50", "Efb e s b 0 3\nRs e a 50"))
        case = dict(network=feedback, lanes={"Vtx": Lane("tx", (), "1/10")},
                    aperture=["1.25", "1.25"], jitter=0, target="Vtx")
        reject("could not bound", lambda: solve(**case))
        finite = verify(dict(case, limit=0, tolerance=None))
        require("finite unstable replay", finite["high"]["witness_V"] == Q(5, 4))

        if sweep:
            for i, spec in generated(fixture):
                short = solve(**spec, limit=4, tolerance=None)
                result = verify(dict(spec, tolerance=Q(".001")))
                require(f"case {i} unresolved", result["status"] == "bounded")
                require(f"case {i} escaped upper bound",
                        short["low"]["witness_V"] <= result["low"]["bound_V"])
                require(f"case {i} escaped lower bound",
                        short["high"]["witness_V"] >= result["high"]["bound_V"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch")
    parser.add_argument("--sweep", action="store_true", help="also check 30 generated coupled networks")
    args = parser.parse_args()
    check(args.mirch, args.sweep)
