"""Check charge balance, reversal and the contact derivative on the FF two-clock pump."""
import argparse
import json
from pathlib import Path
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("--process", type=Path, default=Path("out/process/asap7-corners"))
    args = parser.parse_args()
    kit = args.process.resolve()
    library = f'.lib "{kit}/process.lib" FF'
    body = Path(__file__).with_name("edges").joinpath("pump.cir").read_text()
    body = body.replace('.lib "../../../out/process/asap7-corners/process.lib" FF', library)
    body = body.replace(".tran ", ".tran maxsteps=60000 ")

    def run(command, deck, *settings):
        proc = subprocess.run([args.mirch, "--osdi", kit/"process.osdi", command, "-", "--json", *settings],
                              input=deck, text=True, capture_output=True, timeout=12)
        if proc.returncode:
            raise AssertionError((settings, proc.stderr, deck))
        return json.loads(proc.stdout)

    def solve(deck, method, tight=False, output=False):
        # The first clock sees only Cfly1. Its integral must equal the change
        # of charge on the opposite plate. Measure the full output KCL too.
        probes = """.measure clock i(Vclk1) integral
.measure initial v(n1,c1) at=0
.measure final v(n1,c1) at=600p
.measure gate v(n1) at=25p
.measure drain v(n2) at=25p
"""
        if output:
            probes += """.measure draw i(M3) integral
.measure area v(out) integral
.measure before v(out) at=0
.measure after v(out) at=600p
"""
        refine = ["tran.maxstep=1p", "tran.rtol=2e-6", "tran.atol=2e-9"] if tight else []
        deck = deck.replace(".end", probes + ".end")
        row = run("run", deck, "tran.method="+method, *refine)
        v = {name: result["value"] for name, result in row["results"].items()}
        if row["stats"]["method"] != method or not .5 < v["vf"] < .6:
            raise AssertionError((method, v))
        if not abs(v["clock"] - 100e-15*(v["final"]-v["initial"])) < 1e-18:
            raise AssertionError(("clock charge", method, v))
        if output:
            balance = v["draw"] + v["area"]/100e3 + 200e-15*(v["after"]-v["before"])
            if not abs(balance) < 1e-20:
                raise AssertionError(("output charge", method, balance, v))
        return v

    base = solve(body, "sdirk2", output=True)

    # Separate Vg and Vs of M2. Its two 1 mΩ contacts are still present.
    # Estimate the local charge derivative by perturbing only external Vs.
    def charge(shift):
        held = f"""{library}
Vd d 0 {base["drain"]}
Vg g 0 {base["gate"]}
Vs s 0 {base["gate"] + shift}
M2 d g s 0 nmos_lvt nfin=8
.op
.end
"""
        return run("bias", held)["devices"]["M2"]["qs"]

    slope = (charge(1e-6) - charge(-1e-6))/2e-6
    if not -59e-18 < slope < -57e-18:
        raise AssertionError(("dQs/dVs", slope))

    # This model card is symmetric in source and drain. Keep gate and
    # bulk in place when reversing the middle device, also on slower edges.
    for ramp in (5, 6):
        deck = body.replace("5p 5p", f"{ramp}p {ramp}p")
        reverse = deck.replace("M2 n2 n1 n1", "M2 n1 n1 n2")
        reference = solve(deck, "bdf", tight=True)
        for method in ("sdirk2", "trap", "bdf"):
            result = solve(reverse, method)
            if not abs(result["vf"] - reference["vf"]) < 2e-6:
                raise AssertionError((ramp, method, result, reference))

    shunt = body.replace("Vdd vdd", "Rfeed src vdd 100u\nVdd src")
    sensed = solve(shunt, "sdirk2", tight=True, output=True)
    if not abs(sensed["vf"] - base["vf"]) < 2e-6:
        raise AssertionError((base, sensed))


if __name__ == "__main__":
    main()
