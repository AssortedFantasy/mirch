"""Optional ASAP7 check of compact charge cancellation at pulse corners."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from models.osdi.build107 import MODULE


def comparator(reverse):
    # Swapping differential inputs swaps the falling side. The clock,
    # tail device, load, timing and total charge are otherwise unchanged.
    low, high = ("om", "op") if reverse else ("op", "om")
    return f"""Vclk clk 0 pulse(0 .7 20p 1p 1p 100p 250p)
Vip ip 0 {'.49' if reverse else '.51'}
Vim im 0 {'.51' if reverse else '.49'}
Mtail tail clk 0 0 nmos_rvt l=21n nfin=6
Mip dp ip tail 0 nmos_rvt l=21n nfin=4
Mim dm im tail 0 nmos_rvt l=21n nfin=4
Mnp op om dp 0 nmos_rvt l=21n nfin=4
Mnm om op dm 0 nmos_rvt l=21n nfin=4
Mpp op om vdd vdd pmos_rvt l=21n nfin=4
Mpm om op vdd vdd pmos_rvt l=21n nfin=4
Mc1 dp clk vdd vdd pmos_rvt l=21n nfin=2
Mc2 dm clk vdd vdd pmos_rvt l=21n nfin=2
Mc3 op clk vdd vdd pmos_rvt l=21n nfin=2
Mc4 om clk vdd vdd pmos_rvt l=21n nfin=2
Cp op 0 1f
Cm om 0 1f
.tran to=200p maxstep=1p
.measure high v({high}) at=110p
.measure low v({low}) at=110p
.measure edge v({low}) fall=1 level=.35
.measure charge i(Vdd) integral
"""


PUMP = """Vphi1 a 0 pulse(0 .7 10p 1p 1p 98p 200p)
Vphi2 b 0 pulse(0 .7 110p 1p 1p 98p 200p)
M0 vdd vdd n1 0 nmos_lvt l=21n nfin=8
M1 n1 n1 n2 0 nmos_lvt l=21n nfin=8
M2 n2 n2 n3 0 nmos_lvt l=21n nfin=8
M3 n3 n3 n4 0 nmos_lvt l=21n nfin=8
M4 n4 n4 out 0 nmos_lvt l=21n nfin=8
M5 out a vdd vdd pmos_lvt l=21n nfin=2
C1 n1 a 20f
C2 n2 b 20f
C3 n3 a 20f
C4 n4 b 20f
Cout out 0 50f
Rout out 0 1meg
.tran to=1n maxstep=2p
.measure end v(out) at=1n
.measure charge i(Vphi1) integral
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("process", type=Path, help="ASAP7 --all-corners kit with process.osdi")
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    args = parser.parse_args()
    root = args.process.resolve()
    module = root / "process.osdi"
    if sha256(module.read_bytes()).hexdigest() != MODULE:
        raise ValueError("expected the pinned CMG 107 module")

    def solve(deck, method):
        netlist = f'.lib "{root}/process.lib" tt\n.temp 25\nVdd vdd 0 .7\n' + deck + ".end\n"
        settings = ["tran.method="+method]
        if method == "sdirk2":
            settings.append("tran.rtol=2e-6")
        proc = subprocess.run([args.mirch, "--osdi", module, "-", *settings],
                              input=netlist, text=True, capture_output=True, timeout=20)
        if proc.returncode:
            raise AssertionError((method, proc.stderr, netlist))
        row = json.loads(proc.stdout)
        stats = row["stats"]
        if stats["method"] != method or (method != "sdirk2" and not 0 <= stats["scaled_residual"] <= 1):
            raise AssertionError(stats)
        return {name: result["value"] for name, result in row["results"].items()}

    # Same device laws, different time integrator. Also check absolute
    # polarity and the symmetry under input exchange without a reference.
    budget = {"low": 2e-6, "high": 2e-6, "end": 2e-6, "edge": 2e-15, "charge": 5e-19}

    def compare(method, result, reference):
        for key, expected in reference.items():
            if not abs(result[key]-expected) <= budget[key]:
                raise AssertionError((method, key, result[key], expected))

    comp = solve(comparator(False), "sdirk2")
    pump = solve(PUMP, "sdirk2")
    for method in ("bdf", "trap"):
        for reverse in (False, True):
            result = solve(comparator(reverse), method)
            if not (result["low"] < .02 and result["high"] > .68 and
                    20e-12 < result["edge"] < 110e-12 and result["charge"] < 0):
                raise AssertionError((method, reverse, result))
            compare(method, result, comp)
        result = solve(PUMP, method)
        if not result["end"] > .7:
            raise AssertionError((method, result))
        compare(method, result, pump)


if __name__ == "__main__":
    main()
