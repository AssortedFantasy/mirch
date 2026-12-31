"""Optional ASAP7 check of compact charge cancellation at pulse corners."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from models.osdi.build107 import MODULE
from tests.linear.adders import cell


def comparator(reverse, small_signal=None):
    # Swapping differential inputs swaps the falling side. The clock,
    # tail device, load, timing and total charge are otherwise unchanged.
    low, high = ("om", "op") if reverse else ("op", "om")
    diff = .02 if small_signal is None else small_signal
    offset = (-.5 if reverse else .5) * diff
    observe = (f".measure edge v({low}) fall=1 level=.35" if small_signal is None else
               f".measure early v({high},{low}) at=90p")
    return f"""Vclk clk 0 pulse(0 .7 20p 1p 1p 100p 250p)
Vip ip 0 {.5 + offset}
Vim im 0 {.5 - offset}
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
{observe}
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


def ripple(sense, shunt="100u", ramp=10):
    # 11 + 00 + Cin. A tiny sensing resistor changes the conditioning
    # substantially while dropping less than a microvolt on this load.
    rail = "sensed" if sense else "vdd"
    lines = ["Vreturn ref 0 0", *cell("28t_out"),
             f"Vcarry c0 0 pulse(0 .7 20p {ramp}p {ramp}p 200p 500p)"]
    if sense:
        lines.append(f"Rfeed vdd sensed {shunt}")
    for i in range(2):
        lines.extend([f"Va{i} a{i} 0 .7", f"Vb{i} b{i} 0 0",
                      f"Xb{i} a{i} b{i} c{i} s{i} c{i+1} {rail} ref bit", f"Cs{i} s{i} 0 1f"])
    return "\n".join(lines) + """
.tran to=150p maxstep=1p rtol=1e-6 atol=1e-9
.measure initial v(c2) at=10p
.measure carry v(c2) at=145p
.measure sum0 v(s0) at=145p
.measure sum1 v(s1) at=145p
.measure edge v(c2) rise=1 level=.35
.measure charge i(Vdd) integral
"""


def check_word(result):
    # 11 + 00 + 1 = 100. The delay and charge can agree between
    # methods even if the probes are attached to the wrong nodes.
    if not (abs(result["initial"]) < .02 and abs(result["carry"]-.7) < .02 and
            max(abs(result[name]) for name in ("sum0", "sum1")) < .02 and
            25e-12 < result["edge"] < 145e-12 and result["charge"] < 0):
        raise AssertionError(result)


def ripple_sweep(solve, compare, jobs):
    def check(case):
        corner, temp, shunt, ramp = case
        deck = ripple(True, shunt, ramp)
        try:
            bdf, trap = (solve(deck, method, temp, corner) for method in ("bdf", "trap"))
            for result in (bdf, trap):
                check_word(result)
            compare("trap", trap, {key: bdf[key] for key in ("edge", "charge")})
        except (AssertionError, subprocess.TimeoutExpired) as error:
            return f"{corner} {temp} °C, Rfeed={shunt}, ramp={ramp} ps: {str(error)[:220]}"

    cases = product(("tt", "ss", "ff"), (-40, 0, 25, 26, 27, 28, 85, 125),
                    ("100u", "50m"), (10, 7.5))
    with ThreadPoolExecutor(jobs) as pool:
        errors = [error for error in pool.map(check, cases) if error]
    if errors:
        raise SystemExit(f"{len(errors)} ripple comparisons failed\n" + "\n".join(errors[:5]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("process", type=Path, help="ASAP7 --all-corners kit with process.osdi")
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--ripple-sweep", action="store_true",
                        help="compare trap and BDF on 96 two-bit adder variants")
    parser.add_argument("--jobs", type=int, default=1, help="parallel ripple comparisons")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    root = args.process.resolve()
    module = root / "process.osdi"
    if sha256(module.read_bytes()).hexdigest() != MODULE:
        raise ValueError("expected the pinned CMG 107 module")

    def solve(deck, method, temp=25, corner="tt"):
        netlist = f'.lib "{root}/process.lib" {corner}\n.temp {temp}\nVdd vdd 0 .7\n' + deck + ".end\n"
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

    if args.ripple_sweep:
        return ripple_sweep(solve, compare, args.jobs)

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

    # During regeneration a sub-microvolt differential should grow
    # with unchanged polarity. Before saturation, doubling that drive
    # should nearly double the differential output for either polarity.
    def regenerate(diff, reverse):
        body = comparator(reverse, small_signal=diff)
        result = solve(body.replace(".tran ", ".tran rtol=1e-5 atol=1e-8 "), "bdf")
        late = result["high"] - result["low"]
        if not (0 < result["early"] < late < .14 and result["charge"] < 0):
            raise AssertionError(("regeneration", reverse, diff, result))
        return result

    def response(diff, check_trap=False):
        forward = regenerate(diff, False)
        swapped = regenerate(diff, True)
        expected = {key: forward[key] for key in ("low", "high", "charge")}
        compare(f"{diff:g} V input swap", swapped, expected)
        if check_trap:
            # Trap could stall at the clock corner for only one polarity.
            for reverse in (False, True):
                body = comparator(reverse, small_signal=diff)
                result = solve(body.replace(".tran ", ".tran rtol=2e-6 atol=1e-9 "), "trap")
                compare("trap regeneration", result, expected)
        return forward["early"], swapped["early"]

    for small, large in zip(response(5e-7), response(1e-6, check_trap=True)):
        if abs(large/small - 2) > .002:
            raise AssertionError(("small-signal scaling", small, large))

    # A tight transient can get stuck taking attosecond steps when
    # just one terminal vetoes the charge increments. Check against the
    # other integrator and the exact KCL identity on the second clock.
    def tight(body):
        return solve(body.replace(".tran ", ".tran maxsteps=20000 rtol=1e-7 atol=1e-10 "), "bdf")

    decision = tight(comparator(True))
    compare("tight comparator", decision, comp)
    # Xyce 7.10 ADMS Gear, 12.5 fs maximum step. See README.
    compare("Xyce comparator", decision, dict(edge=40.747947e-12, charge=-1.6684124e-15))
    result = tight(PUMP + """
.measure second i(Vphi2) integral
.measure start2 v(n2,b) at=0
.measure start4 v(n4,b) at=0
.measure end2 v(n2,b) at=1n
.measure end4 v(n4,b) at=1n
""")
    compare("tight pump", result, pump)
    compare("Xyce pump", result, dict(end=.91603809, charge=-5.182985e-15))
    charge = 20e-15*(result["end2"]-result["start2"] + result["end4"]-result["start4"])
    if not (abs(charge) > 1e-15 and abs(result["second"]-charge) < 1e-20):
        raise AssertionError((result, charge))

    direct = solve(ripple(False), "bdf")
    sensed = solve(ripple(True), "bdf")
    for result in (direct, sensed):
        check_word(result)
    compare("bdf", sensed, {key: direct[key] for key in ("edge", "charge")})

    # A projected current can leave a sub-picovolt residual in
    # the CMG contact constraint. Feeding it to trap as dQ/dt used
    # to stall Newton at the first edge, 80 ps before the probe.
    stack = """Va a 0 pulse(0 .7 20p 10p 10p 80p 250p)
Vb b 0 pulse(0 .7 40p 10p 10p 80p 250p)
Mp out b vdd vdd pmos_rvt nfin=3
Mn out a mid 0 nmos_rvt nfin=3
Mx mid b 0 0 nmos_rvt nfin=3
.tran 2p 200p
.measure mean v(out) avg
"""
    bare = solve(stack, "trap", temp=27)
    for method in ("sdirk2", "trap"):
        seen = solve(stack + ".measure rail i(Vdd) at=100p\n", method, temp=27)
        assert abs(seen["mean"]-bare["mean"]) < 2e-6, (method, bare, seen)
        if method == "sdirk2":
            leakage = seen["rail"]
            assert -1e-9 < leakage < -1e-12, seen
        else:
            assert abs(seen["rail"]-leakage) < 1e-13, (seen, leakage)

    # Trap can sustain alternating supply current on a smooth charge
    # trajectory. At 27 C the measured rail could drive the timestep
    # down to one clock tick in the middle of the input ramp.
    ripple_load = ripple(True)
    reference = solve(ripple_load, "bdf", temp=27)
    result = solve(ripple_load, "trap", temp=27)
    compare("trap", result, {key: reference[key] for key in ("edge", "charge")})


if __name__ == "__main__":
    main()
