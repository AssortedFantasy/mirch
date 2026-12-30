"""Exercise DC stack noise and recovery with a trusted ASAP7 all-corners kit."""

import argparse
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from models.osdi.build107 import MODULE


STACK = """VDD vdd 0 .7
VG vg 0 0
MN0 vdd vg a 0 nmos_sram l=21n nfin=2
MN1 a vg b 0 nmos_sram l=21n nfin=2
MN2 b vg c 0 nmos_sram l=21n nfin=2
MN3 c vg 0 0 nmos_sram l=21n nfin=2
.measure a v(a)
.measure b v(b)
.measure c v(c)
.measure supply i(VDD)
"""


def check_stack(solve):
    for temp in (-40, 25, 125):
        body = f".options temp={temp}\n" + STACK
        z, stats = solve(body)
        assert 0 < z["c"] < z["b"] < z["a"] < .7 and z["supply"] < 0, z
        if temp == -40:
            assert 0 < stats["dc_stack_update_V"] <= 1e-6, stats

        # Reconnect all three taps to voltage clamps. No stack voltage
        # can jitter now. Each clamp should supply current if forced
        # high and draw current if forced low (SPICE sign convention).
        for node in "abc":
            for step in (-2e-6, 2e-6):
                clamps = "".join(f"V{k} {k} 0 {z[k] + (step if k == node else 0)}\n"
                                 for k in "abc")
                forced, stats = solve(body + clamps + f".measure clamp i(V{node})\n")
                assert "dc_stack_update_V" not in stats, stats
                assert forced["clamp"] * step < 0, (temp, node, step, forced)

    # The wire carries less than a femtoamp at the slow corner. Its
    # tiny drop must survive common voltage jitter on the stack.
    def wired(ohms, supply=.7):
        stack = STACK.replace("MN3 c ", "MN3 tap ").replace("vdd 0 .7", f"vdd 0 {supply}")
        return f""".options temp=-40
{stack}Ra c mid {ohms}
Rb mid tap {ohms}
.measure ia i(Ra)
.measure ib i(Rb)
"""
    for corner in ("ss", "tt", "ff"):
        z, _ = solve(wired(.21), corner=corner)
        assert 0 < z["c"] < z["b"] < z["a"] < .7, z
        assert 0 < z["ia"] < 1e-14, z
        assert abs(z["ia"] - z["ib"]) <= math.sqrt(sys.float_info.epsilon) * (
            abs(z["ia"]) + abs(z["ib"])), z

    # Equal wire resistances conceal the contrast with the only
    # return through an off device. Keep the same branch on a sweep.
    points = solve(wired("10u"), sweep=".dc VDD .65 .75 .05")
    assert len(points) == 3, points
    for point in points:
        z = {k: v["value"] for k, v in point["results"].items()}
        assert 0 < z["c"] < z["b"] < z["a"] < .65 and z["ia"] > 0, z
        assert math.isclose(z["ia"], z["ib"], rel_tol=3e-8), z
        # A disconnected resistor must have no effect on the solution.
        check, _ = solve(wired("10u", point["value"]) + "Rextra n 0 1g\n")
        for node in "abc":
            assert abs(check[node] - z[node]) < 2e-6, (point, check)

    # A differential amplifier makes even sub-microvolt motion matter.
    # Keep the full update check when a stack tap controls another device.
    solve(".options temp=-40\n" + STACK + "Eamp sense 0 a b 1e6\n", strict=True)


def check_conducting_pair(solve):
    # Alternating gates on a five-high pulldown. Each strong channel
    # bridges two taps that must be free to move together.
    body = """VDD vdd 0 .7
MN0 vdd 0 a 0 nmos_sram l=20n nfin=3
MN1 a vdd b 0 nmos_sram l=20n nfin=3
MN2 b 0 c 0 nmos_sram l=20n nfin=3
MN3 c vdd d 0 nmos_sram l=20n nfin=3
MN4 d 0 0 0 nmos_sram l=20n nfin=3
.temp 25
.measure a v(a)
.measure b v(b)
.measure c v(c)
.measure d v(d)
"""
    for corner in ("ff", "tt", "ss"):
        z, _ = solve(body, corner=corner)
        assert 0 < z["c"] < z["a"] < .7, z
        for pin, peer in ("ab", "cd"):
            assert abs(z[pin] - z[peer]) < 1e-6, z
            for step in (-2e-6, 2e-6):
                # Force just one tap. A clamp on both would impose a
                # drain-source voltage and mask the common-mode error.
                forced, _ = solve(body + f"Vfix {pin} 0 {z[pin]+step}\n.measure clamp i(Vfix)\n",
                                  corner=corner)
                assert forced["clamp"] * step < 0, (corner, pin, step, forced)


def pass_chain(stages, rail, temp=27, driver=4, load=4):
    body = f""".temp {temp}
Vdd vdd 0 {rail}
Vin n0 0 0
Vsel sel 0 0
Mni selb sel 0 0 nmos_sram nfin={driver}
Mpi selb sel vdd vdd pmos_slvt nfin={driver}
"""
    fins = [(2, 4), (4, 4), (8, 4), (4, 8), (8, 4)]
    for i in range(stages):
        nf, pf = fins[i % len(fins)]
        body += f"""Mtn{i} n{i+1} sel n{i} 0 nmos_sram nfin={nf}
Mtp{i} n{i+1} selb n{i} vdd pmos_slvt nfin={pf}
"""
    return body + f"""Mn_o out n{stages} 0 0 nmos_sram nfin={load}
Mp_o out n{stages} vdd vdd pmos_slvt nfin={load}
.measure out v(out)
.measure gate v(n{stages})
"""


def check_pass_grid(solve):
    corners = ("ff", "tt", "ss")
    voltage = product(range(2, 8), corners, (-40, 25, 27, 85, 125), (.65, .7, .75, .8), [4], [4])
    width = product([5], corners, [27], [.8], (2, 3, 4, 8), (1, 2, 3, 5, 6, 7, 8))
    for case in [*voltage, *width]:
        stages, corner, temp, rail, driver, load = case
        body = pass_chain(stages, rail, temp, driver, load)
        try:
            z, _ = solve(body + ".measure supply i(Vdd)\n", corner=corner)
        except ValueError as e:
            raise ValueError(f"pass chain {case} {e}") from e
        assert 0 < z["gate"] < rail and .7*rail < z["out"] <= rail and z["supply"] < 0, (case, z)


def check_weak_gate(solve):
    # One unclocked pass gate feeds a nearly rail-biased inverter.
    body = """.temp 0
Vdd vdd 0 .763
Mni clkb 0 0 0 nmos_rvt nfin=3
Mpi clkb 0 vdd vdd pmos_rvt nfin=3
Mtn 0 0 m 0 nmos_rvt nfin=2
Mtp 0 clkb m vdd pmos_rvt nfin=2
Mno out m 0 0 nmos_rvt nfin=3
Mpo out m vdd vdd pmos_rvt nfin=3
.measure gate v(m)
.measure out v(out)
"""
    z, stats = solve(body, corner="tt")
    assert 0 < z["gate"] < .01 and .762 < z["out"] <= .763, z
    assert 0 < stats["dc_stack_update_V"] < 2e-9, stats
    for dv in (-2e-9, 2e-9):
        forced, _ = solve(body + f"Vfix m 0 {z['gate'] + dv}\n.measure clamp i(Vfix)\n",
                          corner="tt")
        assert forced["clamp"] * dv < 0, (z, forced)


def check_pass_chain(solve):
    # Both channels are off. The last tap also drives a live inverter.
    # Holding its output still during a gate correction can break KCL.
    for stages, rail in ((3, .8), (4, .75), (5, .8)):
        body = pass_chain(stages, rail)
        z, stats = solve(body, corner="ff")
        if stages == 4:
            assert abs(z["gate"] - .386839) < 2e-6 and abs(z["out"] - .734755) < 2e-6, z
        else:
            assert 0 < z["gate"] < .4 and .79 < z["out"] < .8, z
        assert 0 < stats["dc_stack_update_V"] <= 1e-6, stats
        # Clamping only the last tap leaves the rest of the chain free.
        # Above equilibrium the clamp must feed the tap and the inverter
        # output must fall. Both responses should reverse below it.
        for dv in (-2e-6, 2e-6):
            forced, _ = solve(body + f"Vfix n{stages} 0 {z['gate'] + dv}\n.measure clamp i(Vfix)\n",
                              corner="ff")
            assert forced["clamp"] * dv < 0 and (forced["out"] - z["out"]) * dv < 0, (z, forced)

        # Reverse the input. The high tap and low output settle normally.
        high, stats = solve(body.replace("Vin n0 0 0", f"Vin n0 0 {rail}"), corner="ff")
        assert high["gate"] > .7 and abs(high["out"]) < 1e-4, high
        assert "dc_stack_update_V" not in stats, stats


def check_rails(solve):
    # The low-voltage inverter drives one side of the differential
    # pull-down. Check polarity as well as separation of both outputs.
    for high in (False, True):
        z, _ = solve(f"""Vlo lo 0 .5
Vhi hi 0 .8
Vin in 0 {.5 if high else 0}
MpInv inv in lo lo pmos_rvt l=21n nfin=2
MnInv inv in 0 0 nmos_lvt l=21n nfin=2
Mn1 q in 0 0 nmos_lvt l=21n nfin=4
Mn2 qb inv 0 0 nmos_lvt l=21n nfin=4
Mp1 q qb hi hi pmos_rvt l=21n nfin=2
Mp2 qb q hi hi pmos_rvt l=21n nfin=2
.measure q v(q)
.measure qb v(qb)
.measure inv v(inv)
""", corner="tt")
        assert abs(z["inv"] - (0 if high else .5)) < 1e-4, z
        assert abs(z["q"] - (0 if high else .8)) < 1e-4, z
        assert abs(z["qb"] - (.8 if high else 0)) < 1e-4, z

    z, _ = solve("""Vdd hi 0 .7
Vclk clk 0 .7
Vdata data 0 0
MpPre dyn clk hi hi pmos_rvt l=21n nfin=3
MpOut out dyn hi hi pmos_rvt l=21n nfin=3
MnOut out dyn 0 0 nmos_rvt l=21n nfin=3
MpKeep dyn out hi hi pmos_rvt l=21n nfin=1
Mn1 dyn data mid 0 nmos_rvt l=21n nfin=3
Mn2 mid data foot 0 nmos_rvt l=21n nfin=3
MnFoot foot clk 0 0 nmos_rvt l=21n nfin=4
.measure dyn v(dyn)
.measure out v(out)
.measure foot v(foot)
""")
    assert abs(z["dyn"]-.7) < .001 and max(abs(z["out"]), abs(z["foot"])) < .001, z


def check_shifter(solve):
    def cell(lo, hi, fins):
        return f"""Vlo lo 0 {lo}
Vhi hi 0 {hi}
Vin in 0 0
MnInv inv in 0 0 nmos_rvt nfin=4
MpInv inv in lo lo pmos_sram nfin=4
Mn1 qb in 0 0 nmos_rvt nfin=8
Mn2 q inv 0 0 nmos_rvt nfin={fins}
Mp1 qb q hi hi pmos_sram nfin=1
Mp2 q qb hi hi pmos_sram nfin=2
.measure inv v(inv)
.measure q v(q)
.measure qb v(qb)
.measure supply i(Vhi)
"""

    # Mn1 is off. The inverter enables Mn2, then Mp1 pulls qb high.
    # Even the last successful static shunt draws far above leakage.
    body = cell(.5, .95, 4)
    z, _ = solve(body, corner="ff")
    assert abs(z["inv"] - .5) < 1e-5 and abs(z["q"]) < 1e-6, z
    assert abs(z["qb"] - .95) < 1e-5 and -1e-9 < z["supply"] < 0, z
    for step in (-1e-4, 1e-4):
        clamps = f'Vq q 0 {z["q"] + step}\nVqb qb 0 {z["qb"]}\n.measure clamp i(Vq)\n'
        forced, _ = solve(body + clamps, corner="ff")
        assert forced["clamp"] * step < 0, forced

    # This one stalls on the last reduction, to zero conductance.
    cold, _ = solve(cell(.42, .95, 3) + ".temp -40\n", corner="ff")
    assert abs(cold["q"]) < 1e-6 and abs(cold["qb"] - .95) < 1e-5, cold

    # With a weaker pull-down there are distinct roots. Retain the
    # existing cold result and the low-current root reached via a hint.
    weak = cell(.42, .7, 2) + ".temp -40\n"
    cold, _ = solve(weak, corner="ff")
    low, _ = solve(weak + ".nodeset v(q)=0 v(qb)=.7\n", corner="ff")
    assert cold["q"] > .6 and cold["qb"] < .1 and cold["supply"] < -1e-5, cold
    assert abs(low["q"]) < 1e-6 and abs(low["qb"] - .7) < 1e-5, low


def check_feedback(solve, kit):
    # An ideal amplifier can drive *outside* the supply range. Check
    # feedback, two independent diode balances and the troublesome sign.
    z, _ = solve(""".model d1 d (is=1e-15)
.model d8 d (is=8e-15)
Vdd hi 0 1.8
Mp1 x gate hi hi pmos_vtg w=2u l=180n
Mp2 a gate hi hi pmos_vtg w=2u l=180n
Mp3 b gate hi hi pmos_vtg w=2u l=180n
D1 x 0 d1
R1 a y 1200
D2 y 0 d8
R2 b z 6000
D3 z 0 d1
Eamp gate 0 x y -1000
.measure gate v(gate)
.measure x v(x)
.measure y v(y)
.measure z v(z)
.measure a v(a)
.measure b v(b)
""", library=kit.resolve() / "process.lib", corner="nom")
    assert z["gate"] < 0 and abs(z["gate"] + 1000*(z["x"]-z["y"])) < 1e-10, z
    vt = 300.15 * (1.380649e-23 / 1.602176634e-19)
    for top, bottom, ohms, sat in (("a", "y", 1200, 8e-15), ("b", "z", 6000, 1e-15)):
        current = (z[top]-z[bottom])/ohms
        assert abs(current - sat*math.expm1(z[bottom]/vt)) < 1e-15, z


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("process", type=Path)
    parser.add_argument("--free45", type=Path, help="also check the ideal gain feedback loop")
    parser.add_argument("--pass-grid", action="store_true", help="also sweep 444 off-state pass chains")
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    args = parser.parse_args()
    kit = args.process.resolve()
    module = kit / "process.osdi"
    if sha256(module.read_bytes()).hexdigest() != MODULE:
        raise ValueError("expected the pinned CMG 107 module")

    def solve(body, *, strict=False, library=kit / "process.lib", corner="ss", sweep=""):
        deck = f'.lib "{library}" {corner}\n{body}{sweep or ".op"}\n.end\n'
        proc = subprocess.run([args.mirch, "--osdi", module, "-"], input=deck, text=True,
                              capture_output=True, timeout=15)
        if not proc.stdout:
            raise ValueError(proc.stderr)
        row = json.loads(proc.stdout)
        if strict:
            if proc.returncode:
                assert row["error"]["code"] == "E_CONVERGENCE", row
            else:
                assert "dc_stack_update_V" not in row["stats"], row
            return
        if proc.returncode or row["status"] != "ok":
            raise ValueError(row.get("error", proc.stderr))
        if sweep:
            return row["sweep"]["points"]
        return {k: v["value"] for k, v in row["results"].items()}, row["stats"]

    check_stack(solve)
    check_conducting_pair(solve)
    check_pass_chain(solve)
    check_weak_gate(solve)
    if args.pass_grid:
        check_pass_grid(solve)
    probe = f'.lib "{kit}/process.lib" ss\n.options temp=-40\n{STACK}.op\n.end\n'
    report = subprocess.run([args.mirch, "bias", "--osdi", module, "--json", "-"],
                            input=probe, text=True, capture_output=True, timeout=15, check=True)
    bias = json.loads(report.stdout)
    assert 0 < bias["stats"]["dc_stack_update_V"] <= 1e-6, bias
    check_rails(solve)
    check_shifter(solve)
    if args.free45:
        check_feedback(solve, args.free45)


if __name__ == "__main__":
    main()
