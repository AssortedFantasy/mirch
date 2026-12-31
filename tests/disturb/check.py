"""Check disturbed-node measurements and the equilibrium cut against independent circuits."""

import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

from bank import bank


def run(binary, deck, watches, *args, ok=True, level="0.6"):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "watch lists"
        path.write_text(watches)
        command = [binary, "--disturb", level, "--watch", path, *args, "-"]
        child = subprocess.run(command, input=deck, capture_output=True, text=True, timeout=30)
        result = json.loads(child.stdout)
        assert (child.returncode == 0) == ok, (child.stderr, result)
        return result


def close(key, value, expected, limit):
    assert math.isfinite(value) and abs(value-expected) <= limit, (
        f"{key} got {value}, expected {expected} within {limit}")


def main(binary):
    # A finite ramp injects an exactly solvable pulse via a coupling capacitor.
    # The terminal voltage has recovered by the time the experiment ends.
    victim = """Vrail vdd 0 1.2
Vdrive drive 0 pwl(0 1.2 80p 1.2 85p 0)
Rpull vdd q 10k
Cl q 0 2f
Cfeed drive q 6f
.tran to=500p maxstep=8p rtol=1e-4
.measure peak_current i(Vrail) min
.measure recovered v(q) at=500p
"""
    tau = 80e-12
    scale = 1.2 * 6 / 8 * tau / 5e-12
    peak = -scale * math.expm1(-5e-12/tau)
    first = 80e-12 - tau*math.log1p(-.6/scale)
    back = 85e-12 + tau*math.log(peak/.6)
    for options in [(), ("--generic",)]:
        data = run(binary, victim, "q", *options)
        d = data["disturb"]
        assert d["node"] == "q" and d["status"] == "crossing"
        close("first", d["time"], first, 1e-13)
        close("return", d["return_time"], back, 1e-13)
        close("peak", d["peak"], peak, 1e-4)
        close("peak_time", d["peak_time"], 85e-12, 1e-15)
        assert d["threshold_v"] == .6
        close("reference", d["initial_v"], 1.2, 1e-12)
        close("low", d["extremum_v"], 1.2-peak, 1e-4)
        close("current", data["results"]["peak_current"]["value"], -peak/10000, 1e-8)
        assert data["results"]["recovered"]["value"] > 1.19
    overshoot = victim.replace("0 1.2 80p 1.2 85p 0", "0 0 80p 0 85p 1.2")
    d = run(binary, overshoot, "Q")["disturb"]
    assert d["status"] == "clear" and "time" not in d and d["peak"] < 1e-9

    drop = "V1 y 0 pwl(0 1 1 .88 2 1)\n.tran to=2\n"
    for level, status in [(".11", "clear"), (".89", "crossing")]:
        d = run(binary, drop, "y", level=level)["disturb"]
        assert d["threshold_v"] == float(level) and d["status"] == status
        assert d["initial_v"] == 1 and d["extremum_v"] == .88
        close("drop", d["peak"], .12, 1e-12)
    fixed = "Vfixed rail 0 1.8\n"
    for deck, nodes, v in [(fixed+".tran to=2\n", "rail", 1.8),
                           (fixed+drop, "rail y", 1.8), (fixed+drop, "y rail", 1.)]:
        d = run(binary, deck, nodes, level="2")["disturb"]
        assert d["peak"] == 0 and d["initial_v"] == d["extremum_v"] == v, d

    # A 10 fs pole exhausts the explicit budget. Halfway up/down the
    # ramps, the capacitor lags by tau to within tau * exp(-50).
    stiff = """Vin in 0 pulse(0 1 2p 1p 1p 3p 1n)
R1 in out 10
C1 out 0 1f
.tran to=100p maxstep=5p maxsteps=2000 rtol=1e-3
"""
    direct = run(binary, stiff, "out", "--generic", level=".5")
    auto = run(binary, stiff, "out", level=".5")
    assert auto["disturb"] == direct["disturb"], auto
    assert auto["stats"]["steps"] == 2000 + direct["stats"]["steps"], auto
    close("stiff first", auto["disturb"]["time"], 2.51e-12, 1e-18)
    close("stiff return", auto["disturb"]["return_time"], 6.51e-12, 1e-18)
    short = run(binary, stiff.replace("=2000", "=16"), "out", ok=False, level=".5")
    assert short["error"]["code"] == "E_STEPS", short

    # A 1 V/ns ramp charges 1 pF. Its 1 mA vanishes when the ramp
    # stops, so the mirror also drops from 2 mA to zero at 1 ns.
    mirror = """V1 a 0 pwl(0 0 1n 1 2n 1)
C1 a 0 1p
F1 0 b V1 -2
R1 b 0 1k
.tran to=2n
.measure left i(F1) at=1n
.measure after i(F1) at=1.000000001n
.measure trip i(F1) fall=1 level=1m
.measure draw i(V1) at=1.000000001n
"""
    clamped = mirror.replace("R1 b 0 1k", "R1 b 0 1k\nD1 0 b clamp\n.model clamp d is=1f")
    for options in [(), ("--generic",)]:
        row = run(binary, mirror, "a", *options)
        close("known input crossing", row["disturb"]["time"], .6e-9, 1e-20)
        close("approaching mirror current", row["results"]["left"]["value"], .002, 1e-14)
        for key in ("after", "draw"):
            close(key, row["results"][key]["value"], 0, 1e-14)
        close("current cutoff", row["results"]["trip"]["value"], 1e-9, 1e-20)
        d = run(binary, mirror, "b", *options)["disturb"]
        close("initial output jump", d["time"], 0, 1e-20)
        close("loaded output", d["peak"], 2, 1e-12)
        close("output return", d["return_time"], 1e-9, 1e-20)

        # A nonlinear load lies outside the linear projection. Refuse
        # interpolation across the gap while preserving unrelated watches.
        row = run(binary, clamped, "a", *options, ok=False)
        assert row["solve"] == "ok" and row["status"] == "incomplete", row
        close("unaffected watch", row["disturb"]["time"], .6e-9, 1e-20)
        close("approaching mirror current", row["results"]["left"]["value"], .002, 1e-14)
        for key in ("after", "draw"):
            assert row["results"][key] == {"status": "unresolved_jump", "unit": "A"}, row
        assert row["results"]["trip"] == {"status": "uncertain_crossing", "unit": "s"}, row
        bad = run(binary, clamped, "b", *options, ok=False)
        assert bad["error"]["code"] == "E_UNRESOLVED" and "watch b" in bad["error"]["message"]

    # With known one-sided limits, preserve the initial DC reference.
    coil = """I1 0 a pwl(0 0 1 1 2 1)
L1 a 0 1
.tran to=2
.measure hit v(a) rise=1 level=.5
"""
    row = run(binary, coil, "a", level=".5")
    assert row["disturb"]["time"] == row["results"]["hit"]["value"] == 0, row
    assert row["disturb"]["return_time"] == 1 and row["disturb"]["peak"] == 1, row

    # Removing idle shifts every subsequent IR port. With s=t/(1 us),
    # C=(1+s) nF and drive=s V, (1+s) v' + 2v = s until s=1.
    # The remaining 1 us has a 2 us time constant and a fixed 1 V drive.
    ramp = """Ridle idle 0 1k
Vdrive in 0 pwl(0 0 1u 1)
Rload in out 1k
Cload out 0 c0=1n c1=2n t1=1u
Vref ref 0 1
.tran to=2u maxstep=50n rtol=1e-6 atol=1e-9
.measure turn v(out) at=1u
"""
    for options in [(), ("--generic",)]:
        data = run(binary, ramp, "idle out", *options)
        d = data["disturb"]
        assert d["fixed_watches"] == (0 if options else 1), d
        assert d["status"] == "clear" and d["node"] == "out", d
        close("capacitor ramp", data["results"]["turn"]["value"], 5/24, 1e-6)
        close("capacitor hold", d["peak"], 1 - 19/24 * math.exp(-.5), 1e-6)

    # A private thermal state moves with its diode. At eg=xti=0 and
    # I Rth = 1 K/V, the steady rise equals the numerical voltage drop.
    heated = """Ridle idle 0 1k
Iload 0 anode 1m
Dhot anode 0 junction
.model junction d is=1p n=1 eg=0 xti=0 rth=1k cth=1n
.tran to=1u maxstep=20n
.measure rise v(@Dhot[dt]) at=1u
"""
    data = run(binary, heated, "anode")
    k = 1.380649e-23 / 1.602176634e-19 * math.log1p(1e9)
    close("junction rise", data["results"]["rise"]["value"], 300.15*k/(1-k), 1e-8)
    assert data["results"]["rise"]["unit"] == "K"
    bad = run(binary, heated, "@Dhot[dt]", ok=False)
    assert bad["solve"] == "not_run" and bad["error"]["code"] == "E_WATCH"

    # Removing idle also shifts winding indices. M=1 mH, so the 1 A/ms
    # primary ramp induces 1 V through the secondary's 1 ms L/R response.
    linked = """Ridle idle 0 1k
I1 0 p PWL(0 0 1m 0 2m 1 3m 1)
K1 L1 L2 .5
L1 p 0 1m
L2 s 0 4m
L3 spare 0 1m
R2 s 0 4
.tran to=3m
.measure spare v(spare) at=1.5m
"""
    data = run(binary, linked, "idle s", level=".5")
    d = data["disturb"]
    assert d["fixed_watches"] == 1 and d["status"] == "crossing" and d["node"] == "s", d
    close("secondary hit", d["time"], (1+math.log(2))*1e-3, 1e-8)
    close("secondary peak", d["peak"], -math.expm1(-1), 1e-6)
    close("uncoupled winding", data["results"]["spare"]["value"], 0, 1e-12)

    # Quiet resistor and MOS domains have distinct width/load values.
    # Replace only a one-way gate. Coupling that gate back makes it dynamic.
    models = """.model n nmos (level=1 vto=.35 kp=200u)
.model p pmos (level=1 vto=-.35 kp=100u)
"""
    idle = "".join(f"Mn{i} s{i} 0 0 0 n w={i+1}u\nMp{i} s{i} 0 vdd vdd p\n"
                   f"R{i} s{i} a{i} {i+1}k\nC{i} a{i} 0 {i+2}f\n" for i in range(20))
    deck = victim + models + idle + """
Mout out a0 0 0 n
Moff out a0 vdd vdd p
Cout out 0 2f
Cin out drive 1f
.measure dc v(a5) at=90p
"""
    watch = " ".join(f"a{i}" for i in range(20)) + " q out"
    quiet = run(binary, deck, watch)
    assert quiet["disturb"]["fixed_watches"] == 20, quiet
    assert quiet["disturb"]["node"] == "q"
    close("rail", quiet["results"]["dc"]["value"], 1.2, 1e-14)
    data = run(binary, deck + "Cprobe a0 out .05f\n", watch)
    assert data["disturb"]["fixed_watches"] == 19, data
    full = run(binary, deck + "Cprobe a0 out .05f\n", watch, "--generic")
    close("feedback", data["disturb"]["peak"], full["disturb"]["peak"], 1e-4)

    # A moving source reaches Vds=0 as a reverse channel wakes up.
    # Two grids of embedded samples used to report *zero* before subdivision
    # at Vgd=Vto. Refine with the independent charge solver too.
    hidden = (Path(__file__).parent / "reversal.cir").read_text()
    for options in [(), ("--generic",)]:
        d = run(binary, hidden, "q", *options, level="10n")["disturb"]
        assert d["status"] == "crossing", d
        close("reverse pulse", d["peak"], 6.9257e-8, 2e-11)
        close("reverse hit", d["time"], 9.9995134e-10, 1e-15)

    # Capacitors form one connected bank. The default cut is an approximation
    # with a separate mathematical voltage budget. Numerical tolerances still
    # apply on each grid. Additional shared impedance must disable the bound.
    for source in (6, 3):
        grid, watches = bank(128, source=source)
        clipped = run(binary, grid, watches)["disturb"]
        entire = run(binary, grid, watches, "--no-cut")["disturb"]
        assert clipped["bounded_watches"] > 160
        assert 0 < clipped["spatial_bound_volts"] <= 1e-10
        assert clipped["solved_nodes"] < entire["solved_nodes"] / 2
        assert clipped["node"] == entire["node"] and clipped["status"] == entire["status"]
        close("clipped peak", clipped["peak"], entire["peak"], 1e-6)
        if source == 6:
            close("clipped time", clipped["time"], entire["time"], 1e-14)
        else:
            assert clipped["status"] == "clear"
    # A receiver with a small capacitor back to a neighboring primary is
    # no longer a pure follower. A weighted error bound still permits a
    # distant cut. Increase the feedback until that proof no longer holds.
    grid, watches = bank(128)
    weak = grid + "Creverse z51 a52 0.001f\n"
    clipped = run(binary, weak, watches)["disturb"]
    entire = run(binary, weak, watches, "--no-cut")["disturb"]
    assert clipped["bounded_watches"] > 160 and clipped["node"] == entire["node"]
    close("weak feedback", clipped["peak"], entire["peak"], 1e-6)
    bridge = grid + "Creverse z51 a52 0.1f\n"
    clipped = run(binary, bridge, watches)["disturb"]
    entire = run(binary, bridge, watches, "--no-cut")["disturb"]
    assert clipped["time_weight_exponent"] > 0 and clipped["bounded_watches"] > 100
    close("weighted feedback", clipped["peak"], entire["peak"], 1e-6)
    close("weighted timing", clipped["time"], entire["time"], 1e-14)
    strong = grid + "Creverse z51 a52 1f\n"
    assert "spatial_bound_volts" not in run(binary, strong, watches)["disturb"]
    # Feedback at every site defeats a radius grown from all coupled
    # followers. A path comparison using only real inputs still localizes.
    for feedback in (.001, .02):
        grid, watches = bank(256, feedback=feedback)
        clipped = run(binary, grid, watches)["disturb"]
        entire = run(binary, grid, watches, "--no-cut")["disturb"]
        assert clipped["spatial_method"] == "paths" and clipped["bounded_watches"] > 300
        assert clipped["node"] == entire["node"] and clipped["status"] == entire["status"]
        assert 0 < clipped["spatial_bound_volts"] <= 1e-10
        close("distributed feedback", clipped["peak"], entire["peak"], 1e-6)
        close("distributed timing", clipped["time"], entire["time"], 1e-14)
        close("distributed return", clipped["return_time"], entire["return_time"], 1e-14)
    # A constant model overlap must behave like the same capacitors
    # expanded onto the physical gate, source and drain pins.
    grid, watches = bank(256)
    intrinsic = grid.replace("lambda=.04)", "lambda=.04 cgs=.1f cgd=.01f)")
    expanded = grid
    for line in grid.splitlines():
        if line.startswith("M"):
            name, drain, gate, source = line.split()[:4]
            expanded += f"Cs{name} {gate} {source} .1f\nCd{name} {gate} {drain} .01f\n"
    clipped = run(binary, intrinsic, watches)["disturb"]
    entire = run(binary, expanded, watches, "--no-cut")["disturb"]
    assert clipped["bounded_watches"] > 300 and clipped["node"] == entire["node"]
    close("model overlap", clipped["peak"], entire["peak"], 1e-6)
    close("overlap timing", clipped["time"], entire["time"], 1e-14)
    # More than 200 hops push distant rates into subnormal range.
    grid, watches = bank(512)
    entire = run(binary, grid, watches, "--no-cut")
    clipped = run(binary, grid, watches)
    assert entire["stats"]["method"] == "disturb-bs32"
    close("subnormal tail", entire["disturb"]["peak"], clipped["disturb"]["peak"], 1e-6)
    for args in [dict(shared=True), dict(coupling=3)]:
        grid, watches = bank(32, **args)
        data = run(binary, grid, watches)
        assert "spatial_bound_volts" not in data["disturb"]
        baseline = run(binary, grid, watches, "--generic")
        assert baseline["disturb"]["status"] == data["disturb"]["status"]
        close("uncut peak", data["disturb"]["peak"], baseline["disturb"]["peak"], 1e-4)

    # Removing an unanchored or contradictory DC group would conceal a failed solve.
    bad = run(binary, victim + "Cfloat victim 0 1f\n", "victim", ok=False)
    assert bad["solve"] == "failed", bad
    for watches in ("", "bad", "q Q", "q\n\x1a\nbad"):
        bad = run(binary, victim, watches, ok=False)
        assert bad["solve"] == "not_run" and bad["error"]["code"] == "E_WATCH"
    stuck = run(binary, "Rq q 0 1k\nCq q 0 1f\n.tran to=10n\n", "q")
    d = stuck["disturb"]
    assert d["fixed_watches"] == 1 and d["status"] == "clear" and d["peak"] == 0


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "out/mirch")
