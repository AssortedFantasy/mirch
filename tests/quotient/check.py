"""Compare folded and full solves. No external Python packages required."""

import json
import math
import subprocess
import sys


def solve(binary, mode, deck):
    run = subprocess.run([binary, mode, "-"], input=deck, text=True, capture_output=True,
                         timeout=120)
    if run.returncode:
        raise AssertionError(f"{mode} failed {run.stderr} {run.stdout}")
    data = json.loads(run.stdout)
    assert data["status"] == "ok"
    return {k: v["value"] for k, v in data["results"].items()}, data["stats"]


def near(name, actual, expected, absolute=0, relative=0):
    assert math.isclose(actual, expected, rel_tol=relative, abs_tol=absolute), (
        f"{name} got {actual:.17g}, expected {expected:.17g}, abs={absolute}, rel={relative}")


def compare(binary, deck, before, after):
    control, base = solve(binary, "--generic", deck)
    result, stats = solve(binary, "--fold", deck)
    assert stats["original_unknowns"] == base["unknowns"] == before, (stats, base)
    assert stats["unknowns"] == after, stats
    assert result.keys() == control.keys()
    for name, value in result.items():
        near(name, value, control[name], relative=2e-4, absolute=1e-18)
    return result


def loads(count):
    return "".join(f"R{i} bus q{i} 1k\nC{i} q{i} 0 1p\n" for i in range(count))


def passive(count):
    return ("V1 in 0 pulse(0 1 1n 100p 100p 2n 10n)\n"
            "Rsrc in bus 20\n" + loads(count) +
            ".tran to=3n\n"
            f".measure voltage v(q{count-1}) at=2.1n\n"
            ".measure current i(V1) at=2.1n\n")


def passive_oracle(count, result):
    # Each resistor sees the voltage after all currents cross the shared 20 ohms.
    resistance = 1000 + 20 * count
    tau = resistance * 1e-12
    deficit = -tau / 1e-10 * math.expm1(-1e-10 / tau) * math.exp(-1e-9 / tau)
    near("voltage", result["voltage"], 1 - deficit, 5e-5)
    near("current", result["current"], -count * deficit / resistance, relative=5e-5)


def chains(count, changing=False, compressed=False):
    lines = [
        "VDD vdd 0 1.8",
        "Vin in 0 pulse(0 1.8 1n 100p 100p 1n 4n)",
        ".model n nmos (level=1 vto=0.45 kp=200u lambda=0.04)",
        ".model p pmos (level=1 vto=-0.45 kp=100u lambda=0.04)",
    ]
    indices = [count//2] if changing else [count-1, count//2]
    for i in (indices if compressed else range(count)):
        group = compressed and i == indices[0]
        if group:
            lines.append(f".parallel {count} vdd in" if changing else f".parallel {count-1} vdd")
        gate = "in" if changing or i == count // 2 else "0"
        for j in range(2):
            q = f"x{i}_{j}"
            lines += [f"Mn{q} {q} {gate} 0 0 n w=1u l=180n",
                      f"Mp{q} {q} {gate} vdd vdd p w=2u l=180n",
                      f"C{q} {q} 0 20f"]
            gate = q
        if group:
            lines.append(".endparallel")
    final = count//2 if changing and compressed else count-1
    lines += [
        ".tran to=3n rtol=0.0001 maxstep=10p",
        f".measure rise v(x{count//2}_1) rise=1 level=0.9",
        f".measure fall v(x{count//2}_1) fall=1 level=0.9",
        f".measure high v(x{count//2}_1) at=1.8n",
        f".measure last v(x{final}_1) at=1.8n",
        ".measure supply i(VDD) integral",
    ]
    return "\n".join(lines) + "\n"


def qualification():
    from race import names, rank
    grid = [("m", "bad"), ("m", "good"), ("n", "missing"), ("x", "stalled")]
    rows = [dict(engine=e, setting=s, repeat=i, errors=dict.fromkeys(names, 1.),
                 ns=1000 if s == "bad" else 5000, child_kib=5)
            for e, s in grid for i in range(2)]
    rows[1]["errors"]["supply"] = 1.01
    del rows[4]["errors"]["fall"]
    rows[7]["failure"] = "did not solve"
    summaries, winners = rank(grid, rows, 2)
    assert [s["passed"] for s in summaries] == [False, True, False, False]
    assert winners["m"]["setting"] == "good" and winners["n"] == winners["x"] is None
    assert rank(grid, rows[:3], 2)[1]["m"] is None
    rows[2]["errors"]["rise"] = math.nan
    assert rank(grid, rows, 2)[1]["m"] is None


def coupled(binary):
    from coupled import analytic, errors, fabric, split_capacitor

    n = 12
    deck = fabric(n)
    for mode, count in [("--fold", 5), ("--generic", n+3)]:
        values, stats = solve(binary, mode, deck)
        assert stats["unknowns"] == count, (mode, stats)
        delta = errors(values, analytic(n))
        assert max(delta.values()) < 1, (mode, delta)

    # Splitting a branch in half preserves exact charge. Even an extra
    # capacitor too small to change a binary64 sum removes that proof.
    compare(binary, split_capacitor(deck), n+3, 5)
    pair = deck.replace("R1 bus q1 1k", "R1 bus q1 2k\nRmore q1 bus 2k")
    compare(binary, pair, n+3, 5)
    compare(binary, deck + "Ctiny q1 q0 1e-40\n", n+3, n+3)

    # A one-ulp edit at the star center distinguishes q1. This distinction
    # must propagate along the chain of formerly silent coupling capacitors.
    changed = "Cmut1 q1 q0 " + str(math.nextafter(2e-15, math.inf))
    compare(binary, deck.replace("Cmut1 q1 q0 2f", changed), n+3, n+3)

    # Current between two equal-resistance receivers breaks symmetry.
    # Treat it as forcing even if both ends start in the same class.
    pair = """V1 in 0 1
R0 in bus 10
Ra bus a 1k
Rb b bus 1k
Rc bus c 1k
Rd d bus 1k
Ihit a b 1u
Ghit c d in 0 2u
.tran to=1n
.measure first v(b,a) at=1n
.measure second v(d,c) at=1n
"""
    values = compare(binary, pair, 7, 7)
    near("first", values["first"], .002, 1e-12)
    near("second", values["second"], .004, 1e-12)

    # A floating differential mode must not disappear into a common row.
    singular = """Ra a 0 1k
Rb b 0 1k
Gdrive b a b a -0.0005
I1 0 a 1u
.tran to=1n
.measure difference v(a,b) at=1n
"""
    for opt in ("--generic", "--fold"):
        p = subprocess.run([binary, opt, "-"], input=singular, text=True, capture_output=True)
        data = json.loads(p.stdout)
        assert p.returncode and data["solve"] == "failed", data


def nonlinear(binary):
    # Nonideal input and supply. Gates and sources stay explicit. All six
    # drains follow the same path across the entire switching event.
    deck = """Vdd vdd 0 1.8
Vin in 0 pulse(0 1.8 100p 50p 50p 500p 2n)
Rg in g 20
Rs vdd rail 5
.model n nmos (level=1 vto=.45 kp=200u lambda=.04 gamma=.2 cgs=1f cgd=2f)
.model p pmos (level=1 vto=-.45 kp=100u lambda=.04 cgs=1f cgd=2f)
.model dx d (is=1f)
"""
    for i in range(6):
        deck += f"""Mn{i} q{i} g 0 0 n w=1u l=180n
Mp{i} q{i} g rail rail p w=2u l=180n
R{i} rail q{i} 10k
C{i} q{i} 0 50f
D{i} 0 q{i} dx
"""
        if i:
            deck += f"Cmut{i} q{i-1} q{i} {i}f\n"
    deck += """Dlink q0 q4 dx
.tran to=1.5n rtol=1e-5 maxstep=5p
.measure edge v(q5) fall=1 level=.9
.measure low v(q0) at=500p
.measure high v(q2) at=1.4n
.measure supply i(Vdd) integral
.measure gate i(Vin) at=120p
"""
    values = compare(binary, deck, 12, 7)
    assert values["low"] < .2 and values["high"] > 1.75 and values["gate"] < 0, values
    compare(binary, deck.replace("Mn0 q0 g 0 0 n w=1u", "Mn0 q0 g 0 0 n w=2u"), 12, 12)
    compare(binary, deck.replace("D0 0 q0 dx", "D0 q0 0 dx"), 12, 12)

    # Thermal state, physics-law branch and their cached pin mappings
    # move when earlier receivers fold. Observe each directly.
    private = """Iload 0 bus pwl(0 0 1u .01)
Ra bus a 2k
Ca a 0 1n
Rb bus b 2k
Cb b 0 1n
Cc a b 1n
D1 bus 0 hot
.model hot d (is=1e-14 rth=325 cth=1u)
L1 bus t l0=10u isat=.1 rser=10
Rt t 0 1k
.tran to=1u maxstep=10n
.measure rise v(@D1[dt]) at=1u
.measure current i(L1) at=1u
.measure v v(b) at=1u
"""
    values = compare(binary, private, 6, 5)
    assert all(x > 0 for x in values.values())


def main(binary):
    qualification()
    coupled(binary)
    nonlinear(binary)
    passive_oracle(16, compare(binary, passive(16), 19, 4))

    # q0 and q1 stay synchronized with the ordinary copies despite
    # mutual capacitance. Only q2 starts with a different charge.
    deck = ("V1 bus 0 1\n" + loads(12).replace("C2 q2 0 1p", "C2 q2 0 1p ic=0.5") +
            "Cc q0 q1 0.1p\n"
            ".tran to=2n init=given\n"
            ".measure diff v(q2,q11) at=1n\n"
            ".measure supply i(V1) at=1n\n")
    result = compare(binary, deck, 14, 4)
    near("diff", result["diff"], 0.5 / math.e, 5e-5)
    near("supply", result["supply"], -11.5e-3 / math.e, relative=5e-5)

    # Input decks containing two independent sources with identical stimuli
    # must retain both currents. Alter one resistance by a single ulp.
    deck = ("V1 bus 0 1\nV2 alt 0 1\n" + loads(8).replace("R0 bus", "R0 alt")
            .replace("R1 bus q1 1k", "R1 bus q1 1000.0000000000001") +
            ".tran to=2n init=given\n"
            ".measure a i(V1) at=1n\n"
            ".measure b i(V2) at=1n\n")
    result = compare(binary, deck, 12, 7)
    near("a/b", result["a"] / result["b"], 7, 1e-9)

    # Current waveforms must retain their knot times, including a delayed outlier.
    deck = ("V1 bus 0 0.3\n.model ds d (is=1e-14 n=1.1)\n" + loads(5) +
            "".join(f"Ia{i} q{i} 0 pwl(0 0 1n 10u)\n"
                    f"Ib{i} q{i} 0 pulse(1u 3u {5+i//4}00p 50p 50p 2n 4n)\n"
                    f"D{i} q{i} 0 ds\nG{i} 0 q{i} bus 0 1u\n" for i in range(5)) +
            ".tran to=1.5n\n"
            ".measure diff v(q4,q3) at=1n\n"
            ".measure supply i(V1) at=1n\n")
    result = compare(binary, deck, 7, 4)
    assert result["diff"] > 0

    # Inductors with internal current unknowns stay distinct, even on shared rails.
    deck = ("V1 bus 0 1\n" + loads(3) +
            "La bus a 1n\nLb bus b 1n\nRa a 0 1k\nRb b 0 2k\n"
            ".tran to=1n\n.measure la i(La) at=1n\n.measure lb i(Lb) at=1n\n")
    result = compare(binary, deck, 9, 7)
    near("la", result["la"], 1e-3, 1e-12)
    near("lb", result["lb"], 0.5e-3, 1e-12)

    # Change one chain to switch, then switch every chain, observing total charge.
    single = compare(binary, chains(6), 16, 8)
    all_on = compare(binary, chains(6, True), 16, 6)
    assert single["last"] < 1e-3 and single["high"] > 1.799 and all_on["last"] > 1.799
    # At high transconductance, pivoting on the rail KCL instead of the
    # ideal source equation used to leave tiny false updates on quiet gates.
    huge, _ = solve(binary, "--generic", chains(10**6, compressed=True))
    near("large bank rise", huge["rise"], single["rise"], 1e-13)
    near("large bank charge", huge["supply"], single["supply"], relative=1e-3)
    assert single["supply"] < 0
    near("charge ratio", all_on["supply"] / single["supply"], 6, relative=1e-3)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "out/mirch")
