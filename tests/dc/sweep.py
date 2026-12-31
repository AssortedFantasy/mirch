"""A DC path is a sequence of physical solves, including at a branch change."""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

LATCH = Path(__file__).with_name("latch.cir")
FAMILY = Path(__file__).with_name("family.cir")


def check_dynamic_sources(ask):
    # At DC a differentiator is open and the integrator fixes mem at
    # 0.25 V. Every source edit must reach the stationary equations.
    for arg in ((), ("--generic",)):
        for load in ("", "C1 out 0 1n"):
            deck = f"""Iexc 0 out 1m
Rload out 0 1k
Bd out 0 I={{25p*ddt(v(out))}}
{load}
.dc Iexc 0 1m .5m
.measure vo v(out)
"""
            points = ask(deck, *arg)["sweep"]["points"]
            assert [p["results"]["vo"]["value"] for p in points] == [0., .5, 1.], points
        # Mix the two state types, both drive directions and a lossless
        # line whose DC equivalent shares the swept network.
        deck = """Iexc 0 out 1m
Vref ref 0 0
Rbias out ref 1k
Bi mem 0 V={idt(1e7*v(out,mem),.25)}
Ri out mem 4k
Bd out 0 I={25p*ddt(v(out))}
T1 out 0 rx 0 z0=300 td=10n
Rt rx 0 1k
.dc Iexc 1m -1m -.5m Vref 0 1 .5
.measure vo v(rx)
.measure vi v(mem)
"""
        pts = ask(deck, *arg)["sweep"]["points"]
        assert len(pts) == 15
        for point in pts:
            expected = (point["value"] + point["outer_value"]/1000 + .25/4000)/.00225
            assert abs(point["results"]["vo"]["value"]-expected) < 1e-12, point
            assert point["results"]["vi"]["value"] == .25, point


def check_zero_root(ask):
    # The inverse drive u(x) is strictly increasing and u(0)=0.
    # Rewire the same equation as a voltage law or split the lead.
    for load in ("Rs s x 1k\nB1 x 0 I={1u*(exp(v(x)/.026)-1)}",
                 "Ra s n 500\nRb n x 500\nB1 x 0 I={1u*(exp(v(x)/.026)-1)}",
                 "B1 x 0 V={v(s)-.001*(exp(v(x)/.026)-1)}\nRload x 0 1k"):
        for axis in ("1 0 -.5", "-.1 0 .05", "0 1 .5"):
            result = ask(f"""Vs s 0 0
{load}
.dc Vs {axis}
.measure q v(x)
""")
            for point in result["sweep"]["points"]:
                x = point["results"]["q"]["value"]
                u = x + .001*math.expm1(x/.026)
                assert math.isclose(u, point["value"], rel_tol=1e-10), point

    # The zero root is also exact here, but a nodeset selects the
    # nearby nonzero root. In the second circuit zero is singular.
    for factor in ("1", "v(x)"):
        result = ask(f"""B1 x 0 I={{1m*{factor}*v(x)*(v(x)-1e-18)}}
.nodeset v(x)=1e-12
.op
.measure q v(x)
""")
        assert math.isclose(result["results"]["q"]["value"], 1e-18, rel_tol=1e-8), result


def check_folds(ask):
    # x^3-x has turning points at ±1/sqrt(3), so either endpoint
    # beyond ±2/(3 sqrt(3)) has a unique root. At zero the history
    # selects -1 or +1. A fresh symmetric solve would find zero.
    for sign, prefix in ((1, ""), (-1, "Vref 0 0 .1 ")):
        end = sign*.384901
        row = ask(f"""Vin in 0 0
Vref ref 0 0
B1 x 0 i={{1e-5*(v(x)*v(x)*v(x)-v(x)-v(in))}}
.dc {prefix}Vin {-end} {end} {end}
.measure q v(x)
""")
        points = row["sweep"]["points"]
        assert len(points) == 3
        for p, bias in zip(points, (-end, 0, end)):
            assert p["outer_value" if prefix else "value"] == bias
            x = p["results"]["q"]["value"]
            assert abs(x**3-x-bias) < 2e-10, (x, bias)
            if bias:
                assert x*bias > 0
            else:
                assert abs(x+sign) < 1e-10
        assert points[-1]["seed"] == ("previous_row" if prefix else "previous")

    # x²+x >= -1/4. No real bias exists at the short final interval.
    # A solved midpoint or temporarily damped bias must never escape.
    row = ask("""Vin in 0 0
B1 x 0 i={.001*(v(x)*v(x)+v(x)-v(in))}
.dc Vin 0 -.26 -.3
.measure q v(x)
""", status="failed")
    grid = row["sweep"]
    assert row["error"]["code"] == "E_CONVERGENCE"
    assert row["error"]["dc"]["stage"] == "previous"
    assert (grid["failed_point"], grid["failed_value"]) == (2, -.26)
    assert [p["value"] for p in grid["points"]] == [0]


def check_family(binary, ask, reference):
    text = FAMILY.read_text()
    row = ask(text, "--record")
    grid = row["sweep"]
    assert row["record"]["experiment"]["sweep"] == {k:v for k,v in grid.items() if k != "points"}
    assert grid["source"] == "Vd" and grid["count"] == 25
    assert grid["outer"] == dict(source="Vg", unit="V", start=0, stop=1.2, step=.2, count=7)
    points = grid["points"]
    assert len(points) == 175 and row["stats"]["warm_starts"] == 174

    # Drive fresh .op cases independently, without inheriting the grid's
    # order, coordinates, seed, or device state.
    coords = [(i/20, j/5) for j in range(7) for i in range(25)]
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "cold.cir"
        path.write_text(text.replace(".dc Vd 0 1.2 .05 Vg 0 1.2 .2", ".op"))
        commands = "".join(f'{i} "{path}" Vd.dc={d} Vg.dc={g}\n'
                           for i,(d,g) in enumerate(reversed(coords)))
        proc = subprocess.run([binary, "--stream"], input=commands, capture_output=True,
                              check=True, text=True, timeout=15)
    cold = list(map(json.loads, proc.stdout.splitlines()))[::-1]
    for i, ((d,g), p, op) in enumerate(zip(coords, points, cold, strict=True)):
        assert abs(d-p["value"]) < 1e-15 and abs(g-p["outer_value"]) < 1e-15
        assert p["seed"] == ("initial" if not i else "previous" if i % 25 else "previous_row")

        # Integrate the inversion charge between the two terminals. This
        # form changes sign continuously when the test drain crosses s.
        def channel(x, s):
            delta = max(g-.45-s, 0)**2 - max(g-.45-x, 0)**2
            return .0005*delta*(1+.04*abs(x-s))

        # Both currents decrease with s. Bracket the unique resistor drop.
        lo, hi = 0., 1.2
        for _ in range(60):
            s = (lo+hi)/2
            if 200*(channel(d,s)+channel(1.2,s)) > s:
                lo = s
            else:
                hi = s
        for key, target, limit in (("drain",channel(d,s),1e-15),
                                   ("reference",channel(1.2,s),1e-15), ("source",s,1e-12)):
            for item in (p, op):
                actual = item["results"][key]["value"]
                assert abs(actual-target) < limit, (d,g,key,actual,target)
    assert points[-25]["results"]["drain"]["value"] < -33e-6
    if reference:
        compare_ngspice(reference, text, points)

    # A frozen case must also reject a patch to the outer source. A
    # non-swept edit, a failed patch and an undo must leave no stale bias.
    commands = f'a "{FAMILY}"\nb - Vref.dc=1.1\nc - Vg.dc=0\nd -\n'
    proc = subprocess.run([binary, "--stream", "--reuse"], input=commands, capture_output=True,
                          text=True, timeout=10)
    a,b,c,d = map(json.loads,proc.stdout.splitlines())
    assert a["sweep"] == grid == d["sweep"] and b["sweep"] != grid
    assert c["error"]["code"] == "E_OVERRIDE"

    # A singleton inner axis, descending currents and a mixed-unit grid.
    divider = """V1 in 0 0
I1 0 out 0
R1 in out 1k
.dc V1 .5 .5 .1 I1 1m -1m -1m
.measure tap v(out)
"""
    grid = ask(divider)["sweep"]
    assert grid["outer"]["unit"] == "A" and grid["count"] == 1
    assert [p["seed"] for p in grid["points"]] == ["initial","previous_row","previous_row"]
    assert [p["results"]["tap"]["value"] for p in grid["points"]] == [1.5,.5,-.5]
    axes = "V1 .5 .5 .1 I1 1m -1m -1m"
    reversed_grid = ask(divider.replace(axes, "I1 1m -1m -1m V1 1 .5 -.5"))["sweep"]
    assert [p["results"]["tap"]["value"] for p in reversed_grid["points"]] == [2,1,0,1.5,.5,-.5]
    # The compiled plan must refresh both drives. A fixed Jacobian
    # needs only one factor. Changing the active slope must invalidate it.
    for expr, power in (("2*v(out)",1), ("2*v(out)*v(out)",2)):
        packed = divider.replace(axes, "V1 0 1 .125 I1 -1m 1m .5m")
        packed += f"B1 copy 0 v={{{expr}}}\n.measure copy v(copy)\n"
        result = ask(packed)
        factors = result["stats"]["factors"]
        assert factors == 1 if power == 1 else factors > 1
        for p in result["sweep"]["points"]:
            tap = p["value"] + 1000*p["outer_value"]
            assert abs(p["results"]["copy"]["value"] - 2*tap**power) < 1e-12

    for bad, code in [("v1 0 1 1", "E_ANALYSIS"), ("R1 0 1 1", "E_ANALYSIS"),
                      ("Vmissing 0 1 1", "E_ANALYSIS"), ("I1 1 0 1", "E_RANGE"),
                      ("I1 0 99999.1 1", "E_RANGE"), ("I1 0 1 1 V2 0 1 1", "E_SYNTAX"),
                      ("I1 0 1", "E_SYNTAX")]:
        edited = divider.replace(axes, "V1 0 1 1 " + bad)
        assert ask(edited, status="invalid")["error"]["code"] == code, bad
    # Check the product before integer overflow or allocating a result.
    huge = divider.replace(axes, "V1 0 99999 1 I1 0 99999 1")
    assert ask(huge, status="invalid")["error"]["code"] == "E_RANGE"
    many = divider.replace(axes, "V1 0 999 1 I1 0 99 1")
    many += "".join(f".measure tap{i} v(out)\n" for i in range(10))
    assert ask(many, status="invalid")["error"]["code"] == "E_RANGE"
    pulse = divider.replace("I1 0 out 0", "I1 0 out pwl(0 0 1n 1m)")
    assert ask(pulse, status="invalid")["error"]["code"] == "E_ANALYSIS"

    # An empty solved state has no free nodes. The next point must not
    # report an off-state stack or lose the outer continuation.
    empty = ask("""I1 0 0 0
I2 0 0 0
.dc I1 0 1 1 I2 1 0 -1
.measure drive i(I1)
.measure other i(I2)
""")
    assert empty["stats"]["unknowns"] == 0 and empty["stats"]["newton"] == 0
    points = empty["sweep"]["points"]
    assert [p["seed"] for p in points] == ["initial","previous","previous_row","previous"]
    for p in points:
        assert p["results"]["drive"]["value"] == p["value"]
        assert p["results"]["other"]["value"] == p["outer_value"]

    # The last point fails in the second row. Only its predecessors exist.
    row = ask("""Vbias g ctrl 1
Vtrim ctrl 0 0
M1 d g 0 0 mn
.model mn nmos (vto=.5)
.dc Vbias 1 .75 -.25 Vtrim 0 -.25 -.25
.measure y v(d)
""", status="failed")
    grid = row["sweep"]
    assert row["error"]["code"] == "E_SINGULAR" and len(grid["points"]) == 3
    assert (grid["failed_point"],grid["failed_value"],grid["failed_outer_value"]) == (4,.75,-.25)
    assert "Vbias=0.75 V, Vtrim=-0.25 V" in row["error"]["message"]


def compare_ngspice(reference, text, points):
    # ngspice's Level 1 also models reverse junction leakage.
    deck = text.split(".measure")[0] + """.options reltol=1e-11 abstol=1e-17 vntol=1e-14 gmin=1e-17
.control
run
set numdgt=16
set wr_singlescale
wrdata result.txt v(d) v(g) i(vd) i(vref) v(s)
.endc
.end
"""
    with tempfile.TemporaryDirectory() as tmp:
        Path(tmp, "family.cir").write_text(deck)
        subprocess.run([Path(reference).resolve(), "-b", "-n", "family.cir"], cwd=tmp,
                       check=True, capture_output=True, timeout=10)
        lines = Path(tmp, "result.txt").read_text().splitlines()
    for line, p in zip(lines, points, strict=True):
        _, d, g, vd, ref, s = map(float, line.split())
        assert abs(p["value"]-d) < 1e-12 and abs(p["outer_value"]-g) < 1e-12
        r = p["results"]
        assert abs(r["drain"]["value"]+vd) < 2e-14, (d,g,vd,r)
        assert abs(r["reference"]["value"]+ref) < 2e-14, (d,g,ref,r)
        assert abs(r["source"]["value"]-s) < 5e-12, (d,g,s,r)


def check_stream_grid(binary):
    # At zero offset a matched copy must draw the programmed current.
    # At fixed bias the ratio is set by the channel length modulation.
    mirror = FAMILY.parents[1] / "mi_device" / "mirror.mi"
    request = "--dc offset -20mV 20mV 20mV bias 10uA 20uA 10uA"
    commands = f"""a "{mirror}" --experiment match
b - --experiment match {request}
c - --experiment match --dc offset 0V 1V 500mV bias 10uA 20uA 10mV
d - --experiment match bias.value=50uA --dc bias 10uA 20uA 10uA
e - --experiment match
f "{FAMILY}" --dc Vg 0 1 1
"""
    proc = subprocess.run([binary, "--stream", "--record", "--reuse"], input=commands,
                          capture_output=True, text=True, timeout=10)
    a,b,c,d,e,f = map(json.loads,proc.stdout.splitlines())
    assert a["results"] == e["results"] and e["record"]["experiment"]["analysis"] == "op"
    assert b["record"]["request"]["analysis"] == request.split()
    assert b["record"]["experiment"]["analysis"] == "dc"
    assert b["record"]["experiment"]["sweep"]["outer"]["unit"] == "A"
    assert [p["error"]["code"] for p in (c,d,f)] == ["E_UNIT","E_OVERRIDE","E_ANALYSIS"]
    assert len(b["sweep"]["points"]) == 6
    for p in b["sweep"]["points"]:
        r = p["results"]
        gate, offset = r["gate_bias"]["value"], p["value"]
        expected = -p["outer_value"] * (1+.04*(gate+offset)) / (1+.04*gate)
        assert abs(r["drain_offset"]["value"] - offset) < 1e-12
        assert abs(r["source_current"]["value"] - expected) < 1e-15

    # After even a partial solve the frozen operating point remains usable.
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "grid.cir"
        path.write_text("""Vbias g ctrl 1
Vtrim ctrl 0 0
M1 d g 0 0 mn
.model mn nmos (vto=.5)
.op
.measure gate v(g)
""")
        commands = f"""a "{path}" --ask "drain v(d)" --dc vbias 1 .75 -.25 Vtrim 0 -.25 -.25
b - --dc Vbias 1 .75 -.25
c - VTRIM.dc=1 --dc Vtrim 0 1 1
d - --dc Vtrim 0 1
e - --dc Vbias 1 0 -.25 VBIAS 1 0 -.25
f -
"""
        proc = subprocess.run([binary, "--stream", "--record", "--reuse"], input=commands,
                              capture_output=True, text=True, timeout=10)
    a,b,c,d,e,f = map(json.loads,proc.stdout.splitlines())
    assert a["solve"] == "failed" and a["sweep"]["failed_point"] == 4
    assert "drain" in a["sweep"]["points"][0]["results"]
    assert "outer" not in b["sweep"] and len(b["sweep"]["points"]) == 2
    assert [p["error"]["code"] for p in (c,d,e)] == ["E_OVERRIDE","E_OPTION","E_ANALYSIS"]
    assert f["results"]["gate"]["value"] == 1 and "sweep" not in f


def run(binary, reference=None):
    def ask(text, *args, status="ok"):
        p = subprocess.run([binary, "-", *args], input=text, capture_output=True,
                           text=True, timeout=10)
        row = json.loads(p.stdout)
        assert row["status"] == status and (p.returncode == 0) == (status == "ok"), p.stderr
        return row

    check_family(binary, ask, reference)
    check_folds(ask)
    check_zero_root(ask)
    check_dynamic_sources(ask)
    check_stream_grid(binary)

    divider = """Vin p 0 5
R1 p out 1k
R2 out 0 2k
C1 out 0 1p
.dc vIn 0 .3 .1
.measure out v(out)
.measure cap i(C1)
"""
    row = ask(divider, "--ask", "supply i(Vin)", "--record")
    grid = row["sweep"]
    assert row["record"]["experiment"]["sweep"] == {k:v for k,v in grid.items() if k != "points"}
    assert grid["unit"] == "V" and grid["source"] == "Vin"
    assert [p["value"] for p in grid["points"]] == [0, .1, .2, .3]
    for p in grid["points"]:
        r = p["results"]
        assert math.isclose(r["out"]["value"], p["value"]*2/3)
        assert math.isclose(r["supply"]["value"], -p["value"]/3000)
        assert r["cap"]["value"] == 0
    # A nonintegral interval shortens just the last step. The endpoints
    # still count against the limit and appear even for a sub-step span.
    for axis, count, end in [("0 .85 .02", 44, [.84, .85]),
                             (".85 0 -.02", 44, [.01, 0]),
                             ("0 1e-24 1", 2, [0, 1e-24]),
                             ("1.3 1 -.1", 4, [1.1, 1])]:
        grid = ask(divider.replace("0 .3 .1", axis))["sweep"]
        assert grid["count"] == len(grid["points"]) == count
        assert grid["points"][-1]["value"] == end[-1]
        assert math.isclose(grid["points"][-2]["value"], end[-2])
        for p in grid["points"]:
            assert math.isclose(p["results"]["out"]["value"], p["value"]*2/3)
    for bad, code in [("Vin 0 1 -1", "E_RANGE"), ("Vin 0 1 0", "E_RANGE"),
                      ("Vin 0 99999.1 1", "E_RANGE"), ("Vin 0 1 1e-6", "E_RANGE"),
                      ("Vin 1e16 10000000000000002 1", "E_RANGE"),
                      ("R1 0 1 .1", "E_ANALYSIS"), ("Vmiss 0 1 .1", "E_ANALYSIS"),
                      ("Vin 0 1 .1 extra", "E_SYNTAX")]:
        row = ask(divider.replace("vIn 0 .3 .1", bad), status="invalid")
        assert row["error"]["code"] == code, row
    row = ask(divider.replace("p 0 5", "p 0 pwl(0 5 1n 2)"), status="invalid")
    assert row["error"]["code"] == "E_ANALYSIS", row
    assert ask(divider, "Vin.dc=2", status="invalid")["error"]["code"] == "E_OVERRIDE"

    line = """I1 0 a 0
T1 a 0 b 0 z0=50 td=1n
R1 b 0 1k
.dc I1 1m -1m -.5m
.measure branch i(I1)
.measure read v(b)
"""
    grid = ask(line)["sweep"]
    assert grid["unit"] == "A" and len(grid["points"]) == 5
    for i, p in enumerate(grid["points"]):
        assert p["results"]["branch"]["value"] == .001*(1-i/2)
        assert p["results"]["read"]["value"] == 1-i/2

    # The rejected point has zero residual, but its Jacobian is singular.
    row = ask("""Vg g 0 1
M1 d g 0 0 mn
.model mn nmos (vto=.5)
.dc Vg 1 0 -.25
.measure y v(d)
""", status="failed")
    assert row["error"]["code"] == "E_SINGULAR" and row["error"]["dc"]["stage"] == "previous"
    assert (row["sweep"]["failed_point"], row["sweep"]["failed_value"]) == (3,.5)
    assert [p["value"] for p in row["sweep"]["points"]] == [1,.75]

    # No midpoint witness ever escapes as a seed on the next solve.
    stack = """Vdd vdd 0 1.8
Vg g 0 1
M1 vdd 0 m 0 mn
M2 m g 0 0 mn
.model mn nmos (vto=.45)
.dc Vg 1 0 -.25
.measure y v(m)
"""
    row = ask(stack, status="incomplete")
    points = row["sweep"]["points"]
    assert [p["results"]["y"]["status"] for p in points] == ["ok"]*3 + ["undetermined_dc"]*2
    assert points[-1]["seed"] == "after_cutoff" and points[-1]["dc_floating"] == ["m"]

    # The previous row's first point can be undetermined when its last
    # point is determined, or vice versa. Carry only a determined start.
    for sweep, seed in [("0 1 .25","after_cutoff"), ("1 0 -.25","previous_row")]:
        grid = stack.replace("1 0 -.25", sweep + " Vdd 1.8 1.7 -.1")
        assert ask(grid, status="incomplete")["sweep"]["points"][5]["seed"] == seed

    # At equal input and half supply one equilibrium is the symmetric
    # saddle. Two more are related by reflection about half supply.
    latch = LATCH.read_text()
    center = ask(latch, "lo=.9")["sweep"]["points"]
    assert len(center) == 1 and math.isclose(center[0]["results"]["q"]["value"],.9)

    def channel(gate, drain):
        over = max(gate-.45, 0.)
        active = min(over,drain)
        return .001*active*(over-active/2)*(1+.04*drain)

    paths = []
    for edits in [("hi=1.8",), ("lo=1.8", "hi=0", "step=-.01")]:
        row = ask(latch, *edits, "--ask", "i i(Mn1)")
        assert row["stats"]["warm_starts"] == 180
        path = row["sweep"]["points"]
        for i,p in enumerate(path):
            assert p["seed"] == ("previous" if i else "initial")
            q, qb = (p["results"][name]["value"] for name in ("q", "qb"))
            assert abs(channel(qb,q) - p["results"]["i"]["value"]) < 1e-14
            assert abs(channel(qb,q) - channel(1.8-qb,1.8-q) + .001*(q-p["value"])) < 1e-13
            assert abs(channel(q,qb) - channel(1.8-q,1.8-qb)) < 1e-13
        paths.append(path[90]["results"]["q"]["value"])
    assert paths[0] < .45 and paths[1] > 1.35 and math.isclose(sum(paths),1.8)

    # Each row ends high. Continuing down the first column instead
    # preserves the low equilibrium at 0.9 V, even though cold starts
    # there find the saddle. Traversing alternate rows backwards fails.
    shifted = latch.replace("Rdrive in", "Voff driver in 0\nRdrive driver")
    shifted = shifted.replace("{lo} {hi} {step}", "0 1.6 .01 Voff 0 .9 .3")
    points = ask(shifted)["sweep"]["points"]
    assert all(p["results"]["q"]["value"] > 1.35 for p in points[160::161])
    assert math.isclose(points[-161]["results"]["q"]["value"], paths[0])

    # Select either stored bit once. A supply sweep keeps the bit and
    # must not repeat the auxiliary pulls at each drive.
    memory = (LATCH.parents[1] / "prebias" / "nodeset.cir").read_text()
    for edits, sign in [((), 1), (("lo=.9", "hi=.1"), -1)]:
        row = ask(memory.replace(".op", ".dc Vdd 1 .8 -.05"), *edits)
        assert len(row["stats"]["nodeset"]) == 2 and row["stats"]["warm_starts"] == 4
        for point in row["sweep"]["points"]:
            assert math.isclose(point["results"]["bit"]["value"], sign*point["value"])
            assert abs(point["results"]["leakage"]["value"]) < 1e-14

    # Frozen edits change direction, a bad request must not poison the next one.
    commands = f'a "{LATCH}"\nb - lo=1.8 step=-.01\nc - Vin.dc=1\nd -\n'
    proc = subprocess.run([binary, "--stream", "--reuse"], input=commands, capture_output=True,
                          text=True, timeout=10)
    a,b,c,d = map(json.loads,proc.stdout.splitlines())
    assert a["sweep"] == d["sweep"] and c["error"]["code"] == "E_OVERRIDE"
    for row, target in zip((a,b), paths):
        assert math.isclose(row["sweep"]["points"][-1]["results"]["q"]["value"],target)


if __name__ == "__main__":
    run(*sys.argv[1:])
