"""Exercise the SPEF reader, native export, pin bindings and electrical behavior."""
import csv
import gzip
import io
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "python"))
import assembly
import compact
import reduced
import snapshot
import stitch
from mirch.spef import read_spef, SpefError

exe = Path(sys.argv[1]).resolve()
example = ROOT / "examples/spef"
source = (example / "pair.spef").read_text()
circuit = (example / "pair.cir").read_text()


def invoke(*args, text="", code=0):
    p = subprocess.run([exe, *args], input=text, text=True, capture_output=True, timeout=15)
    assert p.returncode == code, (args, p.returncode, p.stderr, p.stdout[:500])
    return p.stdout


def parse(text, **kw):
    return read_spef(io.StringIO(text), **kw)


def rejects(word, run):
    try:
        run()
    except SpefError as e:
        assert word in str(e), (word, e)
    else:
        raise AssertionError(f"accepted instead of reporting {word}")


def solve(deck, *args):
    row = json.loads(invoke("run", "-", "--json", *args, text=deck))
    assert row["status"] == "ok", row
    return {k: v["value"] for k, v in row["results"].items()}, row["stats"]["method"]


pair = parse(source)
w = pair.extract()
binding = {"top/rx:D1": "z", "B": "b", "A": "a", "top/rx:D0": "y"}
assert w.instance(binding, name="pair", instance="Xbus").strip() in circuit
assert w.nodes["top/rx:D1"] == "p4" and w.pins[1].cell == "sink"
assert pair.mirrors == 1 and len(w.components) == 5
assert math.isclose(pair.neighbors("lane[0]")["lane[1]"], 50e-15)
assert pair.extract("lane[1]", hops=1).subckt() == w.subckt()
rejects("missing", lambda: w.instance({"A": "a"}))
rejects("invalid", lambda: w.instance({**binding, "A": "a\n.end"}))
rejects("identifier", lambda: w.subckt("bad name"))
rejects("unknown net", lambda: pair.extract("Lane[1]"))
rejects("leaves", lambda: pair.extract("lane[1]"))
cut = pair.extract("lane[0]", boundary="ground")
assert cut.summary()["grounded_count"] == 1
assert math.isclose(cut.summary()["ground_f"], 150e-15)
assert len(cut.pins) == 2
# Repeated records on one side are parallel. On two sides match as multisets.
one = source.replace("2 *3:D1 *3:D0 50", "")
assert parse(one).extract().subckt() == w.subckt()
assert parse(one).extract("lane[1]", boundary="ground").grounded[0]["node"] == "top/rx:D1"
parallel = one.replace("2 *3:D0 *3:D1 50", "2 *3:D0 *3:D1 25\n3 *3:D1 *3:D0 25")
assert len(parse(parallel).extract().components) == 6
both = parallel.replace("1 *3:D1 100", "1 *3:D1 100\n2 *3:D1 *3:D0 25\n3 *3:D0 *3:D1 25")
assert parse(both).mirrors == 2
assert math.isclose(parse(both).extract().summary()["coupling_f"], 50e-15)

with tempfile.TemporaryDirectory() as folder:
    path = Path(folder, "paired lines.spef.gz")
    path.write_bytes(gzip.compress(source.encode()))
    assert invoke("spef", path, "--list").splitlines() == list(pair.nets)
    row = json.loads(invoke("--json", "spef", path, "--net", "lane[0]", "--hops", "1",
                            "--emit", "pair"))
    assert row["subckt"] == w.subckt("pair") and row["nodes"] == w.nodes
    assert source.splitlines()[row["components"][2]["line"] - 1] == "2 *3:D0 *3:D1 50"
    err = json.loads(invoke("spef", path, "--net", "lane[0]", "--emit", "pair",
                            "--json", code=1))
    assert err["solve"] == "not_run" and err["error"]["code"] == "E_SPEF"
    inc = invoke("spef", "-", "--emit", "pair", text=source)
    assert inc == (example / "pair.inc").read_text()
    Path(folder, "pair.inc").write_text(inc)
    deck = Path(folder, "pair.cir")
    deck.write_text(circuit)
    assert json.loads(invoke("run", deck, "--json"))["status"] == "ok"

# Common and differential modes have time constants R C and R (C + 2 Cx).
# For a linear ramp of duration d, the deficit beyond the ramp is
# exp(-(t-d)/tau) * tau/d * (1-exp(-d/tau)).
deck = circuit.replace('.include "pair.inc"', inc)
for same, tau in ((True, 100e-12), (False, 200e-12)):
    control = deck.replace("pulse(1 0", "pulse(0 1") if same else deck
    d = 1e-12
    edge = 10e-12 + d + tau*math.log(-2*tau/d * math.expm1(-d/tau))
    for mode in ("auto", "bdf", "sdirk2"):
        values, _ = solve(control, "tran.method="+mode)
        assert abs(values["edge"] - edge) < 2e-15, (edge, mode, values)

quiet = deck.replace("pulse(1 0 10p 1p 1p 2n 5n)", "0").replace(
    ".end\n", ".measure glitch v(z) max\n.end\n")
assert abs(solve(quiet)[0]["glitch"] - .125) < 2e-6

# Nonuniform meshed net, internal segment, custom delimiter, triplets,
# coordinate and explicit ideal short. 2k || 2k then a 1k load.
mesh = r"""*SPEF "IEEE 1481-1998"
*DELIMITER |
*C_UNIT 0.001 PF
*R_UNIT 10 OHM
*NAME_MAP
*1 u\/core
*2 DATA\[2\]
*D_NET *2 0:1:2
*CONN
*P top I
*I *1|A I *L 2
*N *2|1 *C 0 1
*CAP
1 *2|1 0:1:2
*RES
1 top *2|1 100:200:300
2 *2|1 top 100:200:300
3 *2|1 *1|A 0
4 *2|1 *1|A 0
5 top top 1
*END
"""
rejects("triplet", lambda: parse(mesh))
for corner, den in (("min", 1.5), ("typ", 2), ("max", 2.5)):
    rc = parse(mesh, corner=corner).extract()
    assert rc.pins[1].name == r"u\/core|A"
    assert rc.summary()["shorts"] == 1
    assert math.isclose(rc.summary()["ground_f"], (den-1.5)*2e-15)
    voltage, _ = solve(rc.subckt()+"Xw in y wires\nV1 in 0 1\nR1 y 0 1k\n.op\n.measure v v(y)\n")
    assert math.isclose(voltage["v"], 1/den), voltage
    # The min corner is purely resistive. For the other corners the
    # ramp leaves an exponential deficit at the end of the window.
    routed = rc.subckt()+"""Xw in y wires
V1 in 0 pulse(0 1 10p 1p 1p 2n 5n)
R1 y 0 1k
.tran to=15p
.measure crest v(y) max
"""
    tau = (den-1)*1000/den * (den-1.5)*2e-15
    deficit = -math.expm1(-1e-12/tau)*tau/1e-12*math.exp(-4e-12/tau) if tau else 0
    expected = (1-deficit)/den
    actual, method = solve(routed)
    assert method == "rc-mesh" and abs(actual["crest"]-expected) < 1e-12, (method, actual, expected)
    result = json.loads(invoke("skew", "-", "--extract", "--delay", "V1=0:5p", text=routed))
    assert result["stats"]["contracted_shorts"] == 1
    assert result["lower"] <= expected <= result["upper"], result
    branch = next(e.name for e in rc.components if e.name.startswith("V"))
    current, method = solve(routed+f".measure strap i(Xw.{branch}) at=15p\n")
    assert not method.startswith("rc-") and abs(current["strap"]-expected/1000) < 1e-8
    internal = rc.nodes[r"DATA\[2\]|1"]
    loop = routed.replace(".ends wires", f"Vextra p2 ./{internal} 0\n.ends wires")
    err = json.loads(invoke("run", "-", "--json", text=loop, code=1))["error"]
    assert err["code"] == "E_SINGULAR", err

for before, after, word in [
    ("*3:D1 *3:D0 50", "*3:D1 *3:D0 51", "conflicting"),
    ("*3:D1 100", "*3:D1 -1", "negative"),
    ("*3:D1 100", "*3:D1 nan", "decimal"),
    ("*3:D1 100", "*3:D1 1e999", "floating-point"),
    ("*3:D1 100", "*3:D1 1e-999", "floating-point"),
    ("*R_UNIT 1 KOHM", "*R_UNIT 1 MIL", "unsupported"),
    ("*5 *3:D1 1", "*5 *3:D0 1", "both"),
    ("*5 *3:D1 1", "*5 *3:D2 1", "resistive path"),
    ("*3:D1 100", "*999:D1 100", "undefined"),
    ("*D_NET *2", "*D_NET *1", "duplicate"),
    ("*RES", "*INDUC", "unsupported"),
    ("*END", "", "D_NET"),
    ("*3:D1 100", "*3:D1 100\n1 *5 10", "repeated"),
    ("*D_NET", "*R_NET", "unsupported"),
]:
    rejects(word, lambda: parse(source.replace(before, after, 1)).extract())


# A pin load is metadata even if it came from *PORTS. Changing a header
# total also must not turn it into an extra physical element.
loaded = parse(source.replace("*4 I\n", "*4 I *L 20\n").replace("*1 150", "*1 170"))
assert math.isclose(loaded.extract().pins[0].load_f, 20e-15)
assert loaded.extract().components == w.components
rejects("case-only", lambda: w.instance({**binding, "A": "B"}))
# A literal escaped bus delimiter is not the same as a bus index.
assert len(parse(source.replace("lane[1]", r"lane\[0\]")).nets) == 2
assert parse("/* comments\n*/\n" + source.replace("KOHM", "KOHM // ohms")).mirrors == 1
rejects("unterminated", lambda: parse(source + "/*"))
rejects("missing *END", lambda: parse(source.rsplit("*END", 1)[0]))
rejects("expected *D_NET", lambda: parse(source + "*R_NET other 0\n"))

# Parallel unequal routes force a numerical solve. Independent ramp
# modes no longer apply, so compare a second integration scheme.
irregular = deck.replace("R32 p1 p2 1000.0", "R32 p1 p2 500\nRextra p1 p2 1000")
values, method = solve(irregular)
assert method == "bdf", method
reference, method = solve(irregular, "tran.method=sdirk2")
assert method == "sdirk2" and abs(values["edge"] - reference["edge"]) < 2e-15
assert solve(irregular.replace("C39 p4 0 1e-13", ""))[1] == "sdirk2"
plate = irregular.replace("C30 p2 p4", "C30 p2 p3")
prescribed, method = solve(plate)
assert method == "rc-forest"
control, method = solve(plate, "tran.method=sdirk2")
assert method == "sdirk2" and abs(control["edge"] - prescribed["edge"]) < 2e-15

# A declaration in the host must never turn a private via into a rail.
ladder = parse("""*SPEF "IEEE 1481-1998"
*C_UNIT 1 FF
*R_UNIT 1 KOHM
*D_NET DATA 10
*CONN
*P A I
*I U1:D I
*CAP
1 DATA:1 10
*RES
1 A DATA:1 1
2 DATA:1 U1:D 1
*END
""").extract()
via = ladder.nodes["DATA:1"]
observed, _ = solve(ladder.subckt() + f""".global {via.upper()}
Xwire drv rx wires
V1 drv 0 1
Rload rx 0 1k
Vbias {via} 0 .9
.op
.measure at_rx v(rx)
.measure mid v(Xwire.{via})
.measure leak i(Vbias)
""")
assert math.isclose(observed["at_rx"], 1/3) and math.isclose(observed["mid"], 2/3)
assert abs(observed["leak"]) < 1e-18

# Exact subnetwork boundary when the far end is prescribed. A 10 ps
# ramp injects Cc*dV/dt for one ramp duration, then zero current.
exposed = pair.extract("lane[0]", boundary="ports")
assert exposed.outside == {"top/rx:D1": "lane[1]"}
assert not exposed.grounded and math.isclose(exposed.summary()["coupling_f"], 50e-15)
rejects("missing", lambda: exposed.instance({"A": "0", "top/rx:D0": "y"}))
port_cli = json.loads(invoke("spef", "-", "--emit", "cut", "--boundary", "ports",
                             "--net", "lane[0]", "--json", text=source))
assert port_cli["outside"] == exposed.outside
assert port_cli["pins"][-1]["kind"] == "boundary"
assert port_cli["pins"][1]["xy"] == [10, 20]
for network in (w, exposed, parse(parallel).extract("lane[0]", boundary="ports"),
                parse(both).extract("lane[0]", boundary="ports")):
    wiring = {"A": "0", "top/rx:D0": "y", "top/rx:D1": "z"}
    if network is w:
        wiring["B"] = "0"
    result, method = solve(network.subckt() + network.instance(wiring) + """V1 z 0 pulse(0 1 10p 10p 10p 2n 5n)
.tran to=250p rtol=1e-7 atol=1e-10
.measure peak v(y) at=20p
.measure tail v(y) at=170p
""")
    assert method == "rc-forest", method
    peak = -5*math.expm1(-10/150)
    assert abs(result["peak"]-peak) < 2e-6, result
    assert abs(result["tail"]-peak/math.e) < 2e-6, result
assert parse(one).extract("lane[1]", boundary="ports").outside == {"top/rx:D0": "lane[0]"}
external = parse(one.replace("2 *3:D0 *3:D1 50", "2 *3:D0 other:Y 50"))
assert external.extract(boundary="ports").outside == {"other:Y": None}

# The net claiming an internal endpoint may own neither copy of a
# coupling record. Grounding an outside endpoint must never hide a
# floating local charge. Test both source orders.
floating = one.replace("*P *5 I", "*P *5 I\n*N *2:1 *C 2 7").replace(
    "2 *3:D0 *3:D1 50", "2 *3:D0 *2:1 50")
head, a, b = floating.split("*D_NET")
for body in (floating, head+"*D_NET"+b+"*D_NET"+a):
    for mode in ("error", "ports", "ground"):
        rejects("resistive path", lambda: parse(body).extract(boundary=mode))
connected = parse(floating.replace("1 *5 *3:D1 1", "1 *5 *3:D1 1\n2 *2:1 *3:D1 .25"))
assert connected.owner["lane[1]:1"] == "lane[1]"
assert connected.extract().internal["lane[1]:1"].xy == (2, 7)
rejects("repeated *N", lambda: parse(floating.replace(
    "*N *2:1 *C 2 7", "*N *2:1 *C 2 7\n*N *2:1 *C 2 7")))
rejects("already a pin", lambda: parse(floating.replace("*N *2:1", "*N *5")))
rejects("both", lambda: parse(floating.replace("*N *2:1", "*N *3:D0")))
rejects("matching *P", lambda: parse(source.replace("*P *5 I", "")))
assert parse(source.replace("*PORTS", "*PORTS\nunused O")).extract().nodes == w.nodes
# Even if the typ columns match, a corrupt mirrored record must not
# change with the order in which the nets were encountered.
triplets = source.replace("*3:D0 *3:D1 50", "*3:D0 *3:D1 30:50:70").replace(
    "*3:D1 *3:D0 50", "*3:D1 *3:D0 30:50:90")
rejects("conflicting", lambda: parse(triplets, corner="typ"))

stitch.check(exe, example, pair, invoke, solve, rejects)

# A literal dot under another DIVIDER must never be mistaken for
# hierarchy after prefixing each instance with X.
for altered in (source.replace("top/rx", "top.Xrx"),
                source.replace("top/rx", "top").replace(":D0", ":Xrx.D0")):
    rejects("invalid native", lambda: parse(altered).extract().stitch())
with_dot = source.replace("top/rx", "top.rx").replace("*DIVIDER /", "*DIVIDER .")
assert "p2=Xtop.Xrx.D0(sink)" in parse(with_dot).extract().stitch().deck
override = {"instances": {"top.Xrx": "Xoverride"}}
assert "p2=Xoverride.D0(sink)" in parse(source.replace("top/rx", "top.Xrx")).extract().stitch(
    bindings=override).deck
case = source.replace("*3:D1", "Top/rx:D1")
rejects("distinct instances", lambda: parse(case).extract().stitch())

# An extracted net with a single terminal may vanish in one RC column.
lone = source+"""*D_NET z 0:1:2
*CONN
*I top/rx:Z O
*CAP
1 top/rx:Z 0:1:2
*END
"""
rejects("top/rx:Z' has no RC element", lambda: parse(lone, corner="min").extract().stitch())
assert "Xtop.Xrx.Z" in parse(lone, corner="typ").extract().stitch().deck

# Uniform and differential modes see 103 and 203 fF, respectively.
# Read the current in each SPEF record in its original orientation
# and repeat from the other side of the same mirrored capacitor.
with tempfile.TemporaryDirectory() as directory:
    folder = Path(directory)
    db = folder/"pair.spefi"
    invoke("spef", example/"pair.spef", "--index", db)
    schedule = folder/"schedule.json"
    schedule.write_text(json.dumps({"aggressors": {"V1": "lane[1]"},
                                    "independent": {"witness": {"time": 116e-12, "delays": {"V1": 0}}}}))

    def launched(tau):
        return 1+tau/10*math.expm1(-10/tau)*math.exp(-96/tau)

    common, differential = launched(154.5), launched(304.5)
    pins = ((common-differential)/2, (common+differential)/2)
    amps = [-pins[0]/1500, (1-pins[1])/1500]
    for k, path in enumerate((example/"pair.spef", db)):
        output = folder/f"segments{k}.csv"
        run = subprocess.run([sys.executable, ROOT/"bench/spef/snapshot.py", path, schedule,
                              "--binary", exe, "--wires-csv", output, "--charge-net", f"lane[{k}]"],
                             check=True, text=True, capture_output=True, timeout=15)
        report = json.loads(run.stdout)
        assert math.isclose(report["wire_loss_W"], 1000*sum(i*i for i in amps), rel_tol=1e-9)
        assert math.isclose(report["supplied_W"], amps[1], rel_tol=1e-9)
        charge = report["charge"]
        assert len(charge["neighbors"]) == 1
        transfer = (1-2*k)*50e-15*differential
        assert math.isclose(charge["from_neighbors_C"], transfer, rel_tol=1e-9)
        assert math.isclose(charge["from_driver_C"], pins[k]*103e-15-transfer, rel_tol=1e-9)
        with output.open(newline="") as stream:
            wires = list(csv.DictReader(stream))
        assert len(wires) == 2
        for i, wire in enumerate(wires):
            assert wire["net"] == f"lane[{i}]"
            assert math.isclose(float(wire["current_A"]), amps[i], rel_tol=1e-9)

snapshot.check(example, (source, one, parallel, both), invoke, rejects)
compact.check(example, parse, solve, invoke, rejects)
reduced.check(example, parse, solve, invoke, rejects)
assembly.check_stack(example/"stack", solve, invoke, rejects)
assembly.check_overlap(parse, solve, rejects)
