"""Multi-file RC controls with independent wiring, unit and ownership checks."""
import gzip
import json
import math
from pathlib import Path
import tempfile

from mirch.spef import assemble, index_spef, read_assembly, read_spef


# Spell out the two launchers, receivers and the full ladder independently.
# Bypass both SPEF reading and host terminal binding in the reference deck.
MANUAL = """Xld d1 a vdd inv
Xls b1 q1 vdd inv
Xrd d2 b vdd inv
Xrs a1 q2 vdd inv
R1 a s 15
R2 s so 20
Cs s 0 5f
Co so 0 16f
Cnear so bi 8f
R3 bi b1 30
Cbi bi 0 15f
Cb b1 0 12f
R4 b t 25
R5 t to 40
Ct t 0 9f
Cto to 0 24f
Cfar to ai 12f
R6 ai a1 50
Cai ai 0 21f
Ca a1 0 20f
R7 so fa 180
R8 fa ai 220
R9 to fb 180
R10 fb bi 220
Cfa fa 0 60f
Cfb fb 0 60f
Cmid fa fb 120f
"""


def check_stack(folder, solve, invoke, rejects):
    spec = folder / "package.json"
    plan = json.loads(spec.read_text())
    net = read_assembly(spec)
    stitched = net.stitch("link")
    inc = (folder / "link.inc").read_text()
    assert stitched.deck == inc
    assert net.nets == ("ab", "ba")
    assert len(net.nodes) == 12 and len(net.pins) == 4
    assert net.aliases["bridge/west.O|pad"] == "westOut"
    assert net.aliases["west/send"] == "westOut"
    assert math.isclose(net.summary()["coupling_f"], 140e-15, rel_tol=1e-14)
    assert len(net.components) == 23
    assert invoke("spef", "--assemble", spec, "--list").splitlines() == ["ab", "ba"]
    manifest = json.loads(invoke("spef", "--assemble", spec, "--stitch", "link", "--json"))
    assert manifest["include"] == inc
    assert manifest["assembly"]["parts"]["west"]["corner"] == "min"
    assert manifest["assembly"]["parts"]["east"]["corner"] == "max"
    assert manifest["assembly"]["parts"]["bridge"]["units"]["*R_UNIT"] == 1000
    assert manifest["host_nodes"]["westOut"] == "Xlink."+net.nodes["westOut"]
    assert {c["part"] for c in manifest["components"]} == {"west", "bridge", "east"}

    host = (folder / "stack.cir").read_text()
    slot = '.include "link.inc"'
    plain = host.replace(slot, "")
    plain = (plain[:plain.index(".subckt die")] + MANUAL + plain[plain.index("Vdd vdd"):])
    plain = plain.replace("v(ab)", "v(a)")
    includes = [inc]
    for flags in (["--compact"], ["--reduce-hz", "10e9", "--error-f", "1e-18"]):
        row = json.loads(invoke("spef", spec, "--assemble", "--stitch", "link", "--json", *flags))
        assert row["assembly"] == manifest["assembly"]
        includes.append(row["include"])
    for reverse in (0, 1):
        param = f"opposite={reverse}"
        ref, _ = solve(plain, param, "tran.method=trap", "tran.rtol=1e-7", "tran.atol=1e-10")
        assert (ref["sample"] < .5) == bool(reverse), ref
        for code in includes:
            actual, _ = solve(host.replace(slot, code), param)
            assert abs(actual["receive"] - ref["receive"]) < 1e-14, (actual, ref)
            assert abs(actual["sample"] - ref["sample"]) < 5e-5, (actual, ref)

    parts = {key: read_spef(folder/row["path"], corner=row.get("corner")).extract()
             for key, row in plan["parts"].items()}
    joins, names = plan["joins"], plan["nets"]
    assert assemble(parts, joins, nets=names).subckt() == net.subckt()
    assert net.nodes["westIn"] == "n_westIn"
    reverse = assemble(dict(reversed(parts.items())), dict(reversed(joins.items())), nets=names)
    assert reverse.nodes == net.nodes and reverse.stitch("link").deck == inc
    rejects("case-only", lambda: assemble(parts, dict(joins, WESTIN=joins["westIn"])))
    rejects("case-only", lambda: assemble(dict(parts, WEST=parts["west"]), joins))
    rejects("unknown pin", lambda: assemble(parts, {"x": ["west/send", "west/outbound:1"]}))
    rejects("already joined", lambda: assemble(parts, dict(joins, x=joins["westIn"])))
    rejects("duplicate name", lambda: assemble(parts, {"x": ["west/send"]*2}))
    rejects("no exposed pin", lambda: assemble(parts, dict(joins, x=["west/tx:Z", "east/rx:A"])))
    rejects("different logical nets", lambda: assemble(parts, joins, nets=dict.fromkeys(names, "bus")))
    rejects("multiple names", lambda: assemble(parts, joins, nets=dict(names, **{"west/outbound": "s"})))
    for boundary in ("ports", "ground"):
        cut = read_spef(folder/"io.spef", corner="typ").extract("inbound", boundary=boundary)
        rejects("cut capacitors", lambda: assemble({"west": cut}, {}))

    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        index_spef(folder/"io.spef", root/"io.spefi")
        (root/"b.spef.gz").write_bytes(gzip.compress((folder/"interposer.spef").read_bytes()))
        for key, row in plan["parts"].items():
            row["path"] = "b.spef.gz" if key == "bridge" else "io.spefi"
        path = root/"stack.json"
        path.write_text(json.dumps(plan))
        assert read_assembly(path).stitch("link").deck == inc
        parts = plan["parts"]
        for cfg, error in [(dict(plan, join={}), "unknown assembly"),
                           (dict(plan, parts={"X": {"paths": "abc"}}), "unknown part"),
                           (dict(plan, parts={"X": dict(parts["east"], nets=[])}), "nonempty"),
                           (dict(plan, parts={"X": dict(parts["east"], hops=True)}), "hops"),
                           (dict(plan, parts={"X": dict(parts["east"], corner="slow")}), "corner"),
                           (dict(plan, parts={"X": {"path": "missing"}}), "part 'X'")]:
            path.write_text(json.dumps(cfg))
            rejects(error, lambda: read_assembly(path))
        path.write_text('{"parts": {"tx": 1, "tx": 2}}')
        err = json.loads(invoke("spef", "--assemble", path, "--json", code=1))["error"]
        assert err["code"] == "E_SPEF" and "repeated key" in err["message"]


def check_overlap(parse, solve, rejects):
    # Two chips, two pads at each interface. Both extractions report
    # coupling on the same pair of boundary nodes, in reverse order.
    def die(name, rev, value="50", plate=2):
        lines = ['*SPEF "IEEE 1481-1998"', "*C_UNIT 1 FF", "*R_UNIT 1 OHM",
                 "*NAME_MAP", f"*1 {name}", "*2 pad"]
        for pin, other in (("A", "B"), ("B", "A")):
            has_cap = (pin == "B") == rev
            lines += [f"*D_NET {pin} {value if has_cap else 0}", "*CONN",
                      f"*I *1:{pin} {'I' if rev else 'O'}", f"*I *2:{pin} B"]
            if has_cap:
                lines += ["*CAP", f"1 *{plate}:{pin} *{plate}:{other} {value}"]
            lines += ["*RES", f"1 *1:{pin} *2:{pin} 0", "*END"]
        return parse("\n".join(lines)+"\n").extract()

    parts = {"tx": die("d", False), "rx": die("s", True)}
    joins = {p: [f"tx/pad:{p}", f"rx/pad:{p}"] for p in "AB"}
    labels = {"tx/d:A": "swing", "tx/d:B": "victim", "rx/s:A": "other", "rx/s:B": "load"}
    host = """Vstim swing 0 pwl(0 0 10p 0 11p 1)
Rhold victim 0 1k
Cin other 0 1f
Cload load 0 100f
.tran to=50p rtol=1e-7 atol=1e-11
.measure peak v(victim) at=11p
"""
    key = dict(kind="C", between=["B", "A"])
    mirrors = dict(key, mirrors=["tx", "rx"])
    parallel = dict(key, parallel=["tx", "rx"])
    rejects("parallel or mirrors", lambda: assemble(parts, joins))
    alias = dict(parts, rx=die("s", True, plate=1))
    rejects("parallel or mirrors", lambda: assemble(alias, joins))
    assert assemble(alias, joins, overlaps=[mirrors]).subckt() == assemble(
        parts, joins, overlaps=[mirrors]).subckt()
    different = dict(parts, rx=die("s", True, "51"))
    rejects("inconsistent mirrored", lambda: assemble(different, joins, overlaps=[mirrors]))
    rejects("repeated overlap", lambda: assemble(parts, joins, overlaps=[mirrors, parallel]))
    rejects("needs exactly", lambda: assemble(parts, joins, overlaps=[dict(key, parallel=["tx"])]))
    for mode, cap in ((mirrors, 50), (parallel, 100)):
        net = assemble(parts, joins, overlaps=[mode])
        assert math.isclose(net.summary()["coupling_f"], cap*1e-15, rel_tol=1e-14)
        if mode == mirrors:
            assert net.omitted["cross_part_mirrors"] == 1
        # Cc * dVa/dt = (100 fF + Cc) * dVb/dt + Vb / 1 kΩ.
        expected = -cap*math.expm1(-1/(100+cap))
        for model in (net, net.compact(), net.reduce(25e9, error_f=1e-18)):
            answer, _ = solve(host+model.subckt()+model.instance(labels))
            assert abs(answer["peak"] - expected) < 1e-8, answer
            assert (answer["peak"] > .4) == (mode == parallel)

    # A strap cycle can close across three files. Eagerly merging
    # net names would also erase the two distinct finite bond drops.
    def strap(r, c=0):
        return parse(f"""*SPEF "IEEE 1481-1999"
*DESIGN_FLOW "NAME_SCOPE LOCAL" "PIN_CAP NONE"
*C_UNIT 1 FF
*R_UNIT 1 OHM
*D_NET link {c}
*CONN
*P top B
*P bottom B
*I test:X I
*CAP
1 test:X {c}
*RES
1 top bottom {r}
2 top test:X 0
*END
""").extract()

    loop = {"a": ["ab/top", "ca/bottom"], "b": ["bc/top", "ab/bottom"],
            "c": ["ca/top", "bc/bottom"]}
    cyclic = {n: strap(0) for n in ("ab", "bc", "ca")}
    ring = assemble(cyclic, loop)
    assert len(ring.assembly["redundant_shorts"]) == 1 and len(ring.components) == 5
    assert ring.assembly["parts"]["ab"]["design_flow"] == '"NAME_SCOPE LOCAL" "PIN_CAP NONE"'
    collapsed = assemble({"ab": strap(0)}, {"same": ["ab/top", "ab/bottom"]})
    assert len(collapsed.assembly["redundant_shorts"]) == 1 and len(collapsed.components) == 1
    rejects("shorted by joint", lambda: assemble({"ab": strap(3)}, {"same": ["ab/top", "ab/bottom"]}))
    rejects("bypassed", lambda: assemble(dict(cyclic, ab=strap(1)), loop))
    ends = {"a": ["lo/top", "hi/top"], "b": ["lo/bottom", "hi/bottom"]}
    pair = {"lo": strap(100, 20), "hi": strap(300, 20)}
    rs = dict(kind="R", between=["a", "b"], parallel=["lo", "hi"])
    cs = dict(kind="C", between=["a", "0"], mirrors=["hi", "lo"])
    rejects("parallel or mirrors", lambda: assemble(pair, ends, overlaps=[rs]))
    pair_net = assemble(pair, ends, overlaps=[rs, cs])
    assert sorted(c.value for c in pair_net.components if c.name.startswith("R")) == [100, 300]
    assert len([c for c in pair_net.components if c.name.startswith("C")]) == 1

    # An exposed port requires an explicit top-level name. Each
    # instance hierarchy still uses its own divider and delimiter.
    text = """*SPEF "IEEE 1481-1998"
*DIVIDER .
*DELIMITER |
*C_UNIT 1 FF
*R_UNIT 1 OHM
*D_NET route 0
*CONN
*P A I
*I first.cell|pin I
*RES
1 A first.cell|pin 100
*END
"""
    part = {"left": parse(text).extract()}
    rejects("nets label", lambda: assemble(part, {}).stitch())
    link = assemble(part, {}, nets={"left/route": "start"}).stitch()
    assert " start p1=port p2=Xleft.Xfirst.Xcell.pin" in link.deck
    assert link.nodes["left/A"] == "start"
