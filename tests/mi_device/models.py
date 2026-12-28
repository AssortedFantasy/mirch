"""Compare checked physical bindings with equivalent native compact MOS decks."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
NATIVE = HERE.parents[1] / "models" / "mixed" / "buffer.cir"
TYPED = HERE / "buffer.mi"


class Runner:
    def __init__(self, folder, args):
        self.folder = folder
        self.cmd = [args.mirch.resolve()]
        if args.osdi:
            self.cmd += ["--osdi", args.osdi.resolve()]

    def run(self, *args, batch=None, failure=False):
        flags = ["--batch", "--reuse"] if batch else []
        cmd = self.cmd + flags + list(args)
        p = subprocess.run(cmd, text=True, input=batch or "", cwd=self.folder,
                           capture_output=True, timeout=30)
        if p.returncode != int(failure):
            raise ValueError(f"{cmd} {batch} exited {p.returncode}\n{p.stderr[:500]}\n{p.stdout[:500]}")
        rows = list(map(json.loads, p.stdout.splitlines()))
        if batch:
            assert [r["case"] for r in rows] == [s.split()[0] for s in batch.splitlines()], rows
            return rows
        assert len(rows) == 1, rows
        return rows[0]

    def results(self, *args):
        return measurements(self.run(*args))

    def replay(self, path, cases, *args):
        # Invalid edits interleave with geometry changes and baseline restores.
        batch = "".join(f"row{i} {json.dumps(str(path)) if not i else '-'} {edit}\n"
                        for i, (edit, _) in enumerate(cases))
        rows = self.run(*args, batch=batch, failure=True)
        for row, (edit, expected) in zip(rows, cases, strict=True):
            if isinstance(expected, str):
                assert row["status"] == "invalid" and row["solve"] == "not_run", (edit, row)
                assert row["error"]["code"] == expected, (edit, row)
            else:
                same(measurements(row), expected, edit)


def measurements(record):
    assert record["status"] == "ok", record
    return record["results"]


def same(actual, expected, edit):
    assert actual.keys() == expected.keys(), (edit, actual.keys(), expected.keys())
    for key, result in actual.items():
        assert result == expected[key], (edit, key, result, expected[key])


def mixed(r):
    native = NATIVE.read_text()
    # Four signed rail and voltage observations, with both AC quadratures.
    ac = "\n".join("Vin in 0 0.41 ac 1" if line.startswith("Vin ") else line
                   for line in native.partition(".tran")[0].splitlines()) + "\n.ac freq=1G\n"
    for name, expr in [("mid", "v(mid)"), ("out", "v(out)"),
                       ("bulk", "i(Vbulk)"), ("fin", "i(Vfin)")]:
        for metric in ("real", "imag"):
            ac += f".measure {name}{metric} {expr} {metric}\n"
    (r.folder / "response.cir").write_text(ac)
    response = ["--experiment", "response"]
    switching = ["--experiment", "switching"]
    reference = r.results("response.cir")
    typed = r.results(TYPED, *response)
    same(typed, reference, "response")
    baseline = r.results(TYPED, *switching)
    same(baseline, r.results(NATIVE), "switching")
    # Previously Newton collapsed to one ULP past the first input edge.
    tight = r.results(TYPED, *switching, "tran.maxstep=250fs", "tran.rtol=1e-6", "tran.atol=1nV")
    same(tight, r.results(NATIVE, "tran.maxstep=250f", "tran.rtol=1e-6", "tran.atol=1n"),
         "switching refinement")
    for key, item in baseline.items():
        limit = 1e-13 if item["unit"] == "s" else 5e-18
        assert abs(item["value"] - tight[key]["value"]) < limit, (key, item, tight[key])

    # Reusing model cards between cases must still rebuild device setups
    # at a changed temperature. AC and transient use the same thermal input.
    corners = []
    for celsius, kelvin in [(-40, "233.15"), (25, "298.15"), (125, "398.15")]:
        (r.folder / "corner.cir").write_text(f".temp {celsius}\n" + ac)
        at_temp = r.results("corner.cir")
        assert at_temp != reference
        corners.append((f"tone.temperature={kelvin}K", at_temp))
    r.replay(TYPED, [
        ("", reference), *corners, ("ac.temperature=300.15K", reference),
        ("tone.temperature=25C", "E_UNIT"), corners[0],
        ("ac.temperature=-1K", "E_RANGE"), ("", reference),
    ], *response)
    # Bulk and FinFET models both insert private nodes. Retune and change
    # temperature in both directions, checking the two signed rail currents.
    edits = ["tone.freq=1GHz", "ac.freq=120MHz", "tone.freq=120MHz tone.temperature=398.15K",
             "tone.freq=1GHz tone.temperature=398.15K", "tone.freq=1GHz"]
    rows = r.run(*response, batch="".join(
        f'{i} "{TYPED if not i else "-"}" {edit}\n' for i, edit in enumerate(edits)))
    for i, (edit, row) in enumerate(zip(edits, rows, strict=True)):
        assert (row["stats"]["newton"] == 0) == (i in (1, 3)), row
        fresh = r.results(TYPED, *response, *edit.split())
        result = measurements(row)
        for k, item in fresh.items():
            limit = 1e-17 if item["unit"] == "A" else 1e-13
            assert math.isclose(result[k]["value"], item["value"], rel_tol=1e-11, abs_tol=limit), (edit, k, row)
    (r.folder / "hot.cir").write_text(".temp 125\n" + native)
    hot = r.results(TYPED, *switching, "tran.temperature=398.15K")
    assert hot != baseline
    same(hot, r.results("hot.cir"), "hot switching")

    info = r.run("--inspect", TYPED, *response)
    devices = {d["name"]: d for d in info["devices"] if "level" in d}
    private = {key: d["internal_nodes"] for key, d in devices.items()}
    assert {k: len(v) for k, v in private.items()} == {
        "dut.bn": 2, "dut.bp": 2, "dut.fn": 3, "dut.fp": 3
    }, private
    assert len({node for group in private.values() for node in group}) == 10, private
    for name, d in devices.items():
        assert d["model"].startswith("process."), d
        assert "cards/buffer.cir:" in info["occurrences"][name]["definition"]
        assert all(node.startswith("@" + name + "[") for node in d["internal_nodes"])
    assert info["bindings"]["dut.bp.w"]["dependencies"] == ["dut.width"]

    edited = r.results("response.cir", "Mbp.w=3u", "Mbn.w=1.5u", "Mfp.nfin=7")
    assert edited != reference
    r.replay(TYPED, [
        ("", reference), ("dut.width=1.5um dut.fp.nfin=7", edited),
        ("dut.fn.l=0.1nm", "E_OSDI"), ("", reference),
        ("dut.fp.nfin=7nm", "E_UNIT"), ("dut.fp.nfin=0", "E_RANGE"),
        ("dut.bn.w=1500nm dut.bp.w=3um dut.fp.nfin=7", edited),
        ("dut.bn.l=1V", "E_UNIT"), ("", reference),
    ], *response)


def bins(r):
    # Both cards cover the shared boundary. Geometry selection uses total
    # drawn width, even with two fingers and a multiplier.
    first = ".model ch.1 nmos (level=54 version=4.8.3 wmin=500n wmax=1u lmin=100n lmax=300n vth0=.3)"
    second = ".model ch.2 nmos (level=54 version=4.8.3 wmin=1u wmax=2u lmin=100n lmax=300n vth0=.8)"
    (r.folder / "bins.lib").write_text(first + "\n" + second + "\n")
    checked = '''models fab from "bins.lib"
component Cell(d, g; width=1um) {
    fet = MOS(d=d, g=g, s=0, b=0, model=fab.ch, w=width, l=180nm, nf=2, m=2,
              ad=0.1[um^2], as=0.09[um^2], pd=1.2um, ps=1.1um,
              nrs=1, nrd=1, sa=300nm, sb=300nm, sc=1um, sd=300nm)
}
net d, g
source = V(d, 0, 1V)
drive = V(g, 0, 1V)
cell = Cell(d=d, g=g)
bias = op()
id = bias.i(source.p)
'''
    (r.folder / "bins.mi").write_text(checked)
    native = """.include bins.lib
Vd d 0 1
Vg g 0 1
M1 d g 0 0 ch w=1u l=180n nf=2 m=2 ad=.1p as=.09p pd=1.2u ps=1.1u nrs=1 nrd=1 sa=300n sb=300n sc=1u sd=300n
.op
.measure id i(Vd)
"""
    (r.folder / "bins.cir").write_text(native)
    edits = []
    for nm in (500, 999, 1000, 1001, 2000):
        edit = f"cell.width={nm}nm"
        name = "ch.1" if nm < 1000 else "ch.2"
        native_edit = f"M1.w={nm}n"
        info = r.run("--inspect", "bins.mi", edit)
        fet = info["devices"][-1]
        assert fet["model"] == "fab." + name, (edit, fet)
        assert info["occurrences"]["cell.fet"]["definition"].endswith(f"bins.lib:{name[-1]}:1")
        direct = r.run("--inspect", "bins.cir", native_edit)["devices"][-1]
        for key in ("w", "l", "parameters", "vth0", "level", "version"):
            assert fet[key] == direct[key], (edit, key, fet, direct)
        # Also compare against a deck naming this exact card. Sharing a
        # family resolver alone could make the same wrong choice twice.
        (r.folder / "explicit.cir").write_text(native.replace("0 ch w=", f"0 {name} w="))
        pinned = r.results("explicit.cir", native_edit)
        same(r.results("bins.mi", edit), pinned, edit)
        edits.append((edit, pinned))
    assert edits[1][1]["id"]["value"] < edits[2][1]["id"]["value"]
    r.replay("bins.mi", [*edits, ("cell.fet.w=2.1um", "E_BIN"), edits[2],
                        ("cell.fet.ad=100nm", "E_UNIT"), ("cell.fet.nf=1.5", "E_RANGE"),
                        ("cell.fet.ps=-1nm", "E_RANGE"), ("cell.fet.m=0", "E_RANGE"),
                        ("cell.width=900nm cell.fet.w=1um", edits[2][1]), edits[0]])

    # A width cut must block only the requested direction. The checked
    # length derivative is well-defined on this same device and card.
    def partial(deck, *args, crosses=False):
        cmd = [r.cmd[0], "sensitivity", deck, "--json", "--compact-geometry", "--wrt", *args]
        proc = subprocess.run(cmd, cwd=r.folder, capture_output=True, text=True, timeout=30)
        assert bool(proc.returncode) == crosses, (cmd, proc.stderr[:500])
        row = json.loads(proc.stdout)
        if crosses:
            assert row["error"]["code"] == "E_SENSITIVITY" and "results" not in row
            assert "bin boundary" in row["error"]["message"]
        return row

    p = partial("bins.mi", "cell.fet.l")
    assert p["numerical_geometry"] == ["cell.fet.l"]
    assert p["active_bins"] == {"cell.fet": "fab.ch.2"}
    partial("bins.mi", "cell.width", crosses=True)
    for width, active in [(800, 1), (1500, 2)]:
        p = partial("bins.mi", "cell.width", f"cell.width={width}nm")
        assert p["active_bins"] == {"cell.fet": f"fab.ch.{active}"}
        slope = p["results"]["id"]["derivatives"]["cell.width"]
        a,b = [r.results("bins.mi", f"cell.width={width+dw}nm")["id"]["value"] for dw in (-.1,.1)]
        assert math.isclose(slope, (b-a)/.2e-9, rel_tol=1e-6), (width, slope, a, b)

    # Both individual partials exist at a corner of the later card's
    # strict 1 nm tolerance. A diagonal edit jumps by over 200 uA.
    (r.folder/"corner.lib").write_text(""".bins ch ngspice47
.model ch.1 nmos level=54 wmin=100n wmax=3u lmin=100n lmax=1u vth0=.4
.model ch.2 nmos level=54 wmin=1.201u wmax=3u lmin=201n lmax=1u vth0=.8
""")
    (r.folder/"corner.mi").write_text("""models fab from "corner.lib"
net d
param size = 200nm
source = V(d, 0, 1V)
fet = MOS(d=d, g=d, s=0, b=0, model=fab.ch, w=6*size, l=size)
dc = op()
id = dc.i(source.p)
""")
    for field in ("fet.w", "fet.l"):
        assert partial("corner.mi", field)["active_bins"] == {"fet":"fab.ch.1"}
    a,b = [r.results("corner.mi", f"size={v}nm")["id"]["value"] for v in (200, 200.00001)]
    assert b-a > 200e-6
    partial("corner.mi", "size", crosses=True)
    assert partial("corner.mi", "size", "size=210nm")["active_bins"] == {"fet":"fab.ch.2"}

    # A dimensional expression, a top-level parameter and an analysis
    # override all select the same operating point.
    warm = checked.replace("bias = op()", "param site = 298.15K\nbias = op(temperature=site + 10K)")
    (r.folder / "warm.mi").write_text(warm)
    (r.folder / "warm.cir").write_text(".temp 35\n" + native)
    target = r.results("warm.cir")
    assert target != edits[2][1]
    for opts in [("warm.mi",), ("warm.mi", "site=280K", "op.temperature=308.15K"),
                 ("bins.mi", "bias.temperature=308.15K")]:
        same(r.results(*opts), target, opts)

    # A pinned card has different semantics from a family reference.
    (r.folder / "pinned.mi").write_text(checked.replace("fab.ch", 'fab["ch.1"]'))
    (r.folder / "pinned.cir").write_text(native.replace("0 ch w=", "0 ch.1 w="))
    fixed = r.results("pinned.mi")
    same(fixed, r.results("pinned.cir"), "explicit bin")
    assert fixed != edits[2][1]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("--osdi", type=Path, help="trusted BSIM-CMG plugin for an unwrapped executable")
    with tempfile.TemporaryDirectory() as tmp:
        runner = Runner(Path(tmp), parser.parse_args())
        bins(runner)
        mixed(runner)
