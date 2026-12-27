"""Check sparse instance edits against explicit coupled-cell and CMOS arrays."""

from pathlib import Path


BANK = """Vrail rail 0 1
.subckt pair src params: series=1k
Ra src a {series}
Rb b 0 1k
Ca a 0 1n ic=0
Cb b 0 1n ic=0
Cc a b 0.5n ic=0
.ends
.subckt wrapper src params: r=1k
Xpair src pair series={r}
.ends
.parallel 5 rail
Xbank rail wrapper
.endparallel
.tran init=given to=5u maxstep=20n rtol=1e-4
.measure first v(Xbank[0].Xpair.a) at=1u
.measure first_b v(Xbank[0].Xpair.b) max
.measure edited v(Xbank[1].Xpair.a) at=1u
.measure last v(Xbank[4].Xpair.b) at=1u
.measure delta v(xbank[3].xpair.a,Xbank[1].Xpair.a) at=1u
.measure total i(Vrail) at=1u
"""


def indexed(run, expect):
    explicit = BANK.replace(".parallel 5 rail\nXbank rail wrapper\n.endparallel\n",
                            "".join(f"Xbank[{i}] rail wrapper\n" for i in range(5)))
    for edits in [[], ["XBANK[1].r=2k", "Xbank[4].Xpair.Cc.c=0.25n"],
                  [f"Xbank[{i}].r={i+1}k" for i in range(5)]]:
        for common in [[], ["Xbank.r=3k", "Xbank.Xpair.Ca.c=1.5n"]]:
            compressed = run(BANK, *edits, *common)
            flat = list(edits)
            keys = {s.split("=")[0].lower() for s in edits}
            for override in common:
                for i in range(5):
                    target = override.replace("Xbank.", f"Xbank[{i}].")
                    if target.split("=")[0].lower() not in keys:
                        flat.append(target)
            reference = run(explicit, *flat)
            unknowns = 2 + 2 * min(1+len(edits), 5)
            if compressed["stats"]["original_unknowns"] != unknowns:
                raise AssertionError(f"Probe materialized a physical copy {compressed}")
            for name, result in reference["results"].items():
                expect(compressed, name, result["value"], rel=2e-4)

    # Same field set in a different order, case and decimal notation.
    # A one-ULP change must instead generate a third distinct circuit.
    mixed = ["Xbank[1].r=2k", "Xbank[1].Xpair.Cc.c=1n",
             "Xbank[4].xpair.cc.C=1000p", "xBANK[4].R=2000"]
    grouped = run(BANK, *mixed)
    separate = run(explicit, *mixed)
    if grouped["stats"]["original_unknowns"] != 6:
        raise AssertionError(f"Equivalent indexed edits were materialized {grouped}")
    for name, result in separate["results"].items():
        expect(grouped, name, result["value"], rel=2e-4)
    mixed[-1] = "Xbank[4].r=2000.0000000000002"
    if run(BANK, *mixed)["stats"]["original_unknowns"] != 8:
        raise AssertionError("Unequal resistance values incorrectly grouped")
    run(BANK, "Xbank[1].bad=1", "Xbank[4].bad=1", error="E_OVERRIDE")

    for index in ("-1", "01", "+1", "5", "x", "", "0.5"):
        run(BANK, f"Xbank[{index}].r=2k", error="E_PARALLEL")
        run(BANK.replace("Xbank[1].Xpair.a", f"Xbank[{index}].Xpair.a"), error="E_PARALLEL")
    run(BANK, "Xbank[2].foo=2", error="E_OVERRIDE")
    run(BANK.replace(".parallel 5 rail", "Xbank[1] rail wrapper\n.parallel 5 rail"),
        error="E_PARALLEL", detail="conflicts")
    run(BANK.replace(".endparallel", "Rextra rail 0 2k\n.endparallel"),
        error="E_PARALLEL", detail="one X")
    # Even a hidden high-impedance connection at a port cannot be split.
    hidden = BANK.replace("wrapper src params", "wrapper src hidden params").replace(
        "Xpair src pair", "Cextra hidden src 2n ic=0\nXpair src pair").replace(
        "Xbank rail wrapper", "Xbank rail hidden wrapper")
    run(hidden, "Xbank[1].r=2k", error="E_PARALLEL", detail="inside")
    run(BANK.replace("Xpair src pair", "Vextra hidden 0 1\nXpair src pair"),
        "Xbank[1].r=2k", error="E_PARALLEL", detail="requires explicit copies")


def cmos(run, expect):
    path = Path(__file__).resolve().with_name("bank.cir")
    indexed = path.read_text().replace(".include chain.inc", path.with_name("chain.inc").read_text())
    source = indexed.replace("copies=1000000", "copies=999999").replace(
        ".endparallel", ".endparallel\nXedit in vdd chain tail=40f").replace(
        "Xbank[999999].", "Xedit.").replace("v(Xbank[42].out)", "v(Xbank.out)")
    explicit = run(source)
    sparse = run(indexed, "Xbank[999999].tail=40f")
    for name, measurement in explicit["results"].items():
        expect(sparse, name, measurement["value"])
    if sparse["stats"]["original_unknowns"] != 16:
        raise AssertionError(f"Expected two six-stage chains {sparse}")
