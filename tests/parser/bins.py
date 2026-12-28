"""Check native geometry routing against explicit cards and optional ngspice 47."""

import argparse
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile


DRIVE = "Vd d 0 1\nVg g 0 1\n"
CARDS = [
    ".model fn.1 nmos (level=54 version=4.8.3 wmin=500n wmax=1u lmin=100n lmax=300n vth0=.3)",
    ".model fn.2 nmos (level=54 version=4.8.3 wmin=1u wmax=2u lmin=100n lmax=300n vth0=.8)",
]
BODY = """M1 d g 0 0 fn w={width} l=180n nf=1
.param width=1u ambient=27
.temp {ambient}
.op
.measure id i(Vd)
"""
RULE = ".bins fn ngspice47\n"
WIDTHS = ["500n", "998n", "999.5n", "1u", "1000.5n", "1002n", "2u", "998n"]


def read(deck, *args, invalid=None):
    cmd = [BIN, "-", *args]
    p = subprocess.run(cmd, input=deck, capture_output=True, text=True, timeout=10)
    r = json.loads(p.stdout)
    if invalid and p.returncode and r.get("status") == "invalid" and r["error"]["code"] == invalid:
        return
    if not invalid and p.returncode == 0:
        return r
    raise AssertionError(f"Unexpected response to {args} for\n{deck}\n{p.stdout}\n{p.stderr}")


def current(r):
    return r["results"]["id"]["value"]


def expect_card(deck, name, *args):
    instance = read(deck, "--inspect", *args)["devices"][2]
    if instance["model"] != name:
        raise AssertionError(f"{args} selected {instance}, expected {name}")
    got = current(read(deck, *args))
    family = name.split(".")[0]
    exact = current(read(deck.replace(f"0 {family} w=", f"0 {name} w="), *args))
    if not math.isclose(got, exact, rel_tol=1e-12):
        raise AssertionError(f"{name} {args} expected explicit {exact:.17g} A, got {got:.17g} A")
    return got


def ngspice47(folder, binary):
    # Deliberately place the small card last for one order. Test either
    # side of the 1 nm tolerance without relying on decimal tie rounding.
    path = folder / "order.cir"
    for order in (CARDS, CARDS[::-1]):
        last = order[-1].split()[1]
        cards = "\n".join(order) + "\n"
        deck = RULE + DRIVE + cards + BODY
        for w, expected in [("998.99n", "fn.1"), ("999.01n", last), ("1u", last),
                            ("1000.99n", last), ("1001.01n", "fn.2")]:
            amps = expect_card(deck, expected, "M1.w=" + w)
            if not binary:
                continue
            path.write_text("two bins\n" + DRIVE + f"M1 d g 0 0 fn w={w} l=180n\n" + cards
                            + ".control\nop\nshow m1 : w\nprint i(vd)\nquit\n.endc\n.end\n")
            p = subprocess.run([binary, "-n", "-b", path], cwd=folder,
                               text=True, capture_output=True, check=True, timeout=10)
            name = re.search(r"^\s*model\s+(fn\.[12])\s*$", p.stdout, re.M)
            reading = re.search(r"i\(vd\)\s*=\s*(\S+)", p.stdout)
            if (not name or name[1] != expected or not reading or "error" in p.stderr.lower()
                    or not math.isclose(amps, float(reading[1]), rel_tol=1e-5)):
                raise AssertionError(f"{path.read_text()}\nExpected {expected} {amps} A\n"
                                     f"{p.stdout}\n{p.stderr}")

        # The rule applies in both dimensions, including at a corner.
        expect_card(deck, last, "M1.l=99.1n", "M1.nf=2")
        expect_card(deck, last, "M1.l=300.9n")
        read(deck, "M1.l=98.9n", invalid="E_BIN")
        read(deck, "M1.l=301.1n", invalid="E_BIN")
        expect_card(deck, "fn.2", "M1.w=2000.9n")
        read(deck, "M1.w=2001.1n", invalid="E_BIN")
        # The final declaration also wins for an overlapping interior.
        expect_card(deck.replace("wmin=1u", "wmin=900n"), last, "M1.w=950n")
        # An unconfigured family in this same deck retains native routing.
        expect_card(deck.replace(RULE, RULE + cards.replace("fn.", "other."))
                    .replace("0 fn w=", "0 other w="), "other.2")

    read(deck + RULE.upper(), invalid="E_DUPLICATE")
    read(deck + CARDS[0].replace("fn.1", "fn") + "\n", invalid="E_BIN")
    read(deck.replace("ngspice47", "ngspice"), invalid="E_BIN")
    read(deck.replace(".bins fn", ".bins typo"), invalid="E_BIN")
    read(deck.replace("ngspice47", "ngspice47 extra"), invalid="E_SYNTAX")
    read(deck.replace("lmin=100n", ""), invalid="E_BIN")
    read(deck.replace("nf=1", "nf=2 wnflag=1"), invalid="E_MODEL")


def checked_sweep(folder):
    # Two independent libraries can import the same physical cards under
    # distinct policies. The include stays in reverse order in both.
    cards = "\n".join(CARDS[::-1]) + "\n"
    (folder / "strict.inc").write_text(cards)
    (folder / "process.inc").write_text(RULE + ".include strict.inc\n")
    (folder / "two.mi").write_text("""models fab from "process.inc"
models local from "strict.inc"
net g, d
supply = V(d, 0, 1V)
drive = V(g, 0, 1V, ac=1V)
param width = 1um
one = MOS(d=d, g=g, s=0, b=0, model=fab.fn, w=width, l=180nm, nf=2, m=2)
two = MOS(d=d, g=g, s=0, b=0, model=local.fn, w=width, l=180nm)
tone = ac(freq=1GHz)
re = real(tone.i(supply.p))
im = imag(tone.i(supply.p))
""")
    info = json.loads(subprocess.check_output([BIN, "--inspect", "two.mi"], cwd=folder))
    assert [d["model"] for d in info["devices"] if "model" in d] == ["fab.fn.1", "local.fn.2"]
    assert info["occurrences"]["one"]["definition"].endswith("strict.inc:2:1")

    # Compare both quadratures after each edit to a fresh native solve
    # using explicit card names. Include a failed rebind and a retune.
    edits = [("1um", 1, 1, 2), ("1um", 2, 1, 2), ("1000.99nm", 2, 1, 2),
             ("1001.01nm", 2, 2, 2), ("3um", 2, None, None),
             ("999nm", 2, 1, 1), ("1um", 1, 1, 2)]
    requests = "".join(f"{i} {'two.mi' if not i else '-'} width={w} tone.freq={f}GHz\n"
                       for i, (w, f, *_) in enumerate(edits))
    proc = subprocess.run([BIN, "--stream", "--reuse"], cwd=folder, input=requests,
                          text=True, capture_output=True, timeout=10)
    assert proc.returncode == 1, (proc.stdout, proc.stderr)
    for line, edit in zip(proc.stdout.splitlines(), edits, strict=True):
        row = json.loads(line)
        w, f, one, two = edit
        if one is None:
            assert row["solve"] == "not_run" and row["error"]["code"] == "E_BIN", row
            continue
        direct = read(cards + f"""Vd d 0 1
Vg g 0 1 ac 1
M1 d g 0 0 fn.{one} w={w[:-1]} l=180n nf=2 m=2
M2 d g 0 0 fn.{two} w={w[:-1]} l=180n
.ac freq={f}G
.measure re i(Vd) real
.measure im i(Vd) imag
""")
        assert row["results"] == direct["results"], (edit, row, direct)


def mobility():
    # With two fingers, W=2 um and L=1 um give unit inverse dimensions
    # in micrometre bin units. Both fits must yield the same SI mobility.
    for version in ("4.5", "4.6.5", "4.7.0", "4.8.3"):
        deck = DRIVE + f"""M1 d g 0 0 fn w=2u l=1u nf=2
.model fn nmos level=54 version={version} u0=.0625
.op
.measure id i(Vd)
"""
        target = current(read(deck))
        for terms in ("1.25 lu0=-.5 wu0=-.375 pu0=-.3125 binunit=1",
                      "1.25 lu0=-.5u wu0=-.375u pu0=-.3125p binunit=2",
                      "-.0625 lu0=.125 binunit=1"):
            fitted = deck.replace(".0625", terms)
            value = current(read(fitted))
            assert math.isclose(value, target, rel_tol=1e-12), (version, terms, value, target)
            # Large devices keep the out-of-range intercept almost
            # unchanged. Reject any implicit switch to cm^2/(V s).
            read(fitted, "M1.w=20u", "M1.l=20u", invalid="E_MODEL")
        read(deck.replace(".0625", "1.25 lu0=0"), invalid="E_RANGE")
        read(deck.replace(".0625", ".5 lu0=.75"), invalid="E_MODEL")


def main(folder):
    for order in (CARDS, CARDS[::-1]):
        deck = DRIVE + "\n".join(order) + "\n" + BODY
        path = folder / "bins.cir"
        path.write_text(deck)
        expected, batch = [], []
        for i, w in enumerate(WIDTHS):
            name = "fn.1" if w in {"500n", "998n", "999.5n"} else "fn.2"
            args = (f"M1.w={w}", "ambient=85" if i == 5 else "ambient=27")
            expected.append(expect_card(deck, name, *args))
            batch.append(f"c{i} {path} " + " ".join(args))
        # One invalid geometry must not leave an old bin bound to a new width.
        batch.insert(2, f"bad {path} M1.w=4u")
        p = subprocess.run([BIN, "--batch"], input="\n".join(batch), capture_output=True,
                           text=True, timeout=10)
        cases = [json.loads(line) for line in p.stdout.splitlines()]
        if (not p.returncode or len(cases) != len(batch) or cases[2].get("case") != "bad"
                or cases[2].get("status") != "invalid" or cases[2]["error"]["code"] != "E_BIN"):
            raise AssertionError(f"Expected an out-of-range bin failure\n{p.stdout}\n{p.stderr}")
        del cases[2]
        if [current(case) for case in cases] != expected:
            raise AssertionError(f"Batch differs from fresh {expected}\n{p.stdout}")
        expect_card(deck, "fn.1", "width=700n")
        expect_card(deck, "fn.2", "width=700n", "M1.w=1u", "M1.l=300n")
        expect_card(deck, "fn.2", "M1.nf=2")  # Selection uses total drawn width.
        expect_card(deck + CARDS[0].replace("fn.1", "fn") + "\n", "fn")
        for bad in (deck.replace("wmin=1u", "wmin=900n"),
                    deck.replace("wmax=2u", "wmax=500n"),
                    deck.replace("wmin=1u", "wmin=1.5u").replace("wmax=1u", "wmax=990n"),
                    deck.replace("lmin=100n", ""),
                    deck.replace("fn.2 nmos", "fn.2 pmos")):
            read(bad, invalid="E_BIN")
        read(deck.replace("version=4.8.3", "version=4.9"), invalid="E_MODEL")
        read(deck, "ambient=-273.15", invalid="E_RANGE")
        read(deck.replace("w={width}", ""), invalid="E_RANGE")
        read(deck.replace("vth0=.3", "vth0=.3 vtho=.3"), invalid="E_MODEL")
        read(deck.replace(".temp", ".temp 27\n.temp"), invalid="E_DUPLICATE")


def scoped_bins():
    # Numbered cards inside a definition form a scoped bin family: a
    # device using the bare family name binds per instance, innermost
    # scope first, instead of silently using the global family.
    deck = ("V1 d 0 1\nVg g 0 1\n.subckt cell d g s b\n"
            ".model fn.1 nmos (level=54 version=4.8.3 wmin=500n wmax=1u lmin=100n lmax=300n vth0=.3)\n"
            ".model fn.2 nmos (level=54 version=4.8.3 wmin=1u wmax=2u lmin=100n lmax=300n vth0=.8)\n"
            "M1 d g s b fn w=700n l=180n\n.ends cell\nXa d g 0 0 cell\nXb d g 0 0 cell\n.op\n")
    def selected(*args):
        return [d["model"] for d in read(deck, "--inspect", *args)["devices"] if d["type"] == "nmos"]
    if selected() != ["Xa.fn.1", "Xb.fn.1"]:
        raise AssertionError(f"Scoped bin selection mismatch: {selected()}")
    if selected("Xa.M1.w=1.5u") != ["Xa.fn.2", "Xb.fn.1"]:
        raise AssertionError(f"Scoped bin reselection mismatch: {selected('Xa.M1.w=1.5u')}")
    read(deck, "Xa.M1.w=3u", invalid="E_BIN")
    # A local bin family is not masked by a global exact card.
    exact = ("V1 d 0 1\n.model fn nmos (level=54 version=4.8.3 vth0=.8)\n"
             ".subckt cell p\n"
             ".model fn.1 nmos (level=54 version=4.8.3 wmin=500n wmax=1u lmin=100n lmax=300n vth0=.3)\n"
             "M1 p p 0 0 fn w=700n l=180n\n.ends\nX1 d cell\n.op\n")
    models = [d["model"] for d in read(exact, "--inspect")["devices"] if d["type"] == "nmos"]
    if models != ["X1.fn.1"]:
        raise AssertionError(f"Local bin masked by global exact: {models}")
    # A nested call binds the enclosing definition's bin family.
    nested = ("V1 d 0 1\n.model fn.1 nmos (level=54 version=4.8.3 wmin=500n wmax=1u lmin=100n lmax=300n vth0=.8)\n"
              ".subckt leaf p\nM1 p p 0 0 fn w=700n l=180n\n.ends\n"
              ".subckt cell p\n"
              ".model fn.1 nmos (level=54 version=4.8.3 wmin=500n wmax=1u lmin=100n lmax=300n vth0=.3)\n"
              "Xinner p leaf\n.ends\nX1 d cell\n.op\n")
    models = [d["model"] for d in read(nested, "--inspect")["devices"] if d["type"] == "nmos"]
    if models != ["X1.fn.1"]:
        raise AssertionError(f"Nested scoped bin mismatch: {models}")

    # A dotted prefix on a declared family cannot impersonate a child scope.
    collision = nested.replace(".subckt cell p\n.model fn.1", ".subckt cell p\n.model xinner.fn.1")
    for call in ["Xinner", "Xother"]:
        data = read(collision.replace("Xinner p leaf", call + " p leaf"), "--inspect")
        assert [d["model"] for d in data["devices"] if d["type"] == "nmos"] == ["fn.1"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--ngspice", type=Path)
    args = parser.parse_args()
    BIN = args.binary.resolve()
    with tempfile.TemporaryDirectory() as directory:
        scoped_bins()
        main(Path(directory))
        ngspice47(Path(directory), args.ngspice and args.ngspice.resolve())
        checked_sweep(Path(directory))
        mobility()
