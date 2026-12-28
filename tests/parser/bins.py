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
    # Test inside, outside and at the nominal 1 nm cuts. After scaling
    # these particular spellings to binary64, 999n is just inside the
    # strict tolerance about 1u and 1001n just outside. Check both orders.
    path = folder / "order.cir"
    for order in (CARDS, CARDS[::-1]):
        last = order[-1].split()[1]
        cards = "\n".join(order) + "\n"
        deck = RULE + DRIVE + cards + BODY
        for w, expected in [("998.99n", "fn.1"), ("999n", last), ("999.01n", last), ("1u", last),
                            ("1000.99n", last), ("1001n", "fn.2"), ("1001.01n", "fn.2")]:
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


def checked_policy(folder):
    # Reverse declaration order between corners. At the shared edge, only
    # the compatibility rule follows the last matching declaration.
    cards = folder / "cards.lib"
    cards.write_text("".join(f".lib {name}\n" + "\n".join(order) + f"\n.endl {name}\n"
                             for name, order in (("tt", CARDS[::-1]), ("ss", CARDS))))
    design = folder / "device.mi"
    policy = folder / "policy.lib"
    body = """
net d
power = V(d, 0, 1V)
dut = MOS(d=d, g=d, s=0, b=0, model=process.fn, w=1um, l=180nm)
dc = op()
drain = dc.i(power.p)
"""
    def solve(expected, *args):
        row = json.loads(subprocess.check_output([BIN, "--record", design, *args], timeout=10))
        binding, = row["record"]["model_bindings"]
        assert (binding["model"], binding["bin_rule"]) == (expected, "ngspice47"), binding
        return row["results"]

    fixed = '.lib "cards.lib" tt\n' + RULE
    policy.write_text(fixed)
    design.write_text('models process from "policy.lib"' + body)
    control = solve("process.fn.1")
    policy.write_text(".lib typical\n" + fixed + ".endl typical\n"
                      '.lib slow\n.lib "cards.lib" ss\n' + RULE + ".endl slow\n")
    design.write_text('models process from "policy.lib" section typical' + body)
    assert solve("process.fn.1") == control
    solve("process.fn.2", "process.section=slow")


def checked_sweep(folder):
    # Two independent libraries can import the same physical cards under
    # distinct policies. The include stays in reverse order in both.
    cards = "\n".join(CARDS[::-1]) + "\n"
    (folder / "strict.inc").write_text(cards)
    # The selected mixed library also has a private, conflicting model.
    # Neither that model nor the device in the unused cell can escape.
    (folder / "process.inc").write_text(RULE + ".include strict.inc\n.subckt unused d g\n"
        + CARDS[0].replace(".3)", ".6)") + "\nMpriv d g 0 0 fn w=600n l=180n\n.ends\n")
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
    assert [d["bin_rule"] for d in info["devices"] if "model" in d] == ["ngspice47", "native"]
    assert info["occurrences"]["one"]["definition"].endswith("strict.inc:2:1")

    # Compare both quadratures after each edit to a fresh native solve
    # using explicit card names. Include a failed rebind and a retune.
    edits = [("1um", 1, 1, 2), ("1um", 2, 1, 2), ("1000.99nm", 2, 1, 2),
             ("1001nm", 2, 2, 2), ("1001.01nm", 2, 2, 2), ("3um", 2, None, None),
             ("999nm", 2, 1, 1), ("1um", 1, 1, 2)]
    requests = "".join(f"{i} {'two.mi' if not i else '-'} width={w} tone.freq={f}GHz\n"
                       for i, (w, f, *_) in enumerate(edits))
    proc = subprocess.run([BIN, "--stream", "--reuse", "--record"], cwd=folder, input=requests,
                          text=True, capture_output=True, timeout=10)
    assert proc.returncode == 1, (proc.stdout, proc.stderr)
    for line, edit in zip(proc.stdout.splitlines(), edits, strict=True):
        row = json.loads(line)
        w, f, one, two = edit
        if one is None:
            assert row["solve"] == "not_run" and row["error"]["code"] == "E_BIN", row
            continue
        assert row["record"]["experiment"]["model_bins"] == [
            {"model": f"fab.fn.{one}", "bin_rule": "ngspice47", "devices": 1},
            {"model": f"local.fn.{two}", "bin_rule": "native", "devices": 1},
        ], row
        bindings = row["record"]["model_bindings"]
        for b, dev, card in zip(bindings, ["one", "two"], (one, two), strict=True):
            assert b["devices"] == [dev] and b["model_origin"].endswith(f"strict.inc:{3-card}"), b
        direct = read(cards + f"""Vd d 0 1
Vg g 0 1 ac 1
M1 d g 0 0 fn.{one} w={w[:-1]} l=180n nf=2 m=2
M2 d g 0 0 fn.{two} w={w[:-1]} l=180n
.ac freq={f}G
.measure re i(Vd) real
.measure im i(Vd) imag
""")
        assert row["results"] == direct["results"], (edit, row, direct)


def recorded_bins(folder):
    cards = "\n".join(CARDS[::-1]) + "\n"
    deck = DRIVE + cards + RULE + BODY
    pinned = deck.replace("0 fn w=", "0 fn.1 w=")
    assert "bin_rule" not in read(pinned, "--inspect")["devices"][2]
    assert "model_bins" not in read(pinned, "--record")["record"]["experiment"]
    pair = deck + "M2 d g 0 0 fn w=700n l=180n\n"
    assert read(pair, "--record")["record"]["experiment"]["model_bins"] == [
        {"model": "fn.1", "bin_rule": "ngspice47", "devices": 2}]
    short = read(pair, "--inspect", "--experiment-only")
    assert short == dict(read(pair, "--record")["record"]["experiment"], dc_voltages={"Vd": 1, "Vg": 1})
    # A histogram alone misses two devices trading bins. The explicitly
    # named third device must never inherit the family's rule.
    path = folder / "swap.cir"
    path.write_text(deck + "M2 d g 0 0 fn w=1.5u l=180n\nM3 d g 0 0 fn.2 w=800n l=180n\n")
    shown = subprocess.check_output([BIN, "inspect", path, "M1"], text=True)
    assert "model=fn.1" in shown and "bin_rule=ngspice47" in shown
    replies = subprocess.run([BIN, "--stream", "--reuse", "--record"], cwd=folder, text=True,
        input="a swap.cir\nb - M1.w=1.5u M2.w=700n\nbad - M1.w=3u\nc -\n", capture_output=True, timeout=10)
    a, b, bad, c = map(json.loads, replies.stdout.splitlines())
    assert replies.returncode == 1 and bad["error"]["code"] == "E_BIN" and "record" not in bad
    assert a["record"]["experiment"]["model_bins"] == b["record"]["experiment"]["model_bins"]
    assert a["record"]["model_bindings"] == c["record"]["model_bindings"]
    for row, small, large in [(a, "M1", "M2"), (b, "M2", "M1")]:
        assert {(v["model"], v["bin_rule"]): v["devices"] for v in row["record"]["model_bindings"]} == {
            ("fn.1", "ngspice47"): [small], ("fn.2", "ngspice47"): [large], ("fn.2", None): ["M3"]}


def profile_rules(folder):
    # A mixed library, both declaration orders and a shared edge. Preserve
    # the original source and configure each family in the generated file.
    source = folder / "demo.lib"
    sections = []
    for name, order in (("first", CARDS[::-1]), ("second", CARDS)):
        n = "\n".join(order)
        p = n.replace("fn.", "fp.").replace("nmos", "pmos").replace("vth0=", "vth0=-")
        sections.append(f".lib {name}\n{n}\n{p}\n.subckt unused a\nR1 a 0 1k\n.ends\n.endl {name}\n")
    original = "".join(sections).encode()
    source.write_bytes(original)
    profile = dict(engine="BSIM4", length="180nm", supply="1V", mirror_width="1.5um",
                   corners={k: dict(file="demo.lib", section=k) for k in ("first", "second")},
                   nmos=dict(model="fn", width="1um", bin_rule="ngspice47"),
                   pmos=dict(model="fp", width="1um"))
    spec = folder / "profile.json"

    def pdk(*args, error=None):
        proc = subprocess.run([BIN, "pdk", *args, "--profile", spec], cwd=folder,
                              capture_output=True, text=True, timeout=15)
        if error:
            assert proc.returncode and error in proc.stderr, proc
        else:
            assert proc.returncode == 0, proc

    for project in ("single", "both"):
        if project == "both":
            profile["pmos"]["bin_rule"] = "ngspice47"
        spec.write_text(json.dumps(profile))
        pdk("init", "local", project, "--all-corners")
        pdk("verify", project)
        assert (folder/project/"inputs"/source.name).read_bytes() == original == source.read_bytes()
        for corner, index in (("first", 1), ("second", 2)):
            info = json.loads(subprocess.check_output(
                [BIN, "--inspect", folder/project/"inverter.mi", f"process.section={corner}"]))
            selected = {d["type"]: (d["model"], d["bin_rule"]) for d in info["devices"] if "model" in d}
            assert selected["nmos"] == (f"process.fn.{index}", "ngspice47")
            assert selected["pmos"] == ((f"process.fp.{index}", "ngspice47") if project == "both"
                                        else ("process.fp.2", "native"))
        generated = folder/project/"process.lib"
        generated.write_text(generated.read_text().replace(RULE, "", 1))
        pdk("verify", project, error="process.lib differs")
    # A fixed corner uses a plain include. Exercise a real solve and a
    # width edit across the cut, with the selected model recorded each time.
    pdk("init", "local", "fixed", "--corner", "first")
    pdk("verify", "fixed")
    for width, counts in (("1um", [2]), ("1.5um", [1, 1])):
        row = json.loads(subprocess.check_output(
            [BIN, "--record", folder/"fixed/mirror.mi", "--experiment", "dc", "output.w=" + width]))
        assert row["record"]["experiment"]["model_bins"] == [
            {"model": f"process.fn.{i}", "bin_rule": "ngspice47", "devices": count}
            for i, count in enumerate(counts, 1)]
    spec.write_text(json.dumps(dict(profile, engine="MOS1")))
    pdk("init", "local", "bad", error="nmos.bin_rule")
    spec.write_text(json.dumps(profile))
    pdk("init", "local", "bad", "--corner", "", error="unknown local corner")

    # With only a PMOS override, the source's NMOS rule applies in the
    # first corner only. Selecting all corners must check even non-defaults.
    mixed = original.replace(b".lib first\n", b".lib first\n" + RULE.encode())
    source.write_bytes(mixed)
    spec.write_text(json.dumps(profile))
    pdk("init", "local", "duplicate", "--all-corners", "--corner", "second", error="duplicate .bins")
    assert not (folder/"duplicate").exists()
    del profile["nmos"]["bin_rule"]
    spec.write_text(json.dumps(profile))
    pdk("init", "local", "p_only", "--all-corners", "--corner", "second")
    pdk("verify", "p_only")
    assert (folder/"p_only/inputs/demo.lib").read_bytes() == source.read_bytes() == mixed
    proc = subprocess.run([BIN, "--stream", "--reuse", "--record", "--experiment", "dc"],
        cwd=folder, text=True, capture_output=True, timeout=10,
        input="a p_only/mirror.mi\nb - process.section=first output.w=1um\n"
              "bad - process.section=first output.w=3um\nc -\n")
    a, b, bad, c = map(json.loads, proc.stdout.splitlines())
    assert proc.returncode == 1 and bad["error"]["code"] == "E_BIN", proc
    assert a["record"]["model_bindings"] == c["record"]["model_bindings"]
    assert a["results"] == c["results"] != b["results"]
    for row, model, rule in ((a, "process.fn.2", "native"), (b, "process.fn.1", "ngspice47")):
        assert row["record"]["experiment"]["model_bins"] == [
            dict(model=model, bin_rule=rule, devices=2)], row
    profile["nmos"]["bin_rule"] = "guess"
    spec.write_text(json.dumps(profile))
    pdk("init", "local", "bad", error="nmos.bin_rule")


def patch_versions(folder, binary):
    # ngspice 47 b4set.c matches "4.8" before checking older patches.
    # MOBMOD=6 distinguishes the V483 default UA from V480 electrically.
    path = folder / "revision.cir"
    for kind, bias in (("nmos", 1), ("pmos", -1)):
        drive = f"Vd d 0 {bias}\nVg g 0 {bias}\nM1 d g 0 0 fn w=1u l=180n\n"
        card = drive + f".model fn {kind} level=54 mobmod=6 vth0={.35*bias}"
        op = "\n.op\n.measure id i(Vd)\n"
        target = current(read(card + " version=4.8.3 ua=1e-15" + op))
        assert -bias * target > 100e-6, (kind, target)
        for version in ("4.8", "4.8.0", "4.8.1", "4.8.2", "4.8.3", ""):
            circuit = card + (f" version={version}" if version else "")
            report = read(circuit + op, "--record")
            compat = {version: "4.8.3"} if version in ("4.8.0", "4.8.1", "4.8.2") else {}
            assert report.get("bsim4_compatibility", {}) == compat
            if compat:
                path.write_text(circuit + op)
                human = subprocess.check_output([BIN, "run", path], text=True, timeout=10)
                assert f"BSIM4 {version} cards use the 4.8.3 evaluator" in human, human
            device = read(circuit + op, "--inspect")["devices"][2]
            binding, = report["record"]["model_bindings"]
            for item in (device, binding):
                assert item["version"] == version and item["evaluator_version"] == "4.8.3", item
            amps = current(report)
            assert math.isclose(amps, target, rel_tol=1e-12), (kind, version, amps, target)
            if not binary:
                continue
            path.write_text("check declared revision and effective UA\n" + circuit
                            + "\n.control\nset numdgt=17\nop\nshowmod : version ua\n"
                            + "print i(vd)\nquit\n.endc\n.end\n")
            p = subprocess.run([binary, "-n", "-b", path], cwd=folder,
                               text=True, capture_output=True, check=True, timeout=10)
            declared = re.search(r"^\s*version\s+(\S+)", p.stdout, re.M)
            ua = re.search(r"^\s*ua\s+(\S+)", p.stdout, re.M)
            reading = re.search(r"i\(vd\)\s*=\s*(\S+)", p.stdout)
            if (not declared or declared[1] != (version or "4.8.3") or not ua
                    or float(ua[1]) != 1e-15 or not reading or "error" in p.stderr.lower()
                    or not math.isclose(amps, float(reading[1]), rel_tol=1e-9)):
                raise AssertionError(f"{path.read_text()}\nExpected UA=1e-15 and {amps} A\n"
                                     f"{p.stdout}\n{p.stderr}")
        old = current(read(card + " version=4.8.0 ua=1e-9" + op))
        assert abs(old) < .8 * abs(target), (kind, old, target)
        for invalid in ("4.8.4", "4.80", "4.82", "4.8.03", "4.8.2x"):
            read(card + " version=" + invalid + op, invalid="E_MODEL")

    # Crossing bins and back must refresh the declaration even when the
    # effective evaluator stays the same.
    cards = [card.replace("4.8.3", f"4.8.{i}") for i, card in enumerate(CARDS, 1)]
    path.write_text(DRIVE + "\n".join(cards) + "\n" + BODY)
    cases = "a revision.cir width=700n\nb - width=1.5u\nc - width=700n\n"
    p = subprocess.run([BIN, "--stream", "--reuse", "--record"], cwd=folder, input=cases,
                       text=True, capture_output=True, check=True, timeout=10)
    rows = [json.loads(line) for line in p.stdout.splitlines()]
    for row, i in zip(rows, (1, 2, 1), strict=True):
        binding, = row["record"]["model_bindings"]
        assert binding["model"] == f"fn.{i}" and binding["version"] == f"4.8.{i}", binding
        assert binding["evaluator_version"] == "4.8.3", binding
    assert current(rows[0]) == current(rows[2]) != current(rows[1]), rows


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
    # Distinct definitions can even share one qualified display name.
    overlap = nested.replace(".model fn.1", ".model X1.fn.1", 1) + "Mouter d d 0 0 X1.fn w=700n l=180n\n"
    data = read(overlap, "--inspect")
    variants = data["compact_models"]["X1.fn.1"]["variants"]
    thresholds = {v["model_origin"]: v["parameters"]["vth0"] for v in variants}
    assert [thresholds[d["model_origin"]] for d in data["devices"] if d["type"] == "nmos"] == [.3, .8]
    assert {thresholds[b["model_origin"]]: b["devices"] for b in read(overlap, "--record")["record"]["model_bindings"]} == {
        .3: ["X1.Xinner.M1"], .8: ["Mouter"]}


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
        checked_policy(Path(directory))
        checked_sweep(Path(directory))
        recorded_bins(Path(directory))
        profile_rules(Path(directory))
        patch_versions(Path(directory), args.ngspice and args.ngspice.resolve())
        mobility()
