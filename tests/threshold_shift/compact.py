"""Check signed threshold binds against ngspice 47 native instance fields."""
import argparse
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile


def run(path, cmd, stdin=""):
    p = subprocess.run(cmd, cwd=path, input=stdin, capture_output=True, text=True, timeout=20)
    if p.returncode or re.search(r"warning|error:|unknown parameter|aborted", p.stderr + p.stdout, re.I):
        raise ValueError(f"{cmd} {p.stderr[:500]} {p.stdout[:600]}")
    return p.stdout


def inputs(family, sign):
    kind = "nmos" if sign == 1 else "pmos"
    if family.startswith("4."):
        card = f"{kind} level=54 version={family} vth0={sign*.45} rdsmod=1 rsh=17"
        return card, card, "w=1u l=180n nrd=2 nrs=1"
    if family == "psp":
        # The wrapper contributes 1 mV even at zero local mismatch.
        base = f"psp103va type={sign}"
        return base + " fixed_l=180n fixed_w=1u fixed_delvto=1m", base, "w=1u l=180n"
    polarity = f"devtype={int(sign > 0)}" if family == "107" else f"type={sign}"
    return f"{kind} level={family}", f"bsimcmg_{family} {polarity}", "nfin=3 l=30n"


def reference(path, engine, sources, family, sign, card, dim, module):
    # Literal native shifts in mV for signed +8 and -12 mV. CMG
    # shifts overdrive. PSP shifts flat band in N-channel coordinates.
    fields = {
        "107": ("delvtrand", -8*sign, 12*sign),
        "111": ("delvtrand", -8*sign, 12*sign),
        "psp": ("delvto", 1+8*sign, 1-12*sign),
    }
    key, a, b = fields.get(family, ("delvto", 8, -12))
    tag = "N" if module else "M"
    (path / "ng.cir").write_text(f"""Two instances sharing one card, opposite threshold changes
{sources}
.model pair {card}
{tag}a a g 0 0 pair {dim} {key}={a}m
{tag}b b g 0 0 pair {dim} {key}={b}m
.option reltol=1e-10 abstol=1e-15 vntol=1e-10
.control
{"pre_osdi ./model.osdi" if module else ""}
set numdgt=17
op
print i(va) i(vb)
ac lin 1 1g 1g
print i(va) i(vb) i(vg)
.endc
.end
""")
    text = run(path, [engine, "-n", "-b", "ng.cir"])
    values = re.findall(r"^i\(v([abg])\) = (\S+)$", text, re.M)
    assert "".join(pin for pin, _ in values) == "ababg", text
    return [float(v) for _, raw in values for v in raw.split(",")]


def check(path, cmd, engine, family, sign, module):
    label = f"{family} type={sign}"
    sources = f"Va a 0 {sign*.8}\nVb b 0 {sign*.8}\nVg g 0 {sign*.7} ac 1"
    card, other, dim = inputs(family, sign)
    expected = reference(path, engine, sources, family, sign, other, dim, module)
    # A positive signed shift weakens an NMOS but strengthens a PMOS.
    assert (abs(expected[1])-abs(expected[0]))*sign > 0, (label, expected)
    deck = f"""{sources}
.model pair {card}
Ma a g 0 0 pair {dim} delvto=8m
Mb b g 0 0 pair {dim}
"""
    op = ".op\n.measure a i(Va)\n.measure b i(Vb)\n"
    (path / "pair.cir").write_text(deck + op)
    stream = """baseline pair.cir
changed - Mb.delvto=-12m
equal - Ma.delvto=-12m Mb.delvto=-12m
undo -
"""
    rows = [json.loads(row)["results"] for row in run(path, [*cmd, "--stream", "--reuse"], stream).splitlines()]
    base, changed, equal, undo = rows
    assert base == undo and base["a"] == changed["a"] and base["b"] != changed["b"], (label, rows)
    assert equal["a"] == equal["b"] == changed["b"], (label, rows)
    # The checked reader imports the same physical card. Exercise both
    # a declared shift with units and a host edit on an omitted field.
    (path / "pair.inc").write_text(f".model pair {card}\n")
    geometry = ", ".join(x+"m" if x.startswith(("l=", "w=")) else x for x in dim.split())
    (path / "pair.mi").write_text(f"""models tech from "pair.inc"
net da, db, g
va = V(da, 0, {sign*800}mV)
vb = V(db, 0, {sign*800}mV)
vg = V(g, 0, {sign*700}mV, ac=1V)
Ma = MOS(d=da, g=g, s=0, b=0, model=tech.pair, {geometry}, delvto=8mV)
Mb = MOS(d=db, g=g, s=0, b=0, model=tech.pair, {geometry})
bias = op()
a = bias.i(va.p)
b = bias.i(vb.p)
""")
    typed = json.loads(run(path, [*cmd, "pair.mi", "Mb.delvto=-12mV"]))["results"]
    actual = [changed[pin]["value"] for pin in "ab"]
    for pin in "ab":
        assert math.isclose(typed[pin]["value"], changed[pin]["value"], rel_tol=1e-12), (label, pin)
    probes = [(pin, component) for pin in "abg" for component in ("real", "imag")]
    ac = ".ac freq=1G\n" + "".join(f".measure {p}{c} i(V{p}) {c}\n" for p, c in probes)
    result = json.loads(run(path, [*cmd, "-", "Mb.delvto=-12m"], deck + ac))["results"]
    actual.extend(result[p+c]["value"] for p, c in probes)
    for i, (got, ref) in enumerate(zip(actual, expected, strict=True)):
        assert math.isclose(got, ref, rel_tol=1e-8, abs_tol=1e-15), (label, i, got, ref)
    return max(abs(x-y) for x, y in zip(actual, expected, strict=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("ngspice", type=Path)
    parser.add_argument("--cmg107", type=Path, metavar="MODULE")
    parser.add_argument("--cmg111", type=Path, metavar="MODULE")
    parser.add_argument("--psp", type=Path, metavar="MODULE")
    parser.add_argument("--report", action="store_true")
    args = parser.parse_args()
    cases = dict.fromkeys(["4.5.0", "4.6.5", "4.7.0", "4.8.3"])
    for family, module in [("107", args.cmg107), ("111", args.cmg111), ("psp", args.psp)]:
        if module:
            cases[family] = module
    for family, module in cases.items():
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)
            cmd = [args.mirch.resolve()]
            if module:
                (path / "model.osdi").symlink_to(module.resolve(strict=True))
                cmd.extend(["--osdi", "./model.osdi"])
            for sign in [1, -1]:
                error = check(path, cmd, args.ngspice.resolve(), family, sign, module)
                if args.report:
                    print(f"{family} type={sign} max |delta I| = {error:.17g} A")


if __name__ == "__main__":
    main()
