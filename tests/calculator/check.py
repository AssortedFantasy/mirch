"""Exercise one expression in six binders. Optionally replay the shared subset in ngspice."""

import argparse
from itertools import product
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile


TWICE = ".func twice(z) {2*z}\n"


def grammar():
    # Evaluate productions as we build them. Python's %, **, precedence
    # and signed powers would give a different oracle on several inputs.
    atoms = [("x", 3), ("sqrt(4)", 2), ("max(1,min(2,x))", 2)]
    for (a, av), (b, bv) in product(atoms, repeat=2):
        yield f"{a}+{b}*2", av + bv*2
        yield f"{a}*2-{b}", av*2 - bv
        yield f"({a}<{b})?1:{a}-{b}", 1 if av < bv else av - bv
    for op, (a, av), (b, bv) in product(("^", "**"), atoms, atoms):
        yield f"-{a}{op}{b}", -(av**bv)
        yield f"(-{a}){op}{b}", av**bv
        yield f"{a}{op}-{b}{op}2", (av**-bv)**2
    yield from [
        ("2*sqrt(4)", 4), ("sqrt(4)*2", 4), ("sqrt(4)+sqrt(9)", 5),
        # Bare sin at the beginning of a voltage-source field can look
        # like a waveform keyword. Its suffix belongs to the scalar.
        ("sin(0)+1", 1), ("sin(0)**2+cos(0)**2", 1), ("sin(0)+twice(x)", 6),
        ("2**3**2", 64), ("2**3", 8), ("2^x", 8), ("2^-2", .25), ("-2**2", -4),
        ("-5%2", -1), ("-5.5%2", -1.5), ("5%-2", 1),
        ("x==3", 1), ("!(x==2)", 1), ("(x>1)&&(x<4)", 1),
        ("x>1?5:1/0", 5), ("x>4?1/0:x>=3?sqrt(9):2", 3),
        ("pow(-2,3)", -8), ("pwr(-2,3)", 8), ("x-2", 1), ("(x-2)", 1),
        ("1e-2+2e+1", 20.01), ("1k/2e+3", .5), ("-0.5?5:3", 5),
        ("twice(x)", 6), ("twice(twice(x))", 12), ("twice(x)+twice(2)", 10),
        ("twice(x>2?x:1/0)", 6), ("twice(x-2)", 2), ("twice(max(1,x))", 6),
        ("twice(x)**-2", 1/36), ("-twice(x)**2", -36), ("twice(x)*sqrt(4)", 12),
    ]


def fields(index, rhs):
    # A nested default and its explicit override must not mask one
    # another. A threshold accepts either sign, including zero.
    return f""".param ref{index}={rhs}
.subckt outer{index} p
.subckt inner q gain={rhs}
Vtest q 0 {{gain}}
.ends
.subckt edited q gain=-997
Vtest q 0 {{gain}}
.ends
Xdefault p inner
Xoverride other edited gain={rhs}
.ends
X{index} a{index} outer{index}
Vref{index} c{index} 0 {{ref{index}}}
Vdirect{index} d{index} 0 {rhs}
Vwave{index} e{index} 0 PWL(0 {rhs} 2 9)
.model m{index} NMOS(vto={rhs})
M{index} c{index} 0 0 0 m{index} w=1u l=1u
"""


def matrix(binary, cases, preamble=""):
    deck = ".param x=3\n" + TWICE + preamble
    deck += "".join(fields(i, rhs) for i, (rhs, _) in enumerate(cases))
    cmd = [binary, "--inspect", "-"]
    p = subprocess.run(cmd, input=deck + ".tran to=2\n", text=True, capture_output=True, timeout=10)
    if p.returncode or p.stderr:
        lines = deck.splitlines()
        match = re.search(r"-:(\d+)", p.stderr)
        context = lines[int(match[1])-1] if match and int(match[1]) <= len(lines) else ""
        raise AssertionError((context, p.stderr, p.stdout[:200]))
    devices = {d["name"]: d for d in json.loads(p.stdout)["devices"]}
    for i, (rhs, expected) in enumerate(cases):
        for name in (f"Vref{i}", f"X{i}.Xdefault.Vtest", f"X{i}.Xoverride.Vtest",
                     f"Vdirect{i}", f"M{i}", f"Vwave{i}"):
            part = devices[name]
            if "pwl" in part:
                assert len(part["pwl"]) == 4, (rhs, part)
                time, value, stop, tail = part["pwl"]
                assert (time, stop, tail) == (0, 2, 9), (rhs, part)
            else:
                value = part["vto" if name.startswith("M") else "value"]
            assert math.isclose(value, expected, rel_tol=2e-14), (rhs, name, expected, value)


def reference(binary, cases):
    # The batch .op table reports seven significant digits.
    deck = "Calculator cross-check\n.param x=3\n" + TWICE + "".join(
        f".param ref{i}='{rhs}'\nV{i} n{i} 0 {{ref{i}}}\n" for i, (rhs, _) in enumerate(cases))
    p = subprocess.run([binary, "-n", "-b"], input=deck + ".op\n.end\n",
                       text=True, capture_output=True, timeout=10)
    if p.returncode:
        raise AssertionError(p.stderr[:500])
    values = dict(re.findall(r"^\s*n(\d+)\s+(\S+)", p.stdout, re.M))
    for i, (rhs, expected) in enumerate(cases):
        value = float(values[str(i)])
        assert math.isclose(value, expected, rel_tol=5.1e-7), (rhs, expected, value)


def reused(binary):
    # The selected branch owns the name of the resistor an edit targets.
    circuit = """.param select=1
.subckt load p active=0
.if (active)
.param resistance=1k
Ron p 0 {resistance}
.else
.param resistance=2k
Roff p 0 {resistance}
.endif
.ends
V1 a 0 1
V2 b 0 1
Xleft a load active={select}
Xright b load
.op
.measure left i(V1)
.measure right i(V2)
"""
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "load.cir"
        path.write_text(circuit)
        lines = f"""base "{path}"
swap - select=0 Xright.active=1
stale - select=0 Xleft.Ron.r=7k
edit - select=0 Xleft.Roff.r=4k
undo -
"""
        p = subprocess.run([binary, "--stream", "--reuse"], input=lines, text=True,
                           capture_output=True, timeout=10)
    rows = [json.loads(line) for line in p.stdout.splitlines()]
    assert [row["case"] for row in rows] == ["base", "swap", "stale", "edit", "undo"], p
    assert p.returncode and rows[2]["error"]["code"] == "E_OVERRIDE", rows[2]
    for row, resistances in zip(rows, [(1000, 2000), (2000, 1000), (), (4000, 2000), (1000, 2000)]):
        if not resistances:
            assert row["status"] == "invalid" and row["solve"] == "not_run", row
            continue
        for key, resistance in zip(("left", "right"), resistances, strict=True):
            answer = row["results"][key]
            assert answer["unit"] == "A" and answer["status"] == "ok", row
            assert math.isclose(answer["value"], -1 / resistance, rel_tol=2e-13), row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary")
    parser.add_argument("--ngspice")
    args = parser.parse_args()
    shared = list(grammar())
    if args.ngspice:
        reference(args.ngspice, shared)
    for fmt in ("{}", "'{}'", "{{{}}}"):
        matrix(args.binary, [(fmt.format(rhs), expected) for rhs, expected in shared])
    # ngspice 47 rejects the adjacent % call and the signed exponent
    # inside a call. Both have independent and unambiguous expected values.
    matrix(args.binary, [("{x-2}", 11), ("{(x-2)}", 1), ("hypot(3,4)", 5),
                         ("limit(x,2,1)", 2), ("pwrs(-x,2)", -9),
                         ("twice(x)%twice(2)", 2), ("twice(2**-x)", .25)],
           ".param x-2=11\n")
    reused(args.binary)
