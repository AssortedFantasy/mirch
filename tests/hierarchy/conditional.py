"""Branch selection must precede binding, indexing, replica grouping and model caching."""

import json
import math
from pathlib import Path
import subprocess


def conditional(binary, root, run, expect):
    def replay(deck, cases):
        path = root / "top.cir"
        path.write_text(deck)
        text = "".join(f"c{i} {path if not i else '-'} {args}\n"
                       for i, (args, _) in enumerate(cases))
        proc = subprocess.run([binary, "--batch", "--reuse"], input=text,
                              text=True, capture_output=True, timeout=5)
        rows = [json.loads(line) for line in proc.stdout.splitlines()]
        assert len(rows) == len(cases), (text, proc)
        for (args, current), row in zip(cases, rows, strict=True):
            if isinstance(current, str):
                assert row["error"]["code"] == current, row
                run(deck, *args.split(), error=current)
            else:
                expect(row, "supply", current)
                assert row["results"] == run(deck, *args.split())["results"], (args, row)
        return rows

    # The same name refers to a private node when the declaration is inactive.
    rails = """V1 n 0 1
.subckt load
R1 n 0 1k
.ends
X1 load
.param mode=1
.if (mode)
.global N
.endif
.op
.measure supply i(V1)
"""
    replay(rails, [("", -1e-3), ("mode=0", 0), ("", -1e-3)])

    pair = """V1 n 0 1
.IF (mode)
Rfast n 0 1k
.ELSE
Rslow n 0 2k
.ENDIF
.param mode=1
.op
.measure supply i(V1)
"""
    replay(pair, [("", -1e-3), ("mode=0", -5e-4), ("mode=0 Rfast.r=3k", "E_OVERRIDE"),
                  ("mode=-1", -1e-3), ("mode=0 Rslow.r=4k", -2.5e-4), ("", -1e-3)])
    # A single named draw must feed both the selector and the witness
    # voltage. A later unselected distribution has no valid direct site.
    sampled = """V1 p 0 1
.param draw='aunif(0,1)'
.func high(x) {x > 0}
Vtest t 0 {draw}
.if (high(draw))
Rchoice p 0 1k
.elseif (draw <= 0)
Rchoice p 0 2k
.elseif (agauss(0,1,1))
Rchoice p 0 3k
.endif
.op
.measure supply i(V1)
.measure sample v(t)
"""
    run(sampled, error="E_STOCHASTIC")
    cases = []
    for seed in (1, 3, 1):
        witness = run(".param draw='aunif(0,1)'\nVtest t 0 {draw}\n.op\n.measure sample v(t)\n",
                      "--seed", str(seed))
        value = witness["results"]["sample"]["value"]
        cases.append((f"--seed {seed}", -1e-3 if value > 0 else -5e-4))
    rows = replay(sampled, cases)
    assert rows[0]["results"] == rows[2]["results"], rows
    assert rows[0]["results"]["sample"] != rows[1]["results"]["sample"], rows

    # Even a constant card must be replaced. No card parameter dependency
    # reveals the change. Reverse leakage at 1 V is -Is to printed precision.
    model = """V1 n 0 1
.param mode=1
.if (mode)
.model j d is=1n
.else
.model j d is=3n
.endif
D1 0 n j
.op
.measure supply i(V1)
"""
    replay(model, [("", -1e-9), ("mode=0", -3e-9), ("", -1e-9)])
    cells = root / "choice.inc"
    cells.write_text(""".subckt pick p flag=1
.if {flag}
.param leakage=1n
.elseif (flag +
+ 1)
.param leakage=3n
.else
.param leakage='1/0'
.endif
.if (flag)
.model j d is={leakage}
D1 0 p j
.elseif (1)
.model j d is={leakage}
D1 0 p j
.elseif (1/0)
Xrecursive p pick
.endif
.ends
""")
    deck = """V1 n 0 1
.include choice.inc
Xa n pick
Xb n pick flag=0
.op
.measure supply i(V1)
"""
    replay(deck, [("", -4e-9), ("Xb.flag=1", -2e-9), ("Xa.flag=0", -6e-9), ("", -4e-9)])
    a, b = run(deck, "--inspect")["devices"][1:]
    assert a["origin"] == f"{cells}:12 in Xa" and b["origin"] == f"{cells}:15 in Xb", (a, b)
    run(deck.replace("flag=0", "flag={bad}"), error="E_PARAM", detail="bad")
    cells.write_text(cells.read_text().replace("(flag +", "(missing +"))
    run(deck, error="E_PARAM", detail=f"{cells}:4 in Xb")
    # A guard around a definition is global. The guard inside it is
    # instance-dependent. Inactive arms never enter the size preflight.
    bank = """V1 n 0 1
.param mode=1
.if (mode)
.subckt cell p load=1
.if (load)
R1 p 0 1k
.else
R1 p 0 2k
.endif
.ends
.else
.subckt cell p load=1
R1 p 0 3k
.ends
.if (mode)
.if (1/0)
Xmissing n bad
.endif
.endif
.endif
.parallel 3 n
Xbank n cell
.endparallel
.op
.measure supply i(V1)
"""
    replay(bank, [("", -3e-3), ("mode=0", -1e-3), ("Xbank[1].load=0", -2.5e-3)])
    for bad in (".elseif (1)", ".else", ".endif", ".if", ".if (1)",
                ".if (1)\n.else\n.else\n.endif", ".if (1)\n.else\n.elseif (1)\n.endif",
                ".if (0)\n.else foo\n.endif", ".if (1)\n.endif foo",
                ".if (1)\n.include bad.inc\n.endif", ".if (1)\n.op\n.endif",
                ".if (1)\n.subckt cell n\n.endif\n.ends",
                ".subckt cell n\n.if (1)\n.ends\n.endif",
                ".if (1)\n" * 65 + ".endif\n" * 65):
        run("V1 n 0 1\n.op\n" + bad + "\n", error="E_CONDITIONAL")
    run(pair.replace("Rfast", "Rfast n 0 1k\nRfast"), error="E_DUPLICATE")
    run(pair.replace("(mode)", "(1/0)"), error="E_PARAM", detail="top.cir:2")
    run(pair.replace("Rfast n 0 1k", "Rfast n 0 {missing}"), error="E_PARAM", detail="top.cir:3")
    # Inactive arms can contain unavailable cells, calls and model fields.
    hidden = """.if (agauss(0,1,1))
.param x='1/0'
.model nope unsupported
Ebad (
Xbad n nowhere
.endif"""
    expect(run(pair.replace("Rslow n 0 2k", hidden)), "supply", -1e-3)

    # A front end strapped for unity gain has Rth=500 ohms. Its divided
    # sibling has Rth=1k and Vth=0.5 V. Both filter capacitors are 1 nF.
    example = (Path(__file__).parents[2] / "examples/range.cir").read_text()
    low = 1 - math.exp(-2)
    high = .5 * (1 - math.exp(-1))
    for args, first, second in [((), low, high), (("Xlow.divide=1", "Xhigh.divide=0"), high, low)]:
        row = run(example, *args)
        expect(row, "low_at_1u", first)
        expect(row, "high_at_1u", second)
        expect(row, "source_at_1u", (low - 1) / 500 + (high - 1) / 2000)
