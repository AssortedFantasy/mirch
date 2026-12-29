"""Verify reduction, cache boundaries and orientation against independent nodal equations."""
import cmath
import math
from pathlib import Path


def dense(a, b):
    """Small complex Gaussian elimination in physical node order."""
    for j in range(len(b)):
        for i in range(j+1, len(b)):
            w = a[i][j] / a[j][j]
            for k in range(j+1, len(b)):
                a[i][k] -= w*a[j][k]
            b[i] -= w*b[j]
    for i in reversed(range(len(b))):
        b[i] = (b[i] - sum(a[i][k]*b[k] for k in range(i+1, len(b)))) / a[i][i]
    return b


def mesh(ac, overrides):
    # Three rows, seven columns, reversed second supply, shunts and bridges.
    fixed = {0: 0, 22: overrides.get("V1.dc", 1.1), 23: -overrides.get("V2.dc", .15)}
    edges = {"R1": (22, 1, 290), "R2": (23, 15, 500),
             "R3": (7, 0, 850), "R4": (21, 0, 630),
             "C1": (6, 19, 4e-9), "C2": (1, 8, 1e-9)}
    for n in range(1, 22):
        if n % 7:
            edges[f"Rx{n}"] = n, n+1, 70+n*17
        if n <= 14:
            edges[f"Ry{n}"] = n, n+7, 310+n*19
        edges[f"Cg{n}"] = n, 0, 3e-10*n
    freq = overrides.get("freq", 13240)
    amp = overrides.get("I1.dc", 77e-6)
    prefix = "AC " if ac else ""
    lines = [f"V1 22 0 {prefix}1.1", f"V2 0 23 {prefix}.15", f"I1 7 18 {prefix}77u"]
    a = [[0j]*21 for _ in range(21)]
    b = [0j]*21
    b[6] -= amp
    b[17] += amp
    for name, (p, n, value) in edges.items():
        lines.append(f"{name} {p} {n} {value}")
        value = overrides.get(name+"."+name[0].lower(), value)
        y = (2j*math.pi*freq*value if ac else 0) if name.startswith("C") else 1/value
        for u, v in [(p, n), (n, p)]:
            if u in fixed:
                continue
            a[u-1][u-1] += y
            if v in fixed:
                b[u-1] += y*fixed[v]
            else:
                a[u-1][v-1] -= y
    x = [0, *dense(a, b)]
    values = {"v(7)": x[7], "v(19,6)": x[19]-x[6],
              "i(V1)": (x[1]-fixed[22])/overrides.get("R1.r", 290),
              "i(V2)": (fixed[23]-x[15])/overrides.get("R2.r", 500)}
    lines += [".param freq=13240", ".ac freq={freq}" if ac else ".op"]
    expected = {}
    for i, (probe, z) in enumerate(values.items()):
        modes = [("real", z.real), ("imag", z.imag), ("mag", abs(z)),
                 ("phase", math.degrees(cmath.phase(z)))] if ac else [("", z.real)]
        for mode, value in modes:
            name = f"m{i}{mode}"
            expected[name] = value
            lines.append(f".measure {name} {probe} {mode}")
    return "\n".join(lines) + "\n", expected


def check(binary, sequence):
    with sequence(binary) as seq:
        for ac in [False, True]:
            deck = Path("mesh")
            deck.write_text(mesh(ac, {})[0])
            params = {"freq": 1.2e5} if ac else {"V2.dc": -.4, "I1.dc": -2e-4}
            for i, edits in enumerate([{"R1.r": 1200}, {"R1.r": 930}, {},
                                       {"C1.c": 42e-9, "R3.r": 490}, {"R2.r": 130},
                                       {"R1.r": 160, **params}, {"R1.r": 170, **params},
                                       {"R1.r": 110}, {}]):
                path = "mesh" if i == 0 else "-"
                row = seq.ask(path, *(f"{k}={v}" for k, v in edits.items()))
                stats = row["stats"]
                if stats["method"] != ("ports-ac" if ac else "ports-op"):
                    raise AssertionError(f"case {i} {edits} unexpected fallback {stats}")
                if i in (1, 6) and stats["factor_columns"] >= 21:
                    raise AssertionError(f"case {i} unnecessary full factorization {stats}")
                for q, expected in mesh(ac, edits)[1].items():
                    value = row["results"][q]["value"]
                    if not math.isclose(value, expected, rel_tol=5e-10, abs_tol=5e-14):
                        raise AssertionError(f"AC={ac}, edits {edits}, {q}: {value} vs {expected}")
            seq.check("mesh", "R1.r=0", frozen=True, error=True)
            seq.check("mesh", *(f"Rx{k}.r=1k" for k in range(1, 12) if k % 7),
                      frozen=True)
            if ac:
                seq.check("mesh", "R1.r=1200", "V1.dc=1", frozen=True)
                seq.check("mesh", "freq=-1", frozen=True, error=True)
        # Disconnected edited edge, floating hidden island and ideal-source loop.
        for body in ["R1 a b 1k", "R1 a 0 1k\nR2 b c 1k",
                     "R1 a 0 1k\nV1 a 0 1\nV2 a 0 1"]:
            Path("bad").write_text(body+"\nI1 a 0 1m\n.op\n.measure v v(a)\n")
            seq.check("bad", "R1.r=9k", error=True)
        Path("phase").write_text("V1 in 0 ac 1\nR1 in x 1k\nR2 x 0 2k\n"
                                 ".ac freq=1k\n.measure z v(x,x) phase\n")
        seq.check("phase", "R1.r=3k", error=True)
        Path("active").write_text("V1 in 0 1\nR1 in x 1k\nG1 x 0 in 0 1m\n"
                                  ".op\n.measure a v(x)\n")
        seq.check("active", "R1.r=2k")

        # A tiny shunt drop magnifies a tiny matrix residual into a much
        # larger terminal error. An answer must survive undo, reordering
        # and an edit to an unrelated port, even when two solvers differ.
        Path("undo").write_text("V1 a 0 AC 1\nRa a b 100\nRb b c 2n\nRc b c 2n\n"
                                "Rd c d 100\nRl d 0 1k\n.ac freq=1k\n.measure v v(d) real\n")
        first = seq.ask("undo")["results"]
        changed = seq.ask("-", "Rl.r=1000.001")["results"]
        again = seq.ask("-")["results"]
        if first != again or not first["v"]["value"] < changed["v"]["value"]:
            raise AssertionError(f"wrong direction or history-dependent undo {first} {changed} {again}")
        for result, r in ((first, 1000), (changed, 1000.001)):
            if abs(result["v"]["value"] - r/(r+200+1e-9)) > 1e-9:
                raise AssertionError(f"incorrect divider answer {result}")
        one = seq.ask("-", "Ra.r=72", "Rl.r=2100")["results"]
        seq.ask("-", "Rc.r=2.5n")
        two = seq.ask("-", "Rl.r=2100", "Ra.r=72")["results"]
        if one != two or first != seq.ask("-", "Rl.r=1k")["results"]:
            raise AssertionError("identical effective values changed after reordering")

        # Cancellation inside the compensation word must not erase the
        # only net injection. Equally valid with wide or narrow long double.
        for ac in (False, True):
            prefix = "ac " if ac else ""
            lines = [f"I{i} 0 x {prefix}{drive}"
                     for i, drive in enumerate(("1", "1e-20", "1e-40", "-1", "-1e-20"))]
            lines += ["R1 x 0 1e35", ".ac freq=1k" if ac else ".op",
                      ".measure sense v(x)" + (" real" if ac else "")]
            if ac:
                lines.append(".measure gain vdb(x)")
            Path("opposed").write_text("\n".join(lines) + "\n")
            for index, load in enumerate([1e35, 3e35, 1e35]):
                case = seq.ask("-" if index else "opposed", f"R1.r={load}")
                results = case["results"]
                assert case["stats"]["method"] == ("ports-ac" if ac else "ports-op"), case
                assert math.isclose(results["sense"]["value"], load*1e-40, rel_tol=1e-14), case
                if ac:
                    assert math.isclose(results["gain"]["value"], 20*math.log10(load*1e-40),
                                        abs_tol=1e-12), case

        # Twelve sections exceed the exact small-network work budget. A
        # common-mode edit cannot change any drop. A one-ulp imbalance
        # produces twelve equal drops. Include a reversed source and an undo.
        ladder = [f"R{i} n{i} n{i+1} 1k" for i in range(12)]
        lines = [".param drive=1", "V1 n0 0 ac 1", "V2 0 n12 ac {-drive}", *ladder,
                 ".ac freq=1k", ".measure dv v(n2,n3) real", ".measure rail v(n0) real",
                 ".measure source i(V1) real"]
        Path("common").write_text("\n".join(lines)+"\n")
        for k, level in enumerate([1., math.nextafter(1., 2.), math.nextafter(1., 0), 1.]):
            row = seq.ask("common" if not k else "-", f"drive={level!r}")
            assert row["stats"]["method"] == "ports-ac", row
            r = row["results"]
            drop = (1.-level)/12
            assert math.isclose(r["dv"]["value"], drop, rel_tol=1e-11), row
            assert r["rail"]["value"] == 1., row
            assert math.isclose(r["source"]["value"], -drop/1000, rel_tol=1e-11), row
