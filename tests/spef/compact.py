"""Check exact simplification and adaptive reduction across shared terminal pins."""
import json
import math


def branches(n):
    # Three disjoint internal ladders in parallel with a local load.
    # They share their driver, so their terminal current errors can add.
    lines = ['*SPEF "IEEE 1481-1998"', "*C_UNIT 1 FF", "*R_UNIT 1 OHM",
             f"*D_NET wire {3*n+3}", "*CONN", "*P a I", "*CAP", "1 a 3"]
    resistors = ["*RES"]
    for k in range(3):
        end = "a"
        for j in range(n):
            node = f"n{k}_{j}"
            lines.append(f"{len(lines)} {node} 1")
            resistors.append(f"{len(resistors)} {end} {node} {12*(k+1)}")
            end = node
    return "\n".join([*lines, *resistors, "*END"])+"\n"


def check(example, parse, solve, invoke, rejects):
    # Parallel R/C, shorted pin, dangling stub and a degree-two
    # junction. A 1 aF plate prevents elimination of the next one.
    text = """*SPEF "IEEE 1481-1998"
*C_UNIT 1 FF
*R_UNIT 1 OHM
*D_NET wire 15.001
*CONN
*P a I
*P b O
*P c O
*CAP
1 x .001
2 b 6
3 c 9
*RES
1 a via 0
2 via u 50
3 u x 100
4 x a 300
5 x b 20
6 b c 0
7 c unused 30
8 b c 40
*END
"""
    full = parse(text).extract()
    compact = full.compact()
    assert set(compact.nodes) == {"a", "b", "c"} and compact.nodes["c"] == full.nodes["c"]
    assert compact.report["elements"] == 5 and compact.report["eliminated_junctions"] == 2
    assert "models" not in compact.report
    expected = "Ra a x 100\nRb x b 20\nVb b c 0\nCx x 0 1e-18\nCo c 0 15f\n"
    host = "Va a 0 0 ac 1\nRc c 0 77\n.ac freq=80e9\n.measure ri i(Va) real\n.measure im v(c) imag\n"
    ref, _ = solve(host+expected)
    for net in (full, compact):
        values, _ = solve(host+net.subckt()+"Xw a b c wires\n")
        assert all(math.isclose(x, ref[k], rel_tol=1e-10) for k, x in values.items()), values
    # A projection request needs both the band and the error target.
    rejects("band_hz", lambda: full.compact(error_f=1e-18))
    rejects("error_f", lambda: full.compact(band_hz=1e8))
    rejects("max_order", lambda: full.compact(band_hz=1e8, error_f=1e-18, max_order=0))

    n, band, goal = 80, 15e9, 1e-18
    text = branches(n)
    full = parse(text).extract()
    cell = full.compact(band_hz=band, error_f=goal)
    info = cell.report
    assert info["elements"] < info["exact_elements"] == info["source_elements"]
    assert len(info["models"]) == 3 and not info["kept"]
    assert 0 < info["estimated_error_f"] <= goal
    assert info["estimated_error_f"] == math.fsum(
        v[k] for v in info["models"] for k in ("truncation_bound_f", "arithmetic_allowance_f"))
    for f in (25e6, .67*band, band):
        s = 1j*math.tau*f
        y = 3e-15*s
        for ohms in (12, 24, 36):
            arm = 0j
            for _ in range(n):
                arm += 1e-15*s
                arm /= 1+arm*ohms
            y += arm
        data, _ = solve(cell.subckt()+f"Xw a wires\nVa a 0 0 ac 1\n.ac freq={f}\n"
                        ".measure re i(Va) real\n.measure im i(Va) imag\n")
        assert abs(y+complex(data["re"], data["im"])) <= abs(s)*info["estimated_error_f"]
    options = ["spef", "-", "--emit", "wires", "--compact", "--json",
               "--reduce-hz", str(band), "--error-f", str(goal)]
    row = json.loads(invoke(*options, text=text))
    assert row["subckt"] == cell.subckt() and row["compaction"] == info
    row = json.loads(invoke(*options, "--max-order", "1", text=text))
    fallback = row["compaction"]
    assert fallback["kept"]["projection_failed"] == 3 and not fallback["models"]
    assert "order limit" in fallback["first_refusal"]["reason"]
    assert fallback["elements"] == len(full.components)
    # More than 64 total pins are fine if the independent blocks fit.
    extra = "".join(f"*D_NET d{i} 1\n*CONN\n*P p{i} I\n*CAP\n1 p{i} 1\n*END\n" for i in range(70))
    wide = parse(text+extra).extract()
    rejects("64 distinct terminals", lambda: wide.reduce(band, error_f=goal))
    summary = wide.compact(band_hz=band, error_f=goal).report
    assert summary["elements"] == info["elements"]+70 and summary["models"] == info["models"]
    row = json.loads(invoke("spef", example/"path.spef", "--stitch", "pathrc", "--corner", "typ",
                            "--compact", "--json"))
    assert row["compaction"]["elements"] == 7 and len(row["bindings"]) == 3
    row = json.loads(invoke("spef", "-", "--compact", "--json", text=text, code=2))
    assert row["error"]["code"] == "E_OPTION"
