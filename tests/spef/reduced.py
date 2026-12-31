"""Independent admittance, noise and transistor checks for passive terminal reduction."""
import json
import math
from mirch.spef import read_spef


def ladder(n):
    lines = ['*SPEF "IEEE 1481-1998"', '*C_UNIT 1 FF', '*R_UNIT 1 OHM']
    for pin, neighbor in [("a", "b"), ("b", "a")]:
        lines.extend([f"*D_NET {pin} {4*n}", "*CONN", f"*P {pin} I", "*CAP"])
        for j in range(1, n+1):
            lines.extend([f"{j} {pin}:{j} 1", f"{n+j} {pin}:{j} {neighbor}:{j} 3"])
        lines.append("*RES")
        for j in range(1, n+1):
            start = pin if j == 1 else f"{pin}:{j-1}"
            lines.append(f"{j} {start} {pin}:{j} 12")
        lines.append("*END")
    return "\n".join(lines)+"\n"


def check(example, parse, solve, invoke, rejects):
    n, band, target = 70, 20e9, 1e-18
    text = ladder(n)
    full = parse(text).extract()
    model = full.reduce(band, error_f=target)
    info = model.report
    error = info["truncation_bound_f"]+info["arithmetic_allowance_f"]
    assert 0 < error <= target and 0 < info["order"] < n, info
    assert info["elements"] < len(full.components) and model.nodes == {"a": "p1", "b": "p2"}
    assert "a:1" not in model.manifest()["nodes"]
    rejects("order limit", lambda: full.reduce(band, error_f=target, max_order=2))
    rejects("arithmetic allowance", lambda: full.reduce(band, error_f=1e-32))

    # Common and odd excitation decouple the bus into independent
    # 1 fF and 7 fF sections. Fold each ladder from its open end.
    def admittance(f, c):
        y = 0j
        for _ in range(n):
            y += 2j*math.pi*f*c*1e-15
            y /= 1+12*y
        return y

    def driven(f, b):
        return (model.subckt()+model.instance({"a": "a", "b": "b"})+
                f"Va a 0 0 ac 1\nVb b 0 0 ac {b}\n.ac freq={f}\n")

    for f in [1e7, 2.141e9, 9.987e9, band]:
        even, odd = (admittance(f, c) for c in (1, 7))
        for b in (-1, 0, 1):
            deck = driven(f, b)
            values, _ = solve(deck+".measure re i(Va) real\n.measure im i(Va) imag\n")
            exact = ((1+b)*even+(1-b)*odd)/2
            observed = -complex(values["re"], values["im"])
            assert abs(exact-observed) <= math.tau*f*error*math.hypot(1, b), (f, b, observed, exact)
    # An ideal transformer exchanges zero net power. At a common
    # temperature the physical resistor noise must still reach the pins.
    row = json.loads(invoke("noise", "-", "--input", "Va", "--kelvin", "300",
                            "--band", "1e8", "1e10", "3",
                            text=driven(1e9, 0)+".measure j i(Va) mag\n"))
    for f, point in zip((1e8, 1e9, 1e10), row["results"]["j"]["points"], strict=True):
        conductance = sum(admittance(f, c).real for c in (1, 7))/2
        assert abs(point["output_psd"]/(4*1.380649e-23*300)-conductance) <= math.tau*f*error

    # A six-decade pole separation loses the fast arm in a one-pass
    # eigensolve of the Gram matrix. Check the actual exported RC arms.
    arms = """*SPEF "IEEE 1481-1998"
*C_UNIT 1 PF
*R_UNIT 1 OHM
*D_NET n 2
*CONN
*P a I
*CAP
1 u 1
2 v 1
*RES
1 a u 1
2 a v 1e6
*END
"""
    for fast in (1, 10):
        f = 1e12/(math.tau*fast)
        cell = parse(arms.replace("a u 1", f"a u {fast}")).extract().reduce(f, error_f=6e-25)
        s = 1j*math.tau*f
        caps, resistors = {}, {}
        for line in cell.subckt().splitlines():
            if line.startswith(("Cm", "Rm")):
                card, _, _, value = line.split()
                (caps if card[0] == "C" else resistors)[card[2:]] = float(value)
        y = sum(c/(1+s*resistors[k]*c) for k, c in caps.items())
        exact = sum(1e-12/(1+s*r*1e-12) for r in (fast, 1e6))
        assert abs(y-exact) < 6e-25, (fast, y, exact)

    # The two parallel RC sections have the same 21 fs constant.
    # C is singular, and a 10 ohm / 2.1 fF parallel branch suffices.
    balanced = arms.replace("*P a I", "*P a I\n*P b I").replace("1 u 1\n2 v 1",
                   "1 a u .007\n2 u b .003").replace("1 a u 1\n2 a v 1e6", "1 a u 3\n2 u b 7")
    equal = parse(balanced).extract().reduce(band, error_f=target)
    assert equal.report["order"] == 0 and equal.report["elements"] == 2, equal.subckt()
    val, _ = solve(equal.subckt()+"Xw a b wires\nVa a 0 0 ac 1\nVb b 0 0\n"
                   ".ac freq=1e9\n.measure re i(Va) real\n.measure im i(Va) imag\n")
    assert math.isclose(val["re"], -.1) and math.isclose(val["im"], -math.tau*2.1e-6)

    # Preserve both ends of a zero-ohm via and the identity of the
    # outside plate. Driving it high through a capacitor should yield
    # the same current as a single series RC arm to the grounded pad.
    cut = parse("""*SPEF "IEEE 1481-1998"
*C_UNIT 1 FF
*R_UNIT 1 OHM
*D_NET strap 15
*CONN
*P a I
*P b O
*CAP
1 v ext 15
*RES
1 a u 0
2 u b 0
3 u v 500
*END
*D_NET far 15
*CONN
*P ext I
*END
""").extract("strap", boundary="ports")
    equivalent = cut.reduce(band, error_f=target)
    assert equivalent.outside == {"ext": "far"}
    assert equivalent.report["order"] == 1
    assert equivalent.instance({"a": "a", "b": "b", "ext": "x"}) == "Xwire a b x wires\n"
    freq = 5e9
    circuit = ("Va a 0 0\nVx x 0 0 ac 1\nRb b 0 250\nXw a b x wires\n"
               f".ac freq={freq}\n.measure ia i(Va) imag\n.measure ib v(b) mag\n")
    current = 1j*math.tau*freq*15e-15
    exact = current/(1+500*current)
    for cell in (cut, equivalent):
        values, _ = solve(circuit+cell.subckt())
        assert abs(values["ia"]-exact.imag) < 1e-12 and values["ib"] < 1e-12, values

    # A pure resistor stub carries no current. Its terminal becomes
    # unused after reduction, so reject the stitch before emitting it.
    dangling = parse("""*SPEF "IEEE 1481-1998"
*C_UNIT 1 PF
*R_UNIT 1 OHM
*D_NET a 0
*CONN
*I da:Y O
*RES
1 da:Y u 12
*END
*D_NET b 2
*CONN
*I db:Y O
*CAP
1 db:Y 2
*END
""").extract()
    rejects("da:Y' has no RC element", lambda: dangling.reduce(band, error_f=target).stitch())

    # Attach a real nonlinear hierarchy, including host loading. The
    # single interior pole of the tee is retained exactly.
    path = example/"path.spef"
    host = (example/"path.cir").read_text()
    routed = read_spef(path, corner="typ").extract()
    link = routed.reduce(band, error_f=target).stitch()
    row = json.loads(invoke("spef", path, "--corner", "typ", "--stitch", "wires",
                            "--reduce-hz", str(band), "--error-f", str(target), "--json"))
    assert row["include"] == link.deck and row["host_nodes"] == link.nodes
    assert row["reduction"]["order"] == 1 and len(link.nodes) == 3
    reference, _ = solve(host.replace('.include "path.inc"', routed.stitch().deck))
    actual, _ = solve(host.replace('.include "path.inc"', link.deck))
    for name in ("launch", "near", "far"):
        assert abs(actual[name]-reference[name]) < 2e-15, (name, actual, reference)

    for options in [("--error-f", "1e-15"), ("--reduce-hz", "1e9")]:
        bad = json.loads(invoke("spef", "-", "--emit", "bad", "--json", *options, text=text, code=2))
        assert "subckt" not in bad and bad["error"]["code"] == "E_OPTION", bad
    for options in [("--reduce-hz", "1e308", "--error-f", "1e-18"),
                    ("--reduce-hz", "1e9", "--error-f", "0"),
                    ("--reduce-hz", "1e9", "--error-f", "1e-18", "--max-order", "0")]:
        bad = json.loads(invoke("spef", "-", "--emit", "bad", "--json", *options, text=text, code=1))
        assert "subckt" not in bad and bad["error"]["code"] == "E_SPEF", bad
