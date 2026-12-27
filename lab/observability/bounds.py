"""Find terminally indistinguishable passive RC graphs with opposite hidden decisions."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import subprocess


def read(deck, binary):
    proc = subprocess.run([binary, "--inspect", deck], capture_output=True, text=True)
    if proc.returncode:
        raise ValueError(proc.stderr.strip())
    data = json.loads(proc.stdout, parse_float=lambda v: F(float(v)), parse_int=F)
    edges, caps, ports, names = {}, {}, set(), set()
    if data.get("cascades"):
        raise ValueError("expand cascades before auditing")
    for d in data["devices"]:
        if d["type"] not in ("v", "r", "c"):
            raise ValueError("use voltage sources, resistors and grounded capacitors only")
        a, b = sorted(x.lower() for x in d["pins"])
        if a == b:
            raise ValueError("repeated terminal on " + d["name"])
        names.update((a,b))
        if d["type"] == "r":
            edges[a,b] = edges.get((a,b), F(0)) + 1/d["value"]
        elif "0" not in (a,b):
            raise ValueError("ground all sources and capacitors")
        elif d["type"] == "c":
            node = b if a == "0" else a
            if d.get("ic", 0):
                raise ValueError("initial charge must be zero")
            caps[node] = caps.get(node, F(0)) + d["value"]
        else:
            if d.get("value") != 1 or d["pins"][1] != "0":
                raise ValueError("use a +1 V source from each observed port to ground")
            if d["pins"][0].lower() in ports:
                raise ValueError("duplicate ideal source at " + d["pins"][0])
            ports.add(d["pins"][0].lower())
    hidden = names - {"0"} - ports
    if not hidden or not ports or len(hidden) > 64:
        raise ValueError("require at least one observed port and 1 to 64 hidden nodes")
    return sorted(ports), sorted(hidden), edges, caps


def solve(a, rhs):
    """Exact joint Dirichlet solve. The resistor block must be positive definite."""
    n = len(a)
    rows = [r + v for r,v in zip(a, rhs, strict=True)]
    for i in range(n):
        p = rows[i][i]
        if p <= 0:
            raise ValueError("floating resistor block")
        rows[i] = [x / p for x in rows[i]]
        for j in range(n):
            s = rows[j][i]
            if j != i and s:
                rows[j] = [x-s*y for x,y in zip(rows[j], rows[i], strict=True)]
    return [r[n:] for r in rows]


def audit(graph, target):
    ports, hidden, edges, _ = graph
    if target not in hidden:
        raise ValueError("target must be a hidden node")
    def g(i, j):
        return edges.get(tuple(sorted((i,j))), F(0))
    def diag(i):
        return sum(v for pair,v in edges.items() if i in pair)

    # u is the nominal solution for all ports at +1 V. z solves for 1 A
    # injected at k under grounded ports and thus z[k] is the impedance.
    a = [[diag(i) if i == j else -g(i,j) for j in hidden] for i in hidden]
    rhs = [[sum(g(i,b) for b in ports), F(i == target)] for i in hidden]
    pairs = solve(a, rhs)
    u = {b: F(1) for b in ports}
    z = {b: F(0) for b in ports}
    for i, pair in zip(hidden, pairs, strict=True):
        u[i], z[i] = pair
        if u[i] <= 0:
            raise ValueError("each hidden node needs a resistive path to a port")
    # At the lower endpoint every hidden shunt is zero. At the upper
    # endpoint the most constrained port has zero remaining shunt.
    limits = {}
    for b in ports:
        slack = diag(b) - sum(g(b,j)*u[j] for j in u if j != b)
        cost = sum(g(b,j)*z[j] for j in hidden)
        if cost:
            limits[b] = slack / cost
    if not limits:
        raise ValueError("target disconnected from the ports")
    budget = min(limits.values())
    tmax = {i: u[i]+budget*z[i] for i in u}
    return u, tmax, z[target], min(limits, key=limits.get)


def transformed(graph, t):
    """Return exact edge conductances, with ground shunts recovered by row sums."""
    ports, hidden, edges, caps = graph
    new = {}
    shunts = {i: F(0) for i in ports+hidden}
    for (i,j), g in edges.items():
        if i != "0" and j != "0":
            new[i,j] = t[i]*g*t[j]
        for a,b in ((i,j), (j,i)):
            if a != "0":
                shunts[a] += t[a]*g*(t[a] - t.get(b,0))
    for i, g in shunts.items():
        if g < 0:
            raise ValueError("would require a negative resistor")
        if g:
            new[tuple(sorted((i,"0")))] = g
    return ports, hidden, new, {i: c*t[i]**2 for i,c in caps.items()}


def deck(graph):
    ports, _, edges, caps = graph
    lines = [f"V{k} {b} 0 1" for k,b in enumerate(ports)]
    lines += [f"R{k} {i} {j} {float(1/g):.17g}" for k,((i,j),g) in enumerate(edges.items())]
    lines += [f"C{k} {i} 0 {float(c):.17g}" for k,(i,c) in enumerate(caps.items())]
    return "\n".join(lines) + "\n"


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("deck", type=Path)
    args.add_argument("node", type=str.lower)
    args.add_argument("--threshold", type=F, required=True, help="volts with all ports at 1 V")
    args.add_argument("--mirch", default="out/mirch")
    args.add_argument("--emit", type=Path, help="create directory with the two witness circuits")
    a = args.parse_args()
    graph = read(a.deck, a.mirch)
    low, high, z, port = audit(graph, a.node)
    minimum, maximum = low[a.node]/high[a.node], F(1)
    out = {"range_V": [str(minimum), str(maximum)], "nominal_V": str(low[a.node]),
           "limiting_port": port,
           "status": "ambiguous" if minimum < a.threshold < maximum else "no_straddling_pair"}
    # Discrimination is maximized when R equals the geometric mean
    # of the hidden Thevenin resistances in the two endpoint worlds.
    optimum = z/(low[a.node]*high[a.node])
    out["best_shunt_ohm"] = str(optimum)
    out["difference_A"] = str(low[a.node]**2 / z * (1-minimum)/(1+minimum))
    if a.emit:
        a.emit.mkdir(parents=True, exist_ok=False)
        for tag, t in (("min", high), ("max", low)):
            s = deck(transformed(graph, t)) + ".op\n.measure target v(" + a.node + ")\n"
            (a.emit/(tag+".cir")).write_text(s)
    print(json.dumps(out))


if __name__ == "__main__":
    try:
        main()
    except (OSError, OverflowError, ValueError) as exc:
        raise SystemExit(str(exc))
