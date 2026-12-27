"""Replay a resistor-box certificate with exact rational arithmetic."""

import argparse
from collections import deque
from fractions import Fraction
import json
from pathlib import Path
import subprocess
import sys


def need(condition, message):
    if not condition:
        raise ValueError(message)


def number(x):
    # Mirch's deck values and trial voltages are binary64 quantities.
    return Fraction(float(x))


def verify(deck, proof, p, q, fraction, varied):
    need(deck["analysis"] == "op" and not deck["cascades"], "expected .op")
    # Checked inspect output carries declarations and exact physical paths.
    canonical = str if "bindings" in deck else str.lower
    tolerances = {canonical(k): v for k, v in varied.items()}
    need(len(tolerances) == len(varied), "duplicate --vary")
    nodes = [canonical(name) for name in proof["nodes"]]
    index = {name: i for i, name in enumerate(nodes)}
    n = len(index)
    need(len(nodes) == n == deck["nodes"] + 1, "invalid node list")
    ground = index["0"]
    a, b = index[canonical(p)], index[canonical(q)]
    need(proof["probe"] == [a, b], "different probe")
    fixed = {ground: Fraction(0)}
    current = [Fraction(0)] * n
    edges = []
    graph = [[] for _ in nodes]
    for device in deck["devices"]:
        i, j = (index[canonical(pin)] for pin in device["pins"])
        val = number(device["value"])
        if device["type"] == "v":
            need(ground in (i, j), "floating rail")
            rail = j if i == ground else i
            need(rail not in fixed, "duplicate rail")
            fixed[rail] = val if rail == i else -val
        elif device["type"] == "i":
            current[i] -= val
            current[j] += val
        else:
            need(device["type"] == "r" and val > 0, "unsupported device")
            k = len(edges)
            name, tol = proof["resistors"][k]
            need(name == device["name"], "different resistor order")
            tol = number(tol)
            want = tolerances.pop(canonical(name), fraction)
            need(tol == number(want) and 0 <= tol < 1, f"different tolerance on {name}")
            edges.append((i, j, val*(1-tol), val*(1+tol)))
            graph[i].append((k, j))
            graph[j].append((k, i))
    need(len(proof["resistors"]) == len(edges) and not tolerances, "unmatched resistors")

    # Independent current completion. Delete cotree branches by adjusting
    # injections, then strip leaves of the remaining deterministic forest.
    seen = set(fixed)
    todo = deque(sorted(fixed))
    forest = []
    tree = set()
    while todo:
        i = todo.popleft()
        for k, j in graph[i]:
            if j not in seen:
                forest.append((k, i, j))
                tree.add(k)
                todo.append(j)
                seen.add(j)
    need(len(seen) == n, "a component floats")

    # On small cases independently reconstruct the exact edge transfer
    # B'G^-1 B. This avoids assumptions about sparse ordering or intervals.
    active = [i != j and (i not in fixed or j not in fixed) for i, j, _, _ in edges]
    nominal = [(low+high)/2 for _, _, low, high in edges]
    fractions = [(high-low)/(low+high) for _, _, low, high in edges]
    initial = ["?" if active[k] and tol else "+" for k, tol in enumerate(fractions)]
    free = [i for i in range(n) if i not in fixed]

    def projection():
        m = len(free)
        need(m <= 96 and len(edges) <= 400,
             "exact dense replay of --refine is limited to 96 free nodes and 400 resistors")
        rows = {i: [Fraction(0)]*(2*m) for i in free}
        col = {i: k for k, i in enumerate(free)}
        for k, (i, j, _, _) in enumerate(edges):
            for u, w in ((i, j), (j, i)):
                if u in rows:
                    rows[u][col[u]] += 1 / nominal[k]
                    if w in rows:
                        rows[u][col[w]] -= 1 / nominal[k]
        for i in free:
            rows[i][col[i]+m] = Fraction(1)
        for i in free:
            pivot = rows[i][col[i]]
            rows[i] = [x/pivot for x in rows[i]]
            for j in free:
                if i != j and (factor := rows[j][col[i]]):
                    rows[j] = [x-factor*y for x, y in zip(rows[j], rows[i])]

        def inv(i, j):
            return rows[i][m + col[j]] if i in rows and j in rows else Fraction(0)
        return [[abs(inv(i,u)-inv(i,w)-inv(j,u)+inv(j,w)) for u, w, _, _ in edges]
                for i, j, _, _ in edges]

    transfer = projection() if proof["neg"].get("steps") or proof["pos"].get("steps") else None

    def radius(v, d, known, probe):
        need(len(v) == n and len(d) == len(edges), "invalid sign dimensions")
        need(all(v[i] == (0 if probe else x) for i, x in fixed.items()), "incorrect sign bias")
        rhs = current.copy()
        if probe:
            rhs = [Fraction(0)]*n
            rhs[a] += 1
            rhs[b] -= 1
        free_drop = []
        for k, (i, j, low, high) in enumerate(edges):
            r = {"?": nominal[k], "+": high, "-": low}[known[k]]
            flow = (v[i]-v[j])/r
            rhs[i] -= flow
            rhs[j] += flow
            free_drop.append(abs(v[i]-v[j]) if known[k] == "?" else 0)
            need(d[k] > 0, "invalid sign radius")
        defect = sum(abs(rhs[i]) for i in free)

        def advance(delta):
            omega = [(1/edge[2]-1/nominal[k])*(free_drop[k]+delta[k])
                     for k, edge in enumerate(edges)]
            return [nominal[k]*defect + sum(x*y for x, y in zip(row, omega))
                    for k, row in enumerate(transfer)]

        # First try the strict positive-map bound. For a looser elementwise
        # map, bound the unexpanded signed tail using the energy norm.
        remaining = {k for k, used in enumerate(active) if used}
        direct = advance(d)
        if all(direct[k] < d[k] for k in remaining):
            return
        tau = max(fractions[k]/(1-fractions[k]) for k in remaining)
        need(0 < tau < 1, "no positive-map enclosure")
        mass = tau**2 * sum(free_drop[k]**2/nominal[k] for k in remaining)
        noise = defect**2 * sum(nominal[k] for k in remaining)
        delta = [0]*len(edges)
        for it in range(9):
            for k in sorted(remaining):
                if d[k] <= delta[k]:
                    continue
                # Check room >= sqrt(mass)+sqrt(noise) by squaring twice.
                room2 = ((d[k]-delta[k])*(1-tau)/tau**it)**2 / nominal[k]
                excess = room2-mass-noise
                if excess >= 0 and excess**2 >= 4*mass*noise:
                    remaining.remove(k)
            if not remaining:
                return
            delta = advance(delta)
        raise ValueError(f"no enclosure for edge {min(remaining)}")

    def restrict(s, steps):
        known = initial
        for step in steps:
            x, z, dx, dz = [list(map(number, step[key])) for key in ("x","z","dx","dz")]
            radius(x, dx, known, False)
            radius(z, dz, known, True)
            updates = step["fixed"]
            need(len(updates) == len(edges), "incomplete signs")
            for k, (i, j, _, _) in enumerate(edges):
                if updates[k] == known[k]:
                    continue
                need(known[k] == "?", "reassigned edge")
                u, w = x[i]-x[j], z[i]-z[j]
                need(abs(u) > dx[k] and abs(w) > dz[k], "ambiguous sign")
                need(updates[k] == ("+" if s*u*w > 0 else "-"), "wrong endpoint")
            known = updates
        return known

    def replay(s, candidate, signs):
        alpha = number(candidate["alpha"])
        v, u = [list(map(number, candidate[key])) for key in ("v", "u")]
        need(alpha > 0 and len(v) == n and len(u) == len(edges), "invalid dimensions")
        need(all(v[i] == target for i, target in fixed.items()), "rail voltage mismatch")
        rhs = current.copy()
        rhs[a] += s*alpha
        rhs[b] -= s*alpha
        for k, (i, j, _, _) in enumerate(edges):
            if k not in tree:
                rhs[i] -= u[k]
                rhs[j] += u[k]
        for k, root, leaf in reversed(forest):
            u[k] = rhs[leaf] if edges[k][0] == leaf else -rhs[leaf]
            rhs[root] += rhs[leaf]
        total = Fraction(0)
        for k, (i, j, low, high) in enumerate(edges):
            if i == j or (i in fixed and j in fixed):
                continue
            slope = v[i] - v[j]
            choices = (low, high) if signs[k] == "?" else (low if signs[k] == "-" else high,)
            total += max((r*u[k] - slope)**2/r for r in choices)
        return s*(v[a]-v[b]) + total/(4*alpha)

    for key, s in (("neg", -1), ("pos", 1)):
        side = proof[key]
        signs = side["signs"]
        need(len(signs) == len(edges) and not set(signs) - set("+-"), "invalid corner")
        for label, direction, target, at in (
            ("global", s, side["outer"], restrict(s, side.get("steps", []))),
            ("upper", s, side["witness_hi"], signs),
            ("lower", -s, -side["witness_lo"], signs),
        ):
            exact = replay(direction, side[label], at)
            need(exact <= number(target), f"{key} {label} does not certify {target}")
    return (-proof["neg"]["outer"], -proof["neg"]["witness_lo"],
            proof["pos"]["witness_lo"], proof["pos"]["outer"])


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("mirch")
    args.add_argument("deck")
    args.add_argument("proof", type=Path)
    args.add_argument("fraction", type=float)
    args.add_argument("positive")
    args.add_argument("negative", nargs="?", default="0")
    args.add_argument("--vary", action="append", default=[])
    args.add_argument("--experiment")
    args.add_argument("--mi", action="store_true")
    args.add_argument("--legacy", action="store_true")
    args.add_argument("--set", action="append", default=[], metavar="NAME=VALUE")
    ns = args.parse_args()
    varied = {}
    for item in ns.vary:
        k, value = item.split("=")
        need(k not in varied, "duplicate --vary")
        varied[k] = float(value)
    command = [ns.mirch, "--inspect", ns.deck]
    if ns.experiment:
        command.extend(["--experiment", ns.experiment])
    if ns.mi:
        command.append("--mi")
    if ns.legacy:
        command.append("--legacy")
    for assignment in ns.set:
        need("=" in assignment and not assignment.startswith("--"), "expected --set NAME=VALUE")
        command.append(assignment)
    raw = subprocess.check_output(command, text=True)
    verify(json.loads(raw), json.loads(ns.proof.read_text()), ns.positive,
           ns.negative, ns.fraction, varied)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, IndexError, OSError, subprocess.CalledProcessError) as e:
        sys.exit(f"verify: {e}")
