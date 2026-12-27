"""Prove an all-time voltage guard on a Mirch level-1 deck, or decline."""
import argparse
from collections import defaultdict
from dataclasses import dataclass
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction as Q
import hashlib
import json
import subprocess
import sys

from invariant import invariant
from regions import partitions, path_bound
from witness import violation


class Unsupported(Exception):
    pass


def require(ok, why):
    if not ok:
        raise Unsupported(why)


def show(x, up=False):
    """Print a one-sided decimal, preserving the direction in machine output."""
    with localcontext() as ctx:
        ctx.prec = 22
        ctx.rounding = ROUND_CEILING if up else ROUND_FLOOR
        return str(Decimal(x.numerator) / Decimal(x.denominator))


def ranges(items):
    result = {}
    for item in items:
        name, pair = item.lower().split("=")
        lo, hi = map(Q, pair.split(":"))
        require(name not in result and lo <= hi, f"duplicate or reversed interval {item}")
        result[name] = (lo, hi)
    return result


def orient(interval, sign):
    lo, hi = interval
    return (lo, hi) if sign == 1 else (-hi, -lo)


def waveform(d):
    if "value" in d:
        levels = [d["value"]]
    elif "pwl" in d:
        levels = d["pwl"][1::2]
    elif "pulse" in d:
        levels = d["pulse"][:2]
    else:
        raise Unsupported("unsupported source waveform on " + d["name"])
    return min(levels), max(levels)


def ground(d):
    a, b = d["pins"]
    require((a == "0") != (b == "0"), d["name"] + " must have one grounded pin")
    return (a, 1) if b == "0" else (b, -1)


@dataclass
class Edge:
    """A resistor or a channel, always transferring from higher to lower voltage."""
    a: str
    b: str
    d: dict
    sign: int
    kp_tol: Q = Q(0)
    vto_tol: Q = Q(0)

    def current(self, p, q, box, lower=False, ceiling=None):
        """One-sided bound on the positive part of flow from p to q."""
        high = box[p][0 if lower else 1]
        low = box[q][1 if lower else 0]
        if ceiling is not None:
            high = min(high, ceiling)
        delta = high - low
        if delta <= 0:
            return Q(0)
        d = self.d
        if d["type"] == "r":
            return delta / d["value"]
        _, gate, _, body = d["pins"]
        kind = 1 if d["type"] == "nmos" else -1
        if kind * self.sign == 1:
            over = box[gate][0 if lower else 1] - low
            reverse = low >= box[body][1]
        else:
            over = high - box[gate][1 if lower else 0]
            reverse = high <= box[body][0]
        over -= kind * d["vto"]
        over += -self.vto_tol if lower else self.vto_tol
        if d["gamma"]:
            if lower:
                # sqrt(phi+Vsb) - sqrt(phi) <= sqrt(Vsb) <= max(1,Vsb).
                vsb_max = low-box[body][0] if kind*self.sign == 1 else box[body][1]-high
                over -= d["gamma"] * max(1, vsb_max)
            elif not reverse:
                # The forward-bias continuation is clipped at gamma*sqrt(phi).
                over += d["gamma"] * max(1, d["phi"])
        if over <= 0:
            return Q(0)
        span = min(delta, over)
        kp = d["kp"] * (1-self.kp_tol if lower else 1+self.kp_tol)
        return kp * d["w"] / d["l"] * span * (over-span/2) * (1+d["lambda"]*delta)


def potential(y, cy, stores):
    """Certified lower evaluation of the sorted equalization potential."""
    grid = 1 << 192
    for v,c in sorted(stores, reverse=True):
        if v < y:
            y = Q((grid * (cy*y + c*v)) // (cy+c), grid)
    return y


class Network:
    """Work in x = sign * voltage so both queries are lower bounds."""
    def __init__(self, manifest, target, sign, initial, inputs, spread, kp_tol, vto_tol):
        require(manifest.get("analysis") == "tran" and manifest.get("given") is True,
                "requires Mirch --inspect with .tran init=given")
        require("has_parallel" in manifest, "update Mirch to inspect replica provenance")
        require(manifest["has_parallel"] is False, "expand synchronized replicas first")
        require(not manifest["cascades"], "cascade devices require a different proof")
        require(0 <= spread < 1, "cap tolerance must be in [0,1)")
        require(0 <= kp_tol < 1 and vto_tol >= 0, "require 0 <= kp-tol < 1 and vto-tol >= 0")
        self.target, self.sign = target.lower(), sign
        self.stop = manifest["stop"]
        self.edges, self.sources, self.injections = [], [], []
        self.fixed = {"0": (Q(0), Q(0))}
        self.cap, self.ic = defaultdict(Q), {}
        nodes = set()
        for raw in manifest["devices"]:
            pins = [name.lower() for name in raw["pins"]]
            nodes.update(pins)
            d = dict(raw, pins=pins)
            kind = d["type"]
            if kind == "v":
                p, direction = ground(d)
                require(p not in self.fixed, "several voltage clamps at " + p)
                self.fixed[p] = orient(waveform(d), sign*direction)
                self.sources.append((p, sign*direction, d))
            elif kind == "c":
                p, direction = ground(d)
                ic = sign * direction * d["ic"]
                require(self.ic.get(p, ic) == ic, "inconsistent capacitor ICs at " + p)
                self.ic[p] = ic
                self.cap[p] += d["value"]
            elif kind == "i":
                p, q = pins
                self.injections.append((p, q, *orient(waveform(d), sign)))
            elif kind == "r":
                self.edges.append(Edge(*pins, d, sign))
            elif kind in ("nmos", "pmos"):
                require(d["level"] == 1 and not d["cgs"] and not d["cgd"],
                        d["name"] + " requires level 1 with zero gate capacitances")
                self.edges.append(Edge(pins[0], pins[2], d, sign, kp_tol, vto_tol))
            else:
                raise Unsupported("unsupported device " + d["name"])
        require(not self.cap.keys() & self.fixed.keys(), "capacitor at an ideal voltage source")
        floating = nodes - self.cap.keys() - self.fixed.keys()
        require(not floating, "missing grounded storage at " + ", ".join(sorted(floating)[:5]))
        require(self.target in self.cap, "probe must name a storage node")
        self.initial = {p: (v,v) for p,v in self.ic.items()}
        for table, changes in [(self.initial, initial), (self.fixed, inputs)]:
            for p, interval in changes.items():
                require(p in table and p != "0", "inapplicable range for " + p)
                lo, hi = orient(interval, sign)
                require(lo <= table[p][0] <= table[p][1] <= hi,
                        "range must contain the resolved deck at " + p)
                table[p] = (lo, hi)
        self.cmin = {p: c*(1-spread) for p,c in self.cap.items()}
        self.cmax = {p: c*(1+spread) for p,c in self.cap.items()}
        # At the box maximum the channel and resistor terms can only pull
        # inward. A prescribed current can expand either face at a known rate.
        outgoing, incoming = defaultdict(Q), defaultdict(Q)
        for p,q,lo,hi in self.injections:
            outgoing[p] += max(0, hi)
            outgoing[q] += max(0, -lo)
            incoming[q] += max(0, hi)
            incoming[p] += max(0, -lo)
        all_bounds = self.fixed | self.initial
        self.floor = min(t[0] for t in all_bounds.values()) - self.stop * max(
            outgoing[p]/c for p,c in self.cmin.items())
        self.top = max(t[1] for t in all_bounds.values()) + self.stop * max(
            incoming[p]/c for p,c in self.cmin.items())
        self.box = self.fixed | {p: (self.floor,self.top) for p in self.cap}
        self.outgoing = outgoing

    def transfers(self, clip):
        """Directed current upper bounds for edges that might leave a region."""
        graph = defaultdict(dict)
        for e in self.edges:
            for p,q in [(e.a,e.b), (e.b,e.a)]:
                if p not in self.cap or p == q or self.box[q][0] >= clip:
                    continue
                limit = e.current(p, q, self.box, ceiling=clip)
                if limit:
                    graph[p][q] = graph[p].get(q, 0) + limit
        return graph

    def evaluate(self, region, clip, graph):
        y = self.target
        cy = self.cmin[y]
        # This is the value of a potential, not a guessed device history.
        # Round each equalization DOWN to control denominator growth.
        stores = ((self.initial[p][0],self.cmax[p]) for p in region if p != y)
        x = potential(min(clip, self.initial[y][0]), cy, stores)
        method = "sorted-equalization"
        path = path_bound(self,region,clip)
        if path is not None and path > x:
            x, method = path, "ordered-path"
        leakage = sum((self.outgoing[p] for p in region), Q(0))
        leakage += sum(flow for p in region for q,flow in graph[p].items() if q not in region)
        return x - self.stop*leakage/cy, x, leakage, method

    def prove(self, goal):
        y = self.target
        best = None
        start = self.initial[y][0]
        clips = {start, max(self.floor, min(start,goal))}
        clips.update(lo for lo,_ in self.fixed.values() if goal <= lo < start)
        for clip in sorted(clips, reverse=True):
            graph = self.transfers(clip)
            for subset in partitions(self, graph, clip):
                bound, base, leak, method = self.evaluate(subset, clip, graph)
                if best is None or bound > best[0]:
                    best = bound, subset, base, leak, clip, method
        return best


def inspect(binary, deck, settings):
    p = subprocess.run([binary, "--inspect", deck, *settings], capture_output=True, check=False)
    require(p.returncode == 0, p.stderr.decode(errors="replace").strip())
    # Mirch emits enough decimal digits to recover the parsed binary64.
    data = json.loads(p.stdout, parse_float=lambda s: Q(float(s)), parse_int=Q)
    return data, hashlib.sha256(p.stdout).hexdigest()


def run(args):
    sign = 1 if args.at_least is not None else -1
    threshold = args.at_least if sign == 1 else args.at_most
    data, digest = inspect(args.mirch, args.deck, args.set)
    circuit = Network(data, args.node, sign, ranges(args.initial), ranges(args.input),
                      args.cap_tol, args.kp_tol, args.vto_tol)
    bound, region, base, leak, clip, method = circuit.prove(sign*threshold)
    report = {
        "status": "proved" if bound >= sign*threshold else "inconclusive",
        "node": args.node, "direction": "at_least" if sign == 1 else "at_most",
        "guard_V": str(threshold), "bound_V": show(sign*bound, sign < 0),
        "envelope": {"initial": args.initial, "input": args.input, "cap_tolerance": str(args.cap_tol),
                     "kp_tolerance": str(args.kp_tol), "vto_tolerance_V": str(args.vto_tol)},
        "method": method, "region_size": len(region), "storage_nodes": len(circuit.cap),
        "start_bound_V": show(sign*base, sign < 0), "clip_V": show(sign*clip, sign < 0),
        "loss_limit_A": show(leak, True), "horizon_s": show(circuit.stop),
        "bound_all_times": not leak and not circuit.injections,
        "inspect_sha256": digest,
    }
    ports = None
    if args.repeat_at is not None:
        ports = [name.lower() for name in args.repeat_at.split(",")]
        require(len(set(ports)) == len(ports) and set(ports) <= circuit.cap.keys(),
                "--repeat-at requires distinct storage nodes")
    if args.box or ports:
        box = invariant(circuit)
        if ports:
            # At a shared node, sum the inward currents independently
            # established for each copy. A positive total C keeps the sign.
            # No other certificate may answer this quantified request.
            require(box is not None, "no invariant for the repeated network")
            report["copies"] = {"count": "any_positive_integer", "shared_storage": ports}
        if box is not None and (ports or box[circuit.target][0] > bound):
            bound = box[circuit.target][0]
            report["method"] = "invariant-box"
            report["bound_all_times"] = True
            report["status"] = "proved" if bound >= sign*threshold else "inconclusive"
            report["bound_V"] = show(sign*bound, sign < 0)
            for name in ("region_size", "start_bound_V", "clip_V", "loss_limit_A"):
                del report[name]
            if args.details:
                report["box_exact_V"] = {
                    p: list(map(str,orient(box[p],sign))) for p in circuit.cap
                }
                report["box_V"] = {
                    p: [show(lo),show(hi,True)] for p in circuit.cap
                    for lo,hi in [orient(box[p],sign)]
                }
    if report["status"] != "proved":
        witness = violation(circuit, sign*threshold)
        if witness:
            if ports:
                witness["copies"] = 1
            report["status"] = "violated"
            if args.details:
                report["witness_exact"] = {k:str(v) for k,v in witness.items()}
            upward = {"end_s", "probe_in_A", "pair_in_A"}
            report["witness"] = {
                k: show(v,k in upward) if isinstance(v, Q) else v
                for k,v in witness.items()
            }
    if args.details:
        report["bound_exact_V"] = str(sign*bound)
        if report["method"] != "invariant-box":
            report["clip_exact_V"] = str(sign*clip)
            report["region"] = sorted(region)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("deck")
    parser.add_argument("node")
    guard = parser.add_mutually_exclusive_group(required=True)
    guard.add_argument("--at-least", type=Q, metavar="V")
    guard.add_argument("--at-most", type=Q, metavar="V")
    parser.add_argument("--initial", action="append", default=[], metavar="NODE=LO:HI")
    parser.add_argument("--input", action="append", default=[], metavar="NODE=LO:HI")
    parser.add_argument("--cap-tol", type=Q, default=Q(0), metavar="FRACTION")
    parser.add_argument("--kp-tol", type=Q, default=Q(0), metavar="FRACTION")
    parser.add_argument("--vto-tol", type=Q, default=Q(0), metavar="V")
    parser.add_argument("--box", action="store_true", help="also try a feedback invariant")
    parser.add_argument("--repeat-at", metavar="NODE,...",
                        help="quantify over independent copies sharing these storage nodes")
    parser.add_argument("--set", action="append", default=[], metavar="NAME=VALUE")
    parser.add_argument("--mirch", default="out/mirch")
    parser.add_argument("--details", action="store_true")
    try:
        report = run(parser.parse_args())
    except (Unsupported, ValueError, KeyError, OSError, ArithmeticError) as exc:
        report = {"status": "inconclusive", "reason": str(exc)}
    print(json.dumps(report, sort_keys=True))
    return {"proved": 0, "violated": 1, "inconclusive": 2}[report["status"]]


if __name__ == "__main__":
    sys.exit(main())
