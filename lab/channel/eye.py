"""Bound the receiver eye across all binary histories, launch jitter and sample phases."""

import argparse
from bisect import bisect_left, bisect_right
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as Q
import json
from math import ceil, floor
from pathlib import Path
import sys
import subprocess

if __package__:
    from .peak import exact_text, rational
    from .network import Network, inspect
else:
    from peak import exact_text, rational
    from network import Network, inspect


@dataclass(frozen=True)
class Mode:
    td: Q
    z: Q = Q(50)
    source: Q = Q(50)
    load: Q = Q(50)
    gain: Q = Q(1)

    def __post_init__(self):
        for key in ("td", "z", "source", "load", "gain"):
            object.__setattr__(self, key, Q(getattr(self, key)))
        if min(self.td, self.z, self.source, self.load) <= 0:
            raise ValueError("require positive flight time and impedances")

    def echo(self):
        a = self.z / (self.z + self.source)
        b = self.load / (self.load + self.z)
        return self.gain * 2*a*b, (1-2*a)*(2*b-1)


@dataclass(frozen=True)
class Lane:
    clock: str
    modes: tuple[Mode, ...]
    ramp: Q
    skew: Q = Q(0)

    def __post_init__(self):
        object.__setattr__(self, "ramp", Q(self.ramp))
        object.__setattr__(self, "skew", Q(self.skew))
        object.__setattr__(self, "modes", tuple(self.modes))
        if not isinstance(self.clock, str) or not self.clock:
            raise ValueError("each lane needs a clock name")


class Response:
    """Exact PWL step response, indexed by time since a nominal launch."""

    def __init__(self, changes):
        self.knots, self.parts = [], []
        x = y = slope = Q(0)
        for t, change in sorted(changes.items()):
            if change:
                y += (t-x)*slope
                slope += change
                x = t
                self.knots.append(t)
                self.parts.append((y, slope))

    def value(self, t):
        i = bisect_right(self.knots, t) - 1
        if i < 0:
            return Q(0)
        y, slope = self.parts[i]
        return y + slope*(t-self.knots[i])


def impulses(mode, last, budget):
    """Retain arrivals through a delay cutoff or until the tail is small."""
    a, q = mode.echo()
    d = mode.td
    taps = []
    cutoff = budget*(1-abs(q))
    while d <= last and abs(a) > cutoff:
        if len(taps) == 4096:
            raise ValueError("more than 4096 echoes in one mode")
        taps.append((d, a))
        d += 2*mode.td
        a *= q
    # Sum positive and negative coefficients separately for u in [0,1].
    if q < 0:
        return taps, sorted((a/(1-q*q), a*q/(1-q*q)))
    return taps, sorted((Q(0), a/(1-q)))


def arrivals(lanes, network, cutoff, tolerance):
    if network is not None:
        # An unresolved wave can reach any source. For the all-history
        # bound stop at the earliest source cutoff. For a finite drive
        # include every path up to the latest possible contribution.
        end = (max if tolerance is None else min)(cutoff.values())
        return network.taps(end, tolerance)
    budget = Q(0) if tolerance is None else Q(tolerance)/sum(len(l.modes) for l in lanes.values())
    lo = hi = Q(0)
    signals = {}
    for name, lane in lanes.items():
        signals[name] = []
        for mode in lane.modes:
            taps, (lower, upper) = impulses(mode, cutoff[name], budget)
            signals[name].extend(taps)
            lo += lower
            hi += upper
    return signals, lo, hi


def response(lane, taps):
    changes = defaultdict(Q)
    for d, a in taps:
        changes[d+lane.skew] += a/lane.ramp
        changes[d+lane.skew+lane.ramp] -= a/lane.ramp
    return Response(changes)


class Clock:
    """A single launch shift at each boundary applies to this whole group."""

    def __init__(self, names, responses, jitter):
        self.names = names
        self.functions = [responses[name] for name in names]
        self.knots = sorted({k for f in self.functions for k in f.knots})
        self.jitter = jitter

    def corners(self, left, right, first, last):
        for k in self.knots:
            for x in {k-self.jitter, k+self.jitter}:
                a = max(first, ceil(left-x))
                b = min(last, floor(right-x))
                for i in range(a, b+1):
                    yield x+i

    def choices(self, age):
        # With a fixed word the objective is affine between successive knots.
        a, b = age-self.jitter, age+self.jitter
        left = bisect_right(self.knots, a)
        right = bisect_left(self.knots, b)
        if len(self.functions) == 1 and right-left > 2:
            # A singleton clock multiplies this scalar by -1, 0 or +1.
            # Only the largest and smallest interior knot can improve any
            # word. Signed combinations of several lanes need more points.
            values = self.functions[0].parts
            indices = range(left, right)
            peaks = {op(indices, key=lambda i: values[i][0]) for op in (min, max)}
            knots = [self.knots[i] for i in sorted(peaks)]
        else:
            knots = self.knots[left:right]
        previous = None
        for x in [a, *knots, b] if a < b else [a]:
            values = tuple(f.value(x) for f in self.functions)
            if values != previous:
                yield age-x, values
                previous = values

    def optimize(self, phase, first, last, target, bit):
        # Sum (b_i - b_{i-1}) F_i by parts. The coefficient of each b_i
        # is F_i - F_{i+1}, so fixing two adjacent shifts frees every lane
        # to choose its bit independently. Only shifts, never bus words,
        # are states. The terminal word holds indefinitely (F_next=0).
        better = min if bit else max
        states = [((Q(0),)*len(self.names), Q(0), None)]
        for i in range(last, first-1, -1):
            updated = []
            for shift, here in self.choices(phase-i):
                options = []
                for after, total, tail in states:
                    bits = []
                    for name, x, y in zip(self.names, here, after):
                        on = bit if i == 0 and name == target else (x < y if bit else x > y)
                        bits.append("1" if on else "0")
                        if on:
                            total += x-y
                    options.append((here, total, (shift, bits, tail)))
                updated.append(better(options, key=lambda s: s[1]))
            states = updated
        _, value, path = better(states, key=lambda s: s[1])
        return value, path

    def project(self, phase, path, first, other):
        """Evaluate this policy at another phase on the same slab."""
        previous = ["0"]*len(self.functions)
        value = Q(0)
        i = first
        while path is not None:
            shift, bits, path = path
            # Endpoint launches stay fixed. Interior launches track the
            # selected response knot. Both are legal to the slab boundary.
            sample = other if abs(shift) == self.jitter else phase
            for f, old, bit in zip(self.functions, previous, bits):
                if old != bit:
                    value += (int(bit)-int(old))*f.value(sample-i-shift)
            previous = bits
            i += 1
        return value


def select(clocks, phase, first, last, target, bit):
    paths = {key: clock.optimize(phase, first, last, target, bit)
             for key, clock in clocks.items()}
    return sum(v for v, _ in paths.values()), paths


def windows(clocks, phases, first, last, target, levels):
    """Intersect the affine voltage constraints without listing all policies."""
    def clip(end, other, bit):
        sign = 1 - 2*bit
        while True:
            worst, paths = select(clocks, end, first, last, target, bit)
            excess = sign*(worst-levels[bit])
            if excess <= 0:
                return end
            # The word that invalidates 'end' either invalidates the whole
            # interval or cuts off a prefix. Each cut removes one policy's
            # violation exactly, including when another word wins next.
            far = sum(clocks[k].project(end, path, first, other)
                      for k, (_, path) in paths.items())
            remaining = sign*(far-levels[bit])
            if remaining > 0:
                return None
            end += (other-end)*excess/(excess-remaining)

    parts = []
    for left, right in zip(phases, phases[1:] or phases):
        for bit in (0, 1):
            left = clip(left, right, bit)
            if left is None:
                break
            right = clip(right, left, bit)
            if right is None:
                break
        else:
            if parts and parts[-1][1] == left:
                parts[-1][1] = right
            else:
                parts.append([left, right])
    return parts


def replay(lane, word, shifts, first, phase, taps):
    """Evaluate a concrete witness from rest, including all its delayed echoes."""
    launches = [i+shift+lane.skew for i, shift in enumerate(shifts, first)]
    total = Q(0)
    for d, a in taps:
        t = phase-d
        i = bisect_right(launches, t)-1
        if i >= 0:
            prev = int(word[i-1]) if i else 0
            w = min(1, (t-launches[i])/lane.ramp)
            total += a*(prev + (int(word[i])-prev)*w)
    return total


def extreme(lanes, network, clocks, phases, first, last, target, bit, omitted):
    better = min if bit else max

    def candidate(t):
        value, paths = select(clocks, t, first, last, target, bit)
        return value, t, paths

    peak, phase, paths = better(map(candidate, phases), key=lambda s: s[0])
    words = {}
    shifts = {}
    for name, (_, path) in paths.items():
        rows = []
        shifts[name] = []
        while path is not None:
            shift, bits, path = path
            shifts[name].append(shift)
            rows.append(bits)
        words.update((lane, "".join(word)) for lane, word in zip(clocks[name].names, zip(*rows)))
    cutoff = {name: phase-first-shifts[lane.clock][0]-lane.skew for name, lane in lanes.items()}
    signals, _, _ = arrivals(lanes, network, cutoff, None)
    witness = sum(replay(lane, words[name], shifts[lane.clock], first, phase, signals[name])
                  for name, lane in lanes.items())
    bound = peak + omitted
    if better(bound, witness) != bound:
        raise ArithmeticError("witness escaped the eye bound")
    return dict(phase_UI=phase, words=words, shifts_UI=shifts,
                witness_V=witness, bound_V=bound, gap_V=abs(witness-bound))


def solve(lanes, target, aperture, jitter, *, tolerance=Q(1, 1000000), limit=256,
          mask=None, network=None):
    """Set tolerance=None to use exactly limit preceding bits from rest."""
    left, right = map(Q, aperture)
    jitter = Q(jitter)
    if target not in lanes or left > right or jitter < 0:
        raise ValueError("require a known target, ordered aperture and nonnegative jitter")
    if not isinstance(limit, int) or limit < 0 or (tolerance is not None and tolerance < 0):
        raise ValueError("require a nonnegative history limit and tolerance")
    if any(l.ramp <= 0 or l.ramp + 2*jitter > 1 for l in lanes.values()):
        raise ValueError("require positive ramps with ramp + 2*jitter <= 1 UI")
    if mask is not None:
        low_max, high_min = map(Q, mask)
        if low_max >= high_min:
            raise ValueError("receiver low limit must be below the high limit")
    if network is None:
        if not all(lane.modes for lane in lanes.values()):
            raise ValueError("each lane needs modes or an inspected network")
    elif set(lanes) != set(network.sources) or any(l.modes for l in lanes.values()):
        raise ValueError("give every network voltage source a lane without modes")
    fixed = tolerance is None
    # For any history keep only taps sampling after the earliest retained
    # bit's ramp, even for the earliest phase and latest launch. A finite
    # sequence from rest includes all taps up to the opposite extremes.
    cutoff = {name: ((right+limit+jitter) if fixed else (left+limit-jitter-lane.ramp))-lane.skew
              for name, lane in lanes.items()}
    signals, lower, upper = arrivals(lanes, network, cutoff, tolerance)
    if fixed:
        lower = upper = Q(0)
    responses = {}
    groups = defaultdict(list)
    first = -limit if fixed else 0
    last = 0
    for name, lane in lanes.items():
        f = response(lane, signals[name])
        responses[name] = f
        groups[lane.clock].append(name)
        if f.knots:
            if not fixed:
                first = min(first, floor(left-jitter-f.knots[-1]))
            last = max(last, floor(right+jitter-f.knots[0]))
    if last-first > 4096:
        raise ValueError("more than 4096 bit intervals, narrow the aperture or history")
    clocks = {key: Clock(names, responses, jitter) for key, names in groups.items()}
    phases = {left, right}
    for clock in clocks.values():
        phases.update(clock.corners(left, right, first, last))
    # On a slab with unchanged choices each feasible policy gives an affine
    # value. Its maximum over the slab must occur at an endpoint (also for
    # a minimum). No intersection of winning policies needs to be visited.
    phases = sorted(phases)
    low = extreme(lanes, network, clocks, phases, first, last, target, 0, upper)
    high = extreme(lanes, network, clocks, phases, first, last, target, 1, lower)
    status = "fixed_length" if fixed else (
        "bounded" if max(low["gap_V"], high["gap_V"]) <= tolerance else "unresolved")
    result = dict(status=status, target=target, first=first, last=last, phases=len(phases),
                  low=low, high=high, opening_V=[high["bound_V"]-low["bound_V"],
                                                high["witness_V"]-low["witness_V"]])
    if network is not None:
        result["network"] = dict(probe=network.probe, ui_s=network.ui,
                                 closure_flights=None if fixed else network.invariant()[2],
                                 taps={name: len(items) for name, items in signals.items()},
                                 omitted_V=[lower, upper])
    if mask is not None:
        # Tighten by the worst omitted sum to prove acceptance. Relax by
        # the most favorable omitted sum to rule out every phase outside.
        result["mask_V"] = [low_max, high_min]
        inner = (low_max-upper, high_min-lower)
        outer = (low_max-lower, high_min-upper)
        args = clocks, phases, first, last, target
        safe = windows(*args, inner)
        result["guaranteed_UI"] = safe
        result["possible_UI"] = safe if inner == outer else windows(*args, outer)
    return result


def deck(lanes, result, side, network=None):
    """A native replay of an attained sample, with one ns per bit for modal input."""
    witness = result[side]
    first = result["first"]
    sample = witness["phase_UI"]
    start = min(first+lane.skew+witness["shifts_UI"][lane.clock][0] for lane in lanes.values())
    origin = 1 - min(start, sample)

    def time(t):
        if network is not None:
            return f"{float((t+origin)*network.ui):.17g}"
        return f"{float(t+origin):.17g}n"

    drives = {}
    for name, lane in lanes.items():
        bits = witness["words"][name]
        shifts = witness["shifts_UI"][lane.clock]
        points = [(Q(-origin), "0")]
        for i, (bit, shift) in enumerate(zip(bits, shifts), first):
            end, old = points[-1]
            if old == bit:
                continue
            t = i + lane.skew + shift
            if end != t:
                points.append((t, old))
            points.append((t+lane.ramp, bit))
        source = " ".join(f"{time(t)} {b}" for t, b in points)
        drives[name] = f"pwl({source})" if len(points) > 1 else "0"
    if network is None:
        lines, probe = modal_deck(lanes, drives)
    else:
        lines, probe = network.render(drives)
    lines.extend([f".tran to={time(sample+1)}", f".measure sample v({probe}) at={time(sample)}"])
    return "\n".join(lines) + "\n"


def modal_deck(lanes, drives):
    lines = []
    j = 0
    previous = "0"
    for k, (name, lane) in enumerate(lanes.items()):
        lines.append(f"V{k} d{k} 0 {drives[name]}")
        for m in lane.modes:
            lines.extend([f"Rs{j} d{k} a{j} {float(m.source):.17g}",
                          f"T{j} a{j} 0 b{j} 0 z0={float(m.z):.17g} td={float(m.td):.17g}n",
                          f"Rl{j} b{j} 0 {float(m.load):.17g}",
                          f"E{j} y{j} {previous} b{j} 0 {float(m.gain):.17g}"])
            previous = f"y{j}"
            j += 1
    return lines, previous


def read(path, independent=False, ramp=None, *, circuit=None, mirch="out/mirch", edits=()):
    def unique(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"repeated JSON key {key}")
            result[key] = value
        return result

    spec = json.loads(path.read_text(), parse_float=Q, object_pairs_hook=unique)
    fields = {"lanes", "target", "aperture", "jitter"}
    if circuit is not None:
        fields.update(["probe", "ui_s"])
    elif edits:
        raise ValueError("--set requires --network")
    if not isinstance(spec, dict) or set(spec) != fields or not isinstance(spec["lanes"], dict):
        raise ValueError(f"expected JSON keys {sorted(fields)} and a lanes object")
    if not isinstance(spec["aperture"], list):
        raise ValueError("expected a pair of sample times in aperture")
    lanes = {}
    for name, item in spec.pop("lanes").items():
        if not name or not isinstance(item, dict):
            raise ValueError("expected a named lane")
        if circuit is not None and "modes" in item:
            raise ValueError("remove modes from lanes used with --network")
        modes = [Mode(**m) for m in item.pop("modes", [])]
        if independent:
            item["clock"] = name
        if ramp is not None:
            item["ramp"] = ramp
        lanes[name] = Lane(modes=modes, **item)
    if circuit is not None:
        spec["network"] = Network(inspect(mirch, circuit, edits), lanes,
                                  spec.pop("probe"), spec.pop("ui_s"))
    return dict(lanes=lanes, **spec)


def display_interval(bounds, places, inward=False):
    """Preserve the direction of a bound even in a rounded summary."""
    scale = 10**places
    left, right = (ceil, floor) if inward else (floor, ceil)
    lo, hi = left(bounds[0]*scale), right(bounds[1]*scale)
    if hi < lo:  # a singleton or a very narrow guaranteed window
        return tuple(map(exact_text, bounds))

    def decimal(x):
        a, b = divmod(abs(x), scale)
        sign = "-" if x < 0 else ""
        return f"{sign}{a}.{b:0{places}d}".rstrip("0").rstrip(".")

    return decimal(lo), decimal(hi)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path, help="channel JSON (see pair.json)")
    parser.add_argument("--network", type=Path, help="inspect an .op network instead of modal paths")
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"), help="executable for --network")
    parser.add_argument("--set", action="append", default=[], help="apply NAME=VALUE to --network")
    parser.add_argument("--aperture", nargs=2, type=rational, metavar=("FROM", "TO"),
                        help="closed sample interval in bit periods from bit zero")
    parser.add_argument("--mask", nargs=2, type=rational, metavar=("LOW", "HIGH"),
                        help="locate every sample window with low <= LOW and high >= HIGH in V")
    parser.add_argument("--jitter", type=rational, help="absolute launch shift limit in bit periods")
    parser.add_argument("--ramp", type=rational, help="set all edge durations in bit periods")
    parser.add_argument("--independent", action="store_true", help="give each lane its own clock")
    output = parser.add_mutually_exclusive_group()
    output.add_argument("--deck", choices=("low", "high"), help="print a native witness")
    output.add_argument("--summary", action="store_true", help="print rounded levels and bit patterns")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--prior", type=int, help="use exactly this many bits before bit zero from rest")
    mode.add_argument("--limit", type=int, default=256, help="maximum number of preceding bits")
    parser.add_argument("--tolerance", type=rational, default=None,
                        help="maximum gap on either eye level in V (default 1uV)")
    args = parser.parse_args()
    if args.prior is not None and args.tolerance is not None:
        parser.error("--tolerance requires an all-history search")
    try:
        spec = read(args.file, args.independent, args.ramp, circuit=args.network,
                    mirch=args.mirch, edits=args.set)
        if args.aperture is not None:
            spec["aperture"] = args.aperture
        if args.jitter is not None:
            spec["jitter"] = args.jitter
        if args.prior is not None:
            spec.update(tolerance=None, limit=args.prior)
        else:
            spec.update(tolerance=args.tolerance if args.tolerance is not None else Q(1, 1000000),
                        limit=args.limit)
        result = solve(**spec, mask=args.mask)
        if args.deck:
            print(deck(spec["lanes"], result, args.deck, spec.get("network")), end="")
        elif args.summary:
            lo, hi = display_interval([x*1000 for x in result["opening_V"]], 6)
            print(f"{result['status']} eye opening {lo} to {hi} mV")
            print(f"Bits {result['first']} to {result['last']}, target {result['target']} at bit 0")
            if args.network:
                net = result["network"]
                print(f"{sum(net['taps'].values())} retained arrivals, {result['phases']} sample phases")
                if net["closure_flights"] is not None:
                    n = net["closure_flights"]
                    print(f"Wave bound closes over {n} {'flight' if n == 1 else 'flights'}")
            if args.mask:
                for name in ("guaranteed_UI", "possible_UI"):
                    parts = ["[{}, {}]".format(*display_interval(span, 12, name == "guaranteed_UI"))
                             for span in result[name]]
                    print(name, " ".join(parts) or "none")
            for side in ("low", "high"):
                row = result[side]
                print(f"{side} witness {float(row['witness_V'])*1000:.6f} mV"
                      f" at {float(row['phase_UI']):.9g} UI, gap {float(row['gap_V'])*1e6:.6g} uV")
                for name, bits in row["words"].items():
                    print(f"  {name} {bits}")
        else:
            print(json.dumps(result, default=exact_text))
        return int(result["status"] == "unresolved")
    except (ArithmeticError, KeyError, OSError, TypeError, ValueError, subprocess.SubprocessError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    sys.exit(main())
