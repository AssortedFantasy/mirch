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

if __package__:
    from .peak import exact_text, rational
else:
    from peak import exact_text, rational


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
        if not isinstance(self.clock, str) or not self.clock or not self.modes:
            raise ValueError("each lane needs a clock name and at least one mode")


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


def impulses(lane, mode, last, budget):
    """Retain arrivals through a delay cutoff or until the tail is small."""
    a, q = mode.echo()
    d = lane.skew + mode.td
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


def response(lane, last, budget):
    changes = defaultdict(Q)
    lo = hi = Q(0)
    for mode in lane.modes:
        taps, (lower, upper) = impulses(lane, mode, last, budget)
        lo += lower
        hi += upper
        for d, a in taps:
            changes[d] += a/lane.ramp
            changes[d+lane.ramp] -= a/lane.ramp
    return Response(changes), lo, hi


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
        knots = self.knots[bisect_right(self.knots, a):bisect_left(self.knots, b)]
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


def replay(lane, word, shifts, first, phase):
    """Evaluate a concrete witness from rest, including all its delayed echoes."""
    launches = [i+shift for i, shift in enumerate(shifts, first)]
    total = Q(0)
    for mode in lane.modes:
        taps, _ = impulses(lane, mode, phase-launches[0], Q(0))
        for d, a in taps:
            t = phase-d
            i = bisect_right(launches, t)-1
            prev = int(word[i-1]) if i else 0
            w = min(1, (t-launches[i])/lane.ramp)
            total += a*(prev + (int(word[i])-prev)*w)
    return total


def extreme(lanes, clocks, phases, first, last, target, bit, omitted):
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
    witness = sum(replay(lane, words[name], shifts[lane.clock], first, phase)
                  for name, lane in lanes.items())
    bound = peak + omitted
    if better(bound, witness) != bound:
        raise ArithmeticError("witness escaped the eye bound")
    return dict(phase_UI=phase, words=words, shifts_UI=shifts,
                witness_V=witness, bound_V=bound, gap_V=abs(witness-bound))


def solve(lanes, target, aperture, jitter, *, tolerance=Q(1, 1000000), limit=256, mask=None):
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
    fixed = tolerance is None
    budget = Q(0) if fixed else Q(tolerance)/sum(len(l.modes) for l in lanes.values())
    responses = {}
    groups = defaultdict(list)
    lower = upper = Q(0)
    first = -limit if fixed else 0
    last = 0
    for name, lane in lanes.items():
        # An unknown bit before the retained history might still be visible
        # during the first ramp. For all lengths only keep taps sampling
        # *after* that ramp, even for the earliest phase and latest launch.
        end = right+limit+jitter if fixed else left+limit-jitter-lane.ramp
        f, lo, hi = response(lane, end, budget)
        responses[name] = f
        groups[lane.clock].append(name)
        if not fixed:
            lower += lo
            upper += hi
            if f.knots:
                first = min(first, floor(left-jitter-f.knots[-1]))
        for mode in lane.modes:
            last = max(last, floor(right+jitter-mode.td-lane.skew))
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
    low = extreme(lanes, clocks, phases, first, last, target, 0, upper)
    high = extreme(lanes, clocks, phases, first, last, target, 1, lower)
    status = "fixed_length" if fixed else (
        "bounded" if max(low["gap_V"], high["gap_V"]) <= tolerance else "unresolved")
    result = dict(status=status, target=target, first=first, last=last, phases=len(phases),
                  low=low, high=high, opening_V=[high["bound_V"]-low["bound_V"],
                                                high["witness_V"]-low["witness_V"]])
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


def deck(lanes, result, side):
    """A native replay of an attained sample, with one ns per bit."""
    witness = result[side]
    first = result["first"]
    sample = witness["phase_UI"]
    start = min(first+lane.skew+witness["shifts_UI"][lane.clock][0] for lane in lanes.values())
    origin = 1 - min(start, sample)
    lines = []
    j = 0
    previous = "0"

    def ns(t):
        return f"{float(t+origin):.17g}n"

    for k, (name, lane) in enumerate(lanes.items()):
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
        source = " ".join(f"{ns(t)} {b}" for t, b in points)
        drive = f"pwl({source})" if len(points) > 1 else "0"
        lines.append(f"V{k} d{k} 0 {drive}")
        for m in lane.modes:
            lines.extend([f"Rs{j} d{k} a{j} {float(m.source):.17g}",
                          f"T{j} a{j} 0 b{j} 0 z0={float(m.z):.17g} td={float(m.td):.17g}n",
                          f"Rl{j} b{j} 0 {float(m.load):.17g}",
                          f"E{j} y{j} {previous} b{j} 0 {float(m.gain):.17g}"])
            previous = f"y{j}"
            j += 1
    lines.extend([f".tran to={ns(sample+1)}", f".measure sample v({previous}) at={ns(sample)}"])
    return "\n".join(lines) + "\n"


def read(path, independent=False, ramp=None):
    def unique(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"repeated JSON key {key}")
            result[key] = value
        return result

    spec = json.loads(path.read_text(), parse_float=Q, object_pairs_hook=unique)
    fields = {"lanes", "target", "aperture", "jitter"}
    if not isinstance(spec, dict) or set(spec) != fields or not isinstance(spec["lanes"], dict):
        raise ValueError("expected lanes object, target, aperture and jitter")
    if not isinstance(spec["aperture"], list):
        raise ValueError("expected a pair of sample times in aperture")
    lanes = {}
    for name, item in spec.pop("lanes").items():
        if not name or not isinstance(item, dict) or not isinstance(item.get("modes"), list):
            raise ValueError("expected named lane with a list of modes")
        modes = [Mode(**m) for m in item.pop("modes")]
        if independent:
            item["clock"] = name
        if ramp is not None:
            item["ramp"] = ramp
        lanes[name] = Lane(modes=modes, **item)
    return dict(lanes=lanes, **spec)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path, help="channel JSON (see pair.json)")
    parser.add_argument("--aperture", nargs=2, type=rational, metavar=("FROM", "TO"),
                        help="closed sample interval in bit periods from bit zero")
    parser.add_argument("--mask", nargs=2, type=rational, metavar=("LOW", "HIGH"),
                        help="locate every sample window with low <= LOW and high >= HIGH in V")
    parser.add_argument("--jitter", type=rational, help="absolute launch shift limit in bit periods")
    parser.add_argument("--ramp", type=rational, help="set all edge durations in bit periods")
    parser.add_argument("--independent", action="store_true", help="give each lane its own clock")
    output = parser.add_mutually_exclusive_group()
    output.add_argument("--deck", choices=("low", "high"), help="print a native witness at 1 ns/bit")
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
        spec = read(args.file, args.independent, args.ramp)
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
            print(deck(spec["lanes"], result, args.deck), end="")
        elif args.summary:
            lo, hi = result["opening_V"]
            print(f"{result['status']} eye opening {float(lo)*1000:.6f} to {float(hi)*1000:.6f} mV")
            print(f"Bits {result['first']} to {result['last']}, target {result['target']} at bit 0")
            if args.mask:
                for name in ("guaranteed_UI", "possible_UI"):
                    parts = [f"[{float(a):.12g}, {float(b):.12g}]" for a, b in result[name]]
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
    except (ArithmeticError, KeyError, OSError, TypeError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    sys.exit(main())
