"""Identify a repeated series/shunt ladder from scattering ports."""

from dataclasses import dataclass
from itertools import permutations
import math

from ._channel_bus import Bus, candidates


@dataclass(frozen=True)
class Skin:
    """A parallel RL branch inserted in series, in ohms and seconds."""

    r: float
    tau: float


@dataclass(frozen=True)
class Section:
    """One physical series RL and shunt GC section of the modal circuit."""

    r: float
    l: float
    g: float
    c: float
    skin: tuple[Skin, ...] = ()

    def scatter(self, hz, reference, count):
        # Cascade [1 Z; 0 1] [1 0; Y 1] with equal port references.
        s = 1j*math.tau*hz
        loss = sum(x.r*(s*x.tau)/(1+s*x.tau) for x in self.skin)
        z = (self.r + s*self.l + loss)/reference
        y = (self.g + s*self.c)*reference
        a, b, c, d = 1, 0, 0, 1
        for _ in range(count):
            b, d = a*z+b, c*z+d
            a, c = a+b*y, c+d*y
        t = 2/(a+b+c+d)
        return (a+b-c-d)*t/2, t, t, (b+d-c-a)*t/2

    def cards(self, mode, count):
        node = f"v{mode}_0"
        for k in range(count):
            key = f"{mode}_{k}"
            dest = f"x{key}" if k+1 < count else f"v{mode}_1"
            if self.r:
                yield f"R{key} {node} r{key} {self.r}"
                node = f"r{key}"
            for i, x in enumerate(self.skin):
                link = f"s{key}_{i}"
                yield f"R{link} {node} {link} {x.r}"
                yield f"L{link} {node} {link} {x.r*x.tau}"
                node = link
            yield f"L{key} {node} {dest} {self.l}"
            yield f"C{key} {dest} 0 {self.c}"
            if self.g:
                yield f"Rg{key} {dest} 0 {1/self.g}"
            node = dest


def _skin(q, target, det, count):
    # Fit Z = P(q)/D(q) after clearing both det(I-S) and D. For k
    # parallel RL branches in series with RL, degrees are k+1 and k.
    # Factor D, then fit again in the passive branch basis.
    from .channel import _components, _factor, _solve

    columns = [_components(y*x**i for x, y in zip(q, det)) for i in range(count+2)]
    columns += [_components(-y*x**i for x, y in zip(q, target)) for i in range(1, count+1)]
    rhs = _components(target)
    times = _solve(_factor(columns), rhs)[-count:]
    if count == 2:
        a, b = times
        tau = (a + math.sqrt(a*a-4*b))/2
        times = (tau, b/tau)
    branches = [_components(y*(x*t)/(1+x*t) for x, y in zip(q, det)) for t in times]
    r, l, *resistances = _solve(_factor(columns[:2] + branches), rhs)
    return max(r, 0.), l, zip(resistances, times)


def _section(samples, reference, count=0):
    # Remove the first series branch. What remains is symmetric under
    # reversal, so Z11 - Z22 is exactly the removed impedance. Likewise
    # Y22 - Y11 is the last shunt admittance. Clear det(I +/- S) before
    # regression, avoiding any inversion near open or short circuits.
    target = [2*(a-d) for _, (a, b, c, d) in samples]
    top = math.tau*samples[-1][0]

    q = [1j*(f/samples[-1][0]) for f, _ in samples]

    def fit(sign):
        det = [(1+sign*a)*(1+sign*d)-b*c for _, (a, b, c, d) in samples]

        if sign == -1 and count:
            return _skin(q, target, det, count)

        def coefficient(column):
            return (math.fsum((x.conjugate()*y).real for x, y in zip(column, target))
                    / math.fsum(abs(x)**2 for x in column))

        slope = coefficient([x*y for x, y in zip(q, det)])
        return max(coefficient(det), 0.), slope, ()

    r, l, branches = fit(-1)
    g, c, _ = fit(1)
    skin = tuple(Skin(a*reference, t/top) for a, t in branches)
    part = Section(r*reference, l*reference/top, g/reference, c/reference/top, skin)
    if not (0 <= part.r < math.inf and 0 < part.l < math.inf and
            0 <= part.g < math.inf and 0 < part.c < math.inf and
            all(0 < x.r < math.inf and 0 < x.r*x.tau < math.inf for x in skin) and
            (not part.g or 0 < 1/part.g < math.inf)):
        raise ValueError("No passive RLGC section")
    return part


def _modes(lanes):
    return ((1,),) if lanes == 1 else ((1, 1), (1, -1))


def _project(row, ends, signs):
    # S in the common or differential mode. Off-mode terms are checked
    # when the candidate predicts the full matrix in original port order.
    n = 2*len(signs)
    return tuple(sum(x*y*row[i*n+j] for x, i in zip(signs, left) for y, j in zip(signs, right))
                 / len(signs) for left in ends for right in ends)


@dataclass(frozen=True)
class RepeatedLadder:
    """Section count, one-based file ports at each end, and fitted components."""

    sections: int
    ends: tuple[tuple[int, ...], ...]
    modes: tuple[Section, ...]
    bus: Bus | None = None

    def response(self, hz, ohms):
        if self.bus:
            return self.bus.response(hz, ohms, self.sections, self.ends)
        lanes = len(self.modes)
        n = 2*lanes
        out = [0j]*(n*n)
        for mode, signs in zip(self.modes, _modes(lanes)):
            data = mode.scatter(hz, ohms, self.sections)
            for a, left in enumerate(self.ends):
                for b, right in enumerate(self.ends):
                    for x, i in zip(signs, left):
                        for y, j in zip(signs, right):
                            out[(i-1)*n+j-1] += x*y*data[2*a+b]/lanes
        return out

    def error(self, samples, ohms, limit, kind):
        peak = 0.
        n = len(ohms)
        for f, data in samples:
            for i, (x, y) in enumerate(zip(self.response(f, ohms[0]), data)):
                error = abs(x-y)
                if not error <= limit:
                    a, b = divmod(i, n)
                    raise ValueError(f"{kind} ladder S[{a+1},{b+1}] error {error} at {f} Hz exceeds {limit}")
                peak = max(peak, error)
        return peak

    def cards(self, pairs):
        yield f"* Repeated RLGC ladder, {self.sections} sections, port groups {self.ends}"
        if self.bus:
            yield from self.bus.cards(pairs, self.sections, self.ends)
            return
        # As in CoupledLine._transform, modal voltages are H v / m and
        # terminal currents H^T i. Total power equals m times modal
        # power, so the passive loads see unchanged port references.
        for k, (part, signs) in enumerate(zip(self.modes, _modes(len(self.modes)))):
            for end, ports in enumerate(self.ends):
                key = f"{k}_{end}"
                node = "0"
                for port, sign in zip(ports, signs):
                    pair = pairs[port-1]
                    dest = f"e{key}_{port}"
                    yield f"E{key}_{port} {dest} {node} {pair} {sign/len(signs)}"
                    yield f"F{key}_{port} {pair} V{key} {sign}"
                    node = dest
                yield f"V{key} {node} v{key} 0"
            yield from part.cards(k, self.sections)


def identify(training, ohms, limit):
    """Require close agreement at all training points before returning a model."""
    n = len(ohms)
    if n not in (2, 4, 6, 8) or len(set(ohms)) != 1:
        return None
    if n in (2, 4):
        for branches in range(3 if n == 2 else 1):
            result = _modal(training, ohms, limit, branches)
            if result is not None:
                return result
    if n >= 4:
        for pins, bus in candidates(training, ohms):
            for k in range(1, min(64, (len(training)-1)//2)+1):
                ladder = RepeatedLadder(k, pins, (), bus)
                try:
                    return ladder, ladder.error(training, ohms, min(limit, 1e-8), "fit")
                except (ValueError, ArithmeticError):
                    continue
    return None


def _modal(training, ohms, limit, branches):
    n = len(ohms)
    lanes = n//2
    best = None
    for order in permutations(range(n)):
        ends = order[:lanes], order[lanes:]
        if ends[0] != tuple(sorted(ends[0])):
            continue  # Swapping both lanes gives the same physical circuit.
        try:
            modes = tuple(_section([(f, _project(data, ends, signs)) for f, data in training],
                                   ohms[0], branches) for signs in _modes(lanes))
        except (ValueError, ArithmeticError):
            continue
        pins = tuple(tuple(i+1 for i in group) for group in ends)
        # More fitting frequencies than LC states per mode. Require
        # evidence for this repeated structure even at loose tolerances.
        for k in range(1, min(64, (len(training)-1)//(2+branches))+1):
            ladder = RepeatedLadder(k, pins, modes)
            try:
                peak = ladder.error(training, ohms, min(limit, 1e-8), "fit")
            except (ValueError, ArithmeticError):
                continue
            if best is None or peak < best[1]:
                best = ladder, peak
    return best
