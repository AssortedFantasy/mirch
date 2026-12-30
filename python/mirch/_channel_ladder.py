"""Identify a repeated series/shunt ladder from two or four scattering ports."""

from dataclasses import dataclass
from itertools import permutations
import math


@dataclass(frozen=True)
class Section:
    """One physical series RL and shunt GC section of the modal circuit."""

    r: float
    l: float
    g: float
    c: float

    def scatter(self, hz, reference, count):
        # Cascade [1 Z; 0 1] [1 0; Y 1] with equal port references.
        s = 1j*math.tau*hz
        z = (self.r + s*self.l)/reference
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
            yield f"L{key} {node} {dest} {self.l}"
            yield f"C{key} {dest} 0 {self.c}"
            if self.g:
                yield f"Rg{key} {dest} 0 {1/self.g}"
            node = dest


def _section(samples, reference):
    # Remove the first series branch. What remains is symmetric under
    # reversal, so Z11 - Z22 is exactly the removed impedance. Likewise
    # Y22 - Y11 is the last shunt admittance. Clear det(I +/- S) before
    # regression, avoiding any inversion near open or short circuits.
    target = [2*(a-d) for _, (a, b, c, d) in samples]
    top = math.tau*samples[-1][0]

    def fit(sign):
        det = [(1+sign*a)*(1+sign*d)-b*c for _, (a, b, c, d) in samples]

        def coefficient(column):
            return (math.fsum((x.conjugate()*y).real for x, y in zip(column, target))
                    / math.fsum(abs(x)**2 for x in column))

        slope = coefficient([1j*(f/samples[-1][0])*x for (f, _), x in zip(samples, det)])
        return max(coefficient(det), 0.), slope/top

    r, l = fit(-1)
    g, c = fit(1)
    part = Section(r*reference, l*reference, g/reference, c/reference)
    if not (0 <= part.r < math.inf and 0 < part.l < math.inf and
            0 <= part.g < math.inf and 0 < part.c < math.inf and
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
    """Section count, one-based file ports at each end, and modal components."""

    sections: int
    ends: tuple[tuple[int, ...], ...]
    modes: tuple[Section, ...]

    def response(self, hz, ohms):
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
        # As in CoupledLine._transform, modal voltages are H v / m and
        # terminal currents H^T i. Total power equals m times modal
        # power, so the passive loads see unchanged port references.
        yield f"* Repeated RLGC ladder, {self.sections} sections, port groups {self.ends}"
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
    """Try every end assignment. Require close agreement at all training points."""
    n = len(ohms)
    if n not in (2, 4) or len(set(ohms)) != 1:
        return None
    lanes = n//2
    best = None
    for order in permutations(range(n)):
        ends = order[:lanes], order[lanes:]
        if ends[0] != tuple(sorted(ends[0])):
            continue  # Swapping both lanes gives the same physical circuit.
        try:
            modes = tuple(_section([(f, _project(data, ends, signs)) for f, data in training],
                                   ohms[0]) for signs in _modes(lanes))
        except (ValueError, ArithmeticError):
            continue
        pins = tuple(tuple(i+1 for i in group) for group in ends)
        # More fitting frequencies than LC states per mode. Require
        # evidence for this repeated structure even at loose tolerances.
        for k in range(1, min(65, (len(training)+1)//2)):
            ladder = RepeatedLadder(k, pins, modes)
            try:
                peak = ladder.error(training, ohms, min(limit, 1e-8), "fit")
            except (ValueError, ArithmeticError):
                continue
            if best is None or peak < best[1]:
                best = ladder, peak
    return best
