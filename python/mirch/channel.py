"""Synthesize inspectable native subcircuits for transient channel studies."""

import cmath
from dataclasses import dataclass
from decimal import Decimal, localcontext
import json
import math
from pathlib import Path
import re
import subprocess
from typing import Iterable


def _quantity(value, name, *, zero=False):
    if (isinstance(value, bool) or not isinstance(value, (float, int)) or
            not math.isfinite(value) or value < 0 or (not zero and value == 0)):
        sign = "nonnegative" if zero else "positive"
        raise ValueError(f"Expected finite {sign} {name}")
    return float(value)


def _name(name):
    if not isinstance(name, str) or not re.fullmatch("[a-zA-Z][a-zA-Z0-9_]*", name):
        raise ValueError("Expected a subcircuit identifier")
    return name


def _samples(path, mirch, ohms, delays):
    # Go through Mirch for the file grammar, matrix order and coherent
    # passivity check. Never fit interpolated or re-referenced data.
    pins = [f"p{i},0" for i in range(len(ohms))]
    args = [Path(mirch).absolute(), "ports", "--network", Path(path).absolute(), ",".join(pins)]
    for pin, z in zip(pins, ohms):
        args.extend(["--port", f"{pin},{z}"])
    proc = subprocess.run(args, text=True, capture_output=True, timeout=120)
    if proc.returncode:
        raise ValueError(proc.stderr.strip() or "Failed to read Touchstone data")
    row = json.loads(proc.stdout)
    if tuple(row["networks"][0]["ohms"]) != ohms or row["stats"]["method"] != "touchstone-direct":
        raise ValueError("Supply the file reference resistance of each port in order")
    if row["points"][0]["hz"] != 0:
        raise ValueError("Need a measured DC sample for bias, cannot extrapolate to DC")
    for point in row["points"]:
        f = point["hz"]
        # Remove the port fixtures on both sides. Use the exact fractional
        # part of a binary64 product even for many turns of phase.
        factors = []
        for delay in delays:
            a, b = f.as_integer_ratio()
            c, d = delay.as_integer_ratio()
            factors.append(cmath.exp(1j * math.tau * ((a*c % (b*d)) / (b*d))))
        data = tuple(complex(*s) * factors[i] * factors[j]
                     for i, line in enumerate(point["s"]) for j, s in enumerate(line))
        if not f and any(z.imag for z in data):
            raise ValueError("Expected a real DC scattering matrix")
        yield f, data


def _pole(samples):
    # Fit a common real time constant after eliminating every real
    # residue. For delta = b*jwT/(1+jwT), Re(delta) = wT*Im(delta).
    dc = samples[0][1]
    top, bottom = [], []
    for f, row in samples[1:]:
        for z, origin in zip(row, dc):
            delta = z - origin
            x = delta.imag * (f / samples[-1][0])
            top.append(x * delta.real)
            bottom.append(x * x)
    if not math.fsum(bottom):
        return ()
    t = (math.fsum(top) / math.fsum(bottom)) / math.tau / samples[-1][0]
    return (t,) if t > 0 and math.isfinite(t) else ()


def _dot(a, b):
    return math.fsum(x * y for x, y in zip(a, b))


def _components(values):
    return [part for z in values for part in (z.real, z.imag)]


def _basis(f, t):
    x = 1j * math.tau * f * t
    return x / (1 + x)


def _fit(samples, times):
    # Real least squares for all n² transfers. Reuse the same triangular
    # factor, with a second orthogonalization pass for nearby poles.
    qr = []
    for t in times:
        v = _components(_basis(f, t) for f, _ in samples)
        r = [0.] * len(qr)
        for _ in range(2):
            for i, (q, _) in enumerate(qr):
                coeff = _dot(q, v)
                r[i] += coeff
                v = [x - coeff*y for x, y in zip(v, q)]
        norm = math.sqrt(_dot(v, v))
        if not norm > 1e-10 * math.sqrt(len(samples)):
            raise ValueError("Time constants are unresolved on the fit grid")
        qr.append(([x/norm for x in v], r + [norm]))

    dc = tuple(z.real for z in samples[0][1])
    coefficients = [[] for _ in qr]
    for i, origin in enumerate(dc):
        y = _components(row[i] - origin for _, row in samples)
        x = [_dot(q, y) for q, _ in qr]
        for k in reversed(range(len(qr))):
            r = qr[k][1]
            x[k] /= r[k]
            coefficients[k].append(x[k])
            for j in range(k):
                x[j] -= r[j] * x[k]
    # Rewrite the high-pass basis as a constant plus low-pass states.
    direct = tuple(math.fsum(column) for column in zip(dc, *coefficients))
    return direct, tuple(tuple(-x for x in row) for row in coefficients)


def _norm(a):
    # For G=A' A, lambda_max(G) <= ||G^(2^k)||_infinity ^ (1/2^k).
    # Normalize between squarings to avoid overflow and underflow.
    n = math.isqrt(len(a))
    columns = [a[i::n] for i in range(n)]
    g = [[_dot(x, y) for y in columns] for x in columns]
    result, power = 1., .5
    for _ in range(32):
        bound = max(math.fsum(map(abs, row)) for row in g)
        if not bound:
            return 0.
        result *= bound**power
        if bound == max(g[i][i] for i in range(n)):
            break
        rows = [[v / bound for v in row] for row in g]
        g = [[_dot(x, y) for y in rows] for x in rows]
        power *= .5
    return result


def _power_bound(direct, residues, times):
    # Sort by increasing T. The real weights 1/(1+w²T²) decrease from
    # port-independent bounds 1 to 0, so the real part of S* S is a
    # convex combination of prefix sums. See docs/ports.md for the proof.
    # Use extra precision on this path because large residues may cancel.
    n = math.isqrt(len(direct))
    with localcontext() as ctx:
        ctx.prec = 50
        d = tuple(map(Decimal, direct))
        poles = sorted((Decimal(t), tuple(map(Decimal, r))) for t, r in zip(times, residues))

        def gram(x, y):
            return [[sum(a*b for a, b in zip(x[i::n], y[j::n]))
                     for j in range(n)] for i in range(n)]

        def upper(matrix):
            # Gershgorin upper bound on the largest eigenvalue.
            return max(row[i] + sum(abs(x) for j, x in enumerate(row) if j != i)
                       for i, row in enumerate(matrix))

        real = gram(d, d)
        peak = upper(real)
        imaginary = 0
        for t, r in poles:
            positive = [x + sum(u[i]*t/(t + v) for v, u in poles)
                        for i, x in enumerate(d)]
            p = gram(r, positive)
            for i in range(n):
                for j in range(n):
                    real[i][j] += p[i][j] + p[j][i]
            peak = max(peak, upper(real))
            # |wT/(1+w²T²)| <= 1/2 for the imaginary skew part.
            imaginary += max(sum(abs(p[i][j] - p[j][i]) for j in range(n))
                             for i in range(n)) / 2
        return math.sqrt(peak + imaginary)


def _gain(direct, residues, times):
    # First try inexpensive bounds on S itself. 1/(1+jwT) lives on a
    # circle of center and radius 1/2. If these bounds are inconclusive,
    # keep the cross terms in S* S, e.g. for a shunt capacitor.
    center = tuple(d + .5 * math.fsum(rr) for d, *rr in zip(direct, *residues))
    envelope = tuple(abs(c) + .5 * math.fsum(map(abs, rr))
                     for c, *rr in zip(center, *residues))
    bound = min(_norm(envelope), _norm(center) + .5 * math.fsum(map(_norm, residues)))
    if bound > 1 + 1e-12:
        bound = min(bound, _power_bound(direct, residues, times))
    return bound


@dataclass(frozen=True)
class Channel:
    """Power-wave fit in row-major order, with errors in absolute complex S."""

    ohms: tuple[float, ...]
    delays_s: tuple[float, ...]
    time_constants_s: tuple[float, ...]
    direct: tuple[float, ...]
    residues: tuple[tuple[float, ...], ...]
    max_hz: float
    fit_error: float
    validation_error: float
    gain_bound: float

    def subckt(self, name: str) -> str:
        """Native pin order p1 n1 p2 n2 ... in Touchstone file order."""
        n = len(self.ohms)
        pins = " ".join(f"p{i} n{i}" for i in range(1, n + 1))
        lines = [f".subckt {_name(name)} {pins}",
                 f"* Rational extension of DC to {self.max_hz} Hz, unverified above band",
                 f"* Fit error {self.fit_error}, withheld {self.validation_error}, gain bound {self.gain_bound}"]
        # Keep u=ZI instead of a wave that can vanish at a perfect match.
        # V-u=S_voltage(V+u). Each residual retains the two large terms
        # even when their sum or difference is at the roundoff floor.
        pairs = []
        for i, (z, delay) in enumerate(zip(self.ohms, self.delays_s), 1):
            pair = f"p{i} n{i}"
            if delay:
                lines.append(f"T{i} {pair} v{i} 0 z0={z} td={delay}")
                pair = f"v{i} 0"
            pairs.append(pair)
            lines.extend([f"Gp{i} {pair} u{i} 0 {1/z}",
                          f"Ru{i} u{i} 0 1", f"Gu{i} 0 u{i} {pair} 1"])

        for k, matrix in enumerate((self.direct, *self.residues)):
            for j, (zj, pair) in enumerate(zip(self.ohms, pairs), 1):
                source = f"x{k}_{j}"
                if k and any(matrix[j-1::n]):
                    # One recursive RC state per pole and driving port,
                    # shared by all receiving ports.
                    lines.extend([f"R{source} {source} 0 1",
                                  f"C{source} {source} 0 {self.time_constants_s[k-1]}",
                                  f"Gv{source} 0 {source} {pair} 1",
                                  f"Gi{source} 0 {source} u{j} 0 1"])
                for i, zi in enumerate(self.ohms, 1):
                    value = matrix[(i-1)*n+j-1]
                    if value:
                        gain = value * (math.sqrt(zi) / math.sqrt(zj))
                        if not gain or not math.isfinite(gain):
                            raise ValueError("Unrepresentable wave gain")
                        if k:
                            lines.append(f"Gs{k}_{i}_{j} u{i} 0 {source} 0 {gain}")
                        else:
                            lines.extend([f"Gv{i}_{j} u{i} 0 {pair} {gain}",
                                          f"Gi{i}_{j} u{i} 0 u{j} 0 {gain}"])
        return "\n".join([*lines, ".ends", ""])


def fit_touchstone(path: str | Path, *, mirch: str | Path, ohms: Iterable[float],
                   delays_s: Iterable[float], max_error: float,
                   time_constants_s: Iterable[float] | None = None) -> Channel:
    """Fit a passive rational extension using measured DC and known port delays.

    Infer one common real pole, supply stable time constants, or pass () for
    a static scattering matrix. Odd-indexed samples validate the extension.
    No accuracy claim between samples, above the band or for a transient.
    """
    z = tuple(_quantity(x, "reference in ohms") for x in ohms)
    delays = tuple(_quantity(x, "port delay in seconds", zero=True) for x in delays_s)
    limit = _quantity(max_error, "absolute S error")
    if not z or len(z) != len(delays):
        raise ValueError("Supply one reference and one known delay per port")
    samples = list(_samples(path, mirch, z, delays))
    if len(samples) < 5:
        raise ValueError("Need at least five samples including DC for fitting and validation")
    training = samples[::2]
    times = (_pole(training) if time_constants_s is None else
             tuple(_quantity(t, "time constant in seconds") for t in time_constants_s))
    if len(times) >= len(training):
        raise ValueError("Need more nonzero fitting frequencies for these time constants")
    direct, residues = _fit(training, times)
    bound = _gain(direct, residues, times)
    if not bound <= 1 + 1e-12:
        raise ValueError(f"Cannot certify passivity, coherent wave gain bound {bound} exceeds unity")
    errors = [0., 0.]
    for index, (f, data) in enumerate(samples):
        state = [1 / (1 + 1j*math.tau*f*t) for t in times]
        for i, (target, d, *rr) in enumerate(zip(data, direct, *residues)):
            error = abs(d + sum(x*y for x, y in zip(rr, state)) - target)
            if not error <= limit:
                kind = "withheld" if index % 2 else "fit"
                row, col = divmod(i, len(z))
                raise ValueError(f"{kind} S[{row+1},{col+1}] error {error} at {f} Hz exceeds {limit}")
            errors[index % 2] = max(errors[index % 2], error)
    return Channel(z, delays, times, direct, residues, samples[-1][0], *errors, bound)


def _scattering(a, b, c):
    # Symmetric reciprocal chain matrix with B and C normalized to Zref.
    denominator = 2*a + b + c
    return (b - c) / denominator, 2 / denominator


def _distributed(z, y):
    propagation = cmath.sqrt(z*y)
    if propagation.real > 700:
        raise ValueError("Attenuation too large to check the line")
    scale = cmath.sinh(propagation) / propagation if propagation else 1.
    return _scattering(cmath.cosh(propagation), z * scale, y * scale)


def _ladder(z, y, n, method):
    z, y = z / n, y / n
    if method == "pi":
        a, b, c = 1 + z*y/2, z, y*(1 + z*y/4)
    else:
        # Exact half-flight, exact static loss, exact half-flight.
        phase = math.sqrt(z.imag * y.imag) / 2
        half = .5j * (math.sin(phase) / phase if phase else 1.)
        u, v, w = math.cos(phase), half*z.imag, half*y.imag
        k = math.sqrt(z.real * y.real)
        scale = math.sinh(k) / k if k else 1.
        a, b, c = math.cosh(k), z.real * scale, y.real * scale
        a, b, c = ((u*u + v*w)*a + u*(v*c + w*b),
                   2*u*v*a + u*u*b + v*v*c, 2*u*w*a + w*w*b + u*u*c)
    # Double the symmetric chain by matrix squaring.
    while n > 1:
        a, b, c = a*a + b*c, 2*a*b, 2*a*c
        n //= 2
    return _scattering(a, b, c)


@dataclass(frozen=True)
class Ladder:
    """Whole-line R, L, G and C in SI, with a sampled two-port error check."""

    r: float
    l: float
    g: float
    c: float
    method: str
    sections: int
    ohms: float
    max_hz: float
    samples: int
    max_error: float
    worst_hz: float

    def subckt(self, name: str) -> str:
        """Native pin order near, far, common return."""
        lines = [f".subckt {_name(name)} near far ref",
                 f"* RLGC {self.method} ladder, sampled to {self.max_hz} Hz at {self.ohms} ohms",
                 f"* Peak sampled S error {self.max_error} at {self.worst_hz} Hz"]
        if self.method == "split":
            self._split(lines)
        else:
            self._pi(lines)
        return "\n".join([*lines, ".ends", ""])

    def _split(self, lines):
        n = self.sections
        flight = math.sqrt(self.l) * math.sqrt(self.c)
        z0 = math.sqrt(self.l) / math.sqrt(self.c)
        if self.r == self.g == 0:
            lines.append(f"T0 near ref far ref z0={z0} td={flight}")
            return
        r, g = self.r/n, self.g/n
        k = math.sqrt(r*g)
        series = r * (math.sinh(k) / k if k else 1.)
        shunt = g * (math.tanh(k/2) / k if k else .5)
        prev = "near"
        for i in range(n):
            p = f"p{i}"
            delay = flight/n if i else flight/(2*n)
            lines.append(f"T{i} {prev} ref {p} ref z0={z0} td={delay}")
            prev = p
            if r:
                prev = f"q{i}"
                lines.append(f"R{i} {p} {prev} {series}")
            if g:
                if r:
                    lines.append(f"Ra{i} {p} ref {1/shunt}")
                lines.append(f"Rb{i} {prev} ref {1/shunt if r else 1/g}")
        lines.append(f"T{n} {prev} ref far ref z0={z0} td={flight/(2*n)}")

    def _pi(self, lines):
        n = self.sections
        nodes = ["near", *(f"v{i}" for i in range(1, n)), "far"]
        for i, node in enumerate(nodes):
            weight = 2*n if i in (0, n) else n
            lines.append(f"C{i} {node} ref {self.c/weight}")
            if self.g:
                lines.append(f"Rg{i} {node} ref {weight/self.g}")
            if i < n:
                if self.r:
                    lines.append(f"Rs{i} {node} r{i} {self.r/n}")
                    node = f"r{i}"
                lines.append(f"L{i} {node} {nodes[i+1]} {self.l/n}")


def rlgc(*, length_m: float, r_per_m: float, l_per_m: float, g_per_m: float,
         c_per_m: float, ohms: float, max_hz: float, max_error: float,
         method: str = "split", max_sections: int = 1024) -> Ladder:
    """Choose a passive split-delay or lumped pi ladder by checking complex S against a uniform line.

    Inputs are per metre, in ohms, H, S and F. Error applies at sampled
    frequencies up to max_hz, with both ports referenced to ohms.
    """
    if method not in ("split", "pi"):
        raise ValueError("Expected split or pi sections")
    length = _quantity(length_m, "length in metres")
    r = _quantity(r_per_m, "ohms per metre", zero=True) * length
    l = _quantity(l_per_m, "henries per metre") * length
    g = _quantity(g_per_m, "siemens per metre", zero=True) * length
    c = _quantity(c_per_m, "farads per metre") * length
    ref = _quantity(ohms, "reference in ohms")
    high = _quantity(max_hz, "upper frequency in Hz")
    limit = _quantity(max_error, "absolute S error")
    if type(max_sections) is not int or max_sections < 1:
        raise ValueError("Expected a positive integer section budget")
    if (not all(map(math.isfinite, (r, l, g, c))) or not l or not c or
            (r_per_m and not r) or (g_per_m and not g)):
        raise ValueError("Unrepresentable RLGC totals")
    turns = high * math.sqrt(l) * math.sqrt(c)
    if not turns <= 1e4:
        raise ValueError("Too many wavelengths for the RLGC check")
    intervals = max(128, math.ceil(32 * turns))
    grid = []
    for i in range(intervals + 1):
        f = high * (i / intervals)
        s = 1j * math.tau * f
        z, y = (r + s*l)/ref, (g + s*c)*ref
        grid.append((f, z, y, *_distributed(z, y)))

    n = 1
    while n <= max_sections:
        worst = where = 0.
        for f, z, y, reflection, through in grid:
            b, t = _ladder(z, y, n, method)
            error = max(abs(b - reflection), abs(t - through))
            if not math.isfinite(error):
                raise ValueError("Unrepresentable RLGC response")
            if error > worst:
                worst, where = error, f
            if worst > limit:
                break
        else:
            if (not l/n or not c/(2*n) or (r and not r/n) or
                    (g and not math.isfinite(2*n/g))):
                raise ValueError("Unrepresentable RLGC section values")
            return Ladder(r, l, g, c, method, n, ref, high, len(grid), worst, where)
        n *= 2
    raise ValueError(f"{n//2} sections give S error {worst} at {where} Hz above {limit}")
