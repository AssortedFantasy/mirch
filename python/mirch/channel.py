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

from ._channel_ladder import RepeatedLadder, identify as _identify_ladder
from ._channel_loewner import Realization, identify as _realization
from ._channel_physical import Resonator, SteppedLine, identify as _physical
from ._channel_skin import SkinLine
from ._channel_states import ReflectionMode, emit_chain, states as _states, two_port as _two_port


# Preserve the smaller modal, endpoint and passive ladder realizations
# before considering more expensive shared denominators.
_INITIAL_ORDER_LIMIT = 12
_MAX_ORDER = 16
_MAX_LOSS = 1e-7


def _quantity(value, name, *, zero=False):
    if (isinstance(value, bool) or not isinstance(value, (float, int)) or
            not math.isfinite(value) or value < 0 or (not zero and value == 0)):
        sign = "nonnegative" if zero else "positive"
        raise ValueError(f"Expected finite {sign} {name}")
    return float(value)


def _name(name):
    if not isinstance(name, str) or not re.fullmatch("[a-zA-Z0-9][a-zA-Z0-9_]*", name):
        raise ValueError("Expected a subcircuit identifier starting with a letter or digit. "
                         "Use letters, digits and underscores. '.' is reserved for hierarchy.")
    return name


def _samples(path, mirch, ohms, delays, tolerance):
    # Go through Mirch for the file grammar, matrix order and coherent
    # passivity check. Never fit interpolated or re-referenced data.
    pins = [f"p{i},0" for i in range(len(ohms))]
    args = [Path(mirch).absolute(), "ports", "--network", Path(path).absolute(), ",".join(pins)]
    if tolerance < 1e-12:
        raise ValueError("Measurement passivity tolerance must be at least 1e-12")
    if tolerance > 1e-12:
        args.extend(["--passivity-tol", str(tolerance)])
    for pin, z in zip(pins, ohms):
        args.extend(["--port", f"{pin},{z}"])
    proc = subprocess.run(args, text=True, capture_output=True, timeout=120)
    if proc.returncode:
        raise ValueError(proc.stderr.strip() or "Failed to read Touchstone data")
    row = json.loads(proc.stdout)
    if tuple(row["networks"][0]["ohms"]) != ohms or row["stats"]["method"] != "touchstone-direct":
        raise ValueError("Supply the file reference resistance of each port in order")
    samples = []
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
        if not f and tolerance > 1e-12 and not _norm(tuple(x.real for x in data)) <= 1 + 1e-12:
            raise ValueError("Measured DC scattering matrix fails coherent passivity")
        samples.append((f, data))
    return samples, row["networks"][0]["samples_over_default"]


def _anchor(samples, n, dc):
    measured = samples[0][0] == 0
    if isinstance(dc, str):
        if dc not in ("require", "extrapolate"):
            raise ValueError("Expected dc='require', dc='extrapolate' or a real S matrix")
        if measured:
            return "measured", tuple(z.real for z in samples[0][1])
        if dc == "require":
            raise ValueError("Need a measured DC sample for bias. Supply a real dc matrix "
                             "or use dc='extrapolate' to assume a rational extension.")
        return "extrapolated", None

    if measured:
        raise ValueError("Cannot replace a measured DC sample")
    try:
        rows = tuple(tuple(row) for row in dc)
    except TypeError:
        rows = ()
    if (len(rows) != n or any(len(row) != n for row in rows) or
            any(type(x) not in (int, float) or not math.isfinite(x)
                for row in rows for x in row)):
        raise ValueError(f"Expected a finite real {n} by {n} DC scattering matrix")
    values = tuple(float(x) for row in rows for x in row)
    if max(map(abs, values)) > 1 + 1e-12 or not _norm(values) <= 1 + 1e-12:
        raise ValueError("Supplied DC scattering matrix fails coherent passivity")
    return "supplied", values


def _pole(samples, dc):
    # For S = A + b*jwT/(1+jwT), Re(S) = A + wT*Im(S). If DC is
    # unknown, eliminate one real intercept per transfer by centering.
    top, bottom = [], []
    for i in range(len(samples[0][1])):
        x = [row[i].imag * (f / samples[-1][0]) for f, row in samples]
        y = [row[i].real for _, row in samples]
        origin = dc[i] if dc is not None else math.fsum(y)/len(y)
        offset = 0. if dc is not None else math.fsum(x)/len(x)
        for a, b in zip(x, y):
            top.append((a - offset) * (b - origin))
            bottom.append((a - offset)**2)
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


def _project(v, qr):
    r = [0.] * len(qr)
    for _ in range(2):
        for i, (q, _) in enumerate(qr):
            coeff = _dot(q, v)
            r[i] += coeff
            v = [x - coeff*y for x, y in zip(v, q)]
    return v, r


def _factor(columns):
    # Reuse the same triangular factor for all n² transfers. A second
    # orthogonalization pass reduces loss of precision for nearby poles.
    qr = []
    for col in columns:
        v, r = _project(col, qr)
        norm = math.sqrt(_dot(v, v))
        if not math.isfinite(norm) or norm <= 1e-10 * math.sqrt(len(v)/2):
            raise ValueError("Time constants or DC are unresolved on the fit grid. "
                             "Try fewer poles or a wider frequency band.")
        qr.append(([x/norm for x in v], r + [norm]))
    return qr


def _solve(qr, y):
    x = [_dot(q, y) for q, _ in qr]
    for k in reversed(range(len(qr))):
        r = qr[k][1]
        x[k] /= r[k]
        for j in range(k):
            x[j] -= r[j] * x[k]
    return x


def _linear(samples, dc, columns):
    # All supplied basis functions vanish at DC. Only a free intercept
    # contributes to the extrapolation, with one real value per S entry.
    if dc is None:
        columns = [_components(1. for _ in samples), *columns]
    if len(columns) > len(samples):
        raise ValueError("Need more fitting frequencies for these time constants")
    qr = _factor(columns)
    values = [[] for _ in qr]
    for i in range(len(samples[0][1])):
        origin = 0. if dc is None else dc[i]
        y = _components(row[i] - origin for _, row in samples)
        for column, value in zip(values, _solve(qr, y)):
            column.append(value)
    if dc is None:
        dc = tuple(values.pop(0))
    return dc, values


def _fit(samples, times, dc):
    columns = [_components(_basis(f, t) for f, _ in samples) for t in times]
    dc, coefficients = _linear(samples, dc, columns)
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
    for _ in range(48):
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
class Resonance:
    """Shared conjugate pole pair and real low-pass and band-pass numerators."""

    time_s: float
    damping: float
    low: tuple[float, ...]
    band: tuple[float, ...]

    @property
    def frequency_hz(self) -> float:
        return 1 / math.tau / self.time_s

    @property
    def quality_factor(self) -> float:
        return 1 / self.damping

    def states(self, f):
        q = 1j * math.tau * f * self.time_s
        low = 1 / (1 + self.damping*q + q*q)
        return low, q*low


def _identify(samples, dc, order, feedthrough=None):
    # Fit D(q) S = N(q) in normalized frequency q. Project away each
    # transfer's numerator before solving for the shared denominator.
    # Reweight by 1/|D| to avoid emphasizing the high end of the band.
    if len(samples) <= order:
        raise ValueError(f"Need more than {order} fitting frequencies for this order")
    q = [1j*(f/samples[-1][0]) for f, _ in samples]
    weights = [1.] * len(samples)
    for _ in range(5):
        powers = [[w*x**k for x, w in zip(q, weights)] for k in range(order+1)]
        # High powers can be tiny once the rational weights account
        # for high-frequency attenuation. Normalize before projection,
        # so a truly missing mode still has a small projected column.
        scales = [math.sqrt(math.fsum(abs(z)**2 for z in col) / len(col)) for col in powers]
        if not all(0 < x < math.inf for x in scales):
            raise ValueError("Unresolved polynomial basis on the fit grid")
        powers = [[z/scale for z in col] for scale, col in zip(scales, powers)]
        # A fixed high-frequency limit F sets N_n = F D_n. Eliminate
        # that numerator column too. The final denominator term
        # then uses (F-S). Center the free columns on DC
        # to resolve small deviations from full reflection.
        start = 0 if dc is None else 1
        stop = order if feedthrough is not None else order+1
        qr = _factor([_components(col) for col in powers[start:stop]])
        target, columns = [], [[] for _ in range(order)]
        for i in range(len(samples[0][1])):
            y = [row[i] for _, row in samples]
            origin = 0. if dc is None else dc[i]
            target.extend(_project(_components(w*(z-origin) for w, z in zip(weights, y)), qr)[0])
            for k, (column, power) in enumerate(zip(columns, powers[1:]), 1):
                if feedthrough is None:
                    v = _components(-z*x for z, x in zip(y, power))
                else:
                    offset = feedthrough[i] if k == order else origin
                    v = _components((offset-z)*x for z, x in zip(y, power))
                column.extend(_project(v, qr)[0])
        d = [1., *(v/s for v, s in zip(_solve(_factor(columns), target), scales[1:]))]
        values = [abs(sum(c*x**k for k, c in enumerate(d))) for x in q]
        if not all(0 < v < math.inf for v in values):
            raise ValueError("Unresolved denominator on the fit grid")
        weights = [1/v for v in values]
    if not all(0 < v < math.inf for v in d):
        raise ValueError("Could not identify a stable denominator")
    return d


def _fit_states(samples, dc, order, feedthrough=None):
    d = _identify(samples, dc, order, feedthrough)
    times = tuple((b/a) / math.tau / samples[-1][0] for a, b in zip(d, d[1:]))
    if not all(0 < t < math.inf for t in times):
        raise ValueError("Unrepresentable fitted state time")
    # Refit each numerator with the actual rounded state times. At DC
    # x0 equals the incident drive, all higher states vanish.
    states = [_states(f, times)[1:] for f, _ in samples]
    if feedthrough is None:
        anchor, coefficients = _linear(samples, dc, [_components(x) for x in zip(*states)])
        last = coefficients.pop()
        direct = tuple(x + y for x, y in zip(anchor, last))
    else:
        # S = DC + sum b_k x_k. The last coefficient is known since
        # only x_n survives at infinity. Subtract it before the refit.
        direct = feedthrough
        last = tuple(x-y for x, y in zip(direct, dc))
        reduced = [(f, tuple((s-a)-b*x[-1] for s, a, b in zip(row, dc, last)))
                   for (f, row), x in zip(samples, states)]
        columns = [_components(x) for x in list(zip(*states))[:-1]]
        _, coefficients = _linear(reduced, (0.,)*len(dc), columns)
    gains = [tuple(-x for x in last)]
    for row in coefficients:
        gains.append(tuple(x-y for x, y in zip(row, last)))
    return times, direct, tuple(gains)


def _fit_resonance(samples, dc, resonance):
    if resonance == "fit":
        _, a, b = _identify(samples, dc, 2)
        time = math.sqrt(b) / math.tau / samples[-1][0]
        damping = a / math.sqrt(b)
    elif isinstance(resonance, tuple) and len(resonance) == 2:
        time = 1 / math.tau / _quantity(resonance[0], "resonance frequency in Hz")
        damping = 1 / _quantity(resonance[1], "quality factor")
    else:
        raise ValueError("Expected resonance='fit' or (frequency_hz, quality_factor)")
    if not 0 < damping < 2 or not 0 < time < math.inf:
        raise ValueError("Expected a stable complex-conjugate pole pair with Q > 0.5")
    basis = Resonance(time, damping, (), ())
    states = [basis.states(f) for f, _ in samples]
    columns = [_components(lo - 1 for lo, _ in states), _components(bp for _, bp in states)]
    dc, (low, band) = _linear(samples, dc, columns)
    direct = tuple(x - r for x, r in zip(dc, low))
    return direct, Resonance(time, damping, tuple(low), tuple(band))


def _wave_gain(value, zi, zj):
    gain = value * (math.sqrt(zi) / math.sqrt(zj))
    if not gain or not math.isfinite(gain):
        raise ValueError("Unrepresentable wave gain")
    return gain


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
    min_hz: float = 0.
    dc_source: str = "measured"
    resonance: Resonance | None = None
    state_times_s: tuple[float, ...] = ()
    passivity_tol: float = 1e-12
    samples_over_default: int = 0
    endpoint_constraints: tuple[str, str] | None = None
    gain_scale: float = 1.
    repeated_ladder: RepeatedLadder | None = None
    reflection_modes: tuple[ReflectionMode, ReflectionMode] | None = None
    state_space: Realization | None = None
    physical: Resonator | SteppedLine | SkinLine | None = None

    @property
    def dc_s(self) -> tuple[tuple[float, ...], ...]:
        """Real power-wave S at zero frequency, indexed by receiver then drive."""
        n = len(self.ohms)
        if self.physical:
            flat = tuple(x.real for x in self.physical.response(0., self.ohms[0]))
            return tuple(flat[i:i+n] for i in range(0, len(flat), n))
        if self.state_space:
            flat = tuple(x.real for x in self.state_space.response(0.))
            return tuple(flat[i:i+n] for i in range(0, len(flat), n))
        if self.reflection_modes:
            flat = _two_port(*(mode.response(0.).real for mode in self.reflection_modes))
            return flat[:2], flat[2:]
        if self.repeated_ladder:
            flat = tuple(x.real for x in self.repeated_ladder.response(0., self.ohms[0]))
            return tuple(flat[i:i+n] for i in range(0, len(flat), n))
        terms = (self.resonance.low,) if self.resonance else self.residues
        if self.state_times_s:
            terms = terms[:1]
        flat = tuple(math.fsum(row) for row in zip(self.direct, *terms))
        return tuple(flat[i:i+n] for i in range(0, len(flat), n))

    def subckt(self, name: str) -> str:
        """Native pin order p1 n1 p2 n2 ... in Touchstone file order."""
        n = len(self.ohms)
        pins = " ".join(f"p{i} n{i}" for i in range(1, n + 1))
        lines = [f".subckt {_name(name)} {pins}",
                 f"* Measured band {self.min_hz} to {self.max_hz} Hz, DC {self.dc_source}",
                 "* Extension unverified outside measured band",
                 f"* Fit error {self.fit_error}, withheld {self.validation_error}, gain bound {self.gain_bound}"]
        if self.endpoint_constraints:
            low, high = self.endpoint_constraints
            lines.append(f"* Fit constraints before scaling, DC {low}, infinite frequency {high}")
        if self.gain_scale != 1.:
            lines.append(f"* Fitted scattering scaled by {self.gain_scale} before certification")
        if self.passivity_tol > 1e-12:
            lines.append(f"* Input gain tolerance {self.passivity_tol}, "
                         f"samples over default {self.samples_over_default}")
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
        physical = self.physical or self.repeated_ladder
        if physical:
            return "\n".join([*lines, *physical.cards(pairs), ".ends", ""])

        for i, (z, pair) in enumerate(zip(self.ohms, pairs), 1):
            lines.extend([f"Gp{i} {pair} u{i} 0 {1/z}",
                          f"Ru{i} u{i} 0 1", f"Gu{i} 0 u{i} {pair} 1"])

        if self.reflection_modes:
            for j, mode in enumerate(self.reflection_modes, 1):
                mode.emit(lines, pairs, j)
            return "\n".join([*lines, ".ends", ""])

        if self.state_space:
            self.state_space.emit(lines, pairs)
        if self.state_times_s:
            for j, pair in enumerate(pairs, 1):
                if not any(any(row[j-1::n]) for row in self.residues):
                    continue
                end = emit_chain(lines, self.state_times_s, j)
                lines.extend([f"Gv{end} 0 {end} {pair} 1",
                              f"Gi{end} 0 {end} u{j} 0 1"])

        for k, matrix in enumerate((self.direct, *self.residues)):
            for j, (zj, pair) in enumerate(zip(self.ohms, pairs), 1):
                source = f"x{k}_{j}"
                if k and not self.state_times_s and any(matrix[j-1::n]):
                    # One recursive RC state per pole and driving port,
                    # shared by all receiving ports.
                    lines.extend([f"R{source} {source} 0 1",
                                  f"C{source} {source} 0 {self.time_constants_s[k-1]}",
                                  f"Gv{source} 0 {source} {pair} 1",
                                  f"Gi{source} 0 {source} u{j} 0 1"])
                for i, zi in enumerate(self.ohms, 1):
                    value = matrix[(i-1)*n+j-1]
                    if value:
                        gain = _wave_gain(value, zi, zj)
                        if k:
                            lines.append(f"Gs{k}_{i}_{j} u{i} 0 {source} 0 {gain}")
                        else:
                            lines.extend([f"Gv{i}_{j} u{i} 0 {pair} {gain}",
                                          f"Gi{i}_{j} u{i} 0 u{j} 0 {gain}"])
        if self.resonance:
            pole = self.resonance
            # T dx/dt = y, T dy/dt = V+u - x - damping*y. Both states
            # remain inside the circuit solver, including during DC bias.
            for j, (zj, pair) in enumerate(zip(self.ohms, pairs), 1):
                if not any(pole.low[j-1::n]) and not any(pole.band[j-1::n]):
                    continue
                lines.extend([f"Cx{j} x{j} 0 {pole.time_s}",
                              f"Cy{j} y{j} 0 {pole.time_s}",
                              f"Gx{j} 0 x{j} y{j} 0 1",
                              f"Gy{j} y{j} 0 x{j} 0 1",
                              f"Gd{j} y{j} 0 y{j} 0 {pole.damping}",
                              f"Gvy{j} 0 y{j} {pair} 1",
                              f"Giy{j} 0 y{j} u{j} 0 1"])
                for i, zi in enumerate(self.ohms, 1):
                    for state, matrix in (("x", pole.low), ("y", pole.band)):
                        value = matrix[(i-1)*n+j-1]
                        if value:
                            gain = _wave_gain(value, zi, zj)
                            lines.append(f"Gr{state}{i}_{j} u{i} 0 {state}{j} 0 {gain}")
        return "\n".join([*lines, ".ends", ""])


def _response_error(samples, response, limit, kind):
    peak = 0.
    for f, data in samples:
        for i, (target, value) in enumerate(zip(data, response(f), strict=True)):
            error = abs(value - target)
            if not error <= limit:
                row, col = divmod(i, math.isqrt(len(data)))
                raise ValueError(f"{kind} S[{row+1},{col+1}] error {error} at {f} Hz exceeds {limit}")
            peak = max(peak, error)
    return peak


def _checked_error(samples, model, limit, kind, pole=None):
    direct, residues, times, state_times = model
    terms = (pole.low, pole.band) if pole else residues

    def response(f):
        if state_times:
            state = _states(f, state_times)[:-1]
        elif pole:
            state = pole.states(f)
        else:
            state = [1 / (1 + 1j*math.tau*f*t) for t in times]
        return (d + sum(x*y for x, y in zip(rr, state)) for d, *rr in zip(direct, *terms))

    return _response_error(samples, response, limit, kind)


def _candidate(samples, anchor, order):
    if order == 1:
        times = _pole(samples, anchor)
        direct, residues = _fit(samples, times, anchor)
        return direct, residues, times, ()
    state_times, direct, residues = _fit_states(samples, anchor, order)
    return direct, residues, (), state_times


def _scaled(model, scale):
    direct, residues, times, states = model
    return (tuple(scale*x for x in direct),
            tuple(tuple(scale*x for x in row) for row in residues),
            times, states)


def _contract(model, limit, z):
    # A nearly lossless approximation can be slightly active away from
    # the fit grid. Try a small, explicit insertion loss. Recheck the
    # rounded model itself, including its gain between samples.
    for loss in (math.sqrt(math.ulp(1.)), _MAX_LOSS):
        scale = 1 - min(loss, .1*limit)
        trial = _scaled(model, scale)
        try:
            return trial, _model_bound(*trial, z), scale
        except ValueError as exc:
            failure = exc
        if loss >= .1*limit:
            break
    raise failure


def _certified(model, error, training, anchor, limit, z):
    try:
        return model, error, _model_bound(*model, z), 1.
    except ValueError:
        # Preserve known DC. Only try contraction for a close fit
        # whose direct term is already within reach of unity gain.
        if anchor is not None or error > _MAX_LOSS or _norm(model[0]) > 1 + _MAX_LOSS:
            raise
    model, bound, scale = _contract(model, limit, z)
    return model, _checked_error(training, model, limit, "fit"), bound, scale


def _narrow_band(training):
    # DC fixes the intercept but says nothing about the positive sweep's span.
    first = training[0][0] or training[1][0]
    return training[-1][0] <= 2*first


def _narrow_model(training, anchor, limit, z, closest):
    # In a narrow sweep the samples may resolve the resonance but
    # leave the polynomial's constant and leading terms ill-conditioned.
    # Try common limiting networks (open or shorted ports). Compare
    # training residuals only. Keep any independent DC anchor intact.
    # Even a wider sweep can lie far below the first pole. If we have
    # a DC anchor and a close but uncertified fit, a fixed leading
    # coefficient can recover a passive fit without scaling the DC.
    if not _narrow_band(training) and (anchor is None or closest > _MAX_LOSS):
        return None
    n = len(z)
    limits = [(name, tuple(sign if i == j else 0. for i in range(n) for j in range(n)))
              for name, sign in (("open", 1.), ("short", -1.))]
    origins = [("anchor", anchor)] if anchor is not None else limits
    best = None
    first = 1 if anchor is not None else 2
    for order in range(first, min(len(training), _INITIAL_ORDER_LIMIT+1)):
        for dc_name, dc in origins:
            for end_name, end in limits:
                try:
                    states, direct, residues = _fit_states(training, dc, order, end)
                    model = direct, residues, (), states
                    residual = _checked_error(training, model, limit, "fit")
                    closest = min(closest, residual)
                    model, error, bound, scale = _certified(
                        model, residual, training, anchor, limit, z)
                except ValueError:
                    continue
                if best is None or error < best[1]:
                    best = model, error, bound, scale, (dc_name, end_name)
                    unscaled = residual
    # A coarser endpoint fit can hide a gain peak resolved by an
    # uncertified model. Compare before the small explicit loss.
    if best is not None and unscaled <= max(closest, _MAX_LOSS):
        return best
    return None


def _default_model(training, anchor, limit, z, upper_gap, *, previous_failure=None):
    # The first low-residual approximation can be active. Treat stability
    # and all-frequency gain as constraints while selecting the order.
    fallback = certificate_failure = None
    # Keep the original diagnostic if higher orders are unresolved.
    fit_failure = previous_failure
    first, last = 1, _INITIAL_ORDER_LIMIT
    if previous_failure is not None:
        first, last = _INITIAL_ORDER_LIMIT+1, _MAX_ORDER
    closest = math.inf
    for order in range(first, min(len(training), last+1)):
        try:
            model = _candidate(training, anchor, order)
            error = _checked_error(training, model, limit, "fit")
        except ValueError as exc:
            if fit_failure is None:
                fit_failure = exc
            continue
        try:
            model, error, bound, scale = _certified(model, error, training, anchor, limit, z)
        except ValueError as exc:
            closest = min(closest, error)
            if certificate_failure is None:
                certificate_failure = exc
            continue
        if fallback is None:
            fallback = model, error, bound, scale, None
        if not upper_gap or len(training) <= order + 2:
            break
        # A final extrapolation can be much worse than the training
        # residual. Prefer an order that predicts the last two training
        # points without seeing either. This is a selection heuristic,
        # never a substitute for the single independent validation below.
        try:
            shorter = _candidate(training[:-2], anchor, order)
            _checked_error(training[-2:], shorter, limit, "forecast")
        except ValueError:
            continue
        return model, error, bound, scale, None
    if fallback is None and previous_failure is None:
        fallback = _narrow_model(training, anchor, limit, z, closest)
    if fallback is not None:
        return fallback
    raise certificate_failure or fit_failure


def _reflection_modes(training, z, limit, upper_gap):
    # A common denominator for S11 and S21 must include the poles
    # of both half circuits. Fit the reflections separately when
    # training resolves the exchange symmetry to high accuracy.
    tolerance = min(limit, 1e-7)
    fits = []
    try:
        for sign in (1, -1):
            projected = [(f, ((a+d+sign*(b+c))/2,)) for f, (a, b, c, d) in training]
            fits.append(_default_model(projected, None, tolerance, z[:1], upper_gap))

        # Apply any explicit loss uniformly. If just one mode needed
        # contraction, recertify the other after rounding its coefficients.
        scale = min(fit[3] for fit in fits)
        modes, bound = [], 0.
        for model, _, gain, factor, endpoints in fits:
            if factor != scale:
                model = _scaled(model, scale/factor)
                gain = _model_bound(*model, z[:1])
            (direct,), residues, times, states = model
            # A real pole is a one-state derivative chain.
            modes.append(ReflectionMode(direct, tuple(row[0] for row in residues),
                                        states or times, endpoints))
            # H/sqrt(2) is orthogonal. The worst coherent gain over
            # all incident waves is the larger modal reflection.
            bound = max(bound, gain)
        error = _mode_error(training, modes, tolerance, "fit")
    except (ValueError, ArithmeticError):
        return None
    return tuple(modes), error, bound, scale


def _mode_error(samples, modes, limit, kind):
    def response(f):
        return _two_port(*(mode.response(f) for mode in modes))

    return _response_error(samples, response, limit, kind)


def _state_bound(direct, residues, times, z):
    # Certify exactly the stored transconductances, after applying
    # per-port power normalization and rounding back to binary64.
    from ._channel_passivity import certify_states

    def voltage(matrix):
        return tuple(_wave_gain(v, z[i//len(z)], z[i%len(z)]) if v else 0.
                     for i, v in enumerate(matrix))

    conductances = [1/x for x in z]
    if not all(0 < g < math.inf for g in conductances):
        raise ValueError("Unrepresentable reference conductance")
    return certify_states(voltage(direct), [voltage(m) for m in residues],
                          times, conductances)


def _model_bound(direct, residues, times, state_times, z, pole=None):
    if pole:
        from ._channel_passivity import certify
        bound = certify(direct, pole.low, pole.band, pole.damping)
    elif state_times:
        bound = _state_bound(direct, residues, state_times, z)
    else:
        bound = _gain(direct, residues, times)
        if len(times) == 1 and bound > 1 + 1e-12:
            # One RC state is also a derivative chain of length one.
            bound = _state_bound(direct, residues, times, z)
    if not bound <= 1 + 1e-12:
        raise ValueError(f"Cannot certify passivity, coherent wave gain bound {bound} exceeds unity")
    return bound


def _shared_states(training, anchor, z, limit):
    # A single state basis for all ports avoids high powers of frequency
    # and one copy of every pole per input. Only accept close recovery.
    if (not 2 <= len(z) <= 8 or len(set(z)) != 1 or len(training) < 6
            or not 0 < 1/z[0] < math.inf):
        return None
    from ._channel_storage import certify

    budget = min(limit, _MAX_LOSS)
    try:
        model = _realization(training, len(z), anchor,
                             fallback_damping=min(1e-10, .001*limit))
        error = _response_error(training, model.response, budget, "fit")
        if anchor is not None:
            _response_error([(0., anchor)], model.response, min(limit, 1e-12), "DC")
        elif not all(math.isfinite(abs(v)) for v in model.response(0.)):
            return None
        direct_gain = _norm(model.direct)
    except (ValueError, ArithmeticError):
        return None

    # Preserve measured and supplied DC. Use the same small insertion
    # loss policy as for derivative chains, recertifying after rounding.
    losses = (0.,) if anchor is not None else (0., math.sqrt(math.ulp(1.)), _MAX_LOSS)
    for loss in losses:
        scale = 1 - min(loss, .1*limit)
        if direct_gain*scale <= 1+1e-12:
            trial = model.scaled(scale) if loss else model
            try:
                bound = certify(trial)
                if loss:
                    error = _response_error(training, trial.response, limit, "fit")
                return trial, error, bound, scale
            except (ValueError, ArithmeticError):
                pass
        if loss >= .1*limit:
            break
    return None


def fit_touchstone(path: str | Path, *, mirch: str | Path, ohms: Iterable[float],
                   delays_s: Iterable[float], max_error: float,
                   time_constants_s: Iterable[float] | None = None,
                   dc: str | Iterable[Iterable[float]] = "require",
                   resonance: str | tuple[float, float] | None = None,
                   order: int | None = None,
                   passivity_tol: float = 1e-12) -> Channel:
    """Fit a passive extension using known port delays.

    With measured DC, automatic fits can recover two motional arms
    in a one-port, a cascade of up to three lossless lines, or a
    uniform line with square-root conductor loss and optionally
    one Debye dielectric relaxation.
    By default search for a passive fit from a common real pole through
    order 16 using training data. With extrapolated DC, equal-reference
    two-, four-, six- and eight-ports can also use a passive ladder. Supply
    stable time constants or pass () for a static scattering matrix.
    Symmetric narrow-band two-ports with equal references and
    extrapolated DC can use separate even and odd fits. Automatic fits
    on two to eight equal-reference ports may also recover up to 40
    shared states or approximate a distributed response with up to 80.
    For files starting above DC, supply a real DC matrix or opt into
    dc="extrapolate" for a fitted DC.
    Instead of real poles, select one conjugate pair by resonance="fit"
    or provide (frequency_hz, quality_factor). To identify several real
    and complex poles together, select order=1 through 16. No accuracy claim between
    samples, outside the measured band or for a transient. passivity_tol
    applies only to measured positive-frequency samples. The fitted
    model and DC must still pass the default coherent gain check.
    """
    z = tuple(_quantity(x, "reference in ohms") for x in ohms)
    delays = tuple(_quantity(x, "port delay in seconds", zero=True) for x in delays_s)
    limit = _quantity(max_error, "absolute S error")
    if not z or len(z) != len(delays):
        raise ValueError("Supply one reference and one known delay per port")
    tolerance = _quantity(passivity_tol, "input gain tolerance")
    samples, excess = _samples(path, mirch, z, delays, tolerance)
    source, anchor = _anchor(samples, len(z), dc)
    if len(samples) < 5:
        raise ValueError("Need at least five samples for fitting and validation")
    # With a VNA gap, reserve the *lowest* measured frequency for validation.
    start = 0 if source == "measured" else 1
    training = samples[start::2]
    pole, state_times, bound, scale, endpoints = None, (), None, 1., None
    if order is not None:
        if type(order) is not int or not 1 <= order <= _MAX_ORDER:
            raise ValueError(f"Expected an integer order between 1 and {_MAX_ORDER}")
        if time_constants_s is not None or resonance is not None:
            raise ValueError("Choose order, real time constants or a resonant pair")
        state_times, direct, residues = _fit_states(training, anchor, order)
        times = ()
    elif resonance is not None:
        if time_constants_s is not None:
            raise ValueError("Choose either real time constants or a resonant pair")
        times, residues = (), ()
        direct, pole = _fit_resonance(training, anchor, resonance)
    elif time_constants_s is None:
        if not start and (result := _physical(training, z, limit)) is not None:
            physical, error = result
            validation = _response_error(samples[1::2], lambda f: physical.response(f, z[0]),
                                         limit, "withheld")
            return Channel(z, delays, (), physical.direct(z[0]), (), samples[-1][0], error,
                           validation, 1., samples[0][0], source, passivity_tol=tolerance,
                           samples_over_default=excess, physical=physical)
        upper_gap = (len(samples) - start) % 2 == 0
        # On a narrow two-port sweep, nearly dependent powers of frequency
        # can hide the rank. Use symmetry if present, divided differences
        # otherwise. Also avoid the per-transfer order sweep on many ports.
        modal = None
        prefer_shared = len(z) >= 4
        if len(z) == 2 and z[0] == z[1] and _narrow_band(training):
            prefer_shared = any(max(abs(a-d), abs(b-c)) > 1e-12
                                for _, (a, b, c, d) in training)
            if not prefer_shared and anchor is None:
                modal = _reflection_modes(training, z, limit, upper_gap)

        def validate_modes():
            modes, fit_error, bound, scale = modal
            validation = _mode_error(samples[1-start::2], modes, limit, "withheld")
            direct = _two_port(*(mode.direct for mode in modes))
            return Channel(z, delays, (), direct, (), samples[-1][0], fit_error,
                           validation, bound, samples[0][0], source, passivity_tol=tolerance,
                           samples_over_default=excess, gain_scale=scale, reflection_modes=modes)

        def fit_ladder():
            # A repeated ladder can reproduce the entire network with
            # fewer states than a high-order chain on every drive.
            result = _identify_ladder(training, z, limit) if anchor is None else None
            if result is not None:
                ladder, fit_error = result
                validation = ladder.error(samples[1-start::2], z, limit, "withheld")
                # Infinite frequency opens the first series L and shorts
                # the last shunt C. Passive elements give unit gain bound.
                direct = tuple((1. if i in ladder.ends[0] else -1.) if i == j else 0.
                               for i in range(1, len(z)+1) for j in range(1, len(z)+1))
                return Channel(z, delays, (), direct, (), samples[-1][0], fit_error,
                               validation, 1., samples[0][0], source, passivity_tol=tolerance,
                               samples_over_default=excess, repeated_ladder=ladder)

        def fit_shared():
            result = _shared_states(training, anchor, z, limit)
            if result is None:
                return None
            shared, error, bound, scale = result
            validation = _response_error(samples[1-start::2], shared.response, limit, "withheld")
            return Channel(z, delays, (), shared.direct, (), samples[-1][0], error,
                           validation, bound, samples[0][0], source, passivity_tol=tolerance,
                           samples_over_default=excess, gain_scale=scale, state_space=shared)

        if prefer_shared:
            structured = fit_ladder() or fit_shared()
            if structured is not None:
                return structured

        # Prefer two smaller certified fits on a symmetric narrow sweep.
        # If they need added loss, try the common denominator first.
        if modal is not None and modal[3] == 1.:
            return validate_modes()
        try:
            model, fit_error, bound, scale, endpoints = _default_model(
                training, anchor, limit, z, upper_gap)
        except ValueError as failure:
            if modal is not None:
                return validate_modes()
            if not prefer_shared and (ladder := fit_ladder()) is not None:
                return ladder
            try:
                model, fit_error, bound, scale, endpoints = _default_model(
                    training, anchor, limit, z, upper_gap, previous_failure=failure)
            except ValueError as exc:
                if not prefer_shared and (shared := fit_shared()) is not None:
                    return shared
                if any(delays):
                    raise ValueError(f"{exc}. Check port delays. Remove only matched fixtures. "
                                     "Subtracting internal delays can advance reflections. Omit "
                                     "fixture delays to fit a bare distributed line.") from exc
                raise
        direct, residues, times, state_times = model
    else:
        times = tuple(_quantity(t, "time constant in seconds") for t in time_constants_s)
        if len(times) >= len(training) and not start:
            raise ValueError("Need more nonzero fitting frequencies for these time constants")
        direct, residues = _fit(training, times, anchor)

    model = direct, residues, times, state_times
    if bound is None:
        bound = _model_bound(*model, z, pole)
        fit_error = _checked_error(training, model, limit, "fit", pole)
    validation_error = _checked_error(samples[1 - start::2], model, limit, "withheld", pole)
    return Channel(z, delays, times, direct, residues, samples[-1][0], fit_error,
                   validation_error, bound, samples[0][0], source, pole, state_times,
                   tolerance, excess, endpoint_constraints=endpoints, gain_scale=scale)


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
    conductor_poles: tuple[tuple[float, float], ...] = ()
    dielectric_poles: tuple[tuple[float, float], ...] = ()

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

    def _shunt(self, lines, key, node, weight):
        lines.append(f"C{key} {node} ref {self.c/weight}")
        if self.g:
            lines.append(f"Rg{key} {node} ref {weight/self.g}")
        # Each relaxation capacitor contributes C*s/(1+s/w) in shunt.
        for i, (hz, extra) in enumerate(self.dielectric_poles):
            pole = f"d{key}_{i}"
            lines.append(f"R{pole} {node} {pole} {weight/(math.tau*hz*extra)}")
            lines.append(f"C{pole} {pole} ref {extra/weight}")

    def _series(self, lines, key, node, dest, inductance):
        n = self.sections
        if self.r:
            lines.append(f"Rs{key} {node} r{key} {self.r/n}")
            node = f"r{key}"
        # Each R || L contributes R*s/(w+s) in series.
        for i, (hz, extra) in enumerate(self.conductor_poles):
            pole = f"s{key}_{i}"
            lines.append(f"R{pole} {node} {pole} {extra/n}")
            lines.append(f"L{pole} {node} {pole} {extra/(math.tau*hz)/n}")
            node = pole
        lines.append(f"L{key} {node} {dest} {inductance/n}")

    def _pi(self, lines):
        n = self.sections
        nodes = ["near", *(f"v{i}" for i in range(1, n)), "far"]
        for i, node in enumerate(nodes):
            self._shunt(lines, i, node, 2*n if i in (0, n) else n)
            if i < n:
                self._series(lines, i, node, nodes[i+1], self.l)


def _poles(values, unit, length):
    try:
        result = tuple((_quantity(hz, "pole frequency"), _quantity(x, unit)*length)
                       for hz, x in values)
    except (TypeError, ValueError, OverflowError):
        raise ValueError(f"Expected positive (Hz, {unit} per metre) pairs") from None
    if any(not (x and math.isfinite(x) and math.isfinite(math.tau*hz)) for hz, x in result):
        raise ValueError("Unrepresentable relaxation pole")
    return result


def rlgc(*, length_m: float, r_per_m: float, l_per_m: float, g_per_m: float,
         c_per_m: float, ohms: float, max_hz: float, max_error: float,
         method: str = "split", min_sections: int = 1, max_sections: int = 1024,
         conductor_poles: Iterable[tuple[float, float]] = (),
         dielectric_poles: Iterable[tuple[float, float]] = ()) -> Ladder:
    """Choose a passive split-delay or lumped pi ladder by checking complex S against a uniform line.

    Inputs are per metre, in ohms, H, S and F. Error applies at sampled
    frequencies up to max_hz, with both ports referenced to ohms.
    A power-of-two min_sections permits a second, finer check.
    With method="pi", add conductor poles (Hz, extra high-frequency ohms
    per metre) and dielectric poles (Hz, extra low-frequency F per metre).
    The returned pole strengths are totals along the line.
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
    if (type(min_sections) is not int or not 1 <= min_sections <= max_sections or
            min_sections & (min_sections - 1)):
        raise ValueError("Expected min_sections to be a power of two within the section budget")
    if (not all(map(math.isfinite, (r, l, g, c))) or not l or not c or
            (r_per_m and not r) or (g_per_m and not g)):
        raise ValueError("Unrepresentable RLGC totals")
    conductor = _poles(conductor_poles, "ohms", length)
    dielectric = _poles(dielectric_poles, "farads", length)
    if (conductor or dielectric) and method != "pi":
        raise ValueError("Use method='pi' for dispersive lines")
    # The low-frequency increments R/w and C upper bound the reactive
    # contributions. Include samples around each knee, even below the
    # first positive point of the uniform grid.
    low_l = l + sum(x/(math.tau*hz) for hz, x in conductor)
    low_c = c + sum(x for hz, x in dielectric)
    turns = high * math.sqrt(low_l) * math.sqrt(low_c)
    if not turns <= 1e4:
        raise ValueError("Too many wavelengths for the RLGC check")
    intervals = max(128, math.ceil(32 * turns))
    frequencies = (high * (i / intervals) for i in range(intervals + 1))
    if conductor or dielectric:
        enriched = set(frequencies)
        for hz, _ in conductor + dielectric:
            enriched.update(p for i in range(-16, 17) if (p := hz * 2**(i/4)) <= high)
        frequencies = sorted(enriched)
    grid = []
    for f in frequencies:
        s = 1j * math.tau * f
        z, y = r + s*l, g + s*c
        for hz, resistance in conductor:
            z += resistance * (s / (math.tau*hz + s))
        for hz, extra in dielectric:
            y += (math.tau*hz*extra) * (s / (math.tau*hz + s))
        z, y = z/ref, y*ref
        grid.append((f, z, y, *_distributed(z, y)))

    n = min_sections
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
            for hz, extra in conductor:
                if not extra/n or not extra/(math.tau*hz)/n:
                    raise ValueError("Unrepresentable conductor section")
            for hz, extra in dielectric:
                scale = math.tau*hz*extra
                if not extra/(2*n) or not scale or not math.isfinite(scale) or not math.isfinite(2*n/scale):
                    raise ValueError("Unrepresentable dielectric section")
            return Ladder(r, l, g, c, method, n, ref, high, len(grid), worst, where,
                          conductor, dielectric)
        n *= 2
    raise ValueError(f"{n//2} sections give S error {worst} at {where} Hz above {limit}")
