"""Shared state-space realization from a low-rank Loewner matrix."""

from dataclasses import dataclass, replace
import math


@dataclass(frozen=True)
class Realization:
    """T dx/dt = A x + B a, b = C x + D a for equal-reference waves."""

    time_s: float
    a: tuple[tuple[float, ...], ...]
    b: tuple[tuple[float, ...], ...]
    c: tuple[tuple[float, ...], ...]
    direct: tuple[float, ...]
    damping: float = 0.

    def response(self, f):
        q = 1j * math.tau * f * self.time_s
        k, n = len(self.a), len(self.b[0])
        rows = [[(q if i == j else 0.) - v for j, v in enumerate(row)] + list(b)
                for i, (row, b) in enumerate(zip(self.a, self.b))]
        for j in range(k):
            h = max(range(j, k), key=lambda h: abs(rows[h][j]))
            rows[j], rows[h] = rows[h], rows[j]
            p = rows[j]
            for i in range(j+1, k):
                row = rows[i]
                x = row[j]/p[j]
                row[j+1:] = [v-x*w for v, w in zip(row[j+1:], p[j+1:])]
        for j in reversed(range(k)):
            p = rows[j]
            for h in range(k, k+n):
                p[h] = (p[h] - sum(p[i]*rows[i][h] for i in range(j+1, k)))/p[j]
        states = list(zip(*(row[k:] for row in rows)))
        return tuple(self.direct[i*n+j]+sum(v*w for v, w in zip(c, x))
                     for i, c in enumerate(self.c) for j, x in enumerate(states))

    def scaled(self, scale):
        return replace(self, c=tuple(tuple(v*scale for v in row) for row in self.c),
                       direct=tuple(v*scale for v in self.direct))

    def emit(self, lines, pairs):
        # Same wave equations as the common-denominator model. Keep one
        # copy of each internal state for all incident and reflected ports.
        if self.damping:
            lines.append(f"* Distributed fit with normalized frequency damping {self.damping}")
        for i, (a, b) in enumerate(zip(self.a, self.b), 1):
            lines.append(f"Cx{i} x{i} 0 {self.time_s}")
            for j, v in enumerate(a, 1):
                if v:
                    lines.append(f"Ga{i}_{j} 0 x{i} x{j} 0 {v}")
            for j, (pair, v) in enumerate(zip(pairs, b), 1):
                if v:
                    lines.extend((f"Gbv{i}_{j} 0 x{i} {pair} {v}",
                                  f"Gbi{i}_{j} 0 x{i} u{j} 0 {v}"))
        for i, row in enumerate(self.c, 1):
            for j, v in enumerate(row, 1):
                if v:
                    lines.append(f"Gc{i}_{j} u{i} 0 x{j} 0 {v}")


def _basis(rows, *, compressed_limit=None):
    # Pivoted Gram-Schmidt on divided differences. Look for a rank
    # gap for exact recovery, a small residual for approximation.
    # Refuse full rank in either case.
    from .channel import _dot

    basis = []
    while rows:
        norms = [sum(v*v for v in row) for row in rows]
        k = max(range(len(rows)), key=norms.__getitem__)
        if not basis:
            first = norms[k]
            if not first:
                break
        if compressed_limit is not None:
            if norms[k] <= first*1e-24:
                return basis
        elif norms[k] <= first*1e-20:
            if basis and previous >= first*1e-16:
                return basis
            break
        if len(basis) == (compressed_limit or 40):
            break
        column = rows.pop(k)
        for q in basis:
            x = _dot(q, column)
            column = [v-x*w for v, w in zip(column, q)]
        previous = norms[k]
        length = math.sqrt(_dot(column, column))
        q = [v/length for v in column]
        basis.append(q)
        for i, row in enumerate(rows):
            x = _dot(row, q)
            rows[i] = [v-x*w for v, w in zip(row, q)]
    raise ValueError("Unresolved Loewner rank")


def identify(training, n, dc, *, fallback_damping=0.):
    from .channel import _components, _factor, _project, _solve

    # For S(q) = D+C(qI-A)^-1 B, each divided difference factors as
    # -C(pI-A)^-1 (qI-A)^-1 B. Its rows therefore span samples of the
    # state response X(q) in unknown coordinates, without any q^order.
    # Include the conjugate p to obtain *real* state coordinates.
    t = 1/math.tau/training[-1][0]
    if not 0 < t < math.inf:
        raise ValueError("Unrepresentable shared state time")
    # Bound the matrix size on dense sweeps. Test every training sample
    # against the resulting model, including points omitted here.
    count = min(len(training), 320//n)
    subset = (training[i*(len(training)-1)//(count-1)] for i in range(count))
    data = [(1j*math.tau*f*t, s) for f, s in subset]
    left, right = data[::2], data[1::2]
    rows = []
    for p, y in left:
        for i in range(n):
            even, odd = [], []
            for q, z in right:
                for j in range(i*n, (i+1)*n):
                    x = (y[j]-z[j])/(p-q)
                    w = (y[j].conjugate()-z[j])/(-p-q)
                    even.append((x+w)/2)
                    odd.append((x-w)/2j)
            rows.extend((_components(even), _components(odd)))
    outputs = [_components(v for _, z in right for v in z[i*n:(i+1)*n])
               for i in range(n)]
    damping = 0.
    try:
        states = _basis(rows.copy())
    except ValueError:
        if not fallback_damping:
            raise
        damping = fallback_damping
        # A distributed response generally has no finite exact rank.
        # Include S itself in the basis. This favors a strictly proper
        # continuation instead of extrapolating a large direct term.
        qr = _factor(outputs)
        residuals = [_project(row, qr)[0] for row in rows]
        states = [q for q, _ in qr] + _basis(residuals, compressed_limit=80-n)
    k = len(states)
    # Solve [qX; S] = [A B; C D] [X; I] in the original port order.
    inputs = [_components(float(i == j) for _ in right for j in range(n))
              for i in range(n)]
    fq = [q.imag for q, _ in right for _ in range(n)]
    targets = [_components(complex(-v*f, u*f)
                           for u, v, f in zip(x[::2], x[1::2], fq)) for x in states]
    if damping:
        # If qX=AX+B and S=CX+D, fitting against (1-e q)X in place
        # of X gives the realization of S(q/(1+e q)). The argument
        # has a small positive real part on the nonzero imaginary axis
        # and preserves DC. Still certify the rounded realization.
        states = [[x-damping*y for x, y in zip(row, target)]
                  for row, target in zip(states, targets)]
    qr = _factor(states+inputs)
    targets.extend(outputs)
    coefficients = [tuple(_solve(qr, y)) for y in targets]
    model = Realization(t, tuple(row[:k] for row in coefficients[:k]),
                        tuple(row[k:] for row in coefficients[:k]),
                        tuple(row[:k] for row in coefficients[k:]),
                        tuple(v for row in coefficients[k:] for v in row[k:]), damping)
    if dc is not None:
        dynamic = replace(model, direct=(0.,)*(n*n)).response(0.)
        model = replace(model, direct=tuple(x-y.real for x, y in zip(dc, dynamic)))
    return model
