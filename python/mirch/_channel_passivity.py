"""All-frequency coherent gain test for a common real second-order denominator."""

from fractions import Fraction
import math


def _positive(matrix, size):
    """Exact Sylvester criterion by fraction-free symmetric elimination."""
    rows = [list(matrix[i:i+size]) for i in range(0, len(matrix), size)]
    previous = 1
    for k, row in enumerate(rows):
        pivot = row[k]
        if pivot <= 0:
            return False
        for i in range(k+1, size):
            for j in range(i, size):
                rows[i][j] = (pivot*rows[i][j] - row[i]*row[j]) // previous
        previous = pivot
    return True


def _halves(vertices):
    # De Casteljau subdivision at 1/2. Keep a common positive scale
    # of 16 on both children, so no divisions or rounding are needed.
    left, right = [], []
    while vertices:
        shift = len(vertices) - 1
        left.append(tuple(x << shift for x in vertices[0]))
        right.append(tuple(x << shift for x in vertices[-1]))
        vertices = [tuple(x+y for x, y in zip(a, b))
                    for a, b in zip(vertices, vertices[1:])]
    return left, right[::-1]


def _controls(direct, low, band, damping, gain):
    # S(jx) = N/d = (A+jxB-x²D)/(1+jx*damping-x²). Build the Hermitian
    # deficit gain² |d|² I - N* N as an equivalent real symmetric matrix.
    # Treat stored binary64 values as exact, including the gain threshold.
    n = math.isqrt(len(direct))
    alpha = Fraction(damping)
    d = list(map(Fraction, direct))
    a = [x + Fraction(r) for x, r in zip(d, low)]
    b = [alpha*x + Fraction(r) for x, r in zip(d, band)]
    limit = Fraction(gain)**2
    coefficients = [[0]*(4*n*n) for _ in range(5)]

    def dot(left, right):
        return sum(x*y for x, y in zip(left[i::n], right[j::n]))

    for i in range(n):
        for j in range(n):
            diagonal = limit if i == j else 0
            even = (diagonal - dot(a, a),
                    diagonal*(alpha**2 - 2) - dot(b, b) + dot(a, d) + dot(d, a),
                    diagonal - dot(d, d))
            odd = (dot(b, a) - dot(a, b), dot(d, b) - dot(b, d))
            for k, value in enumerate(even):
                coefficients[2*k][i*2*n+j] = coefficients[2*k][(i+n)*2*n+j+n] = value
            for k, value in enumerate(odd):
                coefficients[2*k+1][i*2*n+j+n] = -value
                coefficients[2*k+1][(i+n)*2*n+j] = value

    # Map x=t/(1-t) to [0,1]. Multiplying by (1-t)^4 gives Bernstein
    # control matrices Ck / choose(4,k). Clear all dyadic denominators.
    scale = max(v.denominator for row in coefficients for v in row)
    return [tuple(v.numerator*(scale // v.denominator)*(12 // math.comb(4, k))
                  for v in row) for k, row in enumerate(coefficients)]


def certify(direct, low, band, damping):
    """Return a certified upper gain bound or refuse an inconclusive model."""
    gain = 1 + 1e-12
    size = 2*math.isqrt(len(direct))
    queue = [(_controls(direct, low, band, damping, gain), 0)]
    visits = 0
    while queue:
        controls, depth = queue.pop()
        visits += 1
        # Endpoints are actual values of the matrix polynomial. Interior
        # controls may be indefinite even for a passive model. A convex
        # combination of positive definite matrices remains positive.
        if not _positive(controls[0], size) or not _positive(controls[-1], size):
            raise ValueError("Cannot certify passivity of the resonant channel, gain exceeds limit")
        if all(_positive(c, size) for c in controls[1:-1]):
            continue
        if depth == 64 or visits > 4096:
            raise ValueError("Cannot certify passivity within the resonant subdivision budget")
        queue.extend((child, depth+1) for child in _halves(controls))
    return gain
