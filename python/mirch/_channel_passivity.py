"""All-frequency coherent gain test for a common real denominator."""

from fractions import Fraction
from itertools import combinations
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
    # of 2^degree on both children, so no divisions or rounding are needed.
    left, right = [], []
    while vertices:
        shift = len(vertices) - 1
        left.append(tuple(x << shift for x in vertices[0]))
        right.append(tuple(x << shift for x in vertices[-1]))
        vertices = [tuple(x+y for x, y in zip(a, b))
                    for a, b in zip(vertices, vertices[1:])]
    return left, right[::-1]


def _deficit(denominator, numerator, weights, gain):
    # Test the power deficit gain² |d|² W - N* W N where S=N/d.
    # The nominal wave basis uses W=I. Voltage waves use the diagonal
    # conductance at each port, including the actual rounding of 1/Z.
    # All coefficients and weights are exact dyadic rationals.
    n = len(weights)
    degree = 2 * (len(denominator)-1)
    limit = Fraction(gain)**2
    coefficients = [[0]*(4*n*n) for _ in range(degree+1)]
    for a, left in enumerate(numerator):
        for b, right in enumerate(numerator):
            # conj((jx)^a) * (jx)^b = j^(b-a) x^(a+b)
            row = coefficients[a+b]
            phase = (b-a) % 4
            for i in range(n):
                diagonal = limit*weights[i]*denominator[a]*denominator[b]
                for j in range(n):
                    value = (diagonal if i == j else 0) - sum(
                        w*x*y for w, x, y in zip(weights, left[i::n], right[j::n]))
                    if phase >= 2:
                        value = -value
                    # Hermitian to symmetric real block form [A -B; B A].
                    if phase % 2:
                        row[i*2*n+j+n] -= value
                        row[(i+n)*2*n+j] += value
                    else:
                        row[i*2*n+j] += value
                        row[(i+n)*2*n+j+n] += value

    return coefficients


def _controls(coefficients):
    degree = len(coefficients) - 1
    # Map x=t/(1-t) to [0,1]. Clear the dyadic and binomial
    # denominators in the Bernstein controls Ck / choose(degree,k).
    scale = max(v.denominator for row in coefficients for v in row)
    binom = [math.comb(degree, k) for k in range(degree+1)]
    multiples = math.lcm(*binom)
    return [tuple(v.numerator*(scale // v.denominator)*(multiples // c)
                  for v in row) for c, row in zip(binom, coefficients)]


def certify(direct, low, band, damping):
    """Check a single resonant pair in power waves."""
    alpha = Fraction(damping)
    d = list(map(Fraction, direct))
    a = [x + Fraction(r) for x, r in zip(d, low)]
    b = [alpha*x + Fraction(r) for x, r in zip(d, band)]
    return _certify([1, alpha, 1], [a, b, d], [1]*math.isqrt(len(d)))


def _stable(denominator):
    # Routh criterion. For a strictly Hurwitz polynomial with positive
    # leading coefficient all first-column entries must be positive.
    top = denominator[::-2] + [0]
    bottom = denominator[-2::-2] + [0]
    for _ in range(len(denominator)-1):
        if bottom[0] <= 0:
            raise ValueError("Fitted denominator is unstable or marginal")
        ratio = top[0] / bottom[0]
        top, bottom = bottom, [x-ratio*y for x, y in zip(top[1:], bottom[1:])] + [0]


def certify_states(direct, gains, times, conductances):
    """Check the emitted derivative states using the stored voltage gains."""
    # Dimensionless frequency near the highest state corner. A power of
    # two keeps the coefficients dyadic and limits integer growth.
    scale = Fraction(2) ** -math.frexp(min(times))[1]
    denominator = [Fraction(1)]
    for t in times:
        denominator.append(denominator[-1] * Fraction(t) * scale)
    _stable(denominator)
    d = list(map(Fraction, direct))
    num = [[coef*(a+Fraction(b)) for a, b in zip(d, row)]
           for coef, row in zip(denominator, gains)]
    num.append([denominator[-1]*a for a in d])
    return _certify(denominator, num, list(map(Fraction, conductances)))


def _certify(denominator, numerator, weights):
    """Return a certified upper gain bound or refuse an inconclusive model."""
    gain = 1 + 1e-12
    coefficients = _deficit(denominator, numerator, weights, gain)
    if len(weights) <= 4:
        _check_minors(coefficients, len(weights))
    else:
        _check(coefficients, 2*len(weights))
    return gain


def _check_minors(coefficients, n):
    # A lossless excitation can rotate with frequency. Matrix subdivision
    # would then have to resolve its direction to near machine precision.
    # Instead apply Sylvester to the polynomial itself. In q = jx the
    # entries have real coefficients. Recover them from [A -B; B A],
    # dividing by j^k and clearing the common dyadic denominator.
    scale = max(v.denominator for row in coefficients for v in row)

    def entry(i, j):
        for k, row in enumerate(coefficients):
            v = row[(i + (k % 2)*n)*2*n+j]
            value = v.numerator * (scale // v.denominator)
            yield -value if k % 4 >= 2 else value

    # Expand the first r rows along the last row, sharing smaller minors
    # across column subsets. Limit this exponential method to small ports.
    minors = {(): [1]}
    for r in range(1, n+1):
        larger = {}
        for cols in combinations(range(n), r):
            det = [0]*(r*(len(coefficients)-1)+1)
            for j, col in enumerate(cols):
                sub = minors[cols[:j] + cols[j+1:]]
                for k, a in enumerate(entry(r-1, col)):
                    if not a:
                        continue
                    if (r-1+j) % 2:
                        a = -a
                    for h, b in enumerate(sub):
                        det[k+h] += a*b
            larger[cols] = det
        minors = larger
        # Every leading principal determinant is real on jx, hence even
        # in q. Substitute q² = -x² and certify on x² in [0, infinity].
        principal = minors[tuple(range(r))]
        assert not any(principal[1::2])
        _check([[-v if k % 2 else v] for k, v in enumerate(principal[::2])], 1)


def _check(coefficients, size):
    queue = [(_controls(coefficients), 0)]
    visits = 0
    while queue:
        controls, depth = queue.pop()
        visits += 1
        # Endpoints are actual values of the matrix polynomial. Interior
        # controls may be indefinite even for a passive model. A convex
        # combination of positive definite matrices remains positive.
        if not _positive(controls[0], size) or not _positive(controls[-1], size):
            raise ValueError("Cannot certify passivity of the rational channel, gain exceeds limit")
        if all(_positive(c, size) for c in controls[1:-1]):
            continue
        if depth == 64 or visits > 4096:
            raise ValueError("Cannot certify passivity within the subdivision budget")
        queue.extend((child, depth+1) for child in _halves(controls))
