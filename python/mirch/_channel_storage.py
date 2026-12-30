"""All-frequency gain certificate for a real state-space realization."""

from decimal import Decimal, localcontext
import operator

from ._channel_passivity import _positive


def _transpose(a):
    return list(zip(*a))


def _mul(a, b, *rest):
    columns = _transpose(b)
    result = [[sum(map(operator.mul, row, col)) for col in columns] for row in a]
    return _mul(result, *rest) if rest else result


def _add(a, b, scale=1):
    return [[x+scale*y for x, y in zip(row, other)] for row, other in zip(a, b)]


def _eye(n, scale=1):
    return [[scale if i == j else 0 for j in range(n)] for i in range(n)]


def _inverse(a):
    n = len(a)
    rows = [x+y for x, y in zip(a, _eye(n))]
    for i in range(n):
        k = max(range(i, n), key=lambda j: abs(rows[j][i]))
        rows[i], rows[k] = rows[k], rows[i]
        pivot = rows[i][i]
        rows[i] = [v/pivot for v in rows[i]]
        for j in range(n):
            if i != j:
                x = rows[j][i]
                rows[j] = [v-x*w for v, w in zip(rows[j], rows[i])]
    return [row[n:] for row in rows]


def _storage(a, b, c, d):
    # Find a trial storage matrix using the discrete bounded-real Riccati
    # equation. The bilinear map avoids inverting I-D'D, often singular
    # or nearly so for a lossless high frequency limit.
    a, b, c, d = ([[Decimal(v) for v in row] for row in m] for m in (a, b, c, d))
    eye = _eye(len(a))
    x = _inverse(_add(eye, a, -1))
    root = Decimal(2).sqrt()
    ad = _add([[2*v for v in row] for row in x], eye, -1)
    bd = [[root*v for v in row] for row in _mul(x, b)]
    cd = [[root*v for v in row] for row in _mul(c, x)]
    dd = _add(d, _mul(c, x, b))
    # A small state penalty and a tighter gain leave room for rounding.
    r = _inverse(_add(_eye(len(d), Decimal("1.000000000001")), _mul(_transpose(dd), dd), -1))
    l = _mul(_transpose(dd), cd)
    f = _add(ad, _mul(bd, r, l))
    g = _mul(bd, r, _transpose(bd))
    h = _add(_mul(_transpose(cd), cd), _mul(_transpose(l), r, l))
    h = _add(h, _eye(len(a), Decimal("1e-17")))
    # Double the finite horizon each iteration by composing the map
    # P -> H + F' P (I-GP)^-1 F with itself.
    for _ in range(40):
        inv = _inverse(_add(eye, _mul(g, h), -1))
        y = _mul(f, inv)
        ft = _transpose(f)
        h = _add(h, _mul(ft, h, inv, f))
        g = _add(g, _mul(y, g, ft))
        f = _mul(y, f)
        if max(abs(v) for row in f for v in row) < Decimal("1e-16"):
            return h
    raise ValueError("Cannot certify passivity within the storage iteration budget")


def _verify(a, b, c, d, storage, gain):
    # Independent exact test on the emitted binary64 coefficients.
    # V=x'Px, T dx/dt=A x+B u and y=C x+D u. Require P>0 and
    # gain^2 ||u||^2 - ||y||^2 - T dV/dt > 0 for all nonzero (x,u).
    # For u=0 this also proves strict stability.
    k, n = len(a), len(d)
    # Clear all dyadic denominators at once. Round only the candidate
    # P on this scale. The deficit below is then exact at scale².
    scale = max(1 << 112, gain.as_integer_ratio()[1],
                *(v.as_integer_ratio()[1] for m in (a, b, c, d) for row in m for v in row))

    def integer(v):
        num, den = v.as_integer_ratio()
        return num * (scale // den)

    p = [[int((storage[i][j]+storage[j][i])*scale/2) for j in range(k)] for i in range(k)]
    if not _positive(sum(p, []), k):
        return False
    ab = [[integer(v) for v in (*row, *other)] for row, other in zip(a, b)]
    cd = [[integer(v) for v in (*row, *other)] for row, other in zip(c, d)]
    m = _mul(p, ab) + [[0]*(k+n)]*n
    penalty = _add(_add(m, _transpose(m)), _mul(_transpose(cd), cd))
    bound = integer(gain)**2
    return _positive([(bound if i == j and i >= k else 0)-v
                      for i, row in enumerate(penalty) for j, v in enumerate(row)], k+n)


def certify(model):
    gain = 1+1e-12
    n = len(model.c)
    d = [model.direct[i:i+n] for i in range(0, n*n, n)]
    matrices = model.a, model.b, model.c, d
    with localcontext() as ctx:
        ctx.prec = 38
        storage = _storage(*matrices)
        if not _verify(*matrices, storage, gain):
            raise ValueError("Cannot certify passivity of the shared state realization")
    return gain
