"""Winding currents in SI units after closing a sinusoidal supply.

The real response starts at a crest. The imaginary response starts at
a rising zero. See README.md for the closing phase and ballast proofs.
"""
import cmath
import math

V = 12.0
W = math.tau * 50
N = .5                       # secondary turns / primary turns
LM = .098                    # incremental magnetizing inductance
P, S = .002, .0005           # leakage terms referred to each winding
KNEE = .080                  # primary-referred core linkage in V*s


def resistances(ballast, load):
    return .4 + ballast + .6, load + .15


def response(ballast, load, mu=LM, start=0., ip=0., isec=0.):
    """Solve a constant-slope segment. On restart use only the real part."""
    r, q = resistances(ballast, load)
    lp, ls, m = P + mu, S + N*N*mu, N*mu
    det = lp*ls - m*m
    c = r*ls + q*lp
    b = (c + math.sqrt(c*c - 4*det*r*q))/(2*det)
    a = r*q/(det*b)
    j = 1j*W
    src = V*cmath.exp(j*start)
    den = (r+j*lp)*(q+j*ls) - (j*m)**2
    u, v = src - r*ip, -q*isec

    # Match both the current and its right derivative at the start.
    def modes(ac, initial, slope):
        fast = (j*ac - slope - a*(initial-ac))/(b-a)
        return ac, initial-ac-fast, fast

    prim = modes(src*(q+j*ls)/den, ip, (ls*u-m*v)/det)
    sec = modes(-src*j*m/den, isec, (lp*v-m*u)/det)

    def at(t):
        h = t - start
        z, slow, fast = cmath.exp(j*h), math.exp(-a*h), math.exp(-b*h)
        return tuple(x*z + y*slow + w*fast for x, y, w in (prim, sec))

    # Absolute envelope of the change from zero-current core linkage.
    bound = mu*sum(abs(x + N*y) for x, y in zip(prim, sec))
    curvature = W*W*abs(prim[0]) + a*a*abs(prim[1]) + b*b*abs(prim[2])
    return at, bound, curvature


def extrema(at, curvature, crest):
    """Skip a time interval if linear interpolation excludes a new extremum."""
    def value(t):
        ip, _ = at(t)
        return ip.real if crest else ip.imag

    end = math.tau/W
    pending = [(0., end, value(0.), value(end))]
    low = high = 0.
    while pending:
        left, right, u, v = pending.pop()
        low, high = min(low, u, v), max(high, u, v)
        margin = curvature*(right-left)**2/8
        if min(u, v)-margin < low-1e-7 or max(u, v)+margin > high+1e-7:
            mid = (left+right)/2
            w = value(mid)
            pending.extend([(left, mid, u, w), (mid, right, w, v)])
    return low, high


def first_cycle(ballast, load):
    """Time and magnitude of the worst primary current over all closing phases."""
    at, bound, _ = response(ballast, load)
    lo, hi = math.pi/(2*W), math.pi/W
    for _ in range(55):
        t = (lo + hi)/2
        if at(t)[0].real > 0:
            lo = t
        else:
            hi = t
    return t, at(t)[0].imag, bound


def retained():
    """Current witness with the same incremental data at zero winding current."""
    at, bound, _ = response(1.1, 4)
    residual = .0555
    end = .0035
    target = 1.49
    r, _ = resistances(1.1, 4)
    if not (bound < KNEE and V*math.cos(W*end) > r*target):
        raise ValueError("the unmagnetized or the increasing-linkage bound failed")

    def linkage(t):
        ip, isec = at(t)
        return residual + LM*(ip + N*isec).real

    lo, hi = 0., end
    if not linkage(lo) < KNEE < linkage(hi):
        raise ValueError("missing knee bracket")
    for _ in range(55):
        t = (lo + hi)/2
        if linkage(t) < KNEE:
            lo = t
        else:
            hi = t
    ip, isec = at(hi)
    after, _, _ = response(1.1, 4, .001, hi, ip.real, isec.real)
    if not after(end)[0].real > target:
        raise ValueError("the low-inductance continuation missed the witness")
    return hi, target, end
