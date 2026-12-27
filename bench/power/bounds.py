"""Enclose the impedance of the fitted network in examples/power/bypass.mi.

Use exact rational arithmetic in Mrad/s, nH, nF and mOhm. Each independent
branch has impedance R + jX. Sum admittances before taking the reciprocal.
"""
from fractions import Fraction as Q


def branch(r, x):
    """Bounds on real and imaginary parts of 1/(R + jX)."""
    far = max(abs(x[0]), abs(x[1]))
    near = max(x[0], -x[1], 0)
    # G increases as |X| falls. For fixed X its only turning point
    # at positive R is a maximum at R = |X|.
    g_min = min(a / (a*a + far*far) for a in r)
    g_max = max(a / (a*a + near*near) for a in (*r, near) if r[0] <= a <= r[1])
    # B is monotone in R at fixed X. For fixed R check both endpoints
    # and any extrema at X = ±R.
    b = [-v / (a*a + v*v) for a in r for v in (*x, -a, a) if x[0] <= v <= x[1]]
    return g_min, g_max, min(b), max(b)


def magnitude_squared(w, package, local, damping):
    """Enclose |Z|² for a box of angular frequencies and component values."""
    a, b = w
    loss = (Q(20), Q(20))
    # Each X increases with frequency, inductance and capacitance.
    feed = branch(loss, (a*package[0], b*package[1]))
    bulk = branch(loss, (a-10**6/(a*47), b-10**6/(b*47)))
    x = (a/5-10**6/(a*local[0]), b/5-10**6/(b*local[1]))
    bypass = branch((10+damping[0], 10+damping[1]), x)
    g_min, g_max, b_min, b_max = map(sum, zip(feed, bulk, bypass))
    minimum = g_min**2 + max(b_min, -b_max, 0)**2
    maximum = g_max**2 + max(abs(b_min), abs(b_max))**2
    return 1/maximum, 1/minimum


# 2π × [10, 300] MHz lies in [62, 1885] Mrad/s. Enclose the endpoint
# separately because the tighter specification only applies at 300 MHz.
BAND = Q(62), Q(1885)
EDGE = Q(1884), Q(1885)
PACKAGE = Q("0.64"), Q("0.96")
LOCAL = Q("3.76"), Q("5.64")
PART = Q(209), Q(231)  # 220 mΩ ±5%


def cover(angular, limit):
    """Cover the whole 220 mΩ tolerance box or fail without a verdict."""
    pending = [(angular, PACKAGE, LOCAL, PART)]
    for _ in range(10000):
        if not pending:
            return
        box = pending.pop()
        lower, upper = magnitude_squared(*box)
        if upper <= limit**2:
            yield box
        elif lower > limit**2:
            raise ValueError(f"impedance exceeds {limit} mOhm in {box}")
        else:
            # Bisect the largest relative width. Never discard an overlap.
            i = max(range(4), key=lambda j: (box[j][1]-box[j][0])/sum(box[j]))
            left, right = box[i]
            mid = (left+right)/2
            for half in ((left, mid), (mid, right)):
                pending.append((*box[:i], half, *box[i+1:]))
    raise ValueError(f"unresolved impedance bound near {box}")


def counterexample(part):
    """Give an allowed combination that excludes this alternative."""
    high = part >= 270
    local = LOCAL[int(high)]
    damping = part * (Q("1.05") if high else Q("0.95"))
    angular = EDGE if high else (Q(622), Q(623))  # encloses 2π × 99 MHz
    limit = 300 if high else 500
    z2, _ = magnitude_squared(angular, (PACKAGE[1],)*2, (local,)*2, (damping,)*2)
    if z2 <= limit**2:
        raise ValueError(f"no violation certified for {part} mOhm")
    return 300 if high else 99, PACKAGE[1], local, damping
