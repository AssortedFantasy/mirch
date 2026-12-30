"""Independent ideal-switch oracles for Quetta v2 cases 04 and 05.

Run uv run --no-project --offline --with mpmath tests/quetta/switched.py
Times below are integer ns, conductances S. Each 20 ns ramp crosses the
0.55 V rising threshold at +11 ns and 0.45 V falling at width + 31 ns.
The first pulse on each gate starts at the specified delay. At a switch
edge the capacitor voltages and inductor currents are continuous. Node
voltages can jump by hundreds of kV when a 1 MΩ off resistance carries
the inductor current. These are predictions for the specified models.
"""

from functools import cache

import mpmath as mp

mp.mp.dps = 60
bleed = mp.mpf("1e-7")
off = mp.mpf("1e-6")


def intervals(period, pulses, cut):
    edges = {0, cut, 60000}
    for delay, width in pulses:
        for t in range(delay, 60000, period):
            edges.update(x for x in (t+11, t+width+31) if x < 60000)
    times = sorted(edges)
    for a, b in zip(times, times[1:]):
        yield a, b, tuple(10 if a >= d and 11 <= (a-d) % period < w+31 else off
                          for d, w in pulses)


@cache
def buck_mode(g):
    # KCL at n1, sw, n2 and the flying capacitor voltage constraint.
    # Unknowns n1, sw, n2, i_fly are affine in v_fly, i_L, v_out.
    g1, g2, g3, g4 = g
    m = mp.matrix([[g1+g2+bleed, -g2, 0, 1],
                   [-g2, g2+g3, -g3, 0],
                   [0, -g3, g3+g4+bleed, -1],
                   [1, 0, -1, 0]])
    nodes = m**-1 * mp.matrix([[0, 0, 0, 48*g1], [0, -1, 0, 0],
                               [0, 0, 0, 0], [1, 0, 0, 0]])
    # x' = A x + b. Time in ns gives C_f = 4700, L = 33000, C_o = 22000.
    rhs = mp.matrix(3, 4)
    rhs[0, :] = nodes[3, :]/4700
    rhs[1, :] = (nodes[1, :]-mp.matrix([[0, 0, 1, 0]]))/33000
    rhs[2, :] = mp.matrix([[0, 5, -1, 0]])/110000
    a = rhs[:, :3]
    rest = mp.lu_solve(a, -rhs[:, 3])
    # One real pole and either two more real poles or a conjugate pair.
    poles, basis = mp.eig(a)
    poles = [mp.chop(p, mp.mpf("1e-30")) for p in poles]
    slow = max((i for i in range(3) if not mp.im(poles[i])), key=lambda i: poles[i])
    return nodes, rest, poles, slow, basis, basis**-1


def peak(poles, slow, coeff, offset, dt):
    # y(t) = offset + sum c_k exp(p_k t). Divide y' by the positive
    # exponential of one real pole. The derivative of this new function
    # has only two terms, with at most one zero here. Even for conjugate
    # exponents the phase difference spans less than pi on each interval,
    # so the principal logarithm suffices to locate the split.
    j, k = [i for i in range(3) if i != slow]
    p = poles[slow]
    r, s = poles[j]-p, poles[k]-p
    assert abs(mp.im(r-s))*dt < mp.pi
    a, b, c = (coeff[i]*poles[i] for i in (slow, j, k))

    def scaled_slope(t):
        return mp.re(a + b*mp.exp(r*t) + c*mp.exp(s*t))

    cuts = [0, dt]
    if b and c:
        split = mp.re(mp.log(-c*s/(b*r))/(r-s))
        if 0 < split < dt:
            cuts.insert(1, split)
    candidates = cuts.copy()
    for lo, hi in zip(cuts, cuts[1:]):
        left = scaled_slope(lo)
        if left*scaled_slope(hi) < 0:
            for _ in range(100):
                mid = (lo+hi)/mp.mpf(2)
                if left*scaled_slope(mid) > 0:
                    lo = mid
                else:
                    hi = mid
            candidates.append(mid)

    def value(t):
        return mp.re(offset + sum(c*mp.exp(p*t) for c, p in zip(coeff, poles)))

    return max(((value(t), t) for t in candidates), key=lambda pair: abs(pair[0]))


def buck():
    pulses = [(0, 1500), (2500, 1500), (4100, 3300), (1600, 3300)]
    x = buck_mode((off,)*4)[1]  # stationary DC with all gates low
    peaks = {}
    for start, end, g in intervals(5000, pulses, 58000):
        nodes, rest, poles, slow, basis, inverse = buck_mode(g)
        # Exact modal propagation x(t) = rest + V exp(D t) V^-1 (x0-rest).
        coeff = basis * mp.diag(inverse*(x-rest))
        sw = nodes[1, :3]
        for name, c, z in (("V(sw)", sw*coeff, (sw*rest)[0]+nodes[1, 3]),
                           ("V(out)", coeff[2, :], rest[2])):
            v, t = peak(poles, slow, c, z, end-start)
            if name not in peaks or abs(v) > abs(peaks[name][0]):
                peaks[name] = v, t+start
        x = rest + (coeff*mp.matrix([mp.exp(p*(end-start)) for p in poles])).apply(mp.re)
        if end == 58000:
            vo = x[2]
    return vo, peaks


@cache
def bridge_mode(g):
    # Eliminate each 24 V source with one supernode per bus. Each
    # bridge leg contributes g_hi*(v-b-24) + g_lo*(v-b) at its output.
    # Solve for b1n, b2n, a1, mid, a2 as constant + coefficient*i_load.
    g1, g2, g3, g4 = g
    m, rhs = mp.matrix(5), mp.matrix(5, 2)
    m[0, 0] = m[1, 1] = bleed
    for bus, p, high, low in ((0, 2, g1, g2), (0, 3, g2, g1),
                              (1, 3, g3, g4), (1, 4, g4, g3)):
        for row, sign in ((p, 1), (bus, -1)):
            m[row, p] += sign*(high+low)
            m[row, bus] -= sign*(high+low)
            rhs[row, 0] += sign*24*high
    rhs[2, 1] = -1
    rhs[4, 1] = 1
    z = m**-1 * rhs
    voltage, slope = z[2, :] - z[4, :]
    resistance = 10 - slope
    return z, voltage/resistance, resistance/200000


def bridge():
    pulses = [(delay, 4800) for delay in (0, 5000, 2500, 7500)]
    i = bridge_mode((off,)*4)[1]
    integral = 0
    peaks = {}
    for start, end, g in intervals(10000, pulses, 20000):
        z, steady, rate = bridge_mode(g)
        dt = end-start
        delta = i-steady
        # Integrate (steady + delta*exp(-rate*t))² exactly over dt.
        if start >= 20000:
            integral += (steady**2*dt - 2*steady*delta*mp.expm1(-rate*dt)/rate
                         - delta**2*mp.expm1(-2*rate*dt)/(2*rate))
        # The current is monotone in each fixed mode, so all affine
        # voltages peak at endpoints. Include both sides of each jump.
        for t in (start, end):
            if t > start:
                i = steady + delta*mp.exp(-rate*dt)
            _, _, a1, _, a2 = z*mp.matrix([1, i])
            for name, v in (("V(a1,a2)", a1-a2), ("V(a1)", a1), ("V(a2)", a2)):
                if name not in peaks or abs(v) > abs(peaks[name][0]):
                    peaks[name] = v, t
    return mp.sqrt(integral/40000), peaks


if __name__ == "__main__":
    for label, (value, peaks) in (("04 V(out) at 58 us [V]", buck()),
                                  ("05 RMS I(Lload) over 20–60 us [A]", bridge())):
        print(label, mp.nstr(value, 25))
        for name, (v, t) in peaks.items():
            print("  ", name, "at largest magnitude", mp.nstr(v, 19), "V at", mp.nstr(t, 19), "ns")
