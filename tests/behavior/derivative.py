"""Behavioral feedback can amplify a small error at an earlier turning point."""

import math


def derivative(solve):
    # Yocto 42. Integrating factor exp(u+.1t) with u = 5*Vin.
    # Midpoint quadrature avoids stepping through the unstable solution.
    def integrand(t):
        u = 10*math.sin(math.tau*t)
        du = 10*math.tau*math.cos(math.tau*t)
        return math.exp(u+.1*t)*(du+.1)*math.tanh(u)

    def exact(t):
        n = 8192
        total = math.fsum(integrand((i+.5)*t/n) for i in range(n))
        return total*(t/n)*math.exp(-10*math.sin(math.tau*t)-.1*t)

    deck = """Vin in 0 sin(0 2 1)
C1 m 0 1 ic=0
B1 0 m I={(5*ddt(v(in))+.1)*(tanh(5*v(in))-v(m))}
.tran to=1 init=given
.measure half v(m) at=.5
.measure peak v(m) at=.75
.measure final v(m) at=1
"""
    targets = dict(half=exact(.5), peak=exact(.75), final=exact(1))
    cosine = deck.replace("ddt(v(in))", "(4*pi*cos(2*pi*time))")
    for method in ("bdf", "trap"):
        option = f"tran.method={method}"
        for variant in (deck, cosine):
            got = solve(variant, option)
            for name, target in targets.items():
                assert math.isclose(got[name], target, rel_tol=6e-4), (option, got, targets)
        fine = solve(deck, option, "tran.rtol=1e-7", "tran.atol=1e-10")
        assert math.isclose(fine["final"], targets["final"], rel_tol=1e-5), (option, fine, targets)

    # Yocto 43. Let g = 5*V(x). KCL gives Vin = .3*g + .2*m.
    # With d = tanh(g)-m and m' = (g'+.1)*d the reduced equation is
    # (.3+.2*d)*g' = Vin'-.02*d. See README for the fold at 509.355 ms.
    loaded = """Vin in 0 sin(0 2 1)
R1 in x 1
Bload x 0 I={.5*v(x)+.2*v(m)}
C1 m 0 1 ic=0
B1 0 m I={(5*ddt(v(x))+.1)*(tanh(5*v(x))-v(m))}
.tran to=.5 init=given
.measure first v(m) at=.25
.measure last v(m) at=.5
"""

    def rate(t, g):
        m = 10*math.sin(math.tau*t)-1.5*g
        d = math.tanh(g)-m
        return (2*math.tau*math.cos(math.tau*t)-.02*d)/(.3+.2*d)

    g, h = 0., .00025
    for i in range(2000):
        t = i*h
        a = rate(t,g)
        b = rate(t+h/2,g+h*a/2)
        c = rate(t+h/2,g+h*b/2)
        d = rate(t+h,g+h*c)
        g += h*(a+2*b+2*c+d)/6
        if i == 999:
            first = 10-1.5*g
    for method in ("bdf", "trap", "sdirk2"):
        option = f"tran.method={method}"
        values = solve(loaded, option)
        assert abs(values["first"]-first) < 1e-6, (option, values)
        assert abs(values["last"]+1.5*g) < 4e-5, (option, values)
