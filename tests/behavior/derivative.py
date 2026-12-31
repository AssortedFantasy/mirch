"""Behavioral feedback can amplify a small error at an earlier turning point."""

import math


def derivative(solve):
    # Differentiate a 1 V/us ramp through a continuous kink. Its slope
    # jumps, and the integral must recover the change of the argument.
    for law, before, after in [
            ("abs(v(in))", -1, 1), ("min(v(in),0)", 1, 0),
            ("max(0,v(in))", 0, 1), ("uramp(v(in))", 0, 1),
            ("limit(v(in),2,0)", 0, 1), ("clamp(v(in),-2,0)", 1, 0)]:
        for driver in ("B1 out 0 V", "B1 0 out I", "E1 out 0 VALUE", "G1 0 out VALUE"):
            got = solve(f"""V1 in 0 PWL(0 -1 2u 1)
{driver}={{1u*ddt({law})}}
R1 out 0 1
.tran to=2u maxstep=130n
.measure before v(out) at=.9u
.measure after v(out) at=1.1u
.measure area v(out) integral
""")
            assert abs(got["before"]-before) < 1e-10, (driver, law, got)
            assert abs(got["after"]-after) < 1e-10, (driver, law, got)
            assert abs(got["area"]-1e-6*(before+after)) < 1e-15, (driver, law, got)

    # A sine changes direction at the second crossing. Offsetting it
    # by 2 V keeps the derivative on the original branch.
    for offset in (0, 2):
        got = solve(f"""V1 in 0 SIN({offset} 1 1k)
B1 out 0 V=ddt(abs(v(in)))
.tran 1u 1m
.measure before v(out) at=.49m
.measure after v(out) at=.51m
""")
        rate = 1e3*math.tau*math.cos(.49*math.tau)
        assert math.isclose(got["before"], rate, rel_tol=1e-5), got
        assert math.isclose(got["after"], rate if offset else -rate, rel_tol=1e-5), got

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

    # A unity copy can reverse either pair or ride on a moving reference.
    # Shift tanh off center so using the wrong argument in its even
    # derivative is visible independently of the sign of the rate.
    for copy, voltage, sign in [
            ("Ecopy tap 0 x 0 1", "v(tap)", 1),
            ("Ecopy tap 0 0 x 1", "v(tap)", -1),
            ("Ecopy ref tap x 0 1", "v(tap,ref)", -1),
            ("Ecopy tap ref x 0 -1", "v(tap,ref)", -1),
            ("Ecopy tap ref x 0 -1\nBswap 0 inv v=v(tap,ref)", "v(inv)", 1)]:
        got = solve(f"""Vin in 0 pulse(0 5 0 10n 10n 500n 1u)
Vref ref 0 pwl(0 3 500n 7)
Bx x 0 v=idt(1Meg*v(in))
{copy}
By y 0 v=tanh(.25+{voltage})
Bw w 0 v=ddt(v(y))
Bz z 0 v=if(ddt(v(y)) < -1Meg,1,0)
.tran to=400n rtol=1e-6 atol=1e-9
.measure rate v(w) at=100n
.measure early v(z) at=50n
.measure late v(z) at=400n
""")
        # The ramp supplies the same area as 5 ns of the plateau.
        target = sign*5e6/math.cosh(.25+sign*.475)**2
        assert math.isclose(got["rate"], target, rel_tol=2e-6), (copy, got, target)
        assert got["early"] == int(sign < 0) and got["late"] == 0, (copy, got)
