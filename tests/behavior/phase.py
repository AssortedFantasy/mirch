"""A phase detector can hit a rail with a smooth voltage but a sharp slope."""

import math


def phase_detector(solve):
    for smooth in (False, True):
        tuning = ".6+.6*tanh((v(c)-.6)/.4)" if smooth else "limit(v(c),0,1.2)"
        detect = ".5+.5*tanh(10*({}-.5))" if smooth else "limit({},0,1)"
        result = solve(f"""Vref r 0 pulse(0 1 0 1n 1n 48n 100n)
Bu up 0 V={detect.format('v(r)-v(clk)')}
Bd down 0 V={detect.format('v(clk)-v(r)')}
Bpump 0 c I=100u*v(up,down)
Bosc clk 0 V=.5+.5*tanh(20*sin(2*pi*idt(6Meg+10Meg*({tuning}))))
R1 c b 2k
C1 c 0 5p
C2 b 0 50p
R2 c 0 100Meg
.ic v(c)=.2 v(b)=.2
.tran to=500n maxstep=2n method=sdirk2 maxsteps=25000 rtol=1e-5 atol=1e-8
.measure final v(c) at=500n
""")
        # Eliminate every algebraic signal. For the hard detector the
        # difference of the two clipped pulses is just ref - clock.
        # Integrate filter KCL and cycles in ns with independent RK4.
        def rate(t, c, b, cycles):
            u = t % 100
            ref = max(0, min(u, 1, 50-u))
            x = ref - (.5+.5*math.tanh(20*math.sin(math.tau*cycles)))
            if smooth:
                x = .5*(math.tanh(10*(x-.5)) + math.tanh(10*(x+.5)))
                tuning = .6+.6*math.tanh((c-.6)/.4)
            else:
                tuning = max(0, min(c, 1.2))
            return .02*x-.1*(c-b)-2e-6*c, .01*(c-b), .006+.01*tuning

        h = .02
        state = (.2, .2, 0.)
        for step in range(25000):
            t = step*h
            a = rate(t, *state)
            b = rate(t+h/2, *(x+h*y/2 for x, y in zip(state, a)))
            c = rate(t+h/2, *(x+h*y/2 for x, y in zip(state, b)))
            d = rate(t+h, *(x+h*y for x, y in zip(state, c)))
            state = tuple(x+h*(u+2*v+2*w+z)/6 for x, u, v, w, z in zip(state, a, b, c, d))
        assert abs(result["final"]-state[0]) < 1e-6, (smooth, result, state)

    # A tiny regenerative seed must grow even when the integral is the
    # only storage. One large implicit step would instead damp it.
    result = solve("""B1 output 0 V={idt(1Meg*v(output),1n)}
.tran to=20u maxstep=20u method=sdirk2 rtol=1e-5
.measure grown v(output) at=20u
.measure edge v(output) rise=1 level=.1
""")
    assert abs(result["grown"]-1e-9*math.exp(20)) < 1e-4, result
    assert abs(result["edge"]-1e-6*math.log(1e8)) < 2e-10, result
