"""Independent time-domain calculations for the interaction replays.

Time is in microseconds in the RK4 calculations and seconds in the bridge.
"""
import argparse
import math


def evolve(fn, state, t, stop, spacing):
    n = math.ceil((stop-t)/spacing)
    h = (stop-t)/n

    def add(x, scale):
        return tuple(s+scale*v for s, v in zip(state, x))

    for i in range(n):
        a = fn(t+i*h, state)
        b = fn(t+(i+.5)*h, add(a, h/2))
        c = fn(t+(i+.5)*h, add(b, h/2))
        d = fn(t+(i+1)*h, add(c, h))
        state = add([p+2*q+2*r+s for p,q,r,s in zip(a,b,c,d)], h/6)
    return state


def controller(h):
    # KCL on the two 1 nF nodes gives y' = x-y. Derive the error
    # directly, splitting the integration at each command slope change.
    t = r = 0.
    state = (0., 0., 0.)
    for end, target in [(1,0), (1.1,1), (2,1), (5,1), (41.1,1), (41.2,0), (45,0), (55,0)]:
        dr = (target-r)/(end-t)

        def rhs(s, state):
            x, y, z = state
            error = r+dr*(s-t)-y
            dy = x-y
            drive = min(2., max(-2., 5*error+z+dr-dy))
            return drive-2*x+y, dy, .2*error

        state = evolve(rhs, state, t, end, h)
        t, r = end, target
        print("PID", end, state[1])


def coil(h):
    def rhs(t, state):
        i, = state
        return ((math.sin(.2*math.pi*t)-10*i)/(20*(1+15*i*i)),)
    i, = evolve(rhs, (0.,), 0., 2., h)
    print("Coil", math.sin(.4*math.pi)-10*i)


def rectifier(h):
    # Diode-connected Level 1, zero body effect. The reverse channel
    # sees Vgs = 0. Integrate dV/dR beside the output voltage.
    def rhs(t, state):
        v, dv = state
        phase = .2*math.pi*t
        drop = 3.3*math.sin(phase)-v
        over = max(0., drop-.6)
        current = .1*over**2*(1+.01*drop)
        slope = .2*over*(1+.01*drop)+.001*over**2
        feed = 1e-6*3.3*.2*math.pi*math.cos(phase)
        return ((current-v/1000+feed)/.010001,
                (v/1e6-(slope+.001)*dv)/.010001)
    state = evolve(rhs, (0., 0.), 0., 30., h)
    print("Rectifier", state)
    print("After five more periods", evolve(rhs, state, 30., 80., h)[0])


def bridge(method, tolerance):
    from scipy.integrate import solve_ivp

    vt = 300.15*1.380649e-23/1.602176634e-19
    k = .998

    def diode(v, current):
        # Cjo / sqrt(1 - V/Vj) continued linearly beyond FC*Vj.
        cap = 20e-12 / math.sqrt(1-v) if v < .5 else 20e-12*math.sqrt(2)*(.5+v)
        return (current - 1e-11*math.expm1(v/vt))/cap

    def rhs(t, state):
        ip, secondary, blocking, out, high, low, rect = state
        # Eliminate the switch midpoint and invert the 2x2 winding matrix.
        sw = ((48+high-low)*20 + 48*top - ip)/(40+top+bottom)
        vp = sw - blocking
        vs = out + rect - .05*secondary
        return ((vp - 2*k*vs)/((1-k*k)*100e-6),
                (vs - .5*k*vp)/((1-k*k)*25e-6),
                ip/10e-6, (-secondary - .2*out)/22e-6,
                diode(high, (sw-48-high)*20), diode(low, (-sw-low)*20),
                diode(rect, -secondary))

    # With both switches open, the blocking capacitor charges to half
    # the bus. Restart the local time coordinate on each threshold.
    state = (0., 0., 24., 0., -24., -24., 0.)
    start = 10.4e-9
    on, off = 20., 1e-7
    for period in range(8):
        for edge, top, bottom in ((4.5304, on, off), (5.0104, off, off),
                                  (9.5304, off, on), (10.0104, off, off)):
            stop = min((period*10 + edge)*1e-6, 80e-6)
            step = solve_ivp(rhs, (0., stop-start), state, method=method,
                             dense_output=True, max_step=10e-9, rtol=tolerance, atol=tolerance*1e-3)
            if not step.success:
                raise RuntimeError(step.message)
            for t in (40e-9, 1e-6, 4e-6, 8e-6, 39e-6, 78e-6):
                if start < t <= stop:
                    print(method, t, step.sol(t-start)[3], flush=True)
            start, state = stop, step.y[:, -1]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bridge", choices=["Radau", "LSODA"], help="requires SciPy")
    parser.add_argument("--rtol", type=float, default=1e-7)
    args = parser.parse_args()
    if args.bridge:
        bridge(args.bridge, args.rtol)
    else:
        for h in (.001, .00025):
            controller(h)
            coil(h)
            rectifier(h)
