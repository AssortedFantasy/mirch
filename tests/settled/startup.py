"""Independent last overshoot of the RC circuit in startup.cir."""
from decimal import Decimal, localcontext


def ready():
    # Match the input representation, then use the analytical solution of
    # tau*x' + x = u for ramp segments. All times are in seconds.
    with localcontext() as ctx:
        ctx.prec = 65
        d = Decimal.from_float
        high, initial = d(.51), d(.8)
        tau = d(.001)*d(1e3)
        period, rise, width, fall = map(d, (1e-8, 1e-9, 4e-9, 1e-9))
        rest = period - (rise+width+fall)
        phases = [(rise, 0, 1/rise), (width, 1, 0), (fall, 1, -1/fall), (rest, 0, 0)]

        def voltage(x, t):
            for length, v, slope in phases:
                h = min(length, t)
                x = v + slope*(h-tau) + (x-v+slope*tau)*(-h/tau).exp()
                if t <= length:
                    return x
                t -= length
            raise AssertionError("time beyond one cycle")

        # Each cycle multiplies the excess above the periodic orbit by
        # exp(-period/tau). The orbit stays above .49 V since its mean is
        # the mean drive and its swing is bounded by period/tau.
        equilibrium = voltage(0, period)/(1-(-period/tau).exp())
        assert (width+(rise+fall)/2)/period - period/tau > d(.49)
        assert initial > equilibrium
        # While u > high the output cannot cross *down* through high.
        # Once u < high it cannot cross up. Check the falling input at
        # u = high to identify the last cycle with an over-limit peak.
        phase = rise + width + fall*(1-high)
        excess = (initial-equilibrium)*(-phase/tau).exp()
        margin = high-voltage(equilibrium, phase)
        k = int((excess/margin).ln()*tau/period)
        start = equilibrium+(initial-equilibrium)*(-k*period/tau).exp()
        end = voltage(start, period)
        assert k == 340119749 and voltage(start, phase) > high > voltage(end, phase)
        assert end < high
        lo, hi = phase, period
        for _ in range(80):
            mid = (lo+hi)/2
            if voltage(start, mid) > high:
                lo = mid
            else:
                hi = mid
        return k*period+hi


if __name__ == "__main__":
    print(ready(), "s")
