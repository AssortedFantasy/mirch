"""Independent reference for the 873 ps launch in tests/line/billion.cir."""

from fractions import Fraction as Q
import math


def expected_detuned(count):
    if count < 100:
        raise ValueError("the 100-term reference needs at least 100 periods")
    # Independent direct sum of 100 shifted trapezoids in picoseconds.
    # The positive omitted tail is at most .5*4^-100 V. Each successive
    # cycle dominates the previous one. The last full period has the peak.
    td, period, stop = 873, 2000, count*2000+400
    expected = {}
    echoes = [(.375*.25**i, 500+td*(2*i+1)) for i in range(100)]

    def pulse(t):
        t %= period
        return max(0,min(t/100,1,(700-t)/100))

    def voltage(t):
        return math.fsum(a*pulse(t-s) for a,s in echoes)

    def area(t):
        cycles,t = divmod(t,period)
        rise = min(t,100)
        fall = min(max(t-600,0),100)
        return 600*cycles+rise**2/200+min(max(t-100,0),500)+fall*(1-fall/200)

    # On a sloped segment at 2 s, rounding the period to decimal ps
    # before multiplying by 10^9 changes the answer by 132 nV. Use the
    # exact rational values of the binary64 deck times for this check.
    def binary_pulse(i):
        t = (Q((stop-600)*1e-12) - Q(500e-12) - (2*i+1)*Q(873e-12)) % Q(2e-9)
        h = Q(100e-12)
        return max(0,min(1,t/h,(2*h+Q(500e-12)-t)/h))
    expected["last"] = math.fsum(a*binary_pulse(i) for i,(a,_) in enumerate(echoes))
    expected["peak"] = max(voltage(t+h) for _,t in echoes for h in (0,100,600,700))
    expected["area"] = 1e-12*math.fsum(a*area(stop-t) for a,t in echoes)
    near = math.fsum(.1875*.25**j*area(stop-500-(2*j+2)*td) for j in range(100))
    expected["charge"] = 1e-12*(near-.75*area(stop-500))/150
    # The leading term (.375 V) beats all other terms together (.125 V)
    # in both height and slope. There is one crossing on each main ramp.
    for name,offset in [("leading",0),("trailing",600)]:
        lo = 500+td+offset
        hi = lo+100
        for _ in range(60):
            mid = (lo+hi)/2
            if (voltage(mid) < .25) == (name == "leading"):
                lo = mid
            else:
                hi = mid
        expected[name] = ((count-1)*period+mid)*1e-12
    return expected
