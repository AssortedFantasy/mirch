"""Independent references for periodic echoes and dispersive lines."""

import cmath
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


def skin_line():
    """Eight cells from the Zepto split-line case, with R||L skin branches."""
    terms = (
        (.13698297618717295, 1.0900758889813983e-9),
        (.018987948427550014, 5.1014362725418066e-11),
        (.13893499999789571, 1.260231625541829e-10),
        (.19868974412290377, 6.084689839698959e-11),
        (.3708953516531371, 3.834764265897624e-11),
        (.6093192546813656, 2.1269460287977305e-11),
        (.6568094295233506, 7.740610827605551e-12),
        (5.553263828406666, 2.2095734714608598e-11),
    )
    z0, dc, leak = 49.99999999999999, .2500026041748048, 8000.041666623266
    lines = ["V1 src 0 pwl(0 0 50p 0 100p 2 3n 2)", "Rs src a 50"]
    node = "a"
    for i in range(8):
        lines.extend([f"T{i} {node} 0 a{i} 0 z0={z0} td={62.5 if i else 31.25}p",
                      f"Ra{i} a{i} 0 {leak}", f"Rdc{i} a{i} r{i} {dc}"])
        node = f"r{i}"
        for k, (r, l) in enumerate(terms):
            branch = f"{i}_{k} {node} b{i}_{k}"
            lines.extend([f"Rb{branch} {r}", f"Lb{branch} {l}"])
            node = f"b{i}_{k}"
        lines.append(f"Rend{i} {node} 0 {leak}")
    lines.extend([f"Tend {node} 0 b 0 z0={z0} td=31.25p", "Rl b 0 50",
                  ".tran to=2.1n maxstep=5p rtol=1e-6",
                  ".measure before v(b) at=540p", ".measure late v(b) at=1.5n"])

    # Independent Laplace inversion. The cell is a symmetric pi section
    # between two 31.25 ps flights. Form its ABCD matrix in units of Z0,
    # then square three times. Time is in ns, hence L in nH.
    def voltage(s):
        z = (dc + sum(r*s*l*1e9/(r+s*l*1e9) for r, l in terms))/z0
        y = z0/leak
        c, d = cmath.cosh(s*.03125), cmath.sinh(s*.03125)
        a, b, g = 1+z*y, z, y*(2+z*y)
        a, b, g = (a*(c*c+d*d)+(b+g)*c*d, 2*a*c*d+b*c*c+g*d*d,
                   2*a*c*d+g*c*c+b*d*d)
        for _ in range(3):
            a, b, g = a*a+b*g, 2*a*b, 2*a*g
        drive = 2*(cmath.exp(-s*.05)-cmath.exp(-s*.1))/(.05*s*s)
        return drive/(2*a+b*z0/50+g*50/z0)

    # Fourier series of the exponentially weighted response, period
    # 8 ns. Each later image is suppressed by exp(-24). Check cutoff
    # sensitivity separately from the transient tolerance.
    def harmonic(k):
        s = (24+2j*math.pi*k)/8
        return (voltage(s)*cmath.exp(1.5*s)).real/8

    coarse = harmonic(0)+2*math.fsum(harmonic(k) for k in range(1, 65537))
    fine = coarse+2*math.fsum(harmonic(k) for k in range(65537, 131073))
    if abs(fine-coarse) > 1e-7:
        raise ValueError(f"Skin-line inversion changed from {coarse} V to {fine} V")
    return "\n".join(lines)+"\n", fine
