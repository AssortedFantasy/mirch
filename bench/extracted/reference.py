"""Independent axial recurrence, Laplace inversion and time search for the array."""

import cmath
import math


def invert(m, n, ratio, A, degree, edit, element, stagger):
    # Same transverse eigenfunctions as the implementation. For each of these
    # solve the longitudinal KCL recurrence directly in s, without axial modes.
    lanes = []
    for k in range(m):
        angle = math.pi*k/(2*m)
        w = math.cos(angle)*(2 if k else 1)/m
        lanes.append((1e-6*(1+4*ratio*math.sin(angle)**2)/n**2,
                      w*math.cos(angle), w*math.cos(3*angle), 4*math.sin(angle)**2))

    # Bromwich contour summed by trapezoids at spacing pi/t with an Euler
    # average of the final partial sums. Only the real part is needed.
    nodes = []
    for k in range(2*degree+1):
        w = .5 if k == 0 else 1
        if k > degree:
            w = sum(math.comb(degree, i) for i in range(k-degree, degree+1))/2**degree
        nodes.append((complex(A/2, math.pi*k), (-1)**k*w*math.exp(A/2)))

    def response(t, lane, charge, source=0):
        if t<=0:
            return 0.
        terms = []
        for z, w in nodes:
            s = z/t
            total = 0j
            jump = feedback = correction = 0j
            for tau, a, b, diff in lanes:
                # r+r^-1 = 2+s*tau. v(0)=1 and v(n+1)=v(n) in transfer units.
                g = 2*cmath.asinh(cmath.sqrt(s*tau)/2)
                r = cmath.exp(-g)
                rn = cmath.exp(-n*g)
                w0 = b if lane else a
                excite = 1-diff if source else 1.
                den = 1+r*rn*rn
                first = (r+rn*rn)/den
                far = rn*(1+r)/den
                if charge:
                    total += excite*w0*(r-1)*(1-rn*rn)/den
                else:
                    total += excite*w0*far
                if edit != 1:
                    # A change at depth 1 updates the resolvent by rank
                    # one. For a mutual C use 1-cos(3 angle)/cos(angle)
                    # for the differential injection, otherwise a single
                    # injection at the first tap of the driven wire.
                    if element != "coupling":
                        diff = 1
                    jump += excite*a*diff*first
                    feedback += a*diff*diff*first
                    correction += w0*diff*(first if charge else far)
            if edit != 1:
                if element == "series":
                    # Both the first diagonal and its RHS change.
                    y = 1/edit-1
                    jump -= int(source==0)
                else:
                    y = s*1e-6*(edit-1)/n**2
                    if element == "coupling":
                        y *= ratio
                total -= y*jump*correction/(1+y*feedback)
            if charge:
                total *= n/(1000*s)
                if element == "series" and lane == 0:
                    total /= edit
            if stagger:
                total /= s
            terms.append(w*(total/z).real)
        return math.fsum(terms)

    def value(t,lane,charge=False):
        if not stagger:
            return response(t,lane,charge)
        # A finite ramp is a box average of the step response. Integrate
        # via one extra 1/s, then difference at the source endpoints.
        def ramp(start,width,source):
            x=response(t-start,lane,charge,source)
            y=response(t-start-width,lane,charge,source)
            return (x-y)/width
        initial = int(lane==1 and not charge)
        return initial + ramp(0,250e-9,0)-ramp(600e-9,200e-9,1)

    # Bracket the first rise and the largest positive peak independently.
    times = [5e-6*i/40 for i in range(1, 41)]
    first = next(i for i,t in enumerate(times) if value(t, 0) > .5)
    lo, hi = times[first-1:first+1]
    for _ in range(27):
        mid = (lo+hi)/2
        if value(mid, 0) > .5:
            hi = mid
        else:
            lo = mid
    edge = (lo+hi)/2
    samples = [value(t, 1) for t in times]
    peak = samples.index(max(samples))
    lo, _, hi = times[peak-1:peak+2]
    for _ in range(25):
        a, b = (2*lo+hi)/3, (lo+2*hi)/3
        if value(a, 1) < value(b, 1):
            lo = a
        else:
            hi = b
    return dict(edge=edge, peak=value((lo+hi)/2, 1), va=value(1e-6, 0), vb=value(1e-6, 1),
                qa=value(5e-6, 0, True), qb=value(5e-6, 1, True))


LIMITS = dict(edge=1e-9, peak=1e-3, va=1e-3, vb=1e-3, qa=1e-12, qb=1e-12)


def reference(m, n, ratio, edit=1., element="coupling", stagger=False):
    coarse = invert(m, n, ratio, 21, 22, edit, element, stagger)
    fine = invert(m, n, ratio, 25, 28, edit, element, stagger)
    for key, limit in LIMITS.items():
        if not abs(coarse[key]-fine[key]) < 1e-3*limit:
            raise ValueError(f"unsettled reference {key} {coarse[key]} vs {fine[key]}")
    return dict(fine=fine, coarse=coarse)
