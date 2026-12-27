"""Propose a voltage box and independently check all its boundary faces."""
from collections import defaultdict
from fractions import Fraction as Q


def invariant(net):
    box = net.fixed | net.initial
    incident = defaultdict(list)
    for edge in net.edges:
        if edge.a != edge.b:
            incident[edge.a].append((edge.b,edge))
            incident[edge.b].append((edge.a,edge))

    # Lower bound on inward independent current at each lower and upper face.
    source = defaultdict(lambda: [Q(0),Q(0)])
    for p,q,lo,hi in net.injections:
        if p != q:
            source[p][0] -= hi
            source[p][1] += lo
            source[q][0] += lo
            source[q][1] -= hi

    def margin(p, side, x):
        saved = box[p]
        box[p] = (x,x)
        inward = source[p][side]
        for q,e in incident[p]:
            a,b = (p,q) if side else (q,p)
            inward += e.current(a,b,box,lower=True) - e.current(b,a,box)
        box[p] = saved
        return inward

    # Search only. Bisection is useful when a clamped terminal admits a
    # monotone current law. Self-gating and feedback can break monotonicity.
    # No conclusion depends on finding an optimal or even consistent fixed
    # point here. Skip a candidate if any final face check fails.
    slack = (net.top-net.floor) / (1 << 20)
    for _ in range(24):
        changed = False
        for p in net.cap:
            for j,limit in enumerate((net.floor,net.top)):
                if margin(p,j,box[p][j]) >= 0:
                    continue
                if margin(p,j,limit) < 0:
                    return None
                good, bad = limit, box[p][j]
                for _ in range(24):
                    candidate = (good+bad)/2
                    if margin(p,j,candidate) >= 0:
                        good = candidate
                    else:
                        bad = candidate
                lo, hi = box[p]
                box[p] = (lo,min(limit,good+slack)) if j else (max(limit,good-slack),hi)
                changed = True
        if not changed:
            break

    # This is the certificate. At both faces of every storage coordinate,
    # the worst net current points into the box for all other voltages and
    # all corners in the supplied uncertainty set. Positive C cannot change
    # its sign, and the state starts inside.
    for p,(l0,h0) in net.initial.items():
        lo,hi = box[p]
        if not (lo <= l0 <= h0 <= hi):
            return None
        if margin(p,0,lo) < 0 or margin(p,1,hi) < 0:
            return None
    return box
