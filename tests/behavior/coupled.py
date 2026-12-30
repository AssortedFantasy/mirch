"""Coupled static laws. Check the physical root and the Jacobian there."""

import math


def coupled(solve):
    # Voltage drive x, current drive y. In magnitudes each law is
    # a*sqrt(max(other,f)). Monotonicity forces x=y. The clamped and
    # active roots exchange validity at a²=f, even far below 1 pV.
    for gain, floor in ((.3, 1e-6), (.3, 1e-24), (3e-8, 1e-24), (1e-3, 1e-4)):
        deck = f"""B1 x 0 V={{{gain}*sqrt(max(-v(y),{floor}))+v(in)}}
B2 y 0 I={{1m*{gain}*sqrt(max(v(x),{floor}))}}
Ry y 0 1k
Vin in 0 0 ac 1
"""
        expected = gain*max(gain, math.sqrt(floor))
        op = solve(deck + ".op\n.measure x v(x)\n.measure y v(y)")
        assert math.isclose(op["x"], expected, rel_tol=1e-9), op
        assert math.isclose(op["y"], -expected, rel_tol=1e-9), op
        # Active branch dx = 1 - dy/2, dy = -dx/2. The clamped
        # branch transmits no change through either square root.
        ac = solve(deck + ".ac freq=1k\n.measure x v(x) real\n.measure y v(y) real")
        dx, dy = (4/3, -2/3) if gain*gain > floor else (1, 0)
        assert math.isclose(ac["x"], dx, rel_tol=1e-9), ac
        assert math.isclose(ac["y"], dy, rel_tol=1e-9, abs_tol=1e-14), ac

    # Three unequal scales and a passive divider. Normalize x, y, z by
    # their predicted values. In log space the map contracts by at
    # least a factor two and fixes the origin, including with clamps.
    ring = solve("""B1 x 0 V={.2*pwr(max(v(z)/.1,1e-6),1/3)}
B2 0 y I={.4m*sqrt(max(v(x)/.2,1e-6))}
Ry y 0 1k
B3 raw 0 V={.3*sqrt(max(v(y)/.4,1e-6))}
Rtop raw z 2k
Rbot z 0 1k
.op
.measure x v(x)
.measure y v(y)
.measure z v(z)
.measure current i(B3)
""")
    for key, expected in zip(("x", "y", "z", "current"), (.2, .4, .1, -1e-4)):
        assert math.isclose(ring[key], expected, rel_tol=1e-9), ring

    # Each quadratic exceeds the other coordinate. The two sign
    # conditions require equal and opposite polarities simultaneously.
    for laws in (("v(y)*v(y)+2", "v(x)*v(x)+2"),
                 ("1e-15*if(v(y)>0,1,-1)", "1e-15*if(v(x)>0,-1,1)")):
        solve(f"""B1 x 0 V={{{laws[0]}}}
B2 y 0 V={{{laws[1]}}}
.op
.measure x v(x)
""", error="E_CONVERGENCE")

    # The symmetric pair has three roots. Preserve the sign chosen by
    # a nodeset and require both outputs to satisfy the original laws.
    for hint in (-1, 0, 1):
        latch = solve(f"""B1 0 x I={{1m*tanh(2*v(y))}}
B2 0 y I={{1m*tanh(2*v(x))}}
Rx x 0 1k
Ry y 0 1k
.nodeset v(x)={hint} v(y)={hint}
.op
.measure x v(x)
.measure y v(y)
""")
        x, y = latch["x"], latch["y"]
        if hint:
            assert hint*x > .9 and hint*y > .9, latch
        else:
            assert x == y == 0, latch
        assert abs(x-math.tanh(2*y)) < 1e-11 and abs(y-math.tanh(2*x)) < 1e-11, latch
