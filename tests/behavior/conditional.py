"""Transient adjoints through continuous and discontinuous behavioral tests."""

import json
import math
import subprocess


def conditional(binary):
    def gradient(deck, reject=False):
        result = subprocess.run([binary, "sensitivity", "-", "--wrt", "R1.r", "--json"],
                                input=deck, capture_output=True, text=True, timeout=10)
        row = json.loads(result.stdout)
        if reject:
            assert result.returncode and row["error"]["code"] == "E_SENSITIVITY", row
            assert "event-time" in row["error"]["message"] and "results" not in row, row
            return
        assert not result.returncode and row["status"] == "ok", row
        return row["results"]

    # At the third zero crossing the ideal voltage source fixes the
    # output independently of R1, including exactly at the corner.
    sample = gradient("""V1 in 0 sin(0 1 10k)
B1 out 0 V=if(v(in)>0, v(in), 0.1*v(in))
R1 out 0 1k
.tran to=200u
.measure vo v(out) at=150u
""")["vo"]
    assert abs(sample["value"]) < 1e-10 and sample["derivatives"]["R1.r"] == 0, sample

    # A moving crossing. With t in us, x = t-.75 V and
    # dx/dR1 = (2.5-2*t)/4000 V/ohm. The derivative of the output
    # integral needs no boundary term because both arms agree there.
    divider = """V1 in 0 pwl(0 -2 2u 2)
Vbias b 0 .5
R1 in x 1k
R2 x b 1k
Bout out 0 V={%s}
.tran to=2u maxstep=1n
.measure low v(out) at=.5u
.measure high v(out) at=1.5u
.measure area v(out) integral
"""
    kink = "if(v(x)>0,v(x),.1*v(x))"
    for expr, low_gain in [(kink, .1), ("0>=v(x) ? v(x)*.1 : v(x)", .1),
                           ("if(v(x)>0,v(x),-v(x))", -1),
                           ("if(v(x)>-.2,v(x),-.2)", 0),
                           ("if(v(x)>.1,v(x)-.1,.1*(v(x)-.1))", .1)]:
        row = gradient(divider % expr)
        for key, expected in [("low", low_gain*1.5/4000), ("high", -.5/4000)]:
            actual = row[key]["derivatives"]["R1.r"]
            assert math.isclose(actual, expected, abs_tol=1e-14), (expr, row)
        if expr == kink:
            actual = row["area"]["derivatives"]["R1.r"]
            assert math.isclose(actual, -4.53125e-11, rel_tol=.003), row

    # With equal resistors between -1 and +1 V, x stays at zero.
    # Preserve the active slope selected by strict and inclusive tests.
    tie = divider.replace("pwl(0 -2 2u 2)", "-1").replace("b 0 .5", "b 0 1")
    for op, slope in [(">", 5e-5), (">=", 5e-4)]:
        row = gradient(tie % kink.replace(">", op))
        assert math.isclose(row["low"]["derivatives"]["R1.r"], slope, rel_tol=1e-12), row

    # A structurally identical first instance must not grant a second
    # one a continuous corner. Even an arbitrarily small jump matters.
    first = f"Baux y 0 V={{{kink}}}\n"
    gradient(first + divider % kink.replace(">0", ">1e-24"), reject=True)
    for expr in ("if(v(x)>0,v(x),.1*v(in))", "if(v(x)>0,v(x),.1*v(x)+1e-24)",
                 "if(if(v(x)>0,v(x),0),1,0)", "if(v(x)>0,1,-1)"):
        gradient(divider % expr, reject=True)
