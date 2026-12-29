"""Check behavioral voltage constraints on a flux winding and a shunt capacitor."""

import math


def storage(solve):
    # A VCVS declared before its behavioral driver closes the return
    # path through R. Integrate dPhi/dt = Vdrive - R*i in microseconds.
    coil = """R1 drv n 17
L1 n 0 Flux={10u*(x+4*x^3)}
.tran 20n 3u
.measure vcoil v(n) at=2u
"""
    cascade = """E1 drv 0 sig 0 2
B1 sig 0 V={.6*sin(2*pi*123k*time)}
""" + coil

    def drive(t):
        return 1.2 * math.sin(2 * math.pi * .123 * t)

    def rate(t, i):
        return (drive(t) - 17*i) / (10*(1 + 12*i*i))

    i, h = 0, .002
    for j in range(1000):
        t = j*h
        a = h*rate(t, i)
        b = h*rate(t + h/2, i + a/2)
        c = h*rate(t + h/2, i + b/2)
        d = h*rate(t + h, i + c)
        i += (a + 2*b + 2*c + d)/6
    expected = drive(2) - 17*i
    for method in ("sdirk2", "trap", "bdf"):
        result = solve(cascade, f"tran.method={method}")
        assert abs(result["vcoil"] - expected) < 10e-6, (method, result, expected)
    # The same wiring with feedback forces zero current in R.
    for source in ("B1 drv 0 V={v(n)}", "E1 drv 0 n 0 1"):
        solve(source + "\n" + coil, error="E_STORAGE")

    # The inactive arm accumulates -0.5 us before the 1 us crossing.
    cap = """V1 in 0 PWL(0 0 2u 2)
B1 out 0 V={%s}
C1 out 0 1n
.tran 50n 2u
.measure out v(out) at=1.5u
.measure source i(B1) at=1.5u
.measure charge i(B1) integral
"""
    message = solve(cap % "if(v(in)>1,1Meg*idt(v(in)-1),0)", error="E_SWITCH")
    assert "-500 mV" in message and "impulse" in message and "idt" in message, message
    for law in ("if(v(in)>1,1Meg*idt(v(in)-1,.5u),0)", "1Meg*idt(if(v(in)>1,v(in)-1,0))"):
        result = solve(cap % law)
        assert abs(result["out"] - .125) < 3e-6, result
        assert abs(result["source"] + .5e-3) < 1e-10, result
        assert abs(result["charge"] + .5e-9) < 1e-15, result
    # The input behind a resistor has no independent slope constraint.
    # It enters only through an integrand. Each state contributes its
    # own departing rate to the capacitor current.
    series = cap.replace("V1 in", "R1 a in 1k\nV1 a")
    result = solve(series % "idt(if(time>1u,2Meg,1Meg))+1Meg*idt(v(in))")
    assert abs(result["out"] - 3.125) < 30e-6, result
    assert abs(result["source"] + 3.5e-3) < 1e-10, result
    assert abs(result["charge"] + 5e-9) < 1e-15, result
