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

    # A released clamp triggers projection. The intermediate outputs
    # store no charge but their slopes set the current into the load.
    stages = ["Bphi ph 0 v={idt(1Meg,.5)}", "Bmid mid 0 v={2*v(ph)}",
              "Bload out 0 v={3*v(mid)}"]
    for order in (stages, reversed(stages)):
        result = solve("\n".join(order) + """
C1 out 0 1n
R1 r 0 1k
.ic v(r)=1
.tran to=1n
.measure init i(Bload) at=0
.measure final v(out) at=1n
""")
        assert math.isclose(result["init"], -.006, rel_tol=1e-10), result
        assert math.isclose(result["final"], 3.006, rel_tol=1e-10), result

    # A bound in the integrand still leaves a continuous phase. On
    # release both integral rates drive the gate, then the clamp holds
    # still. The 3 fF gate gains 0.8 V, including the first instant.
    stages = ["Bphase phase 0 V={idt(1Meg*limit(v(ctrl),-.5,2)) + idt(1Meg,.2)}",
              "Bgate gate 0 V={min(v(phase),1)}"]
    for order in (stages, reversed(stages)):
        result = solve("\n".join(order) + """
V1 ctrl 0 1
M1 0 gate 0 0 n
.model n nmos (level=1 vto=.3 kp=100u cgs=2f cgd=1f)
R1 n 0 10k
.ic v(n)=.6
.tran to=.8u maxstep=10n method=sdirk2
.measure initial i(Bgate) at=0
.measure early i(Bgate) at=.2u
.measure late i(Bgate) at=.6u
.measure area i(Bgate) integral
""")
        for key in ("initial", "early"):
            assert math.isclose(result[key], -6e-9, rel_tol=1e-10), result
        assert abs(result["late"]) < 1e-18, result
        assert math.isclose(result["area"], -2.4e-15, rel_tol=1e-10), result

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

    # A linear Flux law keeps constant differential inductance even when
    # paired with coupled windings, feedback, nonlinear static branches,
    # or time-dependent behavioral sources. Compare against an ordinary L.
    coupled = """Iexc 0 out pulse(1m 2.1m .3u 130n 130n 4u 10u)
Vcut out fb 0
Gfb out 0 fb 0 1m
Rload out 0 1.15k
Cload out 0 80p
Rk out k 1k
Lk k 0 100u
Ls sec 0 50u
K1 Lk Ls 0.89
Rs sec 0 500
Rf out a 1k
Lf a 0 %s
.tran to=9u maxstep=60n rtol=1e-5 atol=1e-9
.measure vo v(out) at=4u
.measure low v(out) at=8.9u
.measure edge v(out) rise=1 level=.42
.measure area v(out) integral from=0 to=4u
"""
    for method in ("sdirk2", "trap", "bdf"):
        ref = solve(coupled % "50u", f"tran.method={method}")
        for law in ("Flux={50u*x}", "Flux={50u*x+1e-3}"):
            got = solve(coupled % law, f"tran.method={method}")
            for key, tol in (("vo", 1e-6), ("low", 1e-6), ("edge", 1e-9), ("area", 1e-11)):
                assert abs(got[key] - ref[key]) < tol, (method, law, key, got, ref)

    # Nonlinear static loads and explicit time dependence keep the linear
    # flux coil aligned with the equivalent fixed inductor.
    for extra in (
        "Bnl a 0 I={1e-6*v(a)^3}",
        "D1 a 0 DMOD\n.model DMOD D(IS=1e-14 CJO=0)",
        "Bt b 0 V={v(a)*sin(2*pi*1e6*time)}\nRb b 0 1k",
    ):
        probe = f"""V1 in 0 pulse(0 1 .5u 10n 10n 2u 5u)
R1 in a 1k
Lf a 0 %s
{extra}
.tran to=3u maxstep=50n rtol=1e-5 atol=1e-9
.measure va v(a) at=.6u
.measure settle v(a) at=2u
"""
        for method in ("sdirk2", "trap", "bdf"):
            ref = solve(probe % "50u", f"tran.method={method}")
            got = solve(probe % "Flux={50u*x}", f"tran.method={method}")
            for key in ("va", "settle"):
                assert abs(got[key] - ref[key]) < 1e-6, (method, extra, key, got, ref)
