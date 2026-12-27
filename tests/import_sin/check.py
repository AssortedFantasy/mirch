"""A smooth drive must reach internal stages even over whole input periods."""
import json
import math
import subprocess
import sys


def solve(deck, *flags, status="ok"):
    p = subprocess.run([sys.argv[1], *flags, "-"], input=deck, capture_output=True,
                       text=True, timeout=10)
    report = json.loads(p.stdout)
    assert (p.returncode == 0) == (status == "ok") and report["status"] == status, (p, deck)
    return {name: r["value"] for name, r in report.get("results", {}).items()}


def response():
    # Two opposing simultaneous excitations. The current adds a second
    # sine at twice the frequency. Their RC startup terms have to survive.
    deck = """V1 in 0 sin(0.2 1 1k)
I1 out 0 sin(0 0.25m 2k)
R1 in out 1k
C1 out 0 100n
.tran to=2m
.measure edge v(in) rise=2 level=0.7
"""
    times = [j*25e-6 for j in range(81)]
    deck += "".join(f".measure v{j} v(out) at={t:.12g}\n" for j, t in enumerate(times))

    def exact(t, frequency):
        w = math.tau * frequency
        r = w * 1e-4
        return (math.sin(w*t) + r*(math.exp(-t/1e-4) - math.cos(w*t))) / (1+r*r)

    for flags in [(), ("--generic",)]:
        result = solve(deck, *flags)
        assert abs(result["edge"] - 13e-3/12) < 2e-9, result["edge"]
        for j, t in enumerate(times):
            expected = .2 + exact(t, 1000) - .25*exact(t, 2000)
            assert abs(result[f"v{j}"] - expected) < 1.5e-5, (t, result[f"v{j}"], expected)


def nonlinear():
    # Voltage imposed directly on Shockley diode. Branch current has
    # a nonlinear closed form, also exercising stage Newton residuals.
    result = solve("""V1 x 0 SIN(.4 .16 1k) ac 1
D1 x 0 d
.model d d(is=1e-14)
.tran to=1m
.measure peak i(V1) at=250u
""")
    vt = 300.15 * 1.380649e-23 / 1.602176634e-19
    assert math.isclose(result["peak"], -1e-14*math.expm1(.56/vt), rel_tol=2e-5), result


def projected():
    # Constrained storage. Voltage source current and inductor voltage
    # both contain a derivative. At t=0 return the arriving DC value.
    for devices, probe, scale, injection in [
        ("V1 x 0 sin(0 1 1k)\nC1 x 0 1u\nI1 0 x sin(0 .1m 2k)", "i(V1)", -1e-3, 1e-4),
        ("I1 0 x sin(0 1 1k)\nL1 x 0 1m", "v(x)", 1, 0),
    ]:
        times = [0, 1e-9, .000125, .00025, .0004, .0005, .00075, .002]
        samples = "".join(f".measure p{k} {probe} at={t}\n" for k, t in enumerate(times))
        values = solve(devices + "\n.tran to=2m\n" + samples)
        for k, t in enumerate(times):
            phase = math.tau * 1000*t
            target = scale*math.tau*math.cos(phase) + injection*math.sin(2*phase) if t else 0
            assert abs(values[f"p{k}"] - target) < 7e-5*abs(scale), (t, values, target)


def boundaries():
    deck = """V1 x 0 sin(.5 2 1k) ac 3
R1 x 0 2k
"""
    assert solve(deck + ".op\n.measure bias v(x)\n")["bias"] == .5
    assert solve(deck + ".ac freq=1k\n.measure gain v(x) real\n")["gain"] == 3
    solve(deck + ".hb freq=1k harmonics=1\n", status="invalid")
    for args in ("0 1", "0 1 0", "0 1 -1k", "0 1 1k 0", "1e308 1e308 1", "0 1 1e308"):
        solve(f"V x 0 sin({args})\n.tran to=1m\n", status="invalid")


if __name__ == "__main__":
    response()
    nonlinear()
    projected()
    boundaries()
