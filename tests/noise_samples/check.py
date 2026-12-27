"""Stationary thermal noise of staggered samples, without a frequency grid."""

import json
import math
from pathlib import Path
import subprocess
import sys

MIRCH = Path(sys.argv[1] if len(sys.argv)>1 else "out/mirch").resolve()
ROOT = Path(__file__).resolve().parents[2]
K = 1.380649e-23
T = 300.15
PAIR = ROOT / "bench/noise/skew.cir"


def run(*args, code=0, deck=None):
    p = subprocess.run([MIRCH, "noise", *map(str, args)], input=deck,
                       capture_output=True, text=True, timeout=10)
    assert p.returncode == code, (args, p.returncode, p.stdout[:300], p.stderr)
    return json.loads(p.stdout)


def close(value, expected):
    assert math.isclose(value, expected, rel_tol=1e-10), (value, expected)


def pair():
    # Common and differential modes see different conductances. Their
    # thermal powers have the same area when both capacitors are grounded.
    for r in [.125, 1e4, 3.2e6]:
        for bridge in [0., 20e-12]:
            deck = PAIR.read_text().replace(".end", f"Cbridge a b {bridge}" if bridge else "")
            lags = [150e-9, 0, 15e-6, 1e-30, 7e-9, 150e-9]
            args = [w for t in lags for w in ("--difference", "LEFT", "right", t)]
            row = run("-", f"Rlink.r={r}", *args, deck=deck)
            assert row["status"] == "ok" and row["unit"] == "V"
            assert row["stats"]["factors"] <= len(set(lags))
            for point, t in zip(row["differences"], lags, strict=True):
                common, diff = 1e-11, 1e-11 + 2*bridge
                spread = -math.expm1(-t/1e-6)/common
                spread += (1 + math.exp(-t*(1e-5 + 2/r)/diff))/diff
                assert point["lag_s"] == t and point["first"] == "left"
                close(point["rms"], math.sqrt(K*T*spread))

    # Noise lies on opposite sides of the budget in the interior.
    result = run(PAIR, "--difference", "left", "right", "0",
                 "--difference", "left", "right", "150n",
                 "--difference", "left", "right", "2u")
    early, middle, late = [q["rms"] for q in result["differences"]]
    assert middle < 24e-6 < min(early, late)


def lag_sweep():
    # Interleave two different observations and permute the lags. Exercise
    # both ends of the shared factor interval and the first point beyond.
    lags = [1e-6, 2e-6, 150e-9, 125e-9] + [125e-9*8**(i/40) for i in range(40)]
    args = [w for t in lags for name in ("left","right")
            for w in ("--difference", "left", name, t)]
    row = run(PAIR, *args)
    assert row["stats"]["moment_tables"] == 4, row["stats"]
    assert row["stats"]["factors"] == 3
    for i, item in enumerate(row["differences"]):
        t = lags[i//2]
        assert t == item["lag_s"]
        a, b = math.exp(-1e6*t), math.exp(-21e6*t)
        close(item["rms"],math.sqrt(K*T/1e-11*(2-a+(b if i%2 else -b))))

    # Sweep decades of rate/shift ratios against the one-pole formula,
    # repeatedly reusing the low end of each group for all other lags.
    for exponent in range(-22, 4, 2):
        lags = [10.**exponent*(1+i/8) for i in range(57)]
        args = [w for t in lags for w in ("--difference","noise","noise",t)]
        row = run(ROOT / "bench/noise/filter.cir", *args)
        for t,item in zip(lags,row["differences"],strict=True):
            close(item["rms"],math.sqrt(2*K*T/1e-6*(-math.expm1(-t/.005))))


def repeated():
    typed = (ROOT / "examples/filter.mi", "--experiment", "bandwidth")
    # 1e-30 s is 1e-24 time constants. Computing 1-exp(-1e-24) in
    # binary64 loses the entire innovation. An exactly repeated sample
    # must still have zero noise rather than an uncertainty floor.
    for lag in [0., 1e-30, 1e-12, 1e-6, 1e-3]:
        r = run(*typed, "--kelvin", 77, "--difference", "amplitude", "amplitude", f"{lag}s")
        expected = math.sqrt(2*K*77/1e-9*(-math.expm1(-lag/1e-6)))
        close(r["differences"][0]["rms"], expected)
    assert run(*typed, "--difference", "Amplitude", "amplitude", "1us",
               code=3)["error"]["code"] == "E_PROBE"
    assert run(*typed, "--difference", "amplitude", "amplitude", "1V",
               code=3)["error"]["code"] == "E_UNIT"


def unbounded():
    # Capacitor between arms. A bare common mode has infinite bandwidth in
    # this classical model. Only simultaneous subtraction removes it.
    deck = """Ra a 0 100k
Rb b 0 200k
C1 a b 10p
.ac freq=1
.measure left v(a) mag
.measure right v(b) mag
.measure diff v(a,b) mag
"""
    data = run("-", "--difference", "left", "right", 0, "--difference", "left", "right", "1n",
               "--difference", "diff", "diff", "150n", code=1, deck=deck)
    assert data["status"] == "incomplete"
    finite, missing, repeated = data["differences"]
    close(finite["rms"], math.sqrt(K*T/10e-12))
    assert missing["status"] == "unbounded_white_noise" and missing["rms"] is None
    close(repeated["rms"], math.sqrt(2*K*T/10e-12*(-math.expm1(-.05))))
    # A floating ideal voltage source constrains a noisy potential difference.
    aliased = deck.replace("Ra a", "Voffset a x .25\nRa x")
    x = run("-", "--difference", "left", "right", 0, deck=aliased)
    close(x["differences"][0]["rms"], finite["rms"])
    for change, code in [("Rb b 0 200k", "E_NOISE_BIAS"), ("C1 a b 10p", "E_NOISE_UNSUPPORTED")]:
        invalid = deck.replace(change, "" if "Rb" in change else "L1 a b 10u")
        assert run("-", "--difference", "left", "right", 0,
                   deck=invalid, code=3)["error"]["code"] == code


def irregular():
    # Independent time-domain oracle. Units pF, mS and ns. The matrices
    # have no shared eigenbasis. Evolve C x' = -G x by RK4 from a unit
    # charge impulse, then apply the thermal covariance identity.
    deck = """Ca a 0 7p
Cb b 0 5p
Cc c 0 2p
Cbc b c 3p
Cab a b 4p
R1 a c 2k
R2 c 0 1k
R3 a 0 1k
R4 a b 500
.ac freq=1
.measure x v(a,c) mag
.measure y v(c,b) mag
"""
    # C = [[11,-4,0],[-4,12,-3],[0,-3,5]]
    def inverse(x):
        return [(51*x[0]+20*x[1]+12*x[2])/481,
                (20*x[0]+55*x[1]+33*x[2])/481,
                (12*x[0]+33*x[1]+116*x[2])/481]

    def dot(a, b):
        return sum(x*y for x, y in zip(a, b, strict=True))

    def slope(v):
        a, b, c = v
        return inverse([-3.5*a+2*b+.5*c, 2*a-2*b, .5*a-1.5*c])

    x, y = [1., 0., -1.], [0., -1., 1.]
    t, n = 4., 1000
    h = t/n
    v = inverse(y)
    for _ in range(n):
        p = slope(v)
        q = slope([v[i]+h*p[i]/2 for i in range(3)])
        r = slope([v[i]+h*q[i]/2 for i in range(3)])
        s = slope([v[i]+h*r[i] for i in range(3)])
        v = [v[i]+h*(p[i]+2*q[i]+2*r[i]+s[i])/6 for i in range(3)]
    variance = dot(x,inverse(x)) + dot(y,inverse(y)) - 2*dot(x,v)
    row = run("-", "--difference", "x", "y", "4n", "--difference", "y", "x", "4n", deck=deck)
    for item in row["differences"]:
        close(item["rms"], math.sqrt(variance*K*T*1e12))


def exposure():
    # Integrate exp(-|t|/tau) over two rectangular windows directly in
    # decimal arithmetic, including tiny skew and partially overlapping
    # apertures. The solver uses a boundary decomposition independently.
    from decimal import Decimal, localcontext

    def mode(width, lag, tau):
        x, y = Decimal(width)/tau, Decimal(lag)/tau
        end = (-x).exp()
        auto = 2*(x-1+end)
        if y >= x:
            cross = (x-y).exp()*(1-end)**2
        else:
            cross = 2*(x-y)+(y-x).exp()+(-x-y).exp()-2*(-y).exp()
        return (float((auto-cross)/x**2) if y else 0., float((auto+cross)/x**2))

    args = ("--difference", "left", "right")
    with localcontext() as ctx:
        ctx.prec = 120
        for width in ["1e-24", "1e-6", "1e-3"]:
            lags = ["0", "1e-27", "1.5e-7", width, "1.1e-3", "1"]
            probes = [w for d in lags for w in (*args, d, "--difference", "left", "left", d)]
            row = run(PAIR, "--aperture", width, *probes)
            assert row["aperture_s"] == float(width)
            for j, lag in enumerate(lags):
                c = mode(width, lag, Decimal("1e-6"))
                d = mode(width, lag, Decimal("1e-6")/21)
                for k in range(2):
                    expected = K*T*(c[0]+d[1-k])/1e-11
                    close(row["differences"][2*j+k]["rms"], math.sqrt(expected))

        # White common mode plus a finite differential mode. This circuit
        # has unbounded point samples but finite rectangular averages.
        deck = """Ra a 0 100k
Rb b 0 100k
Cab a b 10p
.ac freq=1
.measure left v(a) mag
.measure right v(b) mag
"""
        for lag in ["0", "1e-7", "1e-6", "2e-6"]:
            r = run("-", *args, lag, "--aperture", "1u", deck=deck)
            white = 2*1e5/1e-6*min(1, float(lag)/1e-6)
            rc = mode("1e-6", lag, Decimal("2e-6"))[1]/2e-11
            close(r["differences"][0]["rms"], math.sqrt(K*T*(white+rc)))

    divider = ROOT / "bench/noise/divider.cir"
    for lag in [0., 1e-20, .5e-6, 1e-6, 2e-6]:
        row = run(divider, "--aperture", "1u", "--difference", "noise", "noise", lag)
        expected = math.sqrt(4*K*T*5000/1e-6*min(1, lag/1e-6))
        close(row["differences"][0]["rms"], expected)
    assert run(PAIR, "--aperture", 0, *args, 0, code=3)["error"]["code"] == "E_NOISE_LAG"
    assert run(divider, "--input", "V1", "--aperture", "1u", code=3)["error"]["code"] == "E_OPTION"


pair()
lag_sweep()
exposure()
repeated()
unbounded()
irregular()
for args in [("--input", "left"), ("--contributors",), ("--band", 1, 1e3, 10),
             ("--mute-noise", "Ra"), ("--cross", "left", "right")]:
    assert run(PAIR, "--difference", "left", "right", 0, *args, code=3)["error"]["code"] == "E_OPTION"
assert run(PAIR, "--difference", "left", "right", -1, code=3)["error"]["code"] == "E_NOISE_LAG"
