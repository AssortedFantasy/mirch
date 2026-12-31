"""Cross-check continuous mesh responses without using a second eigensolver."""

import json
import math
import subprocess
import sys

MIRCH = sys.argv[1] if len(sys.argv) > 1 else "out/mirch"


def check(deck, expected):
    run = subprocess.run([MIRCH, "-"], input=deck, capture_output=True, text=True)
    if run.returncode:
        raise AssertionError(run.stderr + "\n" + deck)
    data = json.loads(run.stdout)
    if data["stats"]["method"] != "modal-rc" or data["stats"]["steps"] != 0:
        raise AssertionError(f"unexpected fallback {data['stats']}\n{deck}")
    for name, (want, tol) in expected.items():
        actual = data["results"][name]["value"]
        if not abs(want - actual) <= tol:
            raise AssertionError(f"{name} got {actual}, expected {want} ± {tol}\n{deck}")


# A and B are the sum/difference of two independent modes with time
# constants 1 us and 2 us. Both endpoint samples miss the 125 mV pulse.
def check_pulse():
    t = 2 * math.log(2)
    check("""Va s 0 1
Vb z 0 0
Ra s a 1k
Rb z b 1k
Ca a 0 1n
Cb b 0 1n
Cab a b 0.5n
.tran to=1000 init=given
.measure rise v(a) rise=1 level=0.5
.measure peak v(b) max
.measure before v(b) max to=1u
.measure up v(b) rise=1 level=0.1
.measure down v(b) fall=1 level=0.1
.measure delivered i(Va) at=0
.measure absorbed i(Vb) at=1.3862943611198906u
.measure delta v(a,b) at=1.3862943611198906u
.measure charge i(Vb) integral
""", {
        "rise": (-2e-6 * math.log((math.sqrt(5) - 1) / 2), 1e-17),
        "peak": (0.125, 1e-12),
        "before": (0.5 * (math.exp(-0.5) - math.exp(-1)), 1e-12),
        "up": (-2e-6 * math.log((1 + math.sqrt(0.2)) / 2), 1e-17),
        "down": (-2e-6 * math.log((1 - math.sqrt(0.2)) / 2), 1e-17),
        "delivered": (-1e-3, 1e-15),
        "absorbed": (1.25e-4, 1e-15),
        "delta": (1 - math.exp(-t / 2), 1e-12),
        "charge": (5e-10, 1e-21),
    })


def rates(v):
    # Hand-eliminated KCL, time in us and currents in mA.
    a, b, c = v
    ia = 1.25 - a + (b - a) / 4 + (c - a) / 2
    ib = 0.125 - b / 2 + (a - b) / 4 + c - b
    ic = (0.5 - c) / 4 + b - c + (a - c) / 2
    db = (ib + ia / 3 + ic / 2.5) / (4 - 1/3 - 1/2.5)
    return (ia + db) / 3, db, (ic + db) / 2.5


def rk4(t, steps):
    v = [0., 0., 0.]
    h = t / steps

    def add(k, dt):
        return [x + dt*y for x, y in zip(v, k)]

    for _ in range(steps):
        a = rates(v)
        b = rates(add(a, h/2))
        c = rates(add(b, h/2))
        d = rates(add(c, h))
        v = add([i+2*j+2*k+l for i, j, k, l in zip(a, b, c, d)], h/6)
    a, b, c = v
    da, _, dc = rates(v)
    return a, b, c, -(1.25 - a - da - 0.05) * 1e-3, ((0.5 - c)/4 + 0.05 - dc/2) * 1e-3


def check_mesh():
    # Two rails, one source reversed, current drives, a resistive loop and
    # capacitors to both rails. Their ICs set all free nodes to 0 V.
    deck = """Vp s 0 1.25
Vn 0 z -0.5
R1 s a 1k
R2 b 0 2k
R3 c z 4k
R4 a b 4k
R5 b c 1k
R6 c a 2k
I1 0 b 125u
I2 z s 50u
Ca a 0 1n
Cb b 0 2n
Cc c 0 1n
Cab a b 1n
Cbc b c 1n
Czc z c 0.5n ic=0.5
Csa s a 1n ic=1.25
.tran to=5u init=given
"""
    expected = {}
    for i, t in enumerate([0, 0.37, 1.23, 5]):
        refined = rk4(t, 2048)
        coarse = rk4(t, 1024)
        for j, probe in enumerate(["v(a)", "v(b)", "v(c)", "i(Vp)", "i(Vn)"]):
            name = f"sample{i}_{j}"
            deck += f".measure {name} {probe} at={t}u\n"
            tol = 1e-11 if j < 3 else 1e-14
            if abs(coarse[j] - refined[j]) > tol / 4:
                raise AssertionError(f"RK4 unresolved at {probe}, {t} us")
            expected[name] = (refined[j], tol)
    check(deck, expected)


def check_decimal_ic():
    # Equal branches give sum and difference time constants of 1 and
    # 2 ns. The redundant IC differs from binary64 subtraction by 2 ulps.
    deck = """Ra a 0 1k
Rb b 0 1k
Ca a 0 1p ic=.2
Cb b 0 1p ic=.3
Cab a b .5p ic=-.1
.tran to=2n init=given
.measure diff v(a,b) at=2n
.measure first v(a) at=0
"""
    check(deck, {"diff": (-.1/math.e,1e-14), "first": (.2,1e-14)})
    bad = deck.replace("ic=-.1","ic=-.1000000001")
    run = subprocess.run([MIRCH,"-"],input=bad,capture_output=True,text=True)
    if not run.returncode or json.loads(run.stdout)["error"]["code"] != "E_IC":
        raise AssertionError(run.stdout)


def check_localized():
    # A localized eigenvector can have components more than 1e16 smaller
    # than its peak. A purely componentwise test rejects this network.
    w = [8, 10, 6, 5, 3, 3, 1, 6, 9, 8, 10, 2, 6, 9, 10, 1]
    n = len(w)
    deck = "Vs s 0 1\n.tran to=1u init=given\n"
    for j, size in enumerate(w):
        drive = "s" if j == 0 else "0"
        deck += f"R{j} n{j} {drive} {size}k\nC{j} n{j} 0 {size}n\n"
        if j:
            deck += f"Cc{j} n{j} n{j-1} 0.5n\n"
        deck += f".measure v{j} v(n{j}) at=1u\n"

    # Direct Taylor series in microseconds. Each coefficient solves a
    # tridiagonal capacitor network. ||C^-1 G||_infty <= 1 by diagonal
    # dominance, so the omitted terms at 1 us contribute less than e/25!.
    v, rhs = [0.] * n, [1 / w[0]] + [0.] * (n-1)
    for k in range(1, 25):
        diag = [x + 1 for x in w]
        diag[0] -= 0.5
        diag[-1] -= 0.5
        for j in range(1, n):
            rhs[j] += 0.5 * rhs[j-1] / diag[j-1]
            diag[j] -= 0.25 / diag[j-1]
        rhs[-1] /= diag[-1]
        for j in reversed(range(n-1)):
            rhs[j] = (rhs[j] + 0.5 * rhs[j+1]) / diag[j]
        v = [x + y for x, y in zip(v, rhs)]
        rhs = [-y / (r * (k + 1)) for y, r in zip(rhs, w)]
    check(deck, {f"v{j}": (x, 1e-14) for j, x in enumerate(v)})


if __name__ == "__main__":
    check_pulse()
    check_mesh()
    check_decimal_ic()
    check_localized()
