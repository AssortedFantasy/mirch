"""A formal spectrum misses regeneration even when every frequency agrees."""

import json
import math
from pathlib import Path
import subprocess
import sys

MIRCH = Path(sys.argv[1] if len(sys.argv) > 1 else "out/mirch").resolve()
ROOT = Path(__file__).resolve().parents[2]
PAIR = ROOT / "bench/noise/hidden.cir"
KTR = 1.380649e-23 * 300.15 * 1000


def command(*args, deck=None):
    p = subprocess.run([MIRCH, *args], input=deck, capture_output=True, text=True, timeout=15)
    assert p.returncode == 0, (args, deck, p.stderr, p.stdout[:300])
    return p.stdout


def solve(*args, deck=None):
    row = json.loads(command(*args, deck=deck))
    assert row["status"] == "ok", row
    return row


def close(value, expected, tol=2e-12):
    assert math.isclose(value, expected, rel_tol=tol), (value, expected)


def hidden_mode():
    # The common mode always has a 1 us time constant. A differential
    # perturbation sees C d' + (1/R + 2g) d = 0, with opposite rates.
    transient = PAIR.read_text().split(".ac freq=")[0]
    transient = transient.replace("Ca a 0 1n", "Ca a 0 1n ic=1u")
    transient = transient.replace("Cb b 0 1n", "Cb b 0 1n ic=-1u")
    transient += """.tran to=12u init=given maxstep=10n rtol=1e-7 atol=1e-12
.measure split v(a,b) at=12u
.end
"""
    rms = []
    for g, verdict, exponent in [("0", "stable", -12), ("-1m", "unstable", 12)]:
        edit = f"feedback={g}"
        ac = solve(PAIR, edit)
        formal = solve("noise", "--input", "Vin", "--band", "1", "1Meg", "1001", PAIR, edit)
        stability = ac["stability"]
        assert stability == formal["stability"] == solve("--generic", PAIR, edit)["stability"]
        assert stability["status"] == verdict and stability["method"] == "routh", stability
        assert stability["equilibrium"] == "zero" and stability["scope"] == "all_finite_modes"
        assert stability["finite_modes"] == 2 and stability["growing_modes"] == int(exponent > 0)
        assert "stationary_small_signal" in formal["assumptions"]
        for name in ("mean", "left", "right"):
            close(ac["results"][name]["value"], 1 / math.hypot(1, math.tau * .1))
            for p in formal["results"][name]["points"]:
                gain = 1 / (1 + 1j * math.tau * p["hz"] * 1e-6)
                close(p["gain_real"], gain.real)
                close(p["gain_imag"], gain.imag)
                floor = (2 if name == "mean" else 4) * KTR
                close(p["output_psd"], floor * abs(gain)**2)
                close(p["input_psd"], floor)
        rms.append(formal["results"]["left"]["output_rms"])
        for flags in [(), ("--generic",)]:
            row = solve(*flags, "-", edit, deck=transient)
            assert "stability" not in row
            close(row["results"]["split"]["value"], 2e-6 * math.exp(exponent), 5e-5)
    close(*rms)
    # Trapezoidal integration should approach the exact band integral.
    scale = math.tau * 1e-6
    band = (math.atan(scale * 1e6) - math.atan(scale)) / scale
    close(rms[0], math.sqrt(4 * KTR * band), 5e-5)
    assert "unstable" in command("run", PAIR)


def check_modes():
    def check(extra, status, modes=None, growing=None):
        deck = f"""Vin in 0 0 ac 1
Ra in a 1k
Ca a 0 1n
{extra}
.ac freq=100k
.measure left v(a) mag
"""
        s = solve("-", deck=deck)["stability"]
        assert s["status"] == status, (deck, s)
        if modes is not None:
            assert s["finite_modes"] == modes and s["growing_modes"] == growing, (deck, s)
        return s

    # A disconnected regenerative node leaves even the output's causal
    # spectrum unchanged. Removing storage makes its gain algebraic.
    b = "Rb b 0 1k\nGb b 0 b 0 -2m"
    check(b + "\nCb b 0 1n", "unstable", 2, 1)
    check(b, "stable", 1, 0)
    # Triangular gain has an indefinite symmetric part but two decaying modes.
    check("Rb b 0 1k\nCb b 0 1n\nG1 a 0 b 0 4m", "stable", 2, 0)
    check("Eamp h 0 a 0 3\nRfb h a 1k", "unstable", 1, 1)
    # After eliminating a floating ideal voltage source there is only
    # one capacitor direction, with or without a DC path to ground.
    check("Vf p q 0\nCp p q 1n\nCq q a 1n\nRp p 0 1k", "stable", 2, 0)
    check("Vf p q 0\nCp p q 1n\nCq q a 1n", "marginal", 2, 0)
    check("D1 a 0 ideal\n.model ideal d (is=1p n=1)", "unknown")
    large = "\n".join(f"R{i} x{i} 0 1k\nC{i} x{i} 0 1n" for i in range(10))
    check(large, "stable", 11, 0)
    check(large + "\nGfb a 0 a 0 -2m", "unstable", 11, 1)

    lc = """I1 0 x 0 ac 1
L1 x 0 1m
C1 x 0 1n
.ac freq=10k
.measure x v(x) mag
"""
    s = solve("-", deck=lc)["stability"]
    assert s["status"] == "marginal" and s["reason"] == "imaginary_pair", s

    # The characteristic polynomial is (1 + s us)^3 + gain^3. All
    # coefficients are positive even when a conjugate pair grows.
    for gain, status, count in [(1, "stable", 0), (3, "unstable", 2)]:
        ring = f"""Rb b 0 1k
Rc c 0 1k
Cb b 0 1n
Cc c 0 1n
Gab a 0 b 0 {gain}m
Gbc b 0 c 0 {gain}m
Gca c 0 a 0 {gain}m"""
        check(ring, status, 3, count)


def blocks():
    def chain(extra="", gain="-2m"):
        lines = ["Vin in 0 0 ac 1", "R0 x0 in 1k", "C0 x0 0 1n"]
        for i in range(1, 64):
            lines += [f"R{i} x{i} 0 1k", f"C{i} x{i} 0 1n", f"G{i} x{i} 0 x{i-1} 0 {gain}"]
        return "\n".join([*lines, extra, ".ac freq=250k", ".measure probe v(x0) mag", ""])

    def check(extra, status, modes, growing):
        row = solve("-", deck=chain(extra))
        s = row["stability"]
        assert s["method"] == "blocks" and s["status"] == status, s
        assert s.get("finite_modes") == modes and s.get("growing_modes") == growing, s
        return row

    base = check("", "stable", 64, 0)
    # Hidden growth inside an otherwise feed-forward amplifier. An ideal
    # output buffer adds no poles. The shunt L changes one pole into two.
    shunt = "Gloss x2 0 x2 0 -2m"
    check(shunt, "unstable", 64, 1)
    check(shunt + "\nL2 x2 0 1m\nEout out 0 x63 0 10", "unstable", 65, 2)
    # Distinct marginal factors can form a Jordan chain with linear drift.
    linked = "Ca a 0 1n\nCb b 0 1n\nGextra b 0 a 0 1m"
    check(linked, "unknown", None, None)
    # A storage edge alone can close the loop. The diagonal-storage
    # feedback bound must decline this case even for a 1 fF return.
    check("Cfb x0 x63 1f", "unknown", None, None)

    # The 64 poles satisfy (1+s us)^64 = -R g_return 2^63. One very
    # weak return produces growth while the same observable still agrees.
    for g, verdict, count in [(-1e-25, "stable", 0), (-1e-20, "unstable", None)]:
        extra = f"Gfb x0 0 x63 0 {g}"
        row = check(extra, verdict, 64, count)
        assert ((-1000*g*2**63)**(1/64) > 1) == (verdict == "unstable")
        close(row["results"]["probe"]["value"], base["results"]["probe"]["value"])
        noise = solve("noise", "--input", "Vin", "-", deck=chain(extra))
        assert noise["stability"] == row["stability"]

    # Sign matters. With the return reversed, a loop magnitude above one
    # can still have all poles strictly left of the imaginary axis.
    magnitude = 1.085e-22 * 1000 * 2**63
    assert magnitude > 1 and magnitude**(1/64) * math.cos(math.pi/64) < 1
    check("Gfb x0 0 x63 0 1.085e-22", "unknown", None, None)
    # Dissipation can still prove decay in a large block with non-diagonal C.
    stable = chain("Gfb x0 0 x63 0 -.5m\nCfb x0 x63 1f", "-.5m")
    s = solve("-", deck=stable)["stability"]
    assert s["status"] == "stable" and s["finite_modes"] == 64, s


def reuse():
    cases = f'''base "{PAIR}" feedback=0
edit - feedback=-1m
tune - feedback=-1m ac.freq=1Meg
boundary - feedback=-.5m
restore - feedback=0
'''
    rows = command("--stream", "--reuse", deck=cases).splitlines()
    results = [json.loads(row) for row in rows]
    # A new binding reverses the verdict even with identical observable gains.
    for name, result in results[0]["results"].items():
        close(result["value"], results[1]["results"][name]["value"])
    assert results[2]["stats"]["elaboration"] == "frequency"
    s = [row["stability"] for row in results]
    assert [r["status"] for r in s] == ["stable", "unstable", "unstable", "unknown", "stable"], s
    assert s[3]["reason"] == "unresolved_pivot" and "growing_modes" not in s[3]
    # Direct primitive edits preserving RC also flip the differential sign.
    patch = "Ra.r=250 Rb.r=250 Ca.c=4n Cb.c=4n"
    cases = f'base "{PAIR}"\nadjust - {patch}\ntune - {patch} ac.freq=1Meg\nundo -\n'
    rows = command("--stream", "--reuse", deck=cases).splitlines()
    results = [json.loads(row) for row in rows]
    assert [r["stats"]["elaboration"] for r in results] == ["read", "patch", "frequency", "patch"]
    assert [r["stability"]["status"] for r in results] == ["unstable", "stable", "stable", "unstable"]
    close(results[0]["results"]["left"]["value"], results[1]["results"]["left"]["value"])
    biased = PAIR.read_text().replace("Vin in 0 0 ac", "Vin in 0 .25 ac")
    assert solve("-", deck=biased)["stability"]["equilibrium"] == "dc_at_t0"
    rc = ROOT / "bench/noise/filter.cir"
    samples = solve("noise", rc, "--difference", "noise", "noise", "1m")
    assert samples["stability"]["status"] == "stable"
    assert samples["stability"]["equilibrium"] == "source_free"
    assert "thermal_equilibrium" in samples["assumptions"]


hidden_mode()
check_modes()
blocks()
reuse()
