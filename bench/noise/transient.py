"""Check a finite-band disturbance against RC equations and a clocked comparator."""

import argparse
import cmath
import json
import math
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "python"))
from mirch.transient_noise import BandNoise

KT4 = 4 * 1.380649e-23 * 300
LOW, HIGH = 1e4, 20e6
R, C = 10e3, 10e-12
WHITE, PINK = KT4 / R, 1e6 * KT4 / R


def drive(seed, scale=1):
    return BandNoise(seed=seed, low_hz=LOW, high_hz=HIGH, white_psd=WHITE * scale**2,
                     flicker_psd_1hz=PINK * scale**2, bins=16)


def check_generator():
    for kwargs in ({"low_hz": 0, "flicker_psd_1hz": 1}, {"low_hz": HIGH},
                   {"white_psd": -1}, {"white_psd": math.nan}, {"seed": True},
                   {"breaks_hz": (2., 1.)}, {"breaks_hz": (HIGH,)}, {"breaks_hz": (1., 1.)},
                   {"bins": 0}, {"bins": 1.5}, {"seed": -1}):
        try:
            BandNoise(**(dict(seed=0, high_hz=HIGH, white_psd=WHITE) | kwargs))
        except ValueError:
            continue
        raise AssertionError(kwargs)
    assert drive(1).tones == drive(1).tones != drive(0).tones
    assert all(LOW < tone.frequency_hz <= HIGH for tone in drive(0).tones)
    for name, source in (("a b", "current"), ("a", "unknown")):
        try:
            drive(0).subckt(name, source=source)
        except ValueError:
            continue
        raise AssertionError((name, source))


def check_ensemble():
    # Integrate one-sided PSD in two unequal bands. Evaluate RC power
    # against a separate closed-form integral across both bands.
    split = 1e6
    a = math.tau * R * C

    def power(lo, hi):
        return WHITE * (hi-lo) + PINK * math.log(hi/lo)

    filtered = WHITE * (math.atan(a*HIGH) - math.atan(a*LOW)) / a + PINK * (
        math.log(HIGH/LOW) - .5 * math.log((1 + (a*HIGH)**2)/(1 + (a*LOW)**2)))
    expected = [power(LOW, split), power(split, HIGH), filtered]
    actual = [0., 0., 0.]
    draws = 4096
    for seed in range(draws):
        for f, amplitude, _ in drive(seed).tones:
            energy = .5 * amplitude**2 / draws
            actual[int(f >= split)] += energy
            actual[2] += energy / (1 + (a*f)**2)
    ratios = [x/y for x, y in zip(actual, expected)]
    assert max(abs(r-1) for r in ratios) < .035, ratios
    assert math.isclose(drive(0).rms**2, power(LOW, HIGH), rel_tol=1e-14)
    print(json.dumps(dict(paths=draws, low_power_ratio=ratios[0], high_power_ratio=ratios[1],
                          filtered_power_ratio=ratios[2], filtered_rms_V=R*math.sqrt(filtered))))


def check_lags():
    # Unit variance with a flat spectrum from 0 to HIGH. The expected
    # autocorrelation is sinc(2 HIGH lag). A deterministic phase or
    # new draw at every time would fail even with correct line power.
    lags = (0, .25/HIGH, .5/HIGH)
    moment = [0., 0., 0.]
    draws = 8192
    for seed in range(draws):
        tones = BandNoise(seed=seed, high_hz=HIGH, white_psd=1/HIGH, bins=8).tones
        samples = [math.fsum(a * math.sin(math.tau*f*t + math.radians(phi))
                             for f, a, phi in tones) for t in lags]
        for k, value in enumerate(samples):
            moment[k] += samples[0]*value / draws
    assert max(abs(m-y) for m, y in zip(moment, (1, 2/math.pi, 0))) < .05, moment
    print(json.dumps(dict(paths=draws, lag_s=lags, covariance=moment)))


def check_tail():
    # Gaussian coefficients make the stationary RC sample Gaussian at
    # fixed frequencies. Integrate out the coefficients exactly, then
    # average the conditional tail over independent frequency grids.
    pole = 1/(math.tau * R * C)
    variance = WHITE * R**2 * pole * math.atan(100)
    target = .5 * math.erfc(3/math.sqrt(2))
    draws = 4096
    estimates = []
    for bins, breaks in ((40, ()), (8, (1, 3, 10, 30))):
        edges = (0, *breaks, 100)
        widths = [(b-a)*pole/bins for a, b in zip(edges, edges[1:]) for _ in range(bins)]
        tail = realized = 0.
        for seed in range(draws):
            noise = BandNoise(seed=seed, high_hz=100*pole, white_psd=WHITE, bins=bins,
                              breaks_hz=tuple(f*pole for f in breaks))
            power = WHITE * R**2 * math.fsum(
                width/(1 + (tone.frequency_hz/pole)**2)
                for width, tone in zip(widths, noise.tones, strict=True))
            tail += .5 * math.erfc(3 * math.sqrt(variance/(2*power))) / draws
            # Also measure the actual amplitudes delivered to SPICE.
            # The conditional calculation assumes correct band weights.
            realized += .5 * R**2 * math.fsum(
                a*a/(1 + (f/pole)**2) for f, a, _ in noise.tones) / draws
        assert abs(realized/variance - 1) < .06, (bins, realized/variance)
        estimates.append(tail)
    assert estimates[0] > 1.5*target and abs(estimates[1]/target - 1) < .01, estimates
    print(json.dumps(dict(paths=draws, continuous=target, uniform=estimates[0], split=estimates[1])))


def solve(command, deck, overrides=()):
    result = subprocess.run([*command, "-", *overrides], input=deck, text=True,
                            capture_output=True, timeout=45)
    if result.returncode:
        raise ValueError(result.stderr[:512] or result.stdout[:512])
    row = json.loads(result.stdout)
    if row["status"] != "ok" or row["solve"] != "ok":
        raise ValueError(row.get("error", row["status"]))
    return {key: item["value"] for key, item in row["results"].items()}


def check_filter(mirch):
    times = (0., 1e-9, 27e-9, 75e-9, 110e-9, 211e-9, 320e-9)

    def reference(t):
        # At t=0 the DC solution holds each sine at its phase-dependent
        # value. Include the homogeneous response to that initial voltage.
        z = 0.
        for f, amplitude, phase in drive(9).tones:
            signal = cmath.rect(R * amplitude, math.radians(phase))
            steady = signal / (1 + 1j*math.tau*f*R*C)
            z += (steady * cmath.exp(1j*math.tau*f*t)).imag
            z += (signal-steady).imag * math.exp(-t/(R*C))
        return z

    expected = [reference(t) for t in times]
    for kind in ("current", "voltage"):
        # Same Gaussian path in Norton and Thevenin form. Check the SIN
        # serialization as well as the solver's sign, gain and phase.
        current = kind == "current"
        cards = drive(9, 1 if current else R).subckt("bath", source=kind)
        pins = "X1 0 x bath\nR1 x 0 10k" if current else "X1 a 0 bath\nR1 a x 10k"
        deck = (cards + pins + "\nC1 x 0 10p\n.tran to=320n maxstep=1n rtol=1e-6 atol=1e-12\n"
                + "".join(f".measure y{i} v(x) at={t}\n" for i, t in enumerate(times)))
        row = solve([mirch], deck)
        error = max(abs(row[f"y{i}"]-target) for i, target in enumerate(expected))
        assert error < 1e-9, (kind, error, row, expected)
        print(json.dumps(dict(source=kind, max_error_V=error)))


def check_comparator(mirch, osdi):
    # Keep the reference's clock, parasitics and loads. Drive a 100 µV
    # difference instead of 4 mV. Inject the thermal currents directly
    # across the 1 kOhm resistors, each with its own independent seed.
    base = (ROOT / "bench/unfamiliar/02_strongarm_kickback/strongarm_sym.cir").read_text()
    command = [mirch, "--osdi", osdi]

    def latch(seeds, sign, refine):
        sources = []
        for pin, seed in zip("pn", seeds):
            noise = BandNoise(seed=seed, high_hz=10e9, white_psd=KT4 / 1000, bins=16)
            sources += [noise.subckt(f"bath{pin}", source="current"),
                        f"X{pin} s{pin} in{pin} bath{pin}\n"]
        assert "Vsp sp 0 0.552" in base and "Vsn sn 0 0.548" in base
        bias = sign*50e-6
        deck = base.replace("0.552", str(.55+bias)).replace("0.548", str(.55-bias))
        deck = deck.replace(".end", ".measure early v(inp,inn) at=90p\n.end")
        controls = ("tran.maxstep=250f", "tran.rtol=1e-6", "tran.atol=1e-9") if refine else ()
        return solve(command, "".join(sources) + deck, controls)

    for seeds in ((0, 1), (2, 3), (8, 9)):
        nominal = latch(seeds, 1, False)
        fine = latch(seeds, 1, True)
        reverse = latch(seeds[::-1], -1, True)
        assert abs(fine["vout_diff"]) > .7, fine
        for name, limit in (("vout_diff", 1e-4), ("early", 1e-6), ("q_vdd", 1e-18)):
            sign = 1 if name == "q_vdd" else -1
            assert abs(nominal[name] - fine[name]) < limit, (name, nominal, fine)
            assert abs(reverse[name] - sign*fine[name]) < limit, (name, reverse, fine)
        print(json.dumps(dict(seeds=seeds, early_V=fine["early"], decision_V=fine["vout_diff"],
                              refined_delta_V=fine["vout_diff"]-nominal["vout_diff"])))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--osdi", type=Path, help="enable StrongARM checks with BSIM-CMG 111")
    args = parser.parse_args()
    check_generator()
    check_ensemble()
    check_lags()
    check_tail()
    check_filter(args.mirch)
    if args.osdi:
        check_comparator(args.mirch, args.osdi)
