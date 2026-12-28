"""Hold out every midpoint of the matched channel in docs/research/integrity.md."""

import cmath
import json
import math
from pathlib import Path
import subprocess
import tempfile


STEP = 10_000_000
INTERVALS = 2000
TAU = 100e-12


def response(f_hz, delay_s):
    s = 1j * math.tau * f_hz
    return cmath.exp(-s * delay_s) / (1 + s * TAU)


def replay(exe):
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "channel.s2p"
        with path.open("w") as out:
            print("# Hz S RI R 50", file=out)
            for i in range(INTERVALS + 1):
                f = i * STEP
                t = response(f, 1e-9)
                print(f, 0, 0, t.real, t.imag, t.real, t.imag, 0, 0, file=out)

        def score(*options):
            cmd = [exe, "ports", "--generic", "--network", path, "tx,0,rx,0", *options,
                   "--port", "tx,0,50", "--port", "rx,0,50", "--linear",
                   str(STEP//2), str(INTERVALS*STEP - STEP//2), str(INTERVALS)]
            row = json.loads(subprocess.check_output(cmd, timeout=10))
            assert row["networks"][0]["interpolated"] == INTERVALS
            assert len(row["points"]) == INTERVALS
            worst = 0.
            for i, point in enumerate(row["points"]):
                f = (i + .5) * STEP
                assert abs(point["hz"]-f) < 1e-4
                actual = complex(*point["s"][1][0])
                worst = max(worst, abs(actual-response(f, 1e-9)))
            return worst

        raw = score()
        shifted = score("--network-delays", "500p,500p")
    # For a chord of width h in angular frequency, the error is bounded
    # by h²/8 times sup |H''|. Removing known delay leaves the pole alone.
    h = math.tau * STEP
    assert raw <= h*h/8 * (1e-18 + 2e-9*TAU + 2*TAU**2), raw
    assert shifted <= h*h/8 * (2*TAU**2), shifted

    # At the sample frequencies, even perfect data cannot distinguish a
    # 1 ns advance from a 99 ns delay. Midpoint phases differ by pi.
    def mismatch(f):
        return abs(response(f, -1e-9) - response(f, 99e-9))

    ambiguity = max(mismatch(i * STEP) for i in range(INTERVALS + 1))
    separation = mismatch(STEP/2)
    assert ambiguity < 1e-11 and separation > 1.99
    return {"midpoints": INTERVALS, "max_abs_s21_error": raw,
            "known_delay_max_abs_s21_error": shifted,
            "alias_sample_difference": ambiguity, "alias_first_midpoint_difference": separation}


if __name__ == "__main__":
    print(json.dumps(replay("out/mirch"), indent=2))
