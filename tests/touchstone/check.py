"""Check both directions after exporting an AC experiment as Touchstone 2.0."""

import math
from pathlib import Path
import subprocess
import sys

args = [sys.argv[1], "ports", Path(__file__).with_name("buffer.cir"),
        "--port", "a,0,50", "--port", "b,0,75", "--touchstone"]


def sweep(first, second):
    return subprocess.run([*args, "--freq", first, "--freq", second],
                          text=True, capture_output=True, timeout=10)


run = sweep("1Meg", "10Meg")
assert run.returncode == 0, run.stderr
header, rows = run.stdout.split("[Network Data]\n")
assert "[Two-Port Data Order] 21_12\n" in header
assert "[Reference] 50 75\n" in header
low, high, end = rows.splitlines()
assert end == "[End]"
for line, hz in [(low, 1e6), (high, 1e7)]:
    freq, r11, i11, r21, i21, r12, i12, r22, i22 = map(float, line.split())
    assert freq == hz
    target = math.sqrt(50 / 75) / (1 + 1j * math.tau * freq * 100e-9)
    assert abs(complex(r21, i21) - target) < 1e-12, (line, target)
    for residual in [complex(r11, i11), complex(r12, i12), complex(r22, i22)]:
        assert abs(residual) < 1e-12, line

# A failed sweep must leave no plausible first point in redirected output.
for second in ["1Meg", "100k"]:
    failed = sweep("1Meg", second)
    assert failed.returncode != 0 and failed.stderr and not failed.stdout, failed
