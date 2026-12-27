"""Compare settling on compressed lines with direct event replay."""
from collections import Counter
import json
from pathlib import Path
import random
import subprocess
import sys
import tempfile


def deck(rng):
    period = rng.choice([2, 4, 6, 8, 10])
    resistances = [10, 25, 50, 75, 150, 350]
    rs, rl = rng.choice(resistances), rng.choice(resistances)
    td = rng.choice(["1n", "1n", "1n", "892p", "1.2n"])
    start, end = rng.uniform(0, 200), rng.uniform(220, 280)
    hi = rng.uniform(-.15, 1.2)
    lo = rng.uniform(-.4, hi-.1)
    probe = rng.choice(["v(a)", "v(b)", "i(Vdrive)", "v(a,b)"])
    if probe.startswith("i"):
        lo, hi = lo/75, hi/75
    return f"""Vdrive d 0 pulse(-.1 1 500p 100p 100p 500p {period}n)
Rs d a {rs}
T1 a 0 b 0 z0=50 td={td}
Rl b 0 {rl}
.tran to=290n rtol=1e-8 atol=1e-10
.measure ready {probe} settled lower={lo:.15g} upper={hi:.15g} from={start:.15g}n to={end:.15g}n
"""


def measure(source, *args):
    p = subprocess.run([sys.argv[1], "-", *args], input=source, text=True,
                       capture_output=True, timeout=10)
    row = json.loads(p.stdout)
    assert row["solve"] == "ok", (source, row)
    return row["stats"]["method"], row["results"]["ready"]


counts = Counter()
worst = 0
rng = random.Random(43)
for _ in range(160):
    source = deck(rng)
    method, auto = measure(source)
    with tempfile.TemporaryDirectory() as tmp:
        direct, replay = measure(source, "--trace", Path(tmp) / "replay.csv")
    assert direct == "line-pwl", (source, direct)
    counts[method, auto["status"]] += 1
    assert auto["status"] == replay["status"], (source, auto, replay)
    if replay["status"] == "ok":
        delta = abs(auto["value"]-replay["value"])
        assert delta <= 1e-18, (source, auto, replay)
        worst = max(worst, delta)

for name, count in sorted(counts.items()):
    print(*name, count)
print("Maximum time difference", worst, "s")
