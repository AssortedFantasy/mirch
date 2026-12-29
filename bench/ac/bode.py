"""Separate sweep interpolation error from solver error on series RLC filters."""
import bisect
import json
import math
from pathlib import Path
import random
import subprocess
import sys
import tempfile

DECK = """V1 a 0 ac 1
L1 a b 1m
C1 b c 1m
R1 c 0 1
.ac dec {density} 100 10Meg
.meas ac high max vm(c)
.meas ac low min vm(c)
.meas ac spread pp vm(c)
.meas ac avg avg vm(c)
.meas ac lower when vm(c)=.7071067811865476 rise=1
.meas ac upper when vm(c)=.7071067811865476 fall=1
.meas ac angle find vp(c) when vm(c)=.7071067811865476 fall=1
"""


def evaluate(row, resonance, quality):
    if row["status"] != "ok":
        raise ValueError((row["case"], row.get("error"), row.get("results")))
    values = {k: v["value"] for k, v in row["results"].items()}
    hz = [x["value"] for x in row["sweep"]["points"]]
    # H(jw) = R / (R + j(wL - 1/(wC))).
    mag = [1/math.hypot(1, quality*(f/resonance-resonance/f)) for f in hz]
    area = math.fsum(.5*(a+b)*(y-x) for a, b, x, y in zip(mag, mag[1:], hz, hz[1:]))
    errors = [abs(values["low"]-min(mag)), abs(values["high"]-max(mag)),
              abs(values["avg"]-area/(hz[-1]-hz[0])),
              abs(values["spread"]-(max(mag)-min(mag)))]
    for key, sign in (("lower", -1), ("upper", 1)):
        limit = resonance*(math.sqrt(1+(.5/quality)**2)+sign*.5/quality)
        i = bisect.bisect_left(hz, limit)
        x, y = hz[i-1], hz[i]
        result = row["results"][key]
        if result["bracket_hz"] != [x, y] or result["crossings"] != 1:
            raise ValueError((row["case"], key, [x, y], result))
        interpolated = x+(y-x)*(math.sqrt(.5)-mag[i-1])/(mag[i]-mag[i-1])
        errors.append(abs(values[key]/interpolated-1))
    if max(errors) > 1e-10:
        raise ValueError((row["case"], "sampled response mismatch", errors))
    return {
        "projected_sample_error": max(errors[:4]),
        "interpolated_frequency_relative_error": max(errors[4:]),
        "bandwidth_relative_error": abs((values["upper"]-values["lower"])*quality/resonance-1),
        "phase_error_deg": abs(values["angle"]+45),
    }


def main(binary):
    rng = random.Random(4438)
    with tempfile.TemporaryDirectory() as tmp:
        deck = Path(tmp)/"filter.cir"
        cases, requests = [], []
        for k in range(64):
            f0 = 10**rng.uniform(3, 6)
            r = 10**rng.uniform(0, 6)
            q = 10**rng.uniform(math.log10(.2), math.log10(40))
            inductance = q*r/(math.tau*f0)
            capacitance = 1/(math.tau*f0*q*r)
            cases.append((f0, q))
            requests.append(f'{k} "{deck if k == 0 else "-"}" R1.r={r:.17e} '
                            f'L1.l={inductance:.17e} C1.c={capacitance:.17e}\n')
        for density, options in [(200, []), (200, ["--generic"]), (800, [])]:
            deck.write_text(DECK.format(density=density))
            child = subprocess.run([binary, *options, "--stream", "--reuse"],
                                   input="".join(requests), text=True, stdout=subprocess.PIPE,
                                   timeout=60, check=True)
            scores = [evaluate(json.loads(line), *case)
                      for case, line in zip(cases, child.stdout.splitlines(), strict=True)]
            worst = {k: max(score[k] for score in scores) for k in scores[0]}
            print(json.dumps(dict(per_decade=density, generic=bool(options), **worst)))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "out/mirch")
