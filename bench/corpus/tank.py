"""Independent endpoint check for the cubic charge tanks at 20 microseconds."""
import argparse
import functools
import json
import math
from pathlib import Path
import re


@functools.cache
def endpoint(amplitude, intervals):
    # Q=(v+.5v^3) nC. Put v=A cos(theta) in the conserved energy.
    # The sign of i follows sin(theta), including after a turning point.
    def factor(c):
        return math.sqrt(1 + .75 * amplitude**2 * (1 + c*c))

    def dt(theta):
        c = math.cos(theta)
        return math.sqrt(1e-15) * (1 + 1.5 * (amplitude*c)**2) / factor(c)

    def elapsed(angle):
        h = angle / intervals
        return h/3 * (dt(0) + dt(angle) + math.fsum(
            (4 if i % 2 else 2) * dt(i*h) for i in range(1, intervals)))

    lo, hi = 0, math.tau
    remaining = 20e-6 % elapsed(hi)
    for _ in range(55):
        mid = (lo + hi) / 2
        if elapsed(mid) < remaining:
            lo = mid
        else:
            hi = mid
    c = math.cos(mid)
    return amplitude*c, math.sqrt(1e-3) * amplitude * math.sin(mid) * factor(c)


def compare(records):
    count = 0
    with records.open() as source:
        next(source)
        for line in source:
            row = json.loads(line)
            name = Path(row["members"][0]).name
            match = re.fullmatch(r"tank_bdf_c3_ic([0-9.]+)_rt1e-([4-7])\.sp", name)
            if not match:
                continue
            count += 1
            a = float(match[1])
            truth = endpoint(a, 2048)
            if max(abs(x-y) for x, y in zip(truth, endpoint(a, 1024))) > 1e-9:
                raise ValueError(f"quadrature did not settle for {a} V")
            values = {}
            for role in ("baseline", "candidate"):
                results = row[role]["answer"]["results"]
                values[role] = [results[k]["value"] for k in ("v", "i")]
            print(json.dumps(dict(deck=name, prediction=truth, **values)))
    if not count:
        raise ValueError("no cubic charge tanks found")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path)
    compare(parser.parse_args().records)
