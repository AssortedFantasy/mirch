"""Exact small-grid checks. Pass --large to include the 32,512-resistor grid."""

import argparse
from fractions import Fraction
from itertools import product
import json
import subprocess


def edges(n):
    for i in range(n*n):
        if i % n < n-1:
            yield i, i+1
        if i < n*(n-1):
            yield i, i+n


def exact_solution(n, source, percent, assignment):
    # Independently solve the grounded system by fraction-free elimination.
    # The common scale (100-p)*(100+p) clears all denominators.
    m = n*n-1
    a = [[0]*(m+1) for _ in range(m)]
    for (i, j), sign in zip(edges(n), assignment, strict=True):
        g = 100 * (100 - (percent if sign == "+" else -percent))
        a[i][i] += g
        if j != m:
            a[j][j] += g
            a[i][j] -= g
            a[j][i] -= g
    a[source][-1] = 10000 - percent**2
    previous = 1
    for k in range(m-1):
        pivot = a[k][k]
        # Only the next n rows can touch this column. A row entering
        # the band needs the accumulated determinant scale just once.
        for i in range(k+1, min(k+n+1, m)):
            row = a[i]
            divisor = 1 if i == k+n else previous
            for j in range(k+1, min(i+n+1, m)):
                row[j] = (pivot*row[j] - row[k]*a[k][j]) // divisor
            row[m] = (pivot*row[m] - row[k]*a[k][m]) // divisor
        previous = pivot
    # Keep a common denominator equal to the determinant.
    det = a[-1][-2]
    values = [0]*m
    for i in reversed(range(m)):
        values[i] = (a[i][-1]*det - sum(a[i][j]*values[j] for j in range(i+1, m))) // a[i][i]
    return values, det


def exact(n, source, probe, percent, assignment):
    values, det = exact_solution(n, source, percent, assignment)
    return Fraction(values[probe], det)


def run(binary, case, code=0):
    cmd = [binary, *map(str, case)]
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
    if result.returncode != code:
        raise AssertionError(f"{' '.join(cmd)} expected exit {code} got {result.returncode}"
                             f"\n{result.stderr}\n{result.stdout[:200]}")
    if code == 2:
        return
    data = json.loads(result.stdout)
    for key in ("min", "max"):
        obj = data[key]
        if code:
            if obj["status"] != "unresolved" or "corner" in obj or "lower_pV" in obj:
                raise AssertionError((cmd, key, obj))
            continue
        if obj["status"] != "proved" or obj["remaining"][-1] != 0:
            raise AssertionError((cmd, key, obj))
        if len(obj["corner"]) != 2*case[0]*(case[0]-1) or set(obj["corner"]) - set("+-"):
            raise AssertionError((cmd, key, "invalid corner assignment"))
    return data


def check_envelope(case, result, target, key):
    obj = result[key]
    if not (obj["lower_pV"] <= target * 10**12 <= obj["upper_pV"] <= obj["lower_pV"] + 1000):
        raise AssertionError((case, key, float(target), obj["lower_pV"], obj["upper_pV"]))


def check(binary, large):
    for case in [(2, 1, 2, 1), (3, 0, 7, 1), (3, 1, 3, 1)]:
        n = case[0]
        data = run(binary, case)
        values = {"".join(a): exact(*case, a) for a in product("+-", repeat=2*n*(n-1))}
        for key, extremum in (("min", min), ("max", max)):
            target = extremum(values.values())
            if values[data[key]["corner"]] != target:
                raise AssertionError((case, key, "incorrect witness", data[key]))
            check_envelope(case, data, target, key)

    # An independent solve of the reported assignment on nonsymmetric grids.
    for case in [(4, 0, 14, 5), (7, 4, 34, 1)]:
        data = run(binary, case)
        for key in ("min", "max"):
            check_envelope(case, data, exact(*case, data[key]["corner"]), key)

    run(binary, (3, 1, 3, 30), code=1)
    run(binary, (3, 8, 2), code=2)
    run(binary, (5, 0, 1, 0), code=2)
    run(binary, (5, 0, 1, "1x"), code=2)
    if large:
        case = (16, 0, 245, 1)
        data = run(binary, case)
        n, source, probe, _ = case
        nominal = "+" * (2*n*(n-1))
        x, _ = exact_solution(n, source, 0, nominal)
        z, _ = exact_solution(n, probe, 0, nominal)
        x.append(0)
        z.append(0)
        for key in ("min", "max"):
            obj = data[key]
            sense = 1 if key == "max" else -1
            flipped = [(i, j) for (i, j), sign in zip(edges(n), obj["corner"], strict=True)
                       if ((x[i]-x[j])*(z[i]-z[j])*sense > 0) != (sign == "+")]
            expected = [(24, 40)] if key == "max" else [(8, 24), (169, 185)]
            if flipped != expected:
                raise AssertionError((case, key, "nominal derivative discrepancies", flipped))
            check_envelope(case, data, exact(*case, obj["corner"]), key)
            if len(obj["remaining"]) < 3:
                raise AssertionError((case, key, "unexpected single-round proof"))

        case = (128, 0, 16298, 1)
        forward = run(binary, case)
        reverse = run(binary, (128, 16298, 0, 1))
        for key, low, high in (("min", 2972603976000, 2972603977000),
                                ("max", 3040164692000, 3040164693000)):
            x, y = forward[key], reverse[key]
            if (not low < x["lower_pV"] <= x["upper_pV"] < high
                    or x["corner"] != y["corner"]
                    or max(x["lower_pV"], y["lower_pV"]) > min(x["upper_pV"], y["upper_pV"])):
                raise AssertionError((case, key, "incorrect enclosure or failed reciprocity"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", nargs="?", default="out/corner")
    parser.add_argument("--large", action="store_true")
    args = parser.parse_args()
    check(args.binary, args.large)
