"""Compare Mirch decisions and measurement spreads across run_suite.py reports."""

import argparse
import json
from pathlib import Path

from run_suite import EXPECTED, check_result


def observations(report):
    readings = {}
    for item in report["cases"]:
        deck = item["deck"]
        name = Path(deck).stem
        row = item["engines"]["mirch"]
        if "error" in row or row["solve"] != "ok":
            raise ValueError(f"{deck} failed: {row.get('error', row.get('solve'))}")
        results = row["results"]
        if not results or results.keys() != row["units"].keys():
            raise ValueError(f"{deck} has missing measurements or units")
        missing = None in results.values()
        if row["status"] != ("incomplete" if missing else "ok") or row["rc"] != int(missing):
            raise ValueError(f"{deck} inconsistent result status")
        decision = check_result(name, results)
        if decision is not row["meets_spec"] or decision is not EXPECTED.get(name):
            raise ValueError(f"{deck} decision changed")
        for probe, value in results.items():
            key = (deck, probe)
            if key in readings:
                raise ValueError(f"duplicate {deck} {probe}")
            unit = row["units"][probe]
            if not isinstance(unit, str) or not unit:
                raise ValueError(f"invalid {deck} {probe}")
            readings[key] = (item["sha256"], unit, value)
    if not readings:
        raise ValueError("empty run")
    return readings


def spreads(reports):
    runs = [observations(r) for r in reports]
    for run in runs[1:]:
        diff = runs[0].keys() ^ run.keys()
        if diff:
            raise ValueError("different measurements at " + " ".join(min(diff)))
    maxima = {}
    misses = 0
    for key, (digest, unit, nominal) in runs[0].items():
        values = []
        for run in runs:
            sha, u, v = run[key]
            if (sha, u, v is None) != (digest, unit, nominal is None):
                raise ValueError("changed input, unit or crossing at " + " ".join(key))
            values.append(v)
        if nominal is None:
            misses += 1
            continue
        delta = max(values) - min(values)
        if unit not in maxima or maxima[unit]["spread"] < delta:
            maxima[unit] = dict(deck=key[0], measurement=key[1], spread=delta, values=values)
    return dict(readings=len(runs[0])-misses, absent_crossings=misses, by_unit=maxima)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reports", nargs="+", type=Path)
    args = parser.parse_args()
    if len(args.reports) < 2:
        parser.error("supply at least two reports")
    try:
        result = spreads([json.loads(path.read_text()) for path in args.reports])
        print(json.dumps(result, indent=2, allow_nan=False))
    except (OSError, KeyError, TypeError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
