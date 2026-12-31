"""Summarize paired replay records. Flags are leads to investigate, never goldens."""
import argparse
from collections import Counter
import json
import math
from pathlib import Path


def status(run):
    if "issue" in run:
        return run["issue"]
    a = run["answer"]
    expected = {"ok": "ok", "incomplete": "ok", "failed": "failed", "invalid": "not_run"}
    if (a["status"] not in expected or expected[a["status"]] != a.get("solve")
            or run["exit"] != int(a["status"] != "ok")):
        return "protocol"
    return a["status"]


def readings(answer):
    """Index scalar readings by name, sweep coordinates and point number."""
    result = {(name,): value for name, value in answer.get("results", {}).items()}
    sweep = answer.get("sweep", {})
    for i, point in enumerate(sweep.get("points", [])):
        for name, value in point["results"].items():
            key = name, i, sweep["source"], sweep["unit"], point.get("outer_value"), point["value"]
            result[key] = value
    return result


def changes(old, new, counts):
    before, after = readings(old), readings(new)
    if before.keys() != after.keys():
        counts["different_probes_or_grid"] += 1
    worst = None
    mismatch = False
    for key, a in before.items():
        if key not in after:
            continue
        b = after[key]
        if (a["status"], a["unit"]) != (b["status"], b["unit"]):
            mismatch = True
            continue
        if a["status"] != "ok":
            continue
        x, y = a["value"], b["value"]
        if not (math.isfinite(x) and math.isfinite(y)):
            raise ValueError(f"nonfinite successful reading {key}")
        counts["paired_readings"] += 1
        if x == y:
            counts["identical_readings"] += 1
            continue
        relative = abs(x-y) / max(abs(x), abs(y))
        if relative > 0.01 and abs(x-y) > 1e-15:
            counts["flagged_readings"] += 1
            if worst is None or relative > worst["relative"]:
                worst = dict(key=key, relative=relative, unit=a["unit"], baseline=x, candidate=y)
    if mismatch:
        counts["changed_status_or_unit"] += 1
    if worst:
        counts["decks_with_flagged_values"] += 1
    return worst


def summarize(source, limit):
    totals = Counter()
    transitions = Counter()
    losses = Counter()
    values, work, slow, timeouts = [], [], [], []
    with source.open() as records:
        meta = json.loads(next(records))
        for line in records:
            row = json.loads(line)
            name = row["members"][0]
            a, b = row["baseline"], row["candidate"]
            left, right = status(a), status(b)
            transitions[f"{left} -> {right}"] += 1
            old, new = a.get("answer", {}), b.get("answer", {})
            if left == "ok" and right != "ok":
                losses[new.get("error", {}).get("code", right)] += 1
            if left == "ok" and right == "timeout":
                timeouts.append(name)
            if left not in ("ok", "incomplete") or right not in ("ok", "incomplete"):
                continue
            worst = changes(old, new, totals)
            if worst:
                values.append(dict(member=name, **worst))
            if left == right == "ok":
                for attr, minimum, series in (("wall", .05, slow), ("solves", 1000, work)):
                    x, y = ((a["wall"], b["wall"]) if attr == "wall" else
                            (old["stats"].get(attr), new["stats"].get(attr)))
                    if x and y and y > 3*x and y-x > minimum:
                        series.append(dict(member=name, baseline=x, candidate=y, ratio=y/x))
    if transitions.total() != meta["selected"]:
        raise ValueError(f"incomplete run ({transitions.total()} of {meta['selected']})")
    return dict(selected=meta["selected"], transitions=dict(sorted(transitions.items())),
                lost_ok=losses, comparisons=totals,
                retry_timeout=sorted(timeouts),
                retry_cost=sorted({d["member"] for d in slow + work}),
                drift=sorted(values, key=lambda item: -item["relative"])[:limit],
                slow_count=len(slow), work_count=len(work),
                slow_seconds=sorted(slow, key=lambda item: -item["ratio"])[:limit],
                solves=sorted(work, key=lambda item: -item["ratio"])[:limit])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path)
    parser.add_argument("--limit", type=int, default=10)
    args = parser.parse_args()
    print(json.dumps(summarize(args.records, args.limit), indent=2))
