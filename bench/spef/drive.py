"""Drive a distributed extraction or check every receiver under three neighbor patterns."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "python"))
from mirch.spef import read_spef


def terminals(net):
    sources = [p.name for p in net.pins if (p.kind, p.direction) in (("I", "O"), ("P", "I"))]
    if len(sources) != 1:
        raise ValueError(f"{net.name}: expected one driver, got {sources}")
    receivers = [p.name for p in net.pins if p.name != sources[0]]
    if not receivers:
        raise ValueError(f"{net.name}: no receiver")
    return sources[0], receivers


def drive(data, rc, pattern, args):
    # Preserve the original one-load control when changing which pins we measure.
    pair = args.pair
    bindings = {p.name: rc.nodes[p.name] for p in rc.pins}
    lines = [rc.subckt(), rc.instance(bindings), "Va src 0 pulse(0 1 10p 10p 10p 2n 5n)"]
    if pair:
        start = 10 + args.skew_ps
        wave = "1 0" if pattern == "opposite" else "0 1"
        other = "0" if pattern == "quiet" else f"pulse({wave} {start}p 10p 10p 2n 5n)"
        lines.append("Vb aggressor 0 " + other)
    outputs = {}
    for i, name in enumerate(rc.nets):
        pin, receivers = terminals(data.nets[name])
        source = "src" if not pair or name == pair[0] else "aggressor" if name == pair[1] else "0"
        lines.append(f"Rdrv{i} {source} {bindings[pin]} 500")
        for j, load in enumerate(receivers if args.load_each else receivers[:1]):
            lines.append(f"Cload{i}_{j} {bindings[load]} 0 3f")
        outputs[name] = receivers
    lines.append(".tran to=200p")
    if pair:
        probes = outputs[pair[0]]
    else:
        probes = [loads[0] for loads in list(outputs.values())[::max(1, len(outputs)//20)]]
    for i, pin in enumerate(probes):
        lines.append(f".measure e{i} v({bindings[pin]}) rise=1 level=.5")
        if pair:
            lines.append(f".measure held{i} v({bindings[pin]}) settled lower=.5")
            if args.deadline_ps is not None:
                lines.append(f".measure sample{i} v({bindings[pin]}) at={args.deadline_ps}p")
    if pattern == "quiet":
        for i, pin in enumerate(outputs[pair[1]]):
            lines.append(f".measure glitch{i or ''} v({bindings[pin]}) max")
    return "\n".join(lines) + "\n.end\n", probes, outputs.get(pair[1]) if pair else None


def solve(binary, deck, options=()):
    proc = subprocess.run([binary, "run", "-", "--json", *options],
                          text=True, input=deck, capture_output=True, timeout=240)
    if not proc.stdout:
        raise RuntimeError(proc.stderr or f"exit {proc.returncode}")
    row = json.loads(proc.stdout)
    if row.get("solve") != "ok" or proc.returncode != int(row["status"] == "incomplete"):
        raise RuntimeError(row.get("error", proc.stderr or proc.stdout[:600]))
    return row


def report(result, probes, far, pattern, args):
    measurements = result["results"]
    values = {k: m.get("value") for k, m in measurements.items()}
    row = dict(pattern=pattern, method=result["stats"]["method"], steps=result["stats"]["steps"],
               readings=values)
    if result["status"] == "incomplete":
        row["incomplete"] = {k: m["status"] for k, m in measurements.items() if m["status"] != "ok"}
    row["receivers"] = receivers = {}
    for i, name in enumerate(probes):
        r = receivers[name] = {"first_s": values[f"e{i}"]}
        if not args.pair:
            continue
        r["extra_f"] = 3e-15 if args.load_each or i == 0 else 0.
        r["held_s"] = values[f"held{i}"]
        r["status"] = measurements[f"held{i}"]["status"]
        if args.deadline_ps is not None:
            r["at_deadline_V"] = values[f"sample{i}"]
    if args.pair:
        # A partial maximum across just the receivers which crossed is misleading.
        valid = all(r["held_s"] is not None for r in receivers.values())
        row["latest_held_pin"] = max(probes, key=lambda p: receivers[p]["held_s"]) if valid else None
        if args.deadline_ps is not None:
            row["deadline_s"] = deadline = args.deadline_ps*1e-12
            row["late"] = [p for p, r in receivers.items()
                           if r["status"] == "not_settled" or
                           (r["held_s"] is not None and r["held_s"] > deadline)]
            row["all_held_by_deadline"] = False if row["late"] else True if valid else None
    if pattern == "quiet":
        row["quiet_peak_V"] = {p: values[f"glitch{i or ''}"] for i, p in enumerate(far)}
    return row


def compare(row, result, ref):
    a, b = result["results"], ref["results"]
    if a.keys() != b.keys():
        raise ValueError("measurement sets differ")
    for unit, label in (("s", "max_crossing_delta_s"), ("V", "max_voltage_delta_V")):
        comparable = [abs(m["value"]-b[k]["value"]) for k, m in a.items()
                      if m["unit"] == unit and m["status"] == b[k]["status"] == "ok"]
        if comparable:
            row[label] = max(comparable)
    if "glitch" in a:
        row["glitch_delta_V"] = a["glitch"]["value"] - b["glitch"]["value"]
    changed = {k: [m["status"], b[k]["status"]] for k, m in a.items() if m["status"] != b[k]["status"]}
    if changed:
        row["status_changes"] = changed


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("spef", type=Path)
    cli.add_argument("--mirch", default="out/mirch")
    cli.add_argument("--pair", nargs=2, metavar=("VICTIM", "NEIGHBOR"),
                     help="drive only these two nets, grounding all cut capacitors")
    cli.add_argument("--full", action="store_true",
                     help="keep other nets when using --pair, holding their drivers low through 500 ohms")
    cli.add_argument("--deadline-ps", type=float, help="check every victim pin through 200 ps")
    cli.add_argument("--skew-ps", type=float, default=0., help="delay of neighbor relative to victim")
    cli.add_argument("--load-each", action="store_true", help="add 3 fF on every receiver instead of one per net")
    cli.add_argument("--compact", action="store_true", help="combine exact series and parallel elements")
    cli.add_argument("--refine", action="store_true", help="compare to tighter trapezoidal runs")
    args = cli.parse_args()
    if not args.pair and (args.full or args.skew_ps or args.deadline_ps is not None):
        cli.error("--full, --skew-ps and --deadline-ps require --pair")
    if not -10 <= args.skew_ps <= 180:
        cli.error("the neighbor ramp must fit in 0..200 ps")
    if args.deadline_ps is not None and not 0 <= args.deadline_ps <= 200:
        cli.error("the deadline must be in 0..200 ps")
    start = time.perf_counter()
    data = read_spef(args.spef)
    if args.pair:
        a, b = args.pair
        if b not in data.neighbors(a):
            cli.error(f"{a!r} and {b!r} are not coupled")
        rc = data.extract() if args.full else data.extract(a, b, boundary="ground")
    else:
        rc = data.extract()
    summary = rc.summary()
    if args.compact:
        rc = rc.compact()
        summary["compaction"] = {k: v for k, v in rc.report.items() if k != "source"}
    print(json.dumps(summary), flush=True)
    for pattern in (("same", "quiet", "opposite") if args.pair else ("same",)):
        deck, probes, far = drive(data, rc, pattern, args)
        result = solve(args.mirch, deck)
        row = report(result, probes, far, pattern, args)
        row["elapsed_s"] = time.perf_counter()-start
        if args.refine:
            ref = solve(args.mirch, deck, ("tran.method=trap", "tran.rtol=1e-6", "tran.atol=1e-9"))
            compare(row, result, ref)
        print(json.dumps(row), flush=True)
        start = time.perf_counter()
