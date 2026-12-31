"""Drive every extracted net, or compare three switching patterns on a coupled pair."""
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
    return sources[0], next(p.name for p in net.pins if p.name != sources[0])


def drive(data, rc, pattern, pair):
    # One synthetic driver resistance and one extra receiver load per net.
    # Match by source pin identity even if extraction order changes.
    bindings = {p.name: rc.nodes[p.name] for p in rc.pins}
    lines = [rc.subckt(), rc.instance(bindings), "Va src 0 pulse(0 1 10p 10p 10p 2n 5n)"]
    if pattern != "same":
        other = "0" if pattern == "quiet" else "pulse(1 0 10p 10p 10p 2n 5n)"
        lines.append("Vb aggressor 0 " + other)
    outputs = {}
    for i, name in enumerate(rc.nets):
        pin, load = terminals(data.nets[name])
        source = "src"
        if pair and name not in pair:
            source = "0"
        elif pair and name == pair[1] and pattern != "same":
            source = "aggressor"
        lines += [f"Rdrv{i} {source} {bindings[pin]} 500", f"Cload{i} {bindings[load]} 0 3f"]
        outputs[name] = bindings[load]
    lines.append(".tran to=200p")
    probes = [outputs[pair[0]]] if pair else list(outputs.values())[::max(1, len(outputs)//20)]
    for i, y in enumerate(probes):
        lines.append(f".measure e{i} v({y}) rise=1 level=.5")
    if pattern == "quiet":
        lines.append(f".measure glitch v({outputs[pair[1]]}) max")
    return "\n".join(lines) + "\n.end\n"


def solve(deck, options):
    proc = subprocess.run([args.mirch, "run", "-", "--json", *options],
                          text=True, input=deck, capture_output=True, timeout=240)
    if proc.returncode:
        raise RuntimeError(proc.stderr or proc.stdout[:600])
    row = json.loads(proc.stdout)
    return {k: m["value"] for k, m in row["results"].items()}, row["stats"]


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("spef", type=Path)
    cli.add_argument("--mirch", default="out/mirch")
    cli.add_argument("--pair", nargs=2, metavar=("VICTIM", "NEIGHBOR"),
                     help="drive only these two nets, grounding all cut capacitors")
    cli.add_argument("--full", action="store_true",
                     help="keep other nets when using --pair, holding their drivers low through 500 ohms")
    cli.add_argument("--refine", action="store_true", help="compare to tighter trapezoidal runs")
    args = cli.parse_args()
    start = time.perf_counter()
    data = read_spef(args.spef)
    if args.pair:
        a, b = args.pair
        if b not in data.neighbors(a):
            cli.error(f"{a!r} and {b!r} are not coupled")
        rc = data.extract() if args.full else data.extract(a, b, boundary="ground")
    elif args.full:
        cli.error("--full requires --pair")
    else:
        rc = data.extract()
    print(json.dumps(rc.summary()), flush=True)
    for pattern in (("same", "quiet", "opposite") if args.pair else ("same",)):
        deck = drive(data, rc, pattern, args.pair)
        values, stats = solve(deck, [])
        row = dict(pattern=pattern, method=stats["method"], steps=stats["steps"],
                   elapsed_s=time.perf_counter()-start, readings=values)
        if args.refine:
            ref, _ = solve(deck, ["tran.method=trap", "tran.rtol=1e-6", "tran.atol=1e-9"])
            row["max_crossing_delta_s"] = max(abs(ref[k]-v) for k,v in values.items() if k != "glitch")
            if "glitch" in values:
                row["glitch_delta_V"] = values["glitch"]-ref["glitch"]
        print(json.dumps(row), flush=True)
        start = time.perf_counter()
