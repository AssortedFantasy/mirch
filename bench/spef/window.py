"""Find and replay a worst crosstalk schedule with the whole extraction connected."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import subprocess
import time

from drive import ROOT, read_spef, terminals


def positive(text):
    x = float(text)
    if not math.isfinite(x) or x <= 0:
        raise argparse.ArgumentTypeError("expected a finite positive value")
    return x


def experiment(args):
    with read_spef(args.spef, corner=args.corner) as data:
        neighbors = data.neighbors(args.net)
        if not neighbors:
            raise ValueError("the victim needs at least one coupled neighbor")
        network = data.extract()
        pins = {p.name: network.nodes[p.name] for p in network.pins}
        fixed = [network.subckt(), network.instance(pins)]
        launches = {}
        for i, net in enumerate(network.nets):
            drive, loads = terminals(data.nets[net])
            if net == args.net:
                victims = loads if args.all_pins else [args.pin or loads[0]]
                if any(pin not in loads for pin in victims):
                    raise ValueError(f"receiver must be one of {loads}")
            rail = "0"
            if net in neighbors:
                launches[f"V{i}"] = net
                rail = f"a{i}"
            fixed.append(f"Rdrv{i} {rail} {pins[drive]} {args.ohms}")
            for j, load in enumerate(loads):
                fixed.append(f"Cload{i}_{j} {pins[load]} 0 {args.load_ff}f")
    stop = 10e-12+(args.delay_ps+args.rise_ps+230)*1e-12

    def deck(pin, delays=None, sample=None):
        target = f"v({pins[pin]})"
        lines = list(fixed)
        for key in launches:
            start = 10e-12+(delays[key] if delays else 0)
            end = 10e-12+args.rise_ps*1e-12+(delays[key] if delays else 0)
            lines.append(f"{key} a{key[1:]} 0 pwl(0 0 {start} 0 {end} 1)")
        lines.extend([f".tran to={stop}", f".measure peak {target} max"])
        if sample is not None:
            lines.append(f".measure witness {target} at={sample}")
        return "\n".join(lines)+"\n"

    return victims, launches, deck


def run(args, command, deck, *flags):
    p = subprocess.run([args.binary, command, "-", "--json", *flags],
                       text=True, input=deck, capture_output=True, timeout=args.timeout)
    if p.returncode:
        raise RuntimeError(p.stdout or p.stderr)
    return json.loads(p.stdout)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("spef", type=Path)
    cli.add_argument("net")
    selection = cli.add_mutually_exclusive_group()
    selection.add_argument("--pin", help="exact receiver pin (default first)")
    selection.add_argument("--all-pins", action="store_true", help="bound every receiver on the victim net")
    cli.add_argument("--jobs", type=int, default=1, help="concurrent receiver searches")
    cli.add_argument("--corner", choices=["min", "typ", "max"])
    cli.add_argument("--binary", type=Path, default=ROOT/"out/mirch")
    cli.add_argument("--delay-ps", type=positive, default=150.)
    cli.add_argument("--rise-ps", type=positive, default=10.)
    cli.add_argument("--ohms", type=positive, default=500.)
    cli.add_argument("--load-ff", type=positive, default=3.)
    cli.add_argument("--gap-v", type=positive, default=1e-7)
    cli.add_argument("--timeout", type=positive, default=600.)
    cli.add_argument("--save", type=Path, help="new folder for both decks and the launch map")
    cli.add_argument("--trap", action="store_true", help="also integrate the replay with small timesteps")
    args = cli.parse_args()
    if args.jobs < 1:
        cli.error("jobs must be positive")
    begin = time.perf_counter()
    victims, names, deck = experiment(args)
    gap = ["--gap", str(args.gap_v)]

    def evaluate(pin):
        base = deck(pin)
        sync = run(args, "skew", base, "--extract", *gap)
        independent = run(args, "skew", base, "--extract", *gap, "--all", f"0:{args.delay_ps}p")
        if independent["upper"] < sync["lower"]:
            raise ArithmeticError(f"{pin} cannot reproduce synchronous launch")
        return pin, sync, independent

    with ThreadPoolExecutor(args.jobs) as pool:
        scans = list(pool.map(evaluate, victims))
    # Max over pins and max over schedules commute. The pin giving
    # the strongest lower bound supplies a realizable witness even
    # when several upper intervals overlap.
    victim, sync, independent = max(scans, key=lambda item: item[2]["lower"])
    base = deck(victim)
    w = independent["witness"]
    assert set(w["delays"]) == names.keys()
    assert all(0 <= t <= args.delay_ps*1e-12 for t in w["delays"].values())
    replay = deck(victim, w["delays"], w["time"])
    result = run(args, "run", replay, "--extract")
    row = dict(receiver=victim, drivers=len(names), synchronous_V=[sync["lower"], sync["upper"]],
               independent_V=[independent["lower"], independent["upper"]],
               skew=independent["stats"], time_s=w["time"],
               witness_V=result["results"]["witness"]["value"],
               peak_V=result["results"]["peak"]["value"], method=result["stats"]["method"])
    if args.all_pins:
        for i, label in enumerate(("synchronous", "independent"), 1):
            row[f"all_{label}_V"] = [max(result[i][side] for result in scans)
                                     for side in ("lower", "upper")]
        row["receivers"] = len(scans)
        row["possible_winners"] = [pin for pin, _, r in scans if r["upper"] >= independent["lower"]]
    # Printing new absolute PWL corners rounds again. This is a numerical
    # replay check. The skew bound covers the original translated curves.
    slack = max(1e-8, args.gap_v)
    assert w["lower"]-slack <= row["witness_V"] <= w["upper"]+slack, row
    assert independent["lower"]-slack <= row["peak_V"] <= independent["upper"]+slack, row
    row["elapsed_s"] = time.perf_counter()-begin
    if args.save:
        args.save.mkdir(parents=True)
        (args.save/"quiet.cir").write_text(base)
        (args.save/"replay.cir").write_text(replay)
        (args.save/"schedule.json").write_text(json.dumps(
            dict(aggressors=names, synchronous=sync, independent=independent,
                 receiver=victim, rise_ps=args.rise_ps, ohms=args.ohms, load_ff=args.load_ff,
                 corner=args.corner, net=args.net), indent=2)+"\n")
        if args.all_pins:
            (args.save/"receivers.json").write_text(json.dumps(
                {pin: dict(synchronous=a, independent=b) for pin, a, b in scans}, indent=2)+"\n")
    if args.trap:
        sample_only = "\n".join(line for line in replay.splitlines()
                                if not line.startswith(".measure peak "))+"\n"
        trap = run(args, "run", sample_only, "tran.method=trap", "tran.rtol=1e-6", "tran.atol=1e-9")
        row["trap_V"] = trap["results"]["witness"]["value"]
        row["trap_steps"] = trap["stats"]["steps"]
        if abs(row["trap_V"]-row["witness_V"]) > 2e-6:
            raise ArithmeticError(row)
    print(json.dumps(row))


if __name__ == "__main__":
    main()
