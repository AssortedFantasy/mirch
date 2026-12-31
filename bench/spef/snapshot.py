"""At a crosstalk witness, read every receiver and find the worst quiet pin."""
import argparse
import csv
import json
import math
from pathlib import Path
import time

from drive import ROOT, read_spef, terminals
from window import positive, run


def dense(network, drivers, receivers, args, sample):
    """Independent untrimmed nodal solve in kOhm, fF, ps, V."""
    import numpy as np
    from scipy.linalg import eigh

    idx = {name: i for i, name in enumerate(network.nodes)}
    n = len(idx)
    if n > 8192:
        raise ValueError(f"{n} dense rows. Omit --dense for large networks.")
    g, c = np.zeros((2, n, n))
    for part in network.components:
        if part.name.startswith("R"):
            matrix, weight = g, 1000/part.value
        elif part.name.startswith("C"):
            matrix, weight = c, 1e15*part.value
        else:
            raise ValueError("the dense reference needs positive resistances")
        i = idx[part.a]
        matrix[i, i] += weight
        if part.b is not None:
            j = idx[part.b]
            matrix[j, j] += weight
            matrix[j, i] -= weight
            matrix[i, j] -= weight
    for pin, _ in drivers:
        g[idx[pin], idx[pin]] += 1000/args.ohms
    for _, pin, _ in receivers:
        c[idx[pin], idx[pin]] += args.load_ff
    tau, u = eigh(c, g)
    if tau[0] < -1e-11*tau[-1]:
        raise ArithmeticError(f"negative RC time {tau[0]} ps")
    tau = np.maximum(tau, 1e-30)
    y = np.zeros(n)
    for pin, edge in drivers:
        if not edge or sample <= edge[0]:
            continue
        start, end = edge
        width = (end-start)*1e12
        active = min(width, (sample-start)*1e12)
        age = max(0, (sample-end)*1e12)
        lag = -tau*np.expm1(-active/tau)*np.exp(-age/tau)
        y += u[idx[pin]]*(1000/args.ohms)*(active-lag)/width
    v = u @ y
    return [float(v[idx[p]]) for _, p, _ in receivers]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spef", type=Path)
    parser.add_argument("schedule", type=Path, help="schedule.json from window.py")
    parser.add_argument("--at-ps", type=positive, help="override observation time")
    parser.add_argument("--limit-v", type=positive, default=.125)
    parser.add_argument("--corner", choices=("min", "typ", "max"))
    parser.add_argument("--rise-ps", type=positive)
    parser.add_argument("--ohms", type=positive)
    parser.add_argument("--load-ff", type=positive)
    parser.add_argument("--binary", type=Path, default=ROOT/"out/mirch")
    parser.add_argument("--timeout", type=positive, default=60.)
    parser.add_argument("--dense", action="store_true", help="also compare every pin with SciPy")
    parser.add_argument("--csv", type=Path, help="new file for named pin voltages")
    parser.add_argument("--save", type=Path, help="new file for the generated transient input")
    args = parser.parse_args()
    start = time.perf_counter()
    schedule = json.loads(args.schedule.read_text())
    for key, default in (("corner", None), ("load_ff", 3.), ("rise_ps", 10.), ("ohms", 500.)):
        if getattr(args, key) is None:
            setattr(args, key, schedule.get(key, default))
    witness = schedule["independent"]["witness"]
    delays = witness["delays"]
    sample = args.at_ps*1e-12 if args.at_ps else witness["time"]
    with read_spef(args.spef, corner=args.corner) as data:
        network = data.extract()
        pins = {p.name: network.nodes[p.name] for p in network.pins}
        drivers, receivers = [], []
        lines = [network.subckt(), network.instance(pins)]
        for i, net in enumerate(network.nets):
            driver, loads = terminals(data.nets[net])
            source = f"V{i}"
            rail, edge = "0", None
            if source in delays:
                if schedule["aggressors"][source] != net:
                    raise ValueError(f"schedule does not match {net!r}")
                rail = f"a{i}"
                lo = 10e-12+delays[source]
                hi = lo+args.rise_ps*1e-12
                edge = lo, hi
                lines.append(f"{source} {rail} 0 pwl(0 0 {lo} 0 {hi} 1)")
            drivers.append((driver, edge))
            lines.append(f"Rdrv{i} {rail} {pins[driver]} {args.ohms}")
            for j, pin in enumerate(loads):
                lines.append(f"Cload{i}_{j} {pins[pin]} 0 {args.load_ff}f")
                receivers.append((net, pin, edge is None))
    if sum(bool(e) for _, e in drivers) != len(delays):
        raise ValueError("schedule mentions a missing aggressor")
    lines.append(f".tran to={sample}")
    for i, (_, pin, _) in enumerate(receivers):
        lines.append(f".measure r{i} v({pins[pin]}) at={sample}")
    deck = "\n".join(lines)+"\n"
    if args.save:
        with args.save.open("x") as stream:
            stream.write(deck)
    tick = time.perf_counter()
    report = run(args, "run", deck, "--extract")
    finish = time.perf_counter()
    values = [report["results"][f"r{i}"]["value"] for i in range(len(receivers))]
    if not all(map(math.isfinite, values)):
        raise ArithmeticError("nonfinite receiver voltage")
    quiet = [(v, net, pin) for v, (net, pin, held) in zip(values, receivers) if held]
    peak, net, pin = max(quiet)
    row = dict(method=report["stats"]["method"], at_s=sample, receivers=len(values),
               quiet=len(quiet), above_limit=sum(v > args.limit_v for v, _, _ in quiet),
               limit_V=args.limit_v, highest_quiet_V=peak, pin=pin, net=net,
               run_s=finish-tick, elapsed_s=finish-start)
    if args.dense:
        expected = dense(network, drivers, receivers, args, sample)
        error = max(abs(x-y) for x, y in zip(values, expected))
        row.update(dense_max_error_V=error, dense_s=time.perf_counter()-finish)
        if not all(map(math.isfinite, expected)) or error > 1e-9:
            raise ArithmeticError(row)
    if args.csv:
        with args.csv.open("x", newline="") as stream:
            out = csv.writer(stream)
            out.writerow(("net", "pin", "held_low", "time_s", "voltage_V"))
            for item, value in zip(receivers, values):
                out.writerow((*item, sample, value))
    print(json.dumps(row))


if __name__ == "__main__":
    main()
