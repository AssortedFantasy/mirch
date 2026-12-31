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
    y, slope = np.zeros((2, n))
    for pin, edge in drivers:
        if not edge or sample <= edge[0]:
            continue
        start, end = edge
        width = (end-start)*1e12
        active = min(width, (sample-start)*1e12)
        age = max(0, (sample-end)*1e12)
        lag = -tau*np.expm1(-active/tau)*np.exp(-age/tau)
        step = u[idx[pin]]*(1000/args.ohms)/width
        y += step*(active-lag)
        slope += step*(lag/tau)
    v = u @ y
    # dE/dt = v^T C v'. With fF and ps the product is in mW.
    storage = float(v @ c @ (u @ slope))*1e-3
    return {pin: float(v[i]) for pin, i in idx.items()}, storage


def wire_power(row, network, owners, drivers, sample, readings, args, control):
    """Attribute instantaneous loss to the actual SPEF records."""
    wire = [r for r in network.components if r.name.startswith("R")]
    currents = [readings[f"wire{r.line}"]["value"] for r in wire]
    launch = [readings[f"pad{i}"]["value"] for i in range(len(drivers))]

    def rail(edge):
        if not edge:
            return 0.
        start, end = edge
        return min(1., max(0., (sample-start)/(end-start)))

    delivered = math.fsum(rail(e)*i for (_, e), i in zip(drivers, launch))
    pad_loss = math.fsum(i*i*args.ohms for i in launch)
    loss = [i*i*r.value for i, r in zip(currents, wire)]
    total = math.fsum(loss)
    storage = delivered-pad_loss-total
    row.update(resistors=len(wire), supplied_W=delivered, driver_loss_W=pad_loss,
               wire_loss_W=total, storage_rate_W=storage)
    if not all(map(math.isfinite, (storage, total, delivered, pad_loss))):
        raise ArithmeticError("nonfinite branch power")
    if wire:
        worst = max(range(len(wire)), key=loss.__getitem__)
        row.update(largest_loss_W=loss[worst], largest_loss_net=owners[wire[worst].line],
                   largest_loss_line=wire[worst].line)
    if control:
        v, rate = control
        differences = [abs(i-(v[r.a]-v[r.b])/r.value) for i, r in zip(currents, wire)]
        differences.extend(abs(i-(rail(e)-v[p])/args.ohms) for (p, e), i in zip(drivers, launch))
        row.update(dense_max_error_A=max(differences), dense_storage_rate_W=rate,
                   balance_error_W=abs(storage-rate))
        if not all(map(math.isfinite, differences)) or not math.isfinite(rate) or (
                row["dense_max_error_A"] > 1e-9 or row["balance_error_W"] > 1e-10):
            raise ArithmeticError(row)
    with args.wires_csv.open("x", newline="") as stream:
        out = csv.writer(stream)
        out.writerow(("net", "line", "index", "from", "to", "resistance_ohm", "time_s", "current_A", "loss_W"))
        for r, i, power in zip(wire, currents, loss):
            out.writerow((owners[r.line], r.line, r.index, r.a, r.b, r.value, sample, i, power))


def charge_probes(network, net, owner, receivers, pins, lines, sample):
    # Sum KCL across the whole victim. Both plates of a local
    # capacitor cancel. A mirror across two nets occurs only once
    # in the extracted component list.
    caps = []
    for c in network.components:
        if not c.name.startswith("C"):
            continue
        a, b = c.a, c.b
        if owner.get(b) == net:
            a, b = b, a
        if owner[a] == net and owner.get(b) != net:
            caps.append((a, b, c.value))
    loads = [pin for name, pin, _ in receivers if name == net]
    nodes = sorted(set(loads) | {x for a, b, _ in caps for x in (a, b) if x is not None})
    for i, pin in enumerate(nodes):
        node = pins.get(pin, "Xwire."+network.nodes[pin])
        lines.append(f".measure plate{i} v({node}) at={sample}")
    return caps, loads, nodes


def charge_balance(net, owner, probes, readings, load, area):
    # All launches start from zero. Positive charge enters the
    # victim from the opposite electrode or its own series driver.
    caps, loads, nodes = probes
    v = {p: readings[f"plate{i}"]["value"] for i, p in enumerate(nodes)}
    grounded = math.fsum(c*v[a] for a, b, c in caps if b is None)
    load_charge = load*math.fsum(v[pin] for pin in loads)
    by_net = {}
    for a, b, c in caps:
        if b is not None:
            by_net.setdefault(owner[b], []).append((c, c*(v[b]-v[a])))
    groups = [dict(net=name, pairs=len(items), capacitance_F=math.fsum(c for c, _ in items),
                   into_net_C=math.fsum(q for _, q in items)) for name, items in by_net.items()]
    groups.sort(key=lambda r: -r["into_net_C"])
    incoming = math.fsum(r["into_net_C"] for r in groups)
    drive = area["results"]["driver"]["value"]
    error = abs(math.fsum((incoming, drive, -grounded, -load_charge)))
    scale = math.fsum(abs(r["into_net_C"]) for r in groups)+abs(drive)+abs(load_charge)+abs(grounded)
    if not math.isfinite(scale+error) or error > 1e-21+1e-6*scale:
        raise ArithmeticError(f"charge mismatch on {net}: {error:g} C at {scale:g} C total variation")
    return dict(net=net, from_neighbors_C=incoming, from_driver_C=drive, on_ground_caps_C=grounded,
                on_loads_C=load_charge, balance_error_C=error, integral_method=area["stats"]["method"],
                neighbors=groups)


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
    parser.add_argument("--dense", action="store_true", help="compare pins and requested currents with SciPy")
    parser.add_argument("--wires-csv", type=Path, help="new file for signed wire currents and losses")
    parser.add_argument("--charge-net", help="sum coupling charge by neighbor and integrate the driver")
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
        if args.charge_net:
            if args.charge_net not in network.nets:
                parser.error(f"unknown net {args.charge_net!r}")
            owner = {}
        drivers, receivers, owners = [], [], {}
        lines = [network.subckt(), network.instance(pins)]
        for i, net in enumerate(network.nets):
            original = data.nets[net]
            driver, loads = terminals(original)
            if args.wires_csv:
                owners.update((part.line, net) for part in original.resistors)
            if args.charge_net:
                # Also works with the on-disk index. Every emitted
                # node is a pin or on a validated resistive path.
                owner.update((p.name, net) for p in original.pins)
                for r in original.resistors:
                    owner[r.a] = owner[r.b] = net
            source = f"V{i}"
            rail, edge = "0", None
            if source in delays:
                if schedule["aggressors"][source] != net:
                    raise ValueError(f"schedule does not match {net!r}")
                rail = f"a{i}"
                lo = 10e-12+delays[source]
                hi = lo+args.rise_ps*1e-12
                if not 0 < lo < hi < math.inf:
                    raise ValueError(f"invalid edge on {net!r}")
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
    if args.charge_net:
        pad = list(network.nets).index(args.charge_net)
        # Integrate the current independently on a continuous
        # trajectory. Mixing the integral into the point request
        # would force every probe to construct a waveform.
        area_deck = "\n".join(lines)+f"\n.measure driver i(Rdrv{pad}) integral\n"
        probes = charge_probes(network, args.charge_net, owner, receivers, pins, lines, sample)
    for i, (_, pin, _) in enumerate(receivers):
        lines.append(f".measure r{i} v({pins[pin]}) at={sample}")
    if args.wires_csv:
        for part in network.components:
            if part.name.startswith("R"):
                lines.append(f".measure wire{part.line} i(Xwire.{part.name}) at={sample}")
        for i in range(len(drivers)):
            lines.append(f".measure pad{i} i(Rdrv{i}) at={sample}")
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
    control = None
    if args.dense:
        control = dense(network, drivers, receivers, args, sample)
        expected = [control[0][p] for _, p, _ in receivers]
        error = max(abs(x-y) for x, y in zip(values, expected))
        row.update(dense_max_error_V=error, dense_s=time.perf_counter()-finish)
        if not all(map(math.isfinite, expected)) or error > 1e-9:
            raise ArithmeticError(row)
    if args.charge_net:
        tick = time.perf_counter()
        area = run(args, "run", area_deck, "--extract")
        row["charge"] = charge_balance(args.charge_net, owner, probes, report["results"],
                                        1e-15*args.load_ff, area)
        row["integral_s"] = time.perf_counter()-tick
    if args.wires_csv:
        wire_power(row, network, owners, drivers, sample, report["results"], args, control)
    if args.csv:
        with args.csv.open("x", newline="") as stream:
            out = csv.writer(stream)
            out.writerow(("net", "pin", "held_low", "time_s", "voltage_V"))
            for item, value in zip(receivers, values):
                out.writerow((*item, sample, value))
    print(json.dumps(row))


if __name__ == "__main__":
    main()
