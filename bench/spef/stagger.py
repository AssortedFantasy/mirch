"""Drive a coupled bus. Check the quiet receiver or read every tap at one instant."""
from pathlib import Path
import argparse
import io
import json
import math
import random
import subprocess
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"python"))
from mirch.spef import read_spef


def schedule(args):
    n = args.lanes
    launches = [1+(i*37) % n for i in range(n)]
    signs = [-1 if i%3 == 0 else 1 for i in range(n)]
    widths = [9+i%3 for i in range(n)]
    if args.seed is not None:
        rng = random.Random(args.seed)
        launches = list(range(1, n+1))
        rng.shuffle(launches)
        signs = [rng.choice((-1, 1)) for _ in range(n)]
        widths = [rng.randint(2, 23) for _ in range(n)]
    if args.aligned:
        launches, widths = [10]*n, [10]*n
    signs[n//2] = 0
    return list(zip(launches, widths, signs))


def extract(args, ohms):
    n, m = args.lanes, args.sections
    lines = ['*SPEF "IEEE 1481-1998"', '*DESIGN "bus"', '*DELIMITER :',
             '*R_UNIT 1 OHM', '*C_UNIT 1 FF']

    def node(i, j):
        if j in (0, m):
            return f"{'a' if not j else 'y'}{i}"
        return f"d{i}:{j}"

    for i, r in enumerate(ohms):
        neighbors = [u for u in (i-1, i+1) if 0 <= u < n]
        lines.extend([f"*D_NET d{i} {60+90*len(neighbors)}", "*CONN", f"*P a{i} I",
                      f"*P y{i} O", "*CAP"])
        for j in range(1, m+1):
            lines.append(f"{j} {node(i,j)} {(30 if args.plates else 60)/m}")
            if args.plates:
                lines.append(f"{3*m+j} {node(i,j)} ext{i} {30/m}")
            for k, u in enumerate(neighbors, 1):
                lines.append(f"{k*m+j} {node(i,j)} {node(u,j)} {90/m}")
        lines.append("*RES")
        for j in range(1, m+1):
            lines.append(f"{j} {node(i,j-1)} {node(i,j)} {r}")
            if args.mesh and j > 2 and j%4 == 3:
                lines.append(f"{m+j} {node(i,j-2)} {node(i,j)} {2*r}")
        lines.append("*END")
    if args.plates:
        for i in range(n):
            lines.extend([f"*D_NET ext{i} 30", "*CONN", f"*P ext{i} I", "*END"])
    return "\n".join(lines)+"\n"


def circuit(args, wire, ohms, edges, samples):
    pins = {p.name: p.name for p in wire.pins}
    rows = [wire.subckt(), wire.instance(pins)]
    for i, (t, width, sign) in enumerate(edges):
        lo, hi = int(sign < 0), int(sign > 0)
        if args.plates:
            rows.append(f"V{i} a{i} 0 0")
            name = f"Vx{i} ext{i} 0"
        elif args.current:
            rows.append(f"V{i} a{i} 0 0")
            name = f"I{i} 0 y{i}"
            lo, hi = (x/(args.sections*ohms[i]) for x in (lo, hi))
        else:
            name = f"V{i} a{i} 0"
        rows.append(f"{name} pulse({lo} {hi} {t}p {width}p {width}p 1n 2n)")
    rows.append(".tran to=300p")
    if args.snapshot_ps:
        if args.ammeters:
            for card in wire.components:
                if card.name.startswith("R"):
                    rows.append(f".measure i{card.line} i(Xwire.{card.name}) at={args.snapshot_ps}p")
        else:
            for i in range(args.lanes):
                for j in range(1, args.sections+1):
                    node = f"y{i}" if j == args.sections else f"Xwire.{wire.nodes[f'd{i}:{j}']}"
                    rows.append(f".measure x{i}_{j} v({node}) at={args.snapshot_ps}p")
        return "\n".join(rows)+"\n.end\n"
    victim = f"v(y{args.lanes//2})"
    rows += [f".measure v{k} {victim} at={t}p" for k, t in enumerate(samples)]
    rows += [f".measure crest {victim} max", f".measure dip {victim} min"]
    return "\n".join(rows)+"\n.end\n"


def predict(args, ohms, edges, samples):
    # Independent tensor-product factorization in kOhm, fF and ps.
    # C is a transverse path. G is a longitudinal path (or a mesh
    # with resistive chords), scaled by each lane's conductance.
    n, m = args.lanes, args.sections
    root = np.sqrt(np.array(ohms)*1e-3)
    lateral = np.diff(np.eye(n), axis=0)
    c = (60*np.eye(n)+90*lateral.T@lateral)/m
    tau, u = np.linalg.eigh(root[:, None]*c*root[None, :])
    if args.mesh:
        path = np.diff(np.eye(m), axis=0)
        g = path.T@path
        g[0, 0] += 1.
        for k in range(2, m, 4):
            g[k, k] += .5
            g[k-2, k-2] += .5
            g[k, k-2] = g[k-2, k] = -.5
        conductance, v = np.linalg.eigh(g)
    else:
        # A grounded left end and an open right end give sine
        # modes with v[0]=0 and v[m+1]=v[m] in one-based indexing.
        # Avoid losing the small eigenvalues on long lines.
        angle = np.pi*(2*np.arange(m)+1)/(2*m+1)
        conductance = 4*np.sin(angle/2)**2
        v = (2/np.sqrt(2*m+1))*np.sin(np.outer(np.arange(1, m+1), angle))
    rates = conductance[None, :]/tau[:, None]
    assert rates.min() > 0
    if args.snapshot_ps:
        # Resolve both axes of the bus. The transverse modes see
        # independent longitudinal RC lines. Include initial DC on
        # falling lanes, which the quiet receiver alone cannot see.
        t = args.snapshot_ps
        z = np.zeros_like(rates)
        drive = (v[-1]/m if args.current else v[0])/conductance
        for i, (start, width, sign) in enumerate(edges):
            if not sign:
                continue
            ramp = min(width, max(0., t-start))
            if ramp:
                lag = -np.expm1(-rates*ramp)/(rates*ramp)*np.exp(-rates*(t-start-ramp))
            else:
                lag = 0.
            if args.plates:
                plate = u[i]*root[i]*(30/m)/tau
                z += np.outer(plate, v.sum(axis=0))*sign*(ramp/width)*lag
            else:
                wave = float(sign < 0)+sign*(ramp/width)*(1-lag)
                z += np.outer(u[i]/root[i], drive)*wave
        return root[:, None]*(u @ z @ v.T)

    probe = n//2
    longitudinal = v[-1]*(v[-1]/m if args.current else v[0])/conductance
    # Other lanes' initial DC offsets cannot reach the quiet line.
    scale = np.linalg.inv(g)[-1, -1]/m if args.mesh and args.current else 1.
    assert abs(longitudinal.sum()-scale) < 1e-9
    if args.plates:
        # Momentary divider when a remote plate moves. C^-1 is the
        # transverse eigenvector transform weighted by 1/tau.
        longitudinal = v[-1]*v.sum(axis=0)
    expected = []
    for t in samples:
        value = 0.
        for i, (start, width, sign) in enumerate(edges):
            if not sign or start >= t:
                continue
            ramp = min(t-start, width)
            lag = -np.expm1(-rates*ramp)/(rates*ramp)*np.exp(-rates*(t-start-ramp))
            weight = u[probe]*u[i]*root[probe]/root[i]
            if args.plates:
                coupling = weight*root[i]**2*(30/m)/tau
                value += sign*ramp/width*((coupling @ lag) @ longitudinal)
            else:
                value += sign*ramp/width*((weight @ (1-lag)) @ longitudinal)
        expected.append(value)
    return np.array(expected)


def ammeters(args, wire, edges, target, actual):
    # Compute I from the independent nodal solution in the original
    # SPEF orientation, including bypasses and the pad-to-line contact.
    def potential(node):
        if node.startswith("d"):
            lane, section = map(int, node[1:].split(":"))
            return target[lane, section-1]
        lane = int(node[1:])
        if node.startswith("y"):
            return target[lane, -1]
        if args.current or args.plates:
            return 0.
        t, w, sign = edges[lane]
        return int(sign < 0)+sign*min(1., max(0., (args.snapshot_ps-t)/w))

    cards = [c for c in wire.components if c.name.startswith("R")]
    measured = np.array([actual[f"i{c.line}"] for c in cards])
    expected = np.array([(potential(c.a)-potential(c.b))/c.value for c in cards])
    k = int(np.argmax(abs(measured-expected)))
    return dict(snapshot_ps=args.snapshot_ps, observations=len(cards), worst_line=cards[k].line,
                measured_A=measured[k], reference_A=expected[k],
                worst_A=float(np.max(abs(measured-expected))))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("lanes", type=int)
    cli.add_argument("sections", type=int)
    cli.add_argument("--mirch", type=Path, default=ROOT/"out/mirch")
    cli.add_argument("--seed", type=int, help="shuffle launches, polarities and slew")
    drive = cli.add_mutually_exclusive_group()
    drive.add_argument("--current", action="store_true", help="inject at the far ends")
    drive.add_argument("--plates", action="store_true", help="switch outside capacitor plates")
    cli.add_argument("--snapshot-ps", type=float, help="check every bus node at a common time (ps)")
    cli.add_argument("--ammeters", action="store_true", help="check every resistor current at --snapshot-ps")
    cli.add_argument("--aligned", action="store_true", help="launch all moving lines on the same 10-20 ps edge")
    cli.add_argument("--mesh", action="store_true", help="add longitudinal bypasses")
    cli.add_argument("--save", type=Path, help="new folder for the SPEF and native replay")
    cli.add_argument("--timeout", type=float, default=60.)
    args = cli.parse_args()
    if not (2 <= args.lanes <= 240 and 2 <= args.sections <= 1024):
        cli.error("use 2..240 lanes and 2..1024 sections")
    if args.snapshot_ps is not None and not 0 < args.snapshot_ps <= 300:
        cli.error("request a snapshot time in (0,300] ps")
    if args.ammeters and not args.snapshot_ps:
        cli.error("--ammeters requires --snapshot-ps")
    start = time.perf_counter()
    ohms = [(1+.13*(i%4))*900/args.sections for i in range(args.lanes)]
    samples = [5, 10, 15, 20, 30, 50, 80, 125, 170, 240, 290]
    edges = schedule(args)
    text = extract(args, ohms)
    wire = read_spef(io.StringIO(text)).extract(
        *(f"d{i}" for i in range(args.lanes)), boundary="ports" if args.plates else "error")
    body = circuit(args, wire, ohms, edges, samples)
    if args.save:
        args.save.mkdir(parents=True)
        (args.save/"bus.spef").write_text(text)
        (args.save/"bus.cir").write_text(body)
    launch = time.perf_counter()
    proc = subprocess.run([args.mirch, "run", "-", "--json"], input=body, text=True,
                          capture_output=True, timeout=args.timeout)
    if proc.returncode:
        raise RuntimeError(proc.stderr or proc.stdout[:600])
    row = json.loads(proc.stdout)
    actual = {k: r["value"] for k, r in row["results"].items()}
    end = time.perf_counter()
    expected = predict(args, ohms, edges, samples)
    if args.ammeters:
        details = ammeters(args, wire, edges, expected, actual)
        worst = details["worst_A"]
    elif args.snapshot_ps:
        measured = np.array([[actual[f"x{i}_{j}"] for j in range(1, args.sections+1)]
                             for i in range(args.lanes)])
        error = np.abs(expected-measured)
        i, j = map(int, np.unravel_index(error.argmax(), error.shape))
        worst = float(error.max())
        details = dict(snapshot_ps=args.snapshot_ps, observations=measured.size, worst_V=worst,
                       worst_lane=i, worst_section=j+1, measured_V=measured[i, j], reference_V=expected[i, j])
    else:
        measured = np.array([actual[f"v{i}"] for i in range(len(samples))])
        worst = float(np.max(np.abs(expected-measured)))
        details = dict(crest_V=actual["crest"], dip_V=actual["dip"], samples_ps=samples,
                       measured_V=measured.tolist(), reference_V=expected.tolist(), worst_V=worst)
    print(json.dumps(dict(lanes=args.lanes, sections=args.sections, seed=args.seed,
                          mesh=args.mesh, current=args.current, plates=args.plates,
                          aligned=args.aligned, method=row["stats"]["method"],
                          dispatch=row["stats"].get("dispatch"), steps=row["stats"]["steps"],
                          elapsed_s=end-start, solve_s=end-launch, **details)))
    budget = 1e-8 if row["stats"]["method"].startswith("rc-") else 1e-5
    if not math.isfinite(worst) or worst > budget*(1e-3 if args.ammeters else 1):
        raise SystemExit("discrepancy against the tensor-product control")


if __name__ == "__main__":
    main()
