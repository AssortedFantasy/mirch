"""Raw-SPEF clock control for the pinned GCD extraction. Uses NumPy only."""
import argparse
import gzip
import json
from pathlib import Path
import re
import subprocess
import sys

import numpy as np


def matrices(text, pair, full):
    """One KCL row per local node. Units kOhm, fF, ps."""
    assert "*C_UNIT 1 PF" in text and "*R_UNIT 1 OHM" in text

    def rows(block):
        return [line.split() for line in block.splitlines() if line.strip()]

    nets, index = {}, {}
    for block in text.split("*D_NET ")[1:]:
        name = block.split()[0]
        if not full and name not in pair:
            continue
        pins, rest = block.split("*CONN\n")[1].split("*CAP\n")
        caps, rest = rest.split("*RES\n")
        conductors = rows(rest.split("*END\n")[0])
        nodes = {endpoint for _, x, y, r in conductors for endpoint in (x, y)}
        for terminal in sorted(nodes):
            assert terminal not in index
            index[terminal] = len(index)
        sources, loads = [], []
        for kind, node, dr, *_ in rows(pins):
            (sources if (kind, dr) in (("*P", "I"), ("*I", "O")) else loads).append(node)
        assert len(sources) == 1
        nets[name] = nodes, sources[0], loads, rows(caps), conductors
    g = np.zeros((len(index), len(index)))
    c = np.zeros_like(g)
    for nodes, source, loads, caps, res in nets.values():
        g[index[source], index[source]] += 2  # 500 ohms
        c[index[loads[0]], index[loads[0]]] += 3
        for _, x, y, resistance in res:
            for a, b in ((x, y), (y, x)):
                g[index[a], index[a]] += 1000/float(resistance)
                g[index[a], index[b]] -= 1000/float(resistance)
        # The far-side copy contributes the other KCL row. Symmetry
        # below would fail on an unpaired off-diagonal stamp.
        for _, *ports, val in caps:
            for i, p in enumerate(ports):
                if p not in nodes:
                    continue
                c[index[p], index[p]] += 1000*float(val)
                if len(ports) == 2 and ports[1-i] in index:
                    c[index[p], index[ports[1-i]]] -= 1000*float(val)
    assert np.array_equal(c, c.T)
    return g, c, nets, index


def check(path, binary, full):
    with gzip.open(path, "rt") as fp:
        text = fp.read()
    mapped = dict(re.findall(r"^(\*\d+)\s+(\S+)$", text, re.MULTILINE))
    victim, neighbor = "*129", "*209"
    g, c, nets, index = matrices(text, (victim, neighbor), full)
    command = [sys.executable, Path(__file__).with_name("drive.py"), path, "--mirch", binary,
               "--pair", mapped[victim], mapped[neighbor], "--deadline-ps", "25"]
    if full:
        command.append("--full")
    lines = subprocess.check_output(command, text=True, timeout=120).splitlines()
    summary, *trials = map(json.loads, lines)
    assert summary["nodes"] == len(index)
    assert len(trials) == 3 and len(nets[victim][2]) == 9

    # G is positive definite. C may be singular, so diagonalize C
    # in coordinates in which G is the identity. Zero modes respond
    # instantly and have zero deficit after the ramp.
    b = np.linalg.inv(np.linalg.cholesky(g))
    tau, q = np.linalg.eigh(b @ c @ b.T)
    assert min(tau) > -1e-10
    w = b.T @ q[:, tau > 0]
    tau = tau[tau > 0]
    tail = tau/10 * -np.expm1(-10/tau)
    for row in trials:
        delta = {"same": 1., "quiet": 0., "opposite": -1.}[row["pattern"]]
        forcing = np.zeros(len(index))
        forcing[index[nets[victim][1]]] = 2.
        forcing[index[nets[neighbor][1]]] = 2*delta
        amplitude = w.T @ forcing
        errors, late = [], []
        for sink in nets[victim][2]:
            ident, pin = sink.split(":")
            name = mapped[ident]+":"+pin
            reading = row["receivers"][name]
            # Victim starts at zero, approaches 1 V after the ramp.
            mode = w[index[sink], :] * amplitude

            def deficit(t):
                return mode @ (tail*np.exp(-(t-20)/tau))

            lo, hi = 20., 100.
            assert deficit(lo) > .5 > deficit(hi)
            for _ in range(54):
                t = (lo+hi)/2
                if deficit(t) > .5:
                    lo = t
                else:
                    hi = t
            if deficit(25) > .5:
                late.append(name)
            errors.append((abs(reading["held_s"]*1e12-t), abs(reading["at_deadline_V"]-1+deficit(25))))
        assert sorted(row["late"]) == sorted(late)
        dt, dv = np.max(errors, axis=0)
        print(len(nets), "nets", row["pattern"], len(late), f"late, max {dt*1e3:.4g} fs {dv*1e6:.4g} uV")
        assert dt < 0.0001 and dv < 5e-6


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("spef", type=Path)
    cli.add_argument("--mirch", default="out/mirch")
    args = cli.parse_args()
    for full in (False, True):
        check(args.spef, args.mirch, full)
