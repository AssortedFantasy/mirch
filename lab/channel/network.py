"""Build delayed voltage responses from a Mirch resistive line network."""

from collections import defaultdict
from fractions import Fraction as Q
from heapq import heappop, heappush
import json
from pathlib import Path
import subprocess


def eliminate(matrix):
    """Exact small dense solve. The right-hand sides follow the square block."""
    n = len(matrix)
    for i in range(n):
        k = next((k for k in range(i, n) if matrix[k][i]), None)
        if k is None:
            raise ValueError("singular line or bias constraints")
        matrix[i], matrix[k] = matrix[k], matrix[i]
        row = matrix[i]
        scale = row[i]
        for j in range(i, len(row)):
            row[j] /= scale
        for k, other in enumerate(matrix):
            if k != i and other[i]:
                factor = other[i]
                for j in range(i, len(row)):
                    other[j] -= factor*row[j]
    return [row[n:] for row in matrix]


def inspect(exe, path, edits):
    if any(x.startswith("-") or "=" not in x for x in edits):
        raise ValueError("use --set NAME=VALUE for circuit edits")
    proc = subprocess.run([exe, "inspect", "--json", Path(path).absolute(), *edits],
                          timeout=30, check=False, text=True, capture_output=True)
    if proc.returncode:
        raise ValueError(f"Mirch inspect failed. {proc.stderr.strip()}")
    circuit = json.loads(proc.stdout)
    if (circuit["analysis"] != "op" or circuit["queries"] or circuit["has_parallel"]
            or circuit["cascades"] or "prebias" in circuit):
        raise ValueError("use an .op fixture without measurements, replicas, prebias or cascades")
    return circuit["devices"]


class Network:
    """Incoming waves followed by independent source voltages form the state."""

    def __init__(self, devices, sources, probe, ui_s):
        self.devices = devices
        self.ui = Q(float(ui_s))
        if self.ui <= 0:
            raise ValueError("ui_s must be positive")
        self.sources = list(sources)
        drivers = set()
        nodes = {}
        ports = []
        branches = 0
        for d in devices:
            kind = d["type"]
            if kind not in ("r", "t", "v", "e", "g"):
                raise ValueError(f"{d['name']} is not a resistor, line, V, E or G source")
            if kind == "v":
                if d.get("value") != 0 or d["ac"] != 0:
                    raise ValueError(f"{d['name']} needs a zero DC placeholder")
                drivers.add(d["name"])
            if kind in ("v", "e"):
                branches += 1
            for pin in d["pins"]:
                if pin != "0":
                    nodes.setdefault(pin, len(nodes))
            if kind == "t":
                for i in (0, 2):
                    ports.append((d["pins"][i:i+2], Q(d["z0"]), Q(d["td"])/self.ui))
        if drivers != set(self.sources):
            raise ValueError(f"match lanes to these voltage sources exactly: {sorted(drivers)}")
        if not isinstance(probe, (list, tuple)) or len(probe) != 2 or probe[0] == probe[1]:
            raise ValueError("probe must be a pair of distinct node names")
        if any(n != "0" and n not in nodes for n in probe):
            raise ValueError(f"unknown probe, choose two of {['0', *nodes]}")
        self.nodes, self.probe = nodes, probe
        self.delays = [td for _, _, td in ports]
        self.n = n = len(ports)
        size = len(nodes) + branches
        if size > 96 or n > 64:
            raise ValueError("small-network limit of 96 static unknowns and 32 lines")
        columns = n + len(drivers)
        matrix = [[Q(0)]*(size+columns) for _ in range(size)]

        def pair(pins):
            for name, sign in zip(pins, (1, -1)):
                if name != "0":
                    yield nodes[name], sign

        def conductance(out, control, g):
            for i, a in pair(out):
                for j, b in pair(control):
                    matrix[i][j] += a*b*g

        k = len(nodes)
        for d in devices:
            pins = d["pins"]
            kind = d["type"]
            if kind == "r":
                conductance(pins, pins, 1/Q(d["value"]))
            elif kind == "g":
                conductance(pins, pins[2:], Q(d["value"]))
            elif kind in ("v", "e"):
                for i, sign in pair(pins):
                    matrix[i][k] += sign
                    matrix[k][i] += sign
                if kind == "v":
                    matrix[k][size+n+self.sources.index(d["name"])] = Q(1)
                else:
                    for i, sign in pair(pins[2:]):
                        matrix[k][i] -= sign*Q(d["value"])
                k += 1

        # Each incident wave r supplies a Norton drive 2r/Z in parallel with Z.
        for j, (pins, z, _) in enumerate(ports):
            conductance(pins, pins, 1/z)
            for i, sign in pair(pins):
                matrix[i][size+j] += 2*sign/z
        solution = eliminate(matrix)

        def voltage(pins):
            return [sum(sign*solution[i][j] for i, sign in pair(pins))
                    for j in range(columns)]

        self.readout = voltage(probe)
        self.rows = []
        for i in range(n):
            # Wave i arrives from the opposite end after one flight.
            row = voltage(ports[i^1][0])
            row[i^1] -= 1
            self.rows.append({j: x for j, x in enumerate(row) if x})
        self.enclosure = None

    def invariant(self):
        if self.enclosure is not None:
            return self.enclosure
        # At every time, center the inputs on 1/2 and solve for the
        # constant center of each incident wave. For radii try blocks of
        # increasing flight count. Combine equal delays *before* abs.
        n = self.n
        mid = Q(1, 2)
        center = eliminate([[Q(i == j)-row.get(j, 0) for j in range(n)] +
                            [mid*sum(x for j, x in row.items() if j >= n)]
                            for i, row in enumerate(self.rows)])
        center = [x[0] for x in center] + [mid]*len(self.sources)
        blocks = [{(Q(0), i): Q(1)} for i in range(n)]
        for depth in range(1, 9):
            system = []
            for i, block in enumerate(blocks):
                new = defaultdict(Q)
                for (delay, j), a in block.items():
                    if j >= n:
                        new[delay, j] += a
                    else:
                        for k, b in self.rows[j].items():
                            new[delay+self.delays[j], k] += a*b
                blocks[i] = {p: x for p, x in new.items() if x}
                if len(new) > 8192:
                    raise ValueError("too many reflection paths, try --prior")
                row = [Q(i == j) for j in range(n)] + [Q(0)]
                for (_, j), x in new.items():
                    if j < n:
                        row[j] -= abs(x)
                    else:
                        row[-1] += mid*abs(x)
                system.append(row)
            try:
                radius = [x[0] for x in eliminate(system)] + [mid]*len(self.sources)
            except ValueError:
                continue
            # Exact equality of the radius recurrence plus containment of
            # the initial zero waves proves closure for every finite drive.
            if all(r >= abs(c) for r, c in zip(radius, center)):
                self.enclosure = center, radius, depth
                return self.enclosure
        raise ValueError("could not bound returning waves after eight flights, try --prior")

    def taps(self, end, tolerance=None):
        """Expand only paths reaching the requested voltage, earliest first."""
        bounded = tolerance is not None
        if bounded:
            center, radius, _ = self.invariant()
        taps = {name: [] for name in self.sources}
        calendar = {}
        queue = []
        mid = spread = Q(0)

        def add(delay, i, amount):
            nonlocal mid, spread
            if not amount or (not bounded and delay > end):
                return
            if delay not in calendar:
                heappush(queue, delay)
                calendar[delay] = {}
            group = calendar[delay]
            old = group.get(i, Q(0))
            group[i] = old + amount
            if bounded:
                mid += amount*center[i]
                spread += (abs(group[i])-abs(old))*radius[i]

        for i, x in enumerate(self.readout):
            add(Q(0), i, x)
        events = 0
        while queue and queue[0] <= end:
            if bounded and 2*spread <= tolerance:
                break
            delay = heappop(queue)
            for i, x in calendar.pop(delay).items():
                if not x:
                    continue
                events += 1
                if events > 65536:
                    raise ValueError("more than 65536 wave terms, shorten the history")
                if bounded:
                    mid -= x*center[i]
                    spread -= abs(x)*radius[i]
                if i >= self.n:
                    taps[self.sources[i-self.n]].append((delay, x))
                else:
                    for j, y in self.rows[i].items():
                        add(delay+self.delays[i], j, x*y)
        return taps, mid-spread, mid+spread

    def render(self, drives):
        """Generate a flat native circuit without reinterpreting original names."""
        nodes = {name: f"n{i}" for name, i in self.nodes.items()}
        nodes["0"] = "0"
        lines = []
        for i, device in enumerate(self.devices):
            kind = device["type"]
            pins = " ".join(nodes[name] for name in device["pins"])
            if kind == "v":
                data = drives[device["name"]]
            elif kind == "t":
                data = f"z0={device['z0']} td={device['td']}"
            else:
                data = str(device["value"])
            lines.append(f"{kind.upper()}{i} {pins} {data}")
        p, n = (nodes[name] for name in self.probe)
        return lines, p if n == "0" else f"{p},{n}"
