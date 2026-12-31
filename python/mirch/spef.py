"""Read distributed SPEF and extract electrically connected RC subcircuits."""
from collections import defaultdict
from dataclasses import asdict, dataclass
from contextlib import contextmanager
import gzip
import math
from pathlib import Path
import re

from ._spef_reader import Pin, Reader, SpefError, partition, resolve


@contextmanager
def _lines(source):
    if hasattr(source, "read"):
        yield source
    else:
        path = Path(source)
        opener = gzip.open if path.suffix.lower() == ".gz" else open
        with opener(path, "rt", encoding="utf-8-sig") as stream:
            yield stream


def read_spef(source, *, corner=None):
    """Open text SPEF (.gz supported), a .spefi snapshot or a text stream."""
    if not hasattr(source, "read") and Path(source).suffix.lower() == ".spefi":
        from ._spef_index import Index
        return Index(source, corner)
    reader = Reader(corner)
    with _lines(source) as stream:
        reader.read(stream)
    return Spef(reader)


def assemble(parts, joins, *, nets=None, overlaps=()):
    """Connect full extractions at named pin groups. All references are part/local-name."""
    from ._spef_assembly import Assembly
    return Assembly(parts, joins, {} if nets is None else nets, overlaps)


def read_assembly(path):
    """Load a JSON assembly, resolving each SPEF relative to this file."""
    from ._spef_assembly import load
    return load(path)


def index_spef(source, destination):
    """Create a standalone, all-column .spefi snapshot. Never replace a file."""
    from ._spef_index import build
    with _lines(source) as stream:
        return build(stream, Path(destination))


class _Design:
    def close(self):
        """Release a disk index. In-memory designs have no live resources."""

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()

    def couplings(self, name):
        """Canonical mutual records including one-sided incoming capacitors."""
        return self._row(name)[1]

    def neighbors(self, name):
        """Sum capacitance to each neighboring distributed net in farads."""
        if name not in self.nets:
            raise SpefError(f"unknown net {name!r}")
        totals = self._adjacent(name, self._row(name))
        return dict(sorted(totals.items(), key=lambda pair: (-pair[1], pair[0])))

    @staticmethod
    def _adjacent(name, row):
        _, links, owners = row
        totals = defaultdict(float)
        for e in links:
            for end in (e.a, e.b):
                other = owners.get(end)
                if other is not None and other != name and e.value:
                    totals[other] += e.value
        return totals

    def extract(self, *names, hops=0, boundary="error"):
        """Select whole nets, optionally growing through nonzero coupling edges."""
        if boundary not in ("error", "ground", "ports"):
            raise SpefError("boundary must be error, ground or ports")
        if not isinstance(hops, int) or hops < 0:
            raise SpefError("hops must be a nonnegative integer")
        selected = set(names or self.nets)
        for name in names:
            if name not in self.nets:
                raise SpefError(f"unknown net {name!r} (names are case sensitive, use --list)")
        # Cache only the selected rows. A breadth-first walk should decode
        # each net once, even when many wires couple back to the same net.
        rows = {name: self._row(name) for name in selected}
        frontier = selected
        for _ in range(hops):
            frontier = {n for seed in frontier for n in self._adjacent(seed, rows[seed])} - rows.keys()
            if not frontier:
                break
            rows.update((n, self._row(n)) for n in frontier)
        return Network(self, rows, boundary)


class Spef(_Design):
    def __init__(self, reader):
        self.nets = reader.nets
        self.corner = reader.corner
        self.ports = reader.ports
        self.headers = reader.headers
        self.units = reader.units
        self.owner = {}
        self.links = defaultdict(list)
        self.mirrors = 0
        self._index()

    def _index(self):
        pairs = {}
        for net in self.nets.values():
            claims, local = partition(net, self.ports)
            for node, line in claims.items():
                owner = self.owner.setdefault(node, net.name)
                if owner != net.name:
                    raise SpefError(f"line {line}: {node!r} belongs to both {owner!r} and {net.name!r}")
            for key, elements in local.items():
                pairs.setdefault(key, {})[net.name] = elements

        for (a, b), copies in pairs.items():
            left, right = self.owner.get(a), self.owner.get(b)
            first, count = resolve(a, b, left, right, copies, self.ports)
            self.mirrors += count
            for owner in {left, right}:
                if owner is not None:
                    self.links[owner].extend(first)

    def _row(self, name):
        return self.nets[name], self.links.get(name, ()), self.owner


class _Groups:
    def __init__(self):
        self.parent = {}

    def root(self, node):
        p = self.parent
        p.setdefault(node, node)
        while p[node] != node:
            p[node] = p[p[node]]
            node = p[node]
        return node

    def join(self, a, b):
        a, b = self.root(a), self.root(b)
        if a == b:
            return False
        self.parent[a] = b
        return True


@dataclass(frozen=True, slots=True)
class Component:
    """A native device with original endpoint names and the originating record."""
    name: str
    a: str
    b: str | None
    value: float
    line: int
    index: int


class _Ports:
    def subckt(self, name="wires"):
        """Return an include-ready native definition. Ports follow self.pins."""
        _identifier(name)
        lines = [f"* SPEF {len(self.nets)} nets, {len(self.pins)} pins, "
                 f"{len(self.grounded)} grounded boundary capacitors"]
        if getattr(self, "assembly", None):
            for rule in self.assembly["overlaps"]:
                a, b = rule["between"]
                parts = ", ".join(rule["parts"])
                lines.append(f"* {rule['kind']} {a} {b} {rule['policy']} [{parts}]")
        if self.grounded:
            amount = math.fsum(row["farads"] for row in self.grounded)
            lines.append(f"* Boundary approximation adds {amount:.12g} F to ground")
        for pin in self.pins:
            label = f"* {self.nodes[pin.name]} {pin.kind} {pin.direction} {ascii(pin.name)}"
            if pin.load_f is not None:
                label += f" (pin load {pin.load_f!r} F excluded)"
            lines.append(label)
        lines.append(f".subckt {name} " + " ".join(self.nodes[p.name] for p in self.pins))
        lines.extend(self._cards())
        lines.append(f".ends {name}")
        return "\n".join(lines) + "\n"

    def stitch(self, name="wires", *, instance=None, bindings=None):
        """Build an include that checks and separates existing X terminals at elaboration."""
        from ._spef_stitch import stitch
        _identifier(name)
        return stitch(self, name, "X"+name if instance is None else instance,
                      {} if bindings is None else bindings)

    def instance(self, bindings, *, name="wires", instance="Xwire"):
        """Connect pins by exact SPEF spelling. Require all bindings, including open ends."""
        _identifier(name)
        _identifier(instance)
        if instance[0].lower() != "x" or len(instance) < 2:
            raise SpefError("instance name must start with X and have a suffix")
        expected = {p.name for p in self.pins}
        missing = expected.difference(bindings)
        extra = set(bindings).difference(expected)
        if missing or extra:
            raise SpefError(f"pin bindings differ: missing {sorted(missing)}, extra {sorted(extra)}")
        actual = [bindings[p.name] for p in self.pins]
        spelling = {}
        for node in actual:
            if not isinstance(node, str) or not re.fullmatch("[a-zA-Z0-9_]+", node):
                raise SpefError(f"invalid external node {node!r}")
            if spelling.setdefault(node.lower(), node) != node:
                raise SpefError(f"ambiguous case-only node difference at {node!r}")
        return " ".join([instance, *actual, name]) + "\n"


class Network(_Ports):
    def __init__(self, spef, selected, boundary):
        # File order without scanning an entire die to extract one net.
        rows = sorted(selected.values(), key=lambda row: row[0].line)
        self.nets = tuple(net.name for net, _, _ in rows)
        self._by_net = {net.name: tuple(net.pins) for net, _, _ in rows}
        self._source = dict(design=spef.headers.get("*DESIGN"), corner=spef.corner,
                            units=dict(spef.units), design_flow=spef.headers.get("*DESIGN_FLOW"))
        if hasattr(spef, "text_sha256"):
            self._source["text_sha256"] = spef.text_sha256
        self._scopes = {}
        self._divider = spef.headers.get("*DIVIDER", "/")
        self._delimiter = spef.headers.get("*DELIMITER", ":")
        self.pins = tuple(p for pins in self._by_net.values() for p in pins)
        self.internal = {k: v for net, _, _ in rows for k, v in net.internal.items()}
        self.outside = {}
        if boundary == "ports":
            # One external voltage per cut node, including parallel
            # elements and fanout to more than one selected net.
            ports = {}
            for _, links, owners in rows:
                for e in links:
                    if e.value:
                        for end in (e.a, e.b):
                            owner = owners.get(end)
                            if owner not in selected and end not in ports:
                                self.outside[end] = owner
                                ports[end] = Pin(end, "boundary", "B", None, None, e.line)
            self.pins += tuple(ports.values())
        self.nodes = {p.name: f"p{i}" for i, p in enumerate(self.pins, 1)}
        self.components = []
        self.grounded = []
        self.omitted = defaultdict(int)
        self.boundary = boundary
        seen = set()

        def add(kind, e, a, b):
            if a == b:
                self.omitted["self_loops"] += 1
                return
            if kind == "C" and not e.value:
                self.omitted["zero_caps"] += 1
                return
            for end in (a, b):
                if end is not None and end not in self.nodes:
                    self.nodes[end] = f"n{len(self.nodes)-len(self.pins)+1}"
            # Line numbers also give stable edit handles when selecting a subset.
            self.components.append(Component(f"{kind}{e.line}", a, b, e.value, e.line, e.index))

        for net, links, owners in rows:
            name = net.name
            if not net.pins:
                raise SpefError(f"line {net.line}: {name!r} needs *CONN pins for extraction")
            if net.declared_f and not net.capacitors and not links:
                raise SpefError(f"line {net.line}: {name!r} declares capacitance without "
                                "distributed capacitor records")
            # Keep a spanning forest of ideal shorts. A loop of redundant
            # voltage constraints would manufacture singular branch currents.
            shorts = _Groups()
            paths = _Groups()
            for e in net.resistors:
                paths.join(e.a, e.b)
                if e.value == 0 and e.a != e.b and not shorts.join(e.a, e.b):
                    self.omitted["redundant_shorts"] += 1
                    continue
                add("R" if e.value else "V", e, e.a, e.b)
            for e in net.capacitors:
                if e.b is None:
                    if e.value:
                        paths.root(e.a)
                    add("C", e, e.a, None)
            for e in links:
                # Check the local endpoint even on a mirror already
                # emitted from the far side, or a one-sided incoming cap.
                if e.value and e.a != e.b:
                    for node in (e.a, e.b):
                        if owners.get(node) == name:
                            paths.root(node)
                if e.line in seen:
                    continue
                seen.add(e.line)
                a, b = e.a, e.b
                if owners.get(a) not in selected:
                    a, b = b, a
                if e.value and owners.get(b) not in selected:
                    if boundary == "error":
                        other = owners.get(b)
                        hint = f"include net {other!r}" if other else "supply the missing network"
                        raise SpefError(f"line {e.line}: coupling from {a!r} to {b!r} "
                                        f"leaves the selection, {hint} or use --boundary ports or ground")
                    if boundary == "ground":
                        self.grounded.append(dict(line=e.line, node=a, outside=b, farads=e.value))
                        b = None
                add("C", e, a, b)
            root = paths.root(net.pins[0].name)
            for pin in net.pins:
                paths.root(pin.name)
            for node in paths.parent:
                if paths.root(node) != root:
                    raise SpefError(f"line {net.line}: {name!r} has no resistive path from "
                                    f"{net.pins[0].name!r} to {node!r}")
        if not self.components:
            raise SpefError("selection contains no nontrivial RC elements")

    def summary(self):
        return dict(nets=len(self.nets), pins=len(self.pins), nodes=len(self.nodes),
                    resistors=sum(c.name.startswith("R") for c in self.components),
                    shorts=sum(c.name.startswith("V") for c in self.components),
                    ground_f=math.fsum(c.value for c in self.components if c.b is None),
                    coupling_f=math.fsum(c.value for c in self.components
                                         if c.b is not None and c.name.startswith("C")),
                    boundary=self.boundary, boundary_ports=len(self.outside),
                    grounded_count=len(self.grounded),
                    grounded_f=math.fsum(c["farads"] for c in self.grounded),
                    omitted=dict(self.omitted))

    def manifest(self):
        """Return JSON-compatible pin, internal node, device and boundary mappings."""
        return dict(summary=self.summary(), nets=self.nets, pins=[asdict(p) for p in self.pins],
                    nodes=self.nodes, grounded=self.grounded, outside=self.outside,
                    internal={k: asdict(v) for k, v in self.internal.items()},
                    components=[asdict(c) for c in self.components])

    def compact(self, *, band_hz=None, error_f=None, max_order=None):
        """Simplify the terminal circuit. A frequency band opts into smaller passive models."""
        from ._spef_compact import CompactNetwork
        return CompactNetwork(self, band_hz, error_f, max_order)

    def reduce(self, band_hz, *, error_f, max_order=24):
        """Approximate terminal admittance through band_hz, bounding ||delta Y||/omega in F."""
        from ._spef_reduce import ReducedNetwork
        return ReducedNetwork(self, band_hz, error_f, max_order)

    def _cards(self):
        # Keep unqualified names in the manifest for v(Xwire.n1).
        # Inside the definition, ./ prevents capture by a caller's .global.
        def node(endpoint):
            if endpoint is None:
                return "0"
            local = self.nodes[endpoint]
            return "./" + local if local.startswith("n") else local

        for c in self.components:
            yield f"{c.name} {node(c.a)} {node(c.b)} {c.value!r}"

    def _endpoints(self):
        return (x for c in self.components for x in (c.a, c.b))


def _identifier(name):
    if not isinstance(name, str) or not re.fullmatch("[a-zA-Z][a-zA-Z0-9_]*", name):
        raise SpefError(f"invalid native identifier {name!r}")
