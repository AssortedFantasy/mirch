"""Line-oriented reader for distributed, lumped-element RC sections of SPEF."""
from dataclasses import dataclass, field, replace
import math
import re


class SpefError(ValueError):
    """The input or requested extraction would give an ambiguous network."""


@dataclass(frozen=True, slots=True)
class Pin:
    name: str
    kind: str
    direction: str
    cell: str | None
    load_f: float | None
    line: int
    xy: tuple[float, float] | None = None
    load_triplet: tuple[float, float, float] | None = None


@dataclass(frozen=True, slots=True)
class Junction:
    line: int
    xy: tuple[float, float]


@dataclass(frozen=True, slots=True)
class Element:
    a: str
    b: str | None  # None denotes the implicit capacitive reference.
    value: float
    line: int
    index: int
    triplet: tuple[float, float, float] | None = None


@dataclass(slots=True)
class Net:
    name: str
    declared_f: float
    line: int
    pins: list[Pin] = field(default_factory=list)
    resistors: list[Element] = field(default_factory=list)
    internal: dict[str, Junction] = field(default_factory=dict)
    capacitors: list[Element] = field(default_factory=list)
    declared_triplet: tuple[float, float, float] | None = None


_UNITS = {"*C_UNIT": {"F": 1., "NF": 1e-9, "PF": 1e-12, "FF": 1e-15},
          "*R_UNIT": {"OHM": 1., "KOHM": 1e3}}
_NUM = re.compile(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?", re.ASCII)
_MAP = re.compile(r"\*([0-9]+)(.*)")
_CORNERS = ("min", "typ", "max")


def number(text, scale=1.):
    if not _NUM.fullmatch(text):
        raise SpefError(f"expected a decimal number, got {text!r}")
    value = float(text) * scale
    if not math.isfinite(value) or (value == 0 and re.search("[1-9]", text.lower().split("e")[0])):
        raise SpefError(f"value outside floating-point range: {text}")
    return value


def records(stream):
    """Keep backslashes significant, including escaped hierarchy and bus delimiters."""
    block = None
    for line, raw in enumerate(stream, 1):
        if block is None and "//" not in raw and "/*" not in raw:
            words = raw.split()
        else:
            buf = []
            i = 0
            quoted = False
            while i < len(raw):
                if block:
                    end = raw.find("*/", i)
                    if end < 0:
                        break
                    block = None
                    i = end + 2
                elif raw[i] == "\\":
                    buf.append(raw[i:i+2])
                    i += 2
                elif not quoted and raw.startswith("//", i):
                    break
                elif not quoted and raw.startswith("/*", i):
                    block = line
                    buf.append(" ")
                    i += 2
                else:
                    if raw[i] == '"':
                        quoted = not quoted
                    buf.append(raw[i])
                    i += 1
            words = "".join(buf).split()
        if words:
            yield line, words
    if block:
        raise SpefError(f"unterminated comment starting at line {block}")


class Reader:
    def __init__(self, corner, *, sink=None):
        self.sink = sink
        self.net_count = 0
        self.first_triplet = None
        if corner is not None and corner not in _CORNERS:
            raise SpefError("corner must be min, typ or max")
        self.corner = corner
        self.units = {}
        self.mapping = {}
        self.ports = {}
        self.headers = {}
        self.nets = {}
        self.delimiter = ":"
        self.net = None
        self.section = None
        self.line = 0

    def name(self, text):
        if not text.startswith("*"):
            return text
        match = _MAP.fullmatch(text)
        if not match or (match[2] and not match[2].startswith(self.delimiter)):
            raise SpefError(f"invalid mapped name {text!r}")
        if match[1] not in self.mapping:
            raise SpefError(f"undefined *NAME_MAP entry in {text!r}")
        return self.mapping[match[1]] + match[2]

    def quantity(self, text, unit):
        if unit not in self.units:
            raise SpefError(f"missing {unit}")
        fields = text.split(":")
        if len(fields) not in (1, 3):
            raise SpefError(f"expected value or min:typ:max, got {text!r}")
        values = [number(f, self.units[unit]) for f in fields]
        if min(values) < 0:
            raise SpefError(f"negative passive value {text!r}")
        if len(values) == 1:
            return values[0], None
        if self.corner is None:
            raise SpefError("triplet requires --corner min, typ or max")
        if self.first_triplet is None:
            self.first_triplet = self.line
        return values[_CORNERS.index(self.corner)], tuple(values)

    def pin(self, words, kind):
        if len(words) < 2 or words[1] not in ("I", "O", "B"):
            raise SpefError("expected connection name and direction I, O or B")
        cell = load = xy = triplet = None
        seen = set()
        i = 2
        while i < len(words):
            tag = words[i]
            i += 1
            if tag in seen:
                raise SpefError(f"duplicate pin attribute {tag}")
            seen.add(tag)
            if tag == "*C" and i+1 < len(words):
                xy = number(words[i]), number(words[i+1])
                i += 2
            elif tag == "*D" and i < len(words):
                cell = self.name(words[i])
                i += 1
            elif tag == "*L" and i < len(words):
                load, triplet = self.quantity(words[i], "*C_UNIT")
                i += 1
            else:
                raise SpefError(f"unsupported or incomplete pin attribute {tag!r}")
        return Pin(self.name(words[0]), kind, words[1], cell, load, self.line, xy, triplet)

    def header(self, words):
        key, *args = words
        if self.net_count:
            raise SpefError(f"expected *D_NET, got {key!r}")
        if key == "*SPEF" and self.headers:
            raise SpefError("unexpected second SPEF header")
        if not self.headers and key != "*SPEF":
            raise SpefError("expected *SPEF header")
        if key in self.headers:
            raise SpefError(f"duplicate {key}")
        if key in ("*NAME_MAP", "*PORTS") and not args:
            self.section = key
        elif self.section == "*NAME_MAP" and re.fullmatch(r"\*[0-9]+", key):
            if len(args) != 1 or key[1:] in self.mapping:
                raise SpefError(f"invalid or repeated name map entry {key}")
            self.mapping[key[1:]] = args[0]
            return
        elif key in ("*POWER_NETS", "*GROUND_NETS"):
            self.section = key
        elif self.section in ("*POWER_NETS", "*GROUND_NETS") and (
                not key.startswith("*") or _MAP.fullmatch(key)):
            return
        elif self.section == "*PORTS" and (not key.startswith("*") or _MAP.fullmatch(key)):
            port = self.pin(words, "P")
            if port.name in self.ports:
                raise SpefError(f"repeated port {port.name!r}")
            self.ports[port.name] = port
            return
        elif key in _UNITS:
            if len(args) != 2 or args[1].upper() not in _UNITS[key]:
                raise SpefError(f"unsupported {key}, expected {' or '.join(_UNITS[key])}")
            factor = number(args[0], _UNITS[key][args[1].upper()])
            if factor <= 0:
                raise SpefError(f"{key} scale must be positive")
            self.units[key] = factor
        elif key == "*DELIMITER" and len(args) == 1 and len(args[0]) == 1:
            self.delimiter = args[0]
        elif key not in ("*SPEF", "*DESIGN", "*DATE", "*VENDOR", "*VERSION", "*PROGRAM",
                         "*T_UNIT", "*L_UNIT", "*DESIGN_FLOW", "*DIVIDER", "*BUS_DELIMITER") or not args:
            raise SpefError(f"unsupported or malformed SPEF record {key!r}")
        value = " ".join(args)
        # Keep distinct quoted fields in *DESIGN_FLOW intact.
        if value.startswith('"') and value.endswith('"') and value.count('"') == 2:
            value = value[1:-1]
        self.headers[key] = value

    def record(self, words):
        key = words[0]
        if self.net is None:
            if key != "*D_NET":
                self.header(words)
                return
            if len(words) != 3 or "*SPEF" not in self.headers:
                raise SpefError("expected *D_NET name capacitance after *SPEF header")
            name = self.name(words[1])
            if name in self.nets:
                raise SpefError(f"duplicate *D_NET {name!r}")
            cap, triplet = self.quantity(words[2], "*C_UNIT")
            self.net = Net(name, cap, self.line, declared_triplet=triplet)
            self.net_count += 1
            self.sections = set()
            self.section = None
        elif key == "*END" and len(words) == 1:
            if self.sink is None:
                self.nets[self.net.name] = self.net
            else:
                self.sink(self.net, self.ports)
            self.net = None
        elif key in ("*CONN", "*CAP", "*RES") and len(words) == 1:
            if key in self.sections:
                raise SpefError(f"repeated {key} in {self.net.name!r}")
            self.sections.add(key)
            self.section = key
            self.indices = set()
        elif self.section == "*CONN" and key in ("*I", "*P"):
            pin = self.pin(words[1:], key[1:])
            if key == "*P" and pin.name in self.ports:
                port = self.ports[pin.name]
                if port.direction != pin.direction:
                    raise SpefError(f"direction differs from *PORTS for {pin.name!r}")
                if pin.xy is None and port.xy is not None:
                    pin = replace(pin, xy=port.xy)
                if port.load_f is not None:
                    if pin.load_f is not None and (pin.load_triplet or (pin.load_f,)*3) != (
                            port.load_triplet or (port.load_f,)*3):
                        raise SpefError(f"load differs from *PORTS for {pin.name!r}")
                    pin = replace(pin, load_f=port.load_f, load_triplet=port.load_triplet)
            self.net.pins.append(pin)
        elif self.section == "*CONN" and key == "*N" and len(words) == 5 and words[2] == "*C":
            name = self.name(words[1])
            if name in self.net.internal:
                raise SpefError(f"repeated *N {name!r}")
            self.net.internal[name] = Junction(self.line, (number(words[3]), number(words[4])))
        elif self.section in ("*CAP", "*RES") and key.isascii() and key.isdecimal():
            cap = self.section == "*CAP"
            if len(words) != 4 and not (cap and len(words) == 3):
                raise SpefError(f"malformed {self.section} element")
            idx = int(key)
            if idx in self.indices:
                raise SpefError(f"repeated {self.section} index {key}")
            self.indices.add(idx)
            value, triplet = self.quantity(words[-1], "*C_UNIT" if cap else "*R_UNIT")
            e = Element(self.name(words[1]), self.name(words[2]) if len(words) == 4 else None,
                        value, self.line, idx, triplet)
            (self.net.capacitors if cap else self.net.resistors).append(e)
        else:
            raise SpefError(f"unsupported or misplaced {key!r} in {self.net.name!r}")

    def read(self, stream):
        try:
            for self.line, row in records(stream):
                self.record(row)
            if self.net:
                raise SpefError(f"missing *END for {self.net.name!r}")
            if not self.net_count:
                raise SpefError("no distributed *D_NET networks")
        except ValueError as exc:
            raise SpefError(f"line {self.line}: {exc}") from exc


def partition(net, ports):
    """Separate local ownership evidence from unresolved pairs on one net."""
    claims = {}
    for pin in net.pins:
        if pin.name in claims:
            raise SpefError(f"line {pin.line}: repeated pin {pin.name!r}")
        claims[pin.name] = pin.line
    for name, junction in net.internal.items():
        if name in claims:
            raise SpefError(f"line {junction.line}: *N {name!r} is already a pin")
        claims[name] = junction.line
    for e in net.resistors:
        claims.setdefault(e.a, e.line)
        claims.setdefault(e.b, e.line)
    pairs = {}
    for e in net.capacitors:
        if e.b is None:
            claims.setdefault(e.a, e.line)
        else:
            key = (e.a, e.b) if e.a <= e.b else (e.b, e.a)
            pairs.setdefault(key, []).append(e)
    # Unused ports are allowed in partial extractions. A used one
    # must be a terminal, never an internal junction.
    if ports:
        terminals = {p.name for p in net.pins if p.kind == "P"}
        for node in claims:
            if node in ports and node not in terminals:
                missing_port(ports[node])
    return claims, pairs


def missing_port(pin):
    raise SpefError(f"line {pin.line}: *PORTS entry {pin.name!r} is used "
                    "without a matching *P in *CONN")


def resolve(a, b, left, right, copies, ports):
    """Resolve a pair once, using declaration order across and within nets."""
    if left is None and a in ports:
        missing_port(ports[a])
    if right is None and b in ports:
        missing_port(ports[b])
    first = next(iter(copies.values()))
    if not copies.keys() <= {left, right}:
        raise SpefError(f"line {first[0].line}: coupling {a!r} to {b!r} needs an "
                        "endpoint on its declaring net (check *CONN and *RES)")

    def signatures(elements):
        return sorted(e.triplet or (e.value,)*3 for e in elements)

    if len(copies) == 2:
        second = list(copies.values())[1]
        if signatures(first) != signatures(second):
            raise SpefError(f"lines {first[0].line}, {second[0].line}: conflicting "
                            f"coupling copies between {a!r} and {b!r}")
    return first, len(first) if len(copies) == 2 else 0
