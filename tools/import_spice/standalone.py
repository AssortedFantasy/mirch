"""Translate a deliberately small vocabulary, never verbatim foreign input."""
from dataclasses import dataclass, field
from decimal import Decimal, InvalidOperation, localcontext
import re

NAME = r"[a-zA-Z][a-zA-Z0-9_]*"
NODE = r"[a-zA-Z0-9_]+"
NUMBER = re.compile(r"([+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?)([a-zA-Z]*)")
SCALES = {"": 0, "t": 12, "g": 9, "meg": 6, "k": 3, "m": -3, "u": -6,
          "n": -9, "p": -12, "f": -15}


def literal(token: str, unit: str) -> Decimal:
    """In ngspice a leading scale wins over a unit, even in 1F."""
    match = NUMBER.fullmatch(token)
    if not match or len(token) > 128:
        raise ValueError(f"expected a decimal {unit} literal, got {token!r}")
    base, tail = match.groups()
    tail = tail.lower()
    scale = "meg" if tail.startswith("meg") else tail[:1] if tail[:1] in SCALES else ""
    if tail[len(scale):] not in ("", unit.lower()):
        raise ValueError(f"unrecognized or ambiguous suffix in {token!r} for {unit}")
    try:
        with localcontext() as ctx:
            ctx.prec = 160
            value = Decimal(base)
            if not -308 <= value.adjusted() <= 308:
                raise ValueError(f"out-of-range literal {token!r}")
            value = value.scaleb(SCALES[scale]).normalize()
    except InvalidOperation as exc:
        raise ValueError(f"invalid literal {token!r}") from exc
    if value and not 2.2250738585072014e-308 <= abs(float(value)) <= 1.7976931348623157e308:
        raise ValueError(f"out-of-range literal {token!r}")
    return value


def positive(token, unit):
    x = literal(token, unit)
    if x <= 0:
        raise ValueError(f"expected positive {unit}, got {token!r}")
    return x


def source(text, unit):
    wave = re.fullmatch(r"(?:(.*?\S)\s+)?(pulse|pwl|sin)\s*\(([^()]*)\)", text, re.I)
    if wave:
        prefix, kind, args = wave.groups()
        tokens = args.replace(",", " ").split()
        if re.search(r"^\s*,|,\s*,|,\s*$", args):
            raise ValueError("waveform has an omitted argument")
        if kind.lower() == "sin":
            if len(tokens) != 3:
                raise ValueError("use exactly SIN(offset amplitude Hz) without delay, damping or phase")
            args = [literal(tokens[0], unit), literal(tokens[1], unit), positive(tokens[2], "Hz")]
        elif kind.lower() == "pulse":
            if len(tokens) == 8:
                raise ValueError("an eighth PULSE argument depends on cycle-count or phase compatibility")
            if len(tokens) != 7:
                raise ValueError("spell out all seven PULSE values, including finite ramps")
            args = [literal(t, unit if i < 2 else "s") for i, t in enumerate(tokens)]
            _, _, delay, rise, fall, width, period = map(float, args)
            if delay < 0 or min(rise, fall, width) <= 0 or rise + fall + width > period:
                raise ValueError("PULSE uses implicit timing or overlapping ramps")
        else:
            if len(tokens) < 4 or len(tokens) % 2:
                raise ValueError("PWL needs at least two time/value pairs")
            args = [literal(t, unit if i % 2 else "s") for i, t in enumerate(tokens)]
            times = list(map(float, args[::2]))
            if times[0] or any(b <= a for a, b in zip(times, times[1:])):
                raise ValueError("PWL must start at zero and have strictly increasing times")
        dc, suffix = bias((prefix or "").split(), unit)
        initial = args[1] if kind.lower() == "pwl" else args[0]
        if dc is not None and initial != dc:
            raise ValueError("explicit DC differs from time-zero drive. Review startup separately.")
        return kind.lower() + "(" + " ".join(map(str, args)) + ")" + suffix

    dc, suffix = bias(text.split(), unit)
    if dc is None and not suffix:
        raise ValueError("expected an explicit DC, AC or transient drive")
    return ("0" if dc is None else str(dc)) + suffix


def bias(tokens, unit):
    if len(tokens) >= 2 and tokens[-2].lower() == "ac":
        suffix = " ac " + str(literal(tokens[-1], unit))
        tokens = tokens[:-2]
    else:
        suffix = ""
    if len(tokens) == 2 and tokens[0].lower() == "dc":
        tokens = tokens[1:]
    if len(tokens) > 1:
        raise ValueError("supported sources are DC, real AC, explicit SIN, PULSE and PWL")
    return (literal(tokens[0], unit) if tokens else None), suffix


@dataclass
class Circuit:
    nodes: dict = field(default_factory=dict)
    devices: dict = field(default_factory=dict)
    branches: dict = field(default_factory=dict)

    def add(self, line):
        words = line.split()
        name = words[0]
        kind = name[0].upper()
        if kind in ("M", "D", "Q"):
            raise ValueError("verify the model equations, parameters and temperature before porting this device")
        if kind == "X":
            raise ValueError("review the referenced subcircuit, pin order and parameter bindings")
        if not re.fullmatch(NAME, name) or kind not in "RCLVIGE":
            raise ValueError("only R C L V I G E and static voltage gain A devices with simple names translate")
        if name.lower() in self.devices:
            raise ValueError(f"duplicate device {name}")
        count = 4 if kind in "GE" else 2
        parts = line.split(None, count + 1)
        if len(parts) != count + 2:
            raise ValueError(f"expected {count} pins and an explicit value")
        pins, value = parts[1:-1], parts[-1]
        for pin in pins:
            if not re.fullmatch(NODE, pin) or pin.lower() == "gnd":
                raise ValueError(f"unsupported node {pin!r}, spell ground as 0")
        if kind in "CL" and "ic=" in value.lower():
            raise ValueError("review the initial state explicitly before using native init=given")
        if kind in "VI":
            converted = source(value, "V" if kind == "V" else "A")
        elif kind in "GE":
            converted = str(literal(value, "S" if kind == "G" else ""))
        else:
            converted = str(positive(value, {"R": "Ohm", "C": "F", "L": "H"}[kind]))
        for pin in pins:
            self.nodes.setdefault(pin.lower(), pin)
        if kind in "VEL":
            self.branches[name.lower()] = name
        self.devices[name.lower()] = " ".join((name, *pins, converted))
        return self.devices[name.lower()]

    def probe(self, expr):
        match = re.fullmatch(r"([vi])\((" + NODE + r")(?:,(" + NODE + r"))?\)", expr, re.I)
        if not match:
            raise ValueError("only simple v(node), v(node,ref) or i(Vsource) probes translate")
        op, a, b = match.groups()
        if op.lower() == "i":
            if b or not a.lower().startswith("v") or a.lower() not in self.branches:
                raise ValueError(f"expected current through an independent voltage source, got {expr}")
        elif a.lower() not in self.nodes or (b and b.lower() not in self.nodes):
            raise ValueError(f"unknown node in {expr}")
        return expr


def analysis(words):
    command, *args = words
    if command.lower() == ".op" and not args:
        return ".op", None
    if command.lower() == ".tran":
        if args and args[-1].lower() == "uic":
            raise ValueError("UIC skips bias. Verify every initial condition and native init=given consistency.")
        if not 2 <= len(args) <= 4:
            raise ValueError("use .tran step stop [0 [maxstep]] with ordinary bias initialization")
        step, stop = (positive(t, "s") for t in args[:2])
        if len(args) >= 3 and literal(args[2], "s") != 0:
            raise ValueError("a delayed recording window requires manual translation")
        cap = positive(args[3], "s") if len(args) == 4 else min(step, stop / 50)
        if float(cap) < 2.2250738585072014e-308:
            raise ValueError("transient step underflow")
        return f".tran to={stop} maxstep={cap} init=op", stop
    if command.lower() == ".ac" and len(args) == 4 and [s.lower() for s in args[:2]] == ["lin", "1"]:
        freq = positive(args[2], "Hz")
        if freq == positive(args[3], "Hz"):
            return f".ac freq={freq}", freq
    if command.lower() == ".ac":
        raise ValueError("use host.review_sweep for reviewed grids or request one .ac lin 1 f f point at a time")
    if command.lower() == ".dc":
        raise ValueError("use host.review_sweep to inspect a single-source DC grid in Python")
    raise ValueError("standalone .op, .tran and .ac lin 1 f f translate directly")


def measurement(circuit, words, stop):
    if len(words) < 5 or words[1].lower() != "tran" or not re.fullmatch(NAME, words[2]):
        raise ValueError("expected a named .meas tran observation")
    _, _, name, op, expr, *tail = words
    op = op.lower()
    fields = {}
    for token in tail:
        key, sep, value = token.partition("=")
        key = key.lower()
        if not sep or key in fields:
            raise ValueError("expected distinct key=value fields")
        fields[key] = value
    if op == "when" and len(fields) == 1 and set(fields) <= {"rise", "fall"}:
        probe, _, threshold = expr.partition("=")
        edge, index = next(iter(fields.items()))
        if not re.fullmatch("[1-9][0-9]{0,8}", index):
            raise ValueError("use a positive explicit crossing index")
        level = literal(threshold, "V" if probe.lower().startswith("v") else "A")
        suffix = f"{edge}={index} level={level}"
    elif op == "find" and set(fields) == {"at"}:
        probe = expr
        at = literal(fields["at"], "s")
        if not 0 <= at <= stop:
            raise ValueError("sample lies outside the transient")
        suffix = f"at={at}"
    elif op in ("max", "min", "integ") and set(fields) <= {"from", "to"}:
        probe = expr
        a = literal(fields.get("from", "0"), "s")
        b = literal(fields["to"], "s") if "to" in fields else stop
        if not 0 <= a < b <= stop:
            raise ValueError("invalid measurement window")
        suffix = f"{'integral' if op == 'integ' else op} from={a} to={b}"
    else:
        raise ValueError("translate complex expressions or trigger/target pairing explicitly")
    return f".measure {name} {circuit.probe(probe)} {suffix}"
