"""Translate a deliberately small vocabulary, never verbatim foreign input."""
from dataclasses import dataclass, field
from decimal import Decimal, InvalidOperation, localcontext
from functools import partial
import re

NAME = r"[a-zA-Z][a-zA-Z0-9_]*"
NODE = r"[a-zA-Z0-9_]+"
PATH = rf"(?:[xX][a-zA-Z0-9_]*\.)*{NODE}"
NUMBER = re.compile(r"([+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?)([a-zA-Z]*)")
SCALES = {"": 0, "t": 12, "g": 9, "meg": 6, "k": 3, "m": -3, "u": -6,
          "n": -9, "p": -12, "f": -15, "a": -18}


def literal(token: str, unit: str | None) -> Decimal:
    """In ngspice a leading scale wins over a unit, even in 1F."""
    match = NUMBER.fullmatch(token)
    if not match or len(token) > 128:
        raise ValueError(f"expected a decimal {unit or 'parameter'} literal, got {token!r}")
    base, tail = match.groups()
    tail = tail.lower()
    scale = "meg" if tail.startswith("meg") else tail[:1] if tail[:1] in SCALES else ""
    suffixes = ("", "v", "a", "s", "hz", "ohm", "f", "h") if unit is None else ("", unit.lower())
    if tail[len(scale):] not in suffixes:
        raise ValueError(f"unrecognized or ambiguous suffix in {token!r} for {unit or 'a parameter'}")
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


def _render(token, value):
    # Only called after validating the entire literal or {name} token.
    return token if token.startswith("{") else str(value)


def source(text, unit, contacts, read, nominal):
    wave = re.fullmatch(r"(?:(.*?\S)\s+)?(pulse|pwl|sin)\s*\(([^()]*)\)", text, re.I)
    if wave:
        prefix, kind, args = wave.groups()
        tokens = args.replace(",", " ").split()
        if re.search(r"^\s*,|,\s*,|,\s*$", args):
            raise ValueError("waveform has an omitted argument")
        if kind.lower() == "sin":
            if len(tokens) != 3:
                raise ValueError("use exactly SIN(offset amplitude Hz) without delay, damping or phase")
            args = [nominal(tokens[0], unit), nominal(tokens[1], unit), nominal(tokens[2], "Hz", True)]
        elif kind.lower() == "pulse":
            if len(tokens) == 8:
                raise ValueError("an eighth PULSE argument depends on cycle-count or phase compatibility")
            if len(tokens) != 7:
                raise ValueError("spell out all seven PULSE values, including finite ramps")
            args = [nominal(t, unit if i < 2 else "s") for i, t in enumerate(tokens)]
            _, _, delay, rise, fall, width, period = map(float, args)
            if delay < 0 or min(rise, fall, width) <= 0 or rise + fall + width > period:
                raise ValueError("PULSE uses implicit timing or overlapping ramps")
        else:
            if len(tokens) < 4 or len(tokens) % 2:
                raise ValueError("PWL needs at least two time/value pairs")
            args = [nominal(t, unit if i % 2 else "s") for i, t in enumerate(tokens)]
            times = list(map(float, args[::2]))
            if times[0] or any(b <= a for a, b in zip(times, times[1:])):
                raise ValueError("PWL must start at zero and have strictly increasing times")
        dc, suffix = bias((prefix or "").split(), unit)
        initial = 1 if kind.lower() == "pwl" else 0
        if dc is not None and tokens[initial].startswith("{"):
            raise ValueError("an edit could change waveform startup independently of explicit DC")
        if dc is not None and args[initial] != dc:
            raise ValueError("explicit DC differs from time-zero drive. Review startup separately.")
        # ngspice may count a threshold touch differently from Mirch's
        # arrival rule. Remember directly driven extrema, including shelves.
        if kind.lower() == "pwl":
            levels = list(map(float, args[1::2]))
            contacts.update((levels[0], levels[-1]))
            contacts.update(b for a, b, c in zip(levels, levels[1:], levels[2:])
                            if not (a < b < c or a > b > c))
        elif kind.lower() == "pulse":
            contacts.update(map(float, args[:2]))
        else:
            offset, amplitude = map(float, args[:2])
            contacts.update((offset - amplitude, offset + amplitude))
        values = [_render(t, v) for t, v in zip(tokens, args, strict=True)]
        return kind.lower() + "(" + " ".join(values) + ")" + suffix

    dc, suffix = bias(text.split(), unit, read)
    if dc is None and not suffix:
        raise ValueError("expected an explicit DC, AC or transient drive")
    return ("0" if dc is None else str(dc)) + suffix


def bias(tokens, unit, read=literal):
    if len(tokens) >= 2 and tokens[-2].lower() == "ac":
        suffix = " ac " + str(read(tokens[-1], unit))
        tokens = tokens[:-2]
    else:
        suffix = ""
    if len(tokens) == 2 and tokens[0].lower() == "dc":
        tokens = tokens[1:]
    if len(tokens) > 1:
        raise ValueError("supported sources are DC, real AC, explicit SIN, PULSE and PWL")
    return (read(tokens[0], unit) if tokens else None), suffix


@dataclass
class Circuit:
    nodes: dict = field(default_factory=dict)
    devices: dict = field(default_factory=dict)
    branches: dict = field(default_factory=dict)
    contacts: dict = field(default_factory=dict)
    children: dict = field(default_factory=dict)
    controls: list = field(default_factory=list)

    def add(self, row, line, scope):
        read = partial(scope.read, row)
        words = line.split()
        name = words[0]
        kind = name[0].upper()
        if kind in ("M", "D", "Q"):
            raise ValueError("verify the model equations, parameters and temperature before porting this device")
        if not re.fullmatch(NAME, name) or kind not in "RCLVIGEFH":
            raise ValueError("only R C L V I G E F H and static voltage gain A devices with simple names translate")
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
            contacts = set()
            converted = source(value, "V" if kind == "V" else "A", contacts, read, scope.nominal)
            if kind == "V" and contacts:
                p, n = (pin.lower() for pin in pins)
                self.contacts.setdefault(p, {})[n] = contacts
                self.contacts.setdefault(n, {})[p] = {-v for v in contacts}
        elif kind in "FH":
            terms = value.split()
            if len(terms) != 2 or not re.fullmatch(r"[vV][a-zA-Z0-9_]*", terms[0]):
                raise ValueError("expected an independent voltage source name and a linear gain")
            control, gain = terms
            factor = read(gain, "" if kind == "F" else "Ohm")
            self.controls.append((row, control))
            converted = f"{control} {factor}"
        else:
            unit = {"R": "Ohm", "C": "F", "L": "H", "G": "S", "E": ""}[kind]
            converted = str(read(value, unit, kind in "RCL"))
        for pin in pins:
            self.nodes.setdefault(pin.lower(), pin)
        if kind in "VELH":
            self.branches[name.lower()] = name
        self.devices[name.lower()] = " ".join((name, *pins, converted))
        return self.devices[name.lower()]

    def node(self, path):
        """Resolve a private node and its local names for ground."""
        *instances, name = path.lower().split(".")
        circuit, ports, ground = self, {}, {"0"}
        for instance in instances:
            if instance not in circuit.children:
                raise ValueError(f"unknown instance {instance} in {path}")
            circuit, ports = circuit.children[instance]
            ground = {port for port, pin in ports.items() if pin in ground}
        if name not in circuit.nodes or name in ports:
            raise ValueError(f"unknown node {path}. Probe a formal port at its parent node")
        return circuit, name, ground

    def check_level(self, path, level):
        circuit, node, ground = self.node(path)
        for ref, contacts in circuit.contacts.get(node, {}).items():
            if ref not in ground:
                raise ValueError(f"review v({path}) against a waveform source with a non-ground reference")
            if float(level) in contacts:
                raise ValueError(f"v({path}) touches a drive endpoint or extremum at {level} V. Review edge counting")

    def probe(self, expr):
        match = re.fullmatch(r"([vi])\((" + PATH + r")(?:,(" + PATH + r"))?\)", expr, re.I)
        if not match:
            raise ValueError("only simple v(node), v(node,ref) or i(Vsource) probes translate")
        op, a, b = match.groups()
        if op.lower() == "i":
            if b or not a.lower().startswith("v") or a.lower() not in self.branches:
                raise ValueError(f"expected current through an independent voltage source, got {expr}")
        else:
            self.node(a)
            if b:
                self.node(b)
        return expr


def analysis(words, nominal):
    command, *args = words
    if command.lower() == ".op" and not args:
        return ".op", None
    if command.lower() == ".tran":
        if args and args[-1].lower() == "uic":
            raise ValueError("UIC skips bias. Verify every initial condition and native init=given consistency.")
        if not 2 <= len(args) <= 4:
            raise ValueError("use .tran step stop [0 [maxstep]] with ordinary bias initialization")
        step, stop = (nominal(t, "s", True) for t in args[:2])
        if len(args) >= 3 and literal(args[2], "s") != 0:
            raise ValueError("a delayed recording window requires manual translation")
        if len(args) == 4:
            cap = nominal(args[3], "s", True)
            maximum = _render(args[3], cap)
        elif step <= stop / 50:
            cap, maximum = step, _render(args[0], step)
        else:
            if args[0].startswith("{") or args[1].startswith("{"):
                raise ValueError("default stop/50 depends on parameters. Specify .tran step stop 0 maxstep")
            cap = maximum = stop / 50
        if float(cap) < 2.2250738585072014e-308:
            raise ValueError("transient step underflow")
        return f".tran to={_render(args[1], stop)} maxstep={maximum} init=op", stop
    if command.lower() == ".ac" and len(args) == 4 and [s.lower() for s in args[:2]] == ["lin", "1"]:
        freq = nominal(args[2], "Hz", True)
        if freq == nominal(args[3], "Hz", True):
            if any(t.startswith("{") for t in args[2:]) and args[2].lower() != args[3].lower():
                raise ValueError("use the same parameter for both AC endpoints")
            return f".ac freq={_render(args[2], freq)}", freq
    if command.lower() == ".ac":
        raise ValueError("use host.review_sweep for reviewed grids or request one .ac lin 1 f f point at a time")
    if command.lower() == ".dc":
        raise ValueError("use host.review_sweep to inspect a single-source DC grid in Python")
    raise ValueError("standalone .op, .tran and .ac lin 1 f f translate directly")


def _fields(tokens):
    fields = {}
    for token in tokens:
        key, sep, value = token.partition("=")
        key = key.lower()
        if not sep or key in fields or not value:
            raise ValueError(f"expected distinct key=value fields, check {token!r}")
        fields[key] = value
    return fields


def _crossing(scope, probe, threshold, fields):
    probe = scope.circuit.probe(probe)
    if "," in probe:
        raise ValueError("review differential crossing semantics. Use v(node) or i(Vsource)")
    if set(fields) not in ({"rise"}, {"fall"}):
        raise ValueError("specify one RISE=N or FALL=N from time zero. Review windows, CROSS and LAST separately")
    edge, index = next(iter(fields.items()))
    if not re.fullmatch("[1-9][0-9]{0,8}", index):
        raise ValueError(f"expected a positive explicit crossing index, got {index!r}")
    voltage = probe[0].lower() == "v"
    level = scope.nominal(threshold, "V" if voltage else "A")
    if voltage:
        scope.circuit.check_level(probe[2:-1], level)
    return f"{probe} {edge}={index} level={_render(threshold, level)}"


def _endpoint(scope, which, tokens):
    try:
        if not tokens or not tokens[0].lower().startswith(("v(", "i(")):
            raise ValueError("use v(node) or i(Vsource) with VAL=level and RISE=N or FALL=N")
        fields = _fields(tokens[1:])
        if "val" not in fields:
            raise ValueError("expected an explicit VAL=level")
        return _crossing(scope, tokens[0], fields.pop("val"), fields)
    except ValueError as exc:
        raise ValueError(f"{which} {exc}") from exc


def measurement(scope, words, stop):
    if len(words) < 5 or words[1].lower() != "tran" or not re.fullmatch(NAME, words[2]):
        raise ValueError("expected a named .meas tran observation")
    _, _, name, op, expr, *tail = words
    op = op.lower()
    if op == "trig":
        tokens = [expr, *tail]
        splits = [i for i, t in enumerate(tokens) if t.lower() == "targ"]
        if len(splits) != 1:
            raise ValueError("expected one TARG after TRIG")
        split = splits[0]
        trigger = _endpoint(scope, "TRIG", tokens[:split])
        target = _endpoint(scope, "TARG", tokens[split + 1:])
        return f".measure {name} trig {trigger} targ {target}"
    fields = _fields(tail)
    if op == "when":
        probe, _, threshold = expr.partition("=")
        return f".measure {name} " + _crossing(scope, probe, threshold, fields)
    elif op == "find" and set(fields) == {"at"}:
        probe = expr
        at = scope.nominal(fields["at"], "s")
        if not 0 <= at <= stop:
            raise ValueError("sample lies outside the transient")
        suffix = "at=" + _render(fields["at"], at)
    elif op in ("max", "min", "integ") and set(fields) <= {"from", "to"}:
        probe = expr
        a = scope.nominal(fields.get("from", "0"), "s")
        b = scope.nominal(fields["to"], "s") if "to" in fields else stop
        if not 0 <= a < b <= stop:
            raise ValueError("invalid measurement window")
        suffix = "integral" if op == "integ" else op
        if "from" in fields:
            suffix += " from=" + _render(fields["from"], a)
        if "to" in fields:
            suffix += " to=" + _render(fields["to"], b)
    else:
        raise ValueError("use FIND AT, MIN, MAX, INTEG, WHEN or an explicit TRIG/TARG pair")
    return f".measure {name} {scope.circuit.probe(probe)} {suffix}"
