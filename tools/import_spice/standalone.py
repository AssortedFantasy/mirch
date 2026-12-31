"""Translate a deliberately small vocabulary, never verbatim foreign input."""
from dataclasses import dataclass, field
from functools import partial
import math
import re

from .affine import V_SOURCE, polynomial
from .grids import ac_grid, dc_grid
from .values import IDENTIFIER, NAME, PATH, literal, positive, native_value


def _render(token, value):
    # Only called after validating the entire literal or {name} token.
    return native_value(token) if token.startswith("{") else str(value)


def source(text, unit, contacts, read, nominal):
    # Normalize both AC placements through the same bias check. A second
    # AC or a phase argument must still fail, including on bare waveforms.
    parts = text.rsplit(None, 2)
    trailing = parts[1:] if len(parts) == 3 and parts[1].lower() == "ac" else []
    drive = parts[0] if trailing else text
    wave = re.fullmatch(r"(?:(.*?\S)\s+)?(pulse|pwl|sin)\s*\((.*)\)", drive, re.I)
    if not wave:
        wave = re.fullmatch(r"(?:(.*?\S)\s+)?(pulse|pwl|sin)\s+([^()]+)", drive, re.I)
    if wave:
        prefix, kind, args = wave.groups()
        tokens = args.replace(",", " ").split()
        if re.search(r"^\s*,|,\s*,|,\s*$", args):
            raise ValueError("waveform has an omitted argument")
        if kind.lower() == "sin":
            if not 3 <= len(tokens) <= 6:
                raise ValueError("use SIN(offset amplitude Hz [delay [damping [phase_deg]]])")
            units = (unit, unit, "Hz", "s", "Hz", "")
            args = [nominal(t, units[i], i == 2) for i, t in enumerate(tokens)]
            if any(x < 0 for x in args[3:5]):
                raise ValueError("SIN delay and damping must be nonnegative")
            offset, amplitude, hz = map(float, args[:3])
            damping = float(args[4]) if len(args) > 4 else 0
            if not (math.isfinite(abs(offset) + abs(amplitude)) and
                    math.isfinite(math.hypot(math.tau * amplitude * hz, amplitude * damping))):
                raise ValueError("SIN needs a finite peak and slope")
        elif kind.lower() == "pulse":
            if len(tokens) == 8:
                raise ValueError("an eighth PULSE argument depends on cycle-count or phase compatibility")
            if not 2 <= len(tokens) <= 7:
                raise ValueError("use PULSE(low high [delay [rise [fall [width [period]]]]])")
            args = [nominal(t, unit if i < 2 else "s") for i, t in enumerate(tokens)]
            if ((len(args) > 2 and args[2] < 0) or any(t <= 0 for t in args[3:])
                    or (len(args) == 7 and sum(args[3:6]) > args[6])):
                raise ValueError("PULSE needs nonnegative delay and positive, non-overlapping segments")
        else:
            if len(tokens) < 4 or len(tokens) % 2:
                raise ValueError("PWL needs at least two time/value pairs")
            args = [nominal(t, unit if i % 2 else "s") for i, t in enumerate(tokens)]
            times = list(map(float, args[::2]))
            if times[0] or any(b <= a for a, b in zip(times, times[1:])):
                raise ValueError("PWL must start at zero and have strictly increasing times")
        dc, suffix = bias((prefix or "").split() + trailing, unit, read)
        initial = 1 if kind.lower() == "pwl" else 0
        if (dc is not None and kind.lower() == "sin" and len(args) == 6
                and (args[5] != 0 or tokens[5].startswith("{"))):
            raise ValueError("review explicit DC against the phase-shifted SIN startup value")
        if dc is not None and (isinstance(dc, str) or tokens[initial].startswith("{")):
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
            contacts.update((offset - amplitude, offset + amplitude))
            if damping:
                # A different extremum on every cycle precludes a finite
                # contact list independent of the requested stop time.
                contacts.add(None)
            if len(args) == 6:
                phase = math.radians(math.remainder(float(args[5]), 360))
                contacts.add(offset + amplitude * math.sin(phase))
        values = [_render(t, v) for t, v in zip(tokens, args, strict=True)]
        return kind.lower() + "(" + " ".join(values) + ")" + suffix

    dc, suffix = bias(text.split(), unit, read)
    if dc is None and not suffix:
        raise ValueError("expected an explicit DC, AC or transient drive")
    return ("0" if dc is None else str(dc)) + suffix


def fill_pulse(row, step):
    """ngspice uses TSTEP for missing ramps, even if TMAX is smaller."""
    head, pulse, tail = row.detail.partition(" pulse(")
    if not pulse:
        return
    drive, ac, amplitude = tail.partition(" ac ")
    args, suffix = drive.removesuffix(")"), ac + amplitude
    values = args.split()
    if len(values) >= 5:
        return
    if row.scope != "deck" and step.startswith("{"):
        row.status, row.detail = "blocked", "Spell out PULSE edges to avoid capturing a local step parameter"
        return
    if len(values) == 2:
        values.append("0")
    values.extend([step] * (5-len(values)))
    row.detail = head + pulse + " ".join(values) + ")" + suffix


def bias(tokens, unit, read):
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
    couplings: dict = field(default_factory=dict)
    model_refs: list = field(default_factory=list)

    def add(self, row, line, scope):
        read = partial(scope.read, row)
        words = line.split()
        name = words[0]
        kind = name[0].upper()
        if kind in ("M", "Q"):
            raise ValueError("verify the model equations, parameters and temperature before porting this device")
        if not re.fullmatch(IDENTIFIER, name) or kind not in "RCLKVIGEFHDJ":
            raise ValueError("only R C L K V I G E F H D J and static voltage gain A devices with simple names translate")
        if name.lower() in self.devices:
            raise ValueError(f"duplicate device {name}")
        if kind == "K":
            # Windings are local device references. Do not add them as nodes.
            if len(words) != 4 or any(not re.fullmatch(IDENTIFIER, w) or w[0].lower() != "l"
                                      for w in words[1:3]):
                raise ValueError("use Kname Lfirst Lsecond coefficient")
            _, first, second, coefficient = words
            pair = tuple(sorted((first.lower(), second.lower())))
            if pair[0] == pair[1] or pair in self.couplings:
                raise ValueError("expected a unique pair of distinct windings")
            factor = read(coefficient, "")
            self.couplings[pair] = row, coefficient
            self.devices[name.lower()] = f"{name} {first} {second} {factor}"
            return self.devices[name.lower()]
        poly = kind in "GEFH" and re.match(r"poly\s*\(", " ".join(words[3:5]), re.I)
        count = 4 if kind in "GE" and not poly else 3 if kind == "J" else 2
        parts = line.split(None, count + 1)
        if len(parts) != count + 2:
            raise ValueError(f"expected {count} pins and an explicit value")
        pins, value = parts[1:-1], parts[-1]
        inputs = []
        if kind in "CL" and "ic=" in value.lower():
            raise ValueError("review the initial state explicitly before using native init=given")
        if kind in "VI":
            contacts = set()
            converted = source(value, "V" if kind == "V" else "A", contacts, read, scope.nominal)
            if kind == "V" and contacts:
                p, n = (pin.lower() for pin in pins)
                self.contacts.setdefault(p, {})[n] = contacts
                self.contacts.setdefault(n, {})[p] = {-v if v is not None else None for v in contacts}
        elif poly:
            converted, inputs, controls = polynomial(value, kind, read)
            self.controls.extend((row, control) for control in controls)
        elif kind in "DJ":
            model, *args = value.split()
            if not re.fullmatch(IDENTIFIER, model) or len(args) > (1 if kind == "J" else 0):
                raise ValueError("use Dname p n model or Jname drain gate source model [area]")
            converted = model + (" " + str(read(args[0], "", True)) if args else "")
            self.model_refs.append((row, model, ("d",) if kind == "D" else ("njf", "pjf")))
        elif kind in "FH":
            terms = value.split()
            if len(terms) != 2 or not re.fullmatch(V_SOURCE, terms[0]):
                raise ValueError("expected an independent voltage source name and a linear gain")
            control, gain = terms
            factor = read(gain, "" if kind == "F" else "Ohm")
            self.controls.append((row, control))
            converted = f"{control} {factor}"
        else:
            unit = {"R": "Ohm", "C": "F", "L": "H", "G": "S", "E": ""}[kind]
            converted = str(read(value, unit, kind in "RCL"))
        for pin in pins + inputs:
            if not scope.valid_pin(pin):
                raise ValueError(f"unsupported node {pin!r}, spell ground as 0")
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
            if None in contacts:
                raise ValueError(f"review crossings of v({path}) at decaying SIN extrema")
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

    def ac_projection(self, expr):
        """Keep explicit scalar projections separate from complex outputs."""
        match = re.fullmatch(r"([vi])(?:db|[mpri])(\(.*\))", expr, re.I)
        if not match:
            return None
        bare = self.ac_probe(match[1] + match[2])
        return expr.split("(", 1)[0].lower() + bare[1:]

    def ac_probe(self, expr):
        """Use the signed current of one element, even in parallel branches."""
        match = re.fullmatch(r"(vd|i)\((" + IDENTIFIER + r")\)", expr, re.I)
        if match:
            name = match[2].lower()
            if name in self.devices and name[0] in "rclv":
                device, p, n, *_ = self.devices[name].split()
                if match[1].lower() == "vd":
                    return f"v({p},{n})"
                return f"i({device})"
        return self.probe(expr)


def analysis(words, nominal, rows, circuit):
    command, *args = words
    if command.lower() == ".op" and not args:
        return ".op", None
    if command.lower() == ".tf":
        if len(args) < 2 or args[-1][0].lower() not in "vi" or args[-1].lower() not in circuit.devices:
            raise ValueError("use .tf OUTPUT SOURCE with an independent V or I source")
        probe = re.sub(r"\s*([(),])\s*", r"\1", " ".join(args[:-1]))
        return f".tf {circuit.probe(probe)} {args[-1]}", None
    if command.lower() == ".tran":
        if args and args[-1].lower() == "uic":
            raise ValueError("UIC skips bias. Verify every initial condition and native init=given consistency.")
        if args and args[0].lower().startswith("to="):
            fields = _fields(args)
            if fields.keys() - {"to", "maxstep", "init"} or fields.get("init", "op").lower() != "op":
                raise ValueError("use .tran to=stop [maxstep=step] [init=op]")
            stop = nominal(fields["to"], "s", True)
            card = ".tran to=" + _render(fields["to"], stop)
            if "maxstep" in fields:
                cap = fields["maxstep"]
                card += " maxstep=" + _render(cap, nominal(cap, "s", True))
            return card + " init=op", stop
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
            return f".ac freq={_render(args[2], freq)}", 1
    if command.lower() == ".ac":
        if len(args) != 4:
            raise ValueError("use .ac lin|dec|oct N START STOP")
        mode = args[0].lower()
        (start, stop), count = ac_grid(mode, *args[1:], 100_000)
        if mode == "lin":
            if count == 2:
                raise ValueError("ngspice 47 may return only one LIN 2 point. Review the intended grid")
            if float(stop - start)/(count-1) < math.ulp(float(stop)):
                raise ValueError("increase the AC step to keep frequencies distinct after rounding")
        return f".ac {mode} {args[1]} {start} {stop}", count
    if command.lower() == ".dc":
        if len(args) not in (4, 8) or (len(args) == 8 and args[0].lower() == args[4].lower()):
            raise ValueError("use .dc SOURCE START STOP STEP for one or two distinct V or I sources")
        card, count = [".dc"], 1
        for i in range(0, len(args), 4):
            _, values, size = dc_grid(rows, *args[i:i+4], 100_000 // count)
            a, b, step = map(float, values)
            if abs(step) < max(math.ulp(a), math.ulp(b)):
                raise ValueError("increase the DC step to keep points distinct after rounding")
            count *= size
            card.extend([args[i], *map(str, values)])
        return " ".join(card), count
    raise ValueError("standalone .op, .tran, .dc, .tf and .ac translate directly")


def _fields(tokens):
    fields = {}
    for token in tokens:
        key, sep, value = token.partition("=")
        key = key.lower()
        if not sep or key in fields or not value:
            raise ValueError(f"expected distinct key=value fields, check {token!r}")
        fields[key] = value
    return fields


def _crossing(scope, probe, threshold, fields, *, sample=False):
    probe = scope.circuit.probe(probe)
    if "," in probe:
        raise ValueError("review differential crossing semantics. Use v(node) or i(Vsource)")
    if set(fields) not in ({"rise"}, {"fall"}) and not (sample and set(fields) == {"cross"}):
        raise ValueError("specify one RISE=N or FALL=N from time zero. Review windows, CROSS and LAST separately")
    edge, index = next(iter(fields.items()))
    if not re.fullmatch("[1-9][0-9]{0,8}", index):
        raise ValueError(f"expected a positive explicit crossing index, got {index!r}")
    voltage = probe[0].lower() == "v"
    level = scope.nominal(threshold, "V" if voltage else "A")
    if voltage:
        scope.circuit.check_level(probe[2:-1], level)
    if sample:
        return f"when {probe}={_render(threshold, level)} {edge}={index}"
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


def ac_measurement(scope, words, axis):
    """Review names, units, bounds and selectors before emitting a Bode request."""
    if len(words) < 5 or not re.fullmatch(NAME, words[2]):
        raise ValueError("expected a named .meas ac observation")
    if axis.startswith(".ac freq="):
        raise ValueError("specify an AC grid for a band measurement")
    start, stop = (literal(t, "Hz") for t in axis.split()[-2:])

    def probe(expr):
        output = scope.circuit.ac_projection(expr)
        if not output:
            raise ValueError("choose an AC projection such as vm(out), vdb(out) or vp(out)")
        return output

    def bounds(fields):
        a = scope.nominal(fields["from"], "Hz") if "from" in fields else start
        b = scope.nominal(fields["to"], "Hz") if "to" in fields else stop
        if not start <= a < b <= stop or fields.keys() - {"from", "to"}:
            raise ValueError("expected an increasing FROM/TO interval inside the AC grid")
        return "".join(" " + k + "=" + _render(fields[k], v)
                       for k, v in (("from", a), ("to", b)) if k in fields)

    def edge(expr, tail, *, when=False):
        fields = _fields(tail)
        if when:
            expr, _, level = expr.partition("=")
        else:
            level = fields.pop("val", "")
        output = probe(expr)
        if output.startswith(("vp(", "ip(")):
            # ngspice defaults to radians. A nonliteral conversion would
            # change the expression or freeze an editable parameter.
            phase = float(literal(level, "rad"))
            if abs(phase) > math.pi:
                raise ValueError("expected a principal phase threshold in radians")
            threshold = str(math.degrees(phase))
        else:
            unit = "dB" if output.startswith(("vdb(", "idb(")) else "V" if output[0] == "v" else "A"
            threshold = _render(level, scope.nominal(level, unit))
        result = output + ("=" if when else " val=") + threshold
        selectors = fields.keys() & {"rise", "fall", "cross"}
        if len(selectors) == 1:
            key = selectors.pop()
            n = fields.pop(key).lower()
            if n != "last" and not re.fullmatch("[1-9][0-9]{0,8}", n):
                raise ValueError("expected a positive crossing index or LAST")
            result += f" {key}={n}"
        return result + bounds(fields)

    _, _, name, op, expr, *tail = words
    op = op.lower()
    head = f".measure {name} {op} "
    if op == "trig":
        split = [i for i, t in enumerate(tail) if t.lower() == "targ"]
        if len(split) != 1 or split[0] + 1 >= len(tail):
            raise ValueError("expected one TARG and a second probe after TRIG")
        i = split[0]
        return head + edge(expr, tail[:i]) + " targ " + edge(tail[i+1], tail[i+2:])
    if op == "when":
        return head + edge(expr, tail, when=True)
    if op == "find" and len(tail) >= 2 and tail[0].lower() == "when":
        return head + probe(expr) + " when " + edge(tail[1], tail[2:], when=True)
    fields = _fields(tail)
    if op == "find" and set(fields) == {"at"}:
        at = scope.nominal(fields["at"], "Hz")
        if not start <= at <= stop:
            raise ValueError("sample lies outside the AC grid")
        return head + probe(expr) + " at=" + _render(fields["at"], at)
    if op in ("max", "min", "avg", "pp"):
        return head + probe(expr) + bounds(fields)
    raise ValueError("use an AC extremum, AVG, PP, WHEN, FIND AT/WHEN or TRIG/TARG")


def fourier(scope, words, stop):
    # ngspice 47 expects a literal frequency followed by probes. An
    # extra numeric token need not denote a native harmonic count.
    _, token, *expressions = words
    frequency = positive(token, "Hz")
    if not math.isfinite(9*float(frequency)):
        raise ValueError(".four harmonic frequency is outside the numeric range")
    if stop*frequency < 1:
        raise ValueError(".four requires a full period inside the transient")
    if 1/float(frequency)/(64*9) < math.ulp(float(stop)):
        raise ValueError(".four harmonic spacing is too small at the transient stop")
    probes = [scope.circuit.probe(expr) for expr in expressions]
    if len(set(p.lower() for p in probes)) != len(probes):
        raise ValueError("duplicate .four probe")
    return f".four {frequency} " + " ".join(probes)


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
    if op in ("find", "deriv") and len(tail) >= 2 and tail[0].lower() == "when":
        trigger, _, threshold = tail[1].partition("=")
        condition = _crossing(scope, trigger, threshold, _fields(tail[2:]), sample=True)
        return f".measure {name} {op} {scope.circuit.probe(expr)} {condition}"
    fields = _fields(tail)
    if op == "when":
        probe, _, threshold = expr.partition("=")
        return f".measure {name} " + _crossing(scope, probe, threshold, fields)
    elif op in ("find", "deriv") and set(fields) == {"at"}:
        probe = expr
        at = scope.nominal(fields["at"], "s")
        if not 0 <= at <= stop:
            raise ValueError("sample lies outside the transient")
        suffix = ("deriv " if op == "deriv" else "") + "at=" + _render(fields["at"], at)
    elif op in ("max", "min", "integ", "avg", "rms", "pp") and set(fields) <= {"from", "to"}:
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
        raise ValueError("use FIND or DERIV AT/WHEN, MIN, MAX, INTEG, AVG, RMS, PP, WHEN or TRIG/TARG")
    return f".measure {name} {scope.circuit.probe(probe)} {suffix}"
