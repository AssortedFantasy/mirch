"""Check named bindings without flattening the foreign hierarchy."""
from dataclasses import dataclass, field
import re

from .standalone import Circuit, NAME, NODE, literal, positive

_REFERENCE = re.compile(r"\{(" + NAME + r")\}")
# Dynamic variables and function names can win over a same-named parameter.
_RESERVED = set("""
temper time hertz sin asin atan sinh asinh cos acos cosh acosh tan atanh tanh
abs sqr sqrt exp pow pwr ln log log10 floor ceil int max min sgn gauss agauss
unif aunif limit ternary_fcn nint arctan vec var
""".split())


def _checked(token, unit, require_positive):
    return (positive if require_positive else literal)(token, unit)


def _parts(code):
    """Keep original spellings in cards, case-fold only the lookup keys."""
    words = re.sub(r"\s*=\s*", "=", code).split()
    start = next((i for i, token in enumerate(words) if "=" in token), len(words))
    head, args = words[:start], words[start:]
    if head and head[-1].lower() == "params:" and head[0].lower() != ".param":
        if not args:
            raise ValueError("expected named assignments after params:")
        head.pop()
    fields, converted = {}, list(head)
    for token in args:
        key, _, value = token.partition("=")
        name = key.lower()
        if not re.fullmatch(NAME, key) or name in fields or name in _RESERVED:
            raise ValueError(f"expected a distinct non-reserved parameter name, check {key!r}")
        if name == "m" and head and head[0].lower() != ".param":
            raise ValueError("review subcircuit multiplicity m separately")
        fields[name] = value
        if not _REFERENCE.fullmatch(value):
            value = str(literal(value, None))
        converted.append(f"{key}={value}")
    return head, fields, " ".join(converted)


@dataclass
class Call:
    row: object
    pins: list[str]
    target: str
    arguments: dict


@dataclass
class Scope:
    name: str = ""
    ports: list[str] = field(default_factory=list)
    parameters: dict = field(default_factory=dict)
    circuit: Circuit = field(default_factory=Circuit)
    calls: dict = field(default_factory=dict)
    uses: dict = field(default_factory=dict)
    globals_used: set = field(default_factory=set)
    checked: bool = False
    depth: int = 0
    leaves: int = 0

    def __post_init__(self):
        self.formals = set(self.parameters)

    def read(self, row, token, unit, require_positive=False):
        match = _REFERENCE.fullmatch(token)
        if not match:
            return _checked(token, unit, require_positive)
        self.uses[match[1].lower(), unit, require_positive] = row
        return token

    def nominal(self, token, unit, require_positive=False):
        """Validate coupled constraints on the declared top-level values."""
        match = _REFERENCE.fullmatch(token)
        if not match:
            return _checked(token, unit, require_positive)
        if self.name:
            raise ValueError("waveforms inside a subcircuit require literal arguments")
        if match[1].lower() not in self.parameters:
            raise ValueError(f"declare {token} before the waveform or analysis that uses it")
        return self.bind(match[1].lower(), unit, require_positive, self)

    def declare(self, row, code):
        head, fields, card = _parts(code)
        if len(head) != 1 or not fields:
            raise ValueError("use .param name=literal or name={other}")
        for name in fields:
            if name in self.parameters:
                raise ValueError(f"duplicate parameter {name} in this scope")
        self.parameters.update(fields)
        # Validate even unused aliases and reject cycles at their source.
        for name, value in fields.items():
            if _REFERENCE.fullmatch(value):
                self.uses[name, None, False] = row
        row.mark("parameter", "mapped", card)

    def instance(self, row, code):
        head, args, card = _parts(code)
        if len(head) < 3 or any(not re.fullmatch(NAME, s) for s in (head[0], head[-1])):
            raise ValueError("expected Xname nodes... subcircuit [key=value ...]")
        name, *pins, target = head
        if name.lower() in self.calls:
            raise ValueError(f"duplicate instance {name}")
        if any(not re.fullmatch(NODE, p) or p.lower() == "gnd" for p in pins):
            raise ValueError("use simple node names and spell ground as 0")
        self.calls[name.lower()] = Call(row, pins, target, args)
        self.circuit.devices[name.lower()] = card
        row.mark("instance", "mapped", card)

    def bind(self, name, unit, require_positive, root):
        """Collect the constraints on each formal and free global."""
        seen = set()
        while True:
            if name in seen or len(seen) >= 128:
                raise ValueError(f"cyclic or too deeply nested parameter {name}")
            seen.add(name)
            if name not in self.parameters:
                if self is root:
                    raise ValueError(f"undefined parameter {name}. Declare it or pass it explicitly")
                self.globals_used.add(name)
                return root.bind(name, unit, require_positive, root)
            value = self.parameters[name]
            if name in self.formals:
                self.formal_units[name].add((unit, require_positive))
            match = _REFERENCE.fullmatch(value)
            if not match:
                return _checked(value, unit, require_positive)
            name = match[1].lower()

    def connect(self, call, child):
        if len(call.pins) != len(child.ports):
            raise ValueError(f"{call.target} expects {len(child.ports)} pins, got {len(call.pins)}")
        # In ngspice a descendant can pick up its caller's local name.
        # Native free names resolve globally. Do not guess which was intended.
        captured = child.globals_used & self.parameters.keys() if self.name else set()
        if captured:
            raise ValueError(f"{call.target} can capture {min(captured)}. Pass it as an explicit parameter")
        self.globals_used.update(child.globals_used)
        for key, value in call.arguments.items():
            if key not in child.formals:
                raise ValueError(f"{call.target} has no declared argument {key}")
            ref = _REFERENCE.fullmatch(value)
            if ref and ref[1].lower() != key and ref[1].lower() in child.parameters:
                raise ValueError(f"{value} also names a parameter in {call.target}. Rename it to clarify scope")
            for unit, required in child.formal_units[key] or {(None, False)}:
                self.read(call.row, value, unit, required)
        # Carry source extrema through exposed port pairs. Either pin can
        # become ground several calls later, possibly reversing the sign.
        ports = {"0": "0"}
        for port, pin in zip(child.ports, call.pins, strict=True):
            ports[port] = pin.lower()
            if port in child.circuit.nodes:
                self.circuit.nodes.setdefault(pin.lower(), pin)
        if "0" in child.circuit.nodes:
            self.circuit.nodes["0"] = "0"
        for node, drives in child.circuit.contacts.items():
            if node in ports and ports[node] != "0":
                merged = self.circuit.contacts.setdefault(ports[node], {})
                for ref, contacts in drives.items():
                    # A private reference cannot become a parent ground.
                    merged[ports.get(ref)] = contacts
        return ports

    def validate(self, definitions, root, path=()):
        if self.checked:
            return
        self.formal_units = {name: set() for name in self.formals}
        self.leaves = len(self.circuit.devices) - len(self.calls)
        for instance, call in self.calls.items():
            try:
                key = call.target.lower()
                child = definitions.get(key)
                if child is None:
                    raise ValueError(f"undefined .subckt {call.target}. Review its definition and pin order")
                if key in path or len(path) >= 64:
                    raise ValueError(f"recursive or too deeply nested call to {call.target}")
                child.validate(definitions, root, path + (key,))
                self.depth = max(self.depth, child.depth + 1)
                if self.depth > 64:
                    raise ValueError("X nesting exceeds 64 levels")
                self.leaves += child.leaves
                if self.leaves > 4_000_000:
                    raise ValueError("native hierarchy exceeds four million devices")
                ports = self.connect(call, child)
                self.circuit.children[instance] = (child.circuit, ports)
            except ValueError as exc:
                call.row.status, call.row.detail = "blocked", str(exc)
        for row, control in self.circuit.controls:
            if control.lower() not in self.circuit.branches:
                row.status = "blocked"
                row.detail = f"expected an independent voltage source named {control} in this scope"
        for (name, unit, required), row in self.uses.items():
            try:
                self.bind(name, unit, required, root)
            except ValueError as exc:
                row.status, row.detail = "blocked", str(exc)
        self.checked = True


class Hierarchy:
    def __init__(self):
        self.root = self.current = Scope()
        self.definitions = {}

    def classify(self, row, code, command):
        scope = self.current
        if scope.name:
            row.scope = f"subckt {scope.name}"
        if command == ".subckt":
            if scope.name:
                raise ValueError("nested .subckt definitions require manual scope review")
            head, defaults, card = _parts(code)
            if len(head) < 3 or not re.fullmatch(NAME, head[1]):
                raise ValueError("expected .subckt name ports... [params: key=literal ...]")
            _, name, *pins = head
            ports = [p.lower() for p in pins]
            if name.lower() in self.definitions:
                raise ValueError(f"duplicate .subckt {name}")
            if len(ports) != len(set(ports)) or any(
                    p in ("0", "gnd") or not re.fullmatch(NODE, p) for p in ports):
                raise ValueError("use distinct formal ports. Ground 0 is implicit")
            if any(_REFERENCE.fullmatch(v) for v in defaults.values()):
                raise ValueError("use literal header defaults. Pass references on the X line")
            self.current = self.definitions[name.lower()] = Scope(name, ports, defaults)
            row.mark("subcircuit", "mapped", card)
        elif command == ".ends":
            if not scope.name or code.lower().split()[1:] not in ([], [scope.name.lower()]):
                raise ValueError(f"expected .ends {scope.name}" if scope.name else "unmatched .ends")
            self.current = self.root
            if not scope.circuit.devices:
                raise ValueError(f"empty .subckt {scope.name}")
            row.mark("subcircuit", "mapped", f".ends {scope.name}")
        elif command == ".param":
            scope.declare(row, code)
        elif command.startswith("x"):
            scope.instance(row, code)
        elif scope.name and (command.startswith(".") or command.startswith("a")):
            raise ValueError(f"review {command} inside .subckt {scope.name} separately")
        else:
            return False
        return True

    def validate(self):
        self.root.validate(self.definitions, self.root)
        for key, scope in self.definitions.items():
            scope.validate(self.definitions, self.root, (key,))
