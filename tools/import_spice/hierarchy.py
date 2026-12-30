"""Check named bindings without flattening the foreign hierarchy."""
from dataclasses import dataclass, field
import re

from . import models
from .standalone import Circuit
from .values import Formula, IDENTIFIER, NAME, NODE, NUMBER, REFERENCE, compact, literal, native_value, positive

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
    normalized = re.sub(r"\s*=\s*", "=", code)
    if normalized.split()[0].lower() == ".param":
        # A distinct name followed by '=' starts the next assignment.
        # Keep unexpected tokens attached to the bad value for diagnostics.
        words = re.split(r"\s+(?=" + NAME + r"=)", normalized)
    else:
        words = normalized.split()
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
        if head and head[0].lower() == ".param" and not NUMBER.fullmatch(value) and not value.startswith("{"):
            if len(value.split()) != 1:
                raise ValueError("put braces around .param arithmetic containing spaces")
            value = compact("{" + value + "}")
        fields[name] = value
        converted.append(f"{key}={native_value(value)}")
    return head, fields, " ".join(converted)


@dataclass
class Call:
    row: object
    pins: list[str]
    target: str
    arguments: dict


@dataclass(eq=False)
class Scope:
    name: str = ""
    ports: list[str] = field(default_factory=list)
    parameters: dict = field(default_factory=dict)
    parent: "Scope | None" = field(default=None, repr=False)
    declaration: str = ""
    definitions: dict = field(default_factory=dict)
    models: dict = field(default_factory=dict)
    model_limits: list = field(default_factory=list)
    free_models: set = field(default_factory=set)
    circuit: Circuit = field(default_factory=Circuit)
    calls: dict = field(default_factory=dict)
    uses: dict = field(default_factory=dict)
    globals_used: set = field(default_factory=set)
    global_nodes: set = field(default_factory=set)
    checked: bool = False
    depth: int = 0
    leaves: int = 0

    def __post_init__(self):
        self.formals = set(self.parameters)
        self.nesting = 0 if self.parent is None else self.parent.nesting + 1
        self.resolved = {}

    def read(self, row, token, unit, require_positive=False):
        if not token.startswith("{"):
            return _checked(token, unit, require_positive)
        self.uses[token, unit, require_positive] = row
        return native_value(token)

    def nominal(self, token, unit, require_positive=False):
        """Validate coupled constraints on the declared top-level values."""
        if self.name and token.startswith("{"):
            raise ValueError("waveforms inside a subcircuit require literal arguments")
        return self.number(token, unit, require_positive, self, ())

    def number(self, token, unit, required, root, path):
        if not token.startswith("{"):
            return _checked(token, unit, required)
        ref = REFERENCE.fullmatch(token)
        if ref:
            return self.bind(ref[1].lower(), unit, required, root, path)
        formula = Formula(token)
        value = formula.value(lambda key: self.bind(key, None, False, root, path))
        if required and value <= 0:
            raise ValueError(f"expected positive {unit} from {token}")
        return value

    def declare(self, row, code):
        head, fields, card = _parts(code)
        if len(head) != 1 or head[0].lower() != ".param" or not fields:
            raise ValueError("use .param name=literal or name={expression}")
        for name in fields:
            if name in self.parameters:
                raise ValueError(f"duplicate parameter {name} in this scope")
        self.parameters.update(fields)
        # Validate even unused aliases and reject cycles at their source.
        for name, value in fields.items():
            if value.startswith("{"):
                self.uses["{" + name + "}", None, False] = row
        row.mark("parameter", "mapped", card)

    def valid_pin(self, pin):
        return re.fullmatch(NODE, pin) and (pin.lower() != "gnd" or "gnd" in self.ports)

    def instance(self, row, code):
        head, args, card = _parts(code)
        if len(head) < 2 or any(not re.fullmatch(IDENTIFIER, s) for s in (head[0], head[-1])):
            raise ValueError("expected Xname [nodes...] subcircuit [key=value ...]")
        name, *pins, target = head
        if name.lower() in self.calls:
            raise ValueError(f"duplicate instance {name}")
        if any(not self.valid_pin(p) for p in pins):
            raise ValueError("use simple node names and spell ground as 0")
        self.calls[name.lower()] = Call(row, pins, target, args)
        self.circuit.devices[name.lower()] = card
        row.mark("instance", "mapped", card)

    def bind(self, name, unit, required, root, path):
        """Cache expression dependencies and collect constraints on formals."""
        if name not in self.parameters:
            if self is root:
                raise ValueError(f"undefined parameter {name}. Declare it before use or pass it explicitly")
            self.globals_used.add(name)
            # A global fallback shares the caller's nesting budget. Resetting
            # it here can exhaust Python's stack on two individually legal chains.
            return root.bind(name, unit, required, root, path)
        binding = (self.name, name)
        if binding in path or len(path) >= 128:
            raise ValueError(f"cyclic or too deeply nested parameter {name}")
        if name in self.formals:
            self.formal_units[name].add((unit, required))
        key = (name, unit, required)
        if key not in self.resolved:
            self.resolved[key] = self.number(self.parameters[name], unit, required, root, path + (binding,))
        return self.resolved[key]

    def connect(self, call, child):
        if len(call.pins) != len(child.ports):
            raise ValueError(f"{call.target} expects {len(child.ports)} pins, got {len(call.pins)}")
        # In ngspice a descendant can pick up its caller's local name.
        # Native free names resolve globally. Do not guess which was intended.
        captured = child.globals_used & self.parameters.keys() if self.name else set()
        if captured:
            raise ValueError(f"{call.target} can capture {min(captured)}. Pass it as an explicit parameter")
        self.globals_used.update(child.globals_used)
        for key, owner in child.free_models:
            if owner is self:
                continue
            if key in self.models:
                raise ValueError(f"{call.target} can capture local model {key}. Rename the local card")
            self.free_models.add((key, owner))
        for key, value in call.arguments.items():
            if key not in child.formals:
                raise ValueError(f"{call.target} has no declared argument {key}")
            if value.startswith("{"):
                names = Formula(value).names
                if REFERENCE.fullmatch(value):
                    names.discard(key)
                ambiguous = names & child.parameters.keys()
                if ambiguous:
                    raise ValueError(f"{min(ambiguous)} also names a parameter in {call.target}. Rename it to clarify scope")
            for unit, required in child.formal_units[key] or {(None, False)}:
                self.read(call.row, value, unit, required)
        # Carry source extrema through exposed port pairs. Either pin can
        # become ground several calls later, possibly reversing the sign.
        ports = {"0": "0"}
        for node, spelling in child.shared.items():
            ports[node] = node
            self.circuit.nodes.setdefault(node, spelling)
        for port, pin in zip(child.ports, call.pins, strict=True):
            actual = pin.lower()
            # ngspice redirects a global formal to the shared rail. Native
            # explicit pins win. An intermediate formal may still resolve
            # to that rail, so pass this constraint up to every caller.
            rail = child.required_rails.get(port)
            if rail and actual != rail:
                if actual not in self.ports or self.required_rails.setdefault(actual, rail) != rail:
                    if rail == "0":
                        raise ValueError(f"{call.target} needs {port} on ground 0, got {pin}. "
                                         "ngspice treats gnd as ground. Rename the gnd formal and "
                                         "its uses for a local reference")
                    raise ValueError(f"{call.target} needs {port} on global {rail}, got {pin}. "
                                     "Pass the shared rail or rename the global formal and its uses")
            ports[port] = actual
            if port in child.circuit.nodes:
                self.circuit.nodes.setdefault(actual, pin)
        for node, drives in child.circuit.contacts.items():
            if node in ports and ports[node] != "0":
                merged = self.circuit.contacts.setdefault(ports[node], {})
                for ref, contacts in drives.items():
                    # A private reference cannot become a parent ground.
                    merged[ports.get(ref)] = contacts
        return ports

    def validate(self, root, path=()):
        if self.checked:
            return
        self.formal_units = {name: set() for name in self.formals}
        self.required_rails = {p: p for p in self.ports if p in root.global_nodes}
        # ngspice rewrites GND to 0 even in a .subckt header. Keep the
        # native formal only when every enclosing call wires it to 0.
        if "gnd" in self.ports:
            self.required_rails["gnd"] = "0"
        self.leaves = len(self.circuit.devices) - len(self.calls)
        for instance, call in self.calls.items():
            try:
                key = call.target.lower()
                owner = self
                while owner and key not in owner.definitions:
                    owner = owner.parent
                child = owner.definitions[key] if owner else None
                if child is None:
                    raise ValueError(f"undefined .subckt {call.target}. Review its definition and pin order")
                if child in path or len(path) >= 64:
                    raise ValueError(f"recursive or too deeply nested call to {call.target}")
                child.validate(root, path + (child,))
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
        models.validate(self, root)
        for row, control in self.circuit.controls:
            if control.lower() not in self.circuit.branches:
                row.status = "blocked"
                row.detail = f"expected an independent voltage source named {control} in this scope"
        for pair, (row, coefficient) in self.circuit.couplings.items():
            try:
                for name in pair:
                    if name not in self.circuit.branches:
                        raise ValueError(f"expected a linear inductor named {name} in this scope")
                if not -1 <= self.number(coefficient, "", False, root, ()) <= 1:
                    raise ValueError("expected a signed coupling coefficient in [-1, 1]")
            except ValueError as exc:
                row.status, row.detail = "blocked", str(exc)
        for (token, unit, required), row in self.uses.items():
            try:
                self.number(token, unit, required, root, ())
            except ValueError as exc:
                row.status, row.detail = "blocked", str(exc)
        # Only expose rails that actually occur in instantiated devices.
        self.shared = {node: name for node, name in self.circuit.nodes.items()
                       if node == "0" or node in root.global_nodes}
        self.checked = True


class Hierarchy:
    def __init__(self):
        self.root = self.current = Scope()
        self.scopes = []

    def classify(self, row, code, command):
        scope = self.current
        if command == ".global" and scope is self.root:
            names = code.lower().split()[1:]
            if not names or any(n == "gnd" or not re.fullmatch(NODE, n) for n in names):
                raise ValueError("expected .global with simple node names. Spell ground as 0")
            scope.global_nodes.update(names)
            row.mark("global", "mapped", code)
        elif command == ".subckt":
            if scope.nesting >= 64:
                raise ValueError(".subckt nesting exceeds 64 levels")
            head, defaults, card = _parts(code)
            if len(head) < 2 or not re.fullmatch(IDENTIFIER, head[1]):
                raise ValueError("expected .subckt name [ports...] [params: key=literal ...]")
            _, name, *pins = head
            ports = [p.lower() for p in pins]
            if name.lower() in scope.definitions:
                raise ValueError(f"duplicate .subckt {name}")
            if len(ports) != len(set(ports)) or any(
                    p == "0" or not re.fullmatch(NODE, p) for p in ports):
                raise ValueError("use distinct formal ports. Ground 0 is implicit")
            if any(v.startswith("{") for v in defaults.values()):
                raise ValueError("use literal header defaults. Pass references on the X line")
            self.current = scope.definitions[name.lower()] = Scope(name, ports, defaults, scope, row.location())
            self.scopes.append(self.current)
            row.mark("subcircuit", "mapped", card)
        elif command == ".ends":
            if not scope.name or code.lower().split()[1:] not in ([], [scope.name.lower()]):
                raise ValueError(f"expected .ends {scope.name}" if scope.name else "unmatched .ends")
            self.current = scope.parent
            if not scope.circuit.devices:
                raise ValueError(f"no translatable devices in .subckt {scope.name}")
            row.mark("subcircuit", "mapped", f".ends {scope.name}")
        elif command == ".param":
            scope.declare(row, code)
        elif command.startswith("x"):
            scope.instance(row, code)
        elif command == ".model":
            return False
        elif scope.name and (command.startswith(".") or command.startswith("a")):
            raise ValueError(f"review {command} inside .subckt {scope.name} separately")
        else:
            return False
        return True

    def validate(self):
        self.root.validate(self.root)
        # Capture reachability before checking the rest. An unused wrapper
        # can itself call another unused definition, in either source order.
        unused = [scope for scope in self.scopes if not scope.checked]
        warnings = []
        for scope in unused:
            scope.validate(self.root, (scope,))
            if scope.required_rails:
                bindings = [f"{port} to ground 0 (gnd)" if rail == "0" else f"{port} to global {rail}"
                            for port, rail in scope.required_rails.items()]
                warnings.append(f"Line {scope.declaration} .subckt {scope.name} has no active instance. "
                                f"To match ngspice, connect {', '.join(bindings)} in every call.")
        return warnings
