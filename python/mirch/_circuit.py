"""Build an inspectable native deck or use an existing circuit in place."""

from __future__ import annotations

from contextlib import contextmanager
import math
from numbers import Integral, Real
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import TYPE_CHECKING, Iterable, Iterator

if TYPE_CHECKING:
    from . import Design

Node = str | int
Value = str | float


def _text(text: str) -> str:
    if not isinstance(text, str) or not text.strip() or any(c in text for c in "\r\n\0"):
        raise ValueError("Expected nonempty, single-line SPICE text")
    return text


def _name(name: str) -> str:
    if any(c.isspace() or c in "(),=;{}'\"" for c in _text(name)) or name.startswith(("$", "//")):
        raise ValueError(f"Expected a single SPICE name, got {name!r}")
    return name


def _node(node: Node) -> str:
    if isinstance(node, Integral) and not isinstance(node, bool):
        return str(int(node))
    if isinstance(node, str):
        return _name(node)
    raise ValueError("Expected a node name or integer node number")


def _pins(pins: Iterable[Node]) -> str:
    if isinstance(pins, (str, bytes, bytearray)):
        raise ValueError("Supply a sequence of pins")
    return " ".join(map(_node, pins))


def _value(value: Value) -> str:
    if isinstance(value, str):
        return _text(value)
    if isinstance(value, bool) or not isinstance(value, Real) or not math.isfinite(value):
        raise ValueError("Expected a finite number or a native SPICE expression")
    return str(int(value)) if isinstance(value, Integral) else repr(float(value))


def _fields(options: dict[str, Value]) -> str:
    return "".join(f" {_name(key)}={_value(value)}" for key, value in options.items())


class Circuit:
    """Append native SPICE cards in order. Each builder method returns self.

    Use full instance names (R1, Mtail, ...), node names or numbers, SI
    numbers or native strings such as "1k", "{width}" or "pulse(...)". A
    circuit opened with from_file retains its source and relative includes.
    Use study() and Design.edit() to vary either kind of circuit.
    """

    def __init__(self) -> None:
        self._cards: list[str] = []
        self._path: Path | None = None

    @classmethod
    def from_file(cls, path: str | Path) -> Circuit:
        """Refer to an existing native or checked .mi file. Read it at study time."""
        circuit = cls()
        circuit._path = Path(path).absolute()
        return circuit

    def _add(self, card: str) -> Circuit:
        if self._path is not None:
            raise ValueError("Use Design.edit() for an existing file or start a new Circuit()")
        self._cards.append(card)
        return self

    def include(self, path: str | Path, *, section: str | None = None) -> Circuit:
        """Anchor the path now, so temporary decks find the same library."""
        filename = _text(str(Path(path).absolute()))
        if '"' in filename:
            raise ValueError("SPICE include paths cannot contain a double quote")
        if section is not None:
            return self._add(f'.lib "{filename}" {_name(section)}')
        return self._add(f'.include "{filename}"')

    def param(self, name: str, value: Value) -> Circuit:
        """Declare a design variable. Refer to it with a braced expression."""
        return self._add(f".param {_name(name)}={_value(value)}")

    def temperature(self, celsius: Value) -> Circuit:
        """Set ambient temperature in degrees Celsius."""
        return self._add(f".temp {_value(celsius)}")

    def model(self, name: str, kind: str, **parameters: Value) -> Circuit:
        fields = f" ({_fields(parameters).lstrip()})" if parameters else ""
        return self._add(f".model {_name(name)} {_name(kind)}{fields}")

    def _device(self, prefix: str, name: str, pins: Iterable[Node], tail: str) -> Circuit:
        if not _name(name).upper().startswith(prefix):
            raise ValueError(f"Expected an instance name starting with {prefix}, got {name!r}")
        return self._add(f"{name} {_pins(pins)} {tail}")

    def voltage(self, name: str, p: Node, n: Node, value: Value = 0, *,
                ac: Value | None = None) -> Circuit:
        """Set a voltage or source waveform, with optional AC drive amplitude."""
        return self._device("V", name, (p, n), _value(value) + (f" ac {_value(ac)}" if ac is not None else ""))

    def current(self, name: str, p: Node, n: Node, value: Value = 0, *,
                ac: Value | None = None) -> Circuit:
        """Positive current flows from p to n."""
        return self._device("I", name, (p, n), _value(value) + (f" ac {_value(ac)}" if ac is not None else ""))

    def resistor(self, name: str, p: Node, n: Node, resistance: Value, **options: Value) -> Circuit:
        return self._device("R", name, (p, n), _value(resistance) + _fields(options))

    def capacitor(self, name: str, p: Node, n: Node, capacitance: Value, **options: Value) -> Circuit:
        return self._device("C", name, (p, n), _value(capacitance) + _fields(options))

    def inductor(self, name: str, p: Node, n: Node, inductance: Value, **options: Value) -> Circuit:
        return self._device("L", name, (p, n), _value(inductance) + _fields(options))

    def diode(self, name: str, anode: Node, cathode: Node, model: str, **options: Value) -> Circuit:
        return self._device("D", name, (anode, cathode), _name(model) + _fields(options))

    def mosfet(self, name: str, drain: Node, gate: Node, source: Node, bulk: Node, model: str,
               **options: Value) -> Circuit:
        return self._device("M", name, (drain, gate, source, bulk), _name(model) + _fields(options))

    def bjt(self, name: str, collector: Node, base: Node, emitter: Node, model: str,
            **options: Value) -> Circuit:
        return self._device("Q", name, (collector, base, emitter), _name(model) + _fields(options))

    def as_subcircuit(self, name: str, pins: Iterable[Node], **defaults: Value) -> str:
        """Export the present cards as one reusable native .subckt definition."""
        if self._path is not None:
            raise ValueError("Use include() for subcircuits defined in an existing file")
        header = f".subckt {_name(name)} {_pins(pins)}{_fields(defaults)}"
        return "\n".join((header, *self._cards, f".ends {name}", ""))

    def subcircuit(self, definition: str) -> Circuit:
        """Append a complete native .subckt block, e.g. a generated channel."""
        if not isinstance(definition, str) or "\0" in definition:
            raise ValueError("Expected a SPICE subcircuit definition")
        lines = [line.strip() for line in definition.splitlines()
                 if line.strip() and not line.lstrip().startswith("*")]
        if (not lines or lines[0].split()[0].lower() != ".subckt"
                or lines[-1].split()[0].lower() != ".ends"):
            raise ValueError("Expected a complete .subckt through .ends block")
        return self._add(definition.rstrip())

    def instance(self, name: str, pins: Iterable[Node], subcircuit: str, **parameters: Value) -> Circuit:
        """Connect a subcircuit in its declaration's pin order."""
        return self._device("X", name, pins, _name(subcircuit) + _fields(parameters))

    def behavioral(self, name: str, p: Node, n: Node, *,
                   voltage: str | None = None, current: str | None = None) -> Circuit:
        """Impose one expression, e.g. voltage="2*v(in)"."""
        if (voltage is None) == (current is None):
            raise ValueError("Supply one voltage or current expression")
        if voltage is not None:
            return self._device("B", name, (p, n), f"V={{{_text(voltage)}}}")
        assert current is not None
        return self._device("B", name, (p, n), f"I={{{_text(current)}}}")

    def op(self) -> Circuit:
        return self._add(".op")

    def ac(self, freq: Value) -> Circuit:
        """Specify one frequency in Hz. Use Design.ac() to sweep a grid."""
        return self._add(f".ac freq={_value(freq)}")

    def tran(self, to: Value, **options: Value) -> Circuit:
        """Set the stop time in seconds and native integration options."""
        return self._add(f".tran to={_value(to)}{_fields(options)}")

    def measure(self, name: str, expression: str) -> Circuit:
        return self._add(f".measure {_name(name)} {_text(expression)}")

    def netlist(self) -> str:
        """Return the source a solver will read. Includes remain separate."""
        if self._path is not None:
            return self._path.read_text(encoding="utf-8")
        return "\n".join((*self._cards, ".end", ""))

    def write(self, path: str | Path) -> Path:
        """Export a newly built native deck, refusing to overwrite an existing file."""
        if self._path is not None:
            raise ValueError("Copying an existing deck can change relative includes. Use materialize()")
        path = Path(path)
        if path.suffix.lower() == ".mi":
            raise ValueError("Use a native deck extension such as .cir for a generated circuit")
        with path.open("x", encoding="utf-8") as output:
            output.write(self.netlist())
        return path

    @contextmanager
    def materialize(self) -> Iterator[Path]:
        """Yield the original file or a temporary snapshot of the generated cards."""
        if self._path is not None:
            yield self._path
        else:
            with TemporaryDirectory(prefix="mirch-circuit-") as directory:
                yield self.write(Path(directory) / "circuit.cir")

    @contextmanager
    def study(self, **options) -> Iterator[Design]:
        """Open a frozen study with the same keyword options as mirch.study."""
        from . import study
        with self.materialize() as path, study(path, **options) as design:
            yield design
