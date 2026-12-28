"""Sample a labeled bit pattern at one or more receiver clock phases."""

from dataclasses import dataclass
from decimal import Decimal
from hashlib import sha256
from math import isfinite
from typing import Iterable

from . import Answer


@dataclass(frozen=True)
class Opening:
    """Voltages in bit order. Limiting indices are zero-based, earliest on ties."""

    first: float
    samples: tuple[float, ...]
    lowest_one: int
    highest_zero: int

    @property
    def height(self) -> float:
        return self.samples[self.lowest_one] - self.samples[self.highest_zero]


class Eye:
    """Pass **eye.probes to Design.ask, then eye.read(answer).

    Supply a voltage expression (v(rx) in a deck or step.v(rx) in .mi),
    a binary string, the bit period and the absolute sampling time of bit
    zero at each phase. All times are in seconds. No phase alignment,
    inversion, threshold decisions or dropped bits are implicit.
    """

    def __init__(self, probe: str, bits: str, *, ui: float, first: Iterable[float]):
        if not isinstance(bits, str) or set(bits) != {"0", "1"}:
            raise ValueError("Expected a binary pattern with both zeros and ones")
        phases = tuple(first)
        if (not phases or any(isinstance(t, bool) or not isinstance(t, (int, float))
                              or not isfinite(t) or t < 0 for t in (*phases, ui))
                or ui == 0):
            raise ValueError("Expected a positive bit period and nonnegative first samples")
        self._bits = bits
        self._phases = phases
        # Bind names to the grid, so an answer for another clock cannot
        # silently be read as this one. Keep decimal knots such as .1+.2
        # from drifting to the other side of a source discontinuity.
        key = repr((probe, bits, ui, phases)).encode()
        self._prefix = "eye" + sha256(key).hexdigest()[:16]
        self._probes = {}
        period = Decimal(str(ui))
        for p, start in enumerate(phases):
            origin = Decimal(str(start))
            previous = -1.
            for i in range(len(bits)):
                t = float(origin + i*period)
                if not isfinite(t) or t <= previous:
                    raise ValueError(f"Unresolvable strobe time at bit {i}")
                previous = t
                self._probes[self._name(p, i)] = (
                    f"at({probe}, {t}s)" if ".v(" in probe else f"{probe} at={t}")

    def _name(self, phase, bit):
        return f"{self._prefix}_{phase}_{bit}"

    @property
    def probes(self) -> dict[str, str]:
        return self._probes.copy()

    def read(self, answer: Answer) -> tuple[Opening, ...]:
        """Return every requested phase, including negative openings."""
        rows = []
        for p, start in enumerate(self._phases):
            v = tuple(answer.value(self._name(p, i), "V") for i in range(len(self._bits)))
            one = min((i for i,b in enumerate(self._bits) if b == "1"), key=v.__getitem__)
            zero = max((i for i,b in enumerate(self._bits) if b == "0"), key=v.__getitem__)
            if not isfinite(v[one] - v[zero]):
                raise ValueError("Nonfinite eye height")
            rows.append(Opening(start, v, one, zero))
        return tuple(rows)
