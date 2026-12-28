"""Bind a reviewed declarative source sweep. No file or simulator access."""
from dataclasses import dataclass
from hashlib import sha256
import re

from . import Plan, _code, plan
from .grids import dc, frequency
from .values import NAME


@dataclass
class Sweep:
    source_sha256: str
    inventory: Plan
    external: dict[int, str]
    native: str
    parameter: str
    unit: str
    points: tuple[float, ...]

    def edits(self):
        """One native override per point, in original grid order."""
        return [f"{self.parameter}={p:.17g}" for p in self.points]


def review_sweep(source: bytes, *, expected_sha256: str, external: dict[int, str],
                 max_points: int = 100_000) -> Sweep:
    """Return a new host experiment. The source plan and all controls stay inert.

    Require a caller's decision for every output and each complete control
    block (keyed by opening line). All device and model cards must translate.
    """
    digest = sha256(source).hexdigest()
    if digest != expected_sha256:
        raise ValueError(f"source changed, review again (SHA-256 {digest})")
    original = plan(source.decode("utf-8"))
    if original.issues:
        raise ValueError(original.issues[0])
    if len(original.jobs) != 1 or original.jobs[0].analysis not in ("ac", "dc"):
        raise ValueError("expected exactly one standalone .ac or .dc sweep")
    if type(max_points) is not int or max_points <= 0:
        raise ValueError("expected a positive grid limit")
    required = set()
    inside = False
    cards = []
    for row in original.statements:
        code = _code(row)
        if row.scope == "control":
            first = code.lower().split()[:1]
            if first in ([".control"], [".endc"]):
                expected = ".endc" if inside else ".control"
                if code.lower() != expected or row.line != row.end_line:
                    raise ValueError(f"line {row.line} expected a plain {expected} delimiter")
                if not inside:
                    required.add(row.line)
                inside = not inside
        elif row.kind == "output":
            required.add(row.line)
        elif row.kind == "analysis":
            grid = code.lower().split()
        elif row.kind in ("model", "device", "subcircuit", "instance", "parameter") and row.status == "mapped":
            cards.append(code)
        elif row.kind not in ("comment", "end"):
            raise ValueError(f"line {row.line} {row.detail}")
    if inside:
        raise ValueError("unclosed .control block")
    if required != external.keys() or any(not isinstance(s, str) or not s.strip() for s in external.values()):
        raise ValueError(f"provide one host decision for exactly these lines: {sorted(required)}")
    if len(grid) != 5:
        raise ValueError("expected one explicit AC grid or one DC source sweep")
    if grid[0] == ".ac":
        points = frequency(*grid[1:], max_points)
        parameter, unit = "import_hz", "Hz"
        declared = {name.lower() for card in cards for name in re.findall(r"(" + NAME + r")\s*=", card)}
        while parameter in declared:
            parameter += "_"
        analysis = f".ac lin 1 {points[0]} {points[0]}"
    else:
        unit, points = dc(original.statements, *grid[1:], max_points)
        parameter = grid[1] + ".dc"
        analysis = ".op"

    # Revalidate the standalone circuit, including model expansion and
    # generated node probes. Include no control or original output text.
    reduced = plan("\n".join(["Host sweep", *cards, analysis, ".end"]))
    native = reduced.native()
    if unit == "Hz":
        ac = next(r.detail for r in reduced.statements if r.kind == "analysis")
        native = f".param {parameter}={points[0]}\n" + native.replace(ac, f".ac freq={{{parameter}}}")
    return Sweep(digest, original, dict(external), native, parameter, unit, points)
