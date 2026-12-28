"""Propagate local parameter variation through one Mirch sensitivity row."""

from dataclasses import dataclass
from math import fsum, hypot, isfinite
from typing import Mapping

from . import Answer, CaseError


@dataclass(frozen=True)
class Projection:
    """Linearized spread at the nominal solution. All quantities are in SI.

    effects maps each independent source to its signed one-sigma effect.
    direction gives physical *increments* maximizing the linear increase
    on the unit sphere of standardized sources, or None for a flat response.
    """

    value: float
    unit: str
    effects: dict[str, float]
    sigma: float
    direction: dict[str, float] | None

    @property
    def variance(self) -> float:
        return _product(self.sigma, self.sigma, "variance")


def _number(x, name):
    if type(x) not in (int, float) or not isfinite(x):
        raise ValueError(f"Expected finite {name}, received {x!r}")
    return float(x)


def _product(a, b, name):
    result = a*b
    if not isfinite(result) or (not result and a and b):
        raise ValueError(f"Unrepresentable {name}")
    return result


def project(row: dict, metric: str, unit: str, *,
            sigma: Mapping[str, float] | None = None,
            shared: Mapping[str, Mapping[str, float]] | None = None) -> Projection:
    """Project a 'sensitivity --json' result onto a parameter spread.

    sigma specifies independent absolute standard deviations per parameter.
    shared maps each additional independent source to the signed change in
    each affected parameter for a +1 standard deviation draw. Unlisted
    parameters stay fixed. Use exact derivative names and SI inputs.

    The same local slopes apply to all source distributions with this
    covariance. Re-solve finite perturbations before trusting the estimate.
    """
    if row["solve"] != "ok":
        raise CaseError(row)
    value = _number(Answer(row).value(metric, unit), metric)
    slopes = row["results"][metric].get("derivatives")
    if slopes is None:
        raise ValueError(f"{metric} needs a sensitivity result with derivatives")
    sources = {}
    if sigma is not None:
        for name, sd in sigma.items():
            if _number(sd, name) < 0:
                raise ValueError(f"Negative standard deviation for {name}")
            sources[name] = {name: sd}
    if shared is not None:
        for name, changes in shared.items():
            if name in sources or not changes:
                raise ValueError(f"Duplicate or empty source {name}")
            sources[name] = changes
    if not sources:
        raise ValueError("Specify at least one independent or shared source")

    # Columns of B are physical shifts per independent standardized draw.
    # A source can affect several devices, and a device several sources.
    # Sum *signed* contributions before taking the norm of B^T gradient.
    effects = {}
    fields = {}
    for name, changes in sources.items():
        terms = []
        for field, change in changes.items():
            if field not in slopes or field not in row["parameters"]:
                raise ValueError(f"{metric} has no derivative for {field}")
            slope = _number(slopes[field], f"derivative of {metric} for {field}")
            shift = _number(change, field)
            fields.setdefault(field, []).append((name, shift))
            terms.append(_product(slope, shift, f"effect of {field}"))
        effects[name] = fsum(terms)
    spread = _number(hypot(*effects.values()), f"spread of {metric}")
    # Cauchy-Schwarz gives the extremal source vector. Map it back
    # through B to obtain one concrete circuit edit for a fresh solve.
    direction = None
    if spread:
        direction = {field: fsum(shift * (effects[name] / spread) for name, shift in entries)
                     for field, entries in fields.items()}
    return Projection(value, unit, effects, spread, direction)
