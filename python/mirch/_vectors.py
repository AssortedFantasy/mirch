"""Real-valued SI parameter vectors shared by both solver interfaces."""

from collections.abc import Mapping
from math import isfinite


def real_vector(x, size):
    if isinstance(x, (str, bytes, Mapping)) or getattr(x, "ndim", 1) != 1:
        raise ValueError(f"Expected a 1-D vector of {size} SI values")
    values = tuple(x)
    if len(values) != size:
        raise ValueError(f"Expected {size} parameters, got {len(values)}")
    if any(isinstance(v, (str, bytes, bool, complex)) or getattr(v, "ndim", 0)
           or getattr(getattr(v, "dtype", None), "kind", "") in ("b", "c") for v in values):
        raise ValueError("Expected real scalar parameters")
    if getattr(x, "requires_grad", False):
        raise ValueError("Use .torch(x) for a tensor that tracks gradients")
    values = tuple(map(float, values))
    if not all(map(isfinite, values)):
        raise ValueError("Expected finite parameters")
    return values
