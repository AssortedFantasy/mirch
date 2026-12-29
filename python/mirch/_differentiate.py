"""Ordered, unit-checked views of live Mirch sensitivities."""

from contextlib import ExitStack, contextmanager
from math import isfinite
from os import getpid
from pathlib import Path
from typing import Mapping, Sequence

from ._circuit import Circuit


def _vector(x, size):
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


def _literal(value, unit):
    if not unit or unit == "1":
        return repr(value)
    # Prefixes belong in the value, never in the multiplier of a Jacobian
    # column. Verify the canonical unit against the binding after the solve.
    if any(op in unit for op in "*/^"):
        return f"{value!r}[{unit}]"
    return f"{value!r}{unit}"


def _linearize(base, parameters, outputs, x):
    from . import CaseError, ask_many

    for (name, unit), value in zip(parameters, x):
        base = base.edit(name, _literal(value, unit))
    requests = (base.sensitivity(name) for name, _ in parameters)
    values = None
    columns, scopes = [], []
    for ((name, unit), value), answer in zip(zip(parameters, x), ask_many(requests), strict=True):
        if isinstance(answer, CaseError):
            raise answer
        row = answer.row
        if "sweep" in row:
            raise ValueError("Specify a single operating point, AC frequency or transient experiment")
        scope = row["derivative_scope"]
        if unit and scope.get("binding", {}).get("unit") != unit:
            raise ValueError(f"{name} expects its canonical SI binding unit, received {unit}")
        if next(iter(row["parameters"].values())) != value:
            raise ValueError(f"{name} resolved to a different nominal value")
        y = tuple(float(answer.value(probe, u)) for probe, u in outputs)
        if values is not None and values != y:
            raise ValueError(f"Inconsistent measurements while differentiating {name}")
        values = y
        columns.append(tuple(float(answer.derivative(probe, name, u)) for probe, u in outputs))
        method = scope.get("method", scope["parameter"])
        if row.get("numerical_geometry"):
            method += ", numerical geometry"
        if row.get("numerical_delvto"):
            method += ", numerical threshold shift"
        if scope.get("numerical_compact_bias"):
            method += ", numerical compact bias"
        if scope.get("continuous_nfin"):
            method += ", continuous fin count"
        scopes.append(f"{name}: {method}")
    return values, tuple(zip(*columns)), tuple(scopes)


@contextmanager
def _stream(path, parameters, outputs, **options):
    from concurrent.futures import ThreadPoolExecutor
    from . import study

    # JIT callbacks can run on a different thread. Keep creation, edits and
    # teardown of this one frozen study on its own thread throughout.
    with ThreadPoolExecutor(max_workers=1) as owner:
        context = study(path, **options)
        base = owner.submit(context.__enter__).result()
        try:
            yield lambda x: owner.submit(_linearize, base, parameters, outputs, x).result()
        finally:
            owner.submit(context.__exit__, None, None, None).result()


@contextmanager
def _native(path, parameters, outputs, **options):
    from ._native import NativeSession

    with NativeSession(path, parameters, outputs, **options) as session:
        def evaluate(x):
            values, matrix = session.evaluate(x, jacobian=True)
            n = len(parameters)
            rows = tuple(tuple(matrix[i:i+n]) for i in range(0, len(matrix), n))
            return tuple(values), rows, (session.derivative_scope,)
        yield evaluate


class Differentiable:
    """A frozen Mirch experiment with a row per measurement and a column per edit.

    Use as a context manager. Pass an ordered list of parameter names for SPICE,
    or a name-to-SI-unit mapping for checked bindings in .mi. Outputs map
    measurement names to their expected units. Iteration order defines both
    axes. A failed solve or missing requested measurement raises.
    """

    def __init__(self, deck: str | Path | Circuit,
                 parameters: Sequence[str] | Mapping[str, str],
                 outputs: Mapping[str, str], *, experiment: str | None = None,
                 mirch: str | Path | None = None, osdi=None,
                 backend: str = "stream", library: str | Path | None = None):
        if backend not in ("stream", "native"):
            raise ValueError("Choose backend='stream' or backend='native'")
        if backend == "native" and mirch is not None or backend == "stream" and library is not None:
            raise ValueError("Use mirch= with the stream backend or library= with the native backend")
        self._native = backend == "native"
        if isinstance(parameters, (str, bytes)) or not isinstance(parameters, (Sequence, Mapping)):
            raise TypeError("Specify an ordered sequence or mapping of parameters")
        if not isinstance(outputs, Mapping):
            raise TypeError("Specify an ordered mapping of measurements to units")
        self._checked = isinstance(parameters, Mapping)
        names = tuple(parameters)
        if not names or not outputs or any(not isinstance(k, str) or not k for k in (*names, *outputs)):
            raise ValueError("Specify at least one named parameter and measurement")
        keys = names if self._checked else tuple(k.lower() for k in names)
        if len(set(keys)) != len(names):
            raise ValueError("Duplicate parameter")
        units = (*parameters.values(), *outputs.values()) if self._checked else outputs.values()
        if any(not isinstance(u, str) or not u for u in units):
            raise ValueError("Specify a unit for each checked parameter and output")
        self._parameters = tuple(parameters.items()) if self._checked else tuple((k, "") for k in names)
        self._outputs = tuple(outputs.items())
        self._deck = deck
        if self._native:
            self._options = dict(experiment=experiment, library=library, osdi=() if osdi is None else osdi)
        else:
            self._options = dict(experiment=experiment, mirch=mirch, osdi=osdi)
        self._evaluate = None
        self.derivative_scope: tuple[str, ...] = ()

    @property
    def parameters(self) -> tuple[str, ...]:
        return tuple(name for name, _ in self._parameters)

    @property
    def outputs(self) -> tuple[str, ...]:
        return tuple(name for name, _ in self._outputs)

    def __enter__(self):
        if self._evaluate is not None:
            raise RuntimeError("Differentiable session already open")
        with ExitStack() as stack:
            path = self._deck
            if isinstance(path, Circuit):
                path = stack.enter_context(path.materialize())
            if str(path).endswith(".mi") != self._checked:
                raise ValueError("Pass parameter units for .mi bindings and a list of names for SPICE")
            if self._native:
                params = dict(self._parameters) if self._checked else self.parameters
                session = _native(path, params, dict(self._outputs), **self._options)
            else:
                session = _stream(path, self._parameters, self._outputs, **self._options)
            self._evaluate = stack.enter_context(session)
            self._stack = stack.pop_all()
            self._pid = getpid()
            self.derivative_scope = ()
        return self

    def __exit__(self, *exc):
        self._evaluate = None
        self._stack.__exit__(*exc)

    def __call__(self, x) -> tuple[tuple[float, ...], tuple[tuple[float, ...], ...]]:
        """Return (measurements, Jacobian) at this SI vector."""
        if self._evaluate is None or self._pid != getpid():
            raise RuntimeError("Use an open Differentiable session in the original process")
        self.derivative_scope = ()
        # libmirch checks the size and finiteness of borrowed double buffers.
        if self._native:
            try:
                view = memoryview(x)
            except TypeError:
                view = None
            if view is None or view.format != "d" or view.ndim != 1:
                x = _vector(x, len(self._parameters))
        else:
            x = _vector(x, len(self._parameters))
        values, jacobian, self.derivative_scope = self._evaluate(x)
        return values, jacobian

    def value_and_grad(self, x) -> tuple[float, tuple[float, ...]]:
        """Return a scalar and its gradient, e.g. for scipy.optimize with jac=True."""
        if len(self._outputs) != 1:
            raise ValueError("value_and_grad needs one measurement")
        (value,), (gradient,) = self(x)
        return value, gradient

    def torch(self, x):
        """Return a vector with a first-order PyTorch pullback for a CPU float64 vector."""
        import torch

        if (not isinstance(x, torch.Tensor) or x.ndim != 1 or x.dtype != torch.float64
                or x.device.type != "cpu" or x.layout != torch.strided):
            raise ValueError("Expected a dense 1-D CPU tensor of dtype torch.float64")

        class Solve(torch.autograd.Function):
            @staticmethod
            def forward(ctx, vector):
                values, jacobian = self(vector.detach().tolist())
                # Saving the input also checks its PyTorch version counter.
                # An in-place change would apply a slope at the wrong point.
                ctx.save_for_backward(vector, vector.new_tensor(jacobian))
                return vector.new_tensor(values)

            @staticmethod
            def backward(ctx, cotangent):
                # A detached pullback can otherwise make functional.hessian
                # silently return a matrix of zeros for a curved response.
                if torch.is_grad_enabled():
                    raise RuntimeError("Mirch supports only first-order PyTorch pullbacks")
                _, jacobian = ctx.saved_tensors
                return cotangent @ jacobian

        return Solve.apply(x)

    def jax(self, x):
        """Use a host callback and a first-order custom VJP on a float64 JAX vector."""
        import jax
        import numpy as np
        from jax.experimental import io_callback

        n, m = len(self._parameters), len(self._outputs)
        if getattr(x, "shape", None) != (n,) or x.dtype != np.float64:
            raise ValueError(f"Expected a float64 JAX vector of length {n}. Enable jax_enable_x64")
        shapes = (jax.ShapeDtypeStruct((m,), np.float64), jax.ShapeDtypeStruct((m, n), np.float64))
        session = self._evaluate

        def host(vector):
            if self._evaluate is not session:
                raise RuntimeError("Create the compiled function inside the current session")
            y, jac = self(np.asarray(vector))
            return np.asarray(y), np.asarray(jac)

        def forward(vector):
            # Stateful I/O permits errors and prevents the compiler from
            # discarding a solve. Keep the input tangent visible so a Hessian
            # request fails instead of treating the Jacobian as constant.
            return io_callback(host, shapes, vector)

        @jax.custom_vjp
        def solve(vector):
            return forward(vector)[0]

        solve.defvjp(forward, lambda jac, cotangent: (cotangent @ jac,))
        return solve(x)
