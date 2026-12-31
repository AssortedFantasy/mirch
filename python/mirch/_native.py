"""Optional in-process Mirch client. Load only libraries and modules you trust."""

from array import array
from collections.abc import Mapping
import ctypes as ct
import os
from pathlib import Path
import sys
import threading
import weakref

from ._circuit import Circuit
from ._vectors import real_vector


class NativeError(RuntimeError):
    def __init__(self, code, message):
        super().__init__(f"{code} {message}")
        self.code = code
        self.message = message


def _library(path):
    if path is None:
        suffix = {"darwin": "dylib", "win32": "dll"}.get(sys.platform, "so")
        package = Path(__file__).resolve().parent
        name = f"libmirch.{suffix}"
        path = package / "_runtime/lib" / name
        if not path.is_file() and package.parent.name == "python":
            root = package.parents[1]
            path = root / "out" / name
            if not path.is_file():
                path = root / "lib" / name
    try:
        lib = ct.CDLL(str(Path(path).resolve()))
    except OSError as e:
        raise NativeError("E_LIBRARY", f"{e}. Build with 'make shared' or pass library=PATH.") from e

    ptr, count, char = ct.c_void_p, ct.c_size_t, ct.c_char_p
    names, doubles = ct.POINTER(char), ct.POINTER(ct.c_double)

    def bind(name, result, *args):
        try:
            function = getattr(lib, "mirch_" + name)
        except AttributeError as e:
            raise NativeError("E_LIBRARY", f"Missing Mirch ABI symbol mirch_{name} in {path}.") from e
        function.argtypes, function.restype = args, result
        return function

    if bind("abi_version", ct.c_int)() != 1:
        raise NativeError("E_LIBRARY", "Expected Mirch native ABI version 1.")
    bind("open", ptr, char, char, count, names, count, names, count, names)
    bind("close", None, ptr)
    bind("eval", ct.c_int, ptr, count, doubles, count, doubles, count, doubles)
    bind("parameter_unit", char, ptr, count)
    bind("output_unit", char, ptr, count)
    bind("derivative_scope", char, ptr)
    if hasattr(lib, "mirch_trace"):
        bind("trace", ptr, ptr, count, doubles, count, names, doubles, count)
        if hasattr(lib, "mirch_trace_grid"):
            bind("trace_grid", ptr, ptr, count, doubles, count, names, doubles, count)
        bind("wave_rows", count, ptr)
        bind("wave_data", ptr, ptr)
        bind("wave_unit", char, ptr, count)
        bind("wave_status", char, ptr, count)
        bind("wave_method", char, ptr)
        bind("wave_free", None, ptr)
    bind("error_code", char)
    bind("error_message", char)
    return lib


def _error(lib):
    return NativeError(lib.mirch_error_code().decode(), lib.mirch_error_message().decode(errors="replace"))


def _text(s):
    if not isinstance(s, str) or "\0" in s:
        raise ValueError("Expected a string without NUL.")
    return s.encode()


def _names(values):
    return (ct.c_char_p * len(values))(*map(_text, values))


def _path(path):
    return str(Path(path).absolute())


def _release(lib, handle, pid):
    # After fork, inherited locks may be held by vanished worker threads.
    if os.getpid() == pid:
        lib.mirch_close(handle)


def _doubles(x):
    return (ct.c_double * len(x)).from_buffer(x)


def _inputs(x, size):
    """Borrow contiguous writable doubles. Copy arbitrary numeric sequences."""
    try:
        v = memoryview(x)
    except TypeError:
        v = None
    if v is not None:
        if v.ndim != 1:
            raise ValueError("Expected a one-dimensional parameter vector.")
        if v.format == "d" and v.c_contiguous and not v.readonly:
            b = _doubles(v)
            if len(b) != size:
                raise ValueError(f"Expected {size} parameters, got {len(b)}.")
            if ct.addressof(b) % ct.alignment(ct.c_double) == 0:
                return b
    # Some arrays silently discard imaginary parts when cast to double.
    # Apply the same real-scalar contract as the stream client first.
    return _doubles(array("d", real_vector(x, size)))


class NativeWaveform:
    """Independent, row-major buffer of accepted times and physical signals."""

    def __init__(self, lib, wave, names):
        try:
            self.columns = ("time", *names)
            n = len(self.columns)
            rows = lib.mirch_wave_rows(wave)
            self.units = tuple(lib.mirch_wave_unit(wave, i).decode() for i in range(n))
            self.statuses = tuple(lib.mirch_wave_status(wave, i).decode() for i in range(n))
            self.method = lib.mirch_wave_method(wave).decode()
            address = lib.mirch_wave_data(wave)
            owner = (ct.c_double * (n * rows)).from_address(address)
            # Keep the allocation alive through slices and NumPy views even
            # after both this wrapper and the originating session are gone.
            weakref.finalize(owner, lib.mirch_wave_free, wave)
        except BaseException:
            lib.mirch_wave_free(wave)
            raise
        self.samples = memoryview(owner).cast("B").cast("d", (rows, n)).toreadonly()

    def column(self, name):
        """Return a strided, read-only 1D memoryview of one column."""
        index = self.columns.index(name)
        return self.samples.cast("B").cast("d")[index::len(self.columns)]


class NativeSession:
    """A frozen circuit evaluated through libmirch. See lib/README.md."""

    def __init__(self, deck, parameters, outputs, *, library=None, experiment="", osdi=()):
        if isinstance(parameters, str) or isinstance(outputs, str):
            raise TypeError("Supply sequences of parameter and observation names.")
        if isinstance(osdi, (str, os.PathLike)):
            osdi = (osdi,)
        paths = tuple(_path(p) for p in osdi)
        self.parameters = tuple(parameters)
        self.outputs = tuple(outputs)
        self._expected = tuple(outputs.values()) if isinstance(outputs, Mapping) else None
        self._params = tuple(parameters.values()) if isinstance(parameters, Mapping) else None
        self._lock = threading.Lock()
        self._pid = os.getpid()
        self._lib = lib = _library(library)

        def snapshot(path):
            return lib.mirch_open(_text(_path(path)), _text(experiment or ""),
                                  len(self.parameters), _names(self.parameters),
                                  len(self.outputs), _names(self.outputs),
                                  len(paths), _names(paths))

        if isinstance(deck, Circuit):
            with deck.materialize() as path:
                self._handle = snapshot(path)
        else:
            self._handle = snapshot(deck)
        if not self._handle:
            raise _error(lib)
        self._cleanup = weakref.finalize(self, _release, lib, self._handle, self._pid)
        self.output_units = ()
        self.derivative_scope = ""
        try:
            self._parameter_units()
        except BaseException:
            self.close()
            raise

    def _parameter_units(self):
        self.parameter_units = tuple(self._lib.mirch_parameter_unit(self._handle, j).decode()
                                     for j in range(len(self.parameters)))
        if self._params:
            for name, actual, expected in zip(self.parameters, self.parameter_units, self._params):
                if actual != expected:
                    raise NativeError("E_UNIT", f"{name} has unit {actual}, expected {expected}.")

    def _check_pid(self):
        if self._pid != os.getpid():
            raise NativeError("E_SESSION", "Open a new native session after process startup.")

    def evaluate(self, x, *, jacobian=True):
        """Return an array of values and a row-major Jacobian array or None."""
        self._check_pid()
        n, m = len(self.parameters), len(self.outputs)
        inputs = _inputs(x, n)
        values = array("d", [0.0]) * m
        matrix = array("d", [0.0]) * (m*n) if jacobian else None
        with self._lock:
            if not self._handle:
                raise NativeError("E_SESSION", "Native session is closed.")
            lib = self._lib
            if lib.mirch_eval(self._handle, n, inputs, m, _doubles(values),
                              m*n if jacobian else 0, _doubles(matrix) if jacobian and n else None):
                raise _error(lib)
            self._parameter_units()
            self.output_units = tuple(lib.mirch_output_unit(self._handle, i).decode()
                                      for i in range(m))
            self.derivative_scope = lib.mirch_derivative_scope(self._handle).decode()
            if self._expected:
                for name, actual, expected in zip(self.outputs, self.output_units, self._expected):
                    if actual != expected:
                        raise NativeError("E_UNIT", f"{name} has unit {actual}, expected {expected}.")
        return values, matrix

    def trace(self, x, *, probes=None, window=None, max_rows=1_000_000, points=None):
        """Record accepted samples in an optional inclusive window in seconds.

        probes selects declared observation names (defaults to outputs).
        Each column records the observation's underlying signal.
        For passive RC extractions, points=N instead evaluates N equally
        spaced points on the continuous solution, including both endpoints.
        """
        self._check_pid()
        if not hasattr(self._lib, "mirch_trace"):
            raise NativeError("E_LIBRARY", "Rebuild with 'make shared' for waveform support.")
        if isinstance(probes, str):
            raise TypeError("Supply a sequence of probe names.")
        probes = self.outputs if probes is None else tuple(probes)
        if "time" in probes:
            raise ValueError("The time column is reserved. Rename the measurement.")
        if type(max_rows) is not int or not 0 < max_rows <= ct.c_size_t(-1).value:
            raise ValueError("max_rows must be a positive size_t.")
        if points is not None:
            if type(points) is not int or not 2 <= points <= max_rows:
                raise ValueError("points must be an integer from 2 through max_rows.")
            if not hasattr(self._lib, "mirch_trace_grid"):
                raise NativeError("E_LIBRARY", "Rebuild with 'make shared' for extracted RC grids.")
        bounds = None
        if window is not None:
            start, stop = window
            bounds = (ct.c_double * 2)(start, stop)
        inputs = _inputs(x, len(self.parameters))
        with self._lock:
            if not self._handle:
                raise NativeError("E_SESSION", "Native session is closed.")
            lib = self._lib
            trace = lib.mirch_trace if points is None else lib.mirch_trace_grid
            wave = trace(self._handle, len(inputs), inputs, len(probes),
                         _names(probes), bounds, max_rows if points is None else points)
            if not wave:
                raise _error(lib)
            return NativeWaveform(lib, wave, probes)

    def close(self):
        self._check_pid()
        with self._lock:
            self._cleanup()
            self._handle = None

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
