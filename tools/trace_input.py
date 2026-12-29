"""Stream one Mirch transient trace, retaining binary64 times on either side of a jump.

Only the real, time-first layouts written by src/trace.cpp are supported.
Always check that the simulation succeeded before consuming its trace.
"""
import csv
import io
import math
from pathlib import Path
import re
import struct


def _npy(stream):
    version = stream.read(8)
    if version not in (b"\x93NUMPY\x01\0", b"\x93NUMPY\x02\0", b"\x93NUMPY\x03\0"):
        raise ValueError("unsupported NumPy trace version")
    size = int.from_bytes(stream.read(2 if version[6] == 1 else 4), "little")
    if not 1 <= size <= 16 * 1024 * 1024:
        raise ValueError("invalid NumPy trace header size (limit 16 MiB)")
    # Parse the exact subset emitted by Mirch. Never evaluate Python code,
    # load object data or assume that arbitrary NPY records are packed.
    text = stream.read(size).decode("utf-8" if version[6] == 3 else "ascii")
    prefix = "{'descr': ["
    field = re.compile(r"\('((?:[^'\\]|\\['\\])*)', '([<>])f8'\), ")
    if not text.startswith(prefix):
        raise ValueError("expected a Mirch structured NumPy trace")
    position, names, order = len(prefix), [], None
    while match := field.match(text, position):
        names.append(re.sub(r"\\(['\\])", r"\1", match[1]))
        if order and order != match[2]:
            raise ValueError("inconsistent NumPy trace byte order")
        position, order = match.end(), match[2]
    end = re.fullmatch(r"\], 'fortran_order': False, 'shape': \( *(\d+),\), \} *\n", text[position:])
    if not end or not names:
        raise ValueError("expected a packed one-dimensional Mirch float64 array")
    return tuple(names), int(end[1]), order


def _raw(stream):
    def line(prefix):
        data = stream.readline(513)
        if not data.startswith(prefix) or not data.endswith(b"\n"):
            raise ValueError(f"expected {prefix.decode()} in Mirch binary trace")
        return data[len(prefix):-1]

    line(b"Title: Mirch transient")
    line(b"Date: ")
    if line(b"Plotname: Transient Analysis") or line(b"Flags: real"):
        raise ValueError("expected a single real transient analysis")
    width, count = int(line(b"No. Variables: ")), int(line(b"No. Points: "))
    line(b"Variables:")
    names = []
    for index in range(width):
        field, name, kind = line(b"\t").decode().split("\t")
        if int(field) != index or kind not in ("time", "voltage", "current", "power", "temperature"):
            raise ValueError("invalid raw trace variable")
        names.append(name)
    line(b"Binary:")
    return tuple(names), count, "="  # SPICE raw uses the writer's native byte order.


def _records(stream):
    if stream.peek(1).startswith((b"\x93NUMPY", b"Title:")):
        names, count, endian = (_npy if stream.peek(1).startswith(b"\x93") else _raw)(stream)
        yield names
        pack = struct.Struct(f"{endian}{len(names)}d")
        while count > 0:
            n = min(count, max(1, (1 << 18) // pack.size))
            block = stream.read(n * pack.size)
            if len(block) != n * pack.size:
                raise ValueError("truncated binary trace")
            yield from pack.iter_unpack(block)
            count -= n
        if stream.read(1):
            raise ValueError("unexpected data after binary trace")
    else:
        try:
            text = io.TextIOWrapper(stream, encoding="utf-8-sig", newline="")
            reader = csv.reader(text, strict=True)
            yield tuple(next(reader, ()))
            for row in reader:
                yield tuple(map(float, row))
        except csv.Error as error:
            raise ValueError(str(error)) from None


def rows(path: Path):
    """Yield the header tuple, then finite numeric rows in increasing time order."""
    with path.open("rb") as stream:
        records = _records(stream)
        names = next(records)
        if len(names) < 2 or names[0] != "time" or not all(names):
            raise ValueError("expected time followed by named signals in a Mirch trace")
        if len(set(names)) != len(names):
            raise ValueError("duplicate trace signal names")
        yield names
        previous = None
        for index, row in enumerate(records, 2):
            if len(row) != len(names):
                raise ValueError(f"trace row {index} has {len(row)} fields, expected {len(names)}")
            if not all(map(math.isfinite, row)):
                raise ValueError(f"nonfinite data in trace row {index}")
            if previous is not None and row[0] <= previous:
                raise ValueError(f"time did not increase in trace row {index}")
            previous = row[0]
            yield row
        if previous is None:
            raise ValueError("empty trace")
