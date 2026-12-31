"""Standalone all-corner SPEF snapshots. Only the requested nets are decoded."""
from collections.abc import Mapping
from contextlib import closing
from hashlib import sha256
from itertools import groupby
import json
import os
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
import zlib

from ._spef_reader import (Element, Junction, Net, Pin, Reader, SpefError,
                           _CORNERS, partition, resolve)
from .spef import _Design

_VERSION = 1


# The snapshot holds data only. Preserve original line numbers, names,
# declaration order, exact binary64 round trips and every RC column.
def _json(value):
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"), allow_nan=False)


def _pin(p):
    return [p.name, p.kind, p.direction, p.cell, p.load_f, p.line, p.xy, p.load_triplet]


def _elements(elements):
    return [[e.a, e.b, e.value, e.line, e.index, e.triplet] for e in elements]


def _read_pin(row, column):
    name, kind, direction, cell, load, line, xy, triplet = row
    return Pin(name, kind, direction, cell, triplet[column] if triplet else load,
               line, tuple(xy) if xy else None, tuple(triplet) if triplet else None)


def _read_elements(rows, column):
    return [Element(a, b, triplet[column] if triplet else scalar, line, index,
                    tuple(triplet) if triplet else None)
            for a, b, scalar, line, index, triplet in rows]


def _pack(net):
    return _json([net.name, net.declared_f, net.line, net.declared_triplet,
                  [_pin(p) for p in net.pins], _elements(net.resistors),
                  [[k, j.line, j.xy] for k, j in net.internal.items()],
                  _elements(net.capacitors)])


def _unpack(blob, column):
    data, groups = json.loads(zlib.decompress(blob))
    name, cap, line, triplet, pins, resistors, internal, capacitors = data
    net = Net(name, triplet[column] if triplet else cap, line,
              [_read_pin(p, column) for p in pins], _read_elements(resistors, column),
              {k: Junction(n, tuple(xy)) for k, n, xy in internal},
              _read_elements(capacitors, column), tuple(triplet) if triplet else None)
    owners, links = {}, []
    for a, b, left, right, elements in groups:
        owners[a], owners[b] = left, right
        links.extend(_read_elements(elements, column))
    return net, links, owners


def _compile(db, stream):
    # Keep the name map and port header, one net and one coupling
    # group at a time. All die-wide ownership and sort work spills.
    db.executescript("""
        PRAGMA temp_store=FILE;
        CREATE TEMP TABLE raw(line INTEGER PRIMARY KEY, name TEXT UNIQUE, body TEXT);
        CREATE TEMP TABLE owner(node TEXT PRIMARY KEY, net TEXT) WITHOUT ROWID;
        CREATE TEMP TABLE pair(a TEXT, b TEXT, first INTEGER, net TEXT, elements TEXT,
                               PRIMARY KEY(a,b,first)) WITHOUT ROWID;
        CREATE TEMP TABLE edge(net TEXT, first INTEGER, body TEXT,
                               PRIMARY KEY(net,first)) WITHOUT ROWID;
        CREATE TABLE records(line INTEGER PRIMARY KEY, name TEXT UNIQUE, payload BLOB);
        CREATE TABLE metadata(payload BLOB);
    """)

    def stage(net, ports):
        claims, pairs = partition(net, ports)
        try:
            db.execute("INSERT INTO raw VALUES(?,?,?)", (net.line, net.name, _pack(net)))
        except sqlite3.IntegrityError:
            raise SpefError(f"duplicate *D_NET {net.name!r}") from None
        try:
            db.executemany("INSERT INTO owner VALUES(?,?)", ((key, net.name) for key in claims))
        except sqlite3.IntegrityError:
            for key, line in claims.items():
                found = db.execute("SELECT net FROM owner WHERE node=?", (key,)).fetchone()
                if found and found[0] != net.name:
                    raise SpefError(f"line {line}: {key!r} belongs to both "
                                    f"{found[0]!r} and {net.name!r}") from None
            raise
        db.executemany("INSERT INTO pair VALUES(?,?,?,?,?)",
                       ((a, b, rows[0].line, net.name, _json(_elements(rows)))
                        for (a, b), rows in pairs.items()))

    digest = sha256()

    def lines():
        for line in stream:
            digest.update(line.encode("utf-8"))
            yield line

    reader = Reader("typ", sink=stage)
    reader.read(lines())
    reader.mapping.clear()
    rows = db.execute("""
        SELECT p.a, p.b, x.net, y.net, p.net, p.elements
        FROM pair p LEFT JOIN owner x ON x.node=p.a LEFT JOIN owner y ON y.node=p.b
        ORDER BY p.a,p.b,p.first
    """)
    mirrors = 0
    for (a, b, left, right), group in groupby(rows, key=lambda r: r[:4]):
        copies = {r[4]: _read_elements(json.loads(r[5]), 1) for r in group}
        first, count = resolve(a, b, left, right, copies, reader.ports)
        mirrors += count
        value = _json([a, b, left, right, _elements(first)])
        for name in {left, right}:
            if name is not None:
                db.execute("INSERT INTO edge VALUES(?,?,?)", (name, first[0].line, value))

    # Gather both directions once, ordered by the first occurrence
    # of each pair. The far net can now be queried without its neighbors.
    for line, name, body in db.execute("SELECT line,name,body FROM raw ORDER BY line"):
        edges = db.execute("SELECT body FROM edge WHERE net=? ORDER BY first", (name,))
        data = "[" + body + ",[" + ",".join(row[0] for row in edges) + "]]"
        db.execute("INSERT INTO records VALUES(?,?,?)",
                   (line, name, zlib.compress(data.encode("utf-8"), 1)))
    db.execute("CREATE INDEX sequence ON records(line, name)")
    info = dict(version=_VERSION, headers=reader.headers, units=reader.units,
                ports=[_pin(p) for p in reader.ports.values()], net_count=reader.net_count,
                mirrored_copies=mirrors, first_triplet=reader.first_triplet,
                text_sha256=digest.hexdigest())
    db.execute("INSERT INTO metadata VALUES(?)", (zlib.compress(_json(info).encode("utf-8")),))
    db.commit()
    return dict(design=reader.headers.get("*DESIGN"), net_count=reader.net_count,
                mirrored_copies=mirrors, triplets=bool(reader.first_triplet),
                text_sha256=digest.hexdigest())


def build(stream, path):
    if path.suffix.lower() != ".spefi":
        raise SpefError("index destination needs a .spefi suffix")
    if path.exists():
        raise SpefError(f"{path} already exists, choose a new snapshot name")
    try:
        with TemporaryDirectory(dir=path.parent) as directory:
            tmp = Path(directory, "snapshot")
            with closing(sqlite3.connect(tmp)) as db:
                info = _compile(db, stream)
            # Atomic publication without replacing a source or another build.
            os.link(tmp, path)
            return info
    except sqlite3.Error as exc:
        raise SpefError(f"could not build SPEF index {path}: {exc}") from exc


class _Nets(Mapping):
    def __init__(self, data, count):
        self.data = data
        self.count = count

    def __len__(self):
        return self.count

    def __iter__(self):
        for name, in self.data._query("SELECT name FROM records ORDER BY line"):
            yield name

    def __contains__(self, name):
        return self.data._record(name, "1") is not None

    def __getitem__(self, name):
        return self.data._row(name)[0]


class Index(_Design):
    def __init__(self, path, corner):
        self.db = None
        self.corner = corner
        self._cached = None
        if corner is not None and corner not in _CORNERS:
            raise SpefError("corner must be min, typ or max")
        column = self._column = _CORNERS.index(corner) if corner else 1
        try:
            uri = Path(path).resolve().as_uri() + "?mode=ro"
            self.db = sqlite3.connect(uri, uri=True)
            self.db.execute("PRAGMA trusted_schema=OFF")
            payload, = self.db.execute("SELECT payload FROM metadata").fetchone()
            info = json.loads(zlib.decompress(payload))
            if info["version"] != _VERSION:
                raise SpefError("unsupported SPEF index version, rebuild from the source")
            if info["first_triplet"] and corner is None:
                raise SpefError(f"line {info['first_triplet']}: triplet requires --corner min, typ or max")
            self.headers, self.units = info["headers"], info["units"]
            self.ports = {p[0]: _read_pin(p, column) for p in info["ports"]}
            self.mirrors = info["mirrored_copies"]
            self.text_sha256 = info["text_sha256"]
            self.nets = _Nets(self, info["net_count"])
        except SpefError:
            self.close()
            raise
        except (sqlite3.Error, zlib.error, ValueError, TypeError, KeyError, IndexError) as exc:
            self.close()
            raise SpefError(f"cannot open SPEF index {path}: {exc}") from exc

    def _query(self, sql, args=()):
        if self.db is None:
            raise SpefError("SPEF index is closed")
        try:
            yield from self.db.execute(sql, args)
        except sqlite3.Error as exc:
            raise SpefError(f"cannot read SPEF index: {exc}") from exc

    def _record(self, name, columns):
        return next(self._query(f"SELECT {columns} FROM records WHERE name=?", (name,)), None)

    def _row(self, name):
        if self._cached is not None and self._cached[0].name == name:
            return self._cached
        row = self._record(name, "line,payload")
        if not row:
            raise KeyError(name)
        try:
            result = _unpack(row[1], self._column)
        except (zlib.error, ValueError, TypeError, KeyError, IndexError) as exc:
            raise SpefError(f"invalid SPEF index record for {name!r}: {exc}") from exc
        if result[0].name != name or result[0].line != row[0]:
            raise SpefError(f"SPEF index record mismatch for {name!r}")
        self._cached = result
        return result

    def close(self):
        self._cached = None
        if self.db is not None:
            self.db.close()
            self.db = None
