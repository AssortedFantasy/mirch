"""Bind SPEF pins to an existing hierarchy without rewriting a user deck."""
from dataclasses import dataclass
import re

from ._spef_reader import SpefError


@dataclass(frozen=True, slots=True)
class Stitch:
    """Include text, host voltage node per SPEF name and checked pin assignments."""
    deck: str
    instance: str
    nodes: dict[str, str]
    bindings: list[dict]


# Keep generated cards free of comment, expression and continuation syntax.
# The user can name an otherwise unrepresentable net or path explicitly.
_ATOM = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_+\[\]-]*")


def _identifier(token, kind):
    if not isinstance(token, str) or not _ATOM.fullmatch(token) or token == "0":
        raise SpefError(f"invalid native {kind} {token!r}, supply an explicit binding")
    return token


def _path(tokens, kind):
    for token in tokens:
        _identifier(token, kind)
        if token[0].lower() != "x" or len(token) < 2:
            raise SpefError(f"expected X instance in {kind}, got {token!r}")


class _Names:
    def __init__(self, mapping, network):
        self.maps = {}
        self.origins = {}
        self.used = set()
        self.scopes = network._scopes
        self.divider = network._divider
        self.delimiter = network._delimiter
        if not isinstance(mapping, dict):
            raise SpefError("bindings must be an object")
        for group, names in mapping.items():
            if group not in ("nets", "instances", "pins", "cells", "anchors"):
                raise SpefError(f"unknown binding group {group!r}")
            if not isinstance(names, dict) or not all(isinstance(k, str) and isinstance(v, str)
                                                      for k, v in names.items()):
                raise SpefError(f"{group} must map names to strings")
            self.maps[group] = names

    def get(self, group, key, default=None):
        if key in self.maps.get(group, {}):
            self.used.add((group, key))
            return self.maps[group][key]
        return default

    def finish(self):
        for group, names in self.maps.items():
            for key in names:
                if (group, key) not in self.used:
                    raise SpefError(f"unused binding {group} {key!r}")

    def path(self, parts):
        # Validate *before* introducing the native hierarchy separator.
        # Under DIVIDER / the literal instance top.Xrx is not top/rx.
        return ".".join("X"+_identifier(part, "instance") for part in parts)

    def net(self, key, port):
        name = self.get("nets", key)
        if name is None:
            if port and self.scopes:
                # Scoped ports are distinct even if two dies both
                # call theirs IN. Only an explicit label can name
                # a top-level host node without a bindings file.
                if "/" in key:
                    raise SpefError(f"port {port!r} needs a nets label or a binding for {key!r}")
                name = _identifier(key, "port net")
            elif port:
                name = _identifier(port, "port")
            else:
                if self.scopes and "/" in key:
                    scope, local = key.split("/", 1)
                    parts = [scope, *local.split(self.scopes[scope][0])]
                else:
                    parts = key.split(self.divider)
                leaf = _identifier(parts[-1], "net")
                name = self.path(parts[:-1])+"."+leaf if len(parts) > 1 else leaf
        tokens = name.split(".")
        if port and len(tokens) != 1:
            raise SpefError(f"port {port!r} needs a top-level node")
        _path(tokens[:-1], "net path")
        _identifier(tokens[-1], "net")
        return name

    def terminal(self, pin):
        full = self.get("pins", pin.name)
        if full is None:
            prefix, local = [], pin.name
            divider, delimiter = self.divider, self.delimiter
            if self.scopes:
                scope, local = local.split("/", 1)
                prefix = [scope]
                divider, delimiter = self.scopes[scope]
            stem, sep, port = local.rpartition(delimiter)
            if not sep or not stem or not port:
                raise SpefError(f"line {pin.line}: cannot split instance and pin {pin.name!r}, "
                                "supply a pins binding")
            owner = "/".join([*prefix, stem])
            path = self.get("instances", owner)
            if path is None:
                path = self.path([*prefix, *stem.split(divider)])
            original = self.origins.setdefault(path.lower(), owner)
            if original != owner:
                raise SpefError(f"distinct instances {original!r} and {owner!r} map to {path!r}")
            full = path + "." + _identifier(port, "formal pin")
        tokens = full.split(".")
        if len(tokens) < 2:
            raise SpefError(f"line {pin.line}: expected Xinstance.formal, got {full!r}")
        _path(tokens[:-1], "terminal path")
        _identifier(tokens[-1], "formal pin")
        cell = self.get("cells", pin.cell, pin.cell) if pin.cell is not None else None
        if cell is not None:
            _identifier(cell, "cell")
        return full, cell


def stitch(network, name, instance, bindings):
    if network.outside:
        raise SpefError("external capacitor plates need explicit voltage sources, use --emit")
    _identifier(name, "wire definition")
    _path([instance], "wire instance")
    names = _Names(bindings, network)
    rows = []
    nodes = {node: f"{instance}.{short}" for node, short in network.nodes.items()}
    assigned, nets, targets = [], set(), set()
    lone = {pins[0].name for pins in network._by_net.values() if len(pins) == 1}
    if lone:
        lone.difference_update(network._endpoints())
        for pin in network.pins:
            if pin.name in lone:
                raise SpefError(f"line {pin.line}: {pin.name!r} has no RC element at this corner, "
                                "omit that net from the stitch selection")
    for net, pins in network._by_net.items():
        ports = [p for p in pins if p.kind == "P"]
        if len(ports) > 1 or len(ports) == len(pins):
            raise SpefError(f"{net!r} needs at least one instance terminal and at most one port")
        anchor = names.get("anchors", net)
        if anchor is not None:
            first = next((p for p in pins if p.name == anchor), None)
            if first is None or (ports and first != ports[0]):
                raise SpefError(f"invalid anchor {anchor!r} on {net!r}")
        else:
            candidates = ports or [p for p in pins if p.direction == "O"]
            if len(candidates) != 1:
                raise SpefError(f"{net!r} has no unique driver, choose an anchors binding")
            first = candidates[0]
        logical = names.net(net, ports[0].name if ports else None)
        if logical.lower() in nets:
            raise SpefError(f"multiple nets map to native node {logical!r}")
        nets.add(logical.lower())
        nodes[first.name] = logical
        fields = [".stitch", instance, name, logical]
        for pin in (first, *(p for p in pins if p is not first)):
            target, cell = ("port", None) if pin.kind == "P" else names.terminal(pin)
            if target != "port":
                if target.lower() in targets:
                    raise SpefError(f"repeated native terminal {target!r}")
                targets.add(target.lower())
            rhs = target if cell is None else f"{target}({cell})"
            fields.append(f"{network.nodes[pin.name]}={rhs}")
            assigned.append(dict(net=net, logical=logical, pin=pin.name, target=target, cell=cell,
                                 node=nodes[pin.name], line=pin.line, anchor=pin is first))
        rows.append(" ".join(fields))
    names.finish()
    return Stitch(network.subckt(name)+"\n".join(rows)+"\n", instance, nodes, assigned)
