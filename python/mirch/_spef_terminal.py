"""Common pin mapping and short constraints for electrical terminal equivalents."""
from dataclasses import asdict

from .spef import _Groups, _Ports, SpefError


def devices(edges, prefix):
    for k, (kind, p, n, value) in enumerate(edges):
        yield f"{kind}{prefix}{k} {p} {n} {value!r}"


class TerminalNetwork(_Ports):
    def _contract(self, net):
        self.nets, self.pins, self._by_net = net.nets, net.pins, net._by_net
        self._divider, self._delimiter = net._divider, net._delimiter
        self._scopes = net._scopes
        self.assembly = getattr(net, "assembly", None)
        self.grounded, self.outside, self.boundary = net.grounded, net.outside, net.boundary
        self.nodes = {p.name: net.nodes[p.name] for p in net.pins}

        groups = _Groups()
        for e in net.components:
            if e.name[0] == "V":
                groups.join(e.a, e.b)
        # Use the first pin in a shorted group. Keep a separate 0 V
        # constraint on each further pin, so all terminals stay usable.
        names, shorts, edges = {}, [], []
        for name, pin in self.nodes.items():
            ref = names.setdefault(groups.root(name), pin)
            if ref != pin:
                shorts.append(("V", pin, ref, 0.))
        ports = list(names.values())
        for name, label in net.nodes.items():
            names.setdefault(groups.root(name), "./"+label)
        for e in net.components:
            a = names[groups.root(e.a)]
            b = names[groups.root(e.b)] if e.b is not None else "0"
            if a != b:
                edges.append((e.name[0], a, b, e.value))
        return ports, shorts, edges

    def _finish(self, net, shorts, cards, active, report):
        active.update(node for _, a, b, _ in shorts for node in (a, b))
        self._connected = {name for name, local in self.nodes.items() if local in active}
        self._deck = list(devices(shorts, "k"))+cards
        if not self._deck:
            raise SpefError("no terminal response, use full extraction")
        self.report = dict(report, elements=len(self._deck), source=net.summary())

    def manifest(self):
        result = {self.key: self.report, "nets": self.nets, "pins": [asdict(p) for p in self.pins],
                  "nodes": self.nodes, "grounded": self.grounded, "outside": self.outside}
        if self.assembly is not None:
            result["assembly"] = self.assembly
        return result

    def _endpoints(self):
        return self._connected
