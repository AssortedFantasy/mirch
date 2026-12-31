"""Compose independent distributed RC networks at explicitly named pins."""
from collections import defaultdict
from dataclasses import asdict, dataclass, replace
import json
import math
from pathlib import Path

from .spef import Component, Network, SpefError, _Groups, _identifier, read_spef


@dataclass(frozen=True, slots=True)
class _PartComponent(Component):
    part: str


def _map(obj, what):
    if not isinstance(obj, dict) or not all(isinstance(k, str) for k in obj):
        raise SpefError(f"{what} must be an object with string keys")
    return obj


def _names(values, what):
    if not isinstance(values, (list, tuple)) or not values or not all(
            isinstance(x, str) and x for x in values):
        raise SpefError(f"{what} must be a nonempty array of names")
    if len(set(values)) != len(values):
        raise SpefError(f"duplicate name in {what}")
    return values


def _ownership(components, joints, overlaps):
    """A pair of boundary nodes can be shared by different extractors."""
    # A plate named on the other side of a zero-ohm strap is
    # electrically the same plate. Keep the actual cards intact.
    shorts = _Groups()
    for e in components:
        if e.name[0] == "V":
            shorts.join(e.a, e.b)
    joint = {}
    for name in sorted(joints):
        joint.setdefault(shorts.root(name), name)

    def terminal(node):
        if node is None:
            return "0"
        if node not in shorts.parent:
            return None
        return joint.get(shorts.root(node))

    groups = defaultdict(lambda: defaultdict(list))
    for e in components:
        if e.name[0] == "V":
            # Compare straps themselves by their physical joints.
            if e.a not in joints or e.b not in joints or e.a == e.b:
                continue
            key = ("R", *sorted((e.a, e.b)))
        else:
            a, b = terminal(e.a), terminal(e.b)
            if a is None or b is None:
                continue
            if a == b:
                raise SpefError(f"{e.name} is bypassed by an ideal short at joint {a!r}")
            key = (e.name[0], *sorted((a, b)))
        groups[key][e.part].append(e)
    shared = {k: v for k, v in groups.items() if len(v) > 1}
    if not isinstance(overlaps, (list, tuple)):
        raise SpefError("overlaps must be an array")
    report, skip = [], set()
    for rule in overlaps:
        _map(rule, "overlap")
        kind = rule.get("kind")
        policy = "parallel" if "parallel" in rule else "mirrors"
        if kind not in ("R", "C") or set(rule) != {"kind", "between", policy}:
            raise SpefError("overlap needs kind R or C, between, and either parallel or mirrors")
        ends = _names(rule["between"], "between")
        if len(ends) != 2:
            raise SpefError("between needs two joint names, use 0 for ground")
        key = (kind, *sorted(ends))
        parts = _names(rule[policy], policy)
        rows = shared.pop(key, None)
        if rows is None:
            raise SpefError(f"unused or repeated overlap {key}")
        if set(parts) != set(rows):
            raise SpefError(f"overlap {key} needs exactly {sorted(rows)}")
        if policy == "mirrors":
            values = sorted(e.value for e in rows[parts[0]])
            for scope in parts[1:]:
                other = sorted(e.value for e in rows[scope])
                # Allow only last-bit differences from unit conversion.
                if len(values) != len(other) or any(
                        abs(a-b) > 4*math.ulp(max(a, b)) or bool(a) != bool(b)
                        for a, b in zip(values, other)):
                    raise SpefError(f"inconsistent mirrored values or counts for {key} in {scope!r}")
                skip.update(e.name for e in rows[scope])
        report.append(dict(kind=kind, between=list(ends), policy=policy, parts=list(parts),
                           devices={k: [e.name for e in v] for k, v in rows.items()}))
    if shared:
        key, rows = next(iter(shared.items()))
        raise SpefError(f"{key[0]} between {key[1]!r} and {key[2]!r} appears in parts {sorted(rows)}, "
                        "specify parallel or mirrors in overlaps")
    return report, skip


class Assembly(Network):
    """One flat electrical network. Source labels stay local to each part."""

    def __init__(self, parts, joins, nets, overlaps):
        if not _map(parts, "parts"):
            raise SpefError("provide at least one SPEF part")
        # Serializing a JSON object in sorted order must not remap
        # existing probes or change which redundant short is kept.
        parts = dict(sorted(parts.items()))
        scopes = set()
        self._divider, self._delimiter = "/", ":"
        self._scopes = {}
        self.grounded, self.outside, self.boundary = [], {}, "error"
        self.omitted = defaultdict(int)
        self.internal, self.components = {}, []
        owners, by_net, sources = {}, {}, {}
        for scope, part in parts.items():
            _identifier(scope)
            if scope.lower() in scopes:
                raise SpefError(f"case-only difference in part name {scope!r}")
            scopes.add(scope.lower())
            if not isinstance(part, Network) or isinstance(part, Assembly):
                raise SpefError(f"{scope!r} needs a full extraction before compaction or reduction")
            if part.grounded or part.outside:
                raise SpefError(f"{scope!r} has cut capacitors, include their nets in the part")
            self._scopes[scope] = (part._divider, part._delimiter)
            sources[scope] = dict(part._source, nets=part.nets, summary=part.summary())
            for net, pins in part._by_net.items():
                key = f"{scope}/{net}"
                by_net[key] = tuple(replace(pin, name=f"{scope}/{pin.name}") for pin in pins)
                for pin in by_net[key]:
                    owners[pin.name] = key
            for kind, count in part.omitted.items():
                self.omitted[kind] += count
            self.internal.update((f"{scope}/{k}", v) for k, v in part.internal.items())

        # Pin equality and logical connectivity differ. Only the named
        # pins of one joint share a voltage. A bond between two joints
        # joins the logical nets but still has its original impedance.
        groups = _Groups()
        self.aliases = {}
        joint_names = set()
        for joint, ends in _map(joins, "joins").items():
            _identifier(joint)
            if joint.lower() in joint_names:
                raise SpefError(f"case-only difference in joint name {joint!r}")
            joint_names.add(joint.lower())
            _names(ends, f"joint {joint!r}")
            if len(ends) < 2:
                raise SpefError(f"joint {joint!r} needs at least two pins")
            for end in ends:
                if end not in owners:
                    raise SpefError(f"joint {joint!r}: unknown pin {end!r}, use part/exact-pin")
                if end in self.aliases:
                    raise SpefError(f"pin {end!r} already joined at {self.aliases[end]!r}")
                self.aliases[end] = joint
                groups.join(owners[ends[0]], owners[end])

        overrides = {}
        for key, label in _map(nets, "nets").items():
            if key not in by_net:
                raise SpefError(f"unknown part net {key!r}")
            _identifier(label)
            root = groups.root(key)
            if root in overrides:
                raise SpefError(f"multiple names for merged net containing {key!r}")
            overrides[root] = label

        pins_by_group, joined, labels = {}, {}, {}
        for key, pins in by_net.items():
            root = groups.root(key)
            labels[key] = overrides.setdefault(root, key)
            kept = pins_by_group.setdefault(root, [])
            for pin in pins:
                if pin.name in self.aliases:
                    joined[pin.name] = asdict(pin)
                else:
                    kept.append(pin)
        self._by_net = {}
        for root, pins in pins_by_group.items():
            label = overrides[root]
            if label in self._by_net:
                raise SpefError(f"different logical nets share name {label!r}")
            if not pins:
                raise SpefError(f"net {label!r} has no exposed pin after assembly")
            self._by_net[label] = tuple(pins)
        self.nets = tuple(self._by_net)
        self.pins = tuple(pin for pins in self._by_net.values() for pin in pins)
        self.nodes = {p.name: f"p{i}" for i, p in enumerate(self.pins, 1)}
        for joint in sorted(joins):
            self.nodes[joint] = "n_" + joint

        candidates = []
        for scope, part in parts.items():
            local = {}
            for node in part.nodes:
                full = f"{scope}/{node}"
                endpoint = self.aliases.get(full, full)
                local[node] = endpoint
                if endpoint not in self.nodes:
                    self.nodes[endpoint] = f"n{len(self.nodes)-len(self.pins)-len(joins)+1}"
            for e in part.components:
                a = local[e.a]
                b = local[e.b] if e.b is not None else None
                kind = e.name[0]
                name = f"{kind}{scope}_{e.name[1:]}"
                if a == b and kind != "V":
                    raise SpefError(f"{name} on line {e.line} is shorted by joint {a!r}")
                candidates.append(_PartComponent(name, a, b, e.value, e.line, e.index, scope))

        # Even if each file contains an acyclic set of ideal shorts,
        # connecting their ports can complete a cycle. Check globally.
        report, skip = _ownership(candidates, joins, overlaps)
        shorts, redundant = _Groups(), []
        for e in candidates:
            if e.name in skip:
                self.omitted["cross_part_mirrors"] += 1
            elif e.name[0] == "V" and not shorts.join(e.a, e.b):
                self.omitted["redundant_shorts"] += 1
                redundant.append(e.name)
            else:
                self.components.append(e)
        self.assembly = dict(parts=sources, nets=labels, joined_pins=joined,
                             joins={k: list(v) for k, v in joins.items()}, redundant_shorts=redundant,
                             overlaps=report)

    def manifest(self):
        return dict(super().manifest(), assembly=self.assembly)


def _part(root, label, spec):
    _map(spec, f"part {label!r}")
    unknown = set(spec) - {"path", "nets", "hops", "corner"}
    if unknown:
        raise SpefError(f"unknown part fields {sorted(unknown)}")
    path = spec.get("path")
    if not isinstance(path, str) or not path or path == "-":
        raise SpefError("expected a file path")
    nets = _names(spec["nets"], "nets") if "nets" in spec else ()
    hops = spec.get("hops", 0)
    if type(hops) is not int or hops < 0 or (hops and not nets):
        raise SpefError("hops must be a nonnegative integer and requires named nets")
    with read_spef(root / path, corner=spec.get("corner")) as data:
        part = data.extract(*nets, hops=hops)
        part._source["path"] = path
        return part


def load(path):
    def unique(pairs):
        obj = {}
        for key, value in pairs:
            if key in obj:
                raise SpefError(f"repeated key {key!r} in assembly")
            obj[key] = value
        return obj

    path = Path(path)
    spec = _map(json.loads(path.read_text(encoding="utf-8-sig"), object_pairs_hook=unique),
                "assembly")
    unknown = set(spec) - {"parts", "joins", "nets", "overlaps"}
    if unknown:
        raise SpefError(f"unknown assembly fields {sorted(unknown)}")
    parts = {}
    for scope, part in _map(spec.get("parts"), "parts").items():
        try:
            parts[scope] = _part(path.parent, scope, part)
        except (OSError, ValueError) as exc:
            raise SpefError(f"part {scope!r}: {exc}") from exc
    return Assembly(parts, spec.get("joins", {}), spec.get("nets", {}), spec.get("overlaps", ()))
