"""Compact terminal circuits without dropping small capacitors or weak resistors."""
from collections import Counter, defaultdict, deque
import math

from .spef import _Groups, SpefError
from ._spef_terminal import TerminalNetwork, devices


def _combine(values, kind):
    if len(values) == 1:
        return values[0]
    if kind == "C":
        value = math.fsum(values)
    else:
        low = min(values)
        value = low/math.fsum(low/x for x in values)
    if not 0 < value < math.inf:
        raise SpefError("unrepresentable parallel branch, use full extraction")
    return value


def _simplify(ports, edges):
    groups = defaultdict(list)
    for kind, a, b, value in edges:
        if b != "0" and a > b:
            a, b = b, a
        groups[kind, a, b].append(value)

    fixed = set(ports)
    graph = defaultdict(dict)
    simpler = []
    for (kind, a, b), values in groups.items():
        x = _combine(values, kind)
        if kind == "C":
            # A capacitor plate is never a simple series junction,
            # however small the capacitance or short the RC constant.
            fixed.update((a, b))
            simpler.append(("C", a, b, x))
        else:
            graph[a][b] = graph[b][a] = x

    pending = deque(i for i in graph if i not in fixed and len(graph[i]) <= 2)
    removed = 0
    while pending:
        i = pending.popleft()
        if i not in graph:
            continue
        row = graph[i]
        if len(row) == 2:
            (a, x), (b, y) = row.items()
            if not math.isfinite(x+y):
                continue
            r = _combine((x+y, graph[a][b]), "R") if b in graph[a] else x+y
            graph[a][b] = graph[b][a] = r
        del graph[i]
        removed += 1
        for j in row:
            del graph[j][i]
            if j not in fixed and len(graph[j]) <= 2:
                pending.append(j)

    simpler.extend(("R", a, b, x) for a, row in graph.items() for b, x in row.items() if a < b)
    return simpler, removed


def _islands(edges):
    # Split only at *exposed* voltages. An internal separator chosen
    # here would invalidate the error estimate after reconnecting it.
    groups = _Groups()
    for _, a, b, _ in edges:
        if a.startswith("./") and b.startswith("./"):
            groups.join(a, b)
    fixed, blocks = [], defaultdict(list)
    for edge in edges:
        _, a, b, _ = edge
        i = a if a.startswith("./") else b
        if i.startswith("./"):
            blocks[groups.root(i)].append(edge)
        else:
            fixed.append(edge)
    return fixed, blocks.values()


def _smaller(edges, info):
    from ._spef_reduce import project

    fixed, blocks = _islands(edges)
    # Bound the assembled error by the maximum sum at any one pin.
    # Disjoint blocks can each spend the full error budget. Split
    # equally at a pin shared by several candidate blocks.
    candidates = []
    counts = Counter()
    kept = Counter()
    for block in blocks:
        nodes = set(v for _, a, b, _ in block for v in (a, b) if v != "0")
        pins = sorted(v for v in nodes if not v.startswith("./"))
        inner = len(nodes)-len(pins)
        if inner < 4 or len(pins) > 64:
            kept["small" if inner < 4 else "many_pins"] += 1
            fixed.extend(block)
            continue
        candidates.append((pins, inner, block))
        counts.update(pins)

    cards, models = [], []
    active = set()
    errors = defaultdict(list)
    for i, (pins, inner, block) in enumerate(candidates):
        target = info["requested_error_f"]/max(counts[p] for p in pins)
        try:
            if not target:
                raise SpefError("insufficient arithmetic range for shared error budget")
            deck, endpoints, result = project(pins, block, info["band_hz"], target,
                                              info["max_order"], f"{i}_")
        except SpefError as exc:
            kept["projection_failed"] += 1
            info.setdefault("first_refusal", dict(pins=pins, reason=str(exc)))
            fixed.extend(block)
            continue
        # Each controlled voltage or sense source adds an internal
        # voltage and a branch current. Each series arm adds one node.
        size = result["order"]+2*sum(line[0] in "EV" for line in deck)
        if len(deck) >= len(block) or size >= inner:
            kept["size"] += 1
            fixed.extend(block)
            continue
        cards.extend(deck)
        active.update(endpoints)
        models.append(dict(result, pins=pins, before=len(block), after=len(deck)))
        for pin in pins:
            errors[pin].extend((result["truncation_bound_f"], result["arithmetic_allowance_f"]))

    info.update(models=models, kept=dict(kept),
                estimated_error_f=max((math.fsum(x) for x in errors.values()), default=0.))
    return fixed, cards, active


class CompactNetwork(TerminalNetwork):
    """Lossless terminal simplification, with optional size-checked projection."""
    key = "compaction"

    def __init__(self, net, band_hz, error_f, max_order):
        info = {}
        if band_hz is not None or error_f is not None or max_order is not None:
            from ._spef_reduce import check_options
            info = check_options(band_hz, error_f, 24 if max_order is None else max_order)
        ports, shorts, edges = self._contract(net)
        try:
            fixed, removed = _simplify(ports, edges)
        except ArithmeticError as exc:
            raise SpefError("compaction arithmetic out of range, use full extraction") from exc
        info.update(source_elements=len(net.components), exact_elements=len(fixed)+len(shorts),
                    eliminated_junctions=removed)
        cards, active = [], set()
        if band_hz is not None:
            fixed, cards, active = _smaller(fixed, info)
        active.update(v for _, a, b, _ in fixed for v in (a, b))
        cards.extend(devices(fixed, "c"))
        self._finish(net, shorts, cards, active, info)

    def _cards(self):
        info = self.report
        yield f"* Compact SPEF terminal model, {info['source_elements']} to {info['elements']} cards"
        if "models" in info:
            yield (f"* {len(info['models'])} passive approximations to {info['band_hz']} Hz, "
                   f"estimated ||delta Y||/omega {info['estimated_error_f']!r} F")
            yield f"* Retained blocks by reason {info['kept']!r}"
        yield from self._deck
