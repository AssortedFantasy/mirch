"""Generate and reduce equivalent DC networks with one nonlinear port."""

from dataclasses import dataclass
from itertools import combinations
import math
import random

from .oracles import Case, Target, load_line


@dataclass(frozen=True)
class Mesh:
    seed: int
    nodes: tuple[str, ...]
    # Each branch is (node, node, conductance in S).
    edges: tuple[tuple[str, str, float], ...]
    vin: float
    saturation: float
    emission: float
    pair: bool
    offset: float
    scale: float
    island: float

    def conductances(self, keep):
        """Eliminate internal nodes via positive star-mesh conductances."""
        edges = {}
        for p, q, g in self.edges:
            key = tuple(sorted((p, q)))
            edges[key] = edges.get(key, 0.) + g
        for node in self.nodes:
            if node in keep:
                continue
            arms = {}
            for p, q in list(edges):
                if node in (p, q):
                    arms[p if q == node else q] = edges.pop((p, q))
            total = math.fsum(arms.values())
            for p, q in combinations(sorted(arms), 2):
                edges[p, q] = edges.get((p, q), 0.) + arms[p] * arms[q] / total
        return edges

    def case(self, edits=()) -> Case:
        # The three external nodes are fixed throughout reduction. The
        # direct supply-to-ground arm matters to the source current only.
        reduced = self.conductances(())
        feed = reduced["a", "in"]
        shunt = reduced.get(("0", "a"), 0.)
        bypass = reduced.get(("0", "in"), 0.)
        va = load_line(self.vin, 1 / feed, 1 / shunt if shunt else math.inf,
                       self.saturation, self.emission, pair=self.pair)
        scale = self.scale if "scale" in edits else 1.
        current = ((va - self.vin) * feed - self.vin * bypass) / scale
        targets = {
            "va": Target(va, "V", 1e-8),
            "iv": Target(current, "A", 1e-11 + 1e-8 * (feed + bypass) / scale),
        }
        ref = "g" if "shift" in edits else "0"
        cards = [f"V1 in {ref} {self.vin}"]
        if "shift" in edits:
            cards.append(f"Vcm g 0 {self.offset}")
        if "island" in edits:
            cards.extend([f"V2 iso 0 {self.island}", "Rx iso tap 10k", "Ry tap 0 10k"])
        if self.saturation:
            cards += [f".model dmod d (is={self.saturation / scale} n={self.emission})",
                      f"D1 a {ref} dmod"]
            if self.pair:
                cards.append(f"D2 {ref} a dmod")
        for i, ((p, q), g) in enumerate(self.conductances(edits).items()):
            p = ref if p == "0" else p
            q = ref if q == "0" else q
            r = scale / g
            if "split" in edits:
                cards.extend([f"R{i}a {p} m{i} {0.375*r}", f"R{i}b m{i} {q} {0.625*r}"])
            else:
                cards.append(f"R{i} {p} {q} {r}")
        if "shuffle" in edits:
            random.Random(self.seed).shuffle(cards)
        probe = "v(a,g)" if ref == "g" else "v(a)"
        cards += [".op", f".measure va {probe}", ".measure iv i(V1)", ".end"]
        return Case(f"seed {self.seed} {' '.join(edits) or 'control'}",
                    "\n".join(cards) + "\n", targets)


def generate(seed: int) -> tuple[Mesh, tuple[str, ...]]:
    rng = random.Random(seed)
    nodes = tuple(f"n{i}" for i in range(rng.randint(1, 6)))
    path = ("in", *nodes, "a")
    pairs = list(zip(path, path[1:]))
    # Add bridges, shunts and parallel paths to an always connected spine.
    for p, q in combinations((*path, "0"), 2):
        if rng.random() < 0.22:
            pairs.append((p, q))
    edges = tuple((p, q, 10 ** rng.uniform(-5, -2)) for p, q in pairs)
    vin = rng.choice((-1, 1)) * rng.uniform(0.1, rng.choice((5, 1000)))
    kind = rng.choice(("resistor", "single", "pair"))
    saturation = 0. if kind == "resistor" else 10 ** rng.uniform(-16, -9)
    mesh = Mesh(seed, nodes, edges, vin, saturation, rng.uniform(0.9, 2.2), kind == "pair",
                rng.choice((-1000., -10., 5., 100.)), rng.choice((0.01, 10., 100.)),
                rng.choice((-500., 100., 500., 1000.)))
    edits = ("shift", "island", "scale", "split", "shuffle")
    return mesh, nodes + tuple(e for e in edits if rng.random() < 0.5)
