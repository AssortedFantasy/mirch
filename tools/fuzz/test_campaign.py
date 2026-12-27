"""Self-checks for the comparisons, independent of any Mirch build."""

import math
import unittest

from .campaign import minimize
from .gen import Mesh, generate
from .oracles import Case, Target, hb_targets, load_line
from .runner import compare


class CampaignTests(unittest.TestCase):
    def test_star_and_parallel(self):
        # A 2-ohm, 3-ohm divider drives an unloaded probe through 6 ohms.
        mesh = Mesh(0, ("n",), (("in", "n", 0.25), ("n", "in", 0.25),
                               ("n", "0", 1 / 3), ("n", "a", 1 / 6)),
                    3, 0, 1, False, 100, 10, 500)
        self.assertAlmostEqual(mesh.case().targets["va"].value, 1.8)
        self.assertAlmostEqual(mesh.case().targets["iv"].value, -0.6)
        changed = mesh.case(("n", "scale", "split", "island", "shift", "shuffle"))
        self.assertAlmostEqual(changed.targets["va"].value, 1.8)
        self.assertAlmostEqual(changed.targets["iv"].value, -0.06)
        self.assertIn("v(a,g)", changed.deck)

    def test_load_line(self):
        # Choose the supply to force exactly 0.75 V into a single diode.
        v = 0.75
        current = 1e-14 * math.expm1(v / (300.15 * 1.380649e-23 / 1.602176634e-19))
        self.assertAlmostEqual(load_line(v + 1000 * current, 1000, math.inf, 1e-14, 1,
                                         pair=False), v)
        self.assertAlmostEqual(load_line(1000, 1200, 2000, 1e-14, 1),
                               -load_line(-1000, 1200, 2000, 1e-14, 1))

    def test_hb_integral(self):
        # Independent midpoint quadrature of the terminal current.
        n = 16384
        cosine = [math.cos((k + 0.5) * math.tau / n) for k in range(n)]
        current = [-89 / 2 * max(0., 0.332 + 0.427*c - 0.5366)**2 for c in cosine]
        target = hb_targets(89)
        self.assertAlmostEqual(target["dc"].value, math.fsum(current) / n, delta=1e-10)
        h1 = abs(math.fsum(i * c for i, c in zip(current, cosine))) * 2 / n
        self.assertAlmostEqual(target["h1"].value, h1, delta=1e-10)

    def test_reduction_preserves_cause(self):
        mesh, edits = generate(3)
        self.assertEqual((mesh, edits), generate(3))
        edits = ("n0", "n1", "shift", "split", "shuffle")
        reduced = minimize(edits, lambda e: "shift" in e and "n0" in e)
        self.assertEqual(reduced, ("n0", "shift"))
        self.assertEqual(mesh.case(reduced).targets, mesh.case(edits).targets)

    def test_bad_results(self):
        case = Case("check", "", {"v": Target(0.5, "V", 1e-8)})
        result = {"solve": "ok", "status": "ok", "results": {}}
        self.assertEqual(compare(case, result, 0)[0], "missing.v")
        item = {"status": "ok", "unit": "V", "value": 0.5}
        result["results"]["v"] = item
        self.assertIsNone(compare(case, result, 0))
        self.assertEqual(compare(case, result, 1)[0], "status")
        for change in [{"status": "missing"}, {"unit": "A"}, {"value": 0.6},
                       {"value": math.inf}, {"value": math.nan}, {"value": True}]:
            result["results"]["v"] = item | change
            self.assertIsNotNone(compare(case, result, 0))
