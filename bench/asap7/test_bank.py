"""Fast generation and grading checks without a process install."""
import unittest

from bench.asap7 import bank


class Checkerboard(unittest.TestCase):
    def test_shape(self):
        for n in (3, 24, 224):
            lines = bank.deck(n, range(n), "bdf").splitlines()
            self.assertEqual(sum(line.startswith('M') for line in lines), 96*n)
            self.assertEqual(sum(line.startswith('R') for line in lines), 30*n)
            self.assertEqual(sum(line.startswith('C') for line in lines), 32*n)
            self.assertEqual(sum(" wl " in line for line in lines), 2*n+1)
            self.assertEqual(sum("delvto=" in line for line in lines), 2*(n//2+1))

    def test_checks_hold_and_disturbance(self):
        def v(volts):
            return dict(unit="V", status="ok", value=volts)

        # Last column in a three-column bank. Q (left) starts low, then
        # flips. The signed sense and peak alone cannot prove retention.
        values = dict(peak2=v(.77), before2=v(.77), sense2=v(-.063))
        for i in range(16):
            high = i % 2 == 0 or i == 15
            values[f"l2x{i}"] = v(.77 if high else 0)
            values[f"r2x{i}"] = v(0 if high else .77)
            if i != 15:
                values[f"idle2x{i}"] = v(.77)
        bank.column(dict(results=values), 2, 3)
        for name, bad in (("l2x15", v(0)), ("r2x0", v(.77)), ("idle2x1", v(-.1)),
                          ("before2", v(.2)), ("peak2", v(float("nan"))),
                          ("sense2", dict(unit="V", status="missing", value=0))):
            with self.subTest(name=name), self.assertRaises(ValueError):
                bank.column(dict(results={**values, name: bad}), 2, 3)


if __name__ == "__main__":
    unittest.main()
