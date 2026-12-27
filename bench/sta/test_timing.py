"""Exercise the timing handoff without a PDK. Pass --sta for an actual reader test."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import timing


def synthetic(cell, pin, edge, slew, load):
    # Affine functions make every interpolation in the interior predictable.
    base = slew/2 + load
    return dict(delay=base + 20*(edge == 'rise') + 5*(pin == 'B'),
                slew=base + 30*(pin == 'B'))


CAPS = {'inv': {'A': 2}, 'nand2': {'A': 2, 'B': 3}}
POINTS = {key: synthetic(*key) for key in timing.POINTS}
EXPECTED = {'U1/Y': (8, 55.5, 43, 43), 'U2/Y': (11, 38.75, 58.75, 101.75)}
LOG = '''0.008 0.05550 0.04300 0.04300 v U1/Y (NAND2)
0.011 0.03875 0.05875 0.10175 ^ U2/Y (INV)
      0.03875 0.00000 0.10175 ^ y (out)
'''


class TestTiming(unittest.TestCase):
    def test_interpolation(self):
        # x sets the largest delay, z the largest slew at U1/Y.
        expected = timing.expected(POINTS, CAPS, 'A', 'xz', 11, 'rise')
        for name, row in EXPECTED.items():
            for actual, want in zip(expected[name], row, strict=True):
                self.assertAlmostEqual(actual, want)
        with self.assertRaisesRegex(ValueError, 'outside characterized'):
            timing.expected(POINTS, CAPS, 'A', 'x', 19, 'rise')

    def test_incomplete_table(self):
        grid = POINTS.copy()
        key, _ = grid.popitem()
        with self.assertRaisesRegex(ValueError, 'incomplete'):
            timing.liberty(grid, CAPS)
        grid[key] = dict(delay=1, slew=float('nan'))
        with self.assertRaisesRegex(ValueError, 'invalid timing'):
            timing.liberty(grid, CAPS)

    def test_report(self):
        self.assertAlmostEqual(timing.read_path(LOG, EXPECTED, 'rise'), 101.75)
        for bad in [LOG + LOG, 'Warning: test\n'+LOG, '[ERROR STA] bad\n'+LOG,
                    LOG.replace('0.011', '11'),
                    LOG.replace('^ y', 'v y'), LOG.replace('v U1/Y', '^ U1/Y')]:
            with self.assertRaises(ValueError):
                timing.read_path(bad, EXPECTED, 'rise')


def check_reader(sta):
    with TemporaryDirectory() as work:
        folder = Path(work)
        lib = folder/'cells.lib'
        lib.write_text(timing.liberty(POINTS, CAPS))
        for pin in 'AB':
            (folder/f'{pin}.v').write_text(timing.verilog(pin))
            for launch in ('x', 'z', 'xz'):
                timing.analyze(sta, folder, pin, launch, 11, 189, POINTS, CAPS)
        # Move one input-slew knot in the file, leaving the measurements intact.
        lib.write_text(lib.read_text().replace('0.06, 0.1,', '0.05, 0.1,'))
        with unittest.TestCase().assertRaisesRegex(ValueError, 'cap/slew/delay/arrival'):
            timing.analyze(sta, folder, 'A', 'x', 11, 189, POINTS, CAPS)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sta', type=Path, help='optional path to OpenSTA')
    args = parser.parse_args()
    if args.sta:
        check_reader(args.sta.absolute())
    unittest.main(argv=[__file__])
