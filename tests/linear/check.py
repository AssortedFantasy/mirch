"""A finite pulse on a two-layer supply grid, with independent voltage bounds."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'bench/linear'))
from script import run

binary = Path(sys.argv[1] if len(sys.argv) > 1 else 'out/mirch')
for mode in ('cold', 'edit'):
    # run() also checks the bounds from the disjoint cuts and direct path.
    values, = run(binary, 'planes', 24, mode)['values']
    if not (values['minimum'] < .965 if mode == 'cold' else values['minimum'] > .965):
        raise AssertionError(f"wrong {mode} decision at 965 mV: {values}")
    # The pulse takes 72 pC. Allow for charge still stored at 2 ns
    # and for interpolation and quadrature on the accepted step grid.
    if not abs(values['charge'] + 72e-12) < .2e-12:
        raise AssertionError(f"wrong {mode} supply charge: {values}")
