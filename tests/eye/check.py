"""Cross-check scheduled strobes against an affine signal in both dialects."""

from pathlib import Path
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "python"))
from mirch import CaseError, ask_many, study
from mirch.eye import Eye


def check(deck, probe):
    eye = Eye(probe, "0101", ui=.5e-9, first=(.5e-9, 0.))
    with study(deck, mirch=sys.argv[1], record=True) as design:
        a, b = ask_many([design, design], probes=eye.probes)
        assert eye.read(a) == eye.read(b)
        late, early = eye.read(a)
        assert late.first == .5e-9 and early.first == 0
        assert (late.lowest_one, late.highest_zero) == (1, 2)
        assert abs(late.height + .25) < 1e-12
        assert max(abs(v - i/4) for i, v in enumerate(early.samples)) < 1e-12
        other = Eye(probe, "0101", ui=.5e-9, first=(.25e-9,))
        try:
            other.read(a)
        except KeyError:
            pass
        else:
            raise AssertionError("accepted the wrong sample clock")
        try:
            design.ask(**Eye(probe, "01", ui=1e-9, first=(4e-9,)).probes)
        except CaseError:
            pass
        else:
            raise AssertionError("accepted a sample after stop")


for bits, period, first in (("00", 1, (0,)), ("10", 0, (1,)), ("10", 1, ()),
                            ("01", 1, (-1,)), ("01", 1e-24, (1,))):
    try:
        Eye("v(out)", bits, ui=period, first=first)
    except ValueError:
        continue
    raise AssertionError((bits, period, first))

with TemporaryDirectory() as root:
    path = Path(root) / "ramp.cir"
    path.write_text("V1 x 0 pwl(0 0 2n 1)\nR1 x 0 1k\n.tran to=2n\n.end\n")
    check(path, "v(x)")
    check(ROOT / "tests/meter/trip.mi", "step.v(x)")
