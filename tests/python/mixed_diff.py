"""Compare mixed BSIM4 and BSIM-CMG Jacobians with independent, fresh transient edits."""
import argparse
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "python"))
from mirch import Differentiable, study


DECK = ROOT / "models/mixed/buffer.cir"
INPUTS = {"Mfn.nfin": 3., "Mbp.w": 2e-6}
OUTPUTS = {"driver_fall": "s", "output_rise": "s"}


def forward(args, name, value):
    with study(DECK, mirch=args.mirch, osdi=args.osdi, generic=True) as design:
        # Let the perturbed trajectory choose its own steps within the same method.
        answer = design.edit(name, value).edit("tran.method", "sdirk2").ask()
        return tuple(answer.value(key, unit) for key, unit in OUTPUTS.items())


def check(args):
    with Differentiable(DECK, tuple(INPUTS), OUTPUTS, mirch=args.mirch, osdi=args.osdi) as stream:
        y, jac = stream(INPUTS.values())
        assert "continuous fin count" in stream.derivative_scope[0]
        assert all("numerical" in entry for entry in stream.derivative_scope)
    if args.library:
        with Differentiable(DECK, tuple(INPUTS), OUTPUTS, backend="native",
                            library=args.library, osdi=args.osdi) as native:
            values, rows = native(INPUTS.values())
            assert "numerical" in native.derivative_scope[0]
        for ref, actual in zip((y, *jac), (values, *rows), strict=True):
            for a, b in zip(ref, actual, strict=True):
                assert math.isclose(a, b, rel_tol=1e-8), (ref, actual)

    for j, (key, value) in enumerate(INPUTS.items()):
        h = value * .001
        lo, hi = (forward(args, key, value + d) for d in (-h, h))
        for i, name in enumerate(OUTPUTS):
            numerical = (hi[i] - lo[i]) / (2*h)
            assert math.isclose(jac[i][j], numerical, rel_tol=.002), (key, name, jac[i][j], numerical)
    # A continuous derivative cannot establish the delay at the next legal fin count.
    extra = forward(args, "Mfn.nfin", 4)
    assert extra[1] > y[1] and jac[1][0] > 0, (extra, y, jac)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mirch", type=Path)
    cli.add_argument("osdi", type=Path)
    cli.add_argument("--library", type=Path)
    check(cli.parse_args())
