"""Check the Python Jacobian interface against both solver entry points."""
from array import array
from math import isclose
from pathlib import Path
import random
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "python"))
from mirch import CaseError, Circuit, Differentiable, NativeError


def compare(deck, parameters, outputs, vectors, experiment=None, invalid=None):
    def session(**options):
        return Differentiable(deck, parameters, outputs, experiment=experiment, **options)

    with session(mirch=sys.argv[1]) as stream, session(backend="native", library=sys.argv[2]) as native:
        if invalid:
            for sim, exceptions in ((stream, (CaseError, ValueError)), (native, (NativeError,))):
                try:
                    sim(invalid)
                except exceptions:
                    assert not sim.derivative_scope
                else:
                    raise AssertionError(f"{invalid} unexpectedly produced a Jacobian")
        for x in vectors:
            buf = array("d", x)
            values, jacobian = stream(buf)
            y, jac = native(buf)
            assert tuple(buf) == tuple(x)
            for ref, actual in zip((values, *jacobian), (y, *jac), strict=True):
                for a, b in zip(ref, actual, strict=True):
                    assert isclose(a, b, rel_tol=5e-12), (x, ref, actual)


if __name__ == "__main__":
    rng = random.Random(1234)
    divider = (Circuit().voltage("V1", "in", 0, 1).resistor("R1", "in", "out", "1k")
               .resistor("R2", "out", 0, "2k").op().measure("v", "v(out)").measure("i", "i(V1)"))
    compare(divider, ["r2.r", "R1.r"], {"i": "A", "v": "V"},
            [(rng.uniform(10, 1e5), rng.uniform(10, 1e5)) for _ in range(50)], invalid=[0, 1])
    path = ROOT / "examples/filter.mi"
    inputs = {"dut.r": "Ohm", "dut.c": "F"}
    compare(path, inputs, {"lag": "deg", "amplitude": "V"},
            [(rng.uniform(100, 5000), rng.uniform(1e-10, 5e-9)) for _ in range(50)], "bandwidth")
    compare(path, inputs, {"rise": "s", "energy": "J"},
            [[1000, 1e-9], [800, 2e-9]], "charge", invalid=[1e4, 1e-9])
