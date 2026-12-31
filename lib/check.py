"""End-to-end checks of the in-process interface, independent of the CLI."""
from array import array
from concurrent.futures import ThreadPoolExecutor
import math
from pathlib import Path
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
from mirch import Circuit, NativeError, NativeSession


def close(a, b, rel=1e-11):
    assert len(a) == len(b) and all(math.isclose(x, y, rel_tol=rel)
                                    for x, y in zip(a, b)), (a, b)


def fails(fn, code=None):
    try:
        fn()
    except NativeError as e:
        assert (code is None or e.code == code) and e.message, e
        return e.message
    else:
        raise AssertionError("expected an error")


def constructed():
    c = (Circuit().voltage("V1", "in", 0, 1).resistor("R1", "in", "out", "1k")
         .resistor("R2", "out", 0, "2k").op().measure("v", "v(out)"))
    with NativeSession(c, ["R2.r", "R1.r"], {"v": "V"}) as f:
        y, jac = f.evaluate([2000, 1000])
        close(y, [2/3])
        close(jac, [1/9000, -2/9000])


def divider(folder):
    path = folder / "test.cir"
    include = folder / "source.inc"
    include.write_text("V1 in 0 3\n")
    path.write_text('.include "source.inc"\nRtop in out 1k\nRbot out 0 2k\n'
                    '.measure out v(out)\n.measure current i(V1)\n.op\n')
    with NativeSession(path, ("Rbot.r", "Rtop.r"), ("current", "out")) as s:
        include.write_text("V1 in 0 7\n")
        path.unlink()
        values, gradients = s.evaluate(array("d", (2000, 1000)))
        assert "shared physical adjoint" in s.derivative_scope
        close(values, [-.001, 2])
        close(gradients, [3/9e6, 3/9e6, 3/9000, -6/9000])
        assert s.output_units == ("A", "V") and s.parameter_units == ("Ohm", "Ohm")
        fails(lambda: s.evaluate([2000, -1]))
        fails(lambda: s.evaluate(array("d", [math.nan, 1])), "E_ARGUMENT")
        for bad in ([True, 1], [1+1j, 2], [math.nan, 1]):
            try:
                s.evaluate(bad)
            except ValueError:
                pass
            else:
                raise AssertionError(f"accepted {bad}")
        close(s.evaluate([1e3, 2e3], jacobian=False)[0], [-.001, 1])
        close(s.evaluate([2e3, 1e3])[1], gradients)

        def trial(k):
            return s.evaluate([k, 1000])[0][1]

        with ThreadPoolExecutor(4) as pool:
            close(list(pool.map(trial, range(200, 300))), [3*k/(1000+k) for k in range(200, 300)])
    s.close()
    fails(lambda: s.evaluate([1, 1]), "E_SESSION")

    path.write_text('.param a=1k\nV1 x 0 1\nR1 x y {2*a}\nR2 y 0 1k\n.measure out v(y)\n.op\n')
    with NativeSession(path, ["a"], ["out"]) as s:
        close(s.evaluate([2000])[1], [-8e-5], 1e-8)
        assert "numerical" in s.derivative_scope
        close(s.evaluate([1000])[0], [1/3])
    # A literal alias and a device field can share an adjoint. One more
    # dependency in the source law changes the mathematical derivative.
    for dependent in (False, True):
        drive = "{top/1000}" if dependent else "1"
        path.write_text(f".param top=1k bottom=2k\nV1 x 0 {drive}\n"
                        "R1 x y {top}\nR2 y 0 {bottom}\n.measure out v(y)\n.op\n")
        with NativeSession(path, ["bottom", "top"], ["out"]) as s:
            y, jac = s.evaluate([2000, 1000])
            close(y, [2/3])
            close(jac, [1/9000, 4/9000 if dependent else -2/9000], 1e-8)
            assert ("shared physical adjoint" in s.derivative_scope) != dependent
            assert ("numerical" in s.derivative_scope) == dependent
    path.write_text("V1 x 0 ac 1\nR1 x 0 1k\n.ac dec 2 1 100\n.measure out vm(x)\n")
    fails(lambda: NativeSession(path, ["R1.r"], ["out"]), "E_ANALYSIS")


def checked():
    deck = ROOT / "examples/filter.mi"
    with NativeSession(deck, {"dut.r": "Ohm", "dut.c": "F"},
                       {"lag": "deg", "amplitude": "V"}, experiment="bandwidth") as s:
        values, jac = s.evaluate([1000, 1e-9])
        close(values, [-45, 2**-.5])
        close(jac, [-90/math.pi/1e3, -90/math.pi/1e-9,
                    -2**-1.5/1e3, -2**-1.5/1e-9])
    fails(lambda: NativeSession(deck, {"dut.c": "pF"}, ["final"], experiment="charge"), "E_UNIT")
    with NativeSession(deck, ("dut.r", "dut.c"), ("rise", "energy"), experiment="charge") as s:
        y, jac = s.evaluate([1000, 1e-9])
        assert "shared physical adjoint" in s.derivative_scope
        close(y, [1e-6*math.log(9), 1e-9*(1-math.exp(-5))], 1e-5)
        close(jac, [1e-9*math.log(9), 1e3*math.log(9),
                    -5e-12*math.exp(-5), 1-6*math.exp(-5)], .001)
        fails(lambda: s.evaluate([1e5, 1e-9]), "E_MEASURE")
        close(s.evaluate([1000, 1e-9])[0], y)


def waveform():
    with NativeSession(ROOT / "examples/filter.mi", ["dut.r", "dut.c"],
                       ["high", "charge_in"], experiment="charge") as f:
        p = [1000., 1e-9]
        fails(lambda: f.trace(p, max_rows=1), "E_TRACE")
        fails(lambda: f.trace(p, window=(2e-6, 1e-6)), "E_WINDOW")
        fails(lambda: f.trace(p, probes=["rise"]), "E_PROBE")
        hint = fails(lambda: f.trace(p, probes=["v(out)"]), "E_PROBE")
        assert "by name" in hint and "use low" in hint, hint
        uniform = f.trace(p, points=41, window=(1e-6, 3e-6))
        assert uniform.samples.shape == (41, 3)
        for k, t in enumerate(uniform.column("time")):
            assert abs(t-(1+.05*k)*1e-6) < 2e-21
            assert abs(uniform.samples[k, 1]+math.exp(-t/1e-6)-1) < 1e-12
        for points in (0, 1, 18.5, True, 1_000_001):
            try:
                f.trace(p, points=points)
            except ValueError:
                continue
            raise AssertionError("accepted invalid grid point count")
        absent = f.trace([1e5, 1e-9])
        assert absent.statuses == ("ok", "no_crossing_in_window", "ok")
        wave = f.trace(p, window=(1e-6, 4e-6))
        assert wave.samples.readonly and wave.samples.shape[1] == 3
        assert wave.units == ("s", "V", "A") and wave.method
        time, v, current = (wave.column(name) for name in wave.columns)
        assert len(time)>1 and time[0]>=1e-6 and time[-1]<=4e-6
        for t, output, drive in zip(time, v, current):
            assert abs(output-(1-math.exp(-t/1e-6))) < 2e-6
            assert abs(output-1-1000*drive) < 1e-10
        # The second run neither truncates the previous trace nor allows
        # a missed event to masquerade as a number.
        close([absent.samples[-1, 1]], [1-math.exp(-.05)], 1e-5)
    try:
        import numpy as np
    except ImportError:
        pass
    else:
        with NativeSession(ROOT / "examples/filter.mi", ["dut.r", "dut.c"],
                           ["amplitude"], experiment="bandwidth") as f:
            try:
                f.evaluate(np.array([1e3 + 1e3j, 1e-9]))
            except ValueError:
                pass
            else:
                raise AssertionError("discarded reactance from a complex-valued edit")
        matrix = np.asarray(wave.samples)
        assert np.shares_memory(matrix, np.asarray(v))
        assert not matrix.flags.writeable
    del wave
    assert v[-1] == output
    if "matrix" in locals():
        del v, current, time
        assert matrix[-1, 1] == output
    with NativeSession(ROOT / "tests/power/driver.cir", [], ["heat", "work"]) as f:
        values, jac = f.evaluate([])
        assert len(values)==2 and len(jac)==0
        fails(lambda: f.trace([], points=33), "E_TRACE")
        wave = f.trace([])
        assert wave.units == ("s", "W", "W")
        close(wave.column("heat"), [.001]*wave.samples.shape[0])
        close(wave.column("work"), [-.001]*wave.samples.shape[0])


def models(module):
    """Two handles can use the same library. An unconfigured third must fail."""
    deck = ROOT / "models/osdi/bias.cir"
    def cmg(osdi=()):
        return NativeSession(deck, ("M1.nfin", "M1.l"), ("drain", "source"), osdi=osdi)
    x = [2., 30e-9]
    with cmg(module) as first, cmg(module) as second:
        y, jac = first.evaluate(x)
        close(y, [-y[1], -y[0]])
        close(jac[:2], [-a for a in jac[2:]])
        assert "shared physical adjoint" in first.derivative_scope
        assert "continuous fin count" in first.derivative_scope
        assert jac[0] < 0 and jac[1] > 0 and "numerical" in first.derivative_scope
        close(second.evaluate(x)[1], jac)
        def unconfigured():
            with cmg() as other:
                other.evaluate(x)
        fails(unconfigured)
        close(first.evaluate(x)[0], y)
    with NativeSession(ROOT / "models/bsim4/mirror.cir", ("Mref.w", "Mout.w"), ("drain",)) as s:
        x = [1e-6, 1e-6]
        _, jac = s.evaluate(x)
        for j in range(2):
            def shifted(delta):
                p = x.copy()
                p[j] += delta
                return s.evaluate(p, jacobian=False)[0][0]
            close([jac[j]], [(shifted(1e-10)-shifted(-1e-10))/2e-10], 1e-5)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as temp:
        divider(Path(temp))
    constructed()
    checked()
    waveform()
    if len(sys.argv) > 1:
        models(sys.argv[1])
