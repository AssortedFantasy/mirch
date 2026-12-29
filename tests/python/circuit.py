"""Independent sampled-voltage, active-device and library checks for Circuit."""

import math
from pathlib import Path

from mirch import CaseError, Circuit, study
from sampler import sampler


def check(test, mirch):
    circuit = sampler()
    with study(circuit, mirch=mirch, record=True) as base:
        # Only a new study sees subsequent additions, even before the first ask.
        circuit.measure("initial", "v(pad) at=0")
        with test.assertRaises(CaseError):
            base.edit("Rdrive.r", -1).ask()
        for r in (1000, 680):
            trial = base.edit("Rdrive.r", r)
            result = trial.ask()
            test.assertNotIn("initial", result.row["results"])
            # Thevenin step and dV/dR. The source also supplies the shunt load.
            c, t, load = 100e-12, 500e-9, 100e3
            final = load / (r + load)
            tau = c * r * final
            exp = math.exp(-t / tau)
            sample = final * (1 - exp)
            charge = c * sample + final / load * (t - tau * (1 - exp))
            slope = -sample / (r + load) - final * exp * t / (c * r**2)
            test.assertAlmostEqual(result.value("sample", "V"), sample, delta=2e-7)
            test.assertAlmostEqual(result.value("charge", "C"), -charge, delta=1e-16)
            derivative = trial.sensitivity("Rdrive.r").ask().derivative("sample", "Rdrive.r", "V")
            test.assertAlmostEqual(derivative, slope, delta=2e-10)
    with circuit.materialize() as temporary:
        test.assertEqual(temporary.read_text(), circuit.netlist())
    test.assertFalse(temporary.exists())
    path = circuit.write("export.cir")
    with test.assertRaises(FileExistsError):
        circuit.write(path)
    with Circuit.from_file(path).study(mirch=mirch) as design:
        test.assertEqual(design.ask().value("initial", "V"), 0)

    mos = (Circuit().voltage("Vd", "d", 0, 1).voltage("Vg", "g", 0, .8)
           .model("n", "nmos", level=1, vto=.4, kp="200u")
           .mosfet("M1", "d", "g", 0, 0, "n", w="1.5u", l="250n")
           .op().measure("load", "i(Vd)"))
    with mos.study(mirch=mirch) as design:
        # I(Vd) = -kp * W/L * (Vgs - Vth)^2 / 2 in saturation.
        result = design.sensitivity("M1.w").ask()
        test.assertAlmostEqual(result.value("load", "A"), -96e-6)
        test.assertAlmostEqual(result.derivative("load", "M1.w", "A"), -64)

    library = Path("tap corners.lib")
    library.write_text(".lib slow\n.subckt tap hi lo scale=1\nR1 hi lo {scale*1k}\n"
                       ".ends tap\n.endl slow\n")
    tap = (Circuit().include(library, section="slow").current("Iin", 0, 1, "1m")
           .instance("X1", [1, 0], "tap", scale=2)
           .behavioral("B1", "out", 0, voltage="2 * v(1)").op().measure("y", "v(out)"))
    with tap.study(mirch=mirch) as design:
        test.assertEqual(design.ask().value("y", "V"), 4)
    Path("nested").mkdir()
    nested = Path("nested/tap.cir")
    nested.write_text(tap.netlist().replace(str(library.absolute()), "../tap corners.lib"))
    opened = Circuit.from_file(nested)
    with opened.study(mirch=mirch) as design:
        test.assertEqual(design.ask().value("y", "V"), 4)
    with test.assertRaises(ValueError):
        opened.op()
    inline = (Circuit().subcircuit("* local tap\n.SUBCKT tap a b\nR1 a b 2k\n.ENDS tap\n")
              .instance("X1", (1, 2), "tap").instance("X2", (2, 0), "tap")
              .current("I1", 0, 1, "1m").op())
    with inline.study(mirch=mirch) as design:
        test.assertEqual(design.ask(y="v(1)").value("y", "V"), 4)
    with test.assertRaises(ValueError):
        Circuit().subcircuit(".subckt broken a b\nR1 a b 1k")

    with Circuit.from_file(test.deck).study(mirch=mirch, experiment="attached") as design:
        test.assertAlmostEqual(design.ask(source="mag(tone.v(src))").value("source", "V"), .7)

    # At the pole, |H|=1/√2 and d|H|/dR = −1/(R√8).
    lowpass = (Circuit().param("size", 1000).voltage("Vin", 1, 0, ac=1)
               .resistor("R1", 1, 2, "{size}").capacitor("C1", 2, 0, "1n")
               .ac(1e6 / math.tau).measure("gain", "v(2) mag"))
    with lowpass.study(mirch=mirch) as base:
        answer = base.sensitivity("size").ask()
        test.assertAlmostEqual(answer.value("gain", "V"), 1 / math.sqrt(2))
        test.assertAlmostEqual(answer.derivative("gain", "size", "V"), -1e-3 / math.sqrt(8))

    for bad in (True, float("inf"), float("nan"), "1k\n.end"):
        with test.assertRaises(ValueError):
            Circuit().resistor("R1", 1, 0, bad)
    with test.assertRaises(ValueError):
        Circuit().capacitor("R1", 1, 0, "1p")
    with test.assertRaises(ValueError):
        circuit.write("wrong.mi")
