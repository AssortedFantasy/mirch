"""Test Python report selection, freezing, protocol errors and independent predictions."""

from copy import deepcopy
import math
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
MIRCH = Path(sys.argv[1]).absolute()
sys.path.insert(0, str(ROOT / "python"))
from mirch import CaseError, WorkerError, ask_many, study
from mirch._worker import validate_reply


class ReportTest(unittest.TestCase):
    def test_checked_mixed(self):
        with tempfile.TemporaryDirectory() as folder:
            deck = Path(folder) / "filter copy.mi"
            deck.write_bytes((ROOT / "examples/filter.mi").read_bytes())
            with study(deck, mirch=MIRCH, experiment="bandwidth", record=True) as base:
                active = base.edit("dut.r", "2kOhm")
                known = active.ask()
                deck.unlink()
                noise = active.noise("drive", observe="amplitude",
                                     band=("1Hz", "10kHz", 17), contributors=True)
                passive = active.edit("drive.ac", "0V")
                report = passive.ports("out,0,2kOhm", freq=["10kHz", "1Hz", "10kHz"])
                rows = list(ask_many([active.bias("dut.feed"), active.ports("out,0,2kOhm"),
                                      noise, report, active, base.bias(), base]))
                bias, failure, spectrum, waves, again, full, original = rows
                self.assertEqual(list(bias.row["devices"]), ["dut.feed"])
                self.assertNotIn("nodes", bias.row)
                self.assertEqual(full.row["nodes"]["out"], 0)
                self.assertEqual((failure.solve, failure.code), ("not_run", "E_PORT_DRIVE"))
                self.assertEqual(spectrum.row["sources"], ["dut.feed"])
                trace = spectrum.row["results"]["amplitude"]
                self.assertEqual(len(trace["points"]), 17)
                self.assertTrue(math.isclose(trace["input_rms"]**2,
                                             4 * 1.380649e-23 * 300.15 * 2000 * 9999))
                self.assertEqual(spectrum.status("amplitude"), "ok")
                self.assertEqual([hz for hz, _ in waves.s(1, 1)], [10000, 1, 10000])
                for hz, s11 in waves.s(1, 1):
                    b = 1j * math.tau * hz * 2e-6
                    self.assertLess(abs(s11 + b/(2+b)), 1e-14)
                self.assertEqual(known.row["results"], again.row["results"])
                self.assertNotEqual(original.row["results"], again.row["results"])
                for item in rows:
                    self.assertEqual(item.row["record"]["inputs"], known.row["record"]["inputs"])
                with self.assertRaises(ValueError):
                    waves.s(1, 0)
                with self.assertRaises(ValueError):
                    spectrum.value("amplitude", "V")
                with self.assertRaises(CaseError):
                    active.bias("missing").ask()
                with self.assertRaises(CaseError):
                    active.noise("drive").ask()  # includes a phase probe
                self.assertEqual(active.ask().row["results"], known.row["results"])

    def test_parallel_mixed(self):
        for recorded in (False, True):
            with study(ROOT / "examples/filter.mi", mirch=MIRCH,
                       experiment="bandwidth", record=recorded) as ac:
                passive = ac.edit("drive.ac", "0V")
                requests = [ac.noise("drive", observe="amplitude"), ac.bias("dut.feed"),
                            ac.ports("out,0,1kOhm"), passive.ports("out,0,1kOhm"), ac]
                parallel = list(ask_many(requests, jobs=3))
                self.assertEqual([r.row["case"] for r in parallel], list("12345"))
                self.assertEqual(parallel[2].code, "E_PORT_DRIVE")
                self.assertLess(abs(parallel[3].s(1, 1)[0][1] - (-.2-.4j)), 1e-14)
                for a, b in zip(parallel, ask_many(requests), strict=True):
                    for key in ("results", "points", "status", "solve", "devices", "error"):
                        self.assertEqual(a.row.get(key), b.row.get(key))
                    self.assertEqual("record" in a.row, recorded)

    def test_link(self):
        with study(ROOT / "tests/ports/line.cir", mirch=MIRCH, generic=True) as base:
            matched = base.ports("tx,0,75", "rx,0,75", linear=("250Meg", "1G", 4))
            bad, response = ask_many([base.ports("tx,0,0"), matched])
            self.assertIsInstance(bad, CaseError)
            self.assertEqual([f for f, _ in response.s(2, 1)], [250e6, 500e6, 750e6, 1e9])
            for (_, actual), expected in zip(response.s(2, 1), [-1j, -1, 1j, 1], strict=True):
                self.assertLess(abs(actual-expected), 1e-14)
            with self.assertRaises(ValueError):
                base.ports("tx,0,75", freq=[], linear=("250Meg", "1G", 4))
            with self.assertRaises(ValueError):
                base.ports("tx,0,75", freq=[])

    def test_noise(self):
        with study(ROOT / "bench/noise/skew.cir", mirch=MIRCH, record=True) as base:
            pair = base.noise(differences=[("LEFT", "right", "0"), ("left", "right", "150n")])
            samples = pair.ask().row["differences"]
            self.assertLess(samples[1]["rms"], 24e-6)
            self.assertGreater(samples[0]["rms"], 24e-6)
        with tempfile.TemporaryDirectory() as folder:
            deck = Path(folder) / "bridge.cir"
            deck.write_text("""V1 in 0 0 ac 1
R1 in a 1k
R2 a 0 2k
R3 in b 2k
R4 b 0 4k
.ac freq=1
.measure diff v(a,b) mag
.measure single v(a) mag
""")
            with study(deck, mirch=MIRCH, record=True) as base:
                noise = base.noise("v1", band=(1, 10, 2), cross=[("single", "diff")])
                balanced, edited = ask_many([noise, noise.edit("R4.r", "3k")])
                self.assertFalse(balanced.complete)
                self.assertTrue(edited.complete)
                self.assertEqual(balanced.status("diff"), "zero_gain")
                diff = balanced.row["results"]["diff"]
                self.assertIsNone(diff["input_rms"])
                self.assertTrue(math.isclose(diff["output_rms"]**2, 4*1.380649e-23*300.15*2000*9))
                self.assertEqual(len(balanced.row["cross"]), 1)

    def test_corrupt_reply(self):
        path = ROOT / "examples/filter.mi"
        with study(path, mirch=MIRCH, experiment="bandwidth", record=True) as base:
            noise = base.noise("drive", observe="amplitude").ask()
            for kind in ("overrides", "analysis", "units", "empty"):
                row = deepcopy(noise.row)
                if kind == "units":
                    row["results"]["amplitude"]["unit"] = "A"
                elif kind == "empty":
                    row["results"]["amplitude"]["points"] = []
                else:
                    row["record"]["request"][kind] = ["bad"]
                with self.assertRaises(WorkerError):
                    validate_reply(row, "1", str(path), ["--experiment", "bandwidth", "--noise",
                                   "--input", "drive", "--observe", "amplitude"], "bandwidth", True)


def check():
    tests = unittest.defaultTestLoader.loadTestsFromTestCase(ReportTest)
    if not unittest.TextTestRunner().run(tests).wasSuccessful():
        raise SystemExit(1)
