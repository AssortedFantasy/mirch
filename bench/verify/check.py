"""Regression tests for the verifier itself. No simulator or external models needed."""
import contextlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import audit
import benchmark
import runner
import sensor_compare
import sharing
import weak_ac


class Verifier(unittest.TestCase):
    def test_invalid_values(self):
        for text in ('{"x":1,"x":2}', '{"x":NaN}', '{"x":1e999}', "[]", "broken"):
            with self.assertRaises(ValueError):
                runner.parse_rows(text)
        row = dict(status="ok", solve="ok", results={"x": dict(value=1, unit="A", status="ok")})
        with self.assertRaises(ValueError):
            runner.values(row, {"x": "V"})
        row["results"]["x"]["value"] = False
        with self.assertRaises(ValueError):
            runner.values(row)

    def test_incomplete_trace(self):
        for points in ([], [[0, 0], [0.99, 1]], [[0, 0], [1, 1], [1, 1]],
                       [[0, 0], [1]], [[0, 0], [1, float("nan")]]):
            with self.assertRaises(ValueError):
                runner.checked_wave(["time", "x"], points, ["x"], 1.0)
        with self.assertRaises(ValueError):
            runner.checked_wave(["time", "y"], [[0, 0], [1, 1]], ["x"], 1.0)
        with self.assertRaises(ValueError):
            runner.wave_crossing([0, 1], [0, 0], .5, "rise")

    def test_bad_first_repetition(self):
        def sample():
            return dict(values=dict(output=next(data)))

        data = iter([2e-3, 0])
        result = benchmark.sweep([("candidate", "trial", sample, ())], 2,
                                 dict(output=0), dict(output=1e-3))
        self.assertFalse(result["passed"])
        self.assertFalse(result["pareto_frontier"])
        self.assertEqual(result["points"][0]["score"], 2)

    def test_missing_external_data(self):
        result = benchmark.sweep([
            ("candidate", "default", lambda: dict(values={"x": 0}), ()),
            ("ngspice", "default", lambda: dict(values={}), ()),
        ], 1, dict(x=0), dict(x=1))
        self.assertTrue(result["candidate_passed"])
        self.assertFalse(result["comparison_complete"])
        self.assertFalse(result["passed"])

    def test_interior_edit(self):
        def row(i, v):
            obs = dict(x=dict(value=v, unit="V", status="ok"))
            return dict(case=f"r{i}", solve="ok", status="ok", results=obs, stats={})

        path = Path("base.cir")
        cases = [(path, ""), (path, "R1.r=4k"), (path, "")]
        batch = [row(0, 0), row(1, 1), row(2, 0)]
        with patch.object(benchmark, "run_mirch", side_effect=[
            (batch, None), ([row(0, 0)], None), ([row(1, 2)], None),
        ]):
            with self.assertRaisesRegex(ValueError, "Batch disagrees"):
                benchmark.lifecycle("mirch", [], cases)

    def test_audit_failure_propagates(self):
        with tempfile.TemporaryDirectory() as tmp:
            report = Path(tmp)/"audit.json"
            argv = ["audit.py", "audit", "--candidate", sys.executable,
                    "--repeats", "1", "--report", str(report)]
            with (patch.object(sys, "argv", argv), contextlib.redirect_stderr(io.StringIO()),
                  patch.object(benchmark, "audit_rc_filter", side_effect=TimeoutError("injected")),
                  patch.object(benchmark, "audit_linear", return_value=dict(passed=True)),
                  patch.object(benchmark, "audit_edits", return_value=dict(passed=True))):
                self.assertEqual(audit.main(), 1)
            result = json.loads(report.read_text())
            self.assertFalse(result["passed"])
            self.assertEqual(result["unmet"][0]["case"], "rc_filter")
            self.assertIn("injected", result["unmet"][0]["reason"])
            self.assertNotIn("mixed_buffer", result["audit"])
            self.assertTrue(any("ngspice" in msg for msg in result["skipped"]))


class CurrentSharing(unittest.TestCase):
    def test_critical_impedance(self):
        for c in (sharing.COLD, sharing.NOMINAL, sharing.Corner(85, 175, .35)):
            half = c.load_a/2
            h = 1e-6
            _, up = sharing.equilibrium(c, half+h)
            _, down = sharing.equilibrium(c, half-h)
            self.assertAlmostEqual((down-up)/(2*h), sharing.linear(c)["critical_ohm"], delta=1e-8)

    def test_stationary_split(self):
        c = sharing.COLD
        skew = .05
        r = sharing.rating(c, skew)
        t1, v1 = sharing.equilibrium(c, sharing.TRIP, sharing.MISMATCH)
        t2, v2 = sharing.equilibrium(c, c.load_a-sharing.TRIP)
        d, v = sharing.split((t1+t2)/2, (t1-t2)/2, c.load_a/2, r, skew)
        self.assertAlmostEqual(c.load_a/2+d, sharing.TRIP, delta=1e-12)
        self.assertAlmostEqual((v1+v2)/2, v, delta=1e-12)
        with self.assertRaises(ValueError):
            sharing.rating(c, .1)

    def test_common_voltage_error(self):
        c = sharing.COLD
        ref = sharing.linear(c)
        ac = dict(real=ref["real"], imag=ref["imag"])
        v1 = sharing.equilibrium(c, sharing.TRIP, sharing.MISMATCH)[1]
        v2 = sharing.equilibrium(c, c.load_a-sharing.TRIP)[1]
        with (patch.object(sharing, "simulate", return_value=ac),
              patch.object(sharing, "voltage", side_effect=[v1+.001, v2+.001])):
            self.assertFalse(sharing.screen(None, c)["passed"])

    def test_cold_impedance(self):
        t = sharing.COLD.ambient
        r = sharing.K*t/sharing.saturation(t)
        v, i = weak_ac.reference(0., 1e-22, .209, .209)
        self.assertAlmostEqual(v.real/(1e-22*(r+.209)/2), 1, delta=1e-12)
        self.assertEqual(v.imag, 0.)
        self.assertAlmostEqual(i.real/5e-23, 1, delta=1e-12)
        for dc, ac in weak_ac.BIASES:
            v1, i1 = weak_ac.reference(dc, ac, .209, 2000.)
            v2, i2 = weak_ac.reference(dc, ac, 2000., .209)
            self.assertLess(abs(v1/v2-1), 1e-12)
            self.assertLess(abs((i1+i2)/ac-1), 1e-12)

    def test_sensor_adapter(self):
        self.assertEqual(sensor_compare.parse_wave([["1", "2", "3"]]), complex(2, 3))
        for rows in ([], [[1, 2, 3], [1, 2, 3]], [[1, 2]], [[2, 4, 6]], [[1, "nan", "inf"]]):
            with self.assertRaises(ValueError):
                sensor_compare.parse_wave(rows)
        text, reference = sensor_compare.circuit("passive", 1e-15, True)
        self.assertIn("Vdrop bus p DC 0 AC", text)
        self.assertNotIn("R1 bus p", text)
        with patch.object(sensor_compare, "external", return_value=reference*1.01):
            result = sensor_compare.trial(None, "KLU", text, reference)
            self.assertFalse(result["passed"])
            self.assertAlmostEqual(result["relative_error"], .01)
        with patch.object(sensor_compare, "external", side_effect=TimeoutError("missing")):
            result = sensor_compare.trial(None, "KLU", text, reference)
            self.assertFalse(result["passed"])
            self.assertEqual(result["error"], "missing")

    def test_sensor_scaling(self):
        _, clamp = weak_ac.sensor("clamp", 1e-15)
        _, passive = weak_ac.sensor("passive", 1e-15)
        _, resistor = weak_ac.sensor("resistor", 1e-10)
        self.assertLess(abs(clamp/resistor*1e5-1), 1e-12)
        self.assertGreater(abs(clamp/passive-1), 1e-2)

    def test_bad_branch_current(self):
        dc, ac, r1, r2, probe = weak_ac.CASES["probe-1"]
        v, i = weak_ac.reference(dc, ac, r1, r2)
        data = dict(vr=v.real, vi=v.imag, ir=i.real*1.001, ii=i.imag)
        with patch.object(weak_ac, "simulate", return_value=data):
            result = weak_ac.check(None, dc, ac, r1, r2, probe)
            self.assertFalse(result["passed"])
            self.assertEqual(result["relative_errors"]["voltage"], 0.)

    def test_trip_status(self):
        row = dict(solve="ok", status="incomplete", results=dict(
            trip_s=dict(unit="s", status="no_crossing_in_window"),
            peak_a=dict(unit="A", status="ok", value=.3)))
        with patch.object(sharing, "run_mirch_json", return_value=(1, [row], "", 0)):
            units = dict(trip_s="s", peak_a="A")
            self.assertEqual(sharing.simulate(None, "", units, True), dict(trip_s=None, peak_a=.3))
            row["solve"] = "failed"
            with self.assertRaises(ValueError):
                sharing.simulate(None, "", units, True)

    def test_trip_consistency(self):
        data = dict(end_a=.3, peak_a=.3, trip_s=None, end_k=30)
        sharing.check_event(data, 1)
        trip = dict(data, peak_a=.36, trip_s=.9)
        with self.assertRaises(ValueError):
            sharing.compare(data, trip)
        for invalid in (dict(data, peak_a=.36), dict(trip, trip_s=1.1), dict(data, end_a=.31)):
            with self.assertRaises(ValueError):
                sharing.check_event(invalid, 1)


if __name__ == "__main__":
    unittest.main()
