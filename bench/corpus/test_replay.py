"""Run with python3 -m unittest discover -s bench/corpus."""
from collections import Counter
from pathlib import Path
import tempfile
import unittest
from zipfile import ZipFile

import replay
import report


class Corpus(unittest.TestCase):
    def test_inventory(self):
        with tempfile.TemporaryDirectory() as root:
            archive = Path(root) / "test.zip"
            with ZipFile(archive, "w") as z:
                for name in ("a.cir", "b.sp", "c.mi"):
                    z.writestr(name, "x")
                z.writestr("d.cir", ".IncLUde /example")
                z.writestr("e.mi", 'components p from "deck"')
                z.writestr("run.py", "raise SystemExit")
                z.writestr("empty.cir", "")
                z.writestr("large.sp", b"x" * 1048577)
            counts, decks = replay.inventory(archive)
            self.assertEqual(counts, dict(non_deck=1, duplicate=1, mi=1, native=1,
                                          external_or_control=1, mi_external=1,
                                          empty_or_binary=1, oversize=1))
            self.assertEqual(decks[0]["members"], ["a.cir", "b.sp"])

    def test_sweep_and_missing_events(self):
        def sweep(x, y, status):
            return {"sweep": {"source": "V1", "unit": "V", "points": [
                {"value": x, "results": {"y": dict(unit="A", status=status, value=y)}}]}}

        counts = Counter()
        a = sweep(1, 0, "ok")
        self.assertEqual(report.changes(a, sweep(1, 2, "ok"), counts)["relative"], 1)
        report.changes(a, sweep(1, None, "no_crossing_in_window"), counts)
        report.changes(a, sweep(2, 0, "ok"), counts)
        self.assertEqual(counts, dict(paired_readings=1, flagged_readings=1,
                                      decks_with_flagged_values=1, changed_status_or_unit=1,
                                      different_probes_or_grid=1))

    def test_failures(self):
        self.assertEqual(report.status(dict(issue="timeout")), "timeout")
        self.assertEqual(report.status(dict(answer=dict(status="ok", solve="ok"), exit=1)), "protocol")
        with tempfile.TemporaryDirectory() as root:
            path = Path(root) / "partial.jsonl"
            path.write_text('{"selected":1}\n')
            with self.assertRaisesRegex(ValueError, "incomplete run"):
                report.summarize(path, 10)
