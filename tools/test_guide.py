"""Run with python3 tools/test_guide.py. Uses only temporary fixtures."""

import tempfile
import unittest
from pathlib import Path

from guide import check_links, read_topics


class GuideTest(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name).resolve()
        (self.root / "docs").mkdir()
        self.roadmap = self.root / "docs/roadmap.md"

    def test_topics(self):
        header = "## Ideas\n\n| Topic | Opportunity | Example |\n|---|---|---|\n"
        row = "| RC | [Measure](rc.md) | Find an error |\n"
        self.roadmap.write_text(header + row + "\nOther notes\n")
        self.assertEqual(read_topics(self.roadmap)["RC"].page, "rc.md")
        for problem, rows in [
            ("empty", ""), ("duplicate", row * 2), ("linked title", "| X | Page | Test |"),
            ("three populated", "| RC | [Measure](rc.md) | |"),
        ]:
            with self.subTest(problem=problem), self.assertRaisesRegex(ValueError, problem):
                self.roadmap.write_text(header + rows)
                read_topics(self.roadmap)

    def test_index(self):
        (self.root / "AGENTS.md").write_text("[go](docs/roadmap.md#first-test)")
        (self.root / "README.md").write_text("[web](https://example.org/a)")
        self.roadmap.write_text("## First test\n[back](../README.md)\n")
        check_links(self.root)
        self.roadmap.write_text("## Changed title\n")
        with self.assertRaisesRegex(ValueError, "missing heading"):
            check_links(self.root)
        self.roadmap.write_text("## First test\n[case](absent.md)")
        with self.assertRaisesRegex(ValueError, "broken link"):
            check_links(self.root)
        self.roadmap.write_text("## First test\n")
        (self.root / "docs/orphan.md").touch()
        with self.assertRaisesRegex(ValueError, "orphan"):
            check_links(self.root)


if __name__ == "__main__":
    unittest.main()
