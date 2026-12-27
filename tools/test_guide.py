"""Run with python3 tools/test_guide.py. Uses only temporary fixtures."""

import io
import shutil
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path

from guide import check_links, question_text, read_questions, read_topics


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

    def test_questions(self):
        path = self.root / "docs/frontier.md"
        snippet = "```sh\n### Q31 This is code\n```\n"
        row = "### Q31 Which edge?\n[Case](../bench/test.md#edge)\nTry another input.\n"
        path.write_text(snippet + row + "### Q37 Another\nBody\n## Next section\n")
        questions = read_questions(path)
        self.assertEqual(list(questions), ["Q31", "Q37"])
        self.assertEqual(question_text(questions["Q31"]),
                         "docs/frontier.md:4\nQ31 Which edge?\nCase (bench/test.md#edge)\nTry another input.")
        self.assertNotIn("Next section", questions["Q37"][1])
        for problem, body in [("missing", snippet), ("duplicate question Q31", row * 2)]:
            with self.subTest(problem=problem), self.assertRaisesRegex(ValueError, problem):
                path.write_text(body)
                read_questions(path)

    def test_unlinked_experiment(self):
        (self.root / "README.md").write_text("[index](docs/roadmap.md)")
        (self.root / "AGENTS.md").touch()
        self.roadmap.touch()
        experiment = self.root / "lab/sample/README.md"
        experiment.parent.mkdir(parents=True)
        experiment.touch()
        with redirect_stderr(io.StringIO()) as warnings:
            check_links(self.root)
            self.assertIn("lab/sample/README.md", warnings.getvalue())
        self.roadmap.write_text("[sample](../lab/sample/README.md)")
        with redirect_stderr(io.StringIO()) as warnings:
            check_links(self.root)
            self.assertFalse(warnings.getvalue())

    def test_where(self):
        for folder in ("src", "src/nested", "tools", "tests/demo", "bench/demo"):
            (self.root / folder).mkdir(parents=True)
        for tool in ("guide.py", "test.py", "diagnostics.py"):
            shutil.copy(Path(__file__).with_name(tool), self.root / "tools")
        (self.root / "Makefile").touch()
        (self.root / "src/demo.hpp").touch()
        (self.root / "src/nested/demo.hpp").touch()
        (self.root / "src/nested/local.cpp").write_text('#include "demo.hpp"\n')
        (self.root / "src/outside.cpp").write_text('#include "nested/demo.hpp"\n')
        (self.root / "src/demo.cpp").write_text('#include "demo.hpp"\nthrow Error("E_DEMO");\n')
        (self.root / "src/other.cpp").write_text('#include "demo.hpp"\nint reuse_demo;\n')
        (self.root / "tests/demo/check.py").write_text("raise AssertionError('must not run')\n")
        (self.root / "bench/demo/README.md").write_text("[test](../../tests/demo/check.py)\n")
        (self.root / "docs/frontier.md").write_text(
            "### Q05 Can it fail?\n[See the study](../bench/demo/README.md)\n")

        def lookup(term, success=True):
            result = subprocess.run([sys.executable, "tools/guide.py", "where", term], cwd=self.root,
                                    capture_output=True, text=True)
            self.assertEqual(result.returncode == 0, success, result.stderr)
            return result.stdout if success else result.stderr

        report = lookup("src/demo.cpp")
        for clue in ("src/demo.hpp", "src/other.cpp", "python3 tools/test.py cli/demo",
                     "bench/demo/README.md:1"):
            self.assertIn(clue, report)
        self.assertNotIn("Partial", report)
        self.assertNotIn("src/nested/local.cpp", report)
        nested = lookup("src/nested/demo.hpp")
        self.assertIn("src/nested/local.cpp", nested)
        self.assertIn("src/outside.cpp", nested)
        self.assertNotIn("src/demo.cpp", nested)
        self.assertEqual(lookup("demo.cpp"), report)
        diagnostic = lookup("e_demo")
        self.assertIn("src/demo.cpp:2", diagnostic)
        self.assertNotIn("src/other.cpp", diagnostic)
        self.assertIn("Q05 Can it fail?", lookup("bench/demo/README.md"))
        self.assertIn("no match", lookup("E_NO_SUCH", False))
        self.assertIn("no indexed file", lookup("../secret.cpp", False))
        (self.root / "tests/demo/check.py").unlink()
        report = lookup("src/demo.cpp")
        self.assertIn("Partial", report)
        self.assertIn("--why src/demo.cpp", report)
        self.assertNotIn("cli/demo", report)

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
