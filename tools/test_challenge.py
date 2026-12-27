"""Exercise the public challenge CLI without a simulator build."""

import shlex
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def run(*args):
    return subprocess.run([sys.executable, "tools/challenge.py", *args],
                          cwd=ROOT, text=True, capture_output=True)


class ChallengeTest(unittest.TestCase):
    def draw(self, *args):
        result = run(*args)
        self.assertEqual(result.returncode, 0, result.stderr)
        return result.stdout

    def test_replay(self):
        for args in [(), ("--seed", "0"), ("--domain", "memory")]:
            with self.subTest(args=args):
                text = self.draw(*args)
                command = shlex.split(text.splitlines()[-1])
                self.assertEqual(command[:3], ["Replay", "python3", "tools/challenge.py"])
                self.assertIn("--seed", command)
                self.assertEqual(text, self.draw(*command[3:]))

    def test_domains(self):
        questions = self.draw("--list").splitlines()
        self.assertTrue(questions)
        goals = set()
        for row in questions:
            domain, question = row.split(maxsplit=1)
            with self.subTest(domain=domain):
                text = self.draw("--seed", "42", "--domain", domain)
                title, *body = text.splitlines()
                self.assertEqual(title, f"[{domain}] {question}")
                fields = dict(line.split(maxsplit=1) for line in body)
                self.assertTrue({"Goal", "Try", "Test"} <= fields.keys())
                goals.add(fields["Goal"])
                start = (ROOT / fields["Start"]).resolve()
                self.assertTrue(start.is_relative_to(ROOT) and start.is_file(), start)
        self.assertEqual(len(goals), 1)

    def test_bad_arguments(self):
        for args in [("--domain", "unknown"), ("--seed", "oops"), ("--list", "--domain", "rf")]:
            with self.subTest(args=args):
                result = run(*args)
                self.assertEqual(result.returncode, 2)
                self.assertFalse(result.stdout)
                self.assertNotIn("Traceback", result.stderr)


if __name__ == "__main__":
    unittest.main()
