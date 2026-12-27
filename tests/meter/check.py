"""An unreachable threshold must not decide a design or yield a derivative."""
import json
from pathlib import Path
import subprocess
import sys

BASE = Path(__file__).resolve().parents[1] / "cases" / "asymptote.cir"


def incomplete(*args, deck=None):
    p = subprocess.run([sys.argv[1], *args], input=deck, capture_output=True,
                       timeout=20, text=True)
    assert p.returncode != 0, (args, p.stdout)
    return json.loads(p.stdout)


def uncertain(row):
    assert row["solve"] == "ok" and row["status"] == "incomplete", row
    for name in ("rail", "zero"):
        assert row["results"][name] == {"status": "uncertain_crossing", "unit": "s"}, row
    assert abs(row["results"]["final"]["value"] - 1) < 1e-8, row


uncertain(incomplete("--generic", BASE))
# The gate observes the capacitor without loading it. Its channel remains
# in cutoff. The exact passive shortcut no longer applies structurally.
observed = "M1 src out 0 0 off w=1u l=1u\n.model off nmos (level=1 vto=2 kp=200u lambda=0)\n"
uncertain(incomplete("-", deck=observed + BASE.read_text()))
uncertain(incomplete("sensitivity", "--json", "-", deck=BASE.read_text().split(".measure peak")[0]))
for metric in ("rail", "zero"):
    decision = incomplete("compare", BASE, "--vary", "C1.c", "1n", "2n",
                          "--minimize", metric, "1ns", "--generic", "--json")
    assert decision["winner"] is None and decision["status"] == "unavailable", decision
