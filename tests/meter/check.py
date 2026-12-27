"""An unreachable threshold must not decide a design or yield a derivative."""
import json
import math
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

# A controller at 2 ns has seen the later edge but cannot confirm the first.
deck = Path(__file__).with_name("trip.mi")
for flags in ([], ["--generic"]):
    # All three runs agree through the decision time. A reversed tail and
    # a run stopping at the deadline must both withhold the unresolved trip.
    for edit in ([], ["tail=490mV"], ["horizon=2ns"]):
        run = subprocess.run([sys.argv[1], *flags, deck, *edit], capture_output=True,
                             text=True, timeout=10)
        row = json.loads(run.stdout)
        assert row["solve"] == "ok" and run.returncode == int(bool(edit)), row
        results = row["results"]
        confirmed = row["stats"]["confirmed_at"]
        assert math.isclose(results["other"]["value"], 1.5e-9)
        assert confirmed["other"] == 2e-9
        if edit:
            for key in ("trip", "delay"):
                assert results[key]["status"] == "uncertain_crossing", row
                assert key not in confirmed and "value" not in results[key], row
        else:
            assert results["trip"]["value"] == 1e-9
            assert math.isclose(results["delay"]["value"], .5e-9)
            assert row["stats"]["sampling"]["trip"] == [[0, 1e-9]]
            assert confirmed["trip"] == confirmed["delay"] == 3e-9
