"""Compare launch schedules and watch the same physical node in a checked design."""

import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


def run(*args, code=0):
    cmd = [sys.argv[1], *args, Path(__file__).with_name("launch.mi"), "--experiment", "overlap"]
    child = subprocess.run(cmd, capture_output=True, text=True, timeout=15)
    if child.returncode != code:
        raise AssertionError((cmd, child.returncode, child.stderr, child.stdout[:300]))
    return json.loads(child.stdout)


def main():
    skew = ("skew", "--observe", "peak", "--gap", "10nV", "--limit", "600mV")
    same = run(*skew, "--delay", "Drive,drive=0s:1ns")
    assert same["decision"] == "pass" and same["lower"] <= .5 <= same["upper"]
    first = run(*skew, "--delay", "Drive=0s:1ns", code=1)
    second = run(*skew, "--delay", "drive=0s:1ns")
    assert first["decision"] == "fail" and first["lower"] <= 1 <= first["upper"]
    assert first["witness"]["delays"] == {"Drive": 1e-9, "drive": 0}
    assert second["lower"] <= .5 <= second["upper"]
    assert run(*skew, "--delay", "Drive=0s:1V", code=3)["error"]["code"] == "E_UNIT"
    assert run(*skew, "--delay", "DRIVE=0s:1ns", code=3)["error"]["code"] == "E_DEVICE"

    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "watches"
        path.write_text("Feed.n")
        result = run("disturb", "400mV", "--watch", path,
                     "--ask", "extra = at(step.v(feed.n), 1ns)")
        d = result["disturb"]
        assert d["node"] == "out" and d["status"] == "crossing"
        assert math.isclose(d["time"], .8e-9) and math.isclose(d["return_time"], 2.2e-9)
        assert result["results"]["extra"]["value"] == result["results"]["peak"]["value"] == .5
        assert run("disturb", "1ns", "--watch", path, code=1)["error"]["code"] == "E_UNIT"
        for bad in ("Feed.n feed.n", "out feed.n", "OUT", "0"):
            path.write_text(bad)
            assert run("disturb", "400mV", "--watch", path, code=1)["error"]["code"] == "E_WATCH"


if __name__ == "__main__":
    main()
