"""Two six-stage paths. The large second load compensates an earlier launch."""
import json
import subprocess
import sys
from pathlib import Path

binary = sys.argv[1] if len(sys.argv) > 1 else "out/mirch"


def run(extra):
    deck = Path(__file__).with_suffix('.cir').read_text()
    lines = deck.splitlines()[:-1] + extra + [".end", ""]
    p = subprocess.run([binary, "--logic", "--race", "tx,ty", "-"],
                       input="\n".join(lines), text=True, capture_output=True)
    assert p.returncode == 0, (p.stdout, p.stderr)
    result = json.loads(p.stdout)
    assert result["stats"]["method"] == "logic-radau", result
    r = result["results"]
    # A separately refined generic solve gave ty-tx = +0.9994 fs.
    gap = r["ty"]["value"] - r["tx"]["value"]
    assert abs(gap - 0.9994e-15) < .06e-15, result
    return gap


assert run([]) == run([".measure tz v(x4) rise=1 level=.9"])
