"""Compare each extremal endpoint to the separate integer mesh proof."""

import json
from pathlib import Path
import subprocess
import sys
import tempfile

from grid import grid


def compare(cli, independent, side):
    with tempfile.TemporaryDirectory() as folder:
        proof = Path(folder) / "proof.json"
        deck = "\n".join(grid(side))
        run = subprocess.run([cli, "--tolerance", ".01", "-", "--refine",
                              "--witness", proof], input=deck, text=True,
                             capture_output=True, timeout=120)
        if run.returncode != 0:
            raise SystemExit(run.stderr)
        bounds = json.loads(run.stdout)
        certificate = json.loads(proof.read_bytes())
        oracle = json.loads(subprocess.check_output([independent, str(side)], timeout=120))
        for key, s in [("min", "neg"), ("max", "pos")]:
            result = bounds[key + "imum"]
            if not result["remaining"] or result["remaining"][-1] != 0:
                raise SystemExit(f"{key} not resolved on side {side}")
            if oracle[key]["corner"] != certificate[s]["signs"]:
                raise SystemExit(f"{key} corner differs on side {side}")
            if (oracle[key]["lower_pV"]*1e-12 > result["upper"] or
                    oracle[key]["upper_pV"]*1e-12 < result["lower"]):
                raise SystemExit(f"{key} disjoint intervals on side {side}")


if __name__ == "__main__":
    compare(sys.argv[1], sys.argv[2], 128)
